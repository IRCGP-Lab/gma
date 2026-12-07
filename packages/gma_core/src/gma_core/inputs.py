"""Immutable input-sample manifest (file hashes) with fail-closed validation.

Ported from the GMA v2 prototype gmaamp/scripts/input_manifest.py (file SHA-256
5fe27539604032a70403e6c6cc9e3614435a94886bd26df351e41944be903dcf; DECISIONS §74).
Changes from the source:
  * ManifestError is gma_core.errors.ManifestError (an InputError subclass).
  * The CLI error path writes to sys.stderr instead of os.sys.stderr.
  * Imports are ordered by ruff (isort rules).
The manifest logic itself is unchanged.
"""

from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
import re
import sys
import tempfile
from pathlib import Path
from typing import Any

from .errors import ManifestError

SCHEMA_VERSION = 1
DERIVATION_RULE_ID = "gmaamp-v1-fastq-basename-v1"
MANIFEST_BASENAME = "input_manifest.json"

ILLUMINA_RE = re.compile(
    r"^(?P<sample>.+)_R(?P<read>[12])(?P<suffix>_[0-9]+)?\.(?P<ext>fastq|fq)\.gz$"
)
SIMPLE_RE = re.compile(
    r"^(?P<sample>.+)_(?P<read>[12])\.(?P<ext>fastq|fq)\.gz$"
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def parse_fastq_basename(name: str) -> tuple[str, int, str, str, str]:
    """Return sample, read, naming convention, suffix, and extension."""
    match = ILLUMINA_RE.fullmatch(name)
    convention = "ILLUMINA_R"
    if match is None:
        match = SIMPLE_RE.fullmatch(name)
        convention = "SIMPLE_PAIR"
    if match is None:
        raise ManifestError(f"malformed FASTQ basename: {name}")

    sample = match.group("sample")
    if not sample or any(char in sample for char in "\t\r\n\x00"):
        raise ManifestError(f"invalid canonical sample ID derived from: {name}")
    return (
        sample,
        int(match.group("read")),
        convention,
        match.groupdict().get("suffix") or "",
        match.group("ext"),
    )


def discover_samples(input_dir: Path, batch_id: str) -> dict[str, Any]:
    if not input_dir.is_dir():
        raise ManifestError(f"input FASTQ directory does not exist: {input_dir}")
    if not batch_id or any(char in batch_id for char in "\r\n\x00"):
        raise ManifestError("batch_id must be a non-empty single-line string")

    fastqs = sorted(
        (
            path
            for path in input_dir.iterdir()
            if path.name.endswith((".fastq.gz", ".fq.gz"))
        ),
        key=lambda path: os.fsencode(path.name),
    )
    if not fastqs:
        raise ManifestError(f"no input FASTQ files found in: {input_dir}")

    pairs: dict[tuple[str, str, str, str], dict[int, Path]] = {}
    for path in fastqs:
        if not path.is_file():
            raise ManifestError(f"input FASTQ is not a regular file: {path}")
        sample, read, convention, suffix, extension = parse_fastq_basename(path.name)
        key = (sample, convention, suffix, extension)
        reads = pairs.setdefault(key, {})
        if read in reads:
            raise ManifestError(
                f"duplicate read {read} for canonical sample {sample}: "
                f"{reads[read]} and {path}"
            )
        reads[read] = path.absolute()

    samples: list[dict[str, Any]] = []
    sample_sources: dict[str, tuple[Path, Path]] = {}
    physical_reads: dict[tuple[int, int], str] = {}
    for key in sorted(pairs, key=lambda item: os.fsencode(item[0])):
        sample = key[0]
        reads = pairs[key]
        if set(reads) != {1, 2}:
            found = ",".join(str(read) for read in sorted(reads)) or "none"
            raise ManifestError(
                f"incomplete FASTQ pair for canonical sample {sample}: found read(s) {found}"
            )
        r1_path, r2_path = reads[1], reads[2]
        if sample in sample_sources:
            previous = sample_sources[sample]
            raise ManifestError(
                f"duplicate canonical sample ID {sample}: "
                f"{previous[0]}, {previous[1]} and {r1_path}, {r2_path}"
            )
        sample_sources[sample] = (r1_path, r2_path)

        r1_stat = r1_path.stat()
        r2_stat = r2_path.stat()
        for physical_key in (
            (r1_stat.st_dev, r1_stat.st_ino),
            (r2_stat.st_dev, r2_stat.st_ino),
        ):
            prior_sample = physical_reads.get(physical_key)
            if prior_sample is not None:
                raise ManifestError(
                    "one physical FASTQ pair is assigned to two canonical sample IDs: "
                    f"{prior_sample} and {sample}"
                )
            physical_reads[physical_key] = sample

        samples.append(
            {
                "sample_id": sample,
                "r1_path": str(r1_path),
                "r2_path": str(r2_path),
                "r1_basename": r1_path.name,
                "r2_basename": r2_path.name,
                "r1_size": r1_stat.st_size,
                "r2_size": r2_stat.st_size,
                "r1_sha256": sha256_file(r1_path),
                "r2_sha256": sha256_file(r2_path),
            }
        )

    samples.sort(key=lambda row: os.fsencode(row["sample_id"]))
    return {
        "schema_version": SCHEMA_VERSION,
        "batch_id": batch_id,
        "derivation_rule_id": DERIVATION_RULE_ID,
        "samples": samples,
    }


def validate_manifest_structure(manifest: Any, path: Path) -> dict[str, Any]:
    if not isinstance(manifest, dict):
        raise ManifestError(f"manifest root must be an object: {path}")
    expected_top = {"schema_version", "batch_id", "derivation_rule_id", "samples"}
    if set(manifest) != expected_top:
        raise ManifestError(f"manifest fields do not match schema version 1: {path}")
    if manifest["schema_version"] != SCHEMA_VERSION:
        raise ManifestError(f"unsupported manifest schema_version: {manifest['schema_version']}")
    if manifest["derivation_rule_id"] != DERIVATION_RULE_ID:
        raise ManifestError(
            f"unsupported manifest derivation_rule_id: {manifest['derivation_rule_id']}"
        )
    if not isinstance(manifest["batch_id"], str) or not manifest["batch_id"]:
        raise ManifestError(f"invalid manifest batch_id: {path}")
    if not isinstance(manifest["samples"], list):
        raise ManifestError(f"manifest samples must be an array: {path}")
    if not manifest["samples"]:
        raise ManifestError(f"manifest samples array must not be empty: {path}")

    expected_sample = {
        "sample_id",
        "r1_path",
        "r2_path",
        "r1_basename",
        "r2_basename",
        "r1_size",
        "r2_size",
        "r1_sha256",
        "r2_sha256",
    }
    seen: set[str] = set()
    previous: bytes | None = None
    for row in manifest["samples"]:
        if not isinstance(row, dict) or set(row) != expected_sample:
            raise ManifestError(f"manifest sample fields do not match schema version 1: {path}")
        sample = row.get("sample_id")
        if (
            not isinstance(sample, str)
            or not sample
            or any(char in sample for char in "\t\r\n\x00")
        ):
            raise ManifestError(f"manifest contains an invalid sample_id: {path}")
        if sample in seen:
            raise ManifestError(f"manifest contains duplicate canonical sample ID: {sample}")
        encoded = os.fsencode(sample)
        if previous is not None and encoded <= previous:
            raise ManifestError(f"manifest sample ordering is not deterministic: {path}")
        previous = encoded
        seen.add(sample)
        for key in ("r1_path", "r2_path", "r1_basename", "r2_basename"):
            value = row.get(key)
            if (
                not isinstance(value, str)
                or not value
                or any(char in value for char in "\t\r\n\x00")
            ):
                raise ManifestError(f"manifest contains an invalid {key}: {sample}")
        for read in ("r1", "r2"):
            read_path = Path(row[f"{read}_path"])
            if not read_path.is_absolute():
                raise ManifestError(f"manifest {read}_path is not absolute: {sample}")
            if read_path.name != row[f"{read}_basename"]:
                raise ManifestError(
                    f"manifest {read}_basename does not match {read}_path: {sample}"
                )
            size = row.get(f"{read}_size")
            digest = row.get(f"{read}_sha256")
            if not isinstance(size, int) or size < 0:
                raise ManifestError(f"manifest contains an invalid {read}_size: {sample}")
            if (
                not isinstance(digest, str)
                or len(digest) != 64
                or any(char not in "0123456789abcdef" for char in digest)
            ):
                raise ManifestError(f"manifest contains an invalid {read}_sha256: {sample}")

        r1_sample, r1_read, r1_convention, r1_suffix, r1_extension = (
            parse_fastq_basename(row["r1_basename"])
        )
        r2_sample, r2_read, r2_convention, r2_suffix, r2_extension = (
            parse_fastq_basename(row["r2_basename"])
        )
        if r1_sample != sample or r2_sample != sample:
            raise ManifestError(
                "manifest FASTQ basename does not derive the declared sample_id: "
                f"{sample}"
            )
        if r1_read != 1 or r2_read != 2:
            raise ManifestError(f"manifest FASTQ read directions are invalid: {sample}")
        if (
            r1_convention,
            r1_suffix,
            r1_extension,
        ) != (
            r2_convention,
            r2_suffix,
            r2_extension,
        ):
            raise ManifestError(
                f"manifest FASTQ pair naming is internally inconsistent: {sample}"
            )
    return manifest


def read_manifest(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise ManifestError(f"input manifest is mandatory but absent: {path}")
    try:
        with path.open("r", encoding="utf-8") as handle:
            manifest = json.load(handle)
    except (OSError, json.JSONDecodeError) as exc:
        raise ManifestError(f"cannot read input manifest {path}: {exc}") from exc
    return validate_manifest_structure(manifest, path)


def validate_target_sample(
    manifest: dict[str, Any], input_dir: Path, target_sample: str
) -> None:
    rows = [row for row in manifest["samples"] if row["sample_id"] == target_sample]
    if not rows:
        raise ManifestError(
            f"target sample is not present in input manifest: {target_sample}"
        )

    row = rows[0]
    expected_parent = input_dir.absolute()
    for read in ("r1", "r2"):
        path = Path(row[f"{read}_path"])
        if path.parent != expected_parent:
            raise ManifestError(
                f"manifest {read.upper()} path is outside the requested input directory "
                f"for {target_sample}: {path}"
            )
        if not path.is_file():
            raise ManifestError(
                f"manifest {read.upper()} is not a regular file for {target_sample}: {path}"
            )
        stat_result = path.stat()
        if stat_result.st_size != row[f"{read}_size"]:
            raise ManifestError(
                f"current {read.upper()} size differs from immutable manifest for "
                f"{target_sample}: {path}"
            )
        if sha256_file(path) != row[f"{read}_sha256"]:
            raise ManifestError(
                f"current {read.upper()} hash differs from immutable manifest for "
                f"{target_sample}: {path}"
            )


def ensure_manifest(
    input_dir: Path,
    results_dir: Path,
    batch_id: str,
    target_sample: str | None = None,
) -> Path:
    results_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = results_dir / MANIFEST_BASENAME
    lock_path = results_dir / ".input_manifest.lock"

    with lock_path.open("a+b") as lock_handle:
        fcntl.flock(lock_handle.fileno(), fcntl.LOCK_EX)
        if manifest_path.exists():
            existing = read_manifest(manifest_path)
            if existing["batch_id"] != batch_id:
                raise ManifestError(
                    "launcher batch_id does not match immutable input manifest: "
                    f"launcher={batch_id} manifest={existing['batch_id']}"
                )
            if target_sample is not None:
                validate_target_sample(existing, input_dir, target_sample)
                return manifest_path

            candidate = discover_samples(input_dir, batch_id)
            if existing != candidate:
                raise ManifestError(
                    "current input FASTQs differ semantically from immutable input manifest: "
                    f"{manifest_path}"
                )
            return manifest_path

        # Discovery and hashing occur only after the single-writer lock is held.
        candidate = discover_samples(input_dir, batch_id)
        if target_sample is not None and not any(
            row["sample_id"] == target_sample for row in candidate["samples"]
        ):
            raise ManifestError(
                f"target sample is not present in discovered inputs: {target_sample}"
            )

        descriptor, temporary_name = tempfile.mkstemp(
            prefix=".input_manifest.", suffix=".tmp", dir=results_dir
        )
        temporary_path = Path(temporary_name)
        try:
            with os.fdopen(descriptor, "w", encoding="utf-8", newline="\n") as handle:
                json.dump(candidate, handle, indent=2, ensure_ascii=False)
                handle.write("\n")
                handle.flush()
                os.fsync(handle.fileno())
            os.replace(temporary_path, manifest_path)
            directory_fd = os.open(results_dir, os.O_RDONLY | os.O_DIRECTORY)
            try:
                os.fsync(directory_fd)
            finally:
                os.close(directory_fd)
        finally:
            if temporary_path.exists():
                temporary_path.unlink()
    return manifest_path


def manifest_r1_paths(path: Path, target_sample: str | None) -> list[str]:
    manifest = read_manifest(path)
    rows = manifest["samples"]
    if target_sample is not None:
        rows = [row for row in rows if row["sample_id"] == target_sample]
        if not rows:
            raise ManifestError(
                f"target sample is not present in input manifest: {target_sample}"
            )
    return [row["r1_path"] for row in rows]


def manifest_records(
    path: Path, target_sample: str | None, expected_batch_id: str
) -> list[tuple[str, str, str]]:
    manifest = read_manifest(path)
    if manifest["batch_id"] != expected_batch_id:
        raise ManifestError(
            "launcher batch_id does not match immutable input manifest: "
            f"launcher={expected_batch_id} manifest={manifest['batch_id']}"
        )
    rows = manifest["samples"]
    if target_sample is not None:
        rows = [row for row in rows if row["sample_id"] == target_sample]
        if not rows:
            raise ManifestError(
                f"target sample is not present in input manifest: {target_sample}"
            )
    return [(row["sample_id"], row["r1_path"], row["r2_path"]) for row in rows]


def main() -> int:
    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(dest="command", required=True)

    ensure_parser = subparsers.add_parser("ensure")
    ensure_parser.add_argument("--input-dir", required=True, type=Path)
    ensure_parser.add_argument("--results-dir", required=True, type=Path)
    ensure_parser.add_argument("--batch-id", required=True)
    ensure_parser.add_argument("--sample")

    paths_parser = subparsers.add_parser("r1-paths")
    paths_parser.add_argument("--manifest", required=True, type=Path)
    paths_parser.add_argument("--sample")

    records_parser = subparsers.add_parser("records")
    records_parser.add_argument("--manifest", required=True, type=Path)
    records_parser.add_argument("--batch-id", required=True)
    records_parser.add_argument("--sample")

    args = parser.parse_args()
    try:
        if args.command == "ensure":
            print(
                ensure_manifest(
                    args.input_dir,
                    args.results_dir,
                    args.batch_id,
                    args.sample,
                )
            )
        elif args.command == "r1-paths":
            for r1_path in manifest_r1_paths(args.manifest, args.sample):
                print(r1_path)
        else:
            for sample, r1_path, r2_path in manifest_records(
                args.manifest, args.sample, args.batch_id
            ):
                print(f"{sample}\t{r1_path}\t{r2_path}")
    except ManifestError as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
