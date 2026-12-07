"""Batch mode runner in chunk processes and the pre-run check (§92 D8).

dry_run   (batch-evidence / batch-run --dry-run) no sample is processed and no output folder is made: the
          sheet format, the exclusion list (version and IDs), the hold sheets, the upstream sheet join and the
          sheet paths (v1_output_dir, bam, bai; bai defaults to <bam>.bai) by lstat; v2.1 (L20): for a row
          whose v1_output_dir exists, the v1 files that the input check v1_inputs reads, by one listing of
          8_Kraken2/ (<v1 name>.S.braken or <v1 name>.kreport) and one of 3_fastqc/ (the folders
          <v1 name>_R1_fastqc and _R2_fastqc, or _1_fastqc and _2_fastqc, and _Filtered_R1_fastqc and
          _Filtered_R2_fastqc; the folder names only, not fastqc_data.txt). Counts only (JSON
          gma.batch_dry_run.v2 on stdout, no sample ID). A refused sheet stops with the refusal (exit code of
          the error); a missing path or v1 input gives result FAIL and exit code 3. With --dry-run-out DIR the
          rows are also written there in sheet format: failed_rows.tsv (rows with a missing path or v1 input),
          passed_rows.tsv (the other rows, a sheet to run) and failed_reasons.tsv (sample_id, reasons).
run_chunks (batch-run) checks the whole sheet as batch-evidence does, then splits the samples (sorted by
          sample ID) into --chunks contiguous parts of near-equal size, one process per chunk:
          batch-evidence then batch-interpret (chunks/cNN/{sheet.tsv, evidence/, interpret/, logs}), each with
          --jobs samples in parallel and --threads per sample; chunks x jobs x threads must stay within the
          thread cap (run.max_threads or the formula of capacity.py; automatic threads are chosen once for
          all chunks), and each chunk process gets --threads and run.max_threads = jobs x threads.
          Separate processes avoid the interpreter lock of one process. After every chunk
          finished, the batch tables <batch>.*.tsv of the chunk interpretation folders are merged into the
          output folder (one header, identical in every chunk; rows in sample ID order, the rows of one sample
          in chunk order = the order of a single run) and the evidence sheets into
          evidence/EVIDENCE_SHEET.tsv;
          provenance/batch_run.json records the engine, the chunks, their exit codes and the merged tables
          (rows, SHA-256). An existing batch-run folder continues (v2.0.1, §97): each chunk process continues
          when its settings and inputs are the same (same chunk sheets), --resume continues every chunk
          anyway, --restart moves the folder aside (<outdir>.prev_<UTC time>) and starts again.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

from .. import capacity
from ..errors import ConfigError, InputError
from ..runner import write_text_atomic
from ..samplesheet import SampleSheet, read_sample_sheet
from .exclusion import ExclusionList, HoldSheets, check_sheet
from .upstream import UpstreamSheet, check_upstream

PATH_COLUMNS = ("v1_output_dir", "bam", "bai")
DRY_RUN_MISSING_EXIT = 3


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _checked_sheet(
    args: argparse.Namespace, excl: ExclusionList, hold: HoldSheets, up: UpstreamSheet | None
) -> SampleSheet:
    sheet = read_sample_sheet(args.samplesheet, "batch")
    check_sheet(sheet, excl, hold)
    if up is not None:
        check_upstream(sheet, up)
    return sheet


def _lstat(path: str) -> bool:
    try:
        os.lstat(path)
        return True
    except OSError:
        return False


def _listing(folder: str) -> set[str]:
    try:
        return set(os.listdir(folder))
    except OSError:
        return set()


def v1_input_problems(v1_dir: str, name: str, listing=_listing) -> list[str]:
    """Missing v1 files of the input check v1_inputs (module text): [] / ['kraken2'] / ['fastqc'] / both.
    listing: folder -> names (the dry run caches it per folder: one v1 folder holds a whole v1 batch)."""
    out = []
    kr = listing(os.path.join(v1_dir, "8_Kraken2"))
    if f"{name}.S.braken" not in kr and f"{name}.kreport" not in kr:
        out.append("kraken2")
    fq = listing(os.path.join(v1_dir, "3_fastqc"))
    raw = ({f"{name}_R1_fastqc", f"{name}_R2_fastqc"} <= fq
           or {f"{name}_1_fastqc", f"{name}_2_fastqc"} <= fq)
    if not raw or not {f"{name}_Filtered_R1_fastqc", f"{name}_Filtered_R2_fastqc"} <= fq:
        out.append("fastqc")
    return out


def _sheet_text(columns, rows) -> str:
    return "\t".join(columns) + "\n" + "".join("\t".join(r.fields.get(c, "") for c in columns) + "\n"
                                               for r in rows)


def dry_run(args: argparse.Namespace, excl: ExclusionList, hold: HoldSheets, up: UpstreamSheet | None) -> int:
    sheet = _checked_sheet(args, excl, hold, up)
    cache: dict[str, set[str]] = {}

    def listing(folder: str) -> set[str]:
        if folder not in cache:
            cache[folder] = _listing(folder)
        return cache[folder]

    def check(row) -> list[str]:
        """Reasons of one row: missing sheet paths, then missing v1 inputs (when the v1 folder exists)."""
        out = []
        for col in PATH_COLUMNS:
            v = row.get(col)
            if col == "bai" and not v and row.get("bam"):
                v = row.get("bam") + ".bai"
            if v and not _lstat(v):
                out.append(col)
        if row.get("v1_output_dir") and "v1_output_dir" not in out:
            out += v1_input_problems(row.get("v1_output_dir"), row.get("v1_sample_name") or row.sample_id,
                                     listing)
        return out

    workers = max(1, int(getattr(args, "dry_run_workers", None) or 32))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        reasons = list(pool.map(check, sheet.rows))
    paths = {c: {"present": 0, "missing": 0} for c in PATH_COLUMNS}
    for row, why in zip(sheet.rows, reasons, strict=True):
        for col in PATH_COLUMNS:
            v = row.get(col) or (row.get("bam") + ".bai" if col == "bai" and row.get("bam") else "")
            if v:
                paths[col]["missing" if col in why else "present"] += 1
    missing = sum(p["missing"] for p in paths.values())
    v1_checked = sum(1 for r, why in zip(sheet.rows, reasons, strict=True)
                     if r.get("v1_output_dir") and "v1_output_dir" not in why)
    v1_inputs = {"checked": v1_checked,
                 "kraken2_missing": sum("kraken2" in why for why in reasons),
                 "fastqc_missing": sum("fastqc" in why for why in reasons),
                 "rows_missing": sum(bool({"kraken2", "fastqc"} & set(why)) for why in reasons)}
    failed = [r for r, why in zip(sheet.rows, reasons, strict=True) if why]
    fail_reasons = ((["missing_paths"] if missing else [])
                    + (["missing_v1_inputs"] if v1_inputs["rows_missing"] else []))
    out_dir = getattr(args, "dry_run_out", None)
    if out_dir is not None:
        out_dir = Path(out_dir).absolute()
        out_dir.mkdir(parents=True, exist_ok=True)
        passed = [r for r, why in zip(sheet.rows, reasons, strict=True) if not why]
        for name, text in (("failed_rows.tsv", _sheet_text(sheet.columns, failed)),
                           ("passed_rows.tsv", _sheet_text(sheet.columns, passed)),
                           ("failed_reasons.tsv", "sample_id\treasons\n" + "".join(
                               f"{r.sample_id}\t{';'.join(why)}\n"
                               for r, why in zip(sheet.rows, reasons, strict=True) if why))):
            write_text_atomic(out_dir / name, text)
    report = {
        "dry_run": "gma.batch_dry_run.v2",
        "v1_inputs": v1_inputs,
        "rows_failed": len(failed),
        "dry_run_out": None if out_dir is None else str(out_dir),
        "fail_reasons": fail_reasons,
        "samplesheet": {
            "path": str(sheet.path),
            "sha256": _sha256(sheet.path),
            "rows": len(sheet.rows),
            "columns": list(sheet.columns),
        },
        "exclusion_list": {
            "version": excl.version,
            "ids": len(excl.ids),
            "files": len(excl.files),
            "samples_on_list": 0,
        },
        "hold_sheets": {"sheets": len(hold.sheets), "samples_in_hold_sheets": 0},
        "upstream_sheet": None if up is None else {**up.record(), "joined": len(sheet.rows)},
        "paths": paths,
        "result": "FAIL" if failed else "PASS",
    }
    sys.stdout.write(json.dumps(report, indent=1, sort_keys=True) + "\n")
    return DRY_RUN_MISSING_EXIT if failed else 0


# ---------------------------------------------------------------------------------------------------------
def split_chunks(sample_ids: list[str], n: int) -> list[list[str]]:
    ids = sorted(sample_ids)
    n = max(1, min(n, len(ids)))
    size, extra = divmod(len(ids), n)
    out, i = [], 0
    for k in range(n):
        m = size + (1 if k < extra else 0)
        out.append(ids[i : i + m])
        i += m
    return out


def _write_sheet(path: Path, sheet: SampleSheet, ids: list[str]) -> None:
    by_id = {r.sample_id: r for r in sheet.rows}
    lines = ["\t".join(sheet.columns)]
    for s in ids:
        lines.append("\t".join(by_id[s].fields.get(c, "") for c in sheet.columns))
    text = "\n".join(lines) + "\n"
    if path.exists():
        if path.read_text(encoding="utf-8") != text:
            raise ConfigError(f"{path} differs from the chunk of this sheet; use --restart (the earlier "
                              "results are moved aside) or a new output folder")
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _child_args(args: argparse.Namespace, jobs: int, threads: int) -> list[str]:
    out = [
        "--batch",
        args.batch,
        "--exclusion-dir",
        str(args.exclusion_dir),
        "--exclusion-list-version",
        args.exclusion_list_version,
        "--jobs",
        str(jobs),
        "--threads",
        str(threads),
    ]
    for h, s in zip(args.hold_sheet, args.hold_sheet_sha256, strict=True):
        out += ["--hold-sheet", str(h), "--hold-sheet-sha256", s]
    for opt in ("mode", "config", "resources"):
        v = getattr(args, opt, None)
        if v:
            out += [f"--{opt}", str(v)]
    for item in args.set_items:
        if item.split("=", 1)[0].strip() not in ("species.enabled", "run.max_threads"):
            out += ["--set", item]
    out += ["--set", f"run.max_threads={jobs * threads}"]
    if args.resume:
        out.append("--resume")
    return out


def _run_chunk(
    cmd_base: list[str], chunk: Path, args: argparse.Namespace, common: list[str]
) -> dict[str, Any]:
    rec: dict[str, Any] = {"chunk": chunk.name}
    ev = [
        *cmd_base,
        "batch-evidence",
        "--samplesheet",
        str(chunk / "sheet.tsv"),
        "--outdir",
        str(chunk / "evidence"),
        *common,
    ]
    if getattr(args, "upstream_sheet", None) is not None:
        ev += [
            "--upstream-sheet",
            str(args.upstream_sheet),
            "--upstream-sheet-sha256",
            args.upstream_sheet_sha256,
        ]
    it = [
        *cmd_base,
        "batch-interpret",
        "--samplesheet",
        str(chunk / "evidence" / "evidence" / "EVIDENCE_SHEET.tsv"),
        "--outdir",
        str(chunk / "interpret"),
        *common,
    ]
    for step, cmd in (("evidence", ev), ("interpret", it)):
        with (chunk / f"log_{step}.txt").open("w", encoding="utf-8") as log:
            rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=False).returncode
        rec[step] = rc
        (chunk / f"{step}.exit_code").write_text(f"{rc}\n")
        if rc != 0:
            break
    return rec


def _merge(outdir: Path, batch: str, chunks: list[Path], order: dict[str, int]) -> list[dict[str, Any]]:
    """Batch tables of the chunk interpretation folders and the evidence sheets, rows in sample ID order."""
    sources: dict[str, list[Path]] = {}
    for ch in chunks:
        for f in sorted((ch / "interpret").glob(f"{batch}.*.tsv")):
            sources.setdefault(f.name, []).append(f)
        sources.setdefault("evidence/EVIDENCE_SHEET.tsv", []).append(
            ch / "evidence" / "evidence" / "EVIDENCE_SHEET.tsv"
        )
    out = []
    for name, files in sorted(sources.items()):
        if len(files) != len(chunks):
            raise InputError(f"{name}: present in {len(files)} of {len(chunks)} chunks")
        header, rows = None, []
        for k, f in enumerate(files):
            lines = f.read_text(encoding="utf-8").splitlines()
            if header is None:
                header = lines[0]
            elif lines[0] != header:
                raise InputError(f"{name}: header of {f} differs from the first chunk")
            for i, line in enumerate(lines[1:]):
                sid = line.split("\t", 1)[0]
                if sid not in order:
                    raise InputError(f"{name}: a row of {f} has a sample outside the sheet")
                rows.append((order[sid], k, i, line))
        rows.sort()
        text = header + "\n" + "".join(r[3] + "\n" for r in rows)
        dest = outdir / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(text, encoding="utf-8")
        out.append({"table": name, "rows": len(rows), "sha256": hashlib.sha256(text.encode()).hexdigest()})
    return out


def run_chunks(
    args: argparse.Namespace,
    profile: dict[str, Any],
    identity: Any,
    argv: Sequence[str],
    excl: ExclusionList,
    hold: HoldSheets,
    up: UpstreamSheet | None,
) -> int:
    from ..cli import _resolve

    sheet = _checked_sheet(args, excl, hold, up)
    config, _, _ = _resolve(args, profile)
    jobs = int(config.value("run.jobs"))
    host = capacity.host_snapshot()
    cap, _ = capacity.thread_cap(config, host)
    n = max(1, int(args.chunks))
    # automatic threads (run.threads 0) are chosen here for all chunks; every chunk gets the number
    threads_source = capacity.resolve_threads(config, cap, n * jobs)
    threads = int(config.value("run.threads"))
    if n * jobs * threads > cap:
        raise ConfigError(
            f"chunks x jobs x threads = {n} x {jobs} x {threads} = {n * jobs * threads} exceeds the "
            f"thread cap {cap}; lower --chunks, --jobs or --threads, leave --threads out (automatic), "
            "or set run.max_threads"
        )
    outdir = args.outdir.absolute()
    restart = bool(getattr(args, "restart", False))
    if restart and args.resume:
        raise ConfigError("--resume and --restart exclude each other")
    if outdir.exists() and any(outdir.iterdir()):  # v2.0.1 (§97): continue, --resume or --restart
        if not ((outdir / "chunks").is_dir() or (outdir / "provenance" / "batch_run.json").is_file()):
            raise ConfigError(f"{outdir} is not empty and not a batch-run output folder; use a new folder")
        if restart:
            from ..outdir import move_aside

            moved = move_aside(outdir)  # nothing is removed
            print(f"--restart: the earlier results were moved to {moved}", file=sys.stderr)
        # otherwise every chunk process decides for its folders (same settings and inputs, or --resume)
    parts = split_chunks(sheet.sample_ids, n)
    chunk_dirs = [outdir / "chunks" / f"c{k + 1:02d}" for k in range(len(parts))]
    for d, ids in zip(chunk_dirs, parts, strict=True):
        _write_sheet(d / "sheet.tsv", sheet, ids)
    mod = profile["assay"]["command"]
    cmd_base = [sys.executable, *(["-B"] if sys.flags.dont_write_bytecode else []), "-m", mod]
    common = _child_args(args, jobs, threads)
    with ThreadPoolExecutor(max_workers=len(chunk_dirs)) as pool:
        recs = list(pool.map(lambda d: _run_chunk(cmd_base, d, args, common), chunk_dirs))
    failed = [r for r in recs if r.get("evidence") != 0 or r.get("interpret") != 0]
    order = {s: i for i, s in enumerate(sorted(sheet.sample_ids))}
    tables = [] if failed else _merge(outdir, args.batch, chunk_dirs, order)
    rec = {
        "schema": "gma.batch_run.v1",
        "argv": list(argv),
        "engine": identity.record(),
        "samplesheet": {"path": str(sheet.path), "sha256": _sha256(sheet.path), "rows": len(sheet.rows)},
        "chunks": [
            {**r, "samples": len(p), "folder": str(d)}
            for r, p, d in zip(recs, parts, chunk_dirs, strict=True)
        ],
        "jobs_per_chunk": jobs,
        "threads_per_sample": threads,
        "threads_source": threads_source,
        "thread_cap": cap,
        "exclusion_list": excl.record(),
        "hold_sheets": hold.record(),
        "upstream_sheet": None if up is None else up.record(),
        "merged_tables": tables,
        "status": "failed" if failed else "completed",
    }
    (outdir / "provenance").mkdir(parents=True, exist_ok=True)
    (outdir / "provenance" / "batch_run.json").write_text(json.dumps(rec, indent=1, sort_keys=True) + "\n")
    if failed:
        print(
            f"ERROR: {len(failed)} chunk(s) failed: "
            + ", ".join(
                f"{r['chunk']} (evidence {r.get('evidence')}, interpret {r.get('interpret', '-')})"
                for r in failed
            ),
            file=sys.stderr,
        )
        return 1
    return 0
