#!/usr/bin/env python3
"""Add the bcftools header definitions to GMA v2.0 VCF files (v2.0 limitation; fixed in v2.0.1).

GMA v2.0 writes the final VCF (6_Variant_Call/<s>_filtered.vcf) and the recall VCFs
(6_Variant_Call/<s>.recall_*.vcf) with a fixed header (##fileformat, ##contig, ##source, #CHROM): the
##FILTER, ##ALT, ##INFO and ##FORMAT definitions of bcftools are missing, so tools that check the header
(for example `bcftools norm`) refuse the files. This script adds the missing definitions from a definition
file (default: vcf_header_definitions_v2_0.txt next to this script: the 26 lines that bcftools 1.23 writes
for the v2.0 calling block, the same for WGS, Hyb and Amp). It needs no intermediate file of the run, so it
works on runs whose intermediate files were removed (--keep-intermediates audit or minimal).

- Header lines already in the file are kept as they are, in their order. Only definitions whose (kind, ID)
  is missing are added, in the order of the definition file, just before the #CHROM line. A file that
  already has every definition (a v1 VCF, a v2.0.1 VCF) is copied unchanged.
- Records (every line after #CHROM) are copied byte for byte. The SHA-256 of the record bytes is computed
  from the input and from the written output and must be equal.
- Every INFO and FORMAT key used in the records, every FILTER value other than PASS and every symbolic ALT
  must be defined in the new header; otherwise the file is not written (exit 1).
- Input files are never changed. Outputs go to --outdir; an existing output is not overwritten.
- Plain-text VCF only (the engine writes plain text); a .gz input is refused.
Standard library only (Python >= 3.10); runs no program. Record: <outdir>/HEADER_RESTORE.tsv (one row per
file: input, output, SHA-256 of input, output and records, number of lines added, status).
Exit 0 = every file written and checked, 1 = a file failed a check, 2 = usage error.
Usage:
    python3 -B scripts/restore_vcf_header_definitions.py --outdir OUT VCF [VCF ...]
    python3 -B scripts/restore_vcf_header_definitions.py --outdir OUT --run-folder RUN_FOLDER
--run-folder takes every *.vcf in any 6_Variant_Call folder under RUN_FOLDER and keeps its path relative to
RUN_FOLDER under OUT.
"""

from __future__ import annotations

import argparse
import hashlib
import os
import re
import sys
from pathlib import Path

DEFINITIONS = Path(__file__).resolve().parent / "vcf_header_definitions_v2_0.txt"
KINDS = ("FILTER", "ALT", "INFO", "FORMAT")
DEF_RE = re.compile(rb"^##(FILTER|ALT|INFO|FORMAT)=<ID=([^,>]+)[,>]")
RECORD = "HEADER_RESTORE.tsv"
COLUMNS = ("input", "output", "input_sha256", "output_sha256", "records_sha256", "lines_added", "status")


class CheckError(Exception):
    pass


def read_definitions(path: Path) -> list[tuple[tuple[str, str], bytes]]:
    out = []
    for line in path.read_bytes().splitlines(keepends=True):
        if not line.strip():
            continue
        m = DEF_RE.match(line)
        if m is None:
            raise CheckError(f"{path}: not a ##FILTER/##ALT/##INFO/##FORMAT line: {line[:60]!r}")
        out.append(
            ((m.group(1).decode(), m.group(2).decode()), line if line.endswith(b"\n") else line + b"\n")
        )
    if not out:
        raise CheckError(f"{path}: no definition line")
    return out


def split_vcf(data: bytes, name: str) -> tuple[list[bytes], bytes]:
    """(header lines with their line ends, record bytes). The header ends with the #CHROM line."""
    head: list[bytes] = []
    pos = 0
    while pos < len(data):
        end = data.find(b"\n", pos)
        end = len(data) if end < 0 else end + 1
        line = data[pos:end]
        if not line.startswith(b"#"):
            raise CheckError(f"{name}: no #CHROM line before the first record")
        head.append(line)
        pos = end
        if line.startswith(b"#CHROM"):
            if not head[0].startswith(b"##fileformat="):
                raise CheckError(f"{name}: the first line is not ##fileformat")
            return head, data[pos:]
    raise CheckError(f"{name}: no #CHROM line")


def used_keys(records: bytes) -> set[tuple[str, str]]:
    used: set[tuple[str, str]] = set()
    for line in records.splitlines():
        if not line or line.startswith(b"#"):
            continue
        f = line.split(b"\t")
        if len(f) < 8:
            raise CheckError(f"record with {len(f)} columns: {line[:60]!r}")
        if f[6] not in (b".", b"PASS"):
            used.update(("FILTER", x.decode()) for x in f[6].split(b";"))
        for alt in f[4].split(b","):
            if alt.startswith(b"<") and alt.endswith(b">"):
                used.add(("ALT", alt[1:-1].decode()))
        if f[7] != b".":
            used.update(("INFO", x.split(b"=", 1)[0].decode()) for x in f[7].split(b";"))
        if len(f) > 8 and f[8] != b".":
            used.update(("FORMAT", x.decode()) for x in f[8].split(b":"))
    return used


def restore(data: bytes, definitions: list[tuple[tuple[str, str], bytes]], name: str) -> tuple[bytes, int]:
    head, records = split_vcf(data, name)
    have = {(m.group(1).decode(), m.group(2).decode()) for m in map(DEF_RE.match, head) if m}
    add = [line for key, line in definitions if key not in have]
    defined = have | {key for key, _ in definitions}
    missing = sorted(used_keys(records) - defined)
    if missing:
        raise CheckError(f"{name}: used but not defined: " + ", ".join(f"{k}/{i}" for k, i in missing))
    return b"".join(head[:-1] + add + head[-1:]) + records, len(add)


def records_sha256(data: bytes, name: str) -> str:
    return hashlib.sha256(split_vcf(data, name)[1]).hexdigest()


def inputs_of(args: argparse.Namespace) -> list[tuple[Path, Path]]:
    """[(input, output path relative to --outdir)]."""
    if args.run_folder is not None:
        root = args.run_folder
        files = sorted(p for p in root.glob("**/6_Variant_Call/*.vcf") if p.is_file())
        return [(p, p.relative_to(root)) for p in files]
    names = [Path(p.name) for p in args.vcf]
    if len(set(names)) != len(names):
        raise CheckError("two inputs have the same file name; use --run-folder or separate --outdir")
    return list(zip(args.vcf, names, strict=True))


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("vcf", type=Path, nargs="*", help="plain-text VCF files")
    ap.add_argument("--run-folder", type=Path, help="a GMA v2.0 run folder (every 6_Variant_Call/*.vcf)")
    ap.add_argument("--outdir", type=Path, required=True, help="output folder (new files only)")
    ap.add_argument("--definitions", type=Path, default=DEFINITIONS, help=f"default: {DEFINITIONS.name}")
    args = ap.parse_args(argv)
    if bool(args.vcf) == (args.run_folder is not None):
        ap.error("give VCF files or --run-folder (one of the two)")
    try:
        definitions = read_definitions(args.definitions)
        jobs = inputs_of(args)
    except (CheckError, OSError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 2
    if not jobs:
        print("error: no VCF file found", file=sys.stderr)
        return 2
    outdir = args.outdir
    for src, rel in jobs:
        dst = outdir / rel
        if src.suffix == ".gz":
            print(f"error: {src}: compressed VCF; decompress it first (bgzip -d)", file=sys.stderr)
            return 2
        if dst.exists() or (dst.parent.exists() and os.path.samefile(dst.parent, src.parent)):
            print(f"error: {dst}: exists or is in the input folder; choose a new --outdir", file=sys.stderr)
            return 2
    defs_sha = hashlib.sha256(args.definitions.read_bytes()).hexdigest()
    rows: list[tuple[str, ...]] = []
    failed = 0
    for src, rel in jobs:
        dst = outdir / rel
        data = src.read_bytes()
        row = [str(src), str(dst), hashlib.sha256(data).hexdigest(), "", "", "", ""]
        try:
            new, added = restore(data, definitions, str(src))
            dst.parent.mkdir(parents=True, exist_ok=True)
            tmp = dst.with_name(dst.name + ".part")
            tmp.write_bytes(new)
            written = tmp.read_bytes()
            before, after = records_sha256(data, str(src)), records_sha256(written, str(tmp))
            if before != after:
                tmp.unlink()
                raise CheckError(f"{src}: records changed (SHA-256 {before} -> {after})")
            tmp.rename(dst)
            row[3:] = [hashlib.sha256(written).hexdigest(), after, str(added), "OK"]
        except (CheckError, OSError) as e:
            failed += 1
            row[6] = f"FAILED: {e}"
            print(f"error: {e}", file=sys.stderr)
        rows.append(tuple(row))
    outdir.mkdir(parents=True, exist_ok=True)
    with (outdir / RECORD).open("w", encoding="utf-8") as h:
        h.write(f"# definitions={args.definitions} sha256={defs_sha}\n")
        h.write("\t".join(COLUMNS) + "\n")
        h.writelines("\t".join(r) + "\n" for r in rows)
    print(f"{len(rows) - failed}/{len(rows)} files OK; record {outdir / RECORD}", file=sys.stderr)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
