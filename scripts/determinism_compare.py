#!/usr/bin/env python3
"""Determinism check of GMA v2.1 (docs/plans/V2_1_DETERMINISM_CHECK.md): the same inputs run twice (and once
with other --jobs / --threads) give the same outputs.

Usage: determinism_compare.py OUT_DIR A=<root> B=<root> [C=<root> ...]
Each root holds one folder per run case (for example wgs_run, hyb_run, amp_run, wgs_interpret, wgs_batch,
h1_mixed) = the output folder of that case. Every case folder of A is compared with the folder of the same
name in each other root. Files are listed with their raw and normalised SHA-256 (rules of the v2.0
determinism gate, upstream determinism gate specification v1 N0-N11, extended for v2.1):
    N0  a path component logs/, provenance/, tmp/ or attempts/, or a file timing.tsv / *.timing.tsv: excluded
    N1  *.bam: byte; else 'samtools view -h --no-PG' without @PG lines
    N2  *.bai, *.csi: byte when the BAM bytes are equal; else not compared
    N3  *.fastq.gz, *.fq.gz: the decompressed content
    N4  *.vcf, *.vcf.gz, *.bcf, *.tbi: byte
    N5  *.stats: lines starting with '#' removed
    N6  *.out (markdup statistics): the line starting with 'COMMAND:' removed
    N8  *.depth: first line removed when it starts with '#CHROM'
    N9  *_fastqc.zip: not compared
    N11 everything else: byte
    N12a chunks/<cNN>/log_*.txt (batch-run chunk console logs: times, paths): excluded (procedure 3, PI
    11-30 pm 5)
    N12b EVIDENCE_SHEET.tsv (batch interpretation sheet; its 'evidence' field holds the absolute archive
    path):
         compared after the case output folder path is replaced by '<OUTDIR>' (procedure 3, PI 11-30 pm 5)
Judgement files (10_Judgement/*, <batch>.drug_calls.tsv, <batch>.variants.tsv, <batch>.gDST_summary.tsv,
<batch>.provenance.tsv) must be byte-identical: a judgement file equal only after normalisation fails.
Result per case and pair: PASS when no file differs and none is missing. Writes FILES_<root>.tsv, COMPARE.tsv,
SUMMARY.tsv and GATE_SUMMARY.txt (DETERMINISM=PASS|FAIL) in OUT_DIR. No sample IDs are printed; the tables
hold relative paths (keep OUT_DIR outside the repository)."""

from __future__ import annotations

import gzip
import hashlib
import os
import re
import subprocess
import sys
from pathlib import Path

EXCLUDED_DIRS = {"logs", "provenance", "tmp", "attempts"}
JUDGEMENT_SUFFIXES = (".drug_calls.tsv", ".variants.tsv", ".gDST_summary.tsv", ".provenance.tsv")


def sha_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def rule(rel: str) -> str:
    parts = rel.split("/")
    name = parts[-1]
    if EXCLUDED_DIRS.intersection(parts[:-1]) or name == "timing.tsv" or name.endswith(".timing.tsv"):
        return "N0"
    if name.endswith(".bam"):
        return "N1"
    if name.endswith((".bai", ".csi")):
        return "N2"
    if name.endswith((".fastq.gz", ".fq.gz")):
        return "N3"
    if name.endswith((".vcf", ".vcf.gz", ".bcf", ".tbi")):
        return "N4"
    if name.endswith(".stats"):
        return "N5"
    if name.endswith(".out"):
        return "N6"
    if name.endswith("_fastqc.zip"):
        return "N9"
    if name.endswith(".depth"):
        return "N8"
    if len(parts) >= 3 and parts[-3] == "chunks" and re.fullmatch(r"c\d+", parts[-2]) \
            and name.startswith("log_") and name.endswith(".txt"):
        return "N12a"
    if name == "EVIDENCE_SHEET.tsv":
        return "N12b"
    return "N11"


def is_judgement(rel: str) -> bool:
    parts = rel.split("/")
    return "10_Judgement" in parts[:-1] or (len(parts) == 1 and parts[0].endswith(JUDGEMENT_SUFFIXES))


def normalized(p: Path, r: str, case_root: Path | None = None) -> str:
    if r in ("N0", "N9", "N12a"):
        return "-"
    if r == "N12b" and case_root is not None:
        return sha_bytes(p.read_bytes().replace(str(case_root).encode(), b"<OUTDIR>"))
    if r == "N3":
        h = hashlib.sha256()
        with gzip.open(p, "rb") as f:
            for blk in iter(lambda: f.read(1 << 20), b""):
                h.update(blk)
        return h.hexdigest()
    if r == "N1":
        env = {**os.environ, "OMP_NUM_THREADS": "1"}
        cp = subprocess.run(["samtools", "view", "-h", "--no-PG", str(p)], capture_output=True, env=env,
                            check=True)
        kept = [ln + b"\n" for ln in cp.stdout.split(b"\n") if ln and not ln.startswith(b"@PG")]
        return sha_bytes(b"".join(kept))
    if r == "N5":
        lines = p.read_bytes().splitlines(keepends=True)
        return sha_bytes(b"".join(ln for ln in lines if not ln.startswith(b"#")))
    if r == "N6":
        return sha_bytes(b"".join(ln for ln in p.read_bytes().splitlines(keepends=True)
                                  if not ln.startswith(b"COMMAND:")))
    if r == "N8":
        lines = p.read_bytes().splitlines(keepends=True)
        return sha_bytes(b"".join(lines[1:] if lines and lines[0].startswith(b"#CHROM") else lines))
    return sha_file(p)


def list_files(root: Path) -> dict[str, tuple[str, str, int, str]]:
    out = {}
    for p in sorted(x for x in root.rglob("*") if x.is_file() and not x.is_symlink()):
        rel = p.relative_to(root).as_posix()
        r = rule(rel)
        out[rel] = (r, sha_file(p), p.stat().st_size, normalized(p, r, root))
    return out


def classify(rel: str, a: tuple | None, o: tuple | None, bams: tuple[dict, dict]) -> str:
    if a is None or o is None:
        return "MISSING"
    r = a[0]
    if r == "N9":
        return "NOT_COMPARED_N9"
    if a[1] == o[1]:
        return "SAME"
    if r == "N2":
        bam = rel[: -len(".bai")] if rel.endswith(".bai") else rel[: -len(".csi")]
        ba, bo = bams[0].get(bam), bams[1].get(bam)
        if ba is not None and bo is not None and ba[1] != bo[1]:
            return "NOT_COMPARED_N2"
        return "DIFF"
    if a[3] == o[3] and not is_judgement(rel):
        return f"SAME_AFTER_{r}"
    return "DIFF"


def main(argv: list[str]) -> int:
    if len(argv) < 3 or any("=" not in a for a in argv[1:]):
        print(__doc__, file=sys.stderr)
        return 2
    out = Path(argv[0])
    roots = dict(a.split("=", 1) for a in argv[1:])
    names = list(roots)
    out.mkdir(parents=True, exist_ok=True)
    cases = sorted(p.name for p in Path(roots[names[0]]).iterdir() if p.is_dir())
    files: dict[str, dict[str, dict]] = {n: {} for n in names}
    for n in names:
        with (out / f"FILES_{n}.tsv").open("w") as h:
            h.write("case\trelpath\tbytes\tsha256\trule\tnormalized_sha256\n")
            for c in cases:
                root = Path(roots[n]) / c
                files[n][c] = list_files(root) if root.is_dir() else {}
                for rel, (r, raw, size, norm) in files[n][c].items():
                    h.write(f"{c}\t{rel}\t{size}\t{raw}\t{r}\t{norm}\n")
    summary = []
    with (out / "COMPARE.tsv").open("w") as h:
        h.write("case\tpair\trelpath\trule\tjudgement\tresult\n")
        for c in cases:
            for other in names[1:]:
                fa, fo = files[names[0]][c], files[other][c]
                keys = sorted(k for k in set(fa) | set(fo)
                              if (fa.get(k) or fo.get(k))[0] not in ("N0", "N12a"))
                counts = {"SAME": 0, "SAME_AFTER": 0, "NOT_COMPARED": 0, "DIFF": 0, "MISSING": 0}
                for k in keys:
                    res = classify(k, fa.get(k), fo.get(k), (fa, fo))
                    key = res.split("_AFTER")[0] + ("_AFTER" if "_AFTER" in res else "")
                    key = "NOT_COMPARED" if res.startswith("NOT_COMPARED") else key
                    counts[key] += 1
                    r = (fa.get(k) or fo.get(k))[0]
                    judged = "yes" if is_judgement(k) else "no"
                    h.write(f"{c}\t{names[0]}-{other}\t{k}\t{r}\t{judged}\t{res}\n")
                ok = counts["DIFF"] == 0 and counts["MISSING"] == 0 and len(keys) > 0
                summary.append((c, f"{names[0]}-{other}", len(keys), counts["SAME"], counts["SAME_AFTER"],
                                counts["NOT_COMPARED"], counts["DIFF"], counts["MISSING"],
                                "PASS" if ok else "FAIL"))
    with (out / "SUMMARY.tsv").open("w") as h:
        h.write("case\tpair\tfiles_compared\tsame\tsame_after_normalization\tnot_compared\tdiffer\tmissing\tresult\n")
        h.writelines("\t".join(str(x) for x in row) + "\n" for row in summary)
    by_case: dict[str, bool] = {}
    for row in summary:
        by_case[row[0]] = by_case.get(row[0], True) and row[-1] == "PASS"
    gate = "PASS" if by_case and all(by_case.values()) else "FAIL"
    (out / "GATE_SUMMARY.txt").write_text(f"DETERMINISM={gate}\n" + "".join(
        f"{c}={'PASS' if ok else 'FAIL'}\n" for c, ok in sorted(by_case.items())))
    print((out / "SUMMARY.tsv").read_text() + (out / "GATE_SUMMARY.txt").read_text(), end="")
    return 0 if gate == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
