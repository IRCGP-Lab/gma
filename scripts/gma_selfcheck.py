#!/usr/bin/env python3
"""GMA v2 install self-check with a known answer (installer step S6). No sample
data is shipped: the reads are simulated at check time from the bundled H37Rv reference with two catalogue Group 1
mutations put in, so the expected calls are known.

  rpoB c.1349C>T p.Ser450Leu  (NC_000962.3:761155 C>T)  -> RIF R (RPT follows)
  katG c.944G>C  p.Ser315Thr  (NC_000962.3:2155168 C>G, minus strand) -> INH R
The reference bases are checked before the change (a wrong coordinate stops the check).

Per assay (wrapper `run --mode whov3`, defaults otherwise):
  Hyb  reads from the capture BED regions (+-150 bp), 150x, 2x150, fragment 350 +- 50
  Amp  read pairs that span each amplicon from its forward primer start to its reverse primer end (amp_primers.bed;
       fragment = amplicon, read length = min(300, amplicon) as the panel's 2x300 MiSeq reads; amplicons 220-375 bp),
       300x. (First drafts used the inserts without primers and 150 bp reads; the middle of 350-375 bp amplicons
       then had no read and RRDR positions were at depth 0.)
  WGS  only with --wgs (needs the Kraken2 standard DB of the WGS profile): whole genome 25x, 2x150
wgsim 1.23 of the engine environment, -e 0.001 -r 0 -R 0, fixed seeds, base qualities Q40.
Pass per assay: the run exits 0; Species_call is M. tuberculosis; RIF R with rpoB_p.Ser450Leu and INH R with
katG_p.Ser315Thr in the summary; no other drug is R. Results in <out>/SELFCHECK.tsv; exit 0 only when every assay run
passes.
Hyb and Amp need the assay pack (2.2.1; <resources>/gma_assay_pack_<version>/, given on request): the capture BED
and the Amp primer BED are read from its design/ folder. Without the pack Hyb and Amp are not run; their rows say
NOT_INSTALLED "Hyb/Amp assay pack not installed" and do not count as failures (WGS is checked with --wgs).

usage: gma_selfcheck.py --resources <GMA_V2_RESOURCES> --out <dir> [--threads 4] [--assays Hyb,Amp] [--wgs]
       [--bin <env bin>]
"""
import argparse
import csv
import glob
import os
import random
import re
import subprocess
import sys

MUTS = (("rpoB", 761155, "C", "T", "RIF", "rpoB_p.Ser450Leu"), ("katG", 2155168, "C", "G", "INH", "katG_p.Ser315Thr"))
SEED = 20261203


def read_fasta(p):
    name, seq = None, []
    with open(p) as f:
        for ln in f:
            if ln.startswith(">"):
                name = ln[1:].split()[0]
            else:
                seq.append(ln.strip())
    return name, "".join(seq)


def write_fasta(p, recs):
    with open(p, "w") as f:
        for n, s in recs:
            f.write(f">{n}\n")
            for i in range(0, len(s), 80):
                f.write(s[i:i + 80] + "\n")


def bed(p):
    out = []
    with open(p) as f:
        for ln in f:
            if ln.strip() and not ln.startswith(("#", "track", "browser")):
                c = ln.split("\t")
                out.append((int(c[1]), int(c[2])))
    return out


def wgsim(bin_, fa, n, rl, d, s, seed, o1, o2):
    subprocess.run([os.path.join(bin_, "wgsim"), "-e", "0.001", "-r", "0", "-R", "0", "-X", "0", "-N", str(n),
                    "-1", str(rl), "-2", str(rl), "-d", str(d), "-s", str(s), "-S", str(seed), fa, o1, o2],
                   check=True, capture_output=True)


def q40(src, dst):
    with open(src) as fi, open(dst, "a") as fo:
        for i, ln in enumerate(fi):
            fo.write("I" * (len(ln) - 1) + "\n" if i % 4 == 3 else ln)
    os.remove(src)


def gzip_pair(base):
    for r in (1, 2):
        subprocess.run(["gzip", "-f", f"{base}_R{r}.fastq"], check=True)
    return f"{base}_R1.fastq.gz", f"{base}_R2.fastq.gz"


def find_pack(resources):
    """The assay pack folder of the resource root (gma_assay_pack_<x.y.z>, the highest version), or None."""
    found = []
    for m in glob.glob(os.path.join(resources, "gma_assay_pack_*", "MANIFEST.sha256")):
        v = re.fullmatch(r"gma_assay_pack_(\d+)\.(\d+)\.(\d+)", os.path.basename(os.path.dirname(m)))
        if v:
            found.append((tuple(int(x) for x in v.groups()), os.path.dirname(m)))
    return max(found)[1] if found else None


def simulate(assay, ref, pack, bin_, work):
    base = os.path.join(work, f"SELFCHECK-{assay}")
    for r in (1, 2):
        if os.path.exists(f"{base}_R{r}.fastq"):
            os.remove(f"{base}_R{r}.fastq")
    t1, t2 = base + ".t1", base + ".t2"
    if assay == "WGS":
        fa = os.path.join(work, "mutant.fa")
        wgsim(bin_, fa, int(25 * len(ref) / 300), 150, 350, 50, SEED, t1, t2)
        q40(t1, base + "_R1.fastq")
        q40(t2, base + "_R2.fastq")
        return gzip_pair(base)
    if assay == "Hyb":
        regs = [(max(0, a - 150), min(len(ref), b + 150)) for a, b in bed(os.path.join(pack, "design", "hyb_capture.bed"))]
        fa = os.path.join(work, "hyb_regions.fa")
        write_fasta(fa, [(f"r{i}", ref[a:b]) for i, (a, b) in enumerate(regs)])
        n = int(150 * sum(b - a for a, b in regs) / 300)
        wgsim(bin_, fa, n, 150, 350, 50, SEED + 1, t1, t2)
        q40(t1, base + "_R1.fastq")
        q40(t2, base + "_R2.fastq")
        return gzip_pair(base)
    span = {}
    with open(os.path.join(pack, "design", "amp_primers.bed")) as f:
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if len(c) < 4 or "|" not in c[3]:
                continue
            amp = c[3].split("|")[0]
            a0, b0 = span.get(amp, (10**9, 0))
            span[amp] = (min(a0, int(c[1])), max(b0, int(c[2])))
    regs = [span[k] for k in sorted(span)]
    for i, (a, b) in enumerate(regs):
        seq = ref[a:b]
        fa = os.path.join(work, f"amp_{i}.fa")
        write_fasta(fa, [(f"a{i}", seq)])
        rl = min(300, len(seq))
        wgsim(bin_, fa, 300 * len(seq) // (2 * rl) + 1, rl, len(seq), 0, SEED + 2 + i, t1, t2)
        q40(t1, base + "_R1.fastq")
        q40(t2, base + "_R2.fastq")
        os.remove(fa)
    return gzip_pair(base)


def check(assay, outdir):
    summ = glob.glob(os.path.join(outdir, "*.gDST_summary.tsv"))
    if not summ:
        return "FAIL", "no summary table"
    rows = list(csv.DictReader(open(summ[0], newline=""), delimiter="\t"))
    if len(rows) != 1:
        return "FAIL", f"{len(rows)} summary rows"
    r = rows[0]
    why = []
    if not r.get("Species_call", "").startswith("Mycobacterium tuberculosis"):
        why.append(f"Species_call {r.get('Species_call')}")
    want = {}
    for _, _, _, _, drug, name in MUTS:
        want[drug] = name
        if r.get(f"{drug}_gDST") != "R" or name not in r.get(f"{drug}_Mutation", ""):
            why.append(f"{drug} {r.get(f'{drug}_gDST')} {r.get(f'{drug}_Mutation')}")
    others = [c[:-5] for c in r if c.endswith("_gDST") and r[c] == "R" and c[:-5] not in want and c[:-5] != "RPT"]
    if others:
        why.append("other R: " + ",".join(others))
    return ("PASS" if not why else "FAIL"), "; ".join(why) or "RIF R rpoB_p.Ser450Leu, INH R katG_p.Ser315Thr, no other R"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resources", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--wgs", action="store_true")
    ap.add_argument("--assays", default="Hyb,Amp", help="comma list of Hyb, Amp (WGS with --wgs)")
    ap.add_argument("--bin", default=os.path.dirname(sys.executable))
    ap.add_argument("--max-threads", type=int, default=0,
                    help="> 0: add --set run.max_threads=N to the run (jobs 1 x threads; the engine's load-based "
                         "thread cap otherwise). 0 (default): no run.max_threads")
    a = ap.parse_args()
    work = os.path.join(a.out, "reads")
    os.makedirs(work, exist_ok=True)
    pack = find_pack(a.resources)
    refp = os.path.join(a.resources, "reference", "NC_000962.3", "NC_000962.3.fasta")
    name, ref = read_fasta(refp)
    seq = list(ref)
    for gene, pos, rb, ab, _, _ in MUTS:
        if seq[pos - 1] != rb:
            sys.exit(f"STOP: reference base at {pos} is {seq[pos - 1]}, expected {rb} ({gene})")
        seq[pos - 1] = ab
    mut = "".join(seq)
    write_fasta(os.path.join(work, "mutant.fa"), [(name, mut)])
    results = []
    panel = [x for x in a.assays.split(",") if x in ("Hyb", "Amp")]
    if pack is None:
        for assay in panel:
            results.append({"assay": assay, "result": "NOT_INSTALLED", "detail": "Hyb/Amp assay pack not installed"})
            print(assay, "NOT_INSTALLED", "Hyb/Amp assay pack not installed", flush=True)
        panel = []
    for assay in panel + (["WGS"] if a.wgs else []):
        r1, r2 = simulate(assay, mut, pack, a.bin, work)
        sheet = os.path.join(a.out, f"sheet_{assay}.tsv")
        with open(sheet, "w") as f:
            f.write(f"sample_id\tfastq_r1\tfastq_r2\nSELFCHECK-{assay}\t{r1}\t{r2}\n")
        outdir = os.path.join(a.out, f"run_{assay}")
        wrapper = os.path.join(a.bin, {"WGS": "gmawgs", "Hyb": "gmahyb", "Amp": "gmaamp"}[assay])
        with open(os.path.join(a.out, f"run_{assay}.log"), "w") as log:
            rc = subprocess.run([wrapper, "run", "--samplesheet", sheet, "--outdir", outdir, "--batch",
                                 f"SELFCHECK_{assay}", "--threads", str(a.threads), "--jobs", "1", "--mode", "whov3"]
                                + (["--set", f"run.max_threads={a.max_threads}"] if a.max_threads > 0 else []),
                                stdout=log, stderr=subprocess.STDOUT).returncode
        st, why = ("FAIL", f"run exit {rc}") if rc else check(assay, outdir)
        results.append({"assay": assay, "result": st, "detail": why})
        print(assay, st, why, flush=True)
    with open(os.path.join(a.out, "SELFCHECK.tsv"), "w") as f:
        f.write("assay\tresult\tdetail\n" + "".join(f"{r['assay']}\t{r['result']}\t{r['detail']}\n" for r in results))
    sys.exit(0 if all(r["result"] in ("PASS", "NOT_INSTALLED") for r in results) else 1)


if __name__ == "__main__":
    main()
