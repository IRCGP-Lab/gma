"""Recall of the v1 calling block in the Group 1-2 windows (DECISIONS §85, F13 option D; WGS and Hyb).

The v1 launcher block "Variant calling" (gmawgs v1.1.7 / gmahyb v1.0.0, consequence=on) on the v1
BAM, kept for the windows (every WHO Group 1-2 row of gma_rdb regions/test_scope_group12_variants.tsv
+-5 kb, merged), with the pinned bcftools / bedtools (the v1 runtime has the same versions, 1.23 and
2.31.1):
  1. bcftools mpileup -B -d N -L N -f REF BAM over the whole reference, as v1 (bcftools indel
     likelihoods depend on the pileup region: a region-restricted pileup changed PL / QUAL of indel
     records); the pileup is then restricted to the windows +- MARGIN (bcftools view -R) for the
     two calls; per-site calling does not depend on the other sites
  2. high confidence: bcftools call --ploidy 1 -v -c; exclude 'QUAL <= q || DP <= d1 ||
     alt fraction < 0.75 || alt reads < 4'; adjacent SNVs merged (port of v1
     merge_vcf_Array_v1.2.py: an SNV at POS+1 of the previous record is appended to it, REF and
     ALT concatenated, the first record's other fields)
  3. low confidence: bcftools call --ploidy 1 -A -c; exclude 'alt reads < 4'; records inside
     WHODR_v2.bed (bedtools intersect -header), minus those overlapping a high-confidence record
     (bedtools intersect -v)
  4. high then low records, sorted by POS keeping the first record of a position (v1 'sort -k2,2n
     -u'); final filter: exclude 'DP <= d || alt fraction < f || alt reads < 4'
Two results from the same pileup: with the v1 DP conditions ('v1filters', for the check against
the v1 final VCF, §85 step 8 4-4) and without them ('nodp', the option D input). Values per assay
(V1_BLOCKS, v1 launcher text): WGS q 30, d1 30, d 30, f 0.01; Hyb q 100, d1 50, d 20, f 0.1;
mpileup -d/-L 8000. Candidates for option D: 'nodp' records overlapping a Group 1-2 position that
are not records of the v1 final VCF (the variants stage keeps their components that are not
components of v1 records and do not overlap or share a codon with them).
Records are kept when POS lies in a window (the margin keeps v1's adjacent-SNV merges and
low-confidence overlaps at the window edges). Output VCFs carry the header of the last bcftools step made
portable (portable_header: definitions kept, no paths, command lines or dates) so that equal inputs give
equal files and VCF readers accept them (v2.0.1; before, a fixed three-line header without the INFO /
FORMAT definitions, which `bcftools norm` refused: limitation L18).
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

CHROM = "NC_000962.3"
FLANK = 5000
MARGIN = 1000
ALT_FRACTION = "(DP4[2]+DP4[3])/(DP4[0]+DP4[1]+DP4[2]+DP4[3])"
ALT_READS = "(DP4[2]+DP4[3])"


@dataclass(frozen=True)
class Block:
    max_depth: int
    qual_max: int       # first filter 'QUAL <= q'
    first_dp_max: int   # first filter 'DP <= d1'
    final_dp_max: int   # final filter 'DP <= d' (= F13 low_depth_min_dp of the assay)
    final_min_vaf: str  # final filter alt fraction lower bound, as written in the v1 launcher
    # v1 constants of every block (v2.0.1: user keys upstream.call_*, call_block)
    first_min_vaf: str = "0.75"   # first filter alt fraction lower bound
    first_min_alt: int = 4        # first filter alt reads lower bound
    low_min_alt: int = 4          # low-confidence (-A) filter alt reads lower bound
    final_min_alt: int = 4        # final filter alt reads lower bound

    def first_filter(self, nodp: bool) -> str:
        dp = "" if nodp else f" || DP <= {self.first_dp_max}"
        return (f"QUAL <= {self.qual_max}{dp} || {ALT_FRACTION} < {self.first_min_vaf} || "
                f"{ALT_READS} < {self.first_min_alt}")

    def final_filter(self, nodp: bool) -> str:
        dp = "" if nodp else f"DP <= {self.final_dp_max} || "
        return f"{dp}{ALT_FRACTION} < {self.final_min_vaf} || {ALT_READS} < {self.final_min_alt}"

    def low_filter(self) -> str:
        return f"{ALT_READS} < {self.low_min_alt}"

    def filters(self) -> list:
        """The four v1 constants (stage parameter 'block_filters' of run's call stage, v2.0.1)."""
        return [self.first_min_vaf, self.first_min_alt, self.low_min_alt, self.final_min_alt]


V1_BLOCKS = {
    "WGS": Block(8000, 30, 30, 30, "0.01"),    # gmawgs v1.1.7
    "Hyb": Block(8000, 100, 50, 20, "0.1"),    # gmahyb v1.0.0
}
NALT_FILTER = f"{ALT_READS} < 4"

# v2.0.1 (§92 D4): the thresholds of the v1 calling block as user keys of `run` (assay defaults = the v1
# launcher values above and in upstream.ASSAYS; profiles); -K and mpileup -d/-L stay fixed.
CALL_KEYS = (
    "upstream.call_qual_cutoff",           # first filter: QUAL <= value excluded
    "upstream.call_dp_cutoff",             # first filter: DP <= value excluded
    "upstream.call_min_alt_fraction",      # first filter: alt fraction < value excluded
    "upstream.call_min_alt_reads",         # first filter: alt reads < value excluded
    "upstream.call_low_min_alt_reads",     # low-confidence calls (-A): alt reads < value excluded
    "upstream.call_final_dp_cutoff",       # final filter: DP <= value excluded
    "upstream.call_final_min_alt_fraction",  # final filter: alt fraction < value excluded
    "upstream.call_final_min_alt_reads",   # final filter: alt reads < value excluded
)


def number_text(x: float | int) -> str:
    """A threshold as written in a bcftools expression (0.01 -> '0.01'; the v1 launcher text)."""
    return repr(x) if isinstance(x, float) else str(x)


def call_block(config, max_depth: int) -> Block:
    """The calling block from the resolved configuration (upstream.call_* keys; mpileup -d/-L fixed)."""
    v = config.value
    return Block(max_depth, v("upstream.call_qual_cutoff"), v("upstream.call_dp_cutoff"),
                 v("upstream.call_final_dp_cutoff"), number_text(v("upstream.call_final_min_alt_fraction")),
                 number_text(v("upstream.call_min_alt_fraction")), v("upstream.call_min_alt_reads"),
                 v("upstream.call_low_min_alt_reads"), v("upstream.call_final_min_alt_reads"))
MODES = ("nodp", "v1filters")


def group12_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))


def windows(rows: list[dict[str, str]], flank: int = FLANK) -> list[tuple[int, int]]:
    iv = sorted((max(1, int(r["start"]) - flank), int(r["end"]) + flank) for r in rows)
    out: list[list[int]] = []
    for a, b in iv:
        if out and a <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [(a, b) for a, b in out]


def group12_positions(rows: list[dict[str, str]]) -> set[int]:
    return {p for r in rows for p in range(int(r["start"]), int(r["end"]) + 1)}


def regions_text(intervals: list[tuple[int, int]]) -> str:
    return "".join(f"{CHROM}\t{a}\t{b}\n" for a, b in intervals)


# ------------------------------------------------------------------------------------- commands
def mpileup_argv(block: Block, reference: Path, bam: Path, out: Path) -> list:
    """Whole-reference pileup (as v1)."""
    n = str(block.max_depth)
    return ["bcftools", "mpileup", "-B", "-d", n, "-L", n, "-f", reference, "-Ob", "-o", out, bam]


def index_argv(bcf: Path) -> list:
    return ["bcftools", "index", "-f", bcf]


def view_regions_argv(bcf: Path, regions: Path, out: Path) -> list:
    return ["bcftools", "view", "-R", regions, "-Ob", "-o", out, bcf]


def margin(intervals: list[tuple[int, int]], m: int = MARGIN) -> list[tuple[int, int]]:
    out: list[list[int]] = []
    for a, b in sorted((max(1, a - m), b + m) for a, b in intervals):
        if out and a <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [(a, b) for a, b in out]


def inside(body: list[str], intervals: list[tuple[int, int]]) -> list[str]:
    return [x for x in body if in_windows(int(x.split("\t")[1]), intervals)]


def call_argv(bcf: Path, out: Path, keep_alts: bool) -> list:
    return ["bcftools", "call", "-Ov", "--ploidy", "1", "-A" if keep_alts else "-v", "-c", "-o", out, bcf]


def view_exclude_argv(expr: str, src: Path, out: Path) -> list:
    return ["bcftools", "view", "-e", expr, "-Ov", "-o", out, src]


def intersect_argv(a: Path, b: Path, invert: bool) -> list:
    """bedtools intersect as v1: '-header -a A -b B' (inside) or '-v -a A -b B' (outside)."""
    return ["bedtools", "intersect", *(["-v"] if invert else ["-header"]), "-a", a, "-b", b]


# ------------------------------------------------------------------------------------- VCF text
def split_vcf(text: str) -> tuple[list[str], list[str]]:
    """(header lines, body lines), each line with its newline."""
    lines = text.splitlines(keepends=True)
    return [x for x in lines if x.startswith("#")], [x for x in lines if not x.startswith("#")]


def merge_adjacent_snvs(text: str) -> str:
    """Port of v1 merge_vcf_Array_v1.2.py (the header up to #CHROM is copied)."""
    out: list[str] = []
    started = False
    old: list[str] = []
    pos = -1
    for row in text.splitlines(keepends=True):
        new = row.split("\t")
        if not started:
            if row[:6] == "#CHROM":
                started = True
            out.append(row)
        elif len(new) >= 5:
            if pos + 1 == int(new[1]) and len(new[3]) == 1 and len(new[4]) == 1:
                pos += 1
                old[3] = old[3] + new[3]
                old[4] = old[4] + new[4]
            elif old:
                out.append("\t".join(old))
                pos = int(new[1])
                old = new[:]
            else:
                pos = int(new[1])
                old = new[:]
    if old:
        out.append("\t".join(old))
    return "".join(out)


def union_first_per_position(high_body: list[str], low_body: list[str]) -> list[str]:
    """v1 'sort -k2,2n -u' of the high then the low records: one record per position, the first."""
    seen: set[int] = set()
    out = []
    for line in sorted(high_body + low_body, key=lambda x: int(x.split("\t")[1])):  # stable
        p = int(line.split("\t")[1])
        if p not in seen:
            seen.add(p)
            out.append(line)
    return out


VARYING_HEADER = ("##bcftools", "##fileDate")  # command, version and date lines: paths and times


def portable_header(head: list[str], source: str) -> list[str]:
    """The header of a bcftools output with its definitions kept (FILTER, ALT, INFO, FORMAT, contig; bcftools
    and other readers need them), without the lines that differ between installations or runs
    (`##reference` keeps only the reference file name; `##bcftools*` command and version lines and
    `##fileDate` are dropped), and the `source` line after `##fileformat`."""
    out: list[str] = []
    for line in head:
        line = line if line.endswith("\n") else line + "\n"
        if line.startswith(VARYING_HEADER):
            continue
        if line.startswith("##reference="):
            line = "##reference=" + line.rstrip("\n").rsplit("/", 1)[-1].split("=", 1)[-1] + "\n"
        out.append(line)
        if line.startswith("##fileformat="):
            out.append(source)
    if source not in out:
        out = ["##fileformat=VCFv4.2\n", source, *out]
    return out


def canonical_vcf(body: list[str], head: list[str], assay: str, mode: str) -> str:
    """Recall VCF: the header of the last bcftools step of the recall (portable_header) and the records."""
    source = (f"##source=gma-core recall: v1 {assay} calling block in the Group 1-2 windows, {mode}\n")
    return "".join(portable_header(head, source) + body)


def record_key(line: str) -> tuple[int, str, str]:
    f = line.split("\t")
    return int(f[1]), f[3], f[4]


def candidates(nodp_body: list[str], v1_final: Path, g12: set[int]) -> list[str]:
    """'nodp' records overlapping a Group 1-2 position that are not records of the v1 final VCF."""
    _, v1_body = split_vcf(v1_final.read_text(encoding="utf-8"))
    v1 = {record_key(x) for x in v1_body}
    out = []
    for line in nodp_body:
        p, ref, alt = record_key(line)
        if (p, ref, alt) in v1:
            continue
        if any(q in g12 for q in range(p, p + len(ref))):
            out.append(line)
    return out


def info_dp(line: str) -> int:
    for kv in line.split("\t")[7].split(";"):
        if kv.startswith("DP="):
            return int(kv[3:])
    return 0


def variant_key(line: str) -> tuple:
    """Variant identity: position, alleles, QUAL, DP, DP4, sample column (INFO statistics such as
    BQBZ depend on the pileup region and are not part of it)."""
    f = line.rstrip("\n").split("\t")
    info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
    return (f[1], f[3], f[4], f[5], info.get("DP"), info.get("DP4"), f[9] if len(f) > 9 else "")


def in_windows(pos: int, win: list[tuple[int, int]]) -> bool:
    return any(a <= pos <= b for a, b in win)
