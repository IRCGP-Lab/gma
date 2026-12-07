"""Large deletions (DECISIONS §75; gma_rdb rules/large_deletion_genes.tsv).

Detection, WGS and Hyb (port of v1 make_variants_WGS_v1.5.py detect_large_deletions on the
16 genes of the table): `samtools depth -a` over the gene +-5 kb; a run of at least
large_deletion.min_length (50) consecutive positions with depth <= large_deletion.max_depth
(10) that overlaps the gene body is a deletion region. Gene coordinates: gma_rdb
regions/gene_regions.tsv (body); genes outside the WHO gene list (thyA) from the body rows of
regions/drug_assessability_<assay>_whov3_tbp_lit.tsv.

Judgement per gene with a region:
  whole body deleted and who_lof_rule = yes  WHO v3 LoF rule: R (rules/lof_rules.tsv grade),
                                             evidence WHO v3, both modes
  v2.1 partial deletion of a who_lof_rule = yes gene (PI 11-30 pm 3 decision; note 'Partial deletion
  detected: <gene> <start>-<end>[,...]' in both modes):
    whov3_tbp_lit  region on a base of the start codon (start_lost): WHO v3 LoF rule (R, evidence WHO v3);
                   else call_if_partial (R, evidence Literature) as in v2.0
    whov3          no call of its own (lof_partial). Per drug (drug_calls, set by the judgement stage): when
                   the drug's F13 result is 'Not assessable (low depth)' because of the deletion
                   (interpret.judge_stages.low_depth_from_deletion), R by the WHO v3 LoF rule if the region is
                   on the start codon, else U; otherwise the drug keeps its result (S, U, R, or low depth
                   from other positions) with the note only (v2.0: 'Reference only' note)
  The frame is not judged from the region length: the region bounds are those of the depth run (depth <=
  large_deletion.max_depth), not breakpoints (breakpoint-level deletions: v2.2 candidate). A frameshift
  indel called by v1 is judged by the variant rules as before.
  Only a definite deletion (PI 11-30 pm 5; definite_deletion) gets this rule and the note: the median depth
  of its region positions is at most the sample median depth (5_QC/<s>.sample_depth.tsv median_depth: WGS the
  genome, Hyb the target) x large_deletion.partial_max_depth_ratio (0.1). Another partial deletion of a LoF
  gene, or one of a sample without a median depth, keeps the v2.0 rule (whov3: reference only, so the drug
  can stay 'Not assessable (low depth)'; whov3_tbp_lit: literature R).
  gene without the WHO LoF rule              call_if_partial (R / U), evidence Literature, only in
                                             whov3_tbp_lit; reference only in whov3
  Rv0678 region reaching mmpS5 / mmpL5       not R (note)
  pepQ                                       note 'Low evidence'
A deletion call (R or U) of a drug comes before its low-depth result (judge.calls).
Amp: no deletion call. A region inside the assay target -> 'Amplicon dropout: <gene>,
deletion not excluded' and the drugs are Not assessable (low depth).
Amp, v2.1 E8 (PI 11-29; amplicon_dropouts): the same note for any gene of the Amp whov3 manifest (not only
the 16 genes of the table) with a run of at least large_deletion.min_length consecutive targeted positions
whose F13 depth (primer-trimmed DP, 9_Assessability position depth) is at or below
interpretation.low_depth_min_dp_Amp (the positions that are not assessable), when another targeted position
of that gene is above it (a gene without any assessable position is low coverage, not a dropout). One
amplicon lost in the tiling, or a deletion that leaves background reads above 10, is reported; no new value.
"""

from __future__ import annotations

import csv
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

from .rdb import Rdb

CHROM = "NC_000962.3"
FLANK = 5000
MMPL5_GENES = ("mmpS5", "mmpL5")


@dataclass
class GeneSpan:
    gene: str
    locus_tag: str
    start: int
    end: int
    strand: str = ""  # '+' / '-' (gma_rdb gene_regions.tsv); '' for genes from the literature manifest


PARTIAL_NOTE = "Partial deletion detected: {gene} {regions}"  # v2.1 (PI 11-30)
# v2.2 registration 3.2: the classes of a resolved deletion relative to its gene, and the R12 note
START_CODON, FRAMESHIFT, IN_FRAME = "start codon", "frameshift", "in-frame"
PAST_3PRIME, OUTSIDE_GENE = "past 3′ end", "outside the gene body"
LINEAGE_ASSOCIATED_NOTE = "Lineage-associated deletion: not used for R"
# R15 (registration draft 4): the breakpoint rule changes calls only in a sample with a determined main
# lineage (and WHO depth QC PASS for WGS); otherwise the v2.1 calls stay with this note
SAMPLE_CONDITION_NOTE = "Breakpoints not used for the call ({reason})"
# 3.10 (registration draft 5): a deletion R withheld in a sample below the depth QC
DEPTH_QC_NOTE = "Deletion not used for R: sample depth QC not passed (median {median}x, {rate}% ≥20x)"
LINEAGE_NOT_DETERMINED, WHO_QC_NOT_PASSED = "lineage not determined", "WHO depth QC not passed"


def region_median_depth(depth: dict[int, int], regs: list[tuple[int, int]]) -> float:
    """Median depth over the positions of the regions (absent positions count 0, as low_runs)."""
    vals = sorted(depth.get(q, 0) for a, b in regs for q in range(a, b + 1))
    n = len(vals)
    if n == 0:
        return 0.0
    return float(vals[n // 2]) if n % 2 else (vals[n // 2 - 1] + vals[n // 2]) / 2


def definite_deletion(depth: dict[int, int], regs: list[tuple[int, int]], sample_median: float | None,
                      ratio: float) -> bool:
    """v2.1 (PI 11-30 pm 5): the region median depth is <= the sample median depth x ratio (no sample median:
    not definite)."""
    return sample_median is not None and region_median_depth(depth, regs) <= sample_median * ratio


def start_codon_deleted(g: GeneSpan, regs: list[tuple[int, int]]) -> bool:
    """v2.1 (PI 11-30 pm 3): a region overlaps a base of the start codon of the gene (strand of
    gene_regions.tsv; False without a strand)."""
    if g.strand not in ("+", "-"):
        return False
    lo, hi = (g.start, g.start + 2) if g.strand == "+" else (g.end - 2, g.end)
    return any(a <= hi and b >= lo for a, b in regs)


@dataclass
class Deletion:
    gene: str
    regions: list[tuple[int, int]]
    whole: bool
    drugs: list[str]
    call: str               # R / U / '' (no call in this mode)
    evidence: str
    notes: list[str] = field(default_factory=list)
    reference_only: bool = False
    locus_tag: str = ""     # genes outside the large-deletion table (v2.1 E8 amplicon dropout)
    # v2.1 (PI 11-30 pm 3): whov3 partial deletion of a WHO LoF gene, judged per drug
    lof_partial: bool = False
    start_lost: bool = False
    lof_r: bool = False     # the WHO LoF rule gives R (grade 1-2 for the gene's drugs)
    drug_calls: dict[str, str] = field(default_factory=dict)  # parent drug -> R / U (v2.2 also S)
    definite_partial: bool = False  # a definite partial deletion of a WHO LoF gene (the note is written)
    # v2.2 registration 3.2: the per-drug calls a row that is R by a variant keeps (v2.1 calls with R12);
    # None = drug_calls. Such a row is out of the breakpoint rule's range: its Mutation list stays as in
    # v2.1.
    r_row_calls: dict[str, str] | None = None
    drug_notes: dict[str, list[str]] = field(default_factory=dict)  # v2.2 3.10: notes of one (parent) drug

    def text(self) -> str:
        return f"{self.gene}(" + ",".join(f"{a}-{b}" for a, b in self.regions) + ")"

    def _calls(self, r_row: bool) -> dict[str, str]:
        return self.r_row_calls if (r_row and self.r_row_calls is not None) else self.drug_calls

    def call_for(self, drug: str, r_row: bool = False) -> str:
        """The call of this deletion for a parent drug code (a per-drug call of a whov3 LoF partial deletion,
        else the gene call). r_row: the drug is R by a variant (v2.2 registration 3.2: not in the range)."""
        return self._calls(r_row).get(drug, "") if self.lof_partial else self.call

    def evidence_for(self, drug: str, r_row: bool = False) -> str:
        if self.lof_partial:
            return "WHO v3" if self._calls(r_row).get(drug) == "R" else "-"
        return self.evidence


def gene_spans(rdb: Rdb, assay: str) -> dict[str, GeneSpan]:
    spans: dict[str, GeneSpan] = {}
    with (rdb.root / "regions/gene_regions.tsv").open(encoding="utf-8", newline="") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            spans[r["gene"]] = GeneSpan(r["gene"], r["locus_tag"], int(r["left"]), int(r["right"]),
                                        r.get("strand", ""))
    lit = rdb.root / f"regions/drug_assessability_{assay}_whov3_tbp_lit.tsv"
    with lit.open(encoding="utf-8", newline="") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            if r["gene"] not in spans and r["part"] == "body":
                spans[r["gene"]] = GeneSpan(r["gene"], r["locus_tag"], int(r["start"]), int(r["end"]))
    return spans


def windows_bed(rdb: Rdb, assay: str, path: Path) -> list[GeneSpan]:
    spans = gene_spans(rdb, assay)
    genes = [spans[r["gene"]] for r in rdb.large_deletion]
    with path.open("w", encoding="utf-8") as h:
        for g in sorted(genes, key=lambda g: g.start):
            h.write(f"{CHROM}\t{max(0, g.start - 1 - FLANK)}\t{g.end + FLANK}\n")
    return genes


def depth_argv(bed: Path, bam: Path) -> list:
    return ["samtools", "depth", "-a", "-b", bed, bam]


def parse_depth(path: Path) -> dict[int, int]:
    out = {}
    with path.open(encoding="utf-8") as h:
        for line in h:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3:
                out[int(f[1])] = int(f[2])
    return out


def low_runs(depth: dict[int, int], start: int, end: int, min_len: int, max_depth: int
             ) -> list[tuple[int, int]]:
    """Runs (v1 rule) of positions start..end with depth <= max_depth and length >= min_len;
    positions absent from the depth table count as depth 0 (samtools depth -a writes all)."""
    runs, cur = [], None
    for p in range(start, end + 1):
        if depth.get(p, 0) <= max_depth:
            cur = [p, p] if cur is None else [cur[0], p]
        else:
            if cur and cur[1] - cur[0] + 1 >= min_len:
                runs.append((cur[0], cur[1]))
            cur = None
    if cur and cur[1] - cur[0] + 1 >= min_len:
        runs.append((cur[0], cur[1]))
    return runs


def target_intervals(manifest: Path) -> list[tuple[int, int]]:
    """Positions of the assay target: drug_assessability rows minus their uncovered intervals."""
    covered: set[int] = set()
    with manifest.open(encoding="utf-8", newline="") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            unc = set()
            for part in filter(None, r["uncovered_intervals"].split(";")):
                if part == "-":
                    continue
                a, _, b = part.partition("-")
                unc.update(range(int(a), int(b) + 1))
            covered.update(p for p in range(int(r["start"]), int(r["end"]) + 1) if p not in unc)
    out: list[tuple[int, int]] = []
    for p in sorted(covered):
        if out and p == out[-1][1] + 1:
            out[-1] = (out[-1][0], p)
        else:
            out.append((p, p))
    return out


def detect(rdb: Rdb, assay: str, depth: dict[int, int], min_len: int, max_depth: int,
           targets: list[tuple[int, int]] | None = None) -> dict[str, list[tuple[int, int]]]:
    """Low-depth regions per gene. With targets (Amp), only targeted positions are judged: a
    position outside the target ends a run."""
    spans = gene_spans(rdb, assay)
    tset = None if targets is None else {p for a, b in targets for p in range(a, b + 1)}
    out = {}
    for row in rdb.large_deletion:
        g = spans[row["gene"]]
        lo, hi = max(1, g.start - FLANK), g.end + FLANK
        if tset is None:
            runs = low_runs(depth, lo, hi, min_len, max_depth)
        else:
            masked = {q: (depth.get(q, 0) if q in tset else max_depth + 1) for q in range(lo, hi + 1)}
            runs = low_runs(masked, lo, hi, min_len, max_depth)
        regs = [(a, b) for a, b in runs if a <= g.end and b >= g.start]
        if regs:
            out[row["gene"]] = regs
    return out


def judge(rdb: Rdb, assay: str, mode: str, found: dict[str, list[tuple[int, int]]],
          targets: list[tuple[int, int]] | None = None,
          definite: Callable[[list[tuple[int, int]]], bool] | None = None) -> list[Deletion]:
    """definite: regions -> a definite deletion (definite_deletion with the sample depth; PI 11-30 pm 5);
    None =
    every partial deletion is definite."""
    spans = gene_spans(rdb, assay)
    out = []
    for row in rdb.large_deletion:
        regs = found.get(row["gene"])
        if not regs:
            continue
        g = spans[row["gene"]]
        drugs = row["drugs"].split(",")
        whole = any(a <= g.start and b >= g.end for a, b in regs)
        if assay == "Amp":
            out.append(Deletion(row["gene"], regs, whole, drugs, "", "",
                                [f"Amplicon dropout: {row['gene']}, deletion not excluded"]))
            continue
        notes = []
        if row["gene"] == "Rv0678" and any(
                a <= spans[m].end and b >= spans[m].start for m in MMPL5_GENES for a, b in regs):
            out.append(Deletion(row["gene"], regs, whole, drugs, "", "",
                                ["Deletion extends into mmpS5/mmpL5: not R (efflux pump lost)"]))
            continue
        if "Low evidence" in row["special"]:
            notes.append("Low evidence")
        # v2.1 partial-deletion rule only for a definite deletion of a LoF gene (PI 11-30 pm 5); definite
        # None:
        # every deletion is definite (callers without the sample depth, unit tests)
        lof_gene = row["who_lof_rule"] == "yes" and (whole or definite is None or definite(regs))
        start = not whole and start_codon_deleted(g, regs)
        grade = {rdb.lof[(row["gene"], d)]["assigned_grade"] for d in drugs if (row["gene"], d) in rdb.lof}
        lof_r = grade <= {"1", "2"}  # as v2.0 for the whole gene
        if not whole and lof_gene:  # v2.1 (PI 11-30): every definite partial deletion of a LoF gene is named
            notes.append(PARTIAL_NOTE.format(gene=row["gene"], regions=",".join(f"{a}-{b}" for a, b in regs)))
        if lof_gene and (whole or (start and mode in row["mode"].split(";"))):
            # whole gene (both modes); start codon in whov3_tbp_lit (PI 11-30 pm 3: WHO LoF rule)
            out.append(Deletion(row["gene"], regs, whole, drugs, "R" if lof_r else "", "WHO v3", notes,
                                definite_partial=not whole))
        elif lof_gene and mode not in row["mode"].split(";"):  # whov3: per drug (PI 11-30 pm 3)
            out.append(Deletion(row["gene"], regs, whole, drugs, "", "-", notes, lof_partial=True,
                                start_lost=start, lof_r=lof_r, definite_partial=True))
        elif mode in row["mode"].split(";"):
            if row["call_if_partial"] == "U":
                notes.append("Literature evidence insufficient for R")
            out.append(Deletion(row["gene"], regs, whole, drugs, row["call_if_partial"],
                                row["evidence_if_partial"], notes, definite_partial=lof_gene and not whole))
        else:
            out.append(Deletion(row["gene"], regs, whole, drugs, "", row["evidence_if_partial"],
                                notes + ["Reference only (not used in WHO v3 mode)"], reference_only=True))
    return out


def amplicon_dropouts(manifest: Path, depth: dict[int, int], at_or_below: int, min_len: int,
                      already: set[str]) -> list[Deletion]:
    """v2.1 E8 dropout notes of the Amp target (module text); genes in already (v1 rule) are left out."""
    genes: dict[str, dict] = {}
    with manifest.open(encoding="utf-8", newline="") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            g = genes.setdefault(r["gene"], {"lt": r["locus_tag"], "drugs": set(), "pos": set()})
            unc: set[int] = set()
            for part in filter(None, r["uncovered_intervals"].split(";")):
                if part == "-":
                    continue
                a, _, b = part.partition("-")
                unc.update(range(int(a), int(b) + 1))
            cov = {p for p in range(int(r["start"]), int(r["end"]) + 1) if p not in unc}
            if cov:
                g["drugs"].add(r["drug"])
                g["pos"] |= cov
    out = []
    for gene, g in sorted(genes.items(), key=lambda kv: (min(kv[1]["pos"], default=0), kv[0])):
        if gene in already or not g["pos"]:
            continue
        pos = sorted(g["pos"])
        if all(depth.get(p, 0) <= at_or_below for p in pos):
            continue  # no assessable position in the gene: low coverage, not a dropout
        runs: list[list[int]] = []  # consecutive targeted positions at or below the threshold
        for p in pos:
            if depth.get(p, 0) > at_or_below:
                continue
            if runs and runs[-1][1] == p - 1:  # the previous base was low and targeted
                runs[-1][1] = p
            else:
                runs.append([p, p])
        regs = [(a, b) for a, b in runs if b - a + 1 >= min_len]
        if regs:
            out.append(Deletion(gene, regs, False, sorted(g["drugs"]), "", "",
                                [f"Amplicon dropout: {gene}, deletion not excluded"], locus_tag=g["lt"]))
    return out


# ------------------------------------------------------------------------------- v2.2 registration 3.2
def junction_class(g: GeneSpan, start: int, end: int, net: int) -> str:
    """A resolved deletion start..end (net length) relative to gene g: start codon (a base of it deleted),
    past 3′ end (the deletion reaches beyond the 3′ end of the body: no frame), frameshift / in-frame (net
    length), or outside the gene body."""
    if end < g.start or start > g.end:
        return OUTSIDE_GENE
    if start_codon_deleted(g, [(start, end)]):
        return START_CODON
    if (g.strand == "+" and end > g.end) or (g.strand == "-" and start < g.start):
        return PAST_3PRIME
    return FRAMESHIFT if net % 3 else IN_FRAME


def breakpoint_tail(g: GeneSpan, bp) -> str:
    """The note text of one region's breakpoints (judge.breakpoints.Breakpoints)."""
    from .breakpoints import IS6110, RESOLVED
    if bp.status == IS6110:
        return "breakpoints unresolved (IS6110)"
    if bp.status != RESOLVED:
        return "breakpoints unresolved"
    j = bp.junction
    cls = junction_class(g, j.start, j.end, j.net)
    word = cls if cls in (PAST_3PRIME, OUTSIDE_GENE) else (FRAMESHIFT if j.net % 3 else IN_FRAME)
    size = (f"{j.net} bp" if not j.inserted
            else f"{j.net} bp net ({j.deleted} deleted, {len(j.inserted)} inserted)")
    return f"breakpoints {j.start}-{j.end}, {size}, {word}"


def read_lineage_associated(path: Path) -> dict[str, list[tuple[int, int]]]:
    """The pinned list of lineage-associated deletion intervals (columns gene, start, end; other columns are
    information only)."""
    out: dict[str, list[tuple[int, int]]] = {}
    with path.open(encoding="utf-8", newline="") as h:
        for r in csv.DictReader((x for x in h if not x.startswith("#")), delimiter="\t"):
            out.setdefault(r["gene"], []).append((int(r["start"]), int(r["end"])))
    return out


def lineage_associated(d: Deletion, intervals: dict[str, list[tuple[int, int]]], window: int) -> bool:
    """R12: a region of the deletion has both ends within window of a listed interval of its gene."""
    return any(abs(a - s) <= window and abs(b - e) <= window
               for a, b in d.regions for s, e in intervals.get(d.gene, []))
