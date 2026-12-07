"""Low-depth assessability per drug (F13 stage 1; DECISIONS §72, §79).

Position sets per drug, from gma_rdb (WHO v3 tables; the judgement-mode
additions of whov3_tbp_lit are not part of this build):
  A set   every position of the Tier 1 rows (all roles) of
          regions/drug_assessability_<assay>_whov3.tsv, inside the assay target.
  B set   Group 1-2 variant positions, rule intervals (RRDR, rpoB codons
          426-452) and the CDS of LoF-rule genes: the rows of
          regions/test_scope_group12_variants.tsv (catalogue Group 1-2 of
          WHO v3 including the rule rows), inside the assay target. A drug
          with inherit_from in drugs.tsv (RPT, PTO, TRD) uses the B set of its
          parent. Large deletions are not depth-judged positions: rows of
          sequence-less WHO deletions (match/seqless_deletions.tsv, matched by
          reciprocal overlap) and the <gene>_deletion rule rows are left out of
          B; the large-deletion module judges them by its own criteria (§81).
          Positions only they cover are counted as b_large_deletion_excluded
          (e.g. 907 bp past the katG stop codon). Any other B position outside
          every drug_assessability row is counted as b_outside_regions.
  B+ core Group 1 variant positions (not rule rows) and the RRDR rule positions
          of the B set (b_critical).
  target  positions of the drug_assessability rows of the assay minus their
          uncovered_intervals; positions in uncovered_intervals are 'not
          targeted' and are not judged.

Depth of a position (3-1): INFO/DP of the non-indel record of the v1
variant-calling pileup, `bcftools mpileup -B -d N -L N -f <reference>` with
the v1 defaults otherwise (min MAPQ 0, min BQ 13, anomalous pairs skipped,
UNMAP/SECONDARY/QCFAIL/DUP skipped, overlap detection on); 0 when there is no
record. A position is below the threshold when depth <= the gma_rdb parameter
low_depth_min_dp_<assay> (rc3: WGS 30, Hyb 20, Amp 50; assessable when DP > value; v1
final filter; DECISIONS §81).

LoF genes (§84): per drug (B set of the parent for derived drugs), the genes of the Group 1-2 LoF
rule rows of regions/test_scope_group12_variants.tsv (level 'rule', variant '<gene>_LoF'; read
from the DB, not written in the code); positions = the rule row span (gene body) inside the
assay target. Counted below the threshold as the other sets.
LoF gene supplement (§84; rules B and B+, low_depth.lof_gene_max_fraction_below, default 0.50):
a drug is 'Not assessable (low depth)' when, for at least one of its LoF genes, the fraction of
positions below the threshold is >= the value (note 'LoF gene low depth: <gene> <below>/<n>');
an R call stands; a fraction > 0 and below the value keeps the 'Partial low depth' note. WGS: a
LoF gene with a large deletion is left out of this rule by the judgement (the large-deletion
module judges it).

Rules (low_depth.rule; §79, §81):
  A  not assessable when any A position is below the threshold
  B  not assessable when every B position is below; when some (not all) are
     below the call stands (S) with the note 'Partial low depth: <genes>'
  B+ as B, and also not assessable when any Group 1 or RRDR position (B+ core)
     is below (provisional rule of §81)
  C  not assessable when any B position is below
A drug whose set of the rule is empty in the assay target is 'Not targeted'.
An R call is kept whatever the depth elsewhere (decide(..., call="R")).
"""

from __future__ import annotations

import csv
import gzip
import io
import re
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path

from ..errors import InputError, ResourceError

CHROM = "NC_000962.3"
RULES = ("A", "B", "B+", "C")
ASSESSABLE = "Assessable"
NOT_ASSESSABLE = "Not assessable (low depth)"
NOT_TARGETED = "Not targeted"
PARTIAL_PREFIX = "Partial low depth: "
LOF_NOTE_PREFIX = "LoF gene low depth: "
LOF_RULES = ("B", "B+")
POSITION_SETS = "whov3"

ASSESSABILITY_FILE = "regions/drug_assessability_{assay}_whov3.tsv"
GROUP12_FILE = "regions/test_scope_group12_variants.tsv"
DRUGS_FILE = "drugs.tsv"
SEQLESS_FILE = "match/seqless_deletions.tsv"


def rule_column(rule: str) -> str:
    """Table column of a rule ('B+' -> 'rule_Bplus')."""
    return "rule_" + rule.replace("+", "plus")


# v2.1 E5 safeguard (PI 11-29 am 3, 2a): the assessable threshold of a sample is never below the DP of the
# v1 calling block that made its calls: a position whose variant the call DP removed must not become
# assessable (false S). The floor is the final filter 'DP <= d' of the block (the high-confidence first
# filter 'DP <= d1' does not bind the low-confidence calls inside WHODR_v2, which get the final filter
# only). When the call DP is not known, the floor is the v1 launcher value of the assay (= the v2.0
# threshold, gma_rdb rc5): the threshold is not lowered.
V1_LAUNCHER_FINAL_DP = {"WGS": 30, "Hyb": 20, "Amp": 50}  # gmawgs v1.1.7, gmahyb v1.0.0, gmaamp v1 launchers
_FILTER_LINES = ("##bcftools_viewCommand=", "##bcftools_filterCommand=")
_EXPR = re.compile(r"""(?:^|\s)(-e|--exclude|-i|--include)(?:\s+|=)(?:'([^']*)'|"([^"]*)")""")
_DP = re.compile(r"(?<![\w/])(?:INFO/)?DP\s*(<=|<|>=|>)\s*(\d+)")


def v1_call_dp_cutoff(vcf: Path) -> int | None:
    """The final-filter DP of the calling block from a v1 VCF header: the DP clause of the last
    `##bcftools_viewCommand` / `##bcftools_filterCommand` line, as 'DP <= d excluded' (exclude 'DP < n'
    -> n - 1; include 'DP >= n' -> n - 1, 'DP > n' -> n). None when the file, the line or a single DP
    clause is missing (a gma-core `run` VCF has a portable header without command lines)."""
    if not vcf.is_file():
        return None
    last = None
    with vcf.open(encoding="utf-8", errors="replace") as h:
        for line in h:
            if not line.startswith("##"):
                break
            if line.startswith(_FILTER_LINES):
                last = line
    if last is None:
        return None
    m = _EXPR.search(last.split("=", 1)[1])
    if m is None:
        return None
    flag, expr = m.group(1), m.group(2) if m.group(2) is not None else m.group(3)
    found = _DP.findall(expr)
    if len(found) != 1:
        return None
    op, n = found[0][0], int(found[0][1])
    if flag in ("-e", "--exclude"):
        return {"<=": n, "<": n - 1}.get(op)
    return {">=": n - 1, ">": n}.get(op)

DRUG_TABLE_COLUMNS = [
    "sample_id", "drug", "b_set_from", "a_positions", "a_below", "a_fraction_below",
    "a_not_targeted", "b_positions", "b_below", "b_fraction_below", "b_not_targeted",
    "b_outside_regions", "b_large_deletion_excluded", "b_critical_positions", "b_critical_below",
    "b_genes_below", "lof_genes_below", "lof_genes_over", "rule_A", "rule_B", "rule_Bplus", "rule_C",
    "b_partial", "rule", "result", "note",
]


def rdb_inputs(rdb_dir: Path, assay: str) -> dict[str, Path]:
    return {"rdb_drug_assessability": rdb_dir / ASSESSABILITY_FILE.format(assay=assay),
            "rdb_group12_variants": rdb_dir / GROUP12_FILE,
            "rdb_drugs": rdb_dir / DRUGS_FILE,
            "rdb_seqless_deletions": rdb_dir / SEQLESS_FILE}


@dataclass(frozen=True)
class DrugSets:
    drug: str
    a: frozenset[int]
    b: dict[int, tuple[str, ...]]  # targeted B position -> genes (sorted)
    a_not_targeted: int
    b_not_targeted: int
    b_outside_regions: int
    b_from: str
    b_critical: frozenset[int] = frozenset()
    b_large_deletion_excluded: int = 0
    lof: tuple[tuple[str, frozenset[int]], ...] = ()  # (LoF gene, targeted gene-body positions)


def _read_tsv(path: Path) -> list[dict[str, str]]:
    try:
        with path.open(encoding="utf-8", newline="") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))
    except (OSError, UnicodeDecodeError) as exc:
        raise ResourceError(f"cannot read {path}: {exc}") from exc


def parse_intervals(text: str, where: str) -> list[tuple[int, int]]:
    """'a-b;c-d' (1-based, inclusive) -> [(a, b), (c, d)]; '' -> []."""
    out = []
    for part in filter(None, text.split(";")):
        start, sep, end = part.partition("-")
        if not sep or not start.isdigit() or not end.isdigit() or int(start) > int(end):
            raise ResourceError(f"{where}: malformed interval {part!r}")
        out.append((int(start), int(end)))
    return out


def load_position_sets(files: Mapping[str, Path]) -> dict[str, DrugSets]:
    """A and B position sets of every drug of the assay (keys: rdb_inputs names)."""
    rows = _read_tsv(files["rdb_drug_assessability"])
    targeted: set[int] = set()
    untargeted: set[int] = set()
    a_cov: dict[str, set[int]] = {}
    a_unc: dict[str, set[int]] = {}
    for i, row in enumerate(rows, start=2):
        where = f"{files['rdb_drug_assessability']}:{i}"
        try:
            start, end, tier = int(row["start"]), int(row["end"]), int(row["tier"])
        except (KeyError, ValueError) as exc:
            raise ResourceError(f"{where}: malformed row") from exc
        unc = {p for s, e in parse_intervals(row["uncovered_intervals"], where)
               for p in range(s, e + 1)}
        if not unc <= set(range(start, end + 1)):
            raise ResourceError(f"{where}: uncovered interval outside the row")
        cov = set(range(start, end + 1)) - unc
        targeted |= cov
        untargeted |= unc
        a_cov.setdefault(row["drug"], set())
        a_unc.setdefault(row["drug"], set())
        if tier == 1:
            a_cov[row["drug"]] |= cov
            a_unc[row["drug"]] |= unc
    if targeted & untargeted:
        raise ResourceError(f"{files['rdb_drug_assessability']}: positions both covered and "
                            "uncovered in different rows")
    parents = {r["code"]: r["inherit_from"] for r in _read_tsv(files["rdb_drugs"])}
    seqless = {r["who_name"] for r in _read_tsv(files["rdb_seqless_deletions"])}
    b_raw: dict[str, dict[int, set[str]]] = {}
    b_core: dict[str, set[int]] = {}
    large_del: dict[str, set[int]] = {}
    lof_genes: dict[str, dict[str, set[int]]] = {}
    for i, row in enumerate(_read_tsv(files["rdb_group12_variants"]), start=2):
        if row["group"] not in ("1", "2"):
            raise ResourceError(f"{files['rdb_group12_variants']}:{i}: group {row['group']}")
        span = range(int(row["start"]), int(row["end"]) + 1)
        is_rule = row["level"] == "rule"
        if (is_rule and row["variant"].endswith("_deletion")) or row["variant"] in seqless:
            large_del.setdefault(row["drug"], set()).update(span)
            continue
        genes = b_raw.setdefault(row["drug"], {})
        for p in span:
            genes.setdefault(p, set()).add(row["gene"])
        if (row["group"] == "1" and not is_rule) or (is_rule and row["variant"] == "RRDR"):
            b_core.setdefault(row["drug"], set()).update(span)
        if is_rule and row["variant"] == f"{row['gene']}_LoF":
            lof_genes.setdefault(row["drug"], {}).setdefault(row["gene"], set()).update(span)
    out: dict[str, DrugSets] = {}
    for drug in sorted(a_cov):
        b_from = drug if drug in b_raw else parents.get(drug, "")
        raw = b_raw.get(b_from, {})
        b = {p: tuple(sorted(g)) for p, g in sorted(raw.items()) if p in targeted}
        out[drug] = DrugSets(drug=drug, a=frozenset(a_cov[drug]), b=b,
                             a_not_targeted=len(a_unc[drug] - a_cov[drug]),
                             b_not_targeted=sum(1 for p in raw if p in untargeted),
                             b_outside_regions=sum(1 for p in raw
                                                   if p not in targeted and p not in untargeted),
                             b_from=b_from or "-",
                             b_critical=frozenset(p for p in b_core.get(b_from, set()) if p in b),
                             b_large_deletion_excluded=len(large_del.get(b_from, set()) - set(raw)),
                             lof=tuple((g, frozenset(q for q in ps if q in targeted))
                                       for g, ps in sorted(lof_genes.get(b_from, {}).items())))
    return out


def pileup_regions(sets: Iterable[DrugSets]) -> list[tuple[int, int]]:
    """Merged 1-based intervals covering every A and B position."""
    positions = sorted({p for s in sets for p in (*s.a, *s.b)})
    out: list[tuple[int, int]] = []
    for p in positions:
        if out and p == out[-1][1] + 1:
            out[-1] = (out[-1][0], p)
        else:
            out.append((p, p))
    return out


def regions_text(intervals: Iterable[tuple[int, int]]) -> str:
    return "".join(f"{CHROM}\t{s}\t{e}\n" for s, e in intervals)


QUERY_FORMAT = "%CHROM\\t%POS\\t%INFO/DP\\t%INFO/INDEL\\n"


def mpileup_argv(max_depth: int, reference: Path, regions: Path, bcf: Path, bam: Path) -> list:
    """The v1 variant-calling pileup (launcher: bcftools mpileup -B -d N -L N -f REF)."""
    n = str(max_depth)
    return ["bcftools", "mpileup", "-B", "-d", n, "-L", n, "-f", reference, "-R", regions,
            "-Ob", "-o", bcf, bam]


def query_argv(query: Path, bcf: Path) -> list:
    return ["bcftools", "query", "-f", QUERY_FORMAT, "-o", query, bcf]


def parse_query_records(path: Path) -> list[tuple[int, int, bool]]:
    """bcftools query output (QUERY_FORMAT) -> [(pos, INFO/DP, is_indel_record)]."""
    out = []
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise InputError(f"cannot read {path}: {exc}") from exc
    for lineno, line in enumerate(text.splitlines(), start=1):
        cells = line.split("\t")
        if len(cells) != 4 or cells[0] != CHROM or not cells[1].isdigit():
            raise InputError(f"unexpected bcftools query line: {path}:{lineno}")
        if cells[3] not in (".", "0", "1"):  # flag absent prints '.'
            raise InputError(f"unexpected INDEL flag: {path}:{lineno}")
        if not cells[2].isdigit():
            raise InputError(f"unexpected INFO/DP: {path}:{lineno}")
        out.append((int(cells[1]), int(cells[2]), cells[3] == "1"))
    return out


def parse_query(path: Path) -> dict[int, int]:
    """Depth of each position: INFO/DP of its non-indel record (the indel record is skipped)."""
    depth: dict[int, int] = {}
    for pos, dp, indel in parse_query_records(path):
        if not indel:
            depth.setdefault(pos, dp)
    return depth


def depth_table(positions: Iterable[int], depth: Mapping[int, int]) -> bytes:
    """Deterministic gzip of 'chrom pos depth' for every position (0 when no record)."""
    buf = io.StringIO()
    buf.write("chrom\tpos\tdepth\n")
    for p in sorted(set(positions)):
        buf.write(f"{CHROM}\t{p}\t{depth.get(p, 0)}\n")
    out = io.BytesIO()
    with gzip.GzipFile(fileobj=out, mode="wb", mtime=0, filename="") as handle:
        handle.write(buf.getvalue().encode("utf-8"))
    return out.getvalue()


def read_depth_table(path: Path) -> dict[int, int]:
    try:
        lines = gzip.decompress(path.read_bytes()).decode("utf-8").splitlines()
    except (OSError, EOFError, UnicodeDecodeError) as exc:
        raise InputError(f"cannot read depth table {path}: {exc}") from exc
    if not lines or lines[0] != "chrom\tpos\tdepth":
        raise InputError(f"malformed depth table {path}")
    out = {}
    for lineno, line in enumerate(lines[1:], start=2):
        cells = line.split("\t")
        if len(cells) != 3 or cells[0] != CHROM or not cells[1].isdigit() or not cells[2].isdigit():
            raise InputError(f"malformed depth table {path}:{lineno}")
        out[int(cells[1])] = int(cells[2])
    return out


@dataclass(frozen=True)
class DrugCounts:
    drug: str
    b_from: str
    a_positions: int
    a_below: int
    a_not_targeted: int
    b_positions: int
    b_below: int
    b_not_targeted: int
    b_outside_regions: int
    b_genes_below: tuple[tuple[str, int, int], ...]  # (gene, below, positions), genomic order
    b_critical_positions: int = 0
    b_critical_below: int = 0
    b_large_deletion_excluded: int = 0
    lof_genes_below: tuple[tuple[str, int, int], ...] = ()  # (LoF gene, below, positions)

    def lof_over(self, max_fraction: float | None) -> list[tuple[str, int, int]]:
        """LoF genes whose fraction of positions below the threshold is >= max_fraction."""
        if max_fraction is None:
            return []
        return [(g, b, n) for g, b, n in self.lof_genes_below if n and b / n >= max_fraction]

    def rule_value(self, rule: str) -> str:
        if rule == "A":
            if self.a_positions == 0:
                return NOT_TARGETED
            return NOT_ASSESSABLE if self.a_below > 0 else ASSESSABLE
        if rule not in ("B", "B+", "C"):
            raise ValueError(f"unknown low-depth rule {rule!r}")
        if self.b_positions == 0:
            return NOT_TARGETED
        if rule == "B":
            return NOT_ASSESSABLE if self.b_below == self.b_positions else ASSESSABLE
        if rule == "B+":
            all_low = self.b_below == self.b_positions
            return NOT_ASSESSABLE if all_low or self.b_critical_below > 0 else ASSESSABLE
        return NOT_ASSESSABLE if self.b_below > 0 else ASSESSABLE

    @property
    def b_partial(self) -> bool:
        return 0 < self.b_below < self.b_positions

    def partial_note(self) -> str:
        genes = [g for g, below, _ in self.b_genes_below if below > 0]
        return PARTIAL_PREFIX + ", ".join(genes)


def count_drug(sets: DrugSets, depth: Mapping[int, int], min_dp: int) -> DrugCounts:
    """Counts of positions below the threshold (depth <= min_dp; assessable when DP > min_dp)."""
    def below(p: int) -> bool:
        return depth.get(p, 0) <= min_dp

    per_gene: dict[str, list[int]] = {}
    order: dict[str, int] = {}
    for p, genes in sorted(sets.b.items()):
        for g in genes:
            order.setdefault(g, p)
            stats = per_gene.setdefault(g, [0, 0])
            stats[1] += 1
            stats[0] += below(p)
    return DrugCounts(
        drug=sets.drug, b_from=sets.b_from, a_positions=len(sets.a),
        a_below=sum(below(p) for p in sets.a), a_not_targeted=sets.a_not_targeted,
        b_positions=len(sets.b), b_below=sum(below(p) for p in sets.b),
        b_not_targeted=sets.b_not_targeted, b_outside_regions=sets.b_outside_regions,
        b_genes_below=tuple((g, per_gene[g][0], per_gene[g][1])
                            for g in sorted(per_gene, key=lambda g: (order[g], g))),
        b_critical_positions=len(sets.b_critical),
        b_critical_below=sum(below(p) for p in sets.b_critical),
        b_large_deletion_excluded=sets.b_large_deletion_excluded,
        lof_genes_below=tuple((g, sum(below(p) for p in ps), len(ps)) for g, ps in sets.lof),
    )


def lof_note(over: list[tuple[str, int, int]]) -> str:
    return LOF_NOTE_PREFIX + ", ".join(f"{g} {b}/{n}" for g, b, n in over)


def decide(counts: DrugCounts, rule: str, call: str | None = None,
           lof_max_fraction: float | None = None) -> tuple[str, str]:
    """Drug result under a rule: (value, note).

    call is the drug call of the variant interpretation (F9; None in this
    build, shown as 'Assessable'). An R call is kept whatever the depth
    elsewhere. Otherwise a drug that is not assessable under the rule gets
    NOT_ASSESSABLE; under rule B a partly low B set keeps the call (S) with the
    note 'Partial low depth: <genes>'.
    """
    if call == "R":
        return "R", ""
    value = counts.rule_value(rule)
    if value in (NOT_ASSESSABLE, NOT_TARGETED):
        return value, ""
    over = counts.lof_over(lof_max_fraction) if rule in LOF_RULES else []
    if over:
        return NOT_ASSESSABLE, lof_note(over)
    shown = call if call is not None else ASSESSABLE
    if rule in ("B", "B+") and counts.b_partial:
        return shown, counts.partial_note()
    return shown, ""


def _fraction(below: int, total: int) -> str:
    return f"{below / total:.4f}" if total else "-"


def drug_row(sample: str, counts: DrugCounts, rule: str, lof_max_fraction: float | None = None
             ) -> dict[str, str]:
    value, note = decide(counts, rule, lof_max_fraction=lof_max_fraction)
    over = counts.lof_over(lof_max_fraction) if rule in LOF_RULES else []
    return {
        "sample_id": sample, "drug": counts.drug, "b_set_from": counts.b_from,
        "a_positions": str(counts.a_positions), "a_below": str(counts.a_below),
        "a_fraction_below": _fraction(counts.a_below, counts.a_positions),
        "a_not_targeted": str(counts.a_not_targeted),
        "b_positions": str(counts.b_positions), "b_below": str(counts.b_below),
        "b_fraction_below": _fraction(counts.b_below, counts.b_positions),
        "b_not_targeted": str(counts.b_not_targeted),
        "b_outside_regions": str(counts.b_outside_regions),
        "b_large_deletion_excluded": str(counts.b_large_deletion_excluded),
        "b_critical_positions": str(counts.b_critical_positions),
        "b_critical_below": str(counts.b_critical_below),
        "b_genes_below": ",".join(f"{g}:{b}/{n}" for g, b, n in counts.b_genes_below if b) or "-",
        "lof_genes_below": ",".join(f"{g}:{b}/{n}" for g, b, n in counts.lof_genes_below) or "-",
        "lof_genes_over": ",".join(g for g, _, _ in over) or "-",
        "rule_A": counts.rule_value("A"), "rule_B": counts.rule_value("B"),
        "rule_Bplus": counts.rule_value("B+"), "rule_C": counts.rule_value("C"),
        "b_partial": "yes" if counts.b_partial else "no",
        "rule": rule, "result": value, "note": note or "-",
    }


def table_text(rows: Iterable[Mapping[str, str]]) -> str:
    lines = ["\t".join(DRUG_TABLE_COLUMNS)]
    for row in rows:
        lines.append("\t".join(row[c] for c in DRUG_TABLE_COLUMNS))
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# Amp effective depth: bases from primer sequences removed (DECISIONS §81)
# ---------------------------------------------------------------------------
def ampliconclip_argv(primer_bed: Path, bam: Path, out_bam: Path) -> list:
    """Soft-clip primer-derived bases at both read ends (reads starting in a primer region,
    +-5 bp tolerance), keeping every read; soft-clipped bases do not count in the pileup."""
    return ["samtools", "ampliconclip", "--soft-clip", "--both-ends", "--no-PG", "-b", primer_bed,
            "-o", out_bam, bam]


def sort_argv(bam: Path, out_bam: Path) -> list:
    return ["samtools", "sort", "--no-PG", "-o", out_bam, bam]


def index_argv(bam: Path) -> list:
    return ["samtools", "index", bam]
