"""Lineage caller on gma_ldb (v1 lineage_call_v1.3.py method, as the GMA database build
v2db/build/eval_lineage_caller.py) with abstention (DECISIONS §74, §83).

Input: marker calls `bcftools mpileup -B -d N -L N -f <ref> -R <markers> <bam> | bcftools call
--ploidy 1 -v -c` (the v1 unfiltered call set restricted to the marker positions) and the v1
depth table 5_QC/<s>_dup_removed.depth (samtools depth -aa). Sample allele per marker: first
base of the first ALT of the last VCF line at the position (non-ACGT -> N); no line and depth >=
min_depth -> H37Rv allele; depth < min_depth -> N. Score = 100 x matches / compared positions
(neither allele N); the first lineage in v1 order with the highest score wins; equal best and
second scores (> 0) -> '<best> (Tie with <second>)'.

Hierarchy (§84, development-stage adjustment of §83): the main lineage of a lineage is its top
ancestor in lineage_labels.tsv (parent column; lineage 1-8, Bovis, Caprae, Orygis).
  - markers used below the assay minimum -> 'Not determined (insufficient markers)' (§83)
  - main score gap = best score - highest score of a candidate with another main lineage;
    below lineage.min_main_score_gap, or 0 (tie with another main lineage) ->
    'Not determined (ambiguous: <best> vs <best candidate of another main lineage>)';
    v2.1 V21-01 T (PI 11-29): a tie of Bovis and Caprae only is decided by the sample allele at the
    Caprae marker L175 (the Caprae or the Bovis allele of lineage_labels.tsv; N or another base: no
    decision), recorded in tie_rule and the summary Note
  - otherwise Main_lineage = the main lineage of the best. Candidates that are ancestors or
    descendants of the best are not competitors (a sub-lineage sample also matches the markers of
    its ancestors): Sub_lineage is the caller result (as v1, '(Tie with ...)' included).
    Branch competitor = highest-scoring candidate with the main lineage of the best that is
    neither an ancestor nor a descendant of the best; candidates with score 0 are not counted
    (lineages without compared markers are not scored). Branch score gap = best - branch
    competitor; a tie or a gap below lineage.min_branch_score_gap lowers Sub_lineage to the
    nearest common ancestor of the two ('-' when that is the main lineage). No branch competitor:
    not lowered.
Columns: Lineage_second = highest-scoring candidate that is neither an ancestor nor a descendant
of the best (any main lineage), Lineage_score_gap = best - Lineage_second, Lineage_main_score_gap.
Minimums per assay, recorded before use (reports/lineage_threshold_v2/ main; reports/
lineage_threshold_v3/ branch).
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

INSUFFICIENT = "Not determined (insufficient markers)"


def _tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as h:
        return list(csv.DictReader(h, delimiter="\t", quoting=csv.QUOTE_NONE))


class Barcode:
    def __init__(self, ldb: Path, min_depth: int | None = None):
        mk = _tsv(Path(ldb) / "lineage_markers.tsv")
        if [int(r["marker_id"][1:]) for r in mk] != list(range(len(mk))):
            raise ValueError("lineage_markers.tsv: marker ids not in order")
        self.pos = [int(r["pos"]) for r in mk]
        self.ids = [r["marker_id"] for r in mk]
        self.ref = "".join(r["ref"] for r in mk)
        labs = sorted(_tsv(Path(ldb) / "lineage_labels.tsv"), key=lambda r: int(r["v1_order"]))
        self.db = [(r["lineage_id"], r["allele_string"]) for r in labs]
        self.parent = {r["lineage_id"]: r["parent"] for r in labs}
        if any(p and p not in self.parent for p in self.parent.values()):
            raise ValueError("lineage_labels.tsv: parent not in the table")
        if any(len(s) != len(mk) for _, s in self.db):
            raise ValueError("lineage_labels.tsv: allele string length differs from the markers")
        cp = {r["param"]: r["value"] for r in _tsv(Path(ldb) / "caller_params.tsv")}
        self.default_min_depth = int(cp["min_depth"])
        self.min_depth = self.default_min_depth if min_depth is None else int(min_depth)

    def regions_text(self) -> str:
        return "".join(f"NC_000962.3\t{p}\t{p}\n" for p in sorted(set(self.pos)))

    def sample_string(self, variants: dict[int, tuple[str, str]], depths: dict[int, int]) -> str:
        out = []
        for i, p in enumerate(self.pos):
            d = depths.get(p, 0)
            if d < self.min_depth:
                out.append("N")
            elif p in variants:
                alt = variants[p][1]
                b = alt[0] if alt else "N"
                out.append(b if b in "ACGT" else "N")
            else:
                out.append(self.ref[i])
        return "".join(out)

    def ancestors(self, lid: str) -> list[str]:
        """lid and its ancestors, nearest first."""
        out = [lid]
        while self.parent.get(out[-1]):
            out.append(self.parent[out[-1]])
        return out

    def main_of(self, lid: str) -> str:
        return self.ancestors(lid)[-1]

    def common_ancestor(self, a: str, b: str) -> str | None:
        anc_b = set(self.ancestors(b))
        return next((x for x in self.ancestors(a) if x in anc_b), None)

    def ranked(self, s: str) -> list[dict]:
        """Scored lineages, best first; equal scores in v1 order (the v1 best and second)."""
        out = []
        for order, (lid, seq) in enumerate(self.db):
            m = t = 0
            for a, b in zip(s, seq, strict=True):
                if a == "N" or b == "N":
                    continue
                t += 1
                m += a == b
            if t:
                out.append({"ID": lid, "score": 100.0 * m / t, "total": t, "order": order})
        return sorted(out, key=lambda r: (-r["score"], r["order"]))

    def score(self, s: str):
        r = self.ranked(s)
        best = r[0] if r else None
        second = r[1] if len(r) > 1 else None
        tie = bool(best and second and best["score"] == second["score"] and best["score"] > 0)
        return best, second, tie


def format_lineage(lid: str | None) -> tuple[str, str]:
    if lid is None:
        return "Unknown", "-"
    lid = lid.strip()
    if lid == "" or lid.lower() == "unknown":
        return "Unknown", "-"
    core = lid.split(" ")[0]
    if all(ch.isdigit() or ch == "." for ch in core):
        if "." in core:
            return f"lineage{core.split('.')[0]}", f"lineage{lid}"
        return f"lineage{core}", (f"lineage{lid}" if "Tie" in lid else "-")
    return f"lineage_{lid}", "-"


def label(lid: str) -> str:
    """Display label of a lineage id (v1 format of the deepest level)."""
    main, sub = format_lineage(lid)
    return sub if sub != "-" else main


@dataclass
class LineageCall:
    lineage_call: str       # v1 Lineage_call (with ' (Tie with ...)')
    best: str
    second: str             # Lineage_second: best non-lineal candidate (neither ancestor nor descendant)
    score: float | None
    second_score: float | None
    markers_used: int
    main_v1: str
    sub_v1: str
    main: str               # reported Main_lineage (abstention applied)
    sub: str
    status: str             # called / insufficient_markers / ambiguous / tie / no_call
    main_score_gap: float | None = None
    main_other: str = ""    # best candidate with another main lineage
    final: str = ""         # reported lineage id (lowered Sub, else the caller best)
    sub_lowered: str = ""   # '' / 'branch tie' / 'branch gap below minimum'
    ancestors_final: tuple[str, ...] = ()
    branch_other: str = ""  # branch competitor (same main lineage, other branch)
    branch_score_gap: float | None = None
    v1_second: str = ""     # second-ranked lineage of the caller (v1 Second_best)
    tie_rule: str = ""      # v2.1 V21-01 T: how a Bovis / Caprae tie was decided ('' when not)

    @property
    def gap(self) -> float | None:
        if self.score is None or self.second_score is None:
            return None
        return round(self.score - self.second_score, 6)

    def confirmed(self, lineage_id: str) -> bool:
        """Main lineage determined and the final lineage is lineage_id or below it (§84)."""
        return self.status == "called" and lineage_id in self.ancestors_final

    def fields(self) -> dict[str, str]:
        def f2(x: float | None) -> str:
            return "-" if x is None else f"{x:.2f}"
        return {"Main_lineage": self.main, "Sub_lineage": self.sub,
                "Lineage_score": f2(self.score),
                "Lineage_second": label(self.second) if self.second else "-",
                "Lineage_score_gap": f2(self.gap),
                "Lineage_main_score_gap": f2(self.main_score_gap),
                "Lineage_markers_used": str(self.markers_used)}


def non_lineal(bc: Barcode, ranked: list[dict], best: dict, same_main: bool) -> dict | None:
    """Highest-scoring candidate (score > 0) that is neither an ancestor nor a descendant of the
    best; same_main: only candidates with the main lineage of the best (branch competitor)."""
    anc = set(bc.ancestors(best["ID"]))
    main = bc.main_of(best["ID"])
    for r in ranked[1:]:
        if r["score"] <= 0 or r["ID"] in anc or best["ID"] in bc.ancestors(r["ID"]):
            continue
        if same_main and bc.main_of(r["ID"]) != main:
            continue
        return r
    return None


def parse_vcf(path: Path) -> dict[int, tuple[str, str]]:
    v = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            continue
        c = line.split("\t")
        if len(c) < 5:
            continue
        try:
            p = int(c[1])
        except ValueError:
            continue
        v[p] = (c[3].upper(), c[4].upper().split(",")[0])
    return v


def parse_depth(path: Path, keep: set[int]) -> dict[int, int]:
    d = {}
    with path.open(encoding="utf-8") as h:
        for line in h:
            c = line.rstrip("\n").split("\t")
            if len(c) < 3:
                continue
            try:
                p, x = int(c[1]), int(c[2])
            except ValueError:
                continue
            if p in keep:
                d[p] = x
    return d


CAPRAE_MARKER = "L175"  # v2.1 V21-01 T (PI 11-29): the gma_ldb marker of M. caprae (purM c.366T>C)


def bovis_caprae_pick(bc: Barcode, s: str, ranked: list[dict], best: dict) -> tuple[str, str] | None:
    """(main lineage, sample allele) when the best score is shared by Bovis and Caprae only and the sample
    allele at CAPRAE_MARKER is the Caprae or the Bovis allele of lineage_labels.tsv; None otherwise (N, other
    base, or another lineage in the tie). Three of the v1 'Bovis' markers are also carried by M. caprae, so a
    Caprae sample ties Bovis on the caller score (§73-4)."""
    tied = {bc.main_of(r["ID"]) for r in ranked if r["score"] == best["score"]}
    if tied != {"Bovis", "Caprae"}:
        return None
    if CAPRAE_MARKER not in bc.ids:
        return None
    i = bc.ids.index(CAPRAE_MARKER)
    alleles = dict(bc.db)
    a = s[i]
    if a == alleles["Caprae"][i] and a != alleles["Bovis"][i]:
        return "Caprae", a
    if a == alleles["Bovis"][i] and a != alleles["Caprae"][i]:
        return "Bovis", a
    return None


def call(bc: Barcode, variants, depths, min_markers: int | None, min_main_gap: float | None,
         min_branch_gap: float | None = None, caprae_tie: bool = True) -> LineageCall:
    """caprae_tie: lineage.caprae_tie_rule (v2.1 V21-01 T; false = the v2.0 tie)."""
    s = bc.sample_string(variants, depths)
    ranked = bc.ranked(s)
    if not ranked:
        return LineageCall("NA", "", "", None, None, 0, "Unknown", "-", "Unknown", "-", "no_call")
    best = ranked[0]
    v1_second = ranked[1] if len(ranked) > 1 else None
    tie = bool(v1_second and best["score"] == v1_second["score"] and best["score"] > 0)
    lid = best["ID"] + (f" (Tie with {v1_second['ID']})" if tie else "")
    main_v1, sub_v1 = format_lineage(lid)
    main_id = bc.main_of(best["ID"])
    other = next((r for r in ranked[1:] if bc.main_of(r["ID"]) != main_id), None)
    second = non_lineal(bc, ranked, best, same_main=False)
    branch = non_lineal(bc, ranked, best, same_main=True)
    lc = LineageCall(lid, best["ID"], second["ID"] if second else "", best["score"],
                     second["score"] if second else None, best["total"], main_v1, sub_v1, main_v1,
                     sub_v1, "called",
                     main_score_gap=round(best["score"] - other["score"], 6) if other else None,
                     main_other=other["ID"] if other else "",
                     branch_other=branch["ID"] if branch else "",
                     branch_score_gap=round(best["score"] - branch["score"], 6) if branch else None,
                     v1_second=v1_second["ID"] if v1_second else "")
    mg = lc.main_score_gap
    if min_markers is not None and best["total"] < min_markers:
        lc.main = lc.sub = INSUFFICIENT
        lc.status = "insufficient_markers"
        return lc
    if mg is not None and (mg == 0 or (min_main_gap is not None and mg < min_main_gap)):
        pick = bovis_caprae_pick(bc, s, ranked, best) if mg == 0 and caprae_tie else None
        if pick is not None:  # v2.1 V21-01 T: the Bovis / Caprae tie is decided by the Caprae marker
            dec = next(r for r in ranked if bc.main_of(r["ID"]) == pick[0])
            lc.final = dec["ID"]
            lc.ancestors_final = tuple(bc.ancestors(dec["ID"]))
            lc.main, lc.sub = format_lineage(pick[0])[0], format_lineage(dec["ID"])[1]
            lc.tie_rule = f"Bovis/Caprae tie decided by marker {CAPRAE_MARKER} ({pick[1]}): {pick[0]}"
            return lc
        lc.main = lc.sub = f"Not determined (ambiguous: {label(best['ID'])} vs {label(other['ID'])})"
        lc.status = "tie" if mg == 0 else "ambiguous"
        return lc
    bg = lc.branch_score_gap
    final, sub = best["ID"], sub_v1
    if branch is not None and (bg == 0 or (min_branch_gap is not None and bg < min_branch_gap)):
        final = bc.common_ancestor(best["ID"], branch["ID"]) or main_id
        sub = format_lineage(final)[1]
        lc.sub_lowered = "branch tie" if bg == 0 else "branch gap below minimum"
    lc.final = final
    lc.ancestors_final = tuple(bc.ancestors(final))
    lc.main = format_lineage(main_id)[0]
    lc.sub = sub
    return lc


def mpileup_argv(max_depth: int, reference: Path, regions: Path, bam: Path, out_bcf: Path) -> list:
    """v1 call set at the marker positions, step 1 (bcftools mpileup as the v1 launchers)."""
    return ["bcftools", "mpileup", "-B", "-d", str(max_depth), "-L", str(max_depth), "-Ob",
            "-f", reference, "-R", regions, "-o", out_bcf, bam]


def call_argv(in_bcf: Path, out_vcf: Path) -> list:
    """Step 2: bcftools call --ploidy 1 -v -c (v1 unfiltered call set)."""
    return ["bcftools", "call", "-Ov", "--ploidy", "1", "-v", "-c", "-o", out_vcf, in_bcf]


# ---------------------------------------------------------------------------------------------------------
# MTBC mixed-lineage note (§87 criteria, §91 two markers; §92 draft output rule 4: computed in the lineage
# stage and written to the summary Note in every mode, no longer in Species_note)
# ---------------------------------------------------------------------------------------------------------
MIXED_LINEAGE_MAX_DEPTH = 100000  # bcftools mpileup -d of the allele counts (the species-module value)


def marker_ad_argv(reference: Path, regions: Path, bam: Path, out_bcf: Path) -> list:
    """Allele counts at the marker positions: bcftools mpileup -B -d 100000 -a AD (no -L, no call)."""
    return ["bcftools", "mpileup", "-B", "-d", str(MIXED_LINEAGE_MAX_DEPTH), "-a", "AD", "-R", regions,
            "-f", reference, "-Ob", "-o", out_bcf, bam]


def marker_ad_query_argv(in_bcf: Path) -> list:
    """'<POS>\\t<AD>' per pileup line (stdout; stored as <s>.lineage_marker_ad.tsv by the evidence layer)."""
    return ["bcftools", "query", "-f", "%POS\t[%AD]\n", in_bcf]


def mixed_lineage_counts(ad_text: str, min_depth: int, min_minor: float) -> tuple[int, int]:
    """(markers with depth >= min_depth, of them with a second allele fraction >= min_minor)."""
    deep = mixed = 0
    for line in ad_text.splitlines():
        if not line.strip():
            continue
        _pos, ad = line.split("\t")
        counts = sorted((int(x) for x in ad.split(",") if x.isdigit()), reverse=True)
        total = sum(counts)
        if total >= min_depth:
            deep += 1
            if len(counts) > 1 and counts[1] / total >= min_minor:
                mixed += 1
    return deep, mixed


def mixed_lineage_note(deep: int, mixed: int, min_markers: int, min_depth: int, min_minor: float) -> str:
    """'Possible mixed lineage (<m> of <d> lineage markers with a minor allele >= <x>% at depth >= <n>x)' or
    '-' (fewer than min_markers markers)."""
    if mixed < min_markers:
        return "-"
    return (f"Possible mixed lineage ({mixed} of {deep} lineage markers with a minor allele "
            f">= {min_minor * 100:g}% at depth >= {min_depth}x)")
