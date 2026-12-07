"""Hierarchical species report of the panels (v2.1, PI 11-29 3b; replaces the V21-03 pair-rule change).

From the primary loci of the locus tables (loci.tsv, locus_identity.tsv, locus_reads.tsv), one candidate per
level:
  group       the Species_group of a group-level call, else the smallest gma_sdb group holding the species
              candidate
  species     the species most often given by a locus with a species result (ties: higher top identity,
              then name); without one, the species of the top identity among the assessable primary loci
  subspecies  the subspecies / variant label of the species candidate most often given by a locus with a
              species result ('-' when none)
Evidence score of a candidate X at a level (a locus supports X when every taxon of its result lies inside X;
inside: group = a member species, or a gma_sdb group whose member species are all members of X (a group-level
locus result names its group, loci.judge_locus; read as the v2.0 call reads it, call._taxa_species; the group
X itself included; fix PI 12-01 am), species = the same species, subspecies = the same label):
  loci      primary loci that support X;  assessed  primary loci with a result (not not_assessable)
  margin    smallest, over the supporting loci, of best identity inside X - best identity outside X (top 5
            identities of the locus; '-' when no taxon outside X is among them)
  depth     smallest read-pair count of the supporting loci
  reads     read pairs in buckets inside X / read pairs of the supporting loci (group buckets count for the
            group level; 'ambiguous' counts for none)
  support_ratio  loci / assessed (0 when assessed is 0): the 'support' score of the species ROC analysis
            of the development set, with the same assessed loci (v2.1, PI 12-01 am: Hyb species criterion
            option 1)
Criteria per level: species.hierarchy_criteria_<level>, '<metric><op><value>' joined by ';' (metrics loci,
assessed, margin, depth, reads, support_ratio; op >= or >; a margin '-' meets any margin criterion). An empty
value means 'as v2.0': the level counts as met when the v2.0 call reaches it (A with a label -> subspecies,
A -> species, B -> group). All three empty (default) -> the call is the v2.0 call (no judgement change);
values from the development calibration and the PI. Otherwise the final level is the deepest level whose
candidate meets its criteria: subspecies / species -> category A, group -> category B; no level met while the
v2.0 call was A or B -> 'Mycobacterium sp.' (C) with the note 'Species criteria not met'.
Columns: Species_level (subspecies / species / group / genus / not determined), Species_level_score (the
score of the final level), Species_candidates (the deeper levels with their candidates and scores).
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from .loci import AMBIGUOUS, GROUP, NOT_ASSESSABLE, SPECIES
from .sdb import Sdb, species_part

LEVELS = ("group", "species", "subspecies")
METRICS = ("loci", "assessed", "margin", "depth", "reads", "support_ratio")
CRITERIA_NOT_MET = "Species criteria not met"
_CRIT = re.compile(r"^(" + "|".join(METRICS) + r")(>=|>)(-?\d+(?:\.\d+)?)$")


def parse_criteria(text: str) -> list[tuple[str, str, float]]:
    out = []
    for part in filter(None, (x.strip() for x in (text or "").split(";"))):
        m = _CRIT.match(part.replace(" ", ""))
        if m is None:
            raise ValueError(f"hierarchy criterion {part!r}: expected <metric>>=<value> with metric one of "
                             f"{', '.join(METRICS)}")
        out.append((m.group(1), m.group(2), float(m.group(3))))
    return out


@dataclass
class LevelScore:
    level: str
    name: str = "-"
    loci: int = 0
    assessed: int = 0
    margin: float | None = None
    depth: int | None = None
    reads: float | None = None
    met: bool = False

    @property
    def support_ratio(self) -> float:
        return self.loci / self.assessed if self.assessed else 0.0

    def text(self) -> str:
        if self.name == "-":
            return f"{self.level} -"
        m = "-" if self.margin is None else f"{self.margin:.3f}"
        d = "-" if self.depth is None else str(self.depth)
        r = "-" if self.reads is None else f"{self.reads:.3f}"
        return (f"{self.level} {self.name} (loci {self.loci}/{self.assessed}, margin {m}, depth {d}, "
                f"reads {r})")

    def meets(self, crit: list[tuple[str, str, float]]) -> bool:
        if self.name == "-" or self.loci == 0:
            return False
        for metric, op, value in crit:
            x = getattr(self, metric)
            if x is None:
                if metric == "margin":
                    continue
                return False
            if not (x >= value if op == ">=" else x > value):
                return False
        return True


@dataclass
class Hierarchy:
    scores: dict[str, LevelScore]
    level: str          # final level: subspecies / species / group / genus / not determined
    call: str
    category: str
    group: str
    note: str = ""

    def columns(self) -> dict[str, str]:
        deeper = LEVELS[LEVELS.index(self.level) + 1:] if self.level in LEVELS else LEVELS
        score = self.scores[self.level].text() if self.level in LEVELS else "-"
        cands = "; ".join(self.scores[x].text() for x in deeper if self.scores[x].name != "-")
        return {"Species_level": self.level, "Species_level_score": score, "Species_candidates": cands or "-"}

    def level_rows(self, criteria: dict[str, str]) -> list[dict[str, str]]:
        """One row per level (group, species, subspecies) for 11_Species/<s>.species_levels.tsv (v2.2 report
        layer): the candidate, its evidence score, the level criteria ('as v2.0' when empty), whether they are
        met and whether it is the final level. The values are those of the call above; nothing is decided
        here."""
        rows = []
        for lv in LEVELS:
            s = self.scores[lv]
            named = s.name != "-"
            rows.append({
                "level": lv,
                "candidate": s.name,
                "loci": str(s.loci) if named else "-",
                "assessed": str(s.assessed) if named else "-",
                "support_ratio": f"{s.support_ratio:.3f}" if named else "-",
                "margin": "-" if s.margin is None else f"{s.margin:.3f}",
                "depth": "-" if s.depth is None else str(s.depth),
                "reads": "-" if s.reads is None else f"{s.reads:.3f}",
                "criteria": (criteria.get(lv) or "").strip() or "as v2.0",
                "met": "yes" if s.met else "no",
                "final": "yes" if lv == self.level else "no",
            })
        return rows


LEVEL_COLUMNS = ["level", "candidate", "loci", "assessed", "support_ratio", "margin", "depth", "reads",
                 "criteria", "met", "final"]


def _v20_level(call: str, category: str) -> str:
    if category == "A":
        return "subspecies" if (" subsp. " in call or " variant " in call) else "species"
    if category == "B":
        return "group"
    return "genus" if category == "C" else "not determined"


def build(loci: list[dict[str, str]], identities: list[dict[str, str]], reads: list[dict[str, str]], sdb: Sdb,
          assay: str, call: str, category: str, group: str, criteria: dict[str, str]) -> Hierarchy:
    prim = [r for r in loci if r["role"] == "primary"]
    taxa = {r["locus"]: [t for t in r["taxa"].split(";") if t and t != "-"] for r in prim}
    ids: dict[str, list[tuple[str, float]]] = {}
    for x in identities:
        ids.setdefault(x["locus"], []).append((x["species"], float(x["identity"])))
    buckets: dict[str, dict[str, int]] = {}
    for x in reads:
        buckets.setdefault(x["locus"], {})[x["bucket"]] = int(x["read_pairs"])
    sp_res = [r for r in prim if r["result"] == SPECIES and taxa[r["locus"]]]
    assessed = sum(1 for r in prim if r["result"] != NOT_ASSESSABLE)
    # candidates
    counts: dict[str, list] = {}
    for r in sp_res:
        s = species_part(taxa[r["locus"]][0])
        c = counts.setdefault(s, [0, 0.0])
        c[0] += 1
        c[1] = max(c[1], float(r["top_identity"]) if r["top_identity"] != "-" else 0.0)
    if counts:
        sp = sorted(counts.items(), key=lambda kv: (-kv[1][0], -kv[1][1], kv[0]))[0][0]
    else:
        tops = [(float(r["top_identity"]), r["top_species"]) for r in prim
                if r["result"] != NOT_ASSESSABLE and r["top_identity"] != "-"]
        sp = species_part(max(tops, key=lambda t: (t[0], t[1]))[1]) if tops else "-"
    labels: dict[str, int] = {}
    for r in sp_res:
        t = taxa[r["locus"]][0]
        if t != species_part(t) and species_part(t) == sp:
            labels[t] = labels.get(t, 0) + 1
    sub = sorted(labels.items(), key=lambda kv: (-kv[1], kv[0]))[0][0] if labels else "-"
    g = next((x for x in sdb.groups if x.group_id == group), None) if category == "B" else None
    if g is None and sp != "-":
        g = sdb.group_of_all({sp}, assay)
    members = {species_part(m) for m in g.members} if g else set()
    group_species = {x.group_id: {species_part(m) for m in x.members} for x in sdb.groups}

    def inside(level: str, taxon: str) -> bool:
        if level == "group":
            if taxon in group_species:  # a group-level locus result (taxa = the group id)
                return bool(members) and group_species[taxon] <= members
            return species_part(taxon) in members
        if level == "species":
            return species_part(taxon) == sp
        return taxon == sub

    def bucket_inside(level: str, b: str) -> bool:
        if b == AMBIGUOUS:
            return False
        if b.startswith("group:"):
            return level == "group" and g is not None and b == f"group:{g.group_id}"
        return inside(level, b)

    scores: dict[str, LevelScore] = {}
    for level, name in (("group", g.report_name if g else "-"), ("species", sp), ("subspecies", sub)):
        s = LevelScore(level, name, assessed=assessed)
        if name != "-":
            sup = [r for r in prim if r["result"] in (SPECIES, GROUP, AMBIGUOUS) and taxa[r["locus"]]
                   and all(inside(level, t) for t in taxa[r["locus"]])]
            s.loci = len(sup)
            margins = []
            for r in sup:
                lo = ids.get(r["locus"], [])
                best_in = max((v for t, v in lo if inside(level, t)), default=None)
                best_out = max((v for t, v in lo if not inside(level, t)), default=None)
                if best_in is not None and best_out is not None:
                    margins.append(best_in - best_out)
            s.margin = min(margins) if margins else None
            s.depth = min((int(r["read_pairs"]) for r in sup), default=None)
            tot = sum(int(r["read_pairs"]) for r in sup)
            ins = sum(n for r in sup for b, n in buckets.get(r["locus"], {}).items()
                      if bucket_inside(level, b))
            s.reads = ins / tot if tot else None
        scores[level] = s
    v20 = _v20_level(call, category)
    active = any((criteria.get(x) or "").strip() for x in LEVELS)
    for level in LEVELS:
        crit = (criteria.get(level) or "").strip()
        if crit:
            scores[level].met = scores[level].meets(parse_criteria(crit))
        else:
            scores[level].met = v20 in LEVELS and LEVELS.index(level) <= LEVELS.index(v20) \
                and scores[level].name != "-"
    if not active:
        return Hierarchy(scores, v20, call, category, group)
    final = next((x for x in reversed(LEVELS) if scores[x].met), None)
    if final == "subspecies":
        return Hierarchy(scores, final, sub, "A", g.group_id if g else "-")
    if final == "species":
        return Hierarchy(scores, final, sp, "A", g.group_id if g else "-")
    if final == "group" and g is not None:
        return Hierarchy(scores, final, g.report_name, "B", g.group_id)
    if category in ("A", "B"):
        return Hierarchy(scores, "genus", "Mycobacterium sp.", "C", "-", CRITERIA_NOT_MET)
    return Hierarchy(scores, v20, call, category, group)
