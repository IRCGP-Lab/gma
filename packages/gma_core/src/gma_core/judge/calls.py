"""Sample-level judgement: VAF rules, evidence criteria, sample rules, drug calls, DR type
(DECISIONS §75, §77, §79, §81, §83; gma_rdb rc3 rules and parameters).

Per record (variant row of the F9 table):
  VAF < heteroresistance_lower_bound_<assay>    Reported=No, note 'Below reporting threshold'
  fbiC repeat deletions (match/exclusions.tsv)  Reported=No, note 'Excluded artefact (WHO v3 §4.9)'
Per hit (record x selected entry x drug):
  R  VAF >= r_vaf_threshold; or VAF >= the lower bound and every evidence criterion passes
     (judge.evidence) -> R with note 'Heteroresistance'; otherwise no call and note
     'Minor variant: evidence criteria not met (<items>)'
  U  tier-1 Group 3 with VAF >= u_min_vaf; lower VAF -> note 'Minor variant: not used for U'
     (§92 draft output rule 2: no list separator inside a note phrase);
     a lineage-marker Group 3 variant makes no U (u_from_lineage_marker_g3 = false)
Sample rules: epistasis pairs (judge.phase; epistasis_* parameters), ahpC rule, additive
low-level variants (linkage: read-level phasing or VAF sum - 1 >= additive_vaf_sum_excess),
species marker rules, large deletions (judge.largedel), M. bovis PZA note (§83).
Drug call: R > Not assessable (F13 rule result) > U > S; N/A for a drug not judged in the mode.
An Amp amplicon dropout adds its note only (§84(draft)). DR type: WHO 2025 definitions on R calls; a type
that needs a drug to be not R (DS-TB: RIF and INH, Hr-TB: RIF) only when that drug is S or U, otherwise
'Not determined (incomplete)' (§92 draft output rule 1).
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field

from ..outputs import join_list
from ..variants.annotate import affected_interval
from .evidence import evidence
from .largedel import Deletion
from .lineage import LineageCall
from .lookup import Hit, Record, equivalence, lookup
from .phase import Var, linkage
from .rdb import Rdb

NA = "N/A"
NOT_ASSESSABLE_LOW = "Not assessable (low depth)"
LOW_DEPTH_PREFIX = "Low depth (DP="  # judge.option_d.LOW_DEPTH_PREFIX (§85)
LOF_NOTE_PREFIX = "LoF gene low depth: "  # interpret.assessability.LOF_NOTE_PREFIX (F13, §84)
NOT_ASSESSABLE_NT = "Not assessable (not targeted)"
DR_DEFINING = ("RIF", "INH", "LFX", "MFX", "BDQ", "LZD")
DR_TYPE_INCOMPLETE = "Not determined (incomplete)"  # §92 draft output rule 1
EV_PHASED = "WHO v3 (epistasis, phased)"
EV_VAF = "WHO v3 (epistasis, VAF-inferred)"
EVIDENCE_ORDER = ("WHO v3", "TB-Profiler", "Literature", EV_PHASED, EV_VAF)
BOVIS_ID = "Bovis"
BOVIS_PZA_NOTE = "M. bovis is intrinsically resistant to PZA (pncA p.His57Asp)"


@dataclass
class RecordResult:
    rec: Record
    hits: list[Hit]
    reported: bool
    notes: list[str] = field(default_factory=list)
    excluded: bool = False


@dataclass
class DrugCall:
    drug: str
    value: str
    evidence: str = "-"
    level: str = "-"
    mutation: str = "-"
    notes: list[str] = field(default_factory=list)
    r_row: bool = False  # R by a variant (v2.2 3.2: the deletion rows of judge.tables read the same view)


@dataclass
class SampleJudgement:
    records: list[RecordResult]
    deletions: list[Deletion]
    calls: dict[str, DrugCall]
    dr_type: str
    sample_notes: list[str]


def _add(lst: list[str], text: str) -> None:
    if text and text not in lst:
        lst.append(text)


def _bool(v) -> bool:
    return str(v).strip().lower() in ("true", "yes", "1")


def _var(rec: Record) -> Var:
    return Var(rec.pos, rec.ref, rec.alt)


NTM_ALLELE_PREFIX = "Possible NTM-derived allele"
NTM_ALLELE_NOTE = NTM_ALLELE_PREFIX + " (NTM fraction {fraction}, VAF {vaf}): not used for R"


@dataclass(frozen=True)
class NtmAlleleRule:
    """v2.2 registration 3.11: the sample's NTM fraction is at or above coinfection.ntm_allele_min_fraction,
    so a WHO Group 1-2 R hit is not used for R: listed = at a listed NTM-homologous position, all = every such
    hit, all_vaf = every such hit whose VAF is at most the NTM fraction."""

    scope: str
    fraction: float
    listed: tuple[tuple[int, int], ...] = ()

    def blocks(self, h: Hit) -> bool:
        if h.call != "R" or h.grade not in ("1", "2"):
            return False
        if self.scope == "listed":
            a, b = affected_interval(h.record.pos, h.record.ref, h.record.alt)
            return any(x <= b and a <= y for x, y in self.listed)
        if self.scope == "all_vaf":
            return h.record.vaf <= self.fraction
        return self.scope == "all"


class Judge:
    def __init__(self, rdb: Rdb, assay: str, mode: str, bam=None, genome=None,
                 ntm: NtmAlleleRule | None = None):
        self.rdb, self.assay, self.mode, self.bam, self.genome = rdb, assay, mode, bam, genome
        self.ntm = ntm  # v2.2 registration 3.11 (None = off or below the fraction)
        self.lower = rdb.f(f"heteroresistance_lower_bound_{assay}")
        self.r_thr = rdb.f("r_vaf_threshold")
        self.u_min = rdb.f("u_min_vaf")
        self.excess = rdb.f("additive_vaf_sum_excess")
        self._ev: dict[str, list[str]] = {}
        self._link: dict = {}
        self.equiv = equivalence(rdb, genome) if genome is not None else None  # lookup step 3 (v2.1 L15)

    # ------------------------------------------------------------------ read-level evidence
    def _read_evidence(self, pos: int, ref: str, alt: str):
        """Read evidence of an allele: from the BAM, or from the stored evidence of the batch mode (an object
        with stored_evidence / stored_linkage in place of the BAM; §91 evidence layer)."""
        if hasattr(self.bam, "stored_evidence"):
            return self.bam.stored_evidence(pos, ref, alt)
        return evidence(self.bam, pos, ref, alt, self.genome)

    def _linkage(self, v1: Var, v2: Var):
        if hasattr(self.bam, "stored_linkage"):
            return self.bam.stored_linkage(v1, v2)
        return linkage(self.bam, v1, v2)

    # ------------------------------------------------------------------ per record
    def evidence_failed(self, rec: Record) -> list[str]:
        """Evidence criteria of the record; a haplotype record is judged on its codon window
        against the reference haplotype (§84(draft))."""
        if rec.key not in self._ev:
            if self.bam is None:
                self._ev[rec.key] = []
            else:
                if rec.window != "-":
                    start, change = rec.window.split(":", 1)
                    ref_w, alt_w = change.split(">")
                    ev = self._read_evidence(int(start), ref_w, alt_w)
                else:
                    ev = self._read_evidence(rec.pos, rec.ref, rec.alt)
                self._ev[rec.key] = ev.failed(rec.vaf, self.rdb.params)
        return self._ev[rec.key]

    @staticmethod
    def sum_haplotypes(records: list[Record]) -> int:
        """Same amino-acid change from two or more haplotypes of one codon: the call uses the
        sum of their VAF (§84(draft)). Returns the number of records with a summed VAF."""
        groups: dict[tuple, list[Record]] = defaultdict(list)
        for r in records:
            if r.group == "-" or r.exclusion:  # a record left out of the call adds no VAF (3.5)
                continue
            for s in r.selected:
                if s.hgvs_p and s.who_region == "body":
                    groups[(r.group, s.locus_tag, s.name)].append(r)
        n = 0
        for rs in groups.values():
            if len(rs) > 1:
                total = sum(r.vaf for r in rs)
                for r in rs:
                    r.call_vaf = total
                    n += 1
        return n

    def record(self, rec: Record) -> RecordResult:
        hits, excl = lookup(self.rdb, rec, self.mode, self.equiv)
        if excl is not None:
            return RecordResult(rec, [], False, [excl["variants_note"]], excluded=True)
        if rec.exclusion:  # v2.2 registration 3.5 (Amp junction artefact): in variants.tsv, not in the call
            notes: list[str] = []
            for n in [*rec.extra_notes, rec.exclusion]:
                _add(notes, n)
            return RecordResult(rec, [], False, notes, excluded=True)
        vaf = rec.vaf_for_call
        rr = RecordResult(rec, hits, vaf >= self.lower)
        if rec.note and rec.note != "-":
            _add(rr.notes, rec.note)
        for n in rec.extra_notes:
            _add(rr.notes, n)
        if rec.call_vaf is not None:
            _add(rr.notes, f"VAF for the call {rec.call_vaf * 100:.2f} (same amino-acid change from "
                           "several haplotypes)")
        if not rr.reported:
            _add(rr.notes, "Below reporting threshold")
            for h in hits:
                if h.call in ("R", "U"):
                    h.call = ""
            return rr
        for h in hits:
            if "May not confer resistance" in h.flags:
                _add(h.notes, "May not confer resistance")
            if h.call == "R" and vaf < self.r_thr:
                failed = self.evidence_failed(rec)
                if failed:
                    h.call = ""
                    _add(h.notes, f"Minor variant: evidence criteria not met ({', '.join(failed)})")
                else:
                    _add(h.notes, "Heteroresistance")
            elif h.call == "U":
                if vaf < self.u_min:
                    h.call = ""
                    _add(h.notes, "Minor variant: not used for U")
                elif any(f.startswith("Lineage marker (") for f in h.flags) and \
                        not _bool(self.rdb.p("u_from_lineage_marker_g3")):
                    h.call = ""
                    _add(h.notes, "Lineage marker: not used for U")
        return rr

    # ------------------------------------------------------------------ linkage
    def linked(self, a: Record, b: Record) -> tuple[bool, str]:
        """Genetic linkage of two variants (WHO v3 Question 13): read-level phasing, or VAF sum -
        1 >= additive_vaf_sum_excess."""
        if self.bam is not None:
            key = (a.key, b.key)
            if key not in self._link:
                self._link[key] = self._linkage(_var(a), _var(b))
            lk = self._link[key]
            if lk.spanning >= 1 and lk.lof_absent == 0:
                return True, f"phased ({lk.spanning} fragments)"
        if a.vaf + b.vaf - 1 >= self.excess:
            return True, f"VAF sum {a.vaf + b.vaf:.3f}"
        return False, ""

    # ------------------------------------------------------------------ sample rules
    def epistasis(self, results: list[RecordResult]) -> None:
        mins = self.rdb.f("epistasis_min_spanning_reads")
        max_without = self.rdb.f("epistasis_max_reads_without_lof")
        lof_vaf = self.rdb.f("epistasis_lof_vaf")
        for pair in self.rdb.epistasis:
            effects = {x.strip() for x in pair["lof_effects"].split(",")}
            drugs = pair["drugs"].split(",")
            upstream_only = pair["resistance_region"].startswith("upstream")
            lofs = [rr for rr in results if rr.reported and not rr.excluded and any(
                s.gene == pair["lof_gene"] and s.who_region == "body" and s.effect in effects
                for s in rr.rec.selected)]
            if not lofs:
                continue
            for rr in results:
                for h in rr.hits:
                    if h.gene != pair["resistance_gene"] or h.drug not in drugs or h.call != "R" or \
                            h.grade not in ("1", "2") or (upstream_only and h.sel.who_region != "upstream"):
                        continue
                    phased, vaf_ok = None, []
                    for lof in lofs:
                        lk = self._linkage(_var(rr.rec), _var(lof.rec)) if self.bam is not None else None
                        if lk and lk.spanning >= mins and lk.lof_absent <= max_without:
                            phased = (lof, lk)
                            break
                        if lk is None or (lk.spanning < mins and lk.lof_absent <= max_without):
                            vaf_ok.append(lof)
                    vmax = max((x.rec.vaf for x in vaf_ok), default=None)
                    if phased:
                        h.call, h.grade, h.evidence = "S", "4", EV_PHASED
                        _add(h.notes, f"Epistasis with {phased[0].rec.selected[0].name}: "
                                      f"{phased[1].spanning} fragments phased")
                    elif vmax is not None and vmax >= lof_vaf:
                        h.call, h.grade, h.evidence = "S", "4", EV_VAF
                        _add(h.notes, f"Epistasis: partner LoF VAF {vmax:.3f}")
                    else:
                        _add(h.notes, "Possible epistasis")

    def ahpc(self, results: list[RecordResult]) -> None:
        rule = self.rdb.ahpc
        partners = {x.strip() for x in rule["partner_variants"].split(",")}
        drug = rule["drugs"]
        targets = [(rr, h) for rr in results for h in rr.hits if rr.reported and h.gene == rule["target_gene"]
                   and h.drug == drug and h.grade == "3" and h.sel.who_region == "body"]
        if not targets:
            return
        if any(h.call == "R" and h.gene == rule["target_gene"] and h.grade in ("1", "2")
               for rr in results for h in rr.hits if h.drug == drug):
            return
        mates = [rr for rr in results if rr.reported and any(s.name in partners for s in rr.rec.selected)]
        for rr, h in targets:
            for m in mates:
                ok, how = self.linked(rr.rec, m.rec)
                if ok and rr.rec.vaf >= self.lower:
                    h.call, h.grade, h.rule = "R", "2", f"ahpC rule ({rule['rule_id']})"
                    h.evidence, h.resistance_level = "WHO v3", "High-level"
                    _add(h.notes, f"ahpC rule: linked with {m.rec.selected[0].name} ({how})")
                    for child in self.rdb.children(drug):
                        for c in rr.hits:
                            if c.drug == child and c.sel is h.sel:
                                c.call, c.grade, c.rule, c.evidence = h.call, h.grade, h.rule, h.evidence
                    break

    def additive(self, results: list[RecordResult]) -> dict[str, str]:
        """Drugs whose resistance level becomes High-level by linked low-level variants."""
        out = {}
        for row in self.rdb.additive:
            d = row["drug"]
            lows = [(rr, h) for rr in results for h in rr.hits
                    if h.drug == d and h.call == "R" and h.resistance_level == "Low-level"]
            recs = list({rr.rec.key: rr for rr, _ in lows}.values())
            for i in range(len(recs)):
                for j in range(i + 1, len(recs)):
                    ok, how = self.linked(recs[i].rec, recs[j].rec)
                    if ok:
                        out[d] = (f"Additive low-level variants {recs[i].rec.selected[0].name} + "
                                  f"{recs[j].rec.selected[0].name} ({how}): High-level")
                        break
                if d in out:
                    break
        return out

    def species(self, results: list[RecordResult]) -> list[Hit]:
        out = []
        for sp in self.rdb.species:
            markers = {m.split(" (")[0].strip() for m in sp["marker_variants"].split(", ")}
            for rr in results:
                if not rr.reported or rr.rec.vaf < self.r_thr:
                    continue
                for s in rr.rec.selected:
                    if s.name in markers:
                        for d in sp["drugs"].split(","):
                            out.append(Hit(record=rr.rec, sel=s, drug=d, gene=s.gene, name=s.name,
                                           entry_ids=[], source="rule", overlap_level="Rule", grade="",
                                           tier="", call=sp["call"], rule=f"species rule ({sp['species']})",
                                           resistance_level="", evidence=sp["evidence"], flags=[],
                                           notes=[f"{sp['species']} marker: intrinsic resistance"],
                                           other_names=[]))
        return out

    # ------------------------------------------------------------------ the sample
    def judge(self, records: list[Record], f13: dict[str, tuple[str, str]], deletions: list[Deletion],
              lineage: LineageCall | None) -> SampleJudgement:
        self.summed = self.sum_haplotypes(records)
        results = [self.record(r) for r in records]
        self.epistasis(results)
        self.ahpc(results)
        high = self.additive(results)
        extra = self.species(results)
        hits = [h for rr in results if rr.reported and not rr.excluded for h in rr.hits] + extra
        if self.ntm is not None:  # v2.2 registration 3.11: the hit becomes U with the note (variants row too)
            for h in hits:
                if self.ntm.blocks(h):
                    h.call = "U"
                    _add(h.notes, NTM_ALLELE_NOTE.format(fraction=f"{self.ntm.fraction:.4f}",
                                                         vaf=f"{h.record.vaf:.2f}"))
        by_drug: dict[str, list[Hit]] = defaultdict(list)
        for h in hits:
            by_drug[h.drug].append(h)
        dels = defaultdict(list)
        for d in deletions:
            for drug in d.drugs:
                for x in [drug, *self.rdb.children(drug)]:
                    dels[x].append(d)
        calls: dict[str, DrugCall] = {}
        for drug in self.rdb.drug_codes():
            calls[drug] = self.drug_call(drug, by_drug.get(drug, []), f13.get(self.rdb.parent(drug)),
                                         dels.get(drug, []), high.get(self.rdb.parent(drug)), lineage)
        dr_type, notes = dr_type_of(calls, {d["code"] for d in self.rdb.drugs if d["inherit_from"]})
        return SampleJudgement(results, deletions, calls, dr_type, notes)

    def drug_call(self, drug: str, hits: list[Hit], f13: tuple[str, str] | None, dels: list[Deletion],
                  additive_note: str | None, lineage: LineageCall | None) -> DrugCall:
        if not self.rdb.drug_in_mode(drug, self.mode):
            return DrugCall(drug, NA)
        r_hits = [h for h in hits if h.call == "R"]
        u_hits = [h for h in hits if h.call == "U"]
        parent = self.rdb.parent(drug)  # v2.1: whov3 LoF partial deletions are judged per (parent) drug
        r_row = bool(r_hits)  # v2.2 3.2: a row R by a variant is outside the breakpoint rule's range
        r_dels = [d for d in dels if d.call_for(parent, r_row) == "R"]
        u_dels = [d for d in dels if d.call_for(parent, r_row) == "U"]
        # v2.2 3.2 R11: an exact catalogue row of a resolved deletion that gives S (set only where the
        # deletion made the drug not assessable) ends that low depth
        s_dels = [d for d in dels if d.call_for(parent, r_row) == "S"]
        # v2.2 3.10: a deletion R withheld in a sample below the depth QC -> not assessable (low depth)
        na_dels = [d for d in dels if d.call_for(parent, r_row) == "NA"]
        notes: list[str] = []
        f13_value, f13_note = f13 if f13 else ("Assessable", "")
        if r_hits or r_dels:
            value = "R"
        elif na_dels:  # v2.2 3.10
            value = NOT_ASSESSABLE_LOW
        elif u_dels:  # v2.1 (PI 11-30): a deletion call comes before the low depth it causes
            value = "U"
        elif f13_value == NOT_ASSESSABLE_LOW and not s_dels:  # dropout: note only (§84)
            value = NOT_ASSESSABLE_LOW
        elif f13_value == "Not targeted":
            value = NOT_ASSESSABLE_NT
        elif u_hits or u_dels:
            value = "U"
        else:
            value = "S"
        if value != "R" and f13_note and f13_value not in (NOT_ASSESSABLE_LOW, "Not targeted"):
            _add(notes, f13_note)
        if value == NOT_ASSESSABLE_LOW and f13_note.startswith(LOF_NOTE_PREFIX):  # §84 LoF supplement
            _add(notes, f13_note)
        if value == "U" and u_dels and f13_value == NOT_ASSESSABLE_LOW and f13_note:
            _add(notes, f13_note)  # v2.1 (PI 11-30, GPDB 046-1 d): the low depth left besides the deletion
        for d in dels:
            for n in d.notes + d.drug_notes.get(parent, []):
                _add(notes, n)
        for h in hits:  # v2.2 3.11
            for n in h.notes:
                if n.startswith(NTM_ALLELE_PREFIX):
                    _add(notes, n)
        if value == "R":
            ev = [h.evidence for h in r_hits] + [d.evidence_for(parent, r_row) for d in r_dels]
        elif value == "U":
            ev = [h.evidence for h in u_hits] + [d.evidence_for(parent, r_row) for d in u_dels]
        elif value == "S":
            ev = [h.evidence for h in hits if h.evidence in (EV_PHASED, EV_VAF)] or ["WHO v3"]
        else:
            ev = []
        evidence_level = next((e for e in EVIDENCE_ORDER if e in ev), "-")
        level = "-"
        if value == "R":
            levels = {h.resistance_level for h in r_hits if h.resistance_level}
            level = "High-level" if "High-level" in levels else "Low-level" if "Low-level" in levels else "-"
            if additive_note:
                level = "High-level"
                _add(notes, additive_note)
            for h in r_hits:
                for n in h.notes:
                    if n in ("Heteroresistance", "Possible epistasis", "May not confer resistance") \
                            or n.endswith("intrinsic resistance") or n.startswith("ahpC rule"):
                        _add(notes, n)
                for n in h.record.extra_notes:  # F13 option D low-depth R (§85)
                    if n.startswith(LOW_DEPTH_PREFIX):
                        _add(notes, n)
                for f in h.flags:
                    if f in ("Noisy position", "Conflict: TB-Profiler R"):
                        _add(notes, f)
        for h in hits:
            if "Possible epistasis" in h.notes:
                _add(notes, "Possible epistasis")
        if drug == "PZA" and lineage is not None and lineage.confirmed(BOVIS_ID):
            _add(notes, BOVIS_PZA_NOTE)
        mut: list[str] = []
        if value in ("R", "U"):
            for h in (r_hits if value == "R" else u_hits):
                _add(mut, f"{h.name}_{h.record.vaf * 100:.2f}")
            for d in (r_dels if value == "R" else u_dels):
                _add(mut, f"{d.gene}_deletion")
        return DrugCall(drug, value, evidence_level, level, join_list(mut, ";", f"{drug} Mutation"), notes,
                        r_row)


def dr_type_of(calls: dict[str, DrugCall], derived: set[str] = frozenset()) -> tuple[str, list[str]]:
    """WHO consolidated guidelines Module 4 (2025) on R calls (§75). The types decided by R calls (RR-TB,
    MDR-TB, pre-XDR-TB, XDR-TB) are unchanged. A type that needs a drug to be not R is given only when that
    drug is assessable (S or U): DS-TB needs RIF and INH, Hr-TB needs RIF; otherwise 'Not determined
    (incomplete)' (§92 draft output rule 1). Derived drugs (drugs.tsv inherit_from) are not listed under
    'Other resistance' (their parent is)."""
    r = {d for d, c in calls.items() if c.value == "R"}
    rif, inh = "RIF" in r, "INH" in r
    fq = bool(r & {"LFX", "MFX"})
    grp_a = bool(r & {"BDQ", "LZD"})

    def assessable(d: str) -> bool:
        return calls[d].value in ("S", "U")

    if rif and fq and grp_a:
        t = "XDR-TB"
    elif rif and fq:
        t = "pre-XDR-TB"
    elif rif and inh:
        t = "MDR-TB"
    elif rif:
        t = "RR-TB"
    elif inh:
        t = "Hr-TB" if assessable("RIF") else DR_TYPE_INCOMPLETE
    else:
        t = "DS-TB" if assessable("RIF") and assessable("INH") else DR_TYPE_INCOMPLETE
    notes = []
    na = [d for d in DR_DEFINING if calls[d].value.startswith("Not assessable")]
    if na:
        notes.append(f"DR type incomplete: {', '.join(na)} not assessable")
    u = [d for d in DR_DEFINING if calls[d].value == "U"]
    if u:
        notes.append(f"Uncertain: {', '.join(u)}")
    other = [d for d, c in calls.items() if c.value == "R" and d not in DR_DEFINING and d not in derived]
    if other:
        notes.append(f"Other resistance: {', '.join(other)}")
    return t, notes
