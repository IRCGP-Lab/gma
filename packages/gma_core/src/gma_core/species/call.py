"""Locus agreement, categories A-E, group table, WGS final call and mixture display (§87, §89).

Categories (§87):
    E  MTBC (current gate; the MTBC path is unchanged)
    A  two or more primary loci support the same species (no primary locus against it); with
       species.locus_intersection_rule (§91): also when the species allowed by the supporting primary loci
       (identity threshold and separation of each locus) intersect in one species and no primary locus
       supports another species, and L2R: a primary locus supports it at species level at rpoB or hsp65
       (ITS alone is not enough), L2b: two or more primary loci support it at species level. Two or more
       supporting primary loci are needed (one supporting locus: the single-locus rule)
    B  group level: the locus results lie inside one group (loci disagree inside it, separation below the
       threshold, indistinguishable pair, a pair row of group_table.tsv like any group), or one primary locus
       supports a species and none is against it and the species is in a group (§91: the smallest group
       holding it; the candidate species in the note)
    C  genus level: no species or group support, the genus locus (species.genus_locus, rrs) reaches
       species.genus_min_identity (CLSI 99.0-99.9%) or a primary locus reaches species.novel_max_identity;
       one primary locus supports a species in no group (§91; the candidate species in the note)
    D  every assessable locus below species.novel_max_identity (novel species suspected) or primary loci
       in different groups
    -  no locus assessable (not determined)
Exception rules of group_table.tsv: chimaera_requires_ITS (M. chimaera only when ITS supports it;
otherwise its group), abscessus_subspecies_wgs_or_setting (panels: subspecies candidate and evidence
recorded; shown in Species_call only with species.report_abscessus_subspecies_panel).
WGS ANI entry (§91 A1): non-MTBC, and the top gma_sdb Bracken species has >= species.ani_dominant_min_fraction
of the mycobacterial reads, or the widest group that holds the top species has that share together; no ANI
when a species outside that group (outside the top species when it has no group) reaches
species.wgs_mixture_report_from (mixture). The comparison set is every gma_sdb reference with ani_use=yes,
which holds every reference of the group.
WGS final (§89, §91): ANI > species.ani_species_min -> that species (its group when another member of the
same group is above the minimum too; with species.ani_species_margin_pp: the species only when every other
species is at least the margin lower, else the group or indistinguishable pair of the species within the
margin); ANI missing or in the hold band (species.ani_hold_min to the species minimum) -> the locus
category; ANI and loci in conflict -> group (same group) or not determined (category D) with the reason in
the note. v2.2 registration 3.4 (species.not_in_database_rule, WGS): best ANI below species.ani_hold_min,
or no ANI because the entry failed and no primary locus at species level -> 'Mycobacterium sp.' (C),
Species_confidence low and the not-in-database note.
Mixture display (research only, not used for calls or metrics): panels: co-detection = a species other
than the call with >= species.mixture_min_fraction of the locus read pairs and >= species.mixture_min_reads
pairs in >= species.mixture_min_loci independent loci (rrs and ITS count as one rrn unit); low-level
signal = one of the conditions met at one locus or more; no NTC input (recorded). WGS: gma_sdb Bracken
fraction below species.wgs_mixture_ignore_below ignored, up to species.wgs_mixture_report_from
'low-level', from there 'reported'. MTBC (§91): the taxid 77643 subtree of the gma_sdb Kraken2 taxonomy
(WGS Bracken rows by taxid; panel locus taxa by the taxid of their reference) is one entry 'Mycobacterium
tuberculosis complex'; it is not shown for a call inside MTBC.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from ..errors import ConfigError
from ..outputs import join_list
from .loci import BELOW, GROUP, NOT_ASSESSABLE, SPECIES, LocusResult, allowed_species
from .sdb import Group, Sdb, species_part

RRN_UNIT = {"rrs": "rrn", "ITS": "rrn"}
_NAME = r"Myco[a-z]* [a-z]+(?: (?:subsp\.|variant) [a-z]+)?"
_NAMES = re.compile(rf"{_NAME}(?:/{_NAME})*")


def display_text(text: str, aliases: dict[str, str]) -> str:
    """A result text with the taxa of limitation_note groups under their report name ('/' lists without
    repeats); sdb.display_aliases."""
    if not aliases or text in ("", "-"):
        return text

    def one(m: re.Match) -> str:
        seen: list[str] = []
        for name in m.group(0).split("/"):
            shown = aliases.get(species_part(name), name)
            if shown not in seen:
                seen.append(shown)
        return "/".join(seen)

    return _NAMES.sub(one, text)


def apply_display(out: SpeciesCallResult, aliases: dict[str, str]) -> None:
    """Result columns of a call under the display names (PI decision 2026-11-23)."""
    if not aliases:
        return
    out.call = display_text(out.call, aliases)
    out.evidence = display_text(out.evidence, aliases)
    out.ani = display_text(out.ani, aliases)
    out.second = display_text(out.second, aliases)
    out.notes = [display_text(n, aliases) for n in out.notes]


def limitation_rows(sdb: Sdb, out: SpeciesCallResult) -> list[dict[str, str]]:
    """Limitation outputs of a call (not result columns): the limitation_note of its Species_group."""
    g = next((g for g in sdb.groups if g.group_id == out.group), None)
    if g is None or not g.limitation_note.strip():
        return []
    return [{"Topic": f"Species_group {g.group_id}", "Limitation": g.limitation_note.strip()}]


LOCUS_ONLY_NOTE = "Species call from locus evidence only"  # §93-1
INTERSECTION_NOTE = "Locus intersection rule "
SINGLE_REFERENCE = "Single reference genome in gma_sdb for {species}"  # §93-1 limitation


def locus_only_a(loc_category: str, loc_notes: list[str], out: SpeciesCallResult,
                 ani_rows: list[dict[str, str]] | None, params: dict) -> bool:
    """§93-1: the final call is category A from the locus intersection rule (L2R by default), and ANI did not
    decide it (no ANI, or the best ANI at or below species.ani_species_min, where the locus category is
    used). Categories and species are not changed."""
    if out.category != "A" or loc_category != "A":
        return False
    if not any(n.startswith(INTERSECTION_NOTE) for n in loc_notes):
        return False
    return not (ani_rows and float(ani_rows[0]["ani"]) > float(params["species.ani_species_min"]))


def reference_count(sdb: Sdb, species: str) -> int:
    """Reference genomes of a species in the gma_sdb release of the run (references.tsv rows)."""
    return sum(1 for r in sdb.references if species_part(r["species"]) == species)


def single_reference_rows(sdb: Sdb, species: str) -> list[dict[str, str]]:
    """§93-1: limitation row when the called species has one reference genome in gma_sdb."""
    if reference_count(sdb, species) != 1:
        return []
    return [{"Topic": "Species_reference", "Limitation": SINGLE_REFERENCE.format(species=species)}]


MTBC_NAME = "Mycobacterium tuberculosis complex"


def _with_mtbc(call_species: set[str], mtbc_parts: frozenset[str]) -> set[str]:
    """Species parts of the call, plus the MTBC entry when the call is inside MTBC."""
    parts = {species_part(x) for x in call_species}
    return parts | ({MTBC_NAME} if parts & (mtbc_parts | {MTBC_NAME}) else set())


@dataclass
class SpeciesCallResult:
    call: str = "Not determined"
    category: str = "-"
    group: str = "-"
    evidence: str = "-"
    ani: str = "-"
    second: str = "-"
    notes: list[str] = field(default_factory=list)
    subspecies_candidate: str = "-"
    subspecies_evidence: str = "-"
    erm41: str = "-"
    erm41_function: str = "-"
    mixture: list[dict[str, str]] = field(default_factory=list)
    confidence: str = "-"  # v2.1: 'low' from the not-in-database rule
    # v2.2 registration 3.4, WGS: the not-in-database note of the locus rule, used by the final call only when
    # the ANI entry fails (wgs_not_in_database); not a result column
    not_in_database: str = ""

    def fields(self) -> dict[str, str]:
        return {
            "Species_call": self.call,
            "Species_category": self.category,
            "Species_group": self.group,
            "Species_evidence": self.evidence,
            "Species_ANI": self.ani,
            "Species_second": self.second,
            "Species_note": join_list(self.notes, ";", "Species_note"),
            "Species_erm41_state": erm41_text(self.erm41, self.erm41_function),
            "abscessus_subspecies_candidate": self.subspecies_candidate,
            "abscessus_subspecies_evidence": self.subspecies_evidence,
            "erm41_state": self.erm41,
            "erm41_function": self.erm41_function,
            "Species_confidence": self.confidence,
        }


def erm41_text(state: str, function: str) -> str:
    """Species_erm41_state (§91, WGS M. abscessus group): '<state>, <function>', the state alone without a
    function, '-' otherwise."""
    if state == "-":
        return "-"
    return state if function == "-" else f"{state}, {function}"


AMP_NOT_DETERMINABLE = "Species not determinable by this assay"
AMP_NTM_NOTE = "Species identification of non-tuberculous mycobacteria: WGS or Hyb recommended"
# v2.1 V21-08 (PI 11-29): a Hyb group-level call (category B, not MTBC); the panel loci do not separate the
# members of every group (e.g. MMU), WGS can
HYB_GROUP_WGS_NOTE = "Species level not resolved by the panel loci: WGS recommended"
# v2.1 (PI 11-29, species.not_in_database_rule): no primary locus reaches its species threshold
NOT_IN_DATABASE_NOTE = "Possible species not in database (nearest {level} {name})"  # no list separator
# v2.2 registration 3.4 (species.not_in_database_rule, WGS): ANI ran and the best ANI is below
# species.ani_hold_min
NOT_IN_DATABASE_ANI_NOTE = "Possible species not in database (nearest {name}, ANI {ani:.2f}%)"
NOT_IN_DATABASE_CALL = "Mycobacterium sp."


def amp_report_policy(sdb: Sdb, out: SpeciesCallResult, mtbc_sample: bool) -> None:
    """§91 Amp reporting: A the species, B the group report name, E (MTBC) as before; C, D and no locus
    assessable 'Species not determinable by this assay' (the category is kept); non-MTBC samples get the
    fixed note recommending WGS or Hyb."""
    if out.category == "B" and out.group != "-":
        out.call = next((g.report_name for g in sdb.groups if g.group_id == out.group), out.call)
    elif out.category not in ("A", "B", "E"):
        out.call = AMP_NOT_DETERMINABLE
    if not mtbc_sample:
        out.notes.append(AMP_NTM_NOTE)


def evidence_text(results: list[LocusResult]) -> str:
    """'<locus>:<result> <taxa> <identity>% (aln <ratio>, gap <separation>)' joined with '; '."""
    parts = []
    for r in results:
        if r.result == NOT_ASSESSABLE:
            if r.pairs:
                parts.append(f"{r.locus}:not assessable")
            continue
        top = r.top
        gap = f"{r.separation:.2f}" if r.separation is not None else "-"
        parts.append(
            f"{r.locus}:{r.result} {'/'.join(r.taxa)} {top.identity:.2f}% (aln {top.aligned_ratio:.2f}, "
            f"gap {gap})"
        )
    return join_list(parts, "; ", "Species_evidence")


def _members(sdb: Sdb, group_id: str) -> frozenset[str]:
    return next((g.members for g in sdb.groups if g.group_id == group_id), frozenset())


def _parts(taxa) -> frozenset[str]:
    return frozenset(species_part(t) for t in taxa)


def _taxa_species(sdb: Sdb, r: LocusResult) -> frozenset[str]:
    """Species (species parts of the taxon labels) a locus result allows."""
    if r.result == GROUP:
        return _parts(_members(sdb, r.taxa[0]))
    return _parts(r.taxa)


INTERSECTION_RULES = ("none", "L2R", "L2b")
SPECIES_LEVEL_LOCI_L2R = ("rpoB", "hsp65")


def intersection_species(
    sdb: Sdb, assay: str, support: list[LocusResult], sp_support: list[LocusResult], rule: str
) -> str | None:
    """§91 locus intersection rule: the species of category A, or None."""
    if rule == "none" or len(support) < 2:
        return None
    inter = frozenset.intersection(*(allowed_species(sdb, assay, r) for r in support))
    if len(inter) != 1:
        return None
    sp = next(iter(inter))
    if any(species_part(r.taxa[0]) != sp for r in sp_support):  # a primary locus supports another species
        return None
    level = [r for r in sp_support if species_part(r.taxa[0]) == sp]
    if rule == "L2R":
        return sp if any(r.locus in SPECIES_LEVEL_LOCI_L2R for r in level) else None
    if rule == "L2b":
        return sp if len(level) >= 2 else None
    raise ValueError(f"unknown species.locus_intersection_rule {rule!r}")


def _species_call(out: SpeciesCallResult, sp: str, sp_support: list[LocusResult]) -> None:
    """Category A for species sp; a subspecies / variant label only when >= 2 primary loci support that label,
    or M. chimaera with ITS support."""
    labels: dict[str, int] = {}
    for r in sp_support:
        if species_part(r.taxa[0]) == sp and r.taxa[0] != sp:
            labels[r.taxa[0]] = labels.get(r.taxa[0], 0) + 1
    out.call, out.category = sp, "A"
    if len(labels) == 1:
        lab, n = next(iter(labels.items()))
        its = any(r.locus == "ITS" and r.taxa[0] == lab for r in sp_support)
        if n >= 2 or ("chimaera" in lab.lower() and its):
            out.call = lab


def locus_category(sdb: Sdb, assay: str, results: list[LocusResult], params: dict) -> SpeciesCallResult:
    """Categories A-E from the primary loci (labels: species or 'species subsp./variant X' as in gma_sdb).
    A: >= 2 primary loci support one species and none is against it; the call is a subspecies / variant
    label only when >= 2 primary loci support that label, or M. chimaera with ITS support
    (chimaera_requires_ITS)."""
    results = [r for r in results if r.role != "wgs_only"]  # erm41: state only, not in the evidence (§91)
    out = SpeciesCallResult(evidence=evidence_text(results))
    prim = [r for r in results if r.role == "primary"]
    support = [r for r in prim if r.result in (SPECIES, GROUP, "ambiguous")]
    sp_support = [r for r in prim if r.result == SPECIES]
    assessable = [r for r in results if r.result != NOT_ASSESSABLE and r.top is not None]
    if support:
        allowed = [_taxa_species(sdb, r) for r in support]
        common = frozenset.intersection(*allowed)
        counts: dict[str, int] = {}
        for r in sp_support:
            counts[species_part(r.taxa[0])] = counts.get(species_part(r.taxa[0]), 0) + 1
        best = sorted(counts.items(), key=lambda x: (-x[1], x[0]))
        rule = params.get("species.locus_intersection_rule", "none")
        inter_sp = intersection_species(sdb, assay, support, sp_support, rule)
        if best and best[0][1] >= 2 and best[0][0] in common:
            _species_call(out, best[0][0], sp_support)
        elif inter_sp is not None:
            _species_call(out, inter_sp, sp_support)
            out.notes.append(f"Locus intersection rule {rule}: {inter_sp}")
        elif len(common) == 1 and len(sp_support) == 1 and len(support) == 1:  # single-locus support (§91)
            cand = sp_support[0].taxa[0]
            g = sdb.group_of_all({cand}, assay)
            if g is not None:
                out.call, out.category, out.group = g.report_name, "B", g.group_id
            else:
                out.call, out.category = "Mycobacterium sp.", "C"
            out.notes.append(
                f"Species candidate {cand} supported by one primary locus ({sp_support[0].locus})"
            )
        else:
            union = frozenset().union(*allowed)
            g = sdb.group_of_all(set(union), assay)
            if g is None and common:
                g = sdb.group_of_all(set(common), assay)
            if g is not None and (common or union <= _parts(g.members)):
                out.call, out.category, out.group = g.report_name, "B", g.group_id
            else:
                out.call, out.category = "Not determined", "D"
                if len(support) == 1:  # v2.1 V21-10: one locus cannot point to different groups
                    r = support[0]
                    out.notes.append(f"One primary locus ({r.locus} {'/'.join(r.taxa)}): no group of the "
                                     "database holds its candidates")
                else:
                    out.notes.append(
                        "Primary loci point to different groups: "
                        + ", ".join(f"{r.locus} {'/'.join(r.taxa)}" for r in support)
                    )
    elif assessable:
        top_any = max(r.top.identity for r in assessable)
        genus = next((r for r in assessable if r.locus == params["species.genus_locus"]), None)
        nid = ""
        if params.get("species.not_in_database_rule", False):  # v2.1 (PI 11-29): no locus at species level
            best = max(assessable, key=lambda r: (r.top.identity, r.locus))
            near = species_part(best.top.species)
            g = sdb.group_of_all({near}, assay)
            nid = NOT_IN_DATABASE_NOTE.format(level="group" if g else "species",
                                              name=g.report_name if g else near)
        if nid and assay.lower() == "wgs":  # v2.2 3.4: the locus category stays v2.1; the final call applies
            out.not_in_database = nid  # the note only when the ANI entry fails (wgs_not_in_database)
        if nid and assay.lower() != "wgs":
            out.call, out.category, out.confidence = NOT_IN_DATABASE_CALL, "C", "low"
            out.notes.append(nid)
        elif top_any < params["species.novel_max_identity"]:
            out.call, out.category = "Not determined", "D"
            out.notes.append(
                f"Every locus below {params['species.novel_max_identity']:g}% (novel species suspected)"
            )
        elif (genus is not None and genus.top.identity >= params["species.genus_min_identity"]) or any(
            r.role == "primary" and r.result == BELOW for r in assessable
        ):
            out.call, out.category = "Mycobacterium sp.", "C"
            out.notes.append("Genus level")
        else:
            out.call, out.category = "Not determined", "D"
    else:
        out.notes.append("No locus assessable")
    if out.category in ("A", "B") and out.group == "-":
        g = sdb.group_of_all({out.call}, assay)
        if g is not None:
            out.group = g.group_id
    _chimaera_rule(sdb, assay, results, out)
    if assay.lower() == "hyb" and out.category == "B" and out.group not in ("-", "MTBC"):
        out.notes.append(HYB_GROUP_WGS_NOTE)  # v2.1 V21-08
    return out


def _chimaera_rule(sdb: Sdb, assay: str, results: list[LocusResult], out: SpeciesCallResult) -> None:
    if "chimaera" not in out.call.lower() or out.category not in ("A", "B"):
        return
    g = next(
        (
            g
            for g in sdb.groups_for(assay)
            if species_part(out.call) in _parts(g.members)
            and "chimaera_requires_ITS" in g.exception_rule.split(";")
        ),
        None,
    )
    if g is None:
        return
    its = next((r for r in results if r.locus == "ITS"), None)
    if its is not None and its.result == SPECIES and its.taxa == (out.call,):
        return
    out.notes.append("chimaera_requires_ITS: ITS does not support M. chimaera; reported as the group")
    out.call, out.category, out.group = g.report_name, "B", g.group_id


def abscessus_group(sdb: Sdb, assay: str) -> Group | None:
    return next(
        (
            g
            for g in sdb.groups_for(assay)
            if "abscessus_subspecies_wgs_or_setting" in g.exception_rule.split(";")
        ),
        None,
    )


def _sub(label: str) -> str:
    return label[len(species_part(label)) :].strip()


def subspecies_votes(sdb: Sdb, assay: str, results: list[LocusResult]) -> dict[str, list[str]]:
    """Per locus whose best taxon is in the abscessus group: the subspecies ('subsp. X') of the group taxa
    with the best identity (taxa without a subspecies are not votes)."""
    g = abscessus_group(sdb, assay)
    if g is None:
        return {}
    parts = _parts(g.members)
    votes = {}
    for r in results:
        cand = [x for x in r.identities if species_part(x.species) in parts]
        if r.top is None or not cand or species_part(r.top.species) not in parts:
            continue
        best = max(x.identity for x in cand)
        votes[r.locus] = sorted({_sub(x.species) for x in cand if x.identity == best} - {""})
    return votes


def votes_text(votes: dict[str, list[str]]) -> str:
    return "; ".join(f"{k}:{'/'.join(v) or '-'}" for k, v in votes.items()) or "-"


def parse_votes(text: str) -> dict[str, list[str]]:
    if text in ("", "-"):
        return {}
    out = {}
    for part in text.split("; "):
        k, _, v = part.partition(":")
        out[k] = [] if v == "-" else v.split("/")
    return out


def ani_label(row: dict[str, str]) -> str:
    return f"{row['species']} {row['subspecies']}".strip()


def best_per_label(rows: list[dict[str, str]], n: int = 10) -> list[dict[str, str]]:
    """The best reference of each taxon label (rows sorted best first), the first n labels."""
    seen: set[str] = set()
    out = []
    for r in rows:
        if ani_label(r) not in seen:
            seen.add(ani_label(r))
            out.append(r)
    return out[:n]


def margin_value(value: object) -> float | None:
    """species.ani_species_margin_pp: 'none' -> None, else a non-negative number of percentage points."""
    text = str(value).strip()
    if text.lower() == "none":
        return None
    try:
        margin = float(text)
    except ValueError:
        raise ConfigError(f"species.ani_species_margin_pp: {text!r} is neither a number nor 'none'") from None
    if margin < 0:
        raise ConfigError(f"species.ani_species_margin_pp: {text!r} is negative")
    return margin


def widest_group(sdb: Sdb, taxon: str, assay: str) -> Group | None:
    """The group with the most members (then file order) that holds the species of the taxon."""
    hits = [g for g in sdb.groups_for(assay) if species_part(taxon) in _parts(g.members)]
    return max(hits, key=lambda g: len(g.members)) if hits else None


def ani_entry(
    sdb: Sdb, bracken: list[tuple[str, float]], min_fraction: float, report_from: float
) -> tuple[bool, str]:
    """§91 A1 (WGS, non-MTBC): (ANI runs, reason) from the gma_sdb Bracken species (name, fraction; largest
    first)."""
    if not bracken:
        return False, "no species in the gma_sdb Bracken run"
    top, frac = bracken[0]
    g = widest_group(sdb, top, "WGS")
    keep = _parts(g.members) if g is not None else {species_part(top)}
    group_sum = sum(f for name, f in bracken if species_part(name) in keep)
    outside = [(name, f) for name, f in bracken if species_part(name) not in keep and f >= report_from]
    what = f"group {g.group_id}" if g is not None else species_part(top)
    if frac < min_fraction and group_sum < min_fraction:
        return False, (
            f"no dominant species or group in the gma_sdb Bracken run (top {frac:.4f}, {what} "
            f"{group_sum:.4f} < {min_fraction!r})"
        )
    if outside:
        name, f = outside[0]
        return False, f"mixture: {name} {f:.4f} >= {report_from!r} outside {what}"
    if frac >= min_fraction:
        return True, f"top species {species_part(top)} {frac:.4f}"
    return True, f"{what} {group_sum:.4f} (top species {species_part(top)} {frac:.4f})"


def abscessus_subspecies(
    sdb: Sdb,
    assay: str,
    out: SpeciesCallResult,
    votes: dict[str, list[str]],
    show_panel: bool,
    ani_rows: list[dict[str, str]] | None,
    ani_min: float,
) -> None:
    """Subspecies candidate of an M. abscessus call (rule abscessus_subspecies_wgs_or_setting): loci with a
    single subspecies at the best identity; WGS: ANI >= ani_min to a subspecies reference decides. Shown in
    Species_call for WGS, for panels only with species.report_abscessus_subspecies_panel."""
    g = abscessus_group(sdb, assay)
    if g is None:
        return
    parts = _parts(g.members)
    sp = species_part(out.call)
    if sp not in parts and out.group != g.group_id:
        return
    cands = {v[0] for v in votes.values() if len(v) == 1}
    cand = next(iter(cands)) if len(cands) == 1 else ("conflicting" if cands else "not determined")
    evidence = f"loci {votes_text(votes)}" if votes else "-"
    if assay == "WGS" and ani_rows:
        ab = [x for x in ani_rows if species_part(ani_label(x)) in parts and x["subspecies"]]
        if ab:
            top = ab[0]
            evidence += f"; ANI {top['subspecies']} {float(top['ani']):.2f}%"
            cand = (
                top["subspecies"] if float(top["ani"]) >= ani_min else "not determined (ANI below boundary)"
            )
    out.subspecies_candidate, out.subspecies_evidence = cand, evidence
    if sp not in parts:  # group call: candidate recorded only
        return
    if assay == "WGS" or show_panel:
        out.call = f"{sp} {cand}" if cand.startswith(("subsp. ", "variant ")) else sp
    else:
        out.call = sp
        out.notes.append(
            "Subspecies candidate recorded only (species.report_abscessus_subspecies_panel false)"
        )


def wgs_final(
    sdb: Sdb, locus: SpeciesCallResult, ani_rows: list[dict[str, str]] | None, params: dict
) -> SpeciesCallResult:
    """§89 final call of a non-MTBC WGS sample from the locus category and ANI (rows sorted, best first).
    ANI works at the species level (species parts of the reference labels); a more specific locus label of
    the same species is kept. v2.2 registration 3.4 (species.not_in_database_rule): the best ANI below
    species.ani_hold_min gives 'Mycobacterium sp.' (C), Species_confidence low and the not-in-database note
    in place of the novel-species note, whatever the locus category; the hold band is unchanged."""
    if not ani_rows:
        return locus
    top = ani_rows[0]
    ani = float(top["ani"])
    sp_min, hold = params["species.ani_species_min"], params["species.ani_hold_min"]
    locus.ani = f"{ani_label(top)} {ani:.2f}% ({top['ref_id']})"
    if ani < hold and params.get("species.not_in_database_rule", False):
        locus.call, locus.category, locus.group, locus.confidence = NOT_IN_DATABASE_CALL, "C", "-", "low"
        locus.notes.append(NOT_IN_DATABASE_ANI_NOTE.format(name=species_part(ani_label(top)), ani=ani))
        return locus
    if ani <= hold:
        if ani < hold:
            locus.notes.append(f"ANI {ani:.2f}% < {hold:g}% (novel species suspected)")
            if locus.category not in ("A", "B"):
                locus.call, locus.category = "Not determined", "D"
        return locus
    if ani <= sp_min:
        locus.notes.append(f"ANI {ani:.2f}% in the hold band ({hold:g}-{sp_min:g}%): locus category used")
        return locus
    best: dict[str, float] = {}
    for x in ani_rows:
        sp = species_part(ani_label(x))
        best[sp] = max(best.get(sp, 0.0), float(x["ani"]))
    margin = margin_value(params.get("species.ani_species_margin_pp", "none"))
    if margin is None:
        near = sorted(sp for sp, a in best.items() if a > sp_min)
    else:
        near = sorted(sp for sp, a in best.items() if ani - a < margin)
        if len(near) > 1:
            locus.notes.append(
                f"ANI within {margin:g} %p of the best: "
                + ", ".join(f"{sp} {best[sp]:.2f}%" for sp in sorted(near, key=lambda s: -best[s]))
            )
    g_near = sdb.group_of_all(set(near), "WGS") if len(near) > 1 else None
    if len(near) > 1 and g_near is None:
        where = f"above {sp_min:g}%" if margin is None else f"within {margin:g} %p"
        locus.notes.append(f"ANI {where} to species of different groups: {', '.join(near)}")
        locus.call, locus.category, locus.group = "Not determined", "D", "-"
        return locus
    ani_species = set(near)
    loc_species: set[str] = set()
    if locus.category == "A":
        loc_species = {species_part(locus.call)}
    elif locus.category == "B":
        loc_species = (
            set(_parts(_members(sdb, locus.group))) if locus.group != "-" else {species_part(locus.call)}
        )
    if not loc_species or ani_species & loc_species:
        if g_near is not None:
            locus.call, locus.category, locus.group = g_near.report_name, "B", g_near.group_id
            where = f"above {sp_min:g}%" if margin is None else f"within {margin:g} %p"
            locus.notes.append(f"ANI {where}: {len(near)} species of {g_near.group_id}")
            return locus
        keep = locus.category == "A" and species_part(locus.call) == near[0]
        locus.call = locus.call if keep else near[0]
        locus.category = "A"
        g = sdb.group_of_all({near[0]}, "WGS")
        locus.group = g.group_id if g else "-"
        return locus
    g = sdb.group_of_all(ani_species | loc_species, "WGS")
    locus.notes.append(f"ANI ({ani_label(top)}) and loci ({locus.call}) disagree")
    if g is not None:
        locus.call, locus.category, locus.group = g.report_name, "B", g.group_id
    else:
        locus.call, locus.category, locus.group = "Not determined", "D", "-"
    return locus


def wgs_not_in_database(out: SpeciesCallResult, locus_note: str, ani_entry_ok: bool, params: dict) -> None:
    """v2.2 registration 3.4 (species.not_in_database_rule, WGS), second case: the ANI entry failed (mixture,
    or no dominant species or group) and no primary locus reaches its species threshold (the locus rule of
    the panels; locus_note from locus_category) -> 'Mycobacterium sp.' (C), Species_confidence low and the
    note. The locus notes stay."""
    if not params.get("species.not_in_database_rule", False) or ani_entry_ok or not locus_note:
        return
    out.call, out.category, out.group, out.confidence = NOT_IN_DATABASE_CALL, "C", "-", "low"
    out.notes.append(locus_note)


def panel_mixture(
    results: list[LocusResult],
    call_species: set[str],
    params: dict,
    mtbc_parts: frozenset[str] = frozenset(),
    aliases: dict[str, str] | None = None,
) -> tuple[list[dict[str, str]], str]:
    """Per species other than the call: loci that meet the fraction and read conditions (MTBC: one entry;
    taxa of limitation_note groups under their display name)."""
    aliases = aliases or {}
    call_parts = _with_mtbc(call_species, mtbc_parts)
    call_parts |= {aliases.get(p, p) for p in call_parts}
    fmin, nmin, kmin = (
        params["species.mixture_min_fraction"],
        params["species.mixture_min_reads"],
        params["species.mixture_min_loci"],
    )
    per: dict[str, list[tuple[str, int, float]]] = {}
    for r in results:
        if not r.pairs:
            continue
        agg: dict[str, int] = {}
        for bucket, n in r.counts.items():
            if bucket == "ambiguous" or bucket.startswith("group:"):
                continue
            name = (
                MTBC_NAME if species_part(bucket) in mtbc_parts else aliases.get(species_part(bucket), bucket)
            )
            agg[name] = agg.get(name, 0) + n
        for name, n in sorted(agg.items()):
            if species_part(name) not in call_parts:
                per.setdefault(name, []).append((r.locus, n, n / r.pairs))
    rows = []
    for sp, hits in sorted(per.items()):
        full = [h for h in hits if h[1] >= nmin and h[2] >= fmin]
        part = [h for h in hits if h[1] >= nmin or h[2] >= fmin]
        units = {RRN_UNIT.get(h[0], h[0]) for h in full}
        if len(units) >= kmin:
            level = "co-detection"
        elif part:
            level = "low-level signal"
        else:
            continue
        rows.append(
            {
                "species": sp,
                "level": level,
                "loci": ";".join(f"{lc}:{n}:{f:.4f}" for lc, n, f in sorted(hits)),
                "ntc": "no NTC input",
            }
        )
    rows.sort(
        key=lambda x: (
            x["level"] != "co-detection",
            -max(int(p.split(":")[1]) for p in x["loci"].split(";")),
            x["species"],
        )
    )
    second = "-"
    if rows:
        x = rows[0]
        second = (
            f"{x['species']} ({x['level']}, "
            + ", ".join(
                f"{p.split(':')[0]} {float(p.split(':')[2]) * 100:.1f}%" for p in x["loci"].split(";")
            )
            + ")"
        )
    return rows, second


def wgs_mixture(
    bracken: list[tuple[str, float]],
    call_species: set[str],
    params: dict,
    mtbc_parts: frozenset[str] = frozenset(),
) -> tuple[list[dict[str, str]], str]:
    """gma_sdb Bracken species (MTBC already one entry, see bracken_species) other than the call."""
    lo, hi = params["species.wgs_mixture_ignore_below"], params["species.wgs_mixture_report_from"]
    call_parts = _with_mtbc(call_species, mtbc_parts)
    rows = []
    for name, frac in bracken:
        if species_part(name) in call_parts or frac < lo:
            continue
        rows.append(
            {
                "species": name,
                "level": "reported" if frac >= hi else "low-level",
                "loci": f"gma_sdb_bracken:{frac:.6f}",
                "ntc": "-",
            }
        )
    second = "-"
    if rows:
        x = rows[0]
        pct = float(x["loci"].split(":")[1]) * 100
        second = f"{x['species']} ({x['level']}, {pct:.2f}% of mycobacterial reads)"
    return rows, second
