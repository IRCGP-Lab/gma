"""Output rows of the judgement (output map r6.1; DECISIONS §75, §83).

variants.tsv    one row per (record, selected entry) with a catalogue/rule/TB-Profiler hit,
                excluded records (Reported=No) and large deletions (WGS, Hyb)
drug_calls.tsv  one row per (sample, drug)
summary fields  DR_Type, Note, RAV_count, Other_variant_count, Large_deletion,
                <DRUG>_Mutation, <DRUG>_gDST
"""

from __future__ import annotations

from ..outputs import join_list
from .calls import SampleJudgement
from .lookup import Hit
from .rdb import Rdb


def _j(items, sep: str = ";") -> str:
    return join_list(items, sep, "judgement table")


def _vaf(v: float) -> str:
    return f"{v * 100:.2f}"


def _deletion_notes(d) -> list[str]:
    """The notes of a deletion row: its own, then each per-drug note once (v2.2 3.10)."""
    out = list(d.notes)
    for x in sorted(d.drug_notes):
        for n in d.drug_notes[x]:
            if n not in out:
                out.append(n)
    return out


def variant_rows(sample: str, sj: SampleJudgement, rdb: Rdb) -> list[dict[str, str]]:
    rows = []
    for rr in sj.records:
        rec = rr.rec
        if rr.excluded:
            s = rec.selected[0] if rec.selected else None
            rows.append({
                "Sample": sample, "Position": str(rec.pos), "REF": rec.ref, "ALT": rec.alt,
                "Depth": str(rec.depth), "VAF": _vaf(rec.vaf), "Variant": (s.name if s else "") or "-",
                "Other_names": _j(rec.other_names, "; "), "Variant_type": (s.effect if s else "") or "-",
                "Gene": (s.gene if s else "") or "-", "Gene_ID": (s.locus_tag if s else "") or "-",
                "NC_Change": (s.hgvs_c if s else "") or "-", "AA_change": (s.hgvs_p if s else "") or "-",
                "RAV": "-", "Drug": "-", "WHO_group": "-", "Evidence_level": "-", "Resistance_level": "-",
                "Overlap_level": "-", "Note": _j(rr.notes, "; "), "CSQ_check": rec.csq_check,
                "Reported": "No"})
            continue
        by_sel: dict[int, list[Hit]] = {}
        for h in rr.hits:
            by_sel.setdefault(id(h.sel), []).append(h)
        for s in rec.selected:
            hits = by_sel.get(id(s), [])
            if not hits:
                continue
            drugs = sorted({h.drug for h in hits})
            first = {d: next(h for h in hits if h.drug == d) for d in drugs}
            notes = list(rr.notes)
            for h in hits:
                for n in h.notes + h.flags:
                    if n not in notes:
                        notes.append(n)
            levels = sorted({h.overlap_level for h in hits if h.overlap_level})
            rav = rr.reported and any(h.call == "R" for h in hits)
            rows.append({
                "Sample": sample, "Position": str(rec.pos), "REF": rec.ref, "ALT": rec.alt,
                "Depth": str(rec.depth), "VAF": _vaf(rec.vaf), "Variant": s.name or "-",
                "Other_names": _j(first[drugs[0]].other_names, "; "), "Variant_type": s.effect or "-",
                "Gene": s.gene or "-", "Gene_ID": s.locus_tag or "-", "NC_Change": s.hgvs_c or "-",
                "AA_change": s.hgvs_p or "-", "RAV": "Yes" if rav else "-", "Drug": ";".join(drugs),
                "WHO_group": ";".join(first[d].grade or "-" for d in drugs),
                "Evidence_level": ";".join(first[d].evidence or "-" for d in drugs),
                "Resistance_level": ";".join(first[d].resistance_level or "-" for d in drugs),
                "Overlap_level": ";".join(levels) or "-", "Note": _j(notes, "; "),
                "CSQ_check": rec.csq_check, "Reported": "Yes" if rr.reported else "No"})
    spans = {r["gene"]: r for r in rdb.large_deletion}
    for d in sj.deletions:
        drugs = sorted({x for dd in d.drugs for x in [dd, *rdb.children(dd)]})
        lof = {dd: rdb.lof.get((d.gene, rdb.parent(dd)), {}).get("assigned_grade", "") for dd in drugs}
        # v2.2 3.2: the view of the drug call (a drug R by a variant keeps the deletion's v2.1 call)
        rr = {x: (sj.calls[x].r_row if x in sj.calls else False) for x in drugs}

        def call(x: str, d=d, rr=rr) -> str:
            return d.call_for(rdb.parent(x), rr[x])

        def ev(x: str, d=d, rr=rr) -> str:
            return d.evidence_for(rdb.parent(x), rr[x])
        rows.append({
            "Sample": sample, "Position": str(d.regions[0][0]), "REF": "-", "ALT": "-", "Depth": "-",
            "VAF": "-", "Variant": f"{d.gene}_deletion", "Other_names": d.text(),
            "Variant_type": "large_deletion" if not any(n.startswith("Amplicon dropout") for n in d.notes)
            else "amplicon_dropout", "Gene": d.gene,
            "Gene_ID": spans[d.gene]["locus_tag"] if d.gene in spans else (d.locus_tag or "-"),
            "NC_Change": ",".join(f"{a}-{b}" for a, b in d.regions), "AA_change": "-",
            # v2.1 (PI 11-30 pm 3): a whov3 LoF partial deletion has a call per (parent) drug
            "RAV": "Yes" if any(call(x) == "R" for x in drugs) else "-",
            "Drug": ";".join(drugs),
            "WHO_group": ";".join((lof[x] if ev(x) == "WHO v3" and lof[x] else "-") for x in drugs),
            "Evidence_level": ";".join(ev(x) or "-" for x in drugs),
            "Resistance_level": ";".join(rdb.gene_level(x, d.gene) if call(x) == "R" and
                                         rdb.gene_level(x, d.gene) else "-" for x in drugs),
            "Overlap_level": "Rule",
            "Note": _j(_deletion_notes(d) + (["Whole gene"] if d.whole else []), "; "),
            "CSQ_check": "N/A", "Reported": "Yes"})
    return rows


def drug_call_rows(sample: str, sj: SampleJudgement) -> list[dict[str, str]]:
    return [{"Sample": sample, "Drug": c.drug, "gDST": c.value, "Evidence_level": c.evidence,
             "Resistance_level": c.level, "Mutation": c.mutation, "Note": _j(c.notes, "; ")}
            for c in sj.calls.values()]


def variant_key(row: dict[str, str]) -> tuple[str, ...]:
    """One variant: (Position, REF, ALT); a large deletion (REF and ALT '-'): its regions (NC_Change), so the
    rows of one deletion under several genes count once (§92 draft output rule 7)."""
    if row["REF"] == "-" and row["ALT"] == "-":
        return ("deletion", row["NC_Change"])
    return (row["Position"], row["REF"], row["ALT"])


def variant_counts(vrows: list[dict[str, str]]) -> tuple[int, int]:
    """(RAV_count, Other_variant_count) per unique variant of the reported rows: RAV when any of its rows is
    RAV; other = reported variants with no RAV row (r6.9; before: one count per variant row)."""
    rav = {variant_key(r) for r in vrows if r["Reported"] == "Yes" and r["RAV"] == "Yes"}
    other = {variant_key(r) for r in vrows if r["Reported"] == "Yes" and r["RAV"] == "-"} - rav
    return len(rav), len(other)


def summary_fields(sj: SampleJudgement, vrows: list[dict[str, str]]) -> dict[str, str]:
    n_rav, n_other = variant_counts(vrows)
    out = {"DR_Type": sj.dr_type, "Note": _j(sj.sample_notes, ";"),
           "RAV_count": str(n_rav),
           "Other_variant_count": str(n_other),
           "Large_deletion": _j([d.text() for d in sj.deletions
                                 if not any(n.startswith("Amplicon dropout") for n in d.notes)], ";")}
    for c in sj.calls.values():
        out[f"{c.drug}_Mutation"] = c.mutation
        out[f"{c.drug}_gDST"] = c.value
    return out
