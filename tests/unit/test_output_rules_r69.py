"""Output rules r6.9 (§92 draft output rules 2-4, 7; synthetic values)."""

from __future__ import annotations

import pytest

from gma_core.errors import SchemaError
from gma_core.interpret.species import GATE_DETECTED, SpeciesCall
from gma_core.interpret.stages import QC_KEYS, SPECIES_COLUMNS, summary_row
from gma_core.judge import lineage as ln
from gma_core.judge.tables import variant_counts
from gma_core.outputs import SUMMARY_FILE, check_list_cells, columns_for, join_list, list_separator


def _call(gate: str) -> SpeciesCall:
    return SpeciesCall("S1", "ok", "Mycobacterium tuberculosis", "900", "0.9", "x", "0.9", "0.9", "1",
                       "0.1", gate, "-", "none", "0.0")


# ---------------------------------------------------------------- rule 2: list separator inside a phrase
def test_join_list_refuses_an_element_with_the_separator() -> None:
    assert join_list(["Minor variant: not used for U", "Heteroresistance"], "; ") == (
        "Minor variant: not used for U; Heteroresistance")
    assert join_list([], ";") == "-" and join_list(["", "a"], ";") == "a"
    with pytest.raises(SchemaError, match="list separator"):
        join_list(["Minor variant; not used for U"], "; ", "drug_calls Note")
    with pytest.raises(SchemaError, match="list separator"):
        join_list(["a", "b;c"], ";")


def test_list_columns_declared_and_checked_before_writing() -> None:
    assert list_separator(SUMMARY_FILE, "Note") == ";"
    assert list_separator(SUMMARY_FILE, "INH_Mutation") == ";"
    assert list_separator("drug_calls.tsv", "Note") == "; "
    assert list_separator(SUMMARY_FILE, "DR_Type") is None
    cols = ["Sample", "Note"]
    check_list_cells(SUMMARY_FILE, cols, [{"Sample": "S1", "Note": "a;b"}, {"Sample": "S2", "Note": "-"}])
    with pytest.raises(SchemaError, match="empty list element"):
        check_list_cells(SUMMARY_FILE, cols, [{"Sample": "S1", "Note": "a;;b"}])
    with pytest.raises(SchemaError, match="empty list element"):
        check_list_cells("drug_calls.tsv", ["Sample", "Note"], [{"Sample": "S1", "Note": "a; "}])


def test_note_phrases_have_no_list_separator() -> None:
    from gma_core.interpret.species import note_mixed
    from gma_core.judge.amp import note_text

    c = SpeciesCall("S1", "ok", "Mycobacterium tuberculosis", "900", "0.8", "x", "0.8", "0.8", "1", "0.1",
                    GATE_DETECTED, "-", "Mycobacterium avium", "0.15")
    phrases = [note_mixed(c), note_text(0.1234, 8), note_text(None, 0),
               ln.mixed_lineage_note(30, 3, 2, 40, 0.10)]
    assert all(";" not in p for p in phrases), phrases
    assert note_mixed(c) == ("Possible mixed or contaminated sample (MTBC fraction 0.800, top non-MTBC: "
                             "Mycobacterium avium 0.150)")
    assert note_text(0.1234, 8) == (
        "VAF may be underestimated (primer overlap, primer-trimmed VAF 12.34%, DP 8)")


# ---------------------------------------------------------------- rule 3: batch-mode species columns
def test_batch_mode_species_columns_are_na() -> None:
    qc = dict.fromkeys(QC_KEYS, "1") | {"Mixed_flag": "no", "Mixed_note": "-"}
    cols = columns_for(SUMMARY_FILE, "WGS")
    batch = summary_row(cols, "WGS", "whov3", _call(GATE_DETECTED), qc, batch_mode=True)
    normal = summary_row(cols, "WGS", "whov3", _call(GATE_DETECTED), qc)
    for col in SPECIES_COLUMNS:
        if col in cols:
            assert batch[col] == "N/A" and normal[col] == "N/A", col  # §96 C: no NA_DEV (release candidate)


# ---------------------------------------------------------------- rule 4: mixed-lineage note
def test_mixed_lineage_counts_and_note() -> None:
    ad = "\n".join([
        "100\t90,10",     # depth 100, minor 10% -> mixed
        "200\t36,4",      # depth 40, minor 10% -> mixed (both at the limits)
        "300\t39,1",      # depth 40, minor 2.5% -> deep, not mixed
        "400\t20,19",     # depth 39 -> not counted
        "500\t50",        # one allele -> deep, not mixed
        "600\t30,8,7",    # depth 45, second allele 8/45 -> mixed
        "700\t.",         # no AD -> depth 0
    ]) + "\n"
    deep, mixed = ln.mixed_lineage_counts(ad, 40, 0.10)
    assert (deep, mixed) == (5, 3)
    assert ln.mixed_lineage_note(deep, mixed, 2, 40, 0.10) == (
        "Possible mixed lineage (3 of 5 lineage markers with a minor allele >= 10% at depth >= 40x)")
    assert ln.mixed_lineage_note(deep, 1, 2, 40, 0.10) == "-"


def test_mixed_lineage_note_in_summary_note() -> None:
    qc = dict.fromkeys(QC_KEYS, "1") | {"Mixed_flag": "yes", "Mixed_note": "Possible mixed x"}
    lineage = {"Main_lineage": "lineage4", "Sub_lineage": "lineage4.1", "Lineage_score": "100.00",
               "Lineage_second": "lineage4", "Lineage_score_gap": "1.12", "Lineage_main_score_gap": "3.37",
               "Lineage_markers_used": "178",
               "mixed_lineage_note": "Possible mixed lineage (3 of 120 lineage markers with a minor allele "
                                     ">= 10% at depth >= 40x)"}
    judged = {"DR_Type": "DS-TB", "Note": "Uncertain: BDQ", "RAV_count": "0", "Other_variant_count": "0",
              "Large_deletion": "-"}
    for batch in (False, True):
        row = summary_row(columns_for(SUMMARY_FILE, "WGS"), "WGS", "whov3", _call(GATE_DETECTED), qc,
                          lineage, judged, batch_mode=batch)
        assert row["Note"] == ("Possible mixed x;Possible mixed lineage (3 of 120 lineage markers with a "
                               "minor allele >= 10% at depth >= 40x);Uncertain: BDQ")


# ---------------------------------------------------------------- rule 7: RAV_count per unique variant
def _row(pos: str, ref: str, alt: str, rav: str, reported: str = "Yes", nc: str = "-") -> dict[str, str]:
    return {"Position": pos, "REF": ref, "ALT": alt, "RAV": rav, "Reported": reported, "NC_Change": nc}


def test_rav_and_other_counts_per_unique_variant() -> None:
    rows = [
        _row("761155", "C", "T", "Yes"),                    # rpoB S450L, entry 1
        _row("761155", "C", "T", "Yes"),                    # the same variant, entry 2 (another drug)
        _row("2155168", "C", "G", "Yes"),                   # katG S315T
        _row("1673425", "C", "T", "-"),                     # other variant, two rows
        _row("1673425", "C", "T", "-"),
        _row("4247429", "A", "G", "-"),                     # RAV in one row, other in another: RAV only
        _row("4247429", "A", "G", "Yes"),
        _row("7570", "C", "T", "Yes", reported="No"),       # not reported
        _row("2153889", "-", "-", "Yes", nc="2153889-2156111"),  # one deletion under two genes
        _row("2154000", "-", "-", "Yes", nc="2153889-2156111"),
        _row("4407000", "-", "-", "-", nc="4407000-4408000"),
    ]
    assert variant_counts(rows) == (4, 2)  # rows counted before: RAV 6, other 4
