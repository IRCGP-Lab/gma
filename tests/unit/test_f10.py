"""F10: species call, MTBC gate, v1 QC values and summary rows (TASK B-1)."""

from __future__ import annotations

from pathlib import Path

import pytest
from conftest import QC_MTBC, make_v1_sample, write_bracken, write_fastqc

from gma_core import NOT_REPORTED as DEVELOPMENT_VALUE  # §96 C: N/A in the release candidate
from gma_core.errors import InputError
from gma_core.interpret import v1files
from gma_core.interpret.species import (
    GATE_DETECTED,
    GATE_NOT_DETECTED,
    GATE_NOT_EVALUATED,
    SpeciesCall,
    call_species,
    format_cutoff,
    format_fraction,
    note_not_detected,
    runs_resistance_analysis,
)
from gma_core.interpret.stages import summary_row, unimplemented_columns
from gma_core.interpret.v1compat import V1_MTBC_LABELS, label_mtbc_fraction
from gma_core.outputs import SUMMARY_FILE, columns_for

# synthetic MTBC subtree (taxids as in the WGS Kraken2 database: M. tuberculosis,
# variant bovis, M. canetti, M. orygis, a 'complex sp.' species, the root 77643)
TAXIDS = frozenset({"77643", "1773", "1765", "78331", "1305738", "2583589"})


def call(tmp_path: Path, rows, cutoff: float = 0.1) -> SpeciesCall:
    path = write_bracken(tmp_path / "x.S.braken", rows)
    return call_species("S1", "bracken_species", path, TAXIDS, cutoff)


def test_top_species_v1_rule(tmp_path: Path) -> None:
    c = call(tmp_path, [("Mycobacterium avium", 1764, 10, 0.3),
                        ("Mycobacterium intracellulare", 1767, 30, 0.6),
                        ("Mycobacterium chimaera", 222805, 30, 0.6)])
    # first row with the largest fraction wins (strict '>'), as in v1
    assert (c.species, c.species_reads, c.species_fraction) == ("Mycobacterium intracellulare", "30",
                                                                "60.00")
    assert c.species_source.endswith("x.S.braken:3")
    assert c.mtbc_gate == GATE_NOT_DETECTED and c.mtbc_fraction == "0.000000"


def test_gate_sums_the_taxid_list(tmp_path: Path) -> None:
    c = call(tmp_path, [("Mycobacterium avium", 1764, 900, 0.9),
                        ("Mycobacterium tuberculosis", 1773, 60, 0.06),
                        ("Mycobacterium tuberculosis variant bovis", 1765, 40, 0.04)])
    assert c.species == "Mycobacterium avium"
    assert c.mtbc_fraction == "0.100000" and c.mtbc_rows == "2" and c.mtbc_gate == GATE_DETECTED


def test_gate_counts_taxids_not_names(tmp_path: Path) -> None:
    """DECISIONS §79: 'Mycobacterium canetti' and 'complex sp.' rows count; names do not matter."""
    rows = [("Mycobacterium avium", 1764, 850, 0.85),
            ("Mycobacterium canetti", 78331, 80, 0.08),
            ("Mycobacterium tuberculosis complex sp. N0052", 2583589, 30, 0.03),
            ("Mycobacterium tuberculosis", 1773, 40, 0.04)]
    c = call(tmp_path, rows)
    assert c.mtbc_gate == GATE_DETECTED and c.mtbc_fraction == "0.150000" and c.mtbc_rows == "3"
    # the v1 labels count only M. tuberculosis here (kept for the v1 comparison)
    total, n = label_mtbc_fraction(v1files.parse_bracken(tmp_path / "x.S.braken"))
    assert (round(total, 6), n) == (0.04, 1)
    # a name that matches a v1 label but carries a taxid outside the list is not counted
    c = call(tmp_path, [("Mycobacterium bovis", 999999, 900, 1.0)])
    assert c.mtbc_gate == GATE_NOT_DETECTED and c.mtbc_rows == "0"


def test_gate_boundary(tmp_path: Path) -> None:
    c = call(tmp_path, [("Mycobacterium tuberculosis", 1773, 99, 0.09999)])
    assert c.mtbc_gate == GATE_NOT_DETECTED and c.mtbc_fraction == "0.099990"
    c = call(tmp_path, [("Mycobacterium tuberculosis", 1773, 99, 0.1)])
    assert c.mtbc_gate == GATE_DETECTED
    c = call(tmp_path, [("Mycobacterium tuberculosis", 1773, 99, 0.1)], cutoff=0.2)
    assert c.mtbc_gate == GATE_NOT_DETECTED and c.mtbc_cutoff == "0.2"


def test_v1_labels_kept_for_comparison_only() -> None:
    assert len(V1_MTBC_LABELS) == 11 and "Mycobacterium canettii" in V1_MTBC_LABELS


@pytest.mark.parametrize("fraction, cutoff, expected", [
    (0.05316, 0.1, "MTBC not detected (fraction 0.053 < 0.10)"),
    (0.0, 0.1, "MTBC not detected (fraction 0.000 < 0.10)"),
    (0.0996, 0.1, "MTBC not detected (fraction 0.0996 < 0.10)"),
    (0.09999996, 0.1, "MTBC not detected (fraction 0.099999 < 0.10)"),
    (0.12, 0.125, "MTBC not detected (fraction 0.120 < 0.125)"),
    (0.3, 0.5, "MTBC not detected (fraction 0.300 < 0.50)"),
])
def test_note_wording(fraction: float, cutoff: float, expected: str) -> None:
    c = SpeciesCall("S1", "OK", "x", "1", "1.00", "x:2", f"{fraction:.6f}", repr(fraction), "0",
                    repr(cutoff), GATE_NOT_DETECTED, "-", "none", "0.0")
    assert note_not_detected(c) == expected
    assert "resistance analysis" not in expected


def test_number_formats() -> None:
    assert format_cutoff(0.1) == "0.10" and format_cutoff(0.05) == "0.05"
    assert format_cutoff(0.125) == "0.125" and format_cutoff(1.0) == "1.00"
    assert format_fraction(0.0534, 0.1) == "0.053" and format_fraction(0.0995, 0.1) == "0.0995"


def test_only_gate_passing_samples_go_to_resistance_analysis() -> None:
    assert runs_resistance_analysis(GATE_DETECTED)
    assert not runs_resistance_analysis(GATE_NOT_DETECTED)
    assert not runs_resistance_analysis(GATE_NOT_EVALUATED)


def test_header_only_bracken(tmp_path: Path) -> None:
    c = call(tmp_path, [])
    assert (c.species, c.species_reads, c.species_fraction, c.species_source) == ("-",) * 4
    assert c.mtbc_gate == GATE_NOT_DETECTED and c.mtbc_fraction == "0.000000"


def test_bracken_missing_is_not_evaluated(tmp_path: Path) -> None:
    k = tmp_path / "x.kreport"
    k.write_text("99.99\t26694\t26694\t0\t0\tU\t0\tunclassified\n"
                 "0.01\t2\t0\t5\t5\tR\t1\troot\n")
    c = call_species("S1", "kraken2_report", k, TAXIDS, 0.1)
    assert c.classified_reads == "2"
    assert c.mtbc_gate == GATE_NOT_EVALUATED and c.species == "-"


def test_species_call_round_trip(tmp_path: Path) -> None:
    c = call(tmp_path, [("Mycobacterium tuberculosis", 1773, 9, 1.0)])
    p = tmp_path / "c.tsv"
    p.write_text(c.to_tsv())
    assert SpeciesCall.from_tsv(p) == c


@pytest.mark.parametrize("bad", [
    "name\ttaxonomy_id\n",
    "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\t"
    "fraction_total_reads\nM\t1\tS\t1\t0\t1\n",
    "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\t"
    "fraction_total_reads\nM\t1\tS\t1\t0\t1\tx\n",
    "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\t"
    "fraction_total_reads\nM\t1\tS\t1\t0\t1\t1.5\n",
])
def test_malformed_bracken_fails(tmp_path: Path, bad: str) -> None:
    p = tmp_path / "bad.S.braken"
    p.write_text(bad)
    with pytest.raises(InputError, match="malformed Bracken"):
        call_species("S1", "bracken_species", p, TAXIDS, 0.1)


def test_fastqc_reads_v1_arithmetic(tmp_path: Path) -> None:
    r1 = write_fastqc(tmp_path / "r1.txt", {29: 10, 30: 30, 37: 60})
    r2 = write_fastqc(tmp_path / "r2.txt", {20: 50, 36: 50})
    assert v1files.fastqc_pair_reads(r1, r2) == ("200", "70.00")
    empty = write_fastqc(tmp_path / "e.txt", {})
    assert v1files.fastqc_pair_reads(empty, empty) == ("-", "-")
    broken = tmp_path / "b.txt"
    broken.write_text(">>Basic Statistics\tpass\n>>END_MODULE\n")
    with pytest.raises(InputError, match="no 'Per sequence quality scores'"):
        v1files.fastqc_pair_reads(broken, r2)


def test_judge_qc_is_strict_greater() -> None:
    kw = {"min_q30": 80.0, "min_depth": 30.0, "min_fraction": 50.0}
    assert v1files.judge_qc("80.01", "30.01", "50.01", **kw) == "PASS"
    assert v1files.judge_qc("80.00", "99", "99", **kw) == "FAIL"
    assert v1files.judge_qc("99", "30.00", "99", **kw) == "FAIL"
    assert v1files.judge_qc("99", "99", "-", **kw) == "FAIL"


@pytest.mark.parametrize("assay", ["WGS", "Hyb"])
def test_mapping_qc_values(tmp_path: Path, assay: str) -> None:
    out = make_v1_sample(tmp_path, "S1", [("Mycobacterium tuberculosis", 1773, 9, 1.0)], qc=QC_MTBC,
                         assay=assay)
    layout = v1files.V1Layout("S1", "S1", out)
    values = v1files.mapping_qc_values(v1files.mapping_qc_inputs(layout, assay), assay)
    assert values["Coverage_depth"] == "70.17" and values["Mapping_quality"] == "46.97"
    assert values["Mapped_reads"] == "900" and values["Mapped_rate"] == "90.00"
    assert values["Insert_size"] == "300.50" and values["100X_coverage_rate"] == "10.25"
    if assay == "Hyb":
        assert values["On_Target_Rate"] == "50.00" and values["SpikeIn_3_Depth"] == "30.00"
    else:
        assert "On_Target_Rate" not in values


def _call(gate: str) -> SpeciesCall:
    return SpeciesCall("S1", "OK", "Mycobacterium avium", "9", "90.00", "x:2", "0.053160",
                       "0.05316", "1", "0.1", gate, "-", "Mycobacterium avium", "0.9")


def _qc(value: str = "1") -> dict[str, str]:
    from gma_core.interpret.stages import QC_KEYS
    return dict.fromkeys(QC_KEYS, value)


def test_summary_row_non_mtbc() -> None:
    cols = columns_for(SUMMARY_FILE, "WGS")
    qc = _qc()
    for col in ("Coverage_depth", "QC_Status"):
        qc[col] = "N/A"
    row = summary_row(cols, "WGS", "whov3", _call(GATE_NOT_DETECTED), qc)
    assert row["Note"] == "MTBC not detected (fraction 0.053 < 0.10)"
    assert row["RIF_gDST"] == "N/A" and row["CAP_Mutation"] == "N/A" and row["DR_Type"] == "N/A"
    assert row["Main_lineage"] == "N/A" and row["QC_Status"] == "N/A"
    assert row["Species"] == "Mycobacterium avium" and row["Total_reads_raw"] == "1"
    assert row["Interpretation_mode"] == "WHO v3"
    assert row["Classified_rate"] == "1"  # v2.2 item 24: from qc_summary (read_stats)
    assert row["Duplicated_reads"] == row["Duplication_rate"] == "N/A"  # MTBC not detected


def test_summary_row_mtbc_and_modes() -> None:
    cols = columns_for(SUMMARY_FILE, "Amp")
    row = summary_row(cols, "Amp", "whov3", _call(GATE_DETECTED), _qc())
    assert row["RIF_gDST"] == DEVELOPMENT_VALUE and row["Note"] == "-"  # no judgement given
    assert row["PAS_gDST"] == "N/A" and row["PAS_Mutation"] == "N/A"  # whov3 mode
    assert row["Spoligotype"] == "N/A" and row["Duplication_rate"] == "N/A"  # Amp
    row = summary_row(cols, "Amp", "whov3_tbp_lit", _call(GATE_DETECTED), _qc())
    assert row["PAS_gDST"] == DEVELOPMENT_VALUE
    assert row["Interpretation_mode"] == "WHO v3 + TB-Profiler + Literature"


def test_unimplemented_columns_listed() -> None:
    for assay in ("WGS", "Hyb", "Amp"):  # v2.2 item 24: the last seven columns (read_stats) implemented
        assert unimplemented_columns(assay) == [], assay


def test_classified_reads_from_kraken_report(tmp_path: Path) -> None:
    k = tmp_path / "a.kreport"
    k.write_text("100.00\t26686\t26686\t0\t0\tU\t0\tunclassified\n")
    assert v1files.kraken_classified_reads(k) == 0
    k.write_text("50.00\t10\t10\tU\t0\tunclassified\n50.00\t10\t0\tR\t1\troot\n")
    assert v1files.kraken_classified_reads(k) == 10  # standard 6-column report


def test_bracken_failure_row() -> None:
    """DECISIONS §81: Species / lineage 'Not determined', drug columns 'sample QC failed'."""
    from gma_core.interpret.stages import QC_KEYS
    call = SpeciesCall("S1", "BRACKEN_OUTPUT_MISSING", "-", "-", "-", "-", "-", "-", "0", "0.1",
                       GATE_NOT_EVALUATED, "1", "-", "-")
    for assay in ("WGS", "Hyb", "Amp"):
        qc = dict.fromkeys(QC_KEYS, "N/A") | {"QC_Status": "FAIL", "Total_reads_raw": "100"}
        row = summary_row(columns_for(SUMMARY_FILE, assay), assay, "whov3_tbp_lit", call, qc)
        assert row["Species"] == "Not determined" and row["Species_Fraction"] == "N/A"
        assert row["Main_lineage"] == row["Sub_lineage"] == "Not determined"
        assert row["Spoligotype"] == ("N/A" if assay == "Amp" else "Not determined")
        assert row["RIF_gDST"] == row["PAS_Mutation"] == "Not assessable (sample QC failed)"
        assert row["DR_Type"] == "Not assessable (sample QC failed)"
        assert row["QC_Status"] == "FAIL" and row["Total_reads_raw"] == "100"
        assert row["Note"] == "Species not determined (1 classified reads)"


def test_mixed_flag_and_top_non_mtbc(tmp_path: Path) -> None:
    from gma_core.interpret.species import is_mixed, note_mixed
    c = call(tmp_path, [("Mycobacterium tuberculosis", 1773, 80, 0.8),
                        ("Mycobacterium avium", 1764, 15, 0.15),
                        ("Mycobacterium intracellulare", 1767, 5, 0.15)])
    assert (c.top_non_mtbc_name, c.top_non_mtbc_fraction) == ("Mycobacterium avium", "0.15")
    assert is_mixed(c, 0.9) and not is_mixed(c, 0.8)  # flag when below T (strict)
    assert note_mixed(c) == ("Possible mixed or contaminated sample (MTBC fraction 0.800, "
                             "top non-MTBC: Mycobacterium avium 0.150)")
    gated = call(tmp_path, [("Mycobacterium tuberculosis", 1773, 5, 0.05)])
    assert not is_mixed(gated, 0.9)  # only samples that passed the MTBC gate
    pure = call(tmp_path, [("Mycobacterium tuberculosis", 1773, 5, 1.0)])
    assert (pure.top_non_mtbc_name, pure.top_non_mtbc_fraction) == ("none", "0.0")


def test_mixed_note_in_summary_row() -> None:
    from gma_core.interpret.stages import QC_KEYS
    qc = dict.fromkeys(QC_KEYS, "1") | {"Mixed_flag": "yes", "Mixed_note": "Possible mixed x"}
    row = summary_row(columns_for(SUMMARY_FILE, "WGS"), "WGS", "whov3", _call(GATE_DETECTED), qc)
    assert row["Note"] == "Possible mixed x" and row["RIF_gDST"] == DEVELOPMENT_VALUE
    qc["Mixed_flag"] = "no"
    row = summary_row(columns_for(SUMMARY_FILE, "WGS"), "WGS", "whov3", _call(GATE_DETECTED), qc)
    assert row["Note"] == "-"


def test_summary_row_with_lineage_and_judgement() -> None:
    from gma_core.interpret.stages import QC_KEYS
    qc = dict.fromkeys(QC_KEYS, "1") | {"Mixed_flag": "yes", "Mixed_note": "Possible mixed x"}
    lineage = {"Main_lineage": "lineage4", "Sub_lineage": "lineage4.1", "Lineage_score": "100.00",
               "Lineage_second": "lineage4", "Lineage_score_gap": "1.12",
               "Lineage_main_score_gap": "3.37", "Lineage_markers_used": "178"}
    judged = {"DR_Type": "Hr-TB", "Note": "Uncertain: BDQ", "RAV_count": "1",
              "Other_variant_count": "3", "Large_deletion": "-", "RIF_gDST": "S", "INH_gDST": "R",
              "INH_Mutation": "katG_p.Ser315Thr_100.00", "PAS_gDST": "N/A"}
    row = summary_row(columns_for(SUMMARY_FILE, "WGS"), "WGS", "whov3", _call(GATE_DETECTED), qc,
                      lineage, judged)
    assert row["Note"] == "Possible mixed x;Uncertain: BDQ"
    assert row["DR_Type"] == "Hr-TB" and row["INH_gDST"] == "R" and row["RIF_gDST"] == "S"
    assert row["INH_Mutation"] == "katG_p.Ser315Thr_100.00" and row["Lineage_markers_used"] == "178"
    assert list(row)[list(row).index("Sub_lineage") + 1:list(row).index("Sub_lineage") + 6] == [
        "Lineage_score", "Lineage_second", "Lineage_score_gap", "Lineage_main_score_gap",
        "Lineage_markers_used"]
    assert row["Lineage_main_score_gap"] == "3.37"


def test_f10e_judgement_columns_are_not_compared_with_v1() -> None:
    """F10 (e) (§84): carried-over columns are compared with v1; judgement columns go to the regression."""
    import importlib.util

    from conftest import REPO
    spec = importlib.util.spec_from_file_location("f10_check", REPO / "scripts" / "f10_check.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    for col in ("DR_Type", "Main_lineage", "Sub_lineage", "RAV_count", "Other_variant_count",
                "Large_deletion", "RIF_gDST", "INH_Mutation"):
        assert mod.is_judgement(col)
    for col in ("Species", "QC_Status", "Coverage_depth", "Q30_reads_rate_raw", "Mapped_reads"):
        assert not mod.is_judgement(col)


def test_mtbc_gate_min_reads(tmp_path: Path) -> None:
    """v2.1 E1 (PI 11-29): the gate also needs the summed MTBC new_est_reads (0 = v2.0 gate)."""
    rows = [("Mycobacterium tuberculosis", 1773, 2, 0.4), ("Mycobacterium avium", 1764, 3, 0.6)]
    path = write_bracken(tmp_path / "x.S.braken", rows)
    v20 = call_species("S1", "bracken_species", path, TAXIDS, 0.1)
    assert (v20.mtbc_gate, v20.mtbc_reads, v20.mtbc_min_reads) == (GATE_DETECTED, "2", "0")
    low = call_species("S1", "bracken_species", path, TAXIDS, 0.1, min_reads=10)
    assert low.mtbc_gate == GATE_NOT_DETECTED
    assert note_not_detected(low) == "MTBC not detected (MTBC reads 2 < 10)"
    ok = call_species("S1", "bracken_species", path, TAXIDS, 0.1, min_reads=2)
    assert ok.mtbc_gate == GATE_DETECTED
    # a v2.0 species call file (no E1 fields) still reads
    f = tmp_path / "old.species_call.tsv"
    keep = [x for x in v20.to_tsv().splitlines()
            if not x.startswith(("mtbc_reads", "mtbc_min_reads", "coinfection_status"))]
    f.write_text("\n".join(keep) + "\n")
    old = SpeciesCall.from_tsv(f)
    assert (old.mtbc_gate, old.mtbc_reads, old.mtbc_min_reads) == (GATE_DETECTED, "-", "0")


def test_coinfection_tiers(tmp_path: Path) -> None:
    """v2.1 H1 (PI 11-29): gate passed with an NTM rank 1 in Bracken -> tier by the MTBC reads."""
    from gma_core.interpret.species import MIXED_SUSPECTED, MTBC_TRACE, NOT_REPORTED

    ntm1 = write_bracken(tmp_path / "n.S.braken", [("Mycobacterium tuberculosis", 1773, 30, 0.15),
                                                   ("Mycobacterium avium", 1764, 170, 0.85)])
    off = call_species("S1", "bracken_species", ntm1, TAXIDS, 0.1)
    assert (off.mtbc_gate, off.coinfection_status) == (GATE_DETECTED, "-")
    c = call_species("S1", "bracken_species", ntm1, TAXIDS, 0.1, coinfection=(50, 100))
    assert (c.mtbc_gate, c.coinfection_status) == (GATE_NOT_DETECTED, NOT_REPORTED)
    assert note_not_detected(c) == "MTBC not detected (MTBC reads 30 below the trace minimum, NTM rank 1)"
    c = call_species("S1", "bracken_species", ntm1, TAXIDS, 0.1, coinfection=(10, 100))
    assert (c.mtbc_gate, c.coinfection_status) == (GATE_NOT_DETECTED, MTBC_TRACE)
    assert not runs_resistance_analysis(c.mtbc_gate)
    assert note_not_detected(c) == ("MTBC trace (possible contamination, MTBC reads 30, NTM rank 1), "
                                    "no DR call")
    c = call_species("S1", "bracken_species", ntm1, TAXIDS, 0.1, coinfection=(10, 20))
    assert (c.mtbc_gate, c.coinfection_status) == (GATE_DETECTED, MIXED_SUSPECTED)
    mtb1 = write_bracken(tmp_path / "m.S.braken", [("Mycobacterium tuberculosis", 1773, 120, 0.6),
                                                   ("Mycobacterium avium", 1764, 80, 0.4)])
    c = call_species("S1", "bracken_species", mtb1, TAXIDS, 0.1, coinfection=(500, 1000))
    assert (c.mtbc_gate, c.coinfection_status) == (GATE_DETECTED, "-")  # MTBC rank 1: no tier
    assert SpeciesCall.from_tsv(_write(tmp_path / "c.tsv", c.to_tsv())) == c


def _write(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


def test_kraken_report_gate(tmp_path: Path) -> None:
    """v2.1 E3 (PI 11-29 c): without Bracken output, the gate from the Kraken2 report (switch; off = v2.0)."""
    k = tmp_path / "x.kreport"
    k.write_text("50.00\t100\t100\tU\t0\tunclassified\n"
                 "50.00\t100\t5\tR\t1\troot\n"
                 "40.00\t80\t0\tG1\t77643\tMycobacterium tuberculosis complex\n"
                 "40.00\t80\t80\tS\t1773\tMycobacterium tuberculosis\n"
                 "5.00\t10\t10\tS\t1764\tMycobacterium avium\n")
    assert call_species("S1", "kraken2_report", k, TAXIDS, 0.1).mtbc_gate == GATE_NOT_EVALUATED
    c = call_species("S1", "kraken2_report", k, TAXIDS, 0.1, kreport_root="77643")
    assert (c.mtbc_gate, c.mtbc_reads, c.classified_reads, c.mtbc_fraction) == (GATE_DETECTED, "80", "100",
                                                                                 "0.800000")
    assert c.species == "-" and c.bracken_status == "BRACKEN_OUTPUT_MISSING"
    low = call_species("S1", "kraken2_report", k, TAXIDS, 0.1, min_reads=100, kreport_root="77643")
    assert low.mtbc_gate == GATE_NOT_DETECTED
    assert note_not_detected(low) == ("MTBC not detected (Kraken2 report, no Bracken output: MTBC reads 80 "
                                      "< 100)")


def test_summary_amplicon_qc_rule() -> None:
    """v2.1 E2: Amp QC_Status FAIL with a Note when Amplicon_pass_rate is below the minimum (0 = v2.0)."""
    cols = columns_for(SUMMARY_FILE, "Amp")
    qc = _qc()
    qc["QC_Status"] = "PASS"
    dq = {"median_depth": "500", "ge20x_rate": "99.00", "note": "-", "amplicon_pass_rate": "80.00",
          "amplicon_min_median_depth": "50"}
    row = summary_row(cols, "Amp", "whov3", _call(GATE_DETECTED), qc, depth_qc=dq)
    assert (row["QC_Status"], row["Amplicon_pass_rate"], row["Note"]) == ("PASS", "80.00", "-")
    row = summary_row(cols, "Amp", "whov3", _call(GATE_DETECTED), qc, depth_qc=dq, amp_min_pass_rate=90.0)
    assert row["QC_Status"] == "FAIL"
    assert row["Note"] == "Amplicon QC: 80.00% of amplicons at median depth >= 50 (below 90%)"
    row = summary_row(cols, "Amp", "whov3", _call(GATE_DETECTED), qc, depth_qc=dq, amp_min_pass_rate=80.0)
    assert row["QC_Status"] == "PASS"
