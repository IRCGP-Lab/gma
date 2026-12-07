"""Sample-level depth QC (§85; gma_core.interpret.sample_qc)."""

from __future__ import annotations

from collections import Counter
from pathlib import Path

from gma_core.interpret import sample_qc as sq


def test_pass() -> None:
    out = sq.summarize(Counter({30: 96, 10: 4}), "genome", True, 15, 0.95)
    assert out == {"scope": "genome", "positions": "100", "median_depth": "30", "ge20x_positions": "96",
                   "ge20x_rate": "96.00", "who_depth_qc": "PASS", "note": "-"}


def test_median_below_15() -> None:
    out = sq.summarize(Counter({14: 60, 40: 40}), "genome", True, 15, 0.95)
    assert out["who_depth_qc"] == "FAIL" and out["median_depth"] == "14"
    assert out["note"] == "Sample depth below WHO QC (median 14x, 40.00% of genome ≥20x)"


def test_share_below_95_percent() -> None:
    out = sq.summarize(Counter({50: 94, 19: 6}), "genome", True, 15, 0.95)
    assert (out["who_depth_qc"], out["median_depth"], out["ge20x_rate"]) == ("FAIL", "50", "94.00")
    assert out["note"] == "Sample depth below WHO QC (median 50x, 94.00% of genome ≥20x)"
    edge = sq.summarize(Counter({50: 95, 19: 5}), "genome", True, 15, 0.95)
    assert edge["who_depth_qc"] == "PASS"  # 95% exactly passes (>=)


def test_target_metrics_have_no_criterion() -> None:
    out = sq.summarize(Counter({5: 10}), "target", False, 15, 0.95)
    got = (out["who_depth_qc"], out["note"], out["median_depth"], out["ge20x_rate"])
    assert got == ("N/A", "-", "5", "0.00")


def test_median_of_even_count_and_histogram(tmp_path: Path) -> None:
    assert sq.median_of(Counter({10: 2, 11: 2})) == 10.5 and sq.fmt_median(10.5) == "10.5"
    q = tmp_path / "q.tsv"
    q.write_text("NC_000962.3\t2\t30\t.\nNC_000962.3\t2\t99\t1\nNC_000962.3\t3\t25\t.\nNC_000962.3\t9\t40\t.\n")
    hist = sq.histogram(q, [(1, 4)])  # position 1 and 4 without a record count 0; 9 is outside
    assert hist == Counter({0: 2, 30: 1, 25: 1})


def test_bed_intervals(tmp_path: Path) -> None:
    bed = tmp_path / "t.bed"
    bed.write_text("NC_000962.3\t9\t20\tx\nNC_000962.3\t15\t30\ty\nNC_000962.3\t40\t40\tz\n")
    assert sq.bed_intervals(bed) == [(10, 30)]  # 0-based half-open; zero-length row skipped


def test_amplicon_depths_and_summary_rule(tmp_path) -> None:
    """v2.1 E2 (PI 11-29 c): per-amplicon median depth (every insert on its own); pass rate only with a
    minimum; QC_Status FAIL below qc.amp_min_amplicon_pass_rate (0 = v2.0)."""
    from gma_core.interpret import sample_qc

    bed = tmp_path / "inserts.bed"
    bed.write_text("NC_000962.3\t99\t110\tA1\tPool1\nNC_000962.3\t104\t120\tA2\tPool2\n"
                   "NC_000962.3\t199\t210\tA3\tPool1\n")
    ins = sample_qc.named_inserts(bed)
    assert ins == [(100, 110, "A1"), (105, 120, "A2"), (200, 210, "A3")]
    depths = {p: 100 for p in range(100, 121)} | {p: 3 for p in range(200, 211)}
    text, f = sample_qc.amplicon_depths(depths, ins, 0)
    assert text.splitlines()[1:] == ["A1\t100\t110\t100", "A2\t105\t120\t100", "A3\t200\t210\t3"]
    assert (f["amplicons"], f["amplicons_at_or_above"], f["amplicon_pass_rate"]) == ("3", "-", "-")
    _, f = sample_qc.amplicon_depths(depths, ins, 50)
    assert (f["amplicons_at_or_above"], f["amplicon_pass_rate"]) == ("2", "66.67")
