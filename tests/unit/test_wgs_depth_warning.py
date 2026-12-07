"""v2.1 WGS depth warning (PI 11-30 pm 5; qc.wgs_depth_warning_median, WGS profile 50): a WGS sample with
the WHO
depth QC PASS and a genome median depth below the value gets a summary Note; a FAIL sample keeps only its FAIL
note; Hyb and Amp are off. Note only (calls unchanged)."""

from __future__ import annotations

from gma_core.interpret.stages import depth_warning_note

NOTE = "Sample depth below 50x: minority variants (VAF 0.10) and partial deletions may be missed"


def test_depth_warning_note() -> None:
    ok = {"who_depth_qc": "PASS", "median_depth": "49"}
    assert depth_warning_note("WGS", ok, 50.0, 0.10) == NOTE
    assert depth_warning_note("WGS", {**ok, "median_depth": "50"}, 50.0, 0.10) is None
    assert depth_warning_note("WGS", {**ok, "who_depth_qc": "FAIL"}, 50.0, 0.10) is None  # FAIL note only
    assert depth_warning_note("WGS", ok, 0.0, 0.10) is None  # off
    assert depth_warning_note("Hyb", ok, 50.0, 0.10) is None
    assert depth_warning_note("Amp", ok, 50.0, 0.10) is None
    assert depth_warning_note("WGS", None, 50.0, 0.10) is None
    assert depth_warning_note("WGS", {**ok, "median_depth": "-"}, 50.0, 0.10) is None
    assert depth_warning_note("WGS", ok, 50.5, 0.15) == NOTE.replace("50x", "50.5x").replace("0.10", "0.15")
