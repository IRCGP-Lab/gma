"""Spoligotype (§96 A, D11): the v1 reading rule and the summary column per assay."""

from __future__ import annotations

from pathlib import Path

from gma_core.interpret.species import GATE_DETECTED, SpeciesCall
from gma_core.interpret.stages import read_spoligotype, summary_row
from gma_core.outputs import columns_for

SUMMARY = "gDST_summary.tsv"


def test_v1_reading_rule(tmp_path: Path) -> None:
    f = tmp_path / "S1.spologityping.out"
    f.write_text(
        "S1_Filtered_R1.fastq.gz&S1_Filtered_R2.fastq.gz\t0000000000000000000000000000000000111111111"
        "\t000000000003771\n"
    )
    assert read_spoligotype(f) == "000000000003771"
    f.write_text("a\t1\t000000000003771\nb\t1\t777777777760771\n")  # appended runs: the last code
    assert read_spoligotype(f) == "777777777760771"
    f.write_text("no code\n")
    assert read_spoligotype(f) == "-"
    assert read_spoligotype(tmp_path / "missing.out") == "-" and read_spoligotype(None) == "-"


def _row(assay: str, spoligotype: str | None) -> dict[str, str]:
    call = SpeciesCall(
        "S1",
        "OK",
        "Mycobacterium tuberculosis",
        "100",
        "99.00",
        "-",
        "0.990000",
        "0.99",
        "1",
        "0.1",
        GATE_DETECTED,
        "-",
        "none",
        "0.0",
    )
    columns = columns_for(SUMMARY, assay)
    qc = dict.fromkeys(columns, "x")
    return summary_row(columns, assay, "whov3", call, qc, None, None, None, None, spoligotype=spoligotype)


def test_summary_column() -> None:
    assert _row("WGS", "000000000003771")["Spoligotype"] == "000000000003771"
    assert _row("Hyb", "000000000003771")["Spoligotype"] == "000000000003771 (Research Use Only)"
    assert _row("Hyb", "-")["Spoligotype"] == "-"
    assert _row("Amp", "000000000003771")["Spoligotype"] == "N/A"  # Amp: not reported (§76)
