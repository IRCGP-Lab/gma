"""Poly-G warning by the instrument chemistry of the read names (v2.1 E6; PI 11-29)."""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from gma_core.upstream import Instrument, first_read_name, instrument_of, poly_g_assessment


@pytest.mark.parametrize("name, inst_id, chem", [
    ("@M00123:45:000000000-ABCDE:1:1101:15589:1331 1:N:0:1", "M00123", "four-colour"),  # MiSeq
    ("@MN00456:12:000H3:1:11101:100:200 1:N:0:2", "MN00456", "two-colour"),  # MiniSeq, not MiSeq
    ("@NB501234:88:HXXXXBGXB:1:11101:10000:1000 1:N:0:ACGT", "NB501234", "two-colour"),  # NextSeq 500
    ("@VH00789:3:AAAB:1:1101:1:2 1:N:0:1", "VH00789", "two-colour"),  # NextSeq 2000
    ("@A00111:222:HABC:2:1101:3:4 1:N:0:1", "A00111", "two-colour"),  # NovaSeq 6000
    ("@SYN-READ.1 M00999:1:000000000-A1B2C:1:1101:1:1 length=151", "M00999", "four-colour"),  # SRA
    ("@SYN-READ.1 1 length=151", "-", "unknown"),
    ("@read1", "-", "unknown"),
    ("", "-", "unknown"),
])
def test_instrument_of(name, inst_id, chem) -> None:
    inst = instrument_of(name)
    assert (inst.id, inst.chemistry) == (inst_id, chem)


def test_poly_g_assessment_by_chemistry() -> None:
    g = [("S_R1", 72.5), ("S_R2", 41.0)]
    rows, notes = poly_g_assessment(g, Instrument("M00123", "MiSeq", "four-colour"))
    assert rows[0] == "read\tmax_per_base_G_percent\tpoly_g_warning\tinstrument\tchemistry"
    assert rows[1:] == ["S_R1\t72.50\tno\tM00123\tfour-colour", "S_R2\t41.00\tno\tM00123\tfour-colour"]
    assert len(notes) == 1 and "not poly-G" in notes[0] and "NextSeq" not in notes[0]
    rows, notes = poly_g_assessment(g, Instrument("NB501234", "NextSeq 500/550", "two-colour"))
    assert rows[1].split("\t")[2] == "yes" and rows[2].split("\t")[2] == "no"
    assert notes == ["possible poly-G in S_R1 (per-base G 72.5% > 60%; two-colour instrument "
                     "NextSeq 500/550); "
                     "consider upstream.nextseq_trim"]
    rows, notes = poly_g_assessment(g, Instrument("-", "unknown", "unknown"))
    assert rows[1].split("\t")[2] == "yes" and "low base diversity" in notes[0] and "NextSeq" not in notes[0]
    rows, notes = poly_g_assessment([("S_R1", 30.0)], Instrument("-", "unknown", "unknown"))
    assert notes == [] and rows[1].endswith("\tno\t-\tunknown")


def test_first_read_name(tmp_path: Path) -> None:
    fq = tmp_path / "r1.fastq.gz"
    with gzip.open(fq, "wt") as h:
        h.write("@M00123:1:FC:1:1:1:1 1:N:0:1\nACGT\n+\nIIII\n")
    assert first_read_name(fq) == "@M00123:1:FC:1:1:1:1 1:N:0:1"
    assert first_read_name(tmp_path / "missing.fastq.gz") == ""
