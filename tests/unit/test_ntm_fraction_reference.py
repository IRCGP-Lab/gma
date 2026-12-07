"""GPDB 054-1: the reference script scripts/ntm_fraction_reference.py gives the engine's NTM fraction
(interpret.species.ntm_fraction_text) and its 0.02 decision (equal counts; exact sum of 1e-5 units, PI 12-03
night decision 26 B). Synthetic values only."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

from gma_core.errors import InputError
from gma_core.interpret.species import ntm_at_or_above, ntm_fraction_text, read_ntm_units

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "scripts" / "ntm_fraction_reference.py"
HEADER = ("name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\t"
          "fraction_total_reads\n")


def _lists(tmp: Path) -> tuple[Path, Path]:
    fam, mtbc = tmp / "fam.tsv", tmp / "mtbc.tsv"
    fam.write_text("taxid\tname\trank\n1762\tMycobacteriaceae\tfamily\n1773\tM. tuberculosis\tspecies\n"
                   "77643\tMTBC\tspecies group\n1764\tM. avium\tspecies\n1769\tM. leprae\tspecies\n"
                   "1781\tM. marinum\tspecies\n")
    mtbc.write_text("taxid\tname\trank\n1773\tM. tuberculosis\tspecies\n77643\tMTBC\tspecies group\n")
    return fam, mtbc


def _braken(path: Path, rows: list[tuple[str, str]]) -> Path:
    path.write_text(HEADER + "".join(f"sp{i}\t{t}\tS\t10\t0\t10\t{f}\n" for i, (t, f) in enumerate(rows)))
    return path


def _ref(braken: Path, fam: Path, mtbc: Path) -> dict[str, str]:
    out = subprocess.run([sys.executable, "-B", str(SCRIPT), str(braken), str(fam), str(mtbc)],
                         capture_output=True, text=True, check=True).stdout
    return dict(line.split("\t", 1) for line in out.splitlines())


def _engine(braken: Path, fam: Path, mtbc: Path, tmp: Path) -> dict[str, str]:
    ids = {p: frozenset(x.split("\t")[0] for x in p.read_text().splitlines()[1:]) for p in (fam, mtbc)}
    text = ntm_fraction_text("S1", "bracken_species", braken, ids[fam], ids[mtbc], str(braken), "f", "m")
    out = tmp / "ntm_fraction.tsv"
    out.write_text(text)
    fields = dict(line.split("\t", 1) for line in text.splitlines()[1:])
    units = read_ntm_units(out)
    above = units is not None and ntm_at_or_above(units, 0.02)  # the judge_stages rule
    fields["at_or_above"] = "yes" if above else "no"
    return fields


def test_reference_equals_the_engine(tmp_path: Path) -> None:
    fam, mtbc = _lists(tmp_path)
    cases = {
        # MTBC rows and taxa outside the family are not counted; NTM rows in file order
        "mixed": [("1773", "0.90000"), ("1764", "0.01500"), ("9999", "0.05000"), ("1781", "0.00600"),
                  ("77643", "0.01000")],
        "exact": [("1773", "0.98000"), ("1764", "0.01300"), ("1781", "0.00700")],    # 0.013 + 0.007 = 0.02
        # 0.00004 + 0.01996 = 0.019999999999999997 in double; exactly 0.02 in 1e-5 units
        "float_edge": [("1773", "0.98000"), ("1764", "0.00004"), ("1781", "0.01996")],
        "below": [("1773", "0.98001"), ("1764", "0.00004"), ("1781", "0.01995")],
        "none": [("1773", "1.00000")],
    }
    seen = {}
    for name, rows in cases.items():
        b = _braken(tmp_path / f"{name}.S.braken", rows)
        ref, eng = _ref(b, fam, mtbc), _engine(b, fam, mtbc, tmp_path)
        for k in ("ntm_rows", "ntm_fraction", "ntm_fraction_exact", "ntm_fraction_units", "at_or_above"):
            assert ref[k] == eng[k], (name, k)
        keys = ("ntm_rows", "ntm_fraction_exact", "ntm_fraction_units", "at_or_above")
        seen[name] = tuple(ref[k] for k in keys)
    assert seen["mixed"] == ("2", "0.02100", "2100", "yes")
    assert seen["exact"] == ("2", "0.02000", "2000", "yes")       # equal counts as at or above
    assert seen["float_edge"] == ("2", "0.02000", "2000", "yes")  # GPDB 054-1 4.1 (PI decision 26 B)
    assert seen["below"] == ("2", "0.01999", "1999", "no")
    assert seen["none"] == ("0", "0.00000", "0", "no")


def test_reference_reads_files_as_the_engine_does(tmp_path: Path) -> None:
    """GPDB 053-1 (definition draft 3, reference implementation 2): header order, unused rows with 6 fields,
    CR LF line ends and 0.009960; the reference stops with exit code 3 where the engine raises InputError."""
    fam, mtbc = _lists(tmp_path)
    ids = {p: frozenset(x.split("\t")[0] for x in p.read_text().splitlines()[1:]) for p in (fam, mtbc)}
    names = HEADER.rstrip("\n").split("\t")
    rows = [["sp0", "1773", "S", "10", "0", "10", "0.98000"],
            ["sp1", "1764", "S", "10", "0", "10", "0.01004"],
            ["sp2", "1781", "S", "10", "0", "10", "0.00996"],
            ["sp3", "9999", "S", "0", "0", "0", "0.00000"]]
    order = [1, 0, 2, 3, 4, 6, 5]
    body = "".join("\t".join(r) + "\n" for r in rows)
    files = {
        "reordered_header": "\t".join(names[i] for i in order) + "\n"
        + "".join("\t".join(r[i] for i in order) + "\n" for r in rows),
        "unused_row_6_fields": HEADER + "".join("\t".join(r) + "\n" for r in rows[:3])
        + "sp3\t9999\tS\t0\t0\t0\n",
        "not_an_integer_of_units": HEADER + "".join("\t".join(r) + "\n" for r in rows[:2])
        + "sp2\t1781\tS\t10\t0\t10\t0.009961\n",
    }
    for name, text in files.items():
        b = tmp_path / f"{name}.S.braken"
        b.write_text(text)
        ref = subprocess.run([sys.executable, "-B", str(SCRIPT), str(b), str(fam), str(mtbc)],
                             capture_output=True, text=True)
        assert ref.returncode == 3, name
        with pytest.raises(InputError):
            ntm_fraction_text("S1", "bracken_species", b, ids[fam], ids[mtbc], str(b), "f", "m")
    crlf = tmp_path / "crlf.S.braken"
    crlf.write_bytes((HEADER + body).replace("\n", "\r\n").encode())
    six = tmp_path / "six_decimals.S.braken"
    six.write_text(HEADER + "".join("\t".join(r) + "\n" for r in rows[:2])
                   + "sp2\t1781\tS\t10\t0\t10\t0.009960\n")
    for b in (crlf, six):
        ref, eng = _ref(b, fam, mtbc), _engine(b, fam, mtbc, tmp_path)
        assert (ref["ntm_fraction_units"], ref["at_or_above"]) == ("2000", "yes")  # 1004 + 996
        for k in ("ntm_rows", "ntm_fraction", "ntm_fraction_exact", "ntm_fraction_units", "at_or_above"):
            assert ref[k] == eng[k], (b.name, k)


def test_more_than_five_decimals_and_old_files_are_refused(tmp_path: Path) -> None:
    fam, mtbc = _lists(tmp_path)
    b = _braken(tmp_path / "six.S.braken", [("1773", "0.98000"), ("1764", "0.020001")])
    ids = {p: frozenset(x.split("\t")[0] for x in p.read_text().splitlines()[1:]) for p in (fam, mtbc)}
    with pytest.raises(InputError, match="more than 5 decimals"):
        ntm_fraction_text("S1", "bracken_species", b, ids[fam], ids[mtbc], str(b), "f", "m")
    old = tmp_path / "old.ntm_fraction.tsv"  # an earlier v2.2 development engine: double sum, no units
    old.write_text("field\tvalue\nsample_id\tS1\nstatus\tOK\nntm_fraction\t0.020000\n"
                   "ntm_fraction_exact\t0.019999999999999997\nntm_rows\t2\n")
    with pytest.raises(InputError, match="no ntm_fraction_units"):
        read_ntm_units(old)
    assert ntm_at_or_above(2000, 0.02) and ntm_at_or_above(2000, "0.02") and not ntm_at_or_above(1999, 0.02)
