"""Bovis / Caprae tie decided by the Caprae marker L175 (v2.1 V21-01 T; PI 11-29) on the pinned gma_ldb.

A synthetic M. caprae allele pattern that carries three of the five v1 'Bovis' markers ties Bovis and
Caprae on the caller score (§73-4 mechanism); the L175 allele decides. No sample data.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from gma_core.judge import lineage as ln

pytestmark = pytest.mark.resources


@pytest.fixture(scope="module")
def bc(resources_dir_module: Path) -> ln.Barcode:
    return ln.Barcode(resources_dir_module / "gma_ldb_2.0.0-rc2")


def sample(bc: ln.Barcode, pattern: str, n_at: set[int] = frozenset()):
    variants = {p: (bc.ref[i], pattern[i]) for i, p in enumerate(bc.pos) if pattern[i] != bc.ref[i]}
    depths = {p: (0 if i in n_at else 100) for i, p in enumerate(bc.pos)}
    return variants, depths


def test_bovis_caprae_strings_differ_at_the_six_markers(bc) -> None:
    db = dict(bc.db)
    assert [i for i, (a, b) in enumerate(zip(db["Bovis"], db["Caprae"], strict=True)) if a != b] == [
        170, 171, 172, 173, 174, 175]


def test_tie_decided_by_l175(bc) -> None:
    db = dict(bc.db)
    caprae = list(db["Caprae"])
    for i in (170, 171, 172):  # three 'Bovis' markers shared by M. caprae
        caprae[i] = db["Bovis"][i]
    c = ln.call(bc, *sample(bc, "".join(caprae)), None, None)
    assert (c.main, c.status, c.final) == ("lineage_Caprae", "called", "Caprae")
    assert c.tie_rule == f"Bovis/Caprae tie decided by marker L175 ({db['Caprae'][175]}): Caprae"
    assert c.main_score_gap == 0 and c.best == "Bovis"  # the caller order is unchanged (v1 best Bovis)
    # lineage.caprae_tie_rule false (PI 11-29 pm): the v2.0 tie, without changing the code
    off = ln.call(bc, *sample(bc, "".join(caprae)), None, None, caprae_tie=False)
    assert off.status == "tie" and off.main.startswith("Not determined (ambiguous:") and off.tie_rule == ""
    # a tie where L175 shows neither allele (and marker 174 neither): no decision, the tie stays
    other = list(db["Caprae"])
    other[170], other[171] = db["Bovis"][170], db["Bovis"][171]
    other[174] = next(b for b in "ACGT" if b not in (db["Bovis"][174], db["Caprae"][174]))
    other[175] = next(b for b in "ACGT" if b not in (db["Bovis"][175], db["Caprae"][175]))
    c = ln.call(bc, *sample(bc, "".join(other)), None, None)
    assert c.status == "tie" and c.main.startswith("Not determined (ambiguous:") and c.tie_rule == ""
    # a Bovis pattern: no tie, no rule
    c = ln.call(bc, *sample(bc, db["Bovis"]), None, None)
    assert (c.main, c.status, c.tie_rule) == ("lineage_Bovis", "called", "")
