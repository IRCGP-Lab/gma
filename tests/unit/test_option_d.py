"""F13 option D (§84 structure; §85 engine default for WGS and Hyb, off for Amp)."""

from __future__ import annotations

import tomllib
from importlib import resources as importlib_resources

import pytest

from gma_core.config import ENGINE_PARAMETERS
from gma_core.interpret import assessability as asm
from gma_core.judge.option_d import OptionD, decide, low_depth_note, record_depth, structure_error


def test_structure_absence_not_below_r_minimum() -> None:
    assert structure_error(10, 10) is None and structure_error(10, 20) is None
    assert "below f13_option_d.r_min_dp" in structure_error(15, 10)


def test_defaults_and_profiles() -> None:
    p = {d.name: d for d in ENGINE_PARAMETERS}
    assert p["f13_option_d.enabled"].default is False  # engine default; the profiles decide
    assert (p["f13_option_d.r_min_dp"].default, p["f13_option_d.absence_min_dp"].default) == (10, 10)
    assert (p["f13_option_d.r_min_alt_fragments"].default, p["f13_option_d.r_min_vaf"].default) == (4, 0.75)
    assert all(p[k].user_overridable for k in p if k.startswith("f13_option_d."))
    for pkg, on in (("gmawgs", True), ("gmahyb", True), ("gmaamp", False)):
        prof = tomllib.loads(importlib_resources.files(pkg).joinpath("profile.toml").read_text())
        assert prof["defaults"].get("f13_option_d.enabled", False) is on, pkg
    od = OptionD(10)
    assert od.absence_min_dp == 10 and od.absence_min_dp_exclusive() == 9
    assert low_depth_note(23) == "Low depth (DP=23)"


@pytest.mark.parametrize("dp, keep, decision, note", [
    (10, True, "R (low depth)", "Low depth (DP=10)"),
    (23, True, "R (low depth)", "Low depth (DP=23)"),
    (30, True, "R (low depth)", "Low depth (DP=30)"),   # WGS threshold: assessable when DP > 30
    (31, True, "R", "-"),
    (9, False, "dropped: depth below f13_option_d.r_min_dp", "-"),
])
def test_fixed_variant_dp_10_to_30_is_r_with_note(dp, keep, decision, note) -> None:
    assert decide(OptionD(10), ["PZA"], dp, 1.0, 12, 30) == (keep, decision, note)


def test_other_recall_records_are_dropped() -> None:
    od = OptionD(10)
    assert decide(od, [], 25, 1.0, 12, 30)[1] == "dropped: not a WHO Group 1-2 R variant"
    assert decide(od, ["RIF"], 25, 0.74, 12, 30)[1] == "dropped: VAF below f13_option_d.r_min_vaf"
    assert decide(od, ["RIF"], 25, 1.0, 3, 30)[1] == \
        "dropped: alt fragments below f13_option_d.r_min_alt_fragments"
    assert decide(od, ["RIF"], 20, 1.0, 8, 20) == (True, "R (low depth)", "Low depth (DP=20)")  # Hyb 20
    assert decide(od, ["RIF"], 21, 1.0, 8, 20) == (True, "R", "-")


def test_record_depth_as_the_analysis() -> None:
    depth = {100: 12, 101: 9, 102: 30}
    assert record_depth(100, "A", "G", depth, 99) == (12, "f13")
    assert record_depth(100, "AC", "GT", depth, 99) == (9, "f13")       # lowest over the positions
    assert record_depth(100, "ACG", "A", depth, 99) == (12, "f13")      # indel: anchor position
    assert record_depth(500, "A", "G", depth, 17) == (17, "record")     # not an F13 position


def _sets(b: dict[int, tuple[str, ...]], core=frozenset(), lof=()) -> asm.DrugSets:
    return asm.DrugSets("X", frozenset(b), b, 0, 0, 0, "X", frozenset(core), 0, lof)


def test_absence_depth_10_for_core_positions_and_lof_supplement() -> None:
    """Option D absence 10 = count_drug threshold 9 (assessable when DP > 9)."""
    thr = OptionD(10).absence_min_dp_exclusive()
    sets = _sets({1: ("g",), 2: ("g",), 3: ("h",)}, core={1}, lof=(("h", frozenset({3})),))
    ok = asm.count_drug(sets, {1: 10, 2: 10, 3: 10}, thr)
    assert asm.decide(ok, "B+", lof_max_fraction=0.5)[0] == asm.ASSESSABLE
    core_low = asm.count_drug(sets, {1: 9, 2: 10, 3: 10}, thr)
    assert asm.decide(core_low, "B+", lof_max_fraction=0.5)[0] == asm.NOT_ASSESSABLE
    lof_low = asm.count_drug(sets, {1: 10, 2: 10, 3: 9}, thr)
    assert asm.decide(lof_low, "B+", lof_max_fraction=0.5)[0] == asm.NOT_ASSESSABLE
    assert asm.decide(asm.count_drug(sets, {1: 10, 2: 10, 3: 10}, 30), "B+")[0] == asm.NOT_ASSESSABLE
