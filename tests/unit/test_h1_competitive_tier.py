"""v2.1 H1 tier from the competitive alignment (PI 11-30, registration approval, option (ra)) and the E1
values of the assay profiles: candidate entry whatever the gate, r and L boundaries, the call every later
stage reads (resolve_tier), notes, the species call file, the settings check. Synthetic Bracken files only."""

from __future__ import annotations

import tomllib
from importlib import resources
from pathlib import Path

import pytest
from conftest import write_bracken

from gma_core.cli import competitive_alignment_used
from gma_core.config import resolve_config
from gma_core.errors import ConfigError, InputError
from gma_core.interpret.coinfection_stages import tier_of
from gma_core.interpret.species import (
    GATE_DETECTED,
    GATE_NOT_DETECTED,
    H1_CANDIDATE,
    MIXED_SUSPECTED,
    MTBC_TRACE,
    NOT_REPORTED,
    TIER_COMPETITIVE,
    CoinfectionRule,
    SpeciesCall,
    call_species,
    competitive_scope,
    file_fields,
    h1_note,
    note_not_detected,
    number_text,
    resolve_tier,
)
from gma_core.species.competitive import PANEL_DEFAULT, PANEL_V20_DEFAULT, tier_values

MTBC = {"1773"}
RULE = CoinfectionRule(TIER_COMPETITIVE, 0, 0, 0.02)
AV, TB = "Mycobacterium avium", "Mycobacterium tuberculosis"


def _call(tmp_path: Path, rows, min_reads: float = 0, rule: CoinfectionRule | None = RULE) -> SpeciesCall:
    path = write_bracken(tmp_path / "s.S.braken", rows)
    return call_species("S1", "bracken_species", path, MTBC, 0.1, min_reads=min_reads, coinfection=rule)


def test_candidate_whatever_the_gate(tmp_path: Path) -> None:
    # NTM rank 1, MTBC fraction 0.05: below the gate fraction, a candidate (PI 11-30 entry >= 0.02)
    c = _call(tmp_path, [(AV, 1764, 900, 0.95), (TB, 1773, 50, 0.05)])
    assert (c.mtbc_gate, c.coinfection_status) == (GATE_NOT_DETECTED, H1_CANDIDATE)
    # NTM rank 1, gate fraction passed but too few MTBC reads for E1: still a candidate
    c = _call(tmp_path, [(AV, 1764, 600, 0.6), (TB, 1773, 400, 0.4)],
              min_reads=1000)
    assert c.coinfection_status == H1_CANDIDATE
    # below the entry fraction: the ordinary gate, no tier
    c = _call(tmp_path, [(AV, 1764, 985, 0.985), (TB, 1773, 15, 0.015)])
    assert (c.mtbc_gate, c.coinfection_status) == (GATE_NOT_DETECTED, "-")
    # MTBC rank 1: the ordinary gate with the E1 minimum
    c = _call(tmp_path, [(TB, 1773, 900, 0.9), (AV, 1764, 100, 0.1)])
    assert (c.mtbc_gate, c.coinfection_status) == (GATE_DETECTED, "-")
    # no MTBC row at all: never a candidate
    c = _call(tmp_path, [(AV, 1764, 1000, 1.0)], rule=CoinfectionRule(TIER_COMPETITIVE))
    assert c.coinfection_status == "-"


def test_fractional_read_minimum(tmp_path: Path) -> None:
    """E1 Amp 24.24 (PI 11-30): reads >= 24.24, written as given; integral values without '.0'."""
    rows = [(TB, 1773, 24, 0.9), (AV, 1764, 2, 0.1)]
    c = _call(tmp_path, rows, min_reads=24.24, rule=None)
    assert (c.mtbc_gate, c.mtbc_min_reads) == (GATE_NOT_DETECTED, "24.24")
    assert note_not_detected(c) == "MTBC not detected (MTBC reads 24 < 24.24)"
    rows[0] = (TB, 1773, 25, 0.9)
    assert _call(tmp_path, rows, min_reads=24.24, rule=None).mtbc_gate == GATE_DETECTED
    assert _call(tmp_path, rows, min_reads=14473.0, rule=None).mtbc_min_reads == "14473"
    assert (number_text(0.0), number_text(144.6), number_text(14473)) == ("0", "144.6", "14473")


def test_tier_boundaries() -> None:
    args = (0.2125, 0.60, 3)
    assert tier_of(0.2125, 3, *args) == MTBC_TRACE
    assert tier_of(0.2124, 3, *args) == NOT_REPORTED
    assert tier_of(0.59, 5, *args) == MTBC_TRACE
    assert tier_of(0.60, 3, *args) == MIXED_SUSPECTED
    assert tier_of(0.95, 2, *args) == NOT_REPORTED  # L >= 3 holds for both tiers


def test_tier_values_leave_out_rrs_and_rrl() -> None:
    f = {"mtbc_specific_fragments": "3", "ntm_specific_fragments": "1",
         "mtbc_specific_loci_list": "katG,rpoB,rrl,rrs"}
    assert tier_values(f) == (0.75, ["katG", "rpoB"])
    f = {"mtbc_specific_fragments": "0", "ntm_specific_fragments": "0", "mtbc_specific_loci_list": "-"}
    assert tier_values(f) == (0.0, [])


def _candidate(tmp_path: Path) -> SpeciesCall:
    c = _call(tmp_path, [(AV, 1764, 900, 0.9), (TB, 1773, 100, 0.1)])
    assert c.coinfection_status == H1_CANDIDATE
    return c


def test_resolve_tier_and_notes(tmp_path: Path) -> None:
    c = _candidate(tmp_path)
    tier = {"mtbc_ratio": "0.7", "tier_loci": "5"}
    mixed = resolve_tier(c, {**tier, "coinfection_tier": MIXED_SUSPECTED, "dr_reads": "mtbc_only"})
    assert (mixed.mtbc_gate, mixed.coinfection_status) == (GATE_DETECTED, MIXED_SUSPECTED)
    assert competitive_scope(mixed, True, 0.0) == "mixed_infection_tier"
    assert h1_note(mixed, True, 0.0).endswith("DR from MTBC-specific reads only (competitive alignment)")
    assert h1_note(mixed, False, 0.0).endswith("DR from all reads (no MTBC-only read filter)")
    trace = resolve_tier(c, {**tier, "mtbc_ratio": "0.3", "coinfection_tier": MTBC_TRACE, "dr_reads": "-"})
    assert trace.mtbc_gate == GATE_NOT_DETECTED and h1_note(trace, True, 0.0) is None
    assert note_not_detected(trace) == ("MTBC trace (possible contamination, MTBC-specific fragment ratio "
                                        "0.3000, loci 5, NTM rank 1), no DR call")
    low = resolve_tier(c, {**tier, "mtbc_ratio": "0.1", "tier_loci": "2", "coinfection_tier": NOT_REPORTED,
                           "dr_reads": "-"})
    assert note_not_detected(low) == ("MTBC not detected (MTBC-specific fragment ratio 0.1000, loci 2: below "
                                      "the trace criteria, NTM rank 1)")
    # interpret of a candidate without a v1 BAM: the mixed tier without DR
    no_bam = resolve_tier(c, {**tier, "coinfection_tier": MIXED_SUSPECTED, "dr_reads": "none"})
    assert (no_bam.mtbc_gate, no_bam.coinfection_status) == (GATE_NOT_DETECTED, MIXED_SUSPECTED)
    assert competitive_scope(no_bam, True, 0.0) == "" and h1_note(no_bam, True, 0.0) is None
    assert note_not_detected(no_bam).endswith("no DR call (no v1 alignment: below the v1 MTBC gate)")
    # other calls pass unchanged; a candidate needs its tier
    assert resolve_tier(trace, None) is trace
    with pytest.raises(InputError):
        resolve_tier(c, None)
    with pytest.raises(InputError):
        resolve_tier(c, {**tier, "coinfection_tier": "-"})


def test_species_call_file_keeps_its_fields(tmp_path: Path) -> None:
    c = _candidate(tmp_path)
    text = c.to_tsv()
    names = [line.split("\t")[0] for line in text.splitlines()[1:]]
    assert names == file_fields() and not any(n.startswith("competitive_") for n in names)
    path = tmp_path / "S1.species_call.tsv"
    path.write_text(text)
    assert SpeciesCall.from_tsv(path) == c
    resolved = resolve_tier(c, {"mtbc_ratio": "0.7", "tier_loci": "5", "coinfection_tier": MIXED_SUSPECTED,
                                "dr_reads": "mtbc_only"})
    assert resolved.to_tsv() == text.replace("competitive_candidate", MIXED_SUSPECTED).replace(
        "MTBC_NOT_DETECTED", "MTBC_DETECTED")


def _profile(package: str) -> dict:
    return tomllib.loads(resources.files(package).joinpath("profile.toml").read_text(encoding="utf-8"))


def _config(assay: str, cli_set=()):
    return resolve_config(assay=assay, profile=_profile(f"gma{assay.lower()}"), rdb_parameters=[],
                          cli_set=list(cli_set))


def test_profile_values_pi_11_30() -> None:
    wgs, hyb, amp = _config("WGS"), _config("Hyb"), _config("Amp")
    e1 = "species.mtbc_gate_min_reads"
    assert (wgs.value(e1), amp.value(e1)) == (14473, 24.24)
    assert hyb.value("species.mtbc_gate_min_reads") > 0
    assert not wgs.value("species.coinfection_rule") and not amp.value("species.coinfection_rule")
    assert hyb.value("species.coinfection_rule")
    assert hyb.value("species.coinfection_tier_basis") == TIER_COMPETITIVE
    assert (hyb.value("species.coinfection_entry_min_fraction"), hyb.value("coinfection.trace_min_ratio"),
            hyb.value("coinfection.mixed_min_ratio"), hyb.value("coinfection.tier_min_loci")) == (
        0.02, 0.2125, 0.6, 3)
    assert (hyb.value("species.hierarchy_criteria_species"), hyb.value("species.hierarchy_criteria_group"),
            hyb.value("species.hierarchy_criteria_subspecies")) == ("support_ratio>=0.5", "loci>=1", "")
    assert hyb.value("species.not_in_database_rule") and wgs.value("species.not_in_database_rule")  # v2.2 3.4
    assert not amp.value("species.not_in_database_rule")
    assert amp.value("species.hierarchy_criteria_species") == ""
    for cfg in (wgs, hyb, amp):
        assert list(cfg.value("coinfection.ntm_reference_species")) == list(PANEL_DEFAULT)
        assert cfg.value("coinfection.homologous_positions") == "design:ntm_homologous_positions"
        assert cfg.value("coinfection.homologous_positions_action") == "note"
        assert cfg.value("coinfection.competitive_min_ntm_fraction") == 0.0
        assert cfg.value("coinfection.min_score_margin") == 0.0 and cfg.value("coinfection.mtbc_only_reads")
    assert len(PANEL_DEFAULT) == 30 and PANEL_DEFAULT[:11] == PANEL_V20_DEFAULT
    # the competitive alignment is used by Hyb only (and by WGS / Amp only when set)
    assert competitive_alignment_used(hyb) and not competitive_alignment_used(wgs)
    assert not competitive_alignment_used(amp)
    # Hyb with the H1 option 2 fallback (MTBC-only reads off) still needs the alignment for the tier
    assert competitive_alignment_used(_config("Hyb", ["coinfection.mtbc_only_reads=false"]))


def test_tier_settings_are_checked() -> None:
    bad = _config("WGS", ["species.coinfection_rule=true",
                          "species.coinfection_tier_basis=competitive_ratio"])
    with pytest.raises(ConfigError, match="trace_min_ratio"):
        competitive_alignment_used(bad)
    bad = _config("Hyb", ["coinfection.trace_min_ratio=0.7"])  # above the mixed minimum 0.60
    with pytest.raises(ConfigError, match="mixed_min_ratio"):
        competitive_alignment_used(bad)


def test_homologous_position_list_is_pinned() -> None:
    from gma_core.resources import design_file
    from gma_core.species.competitive import read_positions
    rows = read_positions(design_file("ntm_homologous_positions"))
    assert len(rows) == 29 and ("pncA" in {g for _, _, g in rows})
