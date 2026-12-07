"""v2.2 GPDB 049-1: batch-interpret compares the evidence stage settings (EVIDENCE.json stage params) with its
own settings. Synthetic records only."""

from __future__ import annotations

import json

from gma_core.batch.evidence import _canon, evidence_settings_differences


def _values(**kw) -> dict[str, str]:
    return {k.replace("__", "."): _canon(v) for k, v in kw.items()}


META = {"stages": [
    {"stage": "qc", "status": "completed", "version": "3",
     "params": {"assay": "WGS", "qc.min_coverage_depth": 30.0, "qc.min_species_fraction": 0.9}},
    {"stage": "evidence_extract", "status": "completed", "version": "5",
     "params": {"interpretation": {"mode": "whov3", "notes": "text"}, "linkage_max_distance": 30,
                "large_deletion.min_length": 50, "positions": [1, 2]}},
    {"stage": "coinfection_reads", "status": "not_applicable", "version": "6"},
]}


def test_same_settings_count_each_setting_once() -> None:
    values = _values(qc__min_coverage_depth=30.0, qc__min_species_fraction=0.9, interpretation__mode="whov3",
                     large_deletion__min_length=50, large_deletion__breakpoint_rule=True)
    n, diff = evidence_settings_differences(json.loads(json.dumps(META)), values)
    # interpretation-only settings (breakpoint_rule) are not compared; constants (assay, linkage) neither
    assert (n, diff) == (4, [])


def test_differences_and_archives_without_params() -> None:
    values = _values(qc__min_coverage_depth=25.0, qc__min_species_fraction=0.9,
                     interpretation__mode="whov3_tbp_lit", large_deletion__min_length=50)
    n, diff = evidence_settings_differences(META, values)
    assert n == 4 and diff == [
        "qc: qc.min_coverage_depth evidence 30.0 vs interpretation 25.0",
        'evidence_extract: interpretation.mode evidence "whov3" vs interpretation "whov3_tbp_lit"',
    ]
    old = {"stages": [{"stage": "qc", "status": "completed", "version": "3"},
                      {"stage": "coinfection_reads", "status": "not_applicable"}]}
    assert evidence_settings_differences(old, values) == (
        0, ["qc: settings not recorded (evidence_pack before 4)"])


def test_lists_and_types_compare_as_json() -> None:
    meta = {"stages": [{"stage": "s", "status": "completed", "params": {"a.list": [1, 2], "a.int": 10}}]}
    assert evidence_settings_differences(meta, {"a.list": _canon([1, 2]), "a.int": _canon(10)}) == (2, [])
    assert evidence_settings_differences(meta, {"a.list": _canon([2, 1]), "a.int": _canon(10.0)})[1] == [
        "s: a.int evidence 10 vs interpretation 10.0", "s: a.list evidence [1, 2] vs interpretation [2, 1]"]
