"""v2.0.1 item 3 (§92 D4): the thresholds of the v1 calling block are user keys of `run` (upstream.call_*).
The assay defaults equal the v2.0.0 code values (b92b728: upstream/__init__.py ASSAYS blocks,
variants/recall.py Block filters and NALT_FILTER), so a default run gives the v2.0.0 bcftools filter
expressions; a changed value is a non-default parameter. Synthetic only."""

from __future__ import annotations

import tomllib
from pathlib import Path

import pytest

import gmaamp
import gmahyb
import gmawgs
from gma_core.config import resolve_config
from gma_core.upstream import ASSAYS
from gma_core.variants import recall as rc

F = "(DP4[2]+DP4[3])/(DP4[0]+DP4[1]+DP4[2]+DP4[3])"
A = "(DP4[2]+DP4[3])"
# v2.0.0 (b92b728) values: rc.Block(max_depth, q, d1, d, f) of upstream.ASSAYS and the constants 0.75 / 4
V200 = {"WGS": (gmawgs, 8000, 30, 30, 30, "0.01"), "Hyb": (gmahyb, 8000, 100, 50, 20, "0.1"),
        "Amp": (gmaamp, 100000, 30, 50, 50, "0.03")}


def config(assay: str, cli_set=()):
    module = V200[assay][0]
    profile = tomllib.loads((Path(module.__file__).parent / "profile.toml").read_text())
    calls = {k: v for k, v in profile["defaults"].items() if k.startswith("upstream.call_")}
    return resolve_config(assay=assay, profile={"defaults": calls}, rdb_parameters=[], cli_set=list(cli_set))


@pytest.mark.parametrize("assay", ["WGS", "Hyb", "Amp"])
def test_defaults_give_the_v2_0_0_block_and_filters(assay: str) -> None:
    _, n, q, d1, d, f = V200[assay]
    cfg = config(assay)
    b = rc.call_block(cfg, ASSAYS[assay].block.max_depth)
    assert b == rc.Block(n, q, d1, d, f) == ASSAYS[assay].block
    assert [b.max_depth, b.qual_max, b.first_dp_max, b.final_dp_max, b.final_min_vaf] == [n, q, d1, d, f]
    assert b.first_filter(False) == f"QUAL <= {q} || DP <= {d1} || {F} < 0.75 || {A} < 4"
    assert b.first_filter(True) == f"QUAL <= {q} || {F} < 0.75 || {A} < 4"
    assert b.final_filter(False) == f"DP <= {d} || {F} < {f} || {A} < 4"
    assert b.final_filter(True) == f"{F} < {f} || {A} < 4"
    assert b.low_filter() == rc.NALT_FILTER == f"{A} < 4"
    assert b.filters() == ["0.75", 4, 4, 4]
    assert not [p.name for p in cfg.non_default() if p.name in rc.CALL_KEYS]
    if assay in rc.V1_BLOCKS:
        assert b == rc.V1_BLOCKS[assay]  # the recall of run equals the interpret / batch recall by default


def test_every_call_key_is_user_overridable_and_listed() -> None:
    cfg = config("WGS")
    for k in rc.CALL_KEYS:
        assert cfg.params[k].user_overridable


@pytest.mark.parametrize(("key", "value", "where"), [
    ("upstream.call_qual_cutoff", "50", "QUAL <= 50 ||"),
    ("upstream.call_dp_cutoff", "10", "|| DP <= 10 ||"),
    ("upstream.call_min_alt_fraction", "0.6", f"{F} < 0.6 ||"),
    ("upstream.call_min_alt_reads", "2", f"|| {A} < 2"),
    ("upstream.call_final_dp_cutoff", "5", "DP <= 5 ||"),
    ("upstream.call_final_min_alt_fraction", "0.05", f"{F} < 0.05 ||"),
    ("upstream.call_final_min_alt_reads", "3", f"|| {A} < 3"),
])
def test_a_changed_value_reaches_the_filter_and_is_non_default(key: str, value: str, where: str) -> None:
    cfg = config("WGS", [f"{key}={value}"])
    b = rc.call_block(cfg, 8000)
    text = b.first_filter(False) if "final" not in key else b.final_filter(False)
    assert where in text
    assert [p.name for p in cfg.non_default()] == [key]
    assert [p.name for p in cfg.non_default_results()] == [key]  # provenance column Non_default_parameters
    assert rc.Block(*[b.max_depth, b.qual_max, b.first_dp_max, b.final_dp_max, b.final_min_vaf],
                    *b.filters()) == b  # the call stage rebuilds the block from its two parameters


def test_low_confidence_alt_reads() -> None:
    b = rc.call_block(config("Hyb", ["upstream.call_low_min_alt_reads=6"]), 8000)
    assert b.low_filter() == f"{A} < 6" and b.first_filter(False).endswith(f"{A} < 4")


@pytest.mark.parametrize("item", ["upstream.call_min_alt_fraction=1.5", "upstream.call_qual_cutoff=-1",
                                  "upstream.call_dp_cutoff=x"])
def test_out_of_range_values_refused(item: str) -> None:
    from gma_core.errors import ConfigError
    with pytest.raises(ConfigError):
        config("WGS", [item])


def test_number_text() -> None:
    assert [rc.number_text(x) for x in (0.01, 0.1, 0.03, 0.75, 1.0, 30)] == ["0.01", "0.1", "0.03", "0.75",
                                                                            "1.0", "30"]
