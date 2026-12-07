"""Configuration: precedence, forbidden overrides, non-default list, resolved JSON."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from gma_core.config import (
    ParamDef,
    load_rdb_parameters,
    parse_set_options,
    render_table,
    resolve_config,
)
from gma_core.errors import ConfigError, ResourceError

RDB = [
    (ParamDef("interpretation.mode", "str", None, "whov3 | whov3_tbp_lit", "gma_rdb:test", True,
              choices=("whov3", "whov3_tbp_lit")), "whov3"),
    (ParamDef("interpretation.r_vaf_threshold", "float", None, "fraction", "gma_rdb:test", True,
              minimum=0.0), 0.75),
    (ParamDef("interpretation.noisy_position", "str", None, "", "gma_rdb:test", False),
     "NC_000962.3:761152"),
]


def resolve(tmp_path: Path, *, profile=None, toml: str | None = None, cli_set=(), cli_options=None):
    config_file = None
    if toml is not None:
        config_file = tmp_path / "user.toml"
        config_file.write_text(toml, encoding="utf-8")
    return resolve_config(assay="WGS", profile=profile or {"defaults": {}}, rdb_parameters=RDB,
                          config_file=config_file, cli_set=list(cli_set), cli_options=cli_options)


def test_precedence_assay_rdb_file_cli(tmp_path: Path) -> None:
    profile = {"defaults": {"run.threads": 8, "interpretation.r_vaf_threshold": 0.5}}
    # assay default only
    cfg = resolve(tmp_path, profile=profile)
    assert cfg.params["run.threads"].value == 8
    assert cfg.params["run.threads"].source == "assay_default"
    assert cfg.params["run.threads"].origin == "assay_profile:WGS"
    # gma_rdb overrides the assay profile value for the same key
    assert cfg.params["interpretation.r_vaf_threshold"].value == 0.75
    assert cfg.params["interpretation.r_vaf_threshold"].source == "gma_rdb"
    # config file overrides assay default and gma_rdb
    cfg = resolve(tmp_path, profile=profile,
                  toml="[run]\nthreads = 12\n[interpretation]\nr_vaf_threshold = 0.8\n")
    assert (cfg.value("run.threads"), cfg.params["run.threads"].source) == (12, "config_file")
    assert cfg.value("interpretation.r_vaf_threshold") == 0.8
    # command line overrides the config file
    cfg = resolve(tmp_path, profile=profile, toml="[run]\nthreads = 12\n",
                  cli_set=["interpretation.r_vaf_threshold=0.9"], cli_options={"run.threads": "4"})
    assert (cfg.value("run.threads"), cfg.params["run.threads"].source) == (4, "cli")
    assert cfg.value("interpretation.r_vaf_threshold") == 0.9
    # defaults are the values after the assay and gma_rdb layers
    assert cfg.params["run.threads"].default == 8
    assert cfg.params["interpretation.r_vaf_threshold"].default == 0.75


@pytest.mark.parametrize("how", ["file", "set", "engine"])
def test_non_overridable_parameter_is_rejected(tmp_path: Path, how: str) -> None:
    with pytest.raises(ConfigError, match="not user-overridable"):
        if how == "file":
            resolve(tmp_path, toml='[interpretation]\nnoisy_position = "x"\n')
        elif how == "set":
            resolve(tmp_path, cli_set=["interpretation.noisy_position=x"])
        else:
            resolve(tmp_path, cli_set=["species.mtbc_root_taxid=1773"])


@pytest.mark.parametrize("item", ['[species]\nmtbc_root_taxid = 77643\n',
                                  '[species]\nkraken2_db = "x"\n'])
def test_non_overridable_rejected_even_with_default_value(tmp_path: Path, item: str) -> None:
    # the taxid list root and the Kraken2 database cannot be changed (DECISIONS §74, §79)
    with pytest.raises(ConfigError, match="not user-overridable"):
        resolve(tmp_path, toml=item)


def test_taxid_list_and_labels_are_not_parameters(tmp_path: Path) -> None:
    for key in ("species.mtbc_labels", "species.mtbc_taxids"):
        with pytest.raises(ConfigError, match="unknown parameter"):
            resolve(tmp_path, cli_set=[f"{key}=x"])


@pytest.mark.parametrize("key, value, expected", [
    ("species.mtbc_gate_min_fraction", "0.05", 0.05),
    ("species.bracken_threshold", "5", 5),
    ("qc.min_q30_reads_rate_filtered", "75", 75.0),
    ("qc.min_coverage_depth", "20", 20.0),
    ("qc.min_species_fraction", "60", 60.0),
    ("qc.mixed_min_mtbc_fraction", "0.8", 0.8),
])
def test_numeric_thresholds_are_overridable_and_listed(tmp_path: Path, key: str, value: str,
                                                       expected) -> None:
    """DECISIONS §79: species and QC thresholds are user-overridable and marked non-default."""
    cfg = resolve(tmp_path, cli_set=[f"{key}={value}"])
    assert cfg.value(key) == expected and cfg.params[key].user_overridable
    assert [p.name for p in cfg.non_default()] == [key]
    assert f"Non-default parameters: {key}=" in render_table(cfg)
    assert json.loads(cfg.to_json())["non_default_parameters"][0]["name"] == key
    cfg = resolve(tmp_path, toml=f"[{key.split('.')[0]}]\n{key.split('.')[1]} = {value}\n")
    assert [(p.name, p.source) for p in cfg.non_default()] == [(key, "config_file")]


@pytest.mark.parametrize("cli_set, message", [
    (["nosuch.key=1"], "unknown parameter"),
    (["run.threads=abc"], "expected an integer"),
    (["run.threads=-1"], "below the minimum"),  # 0 = automatic (2.2.1)
    (["interpretation.mode=whov9"], "is not one of"),
    (["interpretation.r_vaf_threshold=nan"], "finite"),
    (["run.threads"], "KEY=VALUE"),
    (["run.threads=2", "run.threads=3"], "given twice"),
])
def test_invalid_cli_values(tmp_path: Path, cli_set: list[str], message: str) -> None:
    with pytest.raises(ConfigError, match=message):
        resolve(tmp_path, cli_set=cli_set)


def test_option_and_set_for_same_key_conflict(tmp_path: Path) -> None:
    with pytest.raises(ConfigError, match="both as an option and with --set"):
        resolve(tmp_path, cli_set=["run.threads=2"], cli_options={"run.threads": "3"})


def test_config_file_errors(tmp_path: Path) -> None:
    with pytest.raises(ConfigError, match="not valid TOML"):
        resolve(tmp_path, toml="[run\nthreads=")
    with pytest.raises(ConfigError, match="expected an integer"):
        resolve(tmp_path, toml='[run]\nthreads = "8"\n')
    with pytest.raises(ConfigError, match="unknown parameter"):
        resolve(tmp_path, toml="[run]\nthreadz = 8\n")
    with pytest.raises(ConfigError, match="config file not found"):
        resolve_config(assay="WGS", profile={}, rdb_parameters=RDB,
                       config_file=tmp_path / "absent.toml")


def test_non_default_list(tmp_path: Path) -> None:
    cfg = resolve(tmp_path)
    assert cfg.non_default() == []
    cfg = resolve(tmp_path, cli_set=["interpretation.r_vaf_threshold=0.8"],
                  cli_options={"run.threads": "16", "interpretation.mode": "whov3_tbp_lit"})
    names = [p.name for p in cfg.non_default()]
    # 2.2.1: the default of run.threads is 0 (automatic), so a given 16 is listed (a scheduling parameter:
    # not in the provenance table column, non_default_results)
    assert names == ["interpretation.mode", "interpretation.r_vaf_threshold", "run.threads"]
    assert [p.name for p in cfg.non_default_results()] == names[:2]
    obj = cfg.to_json_obj()
    assert [p["name"] for p in obj["non_default_parameters"]] == names
    assert "Non-default parameters: interpretation.mode=whov3_tbp_lit (cli)" in render_table(cfg)


def test_resolved_json_is_deterministic(tmp_path: Path) -> None:
    a = resolve(tmp_path, cli_set=["interpretation.r_vaf_threshold=0.8", "run.jobs=2"])
    b = resolve(tmp_path, cli_set=["run.jobs=2", "interpretation.r_vaf_threshold=0.8"])
    assert a.to_json() == b.to_json()
    assert a.sha256() == b.sha256()
    text = a.to_json()
    assert text.endswith("}\n")
    obj = json.loads(text)
    assert list(obj["parameters"]) == sorted(obj["parameters"])
    assert text == json.dumps(obj, sort_keys=True, indent=2, ensure_ascii=True) + "\n"
    c = resolve(tmp_path, cli_set=["interpretation.r_vaf_threshold=0.81", "run.jobs=2"])
    assert c.sha256() != a.sha256()


def test_parse_set_options_keeps_equals_in_value() -> None:
    assert parse_set_options(["a.b=x=y"]) == {"a.b": "x=y"}


def test_rdb_parameter_file_is_strict(tmp_path: Path) -> None:
    good = ("param\tvalue\tunit\tstatus\tuser_overridable\tbasis\n"
            "r_vaf_threshold\t0.75\tfraction\tdecided\tyes\tx\n"
            "default_judgement_mode\twhov3\twhov3 | whov3_tbp_lit\tdecided\tyes\tx\n")
    path = tmp_path / "p.tsv"
    path.write_text(good)
    params = dict((d.name, (d, v)) for d, v in load_rdb_parameters(path, "t"))
    assert params["interpretation.r_vaf_threshold"][1] == 0.75
    assert params["interpretation.mode"][0].choices == ("whov3", "whov3_tbp_lit")
    path.write_text(good.replace("decided\tyes\tx\n", "proposed\tyes\tx\n", 1))
    with pytest.raises(ResourceError, match="status"):
        load_rdb_parameters(path, "t")
    path.write_text(good.replace("0.75", "abc"))
    with pytest.raises(ResourceError):
        load_rdb_parameters(path, "t")


@pytest.mark.resources
def test_real_gma_rdb_parameters(resources_dir: Path) -> None:
    params = load_rdb_parameters(
        resources_dir / "gma_rdb_2.0.0-rc5" / "rules" / "interpretation_params.tsv", "gma_rdb")
    assert len(params) == 37  # rc3: 29 + 5 evidence thresholds + 3 assay depth thresholds
    assert sum(1 for d, _ in params if d.user_overridable) == 23
    types = {d.name: d.type for d, _ in params}
    assert types["interpretation.low_depth_min_dp_Amp"] == "int"
    assert types["interpretation.minor_evidence_strand_fisher_min_p"] == "float"
    by_name = {d.name: v for d, v in params}
    assert by_name["interpretation.mode"] == "whov3"
    assert by_name["interpretation.record_filter_min_dp"] == 31


def test_provisional_defaults_are_marked(tmp_path: Path) -> None:
    profile = {"defaults": {"qc.mixed_min_mtbc_fraction": 0.99},
               "provisional": {"parameters": ["qc.mixed_min_mtbc_fraction"]}}
    cfg = resolve(tmp_path, profile=profile)
    assert [p.name for p in cfg.provisional()] == ["qc.mixed_min_mtbc_fraction"]
    assert json.loads(cfg.to_json())["parameters"]["qc.mixed_min_mtbc_fraction"]["provisional"]
    assert "Provisional defaults: qc.mixed_min_mtbc_fraction" in render_table(cfg)
    with pytest.raises(ConfigError, match="provisional"):
        resolve(tmp_path, profile={"defaults": {}, "provisional": {"parameters": ["no.such"]}})


def test_scheduling_parameters_are_not_result_parameters(tmp_path: Path) -> None:
    """Threads, jobs and stage limits change only the order and resources: run_manifest lists them as
    non-default, the provenance column Non_default_parameters does not count them (determinism A-D)."""
    c = resolve(tmp_path, cli_options={"run.threads": "1", "run.jobs": "8", "run.ani_max_parallel": "2"})
    assert {p.name for p in c.non_default()} == {"run.threads", "run.jobs", "run.ani_max_parallel"}
    assert c.non_default_results() == []
    c = resolve(tmp_path, cli_options={"run.threads": "1"}, cli_set=["interpretation.r_vaf_threshold=0.8"])
    assert [p.name for p in c.non_default_results()] == ["interpretation.r_vaf_threshold"]
