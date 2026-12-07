"""PI 12-03 night decision 19: the v2.2 approved values (registration draft 5 section 4) are the assay profile
defaults, and tests/configs/keys_off_v2_1_<assay>.toml puts every v2.2 key back to its v2.1 behaviour (the
keys-off = v2.1.0 check)."""

from __future__ import annotations

import tomllib
from importlib import resources
from pathlib import Path

from gma_core.config import ENGINE_PARAMETERS, resolve_config

CONFIGS = Path(__file__).resolve().parents[1] / "configs"
ENGINE_DEFAULT = {d.name: d.default for d in ENGINE_PARAMETERS}

# Every v2.2 key (registration 3.1-3.6, 3.10, 3.11) with its v2.1 value; Hyb has species.not_in_database_rule
# true since v2.1 (spec v2.5 1.7). 3.6 refilter: PI 12-04 morning 2.
V22_KEYS = [
    "large_deletion.breakpoint_rule", "large_deletion.breakpoint_scope", "large_deletion.breakpoint_window",
    "large_deletion.breakpoint_min_reads", "large_deletion.lineage_associated_deletions",
    "large_deletion.lineage_associated_window", "large_deletion.depth_qc_rule", "coinfection.ntm_allele_rule",
    "coinfection.ntm_allele_min_fraction", "amp.junction_artefact_action", "upstream.filtered_fastq_fallback",
    "run_qc.lob_enabled", "run_qc.genotype_check", "run_qc.identical_genotype_note",
    "run_qc.infer_run_from_read_names",
]
APPROVED = {  # registration section 4 approved values (spec v2.6 1.7)
    "WGS": {"large_deletion.breakpoint_rule": True, "large_deletion.breakpoint_scope": "non_r",
            "large_deletion.lineage_associated_deletions": "design:lineage_associated_deletions",
            "large_deletion.depth_qc_rule": True, "coinfection.ntm_allele_rule": "all",
            "species.not_in_database_rule": True, "upstream.filtered_fastq_fallback": "refilter"},
    "Hyb": {"large_deletion.breakpoint_rule": True, "large_deletion.breakpoint_scope": "non_r",
            "large_deletion.lineage_associated_deletions": "design:lineage_associated_deletions",
            "large_deletion.depth_qc_rule": True, "coinfection.ntm_allele_rule": "all",
            "species.not_in_database_rule": True, "upstream.filtered_fastq_fallback": "refilter"},
    "Amp": {"amp.junction_artefact_action": "exclude", "upstream.filtered_fastq_fallback": "refilter"},
}


def _config(assay: str, config_file: Path | None = None):
    profile = tomllib.loads(resources.files(f"gma{assay.lower()}").joinpath("profile.toml")
                            .read_text(encoding="utf-8"))
    return resolve_config(assay=assay, profile=profile, rdb_parameters=[], cli_set=[],
                          config_file=config_file)


def test_profiles_hold_the_approved_values() -> None:
    for assay, values in APPROVED.items():
        config = _config(assay)
        for key, value in values.items():
            assert config.value(key) == value, (assay, key)
        for key in V22_KEYS:  # keys not in the approved list keep the engine default (3.1, 3.6, values)
            if key not in values:
                assert config.value(key) == ENGINE_DEFAULT[key], (assay, key)


def test_keys_off_configs_restore_v2_1() -> None:
    for assay in APPROVED:
        config = _config(assay, CONFIGS / f"keys_off_v2_1_{assay.lower()}.toml")
        for key in V22_KEYS:
            assert config.value(key) == ENGINE_DEFAULT[key], (assay, key)
        assert config.value("species.not_in_database_rule") == (assay == "Hyb"), assay  # v2.1 values
