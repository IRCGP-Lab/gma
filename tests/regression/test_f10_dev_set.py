"""Regression: F10 on development-set v1 outputs (TASK B-2), pilot lists.

Needs GMA_V2_REGRESSION_ROOT with f10_v1/<config>.pilot.samplesheet.tsv, GMA_V2_V1_RUNS (v1 runs) and
GMA_V2_F10_SCORING_<CONFIG> (B1 scoring runner output B1_RUN_OUTCOMES_v1.tsv
extracted from the evaluation record). Runs interpret twice and applies
scripts/f10_check.py (criteria a-e). (e), DECISIONS §84: carried-over columns (step 5 column set)
equal v1 byte for byte; judgement columns are judged by the cause-classified regression
(db_regression.py; no unexplained difference), not here (e_judgement_pass is None without
--regression).
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
from conftest import REPO, require_command

pytestmark = [pytest.mark.regression, pytest.mark.resources]
CONFIGS = {"wgs": "gmawgs", "hyb_primary": "gmahyb", "ampv2_primary": "gmaamp"}
V1_RUNS = os.environ.get("GMA_V2_V1_RUNS", "")  # folder of the v1 runs of the pilot lists (one per config)


@pytest.mark.parametrize("config", sorted(CONFIGS))
def test_f10_pilot(config: str, regression_root: Path, resources_dir: Path, tmp_path: Path) -> None:
    sheet = regression_root / "f10_v1" / f"{config}.pilot.samplesheet.tsv"
    scoring = os.environ.get(f"GMA_V2_F10_SCORING_{config.upper()}")
    if not sheet.is_file() or not scoring or not V1_RUNS:
        pytest.skip("F10 pilot list, scoring file or GMA_V2_V1_RUNS not configured")
    exe = require_command(CONFIGS[config])
    env = {**os.environ, "GMA_V2_RESOURCES": str(resources_dir)}
    for run, jobs in (("run1", "1"), ("run2", "4")):
        cp = subprocess.run([exe, "interpret", "--samplesheet", str(sheet), "--outdir",
                             str(tmp_path / run), "--batch", f"F10_{config}", "--jobs", jobs,
                             "--set", "low_depth.rule=A"],
                            capture_output=True, text=True, env=env, check=False)
        assert cp.returncode == 0, cp.stderr
    cp = subprocess.run([sys.executable, str(REPO / "scripts" / "f10_check.py"), "--config", config,
                         "--sheet", str(sheet), "--run1", str(tmp_path / "run1"), "--run2",
                         str(tmp_path / "run2"), "--batch", f"F10_{config}", "--v1-runs",
                         str(Path(V1_RUNS) / config), "--scoring", scoring, "--report",
                         str(tmp_path / "check")], capture_output=True, text=True, check=False)
    assert cp.returncode == 0, cp.stderr
    result = json.loads((tmp_path / "check" / f"f10_{config}_result.json").read_text())
    assert result["a_pass"] and result["b_pass"] and result["c_pass"]
    assert result["d_pass"] and result["e_pass"] and result["e_carried_pass"]
    assert "DR_Type" not in result["e_carried_columns"]
