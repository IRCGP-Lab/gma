"""Regression: interpret smoke test on development-set v1 outputs (TASK A-5).

Needs GMA_V2_REGRESSION_ROOT with skeleton_smoke_v1/samplesheet.tsv (three
WGS development samples: two MTBC, one NTM; the list stays outside git).
v1 outputs are only read; defects are made on copies in the pytest tmp folder.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest
from conftest import require_command

pytestmark = [pytest.mark.regression, pytest.mark.resources]


def run(cmd: list[str], resources: Path) -> subprocess.CompletedProcess[str]:
    env = {**os.environ, "GMA_V2_RESOURCES": str(resources)}
    return subprocess.run(cmd, capture_output=True, text=True, env=env, check=False)


def statuses(outdir: Path) -> dict[tuple[str, str], str]:
    m = json.loads((outdir / "provenance" / "run_manifest.json").read_text())
    return {(r["sample"], r["stage"]): r["status"] for r in m["stages"]}


def read_sheet(path: Path) -> list[list[str]]:
    rows = [line.split("\t") for line in path.read_text().splitlines()]
    assert rows[0][:2] == ["sample_id", "v1_output_dir"]
    return rows


def copy_v1_subset(src: Path, dst: Path, name: str) -> None:
    """Copy only the v1 files the interpret path reads."""
    for rel in ("8_Kraken2", "3_fastqc", "5_QC"):
        if not (src / rel).is_dir():
            continue
        for path in (src / rel).rglob("*"):
            if path.is_file() and (path.name.endswith((".S.braken", ".kreport", "fastqc_data.txt"))
                                   or rel == "5_QC"):
                target = dst / path.relative_to(src)
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(path, target)


def test_interpret_smoke_dev3(regression_root: Path, resources_dir: Path, tmp_path: Path) -> None:
    exe = require_command("gmawgs")
    sheet = regression_root / "skeleton_smoke_v1" / "samplesheet.tsv"
    if not sheet.is_file():
        pytest.skip(f"{sheet} not found")
    rows = read_sheet(sheet)
    samples = [r[0] for r in rows[1:]]
    out = tmp_path / "smoke"
    rule = ["--set", "low_depth.rule=A"]  # no default until the PI decides (DECISIONS §79)
    base = [exe, "interpret", "--samplesheet", str(sheet), "--outdir", str(out), "--batch", "SMOKE",
            *rule]

    cp = run(base, resources_dir)
    assert cp.returncode == 0, cp.stderr
    prov = out / "provenance"
    m = json.loads((prov / "run_manifest.json").read_text())
    assert m["status"] == "completed" and m["engine"]["git_commit"]
    assert json.loads((prov / "resolved_config.json").read_text())["assay"] == "WGS"
    for s in samples:
        assert (prov / "stages" / s).is_dir()
    assert len((out / "SMOKE.gDST_summary.tsv").read_text().splitlines()) == len(samples) + 1

    cp = run([*base, "--resume"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    assert set(statuses(out).values()) <= {"skipped", "not_applicable"}

    cp = run([*base, "--resume", "--mode", "whov3_tbp_lit"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    st = statuses(out)
    assert st[("_batch", "summary")] == "executed"
    assert {v for (s, _), v in st.items() if s != "_batch"} <= {"skipped", "not_applicable"}

    # missing and corrupt input, on a copy of the first sample's v1 files
    first, v1dir = rows[1][0], Path(rows[1][1])
    for defect in ("missing", "corrupt"):
        copy_root = tmp_path / f"v1copy_{defect}"
        copy_v1_subset(v1dir, copy_root, first)
        bracken = copy_root / "8_Kraken2" / f"{first}.S.braken"
        if defect == "missing":
            bracken.unlink()
        else:
            bracken.write_text("name\ttaxonomy_id\n" + bracken.read_text().split("\n", 1)[1])
        bad_sheet = tmp_path / f"sheet_{defect}.tsv"
        bad_sheet.write_text("\n".join(["\t".join(rows[0])] + [f"{first}\t{copy_root}"]
                                       + ["\t".join(r) for r in rows[2:]]) + "\n")
        bad_out = tmp_path / f"out_{defect}"
        cp = run([exe, "interpret", "--samplesheet", str(bad_sheet), "--outdir", str(bad_out),
                  *rule], resources_dir)
        assert cp.returncode == 7, cp.stderr
        assert ("no Kraken2/Bracken output" if defect == "missing" else "malformed Bracken") in cp.stderr
        assert statuses(bad_out)[(first, "v1_inputs")] == "failed"
        assert not list(bad_out.glob("*.gDST_summary.tsv"))
