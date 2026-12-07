"""timing.tsv (§84(draft)): rows per executed stage, child CPU counted, outputs unchanged."""

from __future__ import annotations

from pathlib import Path

from gma_core.config import resolve_config
from gma_core.runner import (
    TIMING_COLUMNS,
    RunContext,
    Stage,
    StageExecution,
    StagePlan,
    run_pipeline,
    write_timing,
)
from gma_core.samplesheet import read_sample_sheet


class BusyStage(Stage):
    name = "busy"
    version = "1"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        return StagePlan(inputs={}, params={}, tools={}, outputs={"out": f"busy/{sample}.txt"})

    def execute(self, exe: StageExecution) -> None:
        exe.run_tool(["sh", "-c", "i=0; while [ $i -lt 20000 ]; do i=$((i+1)); done; echo $i"],
                     log_name="busy", stdout_output="out")


def ctx(tmp_path: Path, out: str, timing) -> RunContext:
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text(f"sample_id\tv1_output_dir\nA\t{tmp_path}\nB\t{tmp_path}\n")
    cfg = resolve_config(assay="WGS", profile={}, rdb_parameters=[])
    return RunContext(outdir=tmp_path / out, assay="WGS", config=cfg, resume=False,
                      sheet=read_sample_sheet(sheet, "interpret"), engine_tools={"gma-core": "t"},
                      timing=timing)


def test_timing_rows_and_identical_outputs(tmp_path: Path) -> None:
    on = ctx(tmp_path, "on", [])
    run_pipeline(on, [BusyStage()], [], jobs=2)
    off = ctx(tmp_path, "off", None)
    run_pipeline(off, [BusyStage()], [], jobs=1)
    for s in ("A", "B"):
        assert on.path(f"busy/{s}.txt").read_bytes() == off.path(f"busy/{s}.txt").read_bytes()
        m_on = on.stage_manifest_path("busy", s).read_text()
        assert "wall_s" not in m_on  # timing is not part of the stage manifest
    assert len(on.timing) == 2 and set(on.timing[0]) == set(TIMING_COLUMNS)
    assert all(float(r["cpu_user_s"]) + float(r["cpu_sys_s"]) > 0 for r in on.timing)  # child CPU
    write_timing(on.outdir, on.timing, "stamp")
    rows = (on.outdir / "provenance/timing.tsv").read_text().splitlines()
    assert rows[0].split("\t") == TIMING_COLUMNS and len(rows) == 3
    summ = (on.outdir / "provenance/timing_summary.tsv").read_text().splitlines()
    assert summ[1].split("\t")[:2] == ["busy", "2"]
