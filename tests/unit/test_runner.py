"""Stage manifests, resume and subprocess execution (TASK A-4)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from gma_core.config import ParamDef, resolve_config
from gma_core.errors import InputError, StageError, ToolError
from gma_core.runner import (
    RunContext,
    Stage,
    StageExecution,
    StagePlan,
    run_pipeline,
    run_stage,
)
from gma_core.samplesheet import read_sample_sheet

RDB = [(ParamDef("interpretation.mode", "str", None, "", "gma_rdb:test", True,
                 choices=("whov3", "whov3_tbp_lit")), "whov3")]


class CopyStage(Stage):
    """Writes '<input text>|<mode>' per sample; counts executions."""

    name = "copy"
    version = "1"
    scope = "sample"

    def __init__(self, tools: dict[str, str] | None = None, fail: bool = False):
        self.tools = tools or {}
        self.fail = fail
        self.calls = 0

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        return StagePlan(
            inputs={"src": ctx.extra["inputs"] / f"{sample}.txt"},
            params={"interpretation.mode": ctx.config.value("interpretation.mode")},
            tools=dict(self.tools), outputs={"out": f"stage_out/{sample}.txt"})

    def execute(self, exe: StageExecution) -> None:
        self.calls += 1
        if self.fail:
            raise StageError("synthetic failure")
        text = exe.plan.inputs["src"].read_text()
        exe.write_output("out", f"{text}|{exe.plan.params['interpretation.mode']}")


class ToolStage(Stage):
    name = "tool"
    version = "1"

    def __init__(self, argv: list[str]):
        self.argv = argv

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        return StagePlan(inputs={}, params={}, tools={}, outputs={"out": f"tool/{sample}.txt"})

    def execute(self, exe: StageExecution) -> None:
        exe.run_tool(self.argv, log_name="cmd", stdout_output="out")


def make_ctx(tmp_path: Path, *, resume: bool, mode: str = "whov3", samples=("A", "B"),
             engine_tools=None) -> RunContext:
    inputs = tmp_path / "inputs"
    inputs.mkdir(exist_ok=True)
    for s in samples:
        if not (inputs / f"{s}.txt").exists():
            (inputs / f"{s}.txt").write_text(f"data-{s}")
    sheet_path = tmp_path / "sheet.tsv"
    sheet_path.write_text("sample_id\tv1_output_dir\n" + "".join(f"{s}\t{inputs}\n" for s in samples))
    config = resolve_config(assay="WGS", profile={}, rdb_parameters=RDB,
                            cli_options={"interpretation.mode": mode})
    return RunContext(outdir=tmp_path / "out", assay="WGS", config=config,
                      sheet=read_sample_sheet(sheet_path, "interpret"), resume=resume,
                      engine_tools=engine_tools or {"gma-core": "test"},
                      extra={"inputs": inputs})


def manifest(ctx: RunContext, stage: str, sample: str | None) -> dict:
    return json.loads(ctx.stage_manifest_path(stage, sample).read_text())


def test_first_run_then_resume_skips(tmp_path: Path) -> None:
    stage = CopyStage()
    ctx = make_ctx(tmp_path, resume=False)
    assert run_stage(ctx, stage, "A").status == "executed"
    m1 = ctx.stage_manifest_path("copy", "A").read_bytes()
    out = ctx.path("stage_out/A.txt")
    assert out.read_text() == "data-A|whov3"
    rec = json.loads(m1)
    assert rec["status"] == "completed" and rec["exit_code"] == 0
    assert rec["outputs"]["out"]["path"] == "stage_out/A.txt"  # relative to the output folder
    assert rec["inputs"]["src"]["sha256"]
    ctx = make_ctx(tmp_path, resume=True)
    assert run_stage(ctx, stage, "A").status == "skipped"
    assert stage.calls == 1
    assert ctx.stage_manifest_path("copy", "A").read_bytes() == m1


def test_without_resume_always_executes(tmp_path: Path) -> None:
    stage = CopyStage()
    run_stage(make_ctx(tmp_path, resume=False), stage, "A")
    run_stage(make_ctx(tmp_path, resume=False), stage, "A")
    assert stage.calls == 2


@pytest.mark.parametrize("change", ["input", "param", "tool", "engine", "stage_version", "output"])
def test_resume_reruns_when_manifest_differs(tmp_path: Path, change: str) -> None:
    stage = CopyStage(tools={"faketool": "1.0"})
    run_stage(make_ctx(tmp_path, resume=False), stage, "A")
    mode, engine = "whov3", None
    if change == "input":
        (tmp_path / "inputs" / "A.txt").write_text("changed")
    elif change == "param":
        mode = "whov3_tbp_lit"
    elif change == "tool":
        stage.tools = {"faketool": "1.1"}
    elif change == "engine":
        engine = {"gma-core": "other"}
    elif change == "stage_version":
        stage.version = "2"
    elif change == "output":
        (tmp_path / "out" / "stage_out" / "A.txt").write_text("tampered")
    ctx = make_ctx(tmp_path, resume=True, mode=mode, engine_tools=engine)
    assert run_stage(ctx, stage, "A").status == "executed"
    assert stage.calls == 2
    assert manifest(ctx, "copy", "A")["status"] == "completed"


def test_failed_stage_is_not_recorded_completed(tmp_path: Path) -> None:
    stage = CopyStage()
    run_stage(make_ctx(tmp_path, resume=False), stage, "A")
    stage.fail = True
    stage.version = "2"
    ctx = make_ctx(tmp_path, resume=True)
    with pytest.raises(StageError):
        run_stage(ctx, stage, "A")
    rec = manifest(ctx, "copy", "A")
    assert rec["status"] == "failed" and rec["outputs"] == {} and "synthetic failure" in rec["error"]
    # the next resume must run the stage again (a failed manifest is never reused)
    stage.fail = False
    assert run_stage(make_ctx(tmp_path, resume=True), stage, "A").status == "executed"


def test_missing_input_fails_and_is_recorded(tmp_path: Path) -> None:
    ctx = make_ctx(tmp_path, resume=False)
    (tmp_path / "inputs" / "A.txt").unlink()
    with pytest.raises(InputError, match="input src not found"):
        run_stage(ctx, CopyStage(), "A")
    assert manifest(ctx, "copy", "A")["status"] == "failed"


def test_tool_nonzero_exit_is_failure(tmp_path: Path) -> None:
    ctx = make_ctx(tmp_path, resume=False)
    with pytest.raises(ToolError, match="exited with status 3"):
        run_stage(ctx, ToolStage(["sh", "-c", "exit 3"]), "A")
    rec = manifest(ctx, "tool", "A")
    assert rec["status"] == "failed" and rec["exit_code"] == 3
    assert rec["commands"][0]["exit_code"] == 3
    assert not ctx.path("tool/A.txt").exists()


def test_tool_missing_executable(tmp_path: Path) -> None:
    with pytest.raises(ToolError, match="cannot start"):
        run_stage(make_ctx(tmp_path, resume=False), ToolStage(["/nonexistent/tool"]), "A")


def test_tool_arguments_are_not_shell_interpreted(tmp_path: Path) -> None:
    ctx = make_ctx(tmp_path, resume=False)
    run_stage(ctx, ToolStage(["echo", "a;b", "$HOME", "`x`"]), "A")
    assert ctx.path("tool/A.txt").read_text() == "a;b $HOME `x`\n"
    assert manifest(ctx, "tool", "A")["commands"][0]["argv"] == ["echo", "a;b", "$HOME", "`x`"]


def test_absolute_output_path_rejected(tmp_path: Path) -> None:
    class Bad(CopyStage):
        def plan(self, ctx, sample):
            p = super().plan(ctx, sample)
            p.outputs = {"out": str(tmp_path / "abs.txt")}
            return p

    with pytest.raises(StageError, match="relative"):
        run_stage(make_ctx(tmp_path, resume=False), Bad(), "A")


def test_pipeline_failure_blocks_batch_stage(tmp_path: Path) -> None:
    class Batch(Stage):
        name = "batch"
        version = "1"
        scope = "batch"
        ran = False

        def plan(self, ctx, sample):
            return StagePlan(inputs={}, params={}, tools={}, outputs={"o": "batch.txt"})

        def execute(self, exe):
            Batch.ran = True
            exe.write_output("o", "x")

    ctx = make_ctx(tmp_path, resume=False, samples=("A", "B", "C"))
    (tmp_path / "inputs" / "B.txt").unlink()
    with pytest.raises(StageError, match="1 sample stage") as info:
        run_pipeline(ctx, [CopyStage()], [Batch()], jobs=2)
    statuses = {(r.sample, r.stage): r.status for r in info.value.results}
    assert statuses[("A", "copy")] == "executed" and statuses[("C", "copy")] == "executed"
    assert statuses[("B", "copy")] == "failed" and statuses[(None, "batch")] == "not_run"
    assert not Batch.ran


def test_stage_manifests_are_deterministic(tmp_path: Path) -> None:
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    a = make_ctx(tmp_path / "a", resume=False)
    b = make_ctx(tmp_path / "b", resume=False)
    run_stage(a, CopyStage(), "A")
    run_stage(b, CopyStage(), "A")
    ma, mb = manifest(a, "copy", "A"), manifest(b, "copy", "A")
    # identical except the absolute input path
    ma["inputs"]["src"].pop("path")
    mb["inputs"]["src"].pop("path")
    assert ma == mb


def test_output_folders_exist_before_a_tool_runs(tmp_path: Path) -> None:
    """A tool that writes a declared output itself (not through write_output) finds its folder."""

    class Touch(Stage):
        name = "touch"
        version = "1"

        def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
            return StagePlan(inputs={}, params={}, tools={}, outputs={"out": f"deep/er/{sample}.txt"})

        def execute(self, exe: StageExecution) -> None:
            exe.run_tool(["touch", exe.output_path("out")], log_name="touch")

    ctx = make_ctx(tmp_path, resume=False)
    assert run_stage(ctx, Touch(), "A").status == "executed"
    assert ctx.path("deep/er/A.txt").is_file()
