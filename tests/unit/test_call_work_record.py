"""v2.0.1 item 5 (PI sync 18 5): the files the call stage removes with its work folder are recorded (path,
size, SHA-256) in provenance/cleanup/<s>.call_work.tsv before the removal and copied into
provenance/cleanup/run_cleanup.tsv by run_cleanup; with --keep-intermediates all nothing is removed (header
only, the folder kept in intermediates/). The provenance table marks an engine commit '-dirty' when the work
tree was not clean. Synthetic stages, no external tool."""

from __future__ import annotations

import hashlib
from pathlib import Path

from test_run_intermediates import SAMPLES, FakeFinal, FakeKraken, FakeTrim, make_ctx

from gma_core.interpret.provenance_table import dirty_commit
from gma_core.runner import RunContext, Stage, StageExecution, StagePlan, run_pipeline
from gma_core.upstream import (
    CALL_WORK_REASON,
    CLEANUP_REL,
    CallStage,
    RunCleanupStage,
    _finish,
    _work,
    call_work_rel,
    read_cleanup_record,
    work_record,
)


class FakeCall(Stage):
    """The end of the call stage: final VCF, work record, work folder removed (or kept with 'all')."""

    name = "call"
    version = "1"
    scope = "sample"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        return StagePlan(inputs={}, params={}, tools={},
                         outputs={"vcf": f"6_Variant_Call/{sample}_filtered.vcf",
                                  "work_record": call_work_rel(sample)})

    def execute(self, exe: StageExecution) -> None:
        work = _work(exe, "call")
        (work / "raw.vcf").write_text(f"raw {exe.sample}\n")
        (work / "sub").mkdir()
        (work / "sub" / "A.vcf").write_text(f"all positions {exe.sample}\n" * 3)
        exe.write_output("vcf", "##fileformat=VCFv4.2\n")
        exe.write_output("work_record", work_record(exe.ctx, work, CALL_WORK_REASON))
        _finish(exe, work)


def _run(ctx: RunContext) -> None:
    run_pipeline(ctx, [FakeTrim(), FakeKraken(), FakeFinal(), FakeCall()], [RunCleanupStage()], jobs=1)


def test_call_work_files_recorded_before_removal(tmp_path: Path) -> None:
    ctx = make_ctx(tmp_path / "a", resume=False)
    _run(ctx)
    merged = read_cleanup_record(ctx.path(CLEANUP_REL))
    for s in SAMPLES:
        assert not (ctx.outdir / "tmp" / f"{s}.call").exists()
        rec = read_cleanup_record(ctx.path(call_work_rel(s)))
        want = {f"tmp/{s}.call/raw.vcf": f"raw {s}\n".encode(),
                f"tmp/{s}.call/sub/A.vcf": (f"all positions {s}\n" * 3).encode()}
        assert set(rec) == set(want)
        for path, data in want.items():
            r = rec[path]
            assert (r["size"], r["sha256"]) == (str(len(data)), hashlib.sha256(data).hexdigest())
            assert (r["level"], r["reason"]) == ("audit", CALL_WORK_REASON)
            assert merged[path] == r  # copied into run_cleanup.tsv


def test_all_keeps_the_call_work_folder_and_records_nothing(tmp_path: Path) -> None:
    ctx = make_ctx(tmp_path / "a", resume=False, keep="all")
    _run(ctx)
    for s in SAMPLES:
        assert ctx.path(call_work_rel(s)).read_text() == "path\tsize\tsha256\tlevel\treason\n"
        assert (ctx.outdir / "intermediates" / f"{s}.call" / "raw.vcf").is_file()
    assert read_cleanup_record(ctx.path(CLEANUP_REL)) == {}


def test_call_stage_version_and_dirty_commit() -> None:
    assert CallStage.version == "4"  # v2.0.1: 3 header definitions, 4 work-folder record (this item)
    assert dirty_commit(None, True) == "-" and dirty_commit("", False) == "-"
    assert dirty_commit("a" * 40, False) == "a" * 40
    assert dirty_commit("a" * 40, True) == "a" * 40 + "-dirty"
