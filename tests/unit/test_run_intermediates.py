"""run --keep-intermediates and resume (TASK terminal 2 step 12, 6-6; design v3 4, D12).

Synthetic stages with the upstream file names (no external tool): a resumed run gives the same bytes as a
run from the start; after the cleanup an unchanged resume skips every stage and removes nothing more; a
stage that must run again and reads a removed file makes it again through the stage that recorded it.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from gma_core.config import ParamDef, resolve_config
from gma_core.errors import StageError
from gma_core.runner import RunContext, Stage, StageExecution, StagePlan, run_pipeline
from gma_core.samplesheet import read_sample_sheet
from gma_core.upstream import CLEANUP_REL, RunCleanupStage, cleanup_candidates, read_cleanup_record, rel

RDB = [(ParamDef("interpretation.mode", "str", None, "", "gma_rdb:test", True,
                 choices=("whov3", "whov3_tbp_lit")), "whov3")]
SAMPLES = ("S01", "S02")


class FakeTrim(Stage):
    name = "trim"
    version = "1"
    scope = "sample"
    calls = 0

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        return StagePlan(inputs={"raw": ctx.extra["inputs"] / f"{sample}.txt"}, params={}, tools={},
                         outputs={"filt_r1": rel(sample, "filt_r1"), "filt_r2": rel(sample, "filt_r2")})

    def execute(self, exe: StageExecution) -> None:
        type(self).calls += 1
        raw = exe.plan.inputs["raw"].read_text()
        exe.write_output("filt_r1", f"R1 {raw}\n")
        exe.write_output("filt_r2", f"R2 {raw}\n")


class FakeKraken(Stage):
    name = "kraken"
    version = "1"
    scope = "sample"
    calls = 0

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        return StagePlan(inputs={"filt_r1": ctx.path(rel(sample, "filt_r1"))}, params={}, tools={},
                         outputs={"kreport": rel(sample, "kreport"),
                                  "kraken_reads": rel(sample, "kraken_reads")})

    def execute(self, exe: StageExecution) -> None:
        type(self).calls += 1
        text = exe.plan.inputs["filt_r1"].read_text()
        exe.write_output("kreport", f"report of {text}")
        exe.write_output("kraken_reads", f"reads of {text}")


class FakeFinal(Stage):
    """Reads the Kraken2 read output and the filtered R2 (as the species second round reads them)."""

    name = "final"
    version = "1"
    scope = "sample"
    calls = 0
    fail_once = False

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        return StagePlan(inputs={"reads": ctx.path(rel(sample, "kraken_reads")),
                                 "filt_r2": ctx.path(rel(sample, "filt_r2"))},
                         params={"suffix": ctx.extra.get("suffix", "v1")}, tools={},
                         outputs={"out": f"final/{sample}.txt"})

    def execute(self, exe: StageExecution) -> None:
        type(self).calls += 1
        if type(self).fail_once:
            type(self).fail_once = False
            raise StageError("synthetic interruption")
        i = exe.plan.inputs
        exe.write_output("out", i["reads"].read_text() + i["filt_r2"].read_text() + exe.plan.params["suffix"])


def make_ctx(base: Path, *, resume: bool, keep: str = "audit", **extra) -> RunContext:
    inputs = base.parent / "inputs"
    inputs.mkdir(exist_ok=True)
    for s in SAMPLES:
        (inputs / f"{s}.txt").write_text(f"data-{s}")
    sheet = base.parent / f"{base.name}.sheet.tsv"
    sheet.write_text("sample_id\tfastq_r1\tfastq_r2\n" + "".join(f"{s}\t{inputs}/{s}.txt\t{inputs}/{s}.txt\n"
                                                                 for s in SAMPLES))
    config = resolve_config(assay="WGS", profile={}, rdb_parameters=RDB,
                            cli_options={"interpretation.mode": "whov3"})
    outdir = base
    ext = {"inputs": inputs, "keep_intermediates": keep, **extra}
    if resume:
        ext["policy_deleted"] = read_cleanup_record(outdir / CLEANUP_REL)
    return RunContext(outdir=outdir, assay="WGS", config=config, sheet=read_sample_sheet(sheet, "run"),
                      resume=resume, engine_tools={"gma-core": "test"}, extra=ext)


def run(ctx: RunContext) -> list:
    return run_pipeline(ctx, [FakeTrim(), FakeKraken(), FakeFinal()], [RunCleanupStage()], jobs=1)


def files(outdir: Path) -> dict[str, bytes]:
    """Every file of the run folder except stage manifests and logs (they hold absolute input paths)."""
    return {p.relative_to(outdir).as_posix(): p.read_bytes() for p in sorted(outdir.rglob("*"))
            if p.is_file() and "provenance/stages" not in p.as_posix() and "/logs/" not in f"/{p.as_posix()}"}


@pytest.fixture(autouse=True)
def _reset_counts() -> None:
    for c in (FakeTrim, FakeKraken, FakeFinal):
        c.calls = 0
    FakeFinal.fail_once = False


def test_cleanup_removes_and_records(tmp_path: Path) -> None:
    ctx = make_ctx(tmp_path / "a", resume=False)
    (ctx.outdir / "tmp" / "S01.call").mkdir(parents=True)
    (ctx.outdir / "tmp" / "S01.call" / "left.vcf").write_text("x")
    run(ctx)
    for s in SAMPLES:
        assert not ctx.path(rel(s, "filt_r1")).exists() and not ctx.path(rel(s, "kraken_reads")).exists()
        assert ctx.path(rel(s, "kreport")).is_file() and ctx.path(f"final/{s}.txt").is_file()
    assert not (ctx.outdir / "tmp").exists()
    rows = read_cleanup_record(ctx.path(CLEANUP_REL))
    assert set(rows) == {rel(s, k) for s in SAMPLES for k in ("filt_r1", "filt_r2", "kraken_reads")} | {
        "tmp/S01.call/left.vcf"}
    assert all(r["level"] == "audit" and len(r["sha256"]) == 64 and int(r["size"]) > 0 for r in rows.values())


def test_resume_after_interruption_equals_fresh_run(tmp_path: Path) -> None:
    run(make_ctx(tmp_path / "fresh", resume=False))
    FakeFinal.fail_once = True
    with pytest.raises(StageError):
        run(make_ctx(tmp_path / "resumed", resume=False))
    # interrupted: nothing removed (the batch stages, cleanup included, do not run)
    assert (tmp_path / "resumed" / rel("S01", "filt_r1")).is_file()
    assert not (tmp_path / "resumed" / CLEANUP_REL).exists()
    calls = (FakeTrim.calls, FakeKraken.calls)
    run(make_ctx(tmp_path / "resumed", resume=True))
    assert (FakeTrim.calls, FakeKraken.calls) == calls  # only the interrupted stage ran again
    assert files(tmp_path / "resumed") == files(tmp_path / "fresh")


def test_unchanged_resume_after_cleanup_skips_everything(tmp_path: Path) -> None:
    run(make_ctx(tmp_path / "a", resume=False))
    before = files(tmp_path / "a")
    calls = (FakeTrim.calls, FakeKraken.calls, FakeFinal.calls)
    results = run(make_ctx(tmp_path / "a", resume=True))
    assert (FakeTrim.calls, FakeKraken.calls, FakeFinal.calls) == calls
    assert {r.status for r in results if r.sample is not None} == {"skipped"}
    assert files(tmp_path / "a") == before


def test_changed_stage_makes_removed_inputs_again(tmp_path: Path) -> None:
    run(make_ctx(tmp_path / "a", resume=False))
    run(make_ctx(tmp_path / "fresh_v2", resume=False, suffix="v2"))
    calls = (FakeTrim.calls, FakeKraken.calls, FakeFinal.calls)
    run(make_ctx(tmp_path / "a", resume=True, suffix="v2"))
    # per sample: final ran again; its removed inputs were made again by kraken and trim (forced)
    assert (FakeTrim.calls - calls[0], FakeKraken.calls - calls[1], FakeFinal.calls - calls[2]) == (2, 2, 2)
    assert files(tmp_path / "a") == files(tmp_path / "fresh_v2")


def test_removed_input_without_producer_is_a_clear_error(tmp_path: Path) -> None:
    run(make_ctx(tmp_path / "a", resume=False))
    for s in SAMPLES:
        (tmp_path / "a" / "provenance" / "stages" / s / "kraken.json").unlink()
    ctx = make_ctx(tmp_path / "a", resume=True, suffix="v2")
    with pytest.raises(StageError, match="removed by the intermediate-file policy and no earlier stage"):
        run_pipeline(ctx, [FakeTrim(), FakeFinal()], [RunCleanupStage()], jobs=1)


def test_levels(tmp_path: Path) -> None:
    ctx = make_ctx(tmp_path / "a", resume=False)
    audit = set(cleanup_candidates(ctx, "audit"))
    minimal = set(cleanup_candidates(ctx, "minimal"))
    assert rel("S01", "bam") not in audit and {rel("S01", "bam"), rel("S01", "bai")} <= minimal
    assert "3_fastqc/S01_Filtered_R2_fastqc.zip" in audit and audit < minimal
    assert cleanup_candidates(ctx, "all") == {}
    ctx.extra["upstream_from_bam"] = True  # the given BAM is never removed
    assert rel("S01", "bam") not in cleanup_candidates(ctx, "minimal")


def test_all_keeps_intermediates(tmp_path: Path) -> None:
    ctx = make_ctx(tmp_path / "a", resume=False, keep="all")
    run(ctx)
    assert ctx.path(rel("S01", "filt_r1")).is_file() and ctx.path(rel("S01", "kraken_reads")).is_file()
    assert read_cleanup_record(ctx.path(CLEANUP_REL)) == {}

