"""v2.0.1 item 4 (DECISIONS §97, PI sync 18 4): the output folder is looked at before a run. Same settings
and inputs: the run continues there (finished stages skipped); otherwise it stops and names the differences
(--resume continues anyway); --restart moves the earlier results aside (nothing removed) and starts again.
A run that was stopped (at a stage boundary, or inside a stage with a work folder left) and continued gives
the same outputs as a run done in one go. Synthetic data only."""

from __future__ import annotations

import json
from datetime import UTC, datetime
from pathlib import Path

import pytest
from conftest import QC_MTBC, make_v1_sample, require_command, write_v1_bam
from test_cli import RULE, _sheet, _stage_status, ref, run

from gma_core import outdir as od

# ---------------------------------------------------------------- decision rules (no engine run)


def _identity(**change):
    cur = {"command": "interpret", "assay": "WGS", "batch": "T", "samplesheet_sha256": "a" * 64,
           "settings": {"low_depth.rule": "A", "interpretation.mode": "whov3"},
           "resources": {"gma_rdb": {"version": "2.0.0-rc5"}}, "engine_fingerprint": "f" * 64}
    cur.update(change)
    return cur


def _fake_run(out: Path, ident: dict, extra_settings: dict | None = None) -> None:
    (out / "provenance").mkdir(parents=True)
    (out / "provenance" / "run_manifest.json").write_text(json.dumps({
        "command": ident["command"], "assay": ident["assay"], "batch": ident["batch"],
        "samplesheet": {"path": "/x/sheet.tsv", "sha256": ident["samplesheet_sha256"]},
        "resources": {**ident["resources"], "stage_limits": {"ani": 3}},
        "engine": {"engine_fingerprint": ident["engine_fingerprint"]}}))
    params = {n: {"value": v} for n, v in {**ident["settings"], **(extra_settings or {})}.items()}
    (out / "provenance" / "resolved_config.json").write_text(json.dumps({"parameters": params}))
    (out / "result.tsv").write_text("x\n")


def test_new_continue_stop_resume_restart(tmp_path: Path) -> None:
    out = tmp_path / "out"
    cur = _identity()
    assert od.decide(out, resume=False, restart=False, current=cur).mode == "new"
    out.mkdir()
    assert od.decide(out, resume=False, restart=False, current=cur).mode == "new"
    _fake_run(out, cur, {"run.threads": 4, "run.jobs": 2})  # scheduling parameters do not count
    d = od.decide(out, resume=False, restart=False, current=cur)
    assert (d.mode, d.resume, d.ok) == ("continue", True, True) and "continuing the earlier run" in d.message
    for change, word in (({"settings": {"low_depth.rule": "B", "interpretation.mode": "whov3"}},
                          "setting low_depth.rule"),
                         ({"samplesheet_sha256": "b" * 64}, "samplesheet_sha256"),
                         ({"engine_fingerprint": "e" * 64}, "engine_fingerprint"),
                         ({"batch": "U"}, "batch"), ({"command": "run"}, "command"),
                         ({"resources": {"gma_rdb": {"version": "2.0.0-rc6"}}}, "resource gma_rdb")):
        other = _identity(**change)
        d = od.decide(out, resume=False, restart=False, current=other)
        assert (d.mode, d.ok) == ("stop", False) and word in d.message and "--restart" in d.message, change
        d = od.decide(out, resume=True, restart=False, current=other)  # --resume: continue anyway (v2.0)
        assert d.mode == "continue" and d.differences and word in d.differences[0]
    assert od.decide(out, resume=False, restart=False, current=_identity(assay="Hyb")).mode == "stop"
    assert od.decide(out, resume=True, restart=True, current=cur).mode == "stop"
    assert od.decide(out, resume=False, restart=True, current=cur).mode == "restart"


def test_folders_that_are_not_gma_runs_are_never_continued_or_moved(tmp_path: Path) -> None:
    out = tmp_path / "home_like"
    out.mkdir()
    (out / "notes.txt").write_text("x")
    for resume, restart in ((False, False), (True, False), (False, True)):
        d = od.decide(out, resume=resume, restart=restart, current=_identity())
        assert d.mode == "stop" and "not a GMA output folder" in d.message
    f = tmp_path / "file"
    f.write_text("x")
    assert od.decide(f, resume=False, restart=True, current=_identity()).mode == "stop"


def test_move_aside_keeps_everything(tmp_path: Path) -> None:
    out = tmp_path / "out"
    _fake_run(out, _identity())
    before = sorted(p.relative_to(out).as_posix() for p in out.rglob("*"))
    moved = od.move_aside(out, datetime(2026, 11, 28, 1, 2, 3, 456789, tzinfo=UTC))
    assert moved == tmp_path / "out.prev_20261128T010203_456789Z" and not out.exists()
    assert sorted(p.relative_to(moved).as_posix() for p in moved.rglob("*")) == before
    with pytest.raises(FileExistsError):
        out.mkdir()
        od.move_aside(out, datetime(2026, 11, 28, 1, 2, 3, 456789, tzinfo=UTC))


# ---------------------------------------------------------------- engine runs (synthetic interpret)

SKIP_COMPARE = ("provenance/", "logs/")  # run records: times, invocations, absolute output paths


def _files(root: Path) -> dict[str, bytes]:
    return {p.relative_to(root).as_posix(): p.read_bytes() for p in sorted(root.rglob("*"))
            if p.is_file() and not p.relative_to(root).as_posix().startswith(SKIP_COMPARE)}


def _cut(out: Path, sample: str, at_stage: str) -> list[str]:
    """Make `out` look like a run stopped inside `at_stage` of `sample`: the stages of the sample before it
    are finished, its manifest says 'running' with a work folder left, the later stages of the sample and the
    batch stages have neither manifest nor outputs. Returns the stages that must run again."""
    m = json.loads((out / "provenance" / "run_manifest.json").read_text())
    order = [r["stage"] for r in m["stages"] if r["sample"] == sample]
    later = order[order.index(at_stage):]
    batch = [r["stage"] for r in m["stages"] if r["sample"] == "_batch"]
    for s, stages in ((sample, later), ("_batch", batch)):
        for stage in stages:
            mf = out / "provenance" / "stages" / s / f"{stage}.json"
            rec = json.loads(mf.read_text())
            for o in rec.get("outputs", {}).values():
                p = out / o["path"]
                if p.is_file():
                    p.unlink()
            if s == sample and stage == at_stage:
                mf.write_text(json.dumps({**rec, "status": "running", "outputs": {}}))
                (out / "tmp" / f"{sample}.{stage}").mkdir(parents=True, exist_ok=True)
                (out / "tmp" / f"{sample}.{stage}" / "partial.vcf").write_text("##partial\n")
            else:
                mf.unlink()
    for stale in out.glob("T.*.tsv"):
        stale.unlink()
    return later


def test_continued_run_equals_one_shot_and_restart(resources_dir: Path, tmp_path: Path) -> None:
    exe = require_command("gmawgs")
    v1 = tmp_path / "v1"
    out_mtb = make_v1_sample(v1, "MTB1", [("Mycobacterium tuberculosis", 1773, 90000, 0.9),
                                          ("Mycobacterium avium", 1764, 10000, 0.1)], qc=QC_MTBC)
    write_v1_bam(out_mtb, "MTB1", ref(resources_dir), snvs={761110: "T"})
    make_v1_sample(v1, "NTM1", [("Mycobacteroides abscessus", 36809, 990, 0.99)])
    sheet = _sheet(tmp_path, v1, ["MTB1", "NTM1"])
    one, cont = tmp_path / "one", tmp_path / "cont"

    def cmd(out: Path, *opts: str) -> list[str]:
        return [exe, "interpret", "--samplesheet", str(sheet), "--outdir", str(out), "--batch", "T", *RULE,
                *opts]

    for out in (one, cont):
        cp = run(cmd(out), resources_dir)
        assert cp.returncode == 0, cp.stderr
    reference = _files(one)
    assert any(k.startswith("10_Judgement/") for k in reference)
    for at_stage in ("pileup", "variants"):  # inside a stage (work folder left); later stage boundary
        again = _cut(cont, "MTB1", at_stage)
        assert _files(cont) != reference
        cp = run(cmd(cont), resources_dir)  # no option: same settings and inputs -> continue
        assert cp.returncode == 0, cp.stderr
        assert "continuing the earlier run" in cp.stderr
        st = _stage_status(cont)
        mtb = {stage: v for (s, stage), v in st.items() if s == "MTB1"}
        assert {mtb[x] for x in again} <= {"executed", "not_applicable"}
        assert all(v in ("skipped", "not_applicable") for x, v in mtb.items() if x not in again)
        assert all(v in ("skipped", "not_applicable") for (s, _), v in st.items() if s == "NTM1")
        assert _files(cont) == reference  # same outputs as the run done in one go
        assert not (cont / "tmp" / f"MTB1.{at_stage}").exists()  # no work folder left
        manifests = (cont / "provenance" / "stages").rglob("*.json")
        assert {json.loads(p.read_text())["status"] for p in manifests} <= {"completed", "not_applicable"}

    # --restart: the earlier results move aside untouched and the run starts again
    before = {k: v for k, v in _files(cont).items()}
    n_before = sum(1 for _ in cont.rglob("*"))
    cp = run(cmd(cont, "--restart"), resources_dir)
    assert cp.returncode == 0, cp.stderr
    prev = [p for p in tmp_path.iterdir() if p.name.startswith("cont.prev_")]
    assert len(prev) == 1 and sum(1 for _ in prev[0].rglob("*")) == n_before and _files(prev[0]) == before
    assert set(_stage_status(cont).values()) <= {"executed", "not_applicable"}
    assert _files(cont) == reference
    assert f"the earlier results were moved to {prev[0]}" in cp.stderr


# ---------------------------------------------------------------- partial stdout outside the result folders


def test_partial_stdout_of_a_declared_output_is_written_under_tmp(tmp_path: Path) -> None:
    """Review finding: a stage stopped by SIGTERM while a tool wrote a declared output through
    stdout left a hidden partial file next to the outputs. v2.0.1: the partial file is under tmp/.stdout/."""
    from test_run_intermediates import make_ctx

    from gma_core.runner import Stage, StageExecution, StagePlan, run_pipeline

    class Listing(Stage):
        name = "listing"
        version = "1"
        scope = "sample"

        def plan(self, ctx, sample):
            return StagePlan(inputs={}, params={}, tools={}, outputs={"out": f"5_QC/{sample}.listing.txt"})

        def execute(self, exe: StageExecution) -> None:
            qc, tmp = exe.ctx.outdir / "5_QC", exe.ctx.outdir / "tmp" / ".stdout"
            exe.run_tool(["bash", "-c", f"ls -A {qc}; echo --; ls -A {tmp}"], log_name="ls",
                         stdout_output="out")

    ctx = make_ctx(tmp_path / "a", resume=False)
    run_pipeline(ctx, [Listing()], [], jobs=1)
    for s in ("S01", "S02"):
        qc_part, tmp_part = ctx.path(f"5_QC/{s}.listing.txt").read_text().split("--\n")
        partial = f".{s}.listing.txt."
        assert not [x for x in qc_part.split() if x.startswith(partial)]  # nothing next to the outputs
        assert [x for x in tmp_part.split() if x.startswith(partial)]  # the partial file was here
    assert not any((ctx.outdir / "tmp" / ".stdout").iterdir())  # renamed into place: nothing left
