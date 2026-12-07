"""Stage interface, stage manifests, resume and subprocess execution.

Each stage writes a manifest per sample (or one per batch) at
    <outdir>/provenance/stages/<sample>/<stage>.json      (sample stages)
    <outdir>/provenance/stages/_batch/<stage>.json        (batch stages)
recording input hashes, parameters, tool versions, exit status and output
hashes. Output paths are relative to the output folder.

Resume (DECISIONS §7, §78 draft): a stage is skipped only when --resume is
given and the stored manifest is 'completed', its key (stage, stage version,
sample, input hashes, parameters, tool versions) is identical, and every
recorded output still exists with the recorded hash. Anything else re-runs the
stage. A failed stage is recorded as 'failed' and never as completed. A stage
that does not apply to a sample (Stage.not_applicable returns a reason, e.g.
resistance stages of a sample below the MTBC gate) is recorded as
'not_applicable' with the reason and runs nothing.

Intermediate-file policy (§92 D12): run --keep-intermediates removes intermediate files
after the batch stages succeeded and records them (path relative to the output folder, size, SHA-256)
in provenance/cleanup/run_cleanup.tsv; on --resume the record is ctx.extra["policy_deleted"]. A
recorded file counts as present with its recorded hash, both as a stage input (key) and as a recorded
output, so unchanged stages are still skipped. A stage that must run again and reads such a file
raises PolicyDeletedInput; run_pipeline then runs the earlier stage of the sample that recorded the file
as an output again (forced, recursively) and retries the stage.

Stage concurrency (DECISIONS §82): a stage with a resource class (e.g. "kraken2")
executes in at most ctx.limiter.limits[class] samples at a time; planning, hashing and
resume checks are not limited.

Timing (§84(draft)): when RunContext.timing is a list, every executed stage appends a row
(wall time, CPU user/system of the stage thread and of its child processes via wait4, peak RSS)
for provenance/timing.tsv. Timing is not part of any stage manifest, key or declared output.
max_rss_kb is the larger of the peak RSS of the stage's child processes and the peak RSS of the
engine process so far: in-process work cannot be separated per stage (Linux reports ru_maxrss
per process), so with --jobs > 1 the engine value is shared by the stages running together.

External tools run without a shell; a non-zero exit status raises ToolError. Their
thread use is bound to run.threads (DECISIONS §82): OMP_NUM_THREADS (bcftools/htslib of the
environment otherwise start one OpenMP thread per CPU) and JAVA_TOOL_OPTIONS
-XX:ActiveProcessorCount (SnpEff) are set unless the caller passes its own environment.
"""

from __future__ import annotations

import functools
import hashlib
import json
import logging
import os
import resource
import socket
import subprocess
import tempfile
import threading
import time
from abc import ABC, abstractmethod
from collections.abc import Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path, PurePosixPath
from typing import Any

from .capacity import StageLimiter
from .config import ResolvedConfig, canonical_json
from .errors import GmaError, InputError, StageError, ToolError
from .samplesheet import SampleRow, SampleSheet

STAGE_MANIFEST_SCHEMA = "gma.stage_manifest.v1"
BATCH = "_batch"
LOG = logging.getLogger("gma")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def tool_env(threads: int, base: Mapping[str, str] | None = None) -> dict[str, str]:
    """Environment of an external tool with its thread use bound to `threads` (§82)."""
    env = dict(os.environ if base is None else base)
    env["OMP_NUM_THREADS"] = str(threads)
    java = f"-XX:ActiveProcessorCount={threads}"
    old = env.get("JAVA_TOOL_OPTIONS", "")
    env["JAVA_TOOL_OPTIONS"] = f"{old} {java}".strip() if "ActiveProcessorCount" not in old else old
    return env


class PolicyDeletedInput(InputError):
    """A stage must run and one of its inputs was removed by the intermediate-file policy."""

    def __init__(self, label: str, paths: Sequence[str]):
        super().__init__(f"{label}: inputs removed by the intermediate-file policy: {', '.join(paths)}")
        self.paths = list(paths)


def policy_deleted(ctx: RunContext, path: Path) -> Mapping[str, Any] | None:
    """The cleanup record of a file removed by the intermediate-file policy (None if not recorded)."""
    record = ctx.extra.get("policy_deleted")
    if not record:
        return None
    try:
        rel = Path(os.path.abspath(path)).relative_to(Path(os.path.abspath(ctx.outdir))).as_posix()
    except ValueError:
        return None
    return record.get(rel)


def present(ctx: RunContext, path: Path) -> bool:
    """The file exists, or was removed by the intermediate-file policy (planning decisions that depend
    on a file's presence must not change after the cleanup)."""
    return path.is_file() or policy_deleted(ctx, path) is not None


def check_relative(rel: str) -> str:
    pure = PurePosixPath(rel)
    if pure.is_absolute() or ".." in pure.parts or rel in ("", "."):
        raise StageError(f"output path must be relative to the output folder: {rel!r}")
    return pure.as_posix()


def write_text_atomic(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(text)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


@dataclass
class StagePlan:
    """What a stage reads and writes, decided before it runs."""

    inputs: dict[str, Path]
    params: dict[str, Any]
    tools: dict[str, str]
    outputs: dict[str, str]
    data: dict[str, Any] = field(default_factory=dict)  # stage-private, not in the key


@dataclass
class RunContext:
    outdir: Path
    assay: str
    config: ResolvedConfig
    sheet: SampleSheet
    resume: bool
    engine_tools: dict[str, str]
    extra: dict[str, Any] = field(default_factory=dict)
    limiter: StageLimiter = field(default_factory=StageLimiter)
    timing: list[dict[str, Any]] | None = None  # rows of provenance/timing.tsv (None = off)
    timing_lock: threading.Lock = field(default_factory=threading.Lock)

    def path(self, rel: str) -> Path:
        return self.outdir / check_relative(rel)

    def row(self, sample: str) -> SampleRow:
        for row in self.sheet.rows:
            if row.sample_id == sample:
                return row
        raise StageError(f"sample not in sample sheet: {sample}")

    def stage_manifest_path(self, stage: str, sample: str | None) -> Path:
        return self.outdir / "provenance" / "stages" / (sample or BATCH) / f"{stage}.json"


class StageExecution:
    """Helpers handed to Stage.execute for one (stage, sample)."""

    def __init__(self, ctx: RunContext, stage: Stage, sample: str | None, plan: StagePlan,
                 input_records: Mapping[str, Mapping[str, Any]]):
        self.ctx = ctx
        self.stage = stage
        self.sample = sample
        self.plan = plan
        self.input_records = input_records
        self.commands: list[dict[str, Any]] = []
        self.child_user = self.child_sys = 0.0
        self.child_maxrss = 0

    def output_path(self, name: str) -> Path:
        return self.ctx.path(self.plan.outputs[name])

    def write_output(self, name: str, text: str) -> None:
        write_text_atomic(self.output_path(name), text)

    def run_tool(self, argv: Sequence[str | os.PathLike[str]], *, log_name: str,
                 stdout_output: str | None = None, cwd: Path | None = None,
                 env: Mapping[str, str] | None = None, stdout_path: Path | None = None) -> None:
        """Run one external command without a shell. Non-zero exit raises ToolError.
        stdout goes to a declared output (stdout_output) or a work file (stdout_path)."""
        args = [os.fspath(a) for a in argv]
        if env is None:
            env = tool_env(int(self.ctx.config.value("run.threads")))
        log_rel = f"logs/{self.sample or BATCH}/{self.stage.name}.{log_name}.log"
        log_path = self.ctx.path(log_rel)
        log_path.parent.mkdir(parents=True, exist_ok=True)
        stdout_target = self.output_path(stdout_output) if stdout_output else stdout_path
        tmp_out = None
        try:
            with log_path.open("w", encoding="utf-8") as log_handle:
                log_handle.write("argv: " + json.dumps(args) + "\n")
                log_handle.flush()
                if stdout_target is not None:
                    stdout_target.parent.mkdir(parents=True, exist_ok=True)
                    # v2.0.1: the partial stdout of a declared output is written under tmp/.stdout/ of the
                    # output folder, so a run stopped by a signal leaves no hidden partial file next to the
                    # outputs (run_cleanup records and removes tmp/ in run); a work file stays in its folder
                    tmp_dir = stdout_target.parent
                    if stdout_output:
                        tmp_dir = self.ctx.outdir / "tmp" / ".stdout"
                        tmp_dir.mkdir(parents=True, exist_ok=True)
                    fd, tmp_out = tempfile.mkstemp(prefix=f".{stdout_target.name}.", dir=tmp_dir)
                    with os.fdopen(fd, "wb") as out_handle:
                        returncode = self._spawn(args, out_handle, log_handle, cwd, env)
                else:
                    returncode = self._spawn(args, log_handle, subprocess.STDOUT, cwd, env)
        except OSError as exc:
            self.commands.append({"argv": args, "exit_code": None, "log": log_rel})
            raise ToolError(f"cannot start {args[0]}: {exc}", argv=args) from exc
        self.commands.append({"argv": args, "exit_code": returncode, "log": log_rel})
        if returncode != 0:
            if tmp_out and os.path.exists(tmp_out):
                os.unlink(tmp_out)
            raise ToolError(
                f"{args[0]} exited with status {returncode} (log: {log_rel})",
                argv=args, returncode=returncode,
            )
        if stdout_target is not None and tmp_out is not None:
            os.replace(tmp_out, stdout_target)


    def _spawn(self, args, stdout, stderr, cwd, env) -> int:
        """Start a child, wait with wait4 and add its resource usage to the stage (timing)."""
        proc = subprocess.Popen(args, stdout=stdout, stderr=stderr, cwd=cwd,
                                env=dict(env) if env else None)
        _, status, ru = os.wait4(proc.pid, 0)
        proc.returncode = os.waitstatus_to_exitcode(status)
        self.child_user += ru.ru_utime
        self.child_sys += ru.ru_stime
        self.child_maxrss = max(self.child_maxrss, ru.ru_maxrss)
        return proc.returncode


TIMING_COLUMNS = ["sample", "stage", "start_utc", "end_utc", "wall_s", "cpu_user_s", "cpu_sys_s",
                  "max_rss_kb", "threads", "jobs", "host", "load1_start"]


def _utc() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def _load1() -> str:
    try:
        return f"{os.getloadavg()[0]:.2f}"
    except OSError:
        return "-"


class Stage(ABC):
    """A unit of work with a manifest. scope is 'sample', 'batch' or 'barrier' (run_pipeline)."""

    name: str = ""
    version: str = ""
    scope: str = "sample"
    resource_class: str | None = None  # stage concurrency class (DECISIONS §82)
    always_run: bool = False  # never skipped on --resume (run_cleanup: files made again must be removed)

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        """Reason why the stage does not apply to this sample, or None (it applies)."""
        return None

    @abstractmethod
    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        """Declare inputs, parameters, tool versions and outputs."""

    @abstractmethod
    def execute(self, exe: StageExecution) -> None:
        """Produce every declared output or raise a GmaError."""


@dataclass
class StageResult:
    sample: str | None
    stage: str
    status: str  # executed | skipped | failed | not_run | not_applicable
    message: str = ""

    def record(self) -> dict[str, Any]:
        return {"sample": self.sample or BATCH, "stage": self.stage, "status": self.status,
                "message": self.message}


def _key(stage: Stage, sample: str | None, inputs: Mapping[str, Mapping[str, Any]],
         params: Mapping[str, Any], tools: Mapping[str, str]) -> str:
    obj = {
        "stage": stage.name, "stage_version": stage.version, "sample": sample or BATCH,
        "inputs": {k: {"sha256": v["sha256"], "size": v["size"]} for k, v in sorted(inputs.items())},
        "params": dict(params), "tools": dict(tools),
    }
    return hashlib.sha256(canonical_json(obj).encode("utf-8")).hexdigest()


def _outputs_match(ctx: RunContext, recorded: Mapping[str, Any], declared: Mapping[str, str]) -> bool:
    if set(recorded) != set(declared):
        return False
    for name, rec in recorded.items():
        if rec.get("path") != declared[name]:
            return False
        path = ctx.path(declared[name])
        if not path.is_file():
            gone = policy_deleted(ctx, path)
            if gone is None or gone.get("sha256") != rec.get("sha256"):
                return False
        elif sha256_file(path) != rec.get("sha256"):
            return False
    return True


def run_stage(ctx: RunContext, stage: Stage, sample: str | None, *, force: bool = False) -> StageResult:
    """Run one stage for one sample (or the batch). force: run even if the stored manifest matches
    (regeneration of a file removed by the intermediate-file policy)."""
    label = f"{stage.name} [{sample or BATCH}]"
    manifest_path = ctx.stage_manifest_path(stage.name, sample)
    archived = ctx.extra.get("archived_samples") or ()
    if sample is not None and sample in archived:  # batch mode, §92 D5: archive checked, run files removed
        LOG.info("%s: skipped (evidence archived and its run files removed)", label)
        return StageResult(sample, stage.name, "skipped", "evidence archived; run files removed")
    try:
        reason = stage.not_applicable(ctx, sample)
        if reason is not None:
            write_text_atomic(manifest_path, canonical_json({
                "schema": STAGE_MANIFEST_SCHEMA, "stage": stage.name,
                "stage_version": stage.version, "sample": sample or BATCH, "key": None,
                "inputs": {}, "params": {}, "tools": {}, "status": "not_applicable",
                "exit_code": None, "error": None, "reason": reason, "commands": [],
                "outputs": {},
            }))
            LOG.info("%s: not applicable (%s)", label, reason)
            return StageResult(sample, stage.name, "not_applicable", reason)
        plan = stage.plan(ctx, sample)
        declared = {name: check_relative(rel) for name, rel in sorted(plan.outputs.items())}
        plan.outputs = declared
        tools = {**ctx.engine_tools, **plan.tools}
        input_records: dict[str, dict[str, Any]] = {}
        removed: list[str] = []
        for name, path in sorted(plan.inputs.items()):
            if not path.is_file():
                gone = policy_deleted(ctx, path)
                if gone is None:
                    raise InputError(f"{label}: input {name} not found: {path}")
                input_records[name] = {"path": str(path), "sha256": gone["sha256"], "size": int(gone["size"])}
                removed.append(str(gone["path"]))
                continue
            try:
                input_records[name] = {"path": str(path), "sha256": sha256_file(path),
                                       "size": path.stat().st_size}
            except OSError as exc:
                raise InputError(f"{label}: cannot read input {name} {path}: {exc}") from exc
        key = _key(stage, sample, input_records, plan.params, tools)
    except GmaError as exc:
        # Planning failed (missing or unreadable input): record the failed attempt.
        write_text_atomic(manifest_path, canonical_json({
            "schema": STAGE_MANIFEST_SCHEMA, "stage": stage.name, "stage_version": stage.version,
            "sample": sample or BATCH, "key": None, "inputs": {}, "params": {},
            "tools": dict(ctx.engine_tools), "status": "failed", "exit_code": None,
            "error": f"{type(exc).__name__}: {exc}", "commands": [], "outputs": {},
        }))
        raise

    if ctx.resume and not force and not stage.always_run and manifest_path.is_file():
        try:
            old = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
            LOG.warning("%s: stored stage manifest unreadable (%s); re-running", label, exc)
            old = None
        if (isinstance(old, dict) and old.get("status") == "completed" and old.get("key") == key
                and _outputs_match(ctx, old.get("outputs", {}), declared)):
            LOG.info("%s: skipped (stage manifest identical)", label)
            return StageResult(sample, stage.name, "skipped")
    if removed:  # the stage must run but reads files removed by the policy: run_pipeline regenerates them
        raise PolicyDeletedInput(label, removed)

    base = {
        "schema": STAGE_MANIFEST_SCHEMA, "stage": stage.name, "stage_version": stage.version,
        "sample": sample or BATCH, "key": key, "inputs": input_records,
        "params": plan.params, "tools": tools,
    }
    write_text_atomic(manifest_path, canonical_json({**base, "status": "running", "exit_code": None,
                                                     "error": None, "commands": [], "outputs": {}}))
    exe = StageExecution(ctx, stage, sample, plan, input_records)
    for rel in declared.values():  # tools write into these folders (they do not create them)
        ctx.path(rel).parent.mkdir(parents=True, exist_ok=True)
    t_start, t_utc, t_load = time.monotonic(), _utc(), _load1()
    ru0 = resource.getrusage(resource.RUSAGE_THREAD)
    try:
        with ctx.limiter.slot(stage.resource_class):
            stage.execute(exe)
        if ctx.timing is not None:
            ru1 = resource.getrusage(resource.RUSAGE_THREAD)
            row = {"sample": sample or BATCH, "stage": stage.name, "start_utc": t_utc,
                   "end_utc": _utc(), "wall_s": f"{time.monotonic() - t_start:.2f}",
                   "cpu_user_s": f"{ru1.ru_utime - ru0.ru_utime + exe.child_user:.2f}",
                   "cpu_sys_s": f"{ru1.ru_stime - ru0.ru_stime + exe.child_sys:.2f}",
                   "max_rss_kb": str(max(exe.child_maxrss,
                                         resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)),
                   "threads": str(ctx.config.value("run.threads")),
                   "jobs": str(ctx.config.value("run.jobs")), "host": socket.gethostname(),
                   "load1_start": t_load}
            with ctx.timing_lock:
                ctx.timing.append(row)
        outputs: dict[str, Any] = {}
        for name, rel in declared.items():
            path = ctx.path(rel)
            if not path.is_file():
                raise StageError(f"{label}: declared output {name} was not produced: {rel}")
            outputs[name] = {"path": rel, "sha256": sha256_file(path), "size": path.stat().st_size}
    except Exception as exc:
        exit_code = exc.returncode if isinstance(exc, ToolError) else None
        write_text_atomic(manifest_path, canonical_json({
            **base, "status": "failed", "exit_code": exit_code,
            "error": f"{type(exc).__name__}: {exc}", "commands": exe.commands, "outputs": {},
        }))
        raise
    write_text_atomic(manifest_path, canonical_json({
        **base, "status": "completed", "exit_code": 0, "error": None,
        "commands": exe.commands, "outputs": outputs,
    }))
    LOG.info("%s: executed", label)
    return StageResult(sample, stage.name, "executed")


def _producer(ctx: RunContext, earlier: Sequence[Stage], sample: str, rel: str) -> Stage | None:
    """The earlier stage whose stored manifest records rel as an output."""
    for stage in reversed(earlier):
        path = ctx.stage_manifest_path(stage.name, sample)
        try:
            outputs = json.loads(path.read_text(encoding="utf-8")).get("outputs", {})
        except (OSError, ValueError):
            continue
        if any(o.get("path") == rel for o in outputs.values()):
            return stage
    return None


def _run_regenerating(ctx: RunContext, stage: Stage, sample: str, earlier: Sequence[Stage],
                      results: list[StageResult], *, force: bool = False) -> StageResult:
    """run_stage; inputs removed by the intermediate-file policy are made again by their producer stage
    (forced, recursively) before the stage is retried."""
    try:
        return run_stage(ctx, stage, sample, force=force)
    except PolicyDeletedInput as exc:
        for rel in exc.paths:
            if ctx.path(rel).is_file():
                continue
            producer = _producer(ctx, earlier, sample, rel)
            k = next((j for j, s in enumerate(earlier) if s is producer), None)
            if k is None:
                raise InputError(f"{stage.name} [{sample}]: {rel} was removed by the intermediate-file "
                                 "policy and no earlier stage of this run records it; start a new run "
                                 "(or keep it with --keep-intermediates all)") from exc
            LOG.info("%s [%s]: making %s again (removed by the intermediate-file policy)",
                     earlier[k].name, sample, rel)
            results.append(_run_regenerating(ctx, earlier[k], sample, earlier[:k], results, force=True))
        return run_stage(ctx, stage, sample, force=force)


def run_pipeline(ctx: RunContext, sample_stages: Sequence[Stage], batch_stages: Sequence[Stage],
                 jobs: int) -> list[StageResult]:
    """Run sample stages for every sample, then batch stages.

    A failing sample stops its own later stages; other samples continue. If any
    sample failed, batch stages do not run and StageError is raised after all
    samples were attempted (results are attached to the exception).

    Barrier stages (scope "barrier", v2.2 registration 3.1 run_qc) in the sample stage list run once, between
    the sample stages before them (every sample) and the sample stages after them. A barrier that applies
    does not run after a sample failure (its run-level values would miss that sample): the later sample
    stages of every sample are then not run. A barrier that does not apply is recorded as such and the run
    goes on as without it.
    """
    samples = sorted(ctx.sheet.sample_ids, key=os.fsencode)
    segments: list[Stage | list[Stage]] = []
    for stage in sample_stages:
        if stage.scope == "barrier":
            segments.append(stage)
        elif segments and isinstance(segments[-1], list):
            segments[-1].append(stage)
        else:
            segments.append([stage])
    earlier: list[Stage] = []  # sample stages of the segments already run (policy regeneration)
    stopped: dict[str, str] = {}  # sample -> why its later stages do not run

    def one_sample(sample: str, stages: list[Stage], before: list[Stage]) -> list[StageResult]:
        results: list[StageResult] = []
        why = stopped.get(sample)
        for i, stage in enumerate(stages):
            if why is not None:
                results.append(StageResult(sample, stage.name, "not_run", why))
                continue
            try:
                results.append(_run_regenerating(ctx, stage, sample, [*before, *stages[:i]], results))
            except GmaError as exc:
                LOG.error("%s [%s]: FAILED: %s", stage.name, sample, exc)
                results.append(StageResult(sample, stage.name, "failed", str(exc)))
                why = "earlier stage failed"
        return results

    results: list[StageResult] = []
    for segment in segments:
        if not isinstance(segment, list):
            if any(r.status == "failed" for r in results) and segment.not_applicable(ctx, None) is None:
                results.append(StageResult(None, segment.name, "not_run", "sample stage failures"))
                for sample in samples:
                    stopped.setdefault(sample, f"{segment.name} not run (sample stage failures)")
                continue
            try:
                results.append(run_stage(ctx, segment, None))
            except GmaError as exc:
                results.append(StageResult(None, segment.name, "failed", str(exc)))
                exc.results = results  # type: ignore[attr-defined]
                raise
            continue
        run_one = functools.partial(one_sample, stages=segment, before=list(earlier))
        if jobs <= 1:
            out = [run_one(sample) for sample in samples]
        else:
            with ThreadPoolExecutor(max_workers=jobs) as pool:
                out = list(pool.map(run_one, samples))
        for sample, sample_results in zip(samples, out, strict=True):
            results.extend(sample_results)
            if any(r.status == "failed" for r in sample_results):
                stopped.setdefault(sample, "earlier stage failed")
        earlier.extend(segment)
    failures = [r for r in results if r.status == "failed"]
    if failures:
        for stage in batch_stages:
            results.append(StageResult(None, stage.name, "not_run", "sample stage failures"))
        err = StageError(
            f"{len(failures)} sample stage(s) failed: "
            + "; ".join(f"{r.stage} [{r.sample}]: {r.message}" for r in failures[:5])
            + ("; ..." if len(failures) > 5 else "")
        )
        err.results = results  # type: ignore[attr-defined]
        raise err
    for stage in batch_stages:
        try:
            results.append(run_stage(ctx, stage, None))
        except GmaError as exc:
            results.append(StageResult(None, stage.name, "failed", str(exc)))
            exc.results = results  # type: ignore[attr-defined]
            raise
    return results


def write_timing(outdir: Path, rows: Sequence[Mapping[str, str]], stamp: str) -> None:
    """provenance/timing.tsv (+ runs/<stamp>.timing.tsv) and timing_summary.tsv: per stage,
    median and maximum of wall time, CPU and peak RSS (§84(draft); not a determined output)."""
    import statistics
    rows = sorted(rows, key=lambda r: (r["start_utc"], r["sample"], r["stage"]))
    text = "\t".join(TIMING_COLUMNS) + "\n" + "".join(
        "\t".join(r[c] for c in TIMING_COLUMNS) + "\n" for r in rows)
    write_text_atomic(outdir / "provenance" / "timing.tsv", text)
    write_text_atomic(outdir / "provenance" / "runs" / f"{stamp}.timing.tsv", text)
    cols = ["stage", "n", "wall_s_median", "wall_s_max", "cpu_s_median", "cpu_s_max",
            "max_rss_kb_median", "max_rss_kb_max"]
    out = []
    for stage in dict.fromkeys(r["stage"] for r in rows):
        rs = [r for r in rows if r["stage"] == stage]
        wall = [float(r["wall_s"]) for r in rs]
        cpu = [float(r["cpu_user_s"]) + float(r["cpu_sys_s"]) for r in rs]
        rss = [int(r["max_rss_kb"]) for r in rs]
        out.append([stage, str(len(rs)), f"{statistics.median(wall):.2f}", f"{max(wall):.2f}",
                    f"{statistics.median(cpu):.2f}", f"{max(cpu):.2f}", f"{statistics.median(rss):.0f}",
                    str(max(rss))])
    write_text_atomic(outdir / "provenance" / "timing_summary.tsv",
                      "\t".join(cols) + "\n" + "".join("\t".join(r) + "\n" for r in out))
