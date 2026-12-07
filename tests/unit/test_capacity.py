"""Resource check (DECISIONS §82): thread cap, stage concurrency, memory, Kraken2 pins."""

from __future__ import annotations

import hashlib
import threading
import time
from pathlib import Path

import pytest

from gma_core import capacity
from gma_core.capacity import (
    GB,
    Host,
    StageLimiter,
    auto_threads,
    formula_thread_cap,
    plan_capacity,
    resolve_threads,
)
from gma_core.config import resolve_config
from gma_core.errors import ConfigError, ResourceError
from gma_core.kraken import bracken_argv, kraken2_argv
from gma_core.resources import (
    KrakenDbPin,
    KrakenFilePin,
    kraken2_db_for,
    load_pins,
    verify_kraken2_db,
)
from gma_core.runner import RunContext, Stage, StageExecution, StagePlan, run_pipeline
from gma_core.samplesheet import read_sample_sheet

HOST = Host(logical_cpus=224, load1=60.0, mem_available_bytes=2800 * GB)
K2_SIZES = {"hash.k2d": 101 * GB, "taxo.k2d": 5_000_000, "opts.k2d": 64, "names.dmp": 999}


def cfg(**cli: str):
    return resolve_config(assay="WGS", profile={}, rdb_parameters=[],
                          cli_set=[f"{k}={v}" for k, v in cli.items() if "." in k],
                          cli_options={"run.threads": cli.get("threads"), "run.jobs": cli.get("jobs")})


def test_formula_is_the_section_82_minimum() -> None:
    # min(floor(0.7 x 224) = 156, floor(224 - 60 - 44.8) = 119)
    assert formula_thread_cap(224, 60.0) == 119
    assert formula_thread_cap(224, 0.0) == 156
    assert formula_thread_cap(8, 30.0) == 1  # never below one thread


def test_defaults_and_overridability() -> None:
    c = cfg()
    assert c.value("kraken2.memory_mapping") is True
    assert c.value("run.max_threads") == 0
    for name in ("kraken2.memory_mapping", "run.max_threads", "run.kraken2_max_parallel",
                 "run.memory_limit_gb", "run.min_free_disk_gb"):
        assert c.params[name].user_overridable
    off = cfg(**{"kraken2.memory_mapping": "false"})
    assert off.value("kraken2.memory_mapping") is False
    assert [p.name for p in off.non_default()] == ["kraken2.memory_mapping"]


def test_jobs_times_threads_over_formula_cap_fails() -> None:
    plan = plan_capacity(cfg(jobs="7", threads="16"), HOST)  # 112 <= 119
    assert plan.thread_cap == 119 and plan.cap_source == "formula"
    with pytest.raises(ConfigError, match="exceeds the thread cap 119"):
        plan_capacity(cfg(jobs="8", threads="16"), HOST)  # 128 > 119


def test_explicit_cap_replaces_formula() -> None:
    plan = plan_capacity(cfg(jobs="3", threads="16", **{"run.max_threads": "48"}), HOST)
    assert plan.thread_cap == 48 and plan.cap_source == "run.max_threads"
    with pytest.raises(ConfigError, match="run.max_threads"):
        plan_capacity(cfg(jobs="4", threads="16", **{"run.max_threads": "48"}), HOST)


def test_threads_default_is_automatic() -> None:
    """2.2.1 (c): run.threads 0 (default) = min(16, cap // jobs), at least 1; it stays a default."""
    c = cfg()
    assert c.params["run.threads"].default == 0 and c.value("run.threads") == 0
    plan = plan_capacity(c, HOST)  # cap 119, jobs 1
    assert (plan.threads, plan.threads_source) == (16, "automatic")
    assert c.value("run.threads") == 16 and c.params["run.threads"].source == "automatic"
    assert "run.threads" not in [p.name for p in c.non_default()]
    assert plan.record()["threads_source"] == "automatic"
    assert plan_capacity(cfg(jobs="8"), HOST).threads == 14  # 119 // 8
    one = Host(logical_cpus=1, load1=0.5, mem_available_bytes=8 * GB)
    assert plan_capacity(cfg(), one).threads == 1  # cap 1
    four = Host(logical_cpus=4, load1=0.0, mem_available_bytes=8 * GB)
    assert plan_capacity(cfg(), four).threads == 2  # cap min(2, 3)
    assert plan_capacity(cfg(threads="0"), four).threads_source == "automatic"


def test_threads_given_by_the_user_are_kept_and_refused_only_over_the_cap() -> None:
    four = Host(logical_cpus=4, load1=0.0, mem_available_bytes=8 * GB)
    plan = plan_capacity(cfg(threads="2"), four)
    assert (plan.threads, plan.threads_source) == (2, "user")
    with pytest.raises(ConfigError, match="leave --threads out"):
        plan_capacity(cfg(threads="16"), four)
    with pytest.raises(ConfigError, match="exceeds the thread cap 1"):  # jobs given above the cap
        plan_capacity(cfg(jobs="3"), Host(logical_cpus=1, load1=0.0, mem_available_bytes=GB))


def test_automatic_threads_share_the_cap_between_chunks_and_jobs() -> None:
    c = cfg(jobs="2")
    assert resolve_threads(c, 119, 4 * 2) == "automatic" and c.value("run.threads") == 14
    assert resolve_threads(c, 119, 1) == "automatic" and c.value("run.threads") == 14  # chosen once
    assert auto_threads(5, 8) == 1 and auto_threads(400, 1) == 16


def test_threads_auto_keyword() -> None:
    from gma_core.cli import _threads_option

    assert _threads_option("auto") == "0" and _threads_option(" AUTO ") == "0"
    assert _threads_option("4") == "4" and _threads_option(None) is None


def test_logical_cpus_are_the_cpus_of_the_process(monkeypatch: pytest.MonkeyPatch) -> None:
    """2.2.1 (c): the CPU affinity (as nproc), not os.cpu_count(); both are recorded."""
    monkeypatch.setattr(capacity.os, "sched_getaffinity", lambda pid: {0}, raising=False)
    host = capacity.host_snapshot()
    assert host.logical_cpus == 1
    assert host.record()["os_cpu_count"] == capacity.os.cpu_count()
    monkeypatch.delattr(capacity.os, "sched_getaffinity", raising=False)
    assert capacity.available_cpus() == (capacity.os.cpu_count() or 1)


def test_kraken2_limit_with_memory_mapping_is_the_parameter() -> None:
    plan = plan_capacity(cfg(jobs="6", threads="16", **{"run.max_threads": "200"}), HOST, K2_SIZES)
    assert plan.stage_limits["kraken2"] == 4  # run.kraken2_max_parallel default
    plan = plan_capacity(cfg(jobs="2", threads="16"), HOST, K2_SIZES)
    assert plan.stage_limits["kraken2"] == 2  # never more than jobs


def test_kraken2_without_memory_mapping_is_limited_by_memory() -> None:
    c = cfg(jobs="6", threads="16", **{"run.max_threads": "200", "kraken2.memory_mapping": "false",
                                       "run.memory_limit_gb": "250"})
    plan = plan_capacity(c, HOST, K2_SIZES)
    assert plan.stage_limits["kraken2"] == 2  # 250 GB // 101 GB
    assert any("limited to 2 by memory" in n for n in plan.notes)
    small = cfg(**{"kraken2.memory_mapping": "false", "run.memory_limit_gb": "50"})
    with pytest.raises(ConfigError, match="needs 101.0 GB per process"):
        plan_capacity(small, HOST, K2_SIZES)
    # with memory mapping the same budget only adds a note
    plan = plan_capacity(cfg(**{"run.memory_limit_gb": "50"}), HOST, K2_SIZES)
    assert plan.stage_limits["kraken2"] == 1 and plan.notes


def test_ani_limit_automatic_and_explicit() -> None:
    """§95 R1: ANI stage concurrency; automatic = jobs limited by memory at 16 GB per stage."""
    plan = plan_capacity(cfg(jobs="6", threads="16", **{"run.max_threads": "200"}), HOST)
    assert plan.stage_limits["ani"] == 6  # 2800 GB: memory does not bind
    c = cfg(jobs="6", threads="16", **{"run.max_threads": "200", "run.memory_limit_gb": "40"})
    plan = plan_capacity(c, HOST)
    assert plan.stage_limits["ani"] == 2 and any("ANI stages limited to 2" in n for n in plan.notes)
    c = cfg(jobs="6", threads="16", **{"run.max_threads": "200", "run.ani_max_parallel": "3"})
    plan = plan_capacity(c, HOST)
    assert plan.stage_limits["ani"] == 3
    plan = plan_capacity(cfg(jobs="2", threads="16", **{"run.ani_max_parallel": "5"}), HOST)
    assert plan.stage_limits["ani"] == 2  # never more than jobs


def test_free_disk_minimum(tmp_path: Path) -> None:
    assert capacity.check_free_disk(tmp_path / "not" / "yet", 0.0) > 0
    with pytest.raises(ConfigError, match="run.min_free_disk_gb"):
        capacity.check_free_disk(tmp_path, 1e9)


def test_stage_limiter_bounds_concurrency() -> None:
    lim = StageLimiter({"kraken2": 2})

    def work() -> None:
        with lim.slot("kraken2"):
            time.sleep(0.05)
        with lim.slot(None):  # unlimited class
            pass

    threads = [threading.Thread(target=work) for _ in range(6)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert lim.peak["kraken2"] == 2


class SlowStage(Stage):
    name = "slow"
    version = "1"
    resource_class = "kraken2"

    def __init__(self) -> None:
        self.lock = threading.Lock()
        self.active = 0
        self.peak = 0

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        return StagePlan(inputs={}, params={}, tools={}, outputs={"out": f"slow/{sample}.txt"})

    def execute(self, exe: StageExecution) -> None:
        with self.lock:
            self.active += 1
            self.peak = max(self.peak, self.active)
        time.sleep(0.05)
        with self.lock:
            self.active -= 1
        exe.write_output("out", exe.sample or "")


def test_runner_applies_stage_limit(tmp_path: Path) -> None:
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text("sample_id\tv1_output_dir\n" + "".join(f"S{i}\t{tmp_path}\n" for i in range(6)))
    ctx = RunContext(outdir=tmp_path / "out", assay="WGS", config=cfg(), resume=False,
                     sheet=read_sample_sheet(sheet, "interpret"), engine_tools={"gma-core": "t"},
                     limiter=StageLimiter({"kraken2": 1}))
    stage = SlowStage()
    results = run_pipeline(ctx, [stage], [], jobs=6)
    assert all(r.status == "executed" for r in results)
    assert stage.peak == 1


def test_kraken2_argv_matches_v1_options() -> None:
    argv = kraken2_argv(Path("/db"), 16, Path("r1"), Path("r2"), Path("k.kreport"), Path("k.kraken"),
                        memory_mapping=False)
    assert argv == ["kraken2", "--db", "/db", "--paired", "--threads", "16",
                    "--minimum-base-quality", "1", "--minimum-hit-groups", "3",
                    "--report-minimizer-data", "--report", "k.kreport", "--output", "k.kraken",
                    "--use-names", "r1", "r2"]
    on = kraken2_argv(Path("/db"), 16, Path("r1"), Path("r2"), Path("k.kreport"), Path("k.kraken"),
                      memory_mapping=True)
    assert [x for x in on if x != "--memory-mapping"] == argv and on.count("--memory-mapping") == 1
    assert bracken_argv(Path("/db"), Path("k.kreport"), Path("o"), "S1", 10) == [
        "bracken", "-d", "/db", "-i", "k.kreport", "-o", "o", "-r", "100", "-l", "S1", "-t", "10"]
    with pytest.raises(ValueError):
        bracken_argv(Path("/db"), Path("k"), Path("o"), "G", 0)


def test_kraken2_pins_list_both_databases() -> None:
    pins = load_pins()
    assert set(pins.kraken2_db) == {"K2_DB_standard_251015", "species_v1"}
    assert set(pins.kraken2_db) == set(pins.taxonomy)
    for name, pin in pins.kraken2_db.items():
        files = {f.name: f for f in pin.files}
        tax = pins.taxonomy[name]
        assert files["taxo.k2d"].sha256 == tax.taxo_k2d_sha256
        assert files["opts.k2d"].sha256 == tax.opts_k2d_sha256
        assert files["hash.k2d"].sha256 == tax.hash_k2d_sha256
    assert len(pins.kraken2_db["K2_DB_standard_251015"].files) == 17
    assert len(pins.kraken2_db["species_v1"].files) == 16


def _fake_db(root: Path) -> KrakenDbPin:
    folder = root / "kraken2" / "db"
    folder.mkdir(parents=True)
    files = []
    for name, data in (("hash.k2d", b"H" * 100), ("taxo.k2d", b"T"), ("opts.k2d", b"O")):
        (folder / name).write_bytes(data)
        files.append(KrakenFilePin(name, hashlib.sha256(data).hexdigest(), len(data)))
    return KrakenDbPin("db", "kraken2/db", tuple(files))


def test_verify_kraken2_db(tmp_path: Path) -> None:
    pin = _fake_db(tmp_path)
    db = verify_kraken2_db(tmp_path, pin)
    assert db.hashed == ("hash.k2d", "taxo.k2d", "opts.k2d") and db.size_only == ()
    db = verify_kraken2_db(tmp_path, pin, hash_limit_bytes=10)
    assert db.size_only == ("hash.k2d",)
    (tmp_path / "kraken2/db/taxo.k2d").write_bytes(b"X")  # same size, other content
    with pytest.raises(ResourceError, match="taxo.k2d SHA-256"):
        verify_kraken2_db(tmp_path, pin)
    (tmp_path / "kraken2/db/taxo.k2d").write_bytes(b"T")
    (tmp_path / "kraken2/db/opts.k2d").write_bytes(b"OO")
    with pytest.raises(ResourceError, match="opts.k2d has 2 bytes"):
        verify_kraken2_db(tmp_path, pin, hash_limit_bytes=10)
    (tmp_path / "kraken2/db/extra.txt").write_text("x")
    with pytest.raises(ResourceError, match="not pinned"):
        verify_kraken2_db(tmp_path, pin)


def test_pinned_copies_verify(resources_dir: Path) -> None:
    if not (resources_dir / "kraken2").is_dir():
        pytest.skip("no Kraken2 database copies under the resource root")
    db = kraken2_db_for(resources_dir, "species_v1")
    assert len(db.hashed) == 16
    big = kraken2_db_for(resources_dir, "K2_DB_standard_251015")
    assert big.size_only == ("hash.k2d",) and len(big.hashed) == 16


def test_amp_design_files_are_pinned() -> None:
    from gma_core.resources import design_file

    pytest.importorskip("gmaamp")
    primers, inserts = design_file("amp_primers"), design_file("amp_inserts")
    assert primers.name == "amp_primers.bed" and inserts.name == "amp_inserts.bed"
    rows = [ln.split("\t") for ln in inserts.read_text().splitlines()]
    assert len(rows) == 494 and {r[4] for r in rows} == {"Pool1", "Pool2"}


class EnvStage(Stage):
    name = "env"
    version = "1"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        return StagePlan(inputs={}, params={}, tools={}, outputs={"out": f"env/{sample}.txt"})

    def execute(self, exe: StageExecution) -> None:
        exe.run_tool(["sh", "-c", "echo $OMP_NUM_THREADS $JAVA_TOOL_OPTIONS"], log_name="env",
                     stdout_output="out")


def test_tools_get_thread_bound_environment(tmp_path: Path) -> None:
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text(f"sample_id\tv1_output_dir\nS1\t{tmp_path}\n")
    ctx = RunContext(outdir=tmp_path / "out", assay="WGS", config=cfg(threads="3"), resume=False,
                     sheet=read_sample_sheet(sheet, "interpret"), engine_tools={"gma-core": "t"})
    run_pipeline(ctx, [EnvStage()], [], jobs=1)
    assert ctx.path("env/S1.txt").read_text() == "3 -XX:ActiveProcessorCount=3\n"
