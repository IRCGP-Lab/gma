"""Resource check of a run.

Thread cap: run.jobs x run.threads must not exceed the cap. The cap is run.max_threads
when set (> 0); otherwise, at start,

    min(floor(0.7 x logical CPUs), floor(logical CPUs - load - 0.2 x logical CPUs)), at least 1,

with load = the 1-minute load average (0 when the system does not give it) and logical CPUs = the CPUs this
process may run on (its CPU affinity, as nproc; os.cpu_count() when the affinity is not available).

Threads per sample: run.threads 0 (the default) means automatic: min(16, cap // (chunks x jobs)), at least 1,
chosen at start and written to the run manifest. A value given by the user (--threads, --set, a configuration
file) is used as given and refused only when jobs x threads exceeds the cap.

Stage concurrency: a stage with a resource class (Stage.resource_class, e.g. "kraken2")
runs in at most N samples at a time (StageLimiter). For Kraken2, N is
run.kraken2_max_parallel, further limited by memory: without memory mapping each process
holds the database index (hash.k2d + taxo.k2d + opts.k2d, sizes from the pins); with
memory mapping (kraken2.memory_mapping, default true) the pages are shared through the
page cache and the index counts once. The memory budget is run.memory_limit_gb when set
(> 0), otherwise the available memory at start (MemAvailable).

Free disk: the output file system needs at least run.min_free_disk_gb free at start.

Host values (CPUs, load, memory) change between runs; the plan is written to the run
manifest, not to the resolved configuration.
"""

from __future__ import annotations

import math
import os
import shutil
import threading
from collections.abc import Iterator, Mapping
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .config import ResolvedConfig
from .errors import ConfigError

GB = 1_000_000_000
KRAKEN2 = "kraken2"
ANI = "ani"
ANI_MEMORY_BYTES = 16 * GB  # per ANI stage for the automatic limit (§95 R1: development maximum 12.3 GB)
KRAKEN2_INDEX_FILES = ("hash.k2d", "taxo.k2d", "opts.k2d")


AUTO_THREADS_MAX = 16  # the largest automatic threads per sample (the v1 baseline --threads 16)
THREADS_AUTOMATIC = "automatic"  # source of run.threads when the engine chose it


@dataclass(frozen=True)
class Host:
    logical_cpus: int
    load1: float
    mem_available_bytes: int | None
    os_cpu_count: int | None = None  # all CPUs of the machine, for the record

    def record(self) -> dict[str, Any]:
        return {"logical_cpus": self.logical_cpus, "os_cpu_count": self.os_cpu_count,
                "load1": round(self.load1, 2), "mem_available_bytes": self.mem_available_bytes}


def _mem_available() -> int | None:
    try:
        with open("/proc/meminfo", encoding="ascii") as handle:
            for line in handle:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) * 1024
    except (OSError, ValueError, IndexError):
        return None
    return None


def available_cpus() -> int:
    """CPUs this process may run on (CPU affinity, as nproc); os.cpu_count() without affinity support."""
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):
        return os.cpu_count() or 1


def host_snapshot() -> Host:
    try:
        load = os.getloadavg()[0]
    except OSError:
        load = 0.0
    return Host(logical_cpus=available_cpus(), load1=load, mem_available_bytes=_mem_available(),
                os_cpu_count=os.cpu_count())


def formula_thread_cap(logical_cpus: int, load: float) -> int:
    """min(70% of logical CPUs, logical CPUs - load - 20% of logical CPUs), at least 1."""
    cap = min(math.floor(0.7 * logical_cpus), math.floor(logical_cpus - load - 0.2 * logical_cpus))
    return max(1, cap)


def auto_threads(cap: int, slots: int) -> int:
    """Automatic threads per sample: min(16, cap // slots), at least 1 (slots = chunks x jobs)."""
    return max(1, min(AUTO_THREADS_MAX, cap // max(1, slots)))


def thread_cap(config: ResolvedConfig, host: Host) -> tuple[int, str]:
    """The thread cap of a run and its source (run.max_threads or the formula)."""
    explicit = int(config.value("run.max_threads"))
    if explicit > 0:
        return explicit, "run.max_threads"
    return formula_thread_cap(host.logical_cpus, host.load1), "formula"


def resolve_threads(config: ResolvedConfig, cap: int, slots: int) -> str:
    """Set run.threads when it is automatic (0); returns "automatic" or "user".

    The chosen value replaces 0 in the resolved configuration with source "automatic", so every stage
    reads the number; the parameter still counts as default (ResolvedParam.is_non_default)."""
    p = config.params["run.threads"]
    if p.source == THREADS_AUTOMATIC:
        return "automatic"
    if int(p.value) != 0:
        return "user"
    p.value = auto_threads(cap, slots)
    p.source = THREADS_AUTOMATIC
    return "automatic"


@dataclass
class CapacityPlan:
    jobs: int
    threads: int
    thread_cap: int
    cap_source: str  # run.max_threads | formula
    host: Host
    stage_limits: dict[str, int] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)
    threads_source: str = "user"  # automatic | user

    def record(self) -> dict[str, Any]:
        return {"jobs": self.jobs, "threads_per_sample": self.threads, "threads_source": self.threads_source,
                "threads_total": self.jobs * self.threads, "thread_cap": self.thread_cap,
                "thread_cap_source": self.cap_source, "host": self.host.record(),
                "stage_limits": dict(sorted(self.stage_limits.items())), "notes": list(self.notes)}


def kraken2_index_bytes(file_sizes: Mapping[str, int]) -> int:
    """Memory a Kraken2 process maps or loads: the index files of the database."""
    return sum(file_sizes.get(name, 0) for name in KRAKEN2_INDEX_FILES)


def plan_capacity(config: ResolvedConfig, host: Host,
                  kraken2_db_sizes: Mapping[str, int] | None = None) -> CapacityPlan:
    """Check jobs x threads against the cap and derive stage limits. Raises ConfigError."""
    jobs = int(config.value("run.jobs"))
    cap, source = thread_cap(config, host)
    threads_source = resolve_threads(config, cap, jobs)
    threads = int(config.value("run.threads"))
    if jobs * threads > cap:
        raise ConfigError(
            f"run.jobs x run.threads = {jobs} x {threads} = {jobs * threads} exceeds the thread "
            f"cap {cap} ({source}; {host.logical_cpus} logical CPUs, load {host.load1:.1f}). "
            "Lower --jobs or --threads, leave --threads out (automatic), or set run.max_threads.")
    plan = CapacityPlan(jobs=jobs, threads=threads, thread_cap=cap, cap_source=source, host=host,
                        threads_source=threads_source)
    limit_gb = float(config.value("run.memory_limit_gb"))
    budget = int(limit_gb * GB) if limit_gb > 0 else host.mem_available_bytes
    k_slots = int(config.value("run.kraken2_max_parallel"))
    if kraken2_db_sizes is not None:
        index = kraken2_index_bytes(kraken2_db_sizes)
        mmap = bool(config.value("kraken2.memory_mapping"))
        if budget is not None and index > 0:
            if mmap:
                if index > budget:
                    plan.notes.append(
                        f"Kraken2 index {index / GB:.1f} GB exceeds the memory budget "
                        f"{budget / GB:.1f} GB; memory mapping reads pages on demand")
            else:
                fit = budget // index
                if fit < 1:
                    raise ConfigError(
                        f"Kraken2 without memory mapping needs {index / GB:.1f} GB per process; "
                        f"memory budget is {budget / GB:.1f} GB (run.memory_limit_gb or "
                        "available memory). Set kraken2.memory_mapping=true or raise the limit.")
                if fit < k_slots:
                    plan.notes.append(f"Kraken2 processes limited to {fit} by memory "
                                      f"({index / GB:.1f} GB each without memory mapping)")
                k_slots = min(k_slots, int(fit))
    plan.stage_limits[KRAKEN2] = max(1, min(k_slots, jobs))
    a_slots = int(config.value("run.ani_max_parallel")) if "run.ani_max_parallel" in config.params else 0
    if a_slots <= 0:  # automatic (§95 R1): jobs, limited by memory at ANI_MEMORY_BYTES per stage
        a_slots = jobs
        if budget is not None and budget // ANI_MEMORY_BYTES < a_slots:
            a_slots = int(max(1, budget // ANI_MEMORY_BYTES))
            plan.notes.append(f"ANI stages limited to {a_slots} by memory "
                              f"({ANI_MEMORY_BYTES / GB:.0f} GB each)")
    plan.stage_limits[ANI] = max(1, min(a_slots, jobs))
    return plan


def check_free_disk(path: Path, min_free_gb: float) -> int:
    """Free bytes on the file system of path (or its nearest existing parent). Raises
    ConfigError below the minimum."""
    probe = Path(path).absolute()
    while not probe.exists() and probe != probe.parent:
        probe = probe.parent
    free = shutil.disk_usage(probe).free
    if min_free_gb > 0 and free < min_free_gb * GB:
        raise ConfigError(f"{probe}: {free / GB:.1f} GB free, run.min_free_disk_gb is "
                          f"{min_free_gb:g} GB")
    return free


class StageLimiter:
    """At most limits[resource_class] concurrent executions per resource class."""

    def __init__(self, limits: Mapping[str, int] | None = None):
        self.limits = dict(limits or {})
        self._sems = {k: threading.BoundedSemaphore(max(1, v)) for k, v in self.limits.items()}
        self._lock = threading.Lock()
        self._active: dict[str, int] = {}
        self.peak: dict[str, int] = {}

    @contextmanager
    def slot(self, resource_class: str | None) -> Iterator[None]:
        sem = self._sems.get(resource_class) if resource_class else None
        if sem is None:
            yield
            return
        with sem:
            with self._lock:
                n = self._active.get(resource_class, 0) + 1
                self._active[resource_class] = n
                self.peak[resource_class] = max(self.peak.get(resource_class, 0), n)
            try:
                yield
            finally:
                with self._lock:
                    self._active[resource_class] -= 1
