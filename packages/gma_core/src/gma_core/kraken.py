"""Kraken2 and Bracken command lines (v1 options; DECISIONS §41 R4, §82).

The v1 launchers (gmawgs, gmahyb, gmaamp) run, per sample:
    kraken2 --db DB --paired --threads T --minimum-base-quality 1 --minimum-hit-groups 3
            --report-minimizer-data --report <s>.kreport --output <s>.kraken --use-names R1 R2
    bracken -d DB -i <s>.kreport -o <s>.S.braken  -r 100 -l S  -t <threshold>
    bracken -d DB -i <s>.kreport -o <s>.S1.braken -r 100 -l S1 -t <threshold>
(threshold: WGS 0, Hyb 10, Amp 0). v2 adds --memory-mapping when kraken2.memory_mapping is
true (default). Bracken writes <kreport stem>_bracken_<level name>.kreport next to the
input report (species for S, S1 for S1).
"""

from __future__ import annotations

import os
from pathlib import Path

BRACKEN_READ_LENGTH = 100
BRACKEN_LEVELS = ("S", "S1")


def kraken2_argv(db: Path, threads: int, r1: Path, r2: Path, report: Path, output: Path,
                 memory_mapping: bool) -> list[str]:
    argv = ["kraken2", "--db", os.fspath(db), "--paired", "--threads", str(threads),
            "--minimum-base-quality", "1", "--minimum-hit-groups", "3",
            "--report-minimizer-data", "--report", os.fspath(report),
            "--output", os.fspath(output), "--use-names"]
    if memory_mapping:
        argv.insert(4, "--memory-mapping")
    return argv + [os.fspath(r1), os.fspath(r2)]


def bracken_argv(db: Path, kreport: Path, out: Path, level: str, threshold: int) -> list[str]:
    if level not in BRACKEN_LEVELS:
        raise ValueError(f"Bracken level {level!r} is not one of {BRACKEN_LEVELS}")
    return ["bracken", "-d", os.fspath(db), "-i", os.fspath(kreport), "-o", os.fspath(out),
            "-r", str(BRACKEN_READ_LENGTH), "-l", level, "-t", str(threshold)]
