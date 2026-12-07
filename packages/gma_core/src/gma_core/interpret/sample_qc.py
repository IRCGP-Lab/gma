"""Sample-level depth QC (DECISIONS §85).

Depth of a position = INFO/DP of its non-indel record of bcftools mpileup -B -d N -L N with the
default read filters (the v1 variant-calling pileup; the F13 depth definition); positions without
a record count 0. Over a set of positions: median depth and the share of positions with depth >= 20.
WGS (every position of the reference): WHO catalogue v3 Annex A sample criterion, PASS when the
median is >= qc.who_min_median_depth (15) and the share is >= qc.who_min_fraction_ge20x (0.95);
FAIL adds the sample Note 'Sample depth below WHO QC (median <x>x, <y>% of genome ≥20x)'. Flag
only: drug calls are unchanged and the v1 QC columns stay. Hyb and Amp: the same two numbers over
the panel target (reference only; no criterion).
Amp, v2.1 E2 (PI 11-29 c): per amplicon insert (pinned amp_inserts.bed, every insert on its own), the median
depth of its positions -> 5_QC/<s>.amplicon_depth.tsv; with qc.amp_amplicon_min_median_depth > 0 the share of
amplicons whose median reaches it (amplicon_pass_rate, %) is a depth QC field; the summary turns QC_Status to
FAIL when it is below qc.amp_min_amplicon_pass_rate (> 0). Both 0 (default) = v2.0 QC.
"""

from __future__ import annotations

import bisect
from collections import Counter
from pathlib import Path

from ..errors import InputError
from .assessability import CHROM

GE = 20
WHO_NOTE = "Sample depth below WHO QC (median {median}x, {rate}% of genome ≥20x)"  # §88(draft): no "; "


def bed_intervals(path: Path) -> list[tuple[int, int]]:
    """BED (0-based, half-open) -> merged 1-based closed intervals; zero-length rows are skipped."""
    iv = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        f = line.split("\t")
        if f[0] != CHROM:
            raise InputError(f"{path}: unexpected chromosome {f[0]}")
        a, b = int(f[1]) + 1, int(f[2])
        if b >= a:
            iv.append((a, b))
    out: list[list[int]] = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [(a, b) for a, b in out]


def regions_text(intervals: list[tuple[int, int]]) -> str:
    return "".join(f"{CHROM}\t{a}\t{b}\n" for a, b in intervals)


def reference_length(fai: Path) -> int:
    for line in fai.read_text(encoding="utf-8").splitlines():
        f = line.split("\t")
        if f[0] == CHROM:
            return int(f[1])
    raise InputError(f"{fai}: no {CHROM}")


def mpileup_argv(max_depth: int, reference: Path, regions: Path | None, bcf: Path, bam: Path) -> list:
    n = str(max_depth)
    reg = ["-R", regions] if regions is not None else []
    return ["bcftools", "mpileup", "-B", "-d", n, "-L", n, "-f", reference, *reg, "-Ob", "-o", bcf, bam]


def histogram(query: Path, intervals: list[tuple[int, int]]) -> Counter:
    """Depth -> number of positions of the intervals (streamed bcftools query output)."""
    seen = position_depths(query, intervals)
    hist = Counter(seen.values())
    total = sum(b - a + 1 for a, b in intervals)
    hist[0] += total - len(seen)
    return hist


def position_depths(query: Path, intervals: list[tuple[int, int]]) -> dict[int, int]:
    """Position -> depth of the non-indel records inside the intervals (positions without one absent)."""
    starts = [a for a, _ in intervals]

    def inside(p: int) -> bool:
        i = bisect.bisect_right(starts, p) - 1
        return i >= 0 and p <= intervals[i][1]

    seen: dict[int, int] = {}
    with query.open(encoding="utf-8") as h:
        for lineno, line in enumerate(h, start=1):
            cells = line.rstrip("\n").split("\t")
            if len(cells) != 4 or cells[0] != CHROM or not cells[1].isdigit() or not cells[2].isdigit():
                raise InputError(f"unexpected bcftools query line: {query}:{lineno}")
            if cells[3] == "1":
                continue
            p = int(cells[1])
            if p not in seen and inside(p):
                seen[p] = int(cells[2])
    return seen


def named_inserts(path: Path) -> list[tuple[int, int, str]]:
    """BED rows (1-based closed, name) without merging."""
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        f = line.split("\t")
        if len(f) >= 4 and f[0] == CHROM and int(f[2]) > int(f[1]):
            out.append((int(f[1]) + 1, int(f[2]), f[3]))
    return out


def amplicon_depths(depths: dict[int, int], inserts: list[tuple[int, int, str]], min_median: int
                    ) -> tuple[str, dict[str, str]]:
    """v2.1 E2: amplicon_depth.tsv text and the depth QC fields of the amplicons."""
    rows, ok = ["amplicon\tstart\tend\tmedian_depth"], 0
    for a, b, name in inserts:
        hist = Counter(depths.get(q, 0) for q in range(a, b + 1))
        med = median_of(hist)
        ok += med >= min_median
        rows.append(f"{name}\t{a}\t{b}\t{fmt_median(med)}")
    rate = f"{100 * ok / len(inserts):.2f}" if inserts and min_median > 0 else "-"
    fields = {"amplicons": str(len(inserts)), "amplicon_min_median_depth": str(min_median),
              "amplicons_at_or_above": str(ok) if min_median > 0 else "-", "amplicon_pass_rate": rate}
    return "\n".join(rows) + "\n", fields


def median_of(hist: Counter) -> float:
    n = sum(hist.values())
    if n == 0:
        return 0.0
    lo, hi = (n - 1) // 2, n // 2
    acc, vlo, vhi = 0, None, None
    for d in sorted(hist):
        acc += hist[d]
        if vlo is None and acc > lo:
            vlo = d
        if acc > hi:
            vhi = d
            break
    return (vlo + vhi) / 2


def fmt_median(m: float) -> str:
    return str(int(m)) if m == int(m) else f"{m:.1f}"


def summarize(hist: Counter, scope: str, who: bool, min_median: float, min_fraction: float) -> dict[str, str]:
    n = sum(hist.values())
    ge = sum(c for d, c in hist.items() if d >= GE)
    med = median_of(hist)
    rate = f"{100 * ge / n:.2f}" if n else "0.00"
    out = {"scope": scope, "positions": str(n), "median_depth": fmt_median(med), "ge20x_positions": str(ge),
           "ge20x_rate": rate, "who_depth_qc": "N/A", "note": "-"}
    if who:
        ok = med >= min_median and n > 0 and ge / n >= min_fraction
        out["who_depth_qc"] = "PASS" if ok else "FAIL"
        if not ok:
            out["note"] = WHO_NOTE.format(median=fmt_median(med), rate=rate)
    return out
