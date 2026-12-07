"""Fragment-level linkage of two variants (DECISIONS §75 epistasis; port of the GMA database build
v2db/rules/epistasis.py phase_from_bam with pysam).

Reads: flags 0xF04 dropped (unmapped, secondary, QC fail, duplicate, supplementary). A read
covers a variant when its aligned span passes the whole site (indels: plus the next base) and
is classified 'alt' / 'ref' (other alleles and ambiguous reads: not classified). Mates of one
fragment count once.
  spanning    fragments with a read through both sites carrying the first variant (resistance)
  lof_absent  of these, fragments with such a read that does not carry the second (LoF) allele
  vaf_1/2     alt fragments / classified fragments at each site

linkage(bam, v1, v2) reads the BAM around the two sites for one ordered pair (the judgement path, gmawgs run).
linkage_table(bam, alleles, max_distance) gives linkage() of every ordered pair of a sorted allele list at
most max_distance apart, in the order of the per-pair loop of the evidence layer (v2.0.0), from one pass over
the reads (v2.0.1; docs/plans/V2_0_1_EVIDENCE_LINKAGE_PERF_PLAN_v1.md). The values are the same because
  - only reads covering a site enter linkage() (classify needs covers), and every such read overlaps the
    fetch window of that site, so the window does not change the result;
  - alt_fragments_1, vaf_1 and vaf_2 depend on one site only (per allele, from all reads covering it);
  - spanning and lof_absent come from single reads covering both sites with the first one 'alt': the second
    site is judged by 'covers' (a covered but unclassified second site counts as not alt), per read and not
    per fragment (mates covering one site each do not span), against the whole allele list (pairs may cross
    gene regions);
  - every accumulation is a set, so a read seen twice would not change a value (each read is used once).
"""

from __future__ import annotations

import bisect
from collections import defaultdict
from dataclasses import dataclass

CHROM = "NC_000962.3"
FLAG_DROP = 0x4 | 0x100 | 0x200 | 0x400 | 0x800


@dataclass(frozen=True)
class Var:
    pos: int
    ref: str
    alt: str


@dataclass
class Linkage:
    spanning: int
    lof_absent: int
    alt_fragments_1: int
    vaf_1: float | None
    vaf_2: float | None


def _view(read):
    bases, dels, ins = {}, set(), set()
    rp, qp = read.reference_start + 1, 0
    seq = read.query_sequence or ""
    for op, n in read.cigartuples or []:
        if op in (0, 7, 8):  # M = X
            for i in range(n):
                bases[rp + i] = seq[qp + i]
            rp += n
            qp += n
        elif op == 1:  # I
            ins.add((rp - 1, seq[qp:qp + n]))
            qp += n
        elif op in (2, 3):  # D N
            dels.add((rp, n))
            rp += n
        elif op == 4:  # S
            qp += n
    return bases, dels, ins, (read.reference_start + 1, rp - 1)


def covers(view, v: Var) -> bool:
    s, e = view[3]
    return s <= v.pos and e >= v.pos + len(v.ref) - 1 + (1 if len(v.ref) != len(v.alt) else 0)


def classify(view, v: Var) -> str | None:
    bases, dels, ins, _ = view
    if not covers(view, v):
        return None
    p, ref, alt = v.pos, v.ref, v.alt
    if len(ref) == len(alt):
        obs = "".join(bases.get(p + i, "-") for i in range(len(ref)))
        return "alt" if obs == alt else ("ref" if obs == ref else None)
    if len(ref) > len(alt) and ref.startswith(alt):
        if (p + len(alt), len(ref) - len(alt)) in dels:
            return "alt"
        return "ref" if all(q in bases for q in range(p, p + len(ref))) and not any(
            p <= a <= p + len(ref) for a, _ in dels) else None
    if len(alt) > len(ref) and alt.startswith(ref):
        if (p + len(ref) - 1, alt[len(ref):]) in ins:
            return "alt"
        return "ref" if not any(a == p + len(ref) - 1 for a, _ in ins) and p in bases and \
            p + 1 in bases else None
    return None


def linkage(bam, v1: Var, v2: Var, flank: int = 600) -> Linkage:
    lo = min(v1.pos, v2.pos) - flank
    hi = max(v1.pos + len(v1.ref), v2.pos + len(v2.ref)) + flank
    frag = defaultdict(lambda: {"a": set(), "b": set(), "span": set()})
    for read in bam.fetch(CHROM, max(0, lo - 1), hi):
        if read.flag & FLAG_DROP:
            continue
        view = _view(read)
        c1, c2 = classify(view, v1), classify(view, v2)
        q = read.query_name
        if c1:
            frag[q]["a"].add(c1)
        if c2:
            frag[q]["b"].add(c2)
        if covers(view, v1) and covers(view, v2) and c1 == "alt":
            frag[q]["span"].add(c2 == "alt")
    n_cov1 = sum(bool(f["a"]) for f in frag.values())
    n_alt1 = sum(f["a"] == {"alt"} for f in frag.values())
    n_cov2 = sum(bool(f["b"]) for f in frag.values())
    n_alt2 = sum(f["b"] == {"alt"} for f in frag.values())
    return Linkage(spanning=sum(bool(f["span"]) for f in frag.values()),
                   lof_absent=sum(False in f["span"] for f in frag.values()),
                   alt_fragments_1=n_alt1,
                   vaf_1=round(n_alt1 / n_cov1, 4) if n_cov1 else None,
                   vaf_2=round(n_alt2 / n_cov2, 4) if n_cov2 else None)


def linkage_pairs(n: int, pos: list[int], max_distance: int):
    """Index pairs (x, y) in the order of the v2.0.0 evidence-layer loop: for each allele a (sorted), each
    later allele b at most max_distance after it, (a, b) then (b, a)."""
    for i in range(n):
        for j in range(i + 1, n):
            if pos[j] - pos[i] > max_distance:
                break
            yield i, j
            yield j, i


def _fetch_groups(pos: list[int], gap: int) -> list[tuple[int, int]]:
    """0-based half-open fetch intervals covering every allele position (positions within gap share one)."""
    groups: list[tuple[int, int]] = []
    for p in pos:
        if groups and p - groups[-1][1] <= gap:
            groups[-1] = (groups[-1][0], p)
        else:
            groups.append((p - 1, p))
    return groups


def linkage_table(bam, alleles: list[tuple[int, str, str]], max_distance: int,
                  gap: int = 1000) -> list[tuple[tuple[int, str, str], tuple[int, str, str], Linkage]]:
    """linkage(bam, x, y) for every ordered pair of `alleles` (sorted, distinct (pos, ref, alt)) at most
    max_distance apart, in linkage_pairs order, from one pass over the reads (module docstring)."""
    if list(alleles) != sorted(set(alleles)):
        raise ValueError("linkage_table: alleles must be sorted and distinct")
    vs = [Var(*a) for a in alleles]
    pos = [v.pos for v in vs]
    n = len(vs)
    classes: list[dict | None] = [{} for _ in range(n)]  # per allele: fragment -> classes of covering reads
    n_cov, n_alt = [0] * n, [0] * n
    span_open: dict[int, dict] = defaultdict(dict)  # lower allele index -> (x, y) -> fragment -> {c2 == alt}
    span: dict[tuple[int, int], tuple[int, int]] = {}  # (x, y) -> (spanning, lof_absent)
    done = 0  # alleles before this index are final: no later read can cover them

    def close(upto_pos: int | None) -> None:
        nonlocal done
        while done < n and (upto_pos is None or pos[done] < upto_pos):
            k = done
            sets = classes[k].values()
            n_cov[k] = sum(bool(s) for s in sets)
            n_alt[k] = sum(s == {"alt"} for s in sets)
            classes[k] = None
            for xy, frags in span_open.pop(k, {}).items():
                span[xy] = (sum(bool(s) for s in frags.values()), sum(False in s for s in frags.values()))
            done += 1

    seen_end = -1  # 0-based end of the previous fetch: a read starting before it was already used
    for start0, end0 in _fetch_groups(pos, gap):
        for read in bam.fetch(CHROM, start0, end0):
            if read.reference_start < seen_end or read.flag & FLAG_DROP:
                continue
            s = read.reference_start + 1
            close(s)
            e = read.reference_end
            lo = bisect.bisect_left(pos, s)
            hi = bisect.bisect_right(pos, e) if e is not None else n
            if lo >= hi:
                continue
            view = _view(read)
            cov = [k for k in range(lo, hi) if covers(view, vs[k])]
            if not cov:
                continue
            q = read.query_name
            cls = {k: classify(view, vs[k]) for k in cov}
            for k in cov:
                if cls[k]:
                    classes[k].setdefault(q, set()).add(cls[k])
            for x in cov:
                if cls[x] != "alt":
                    continue
                for y in cov:
                    if y != x and abs(pos[y] - pos[x]) <= max_distance:
                        span_open[min(x, y)].setdefault((x, y), {}).setdefault(q, set()).add(cls[y] == "alt")
        seen_end = end0
    close(None)
    out = []
    for x, y in linkage_pairs(n, pos, max_distance):
        sp, lof = span.get((x, y), (0, 0))
        out.append((alleles[x], alleles[y], Linkage(
            spanning=sp, lof_absent=lof, alt_fragments_1=n_alt[x],
            vaf_1=round(n_alt[x] / n_cov[x], 4) if n_cov[x] else None,
            vaf_2=round(n_alt[y] / n_cov[y], 4) if n_cov[y] else None)))
    return out
