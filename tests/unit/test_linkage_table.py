"""v2.0.1 evidence-layer linkage in one pass (judge.phase.linkage_table, batch.evidence.linkage_rows) against
the v2.0.0 per-pair loop (judge.phase.linkage for every ordered pair at most 2,000 bp apart). Plan
docs/plans/V2_0_1_EVIDENCE_LINKAGE_PERF_PLAN_v1.md section 3 A, with the three cases of the development review
(mates covering one site each, a covered but unclassified second site, pairs across gene
regions) and random cases with complex alleles and several fetch groups. Synthetic reads and BAMs only."""

from __future__ import annotations

import random

import pytest

from gma_core.batch.evidence import LINK_COLS, _num, _tsv, linkage_rows
from gma_core.judge.phase import CHROM, Linkage, Var, linkage, linkage_table

D = 2000
BASES = "ACGT"


class Read:
    """The pysam.AlignedSegment attributes judge.phase reads."""

    def __init__(self, name: str, start: int, cigar: list[tuple[int, int]] | None, seq: str, flag: int = 0):
        self.query_name, self.reference_start, self.cigartuples = name, start - 1, cigar
        self.query_sequence, self.flag = seq, flag

    @property
    def rlen(self) -> int:
        return sum(n for op, n in self.cigartuples or [] if op in (0, 2, 3, 7, 8))

    @property
    def reference_end(self) -> int | None:  # pysam: None without CIGAR or when unmapped; htslib endpos
        if self.flag & 0x4 or not self.cigartuples:
            return None
        return self.reference_start + max(self.rlen, 1)


class Bam:
    """fetch() as htslib: reads overlapping [start, stop), by start position; counts the fetches."""

    def __init__(self, reads: list[Read]):
        self.reads = sorted(reads, key=lambda r: r.reference_start)
        self.fetches = 0

    def fetch(self, chrom: str, start: int, stop: int):
        assert chrom == CHROM
        self.fetches += 1
        for r in self.reads:
            end = r.reference_start + max(r.rlen, 1)
            if r.reference_start < stop and end > start:
                yield r


def per_pair(bam, alleles, d=D):
    """The v2.0.0 loop of EvidenceExtractStage.execute (engine 3c76d72)."""
    out = []
    for i, a in enumerate(alleles):
        for b in alleles[i + 1:]:
            if b[0] - a[0] > d:
                break
            for x, y in ((a, b), (b, a)):
                out.append((x, y, linkage(bam, Var(*x), Var(*y))))
    return out


def per_pair_rows(bam, alleles, d=D):
    return [[str(x[0]), x[1], x[2], str(y[0]), y[1], y[2], *(_num(getattr(lk, c)) for c in LINK_COLS[6:])]
            for x, y, lk in per_pair(bam, alleles, d)]


def same(reads, alleles, d=D, gap=1000):
    alleles = sorted(set(alleles))
    old = per_pair(Bam(reads), alleles, d)
    new = linkage_table(Bam(reads), alleles, d, gap=gap)
    assert new == old
    return {(x, y): lk for x, y, lk in new}


def M(n):
    return (0, n)


G = {p: BASES[(p * 7 + p // 3) % 4] for p in range(1, 12001)}  # fixed synthetic reference


def ref(p, n=1):
    return "".join(G[p + i] for i in range(n))


def snv(p):
    r = ref(p)
    return (p, r, BASES[(BASES.index(r) + 1) % 4])


def read_with(name, start, length, subs=None, flag=0, cigar=None, seq=None):
    """A matching read of `length` reference bases from `start` with base substitutions {pos: base}."""
    subs = subs or {}
    if seq is None:
        seq = "".join(subs.get(start + i, G[start + i]) for i in range(length))
    return Read(name, start, cigar or [M(length)], seq, flag)


# ---------------------------------------------------------------- plan 3 A cases


def test_mates_same_site_and_mixed_classes():
    a, b = snv(1000), snv(1050)
    reads = [
        read_with("f1", 950, 120, {a[0]: a[2], b[0]: b[2]}),
        read_with("f1", 990, 100, {a[0]: a[2]}),          # mate: alt at a, ref at b
        read_with("f2", 960, 120, {a[0]: a[2]}),
        read_with("f2", 995, 60, {}),                    # mate ref at a: {"alt", "ref"} at a
        read_with("f3", 970, 100, {}),
    ]
    lk = same(reads, [a, b])
    assert lk[(a, b)] == Linkage(spanning=2, lof_absent=2, alt_fragments_1=1, vaf_1=0.3333, vaf_2=0.0)


def test_read_through_three_or_more_alleles():
    al = [snv(2000), snv(2010), snv(2020), snv(2030)]
    reads = []
    for i in range(8):
        x, y = al[i % 4], al[(i + 1) % 4]
        reads.append(read_with(f"r{i}", 1990, 60, {x[0]: x[2], y[0]: y[2]}))
    lk = same(reads, al)
    assert lk[(al[0], al[1])].spanning == 4


def test_deletion_insertion_and_mnv():
    p = 3000
    dele = (p, ref(p, 3), ref(p))               # 2-base deletion after the anchor
    ins = (p + 40, ref(p + 40), ref(p + 40) + "GA")
    mnv = (p + 80, ref(p + 80, 2), "".join(BASES[(BASES.index(c) + 2) % 4] for c in ref(p + 80, 2)))
    reads = []
    # deletion alt: M up to the anchor, D 2
    seq = ref(2950, p - 2950 + 1) + ref(p + 3, 60)
    reads.append(Read("d1", 2950, [M(p - 2950 + 1), (2, 2), M(60)], seq))
    # insertion alt and mnv alt in one read
    seq = ref(3010, p + 40 - 3010 + 1) + "GA" + ref(p + 41, 39) + mnv[2] + ref(p + 82, 20)
    reads.append(Read("i1", 3010, [M(p + 40 - 3010 + 1), (1, 2), M(39 + 2 + 20)], seq))
    # read ending exactly at the insertion anchor (the next base is needed to cover an indel)
    reads.append(read_with("e1", 3000, p + 40 - 3000 + 1))
    reads.append(read_with("e2", 3000, p + 40 - 3000 + 2))
    reads.append(read_with("r1", 2990, 120))
    same(reads, [dele, ins, mnv])


def test_dropped_flags_soft_clip_and_skip():
    a, b = snv(4000), snv(4100)
    reads = [read_with(f"x{f}", 3950, 200, {a[0]: a[2], b[0]: b[2]}, flag=f)
             for f in (0x4, 0x100, 0x200, 0x400, 0x800)]
    reads.append(read_with("ok", 3950, 200, {a[0]: a[2], b[0]: b[2]}, flag=0x1 | 0x2 | 0x40))
    seq = "TTTTT" + ref(3990, 20) + ref(4090, 30)
    seq = seq[:5 + 10] + a[2] + seq[5 + 11:]
    reads.append(Read("sk", 3990, [(4, 5), M(20), (3, 80), M(30)], seq))  # S, M, N (skip), M
    lk = same(reads, [a, b])
    assert lk[(a, b)].spanning == 2 and lk[(a, b)].lof_absent == 1  # 'ok' (b alt) and 'sk' (b ref after N)


def test_region_start_and_end():
    a, b = snv(5), snv(30)
    c, d = snv(11950), snv(11990)
    reads = [read_with("s", 1, 60, {a[0]: a[2], b[0]: b[2]}), read_with("t", 11900, 100, {c[0]: c[2]})]
    same(reads, [a, b, c, d])


def test_several_alts_at_one_position():
    p = 6000
    alts = [(p, ref(p), x) for x in BASES if x != ref(p)]
    reads = [read_with(f"r{i}", 5950, 100, {p: alts[i % 3][2]}) for i in range(9)]
    lk = same(reads, alts)
    assert (alts[0], alts[1]) in lk and lk[(alts[0], alts[1])].lof_absent == 3


def test_pairs_at_the_2000_bp_boundary():
    a, b, c = snv(7000), snv(9000), snv(9001)
    reads = [Read("long", 6990, [M(2020)], "".join(
        {7000: a[2], 9000: b[2], 9001: c[2]}.get(6990 + i, G[6990 + i]) for i in range(2020)))]
    lk = same(reads, [a, b, c])
    assert lk[(a, b)].spanning == 1 and (a, c) not in lk


def test_pairs_further_apart_than_a_read():
    a, b = snv(8000), snv(8500)
    reads = [read_with("a", 7950, 100, {a[0]: a[2]}), read_with("b", 8450, 100, {b[0]: b[2]})]
    lk = same(reads, [a, b])
    assert lk[(a, b)].spanning == 0 and lk[(a, b)].lof_absent == 0 and lk[(a, b)].vaf_1 == 1.0


# ---------------------------------------------------------------- terminal 1 review (97da5d1) cases


def test_mates_covering_one_site_each_do_not_span():
    a, b = snv(1000), snv(1300)
    reads = [read_with("f", 950, 100, {a[0]: a[2]}), read_with("f", 1250, 100, {b[0]: b[2]})]
    lk = same(reads, [a, b])
    assert lk[(a, b)].spanning == 0 and lk[(a, b)].lof_absent == 0


def test_covered_but_unclassified_second_site_counts_as_lof_absent():
    a = snv(2000)
    cx = (2030, ref(2030, 2), BASES[(BASES.index(ref(2030)) + 1) % 4] + "AC")  # complex: never classified
    dele = (2060, ref(2060, 3), ref(2060))
    reads = [read_with("r1", 1990, 100, {a[0]: a[2]})]
    # a read with a deletion inside the deletion allele's span but not the allele itself: classify None
    seq = ref(1990, 72) + ref(2063, 30)
    seq = seq[:10] + a[2] + seq[11:]
    reads.append(Read("r2", 1990, [M(72), (2, 1), M(30)], seq))
    lk = same(reads, [a, cx, dele])
    assert lk[(a, cx)].spanning == 2 and lk[(a, cx)].lof_absent == 2
    assert lk[(a, dele)].lof_absent == 2


def test_pairs_across_gene_regions_and_fetch_groups():
    a, b = snv(3000), snv(4500)          # 1,500 bp apart: separate fetch groups with a small gap
    long = Read("L", 2990, [M(1600)], "".join({3000: a[2], 4500: b[2]}.get(2990 + i, G[2990 + i])
                                              for i in range(1600)))
    reads = [long, read_with("s", 4450, 100, {b[0]: b[2]})]
    for gap in (10, 1000, 5000):
        lk = same(reads, [a, b], gap=gap)
        assert lk[(a, b)].spanning == 1 and lk[(b, a)].spanning == 1


def test_one_fetch_per_group():
    al = [snv(1000), snv(1100), snv(5000), snv(9000)]
    bam = Bam([read_with("r", 990, 150)])
    linkage_table(bam, al, D, gap=1000)
    assert bam.fetches == 3


def test_unsorted_alleles_refused():
    with pytest.raises(ValueError):
        linkage_table(Bam([]), [snv(20), snv(10)], D)


# ---------------------------------------------------------------- random comparison (fixed seed)


def random_alleles(rng, lo, hi, n):
    out = set()
    while len(out) < n:
        p = rng.randint(lo, hi)
        kind = rng.random()
        if kind < 0.45:
            if rng.random() < 0.5:
                out.add(snv(p))
            else:
                out.add((p, ref(p), rng.choice([x for x in BASES if x != ref(p)])))
        elif kind < 0.6:
            k = rng.randint(2, 3)
            out.add((p, ref(p, k), "".join(rng.choice([x for x in BASES if x != c]) for c in ref(p, k))))
        elif kind < 0.75:
            k = rng.randint(1, 4)
            out.add((p, ref(p, k + 1), ref(p)))
        elif kind < 0.9:
            out.add((p, ref(p), ref(p) + "".join(rng.choice(BASES) for _ in range(rng.randint(1, 3)))))
        else:  # complex, prefix mismatch (never classified)
            first = rng.choice([x for x in BASES if x != ref(p)])
            out.add((p, ref(p, 2), first + "".join(rng.choice(BASES) for _ in range(rng.randint(0, 3)))))
    return sorted(out)


def haplotype_read(rng, name, start, length, carried, flag=0):
    """Read from `start` over about `length` reference bases carrying the alleles in `carried`
    (non-overlapping), with random mismatches, small deletions, an optional skip and soft clips."""
    ops: list[list[int]] = []
    seq: list[str] = []

    def add(op, n, s=""):
        if ops and ops[-1][0] == op:
            ops[-1][1] += n
        else:
            ops.append([op, n])
        seq.append(s)

    if rng.random() < 0.15:
        clip = rng.randint(1, 5)
        add(4, clip, "".join(rng.choice(BASES) for _ in range(clip)))
    by_pos = {a[0]: a for a in carried}
    p, end = start, start + length
    while p < end:
        a = by_pos.get(p)
        if a is not None:
            r, x = a[1], a[2]
            if len(r) == len(x):
                add(0, len(r), x)
            elif len(r) > len(x) and r.startswith(x):
                add(0, len(x), x)
                add(2, len(r) - len(x))
            elif len(x) > len(r) and x.startswith(r):
                add(0, len(r), r)
                add(1, len(x) - len(r), x[len(r):])
            else:
                add(0, len(r), x[:len(r)].ljust(len(r), "A"))
                if len(x) > len(r):
                    add(1, len(x) - len(r), x[len(r):])
            p += len(r)
            continue
        u = rng.random()
        if u < 0.004 and p + 3 < end:
            add(2, 1)
            p += 1
        elif u < 0.006 and p + 30 < end:
            k = rng.randint(5, 25)
            add(3, k)
            p += k
        else:
            add(0, 1, G[p] if rng.random() > 0.01 else rng.choice(BASES))
            p += 1
    if rng.random() < 0.15:
        clip = rng.randint(1, 5)
        add(4, clip, "".join(rng.choice(BASES) for _ in range(clip)))
    cig = [(op, n) for op, n in ops]
    return Read(name, start, cig, "".join(seq), flag)


def random_case(rng):
    groups = rng.randint(1, 3)
    centres = sorted(rng.sample(range(800, 11000, 400), groups))
    alleles = []
    for c in centres:
        alleles += random_alleles(rng, c - 120, c + 120, rng.randint(1, 5))
    alleles = sorted(set(alleles))
    reads = []
    for i in range(rng.randint(5, 24)):
        c = rng.choice(centres)
        start = max(1, c - rng.randint(0, 260))
        length = rng.randint(40, 300) if rng.random() > 0.05 else rng.randint(400, 900)
        carried, last = [], 0
        for a in alleles:
            if a[0] > last + 1 and start <= a[0] < start + length and rng.random() < 0.5:
                carried.append(a)
                last = a[0] + len(a[1])
        flag = rng.choice([0, 0, 0, 0, 0x1 | 0x40, 0x1 | 0x80, 0x400, 0x100, 0x800, 0x200, 0x4])
        name = f"q{i // 2 if rng.random() < 0.6 else i + 100}"
        reads.append(haplotype_read(rng, name, start, length, carried, flag))
    d = rng.choice([D, D, 300, 50, 0])
    gap = rng.choice([1000, 1000, 100, 1])
    return reads, alleles, d, gap


def test_random_cases_equal_per_pair_loop():
    rng = random.Random(20261128)
    pairs = 0
    for _ in range(700):
        reads, alleles, d, gap = random_case(rng)
        old = per_pair(Bam(reads), alleles, d)
        new = linkage_table(Bam(reads), alleles, d, gap=gap)
        assert new == old
        pairs += len(old)
    assert pairs > 5000


# ---------------------------------------------------------------- real BAM: <s>.linkage.tsv bytes


def write_bam(path, reads):
    pysam = pytest.importorskip("pysam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": CHROM, "LN": 4411532}]}
    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for r in reads:
            a = pysam.AlignedSegment()
            a.query_name, a.flag, a.reference_id = r.query_name, r.flag, 0
            a.reference_start, a.mapping_quality = r.reference_start, 60
            a.query_sequence = r.query_sequence
            a.cigartuples = r.cigartuples
            a.query_qualities = pysam.qualitystring_to_array("I" * len(r.query_sequence))
            out.write(a)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    return pysam.AlignmentFile(str(path))


def test_real_bam_linkage_tsv_bytes(tmp_path):
    rng = random.Random(7)
    for k in range(25):
        reads, alleles, _, _ = random_case(rng)
        reads = [r for r in reads if r.query_sequence and r.cigartuples and
                 len(r.query_sequence) == sum(n for op, n in r.cigartuples if op in (0, 1, 4, 7, 8))]
        with write_bam(tmp_path / f"c{k}.bam", reads) as bam:
            old = _tsv(LINK_COLS, per_pair_rows(bam, alleles))
            new = _tsv(LINK_COLS, linkage_rows(bam, alleles, D))
        assert new.encode() == old.encode()
