"""Breakpoints of a large deletion from split and soft-clipped reads (v2.2 registration 3.2).

A definite partial deletion of a WHO LoF gene (judge.largedel) is a low-depth region a..b: a run of the depth
table, not breakpoints. Its junction is looked for in the reads near both ends of the region, within
W = large_deletion.breakpoint_window of a - 1 (the last base kept on the left) and of b + 1 (the first base
kept on the right):
  split read      a primary alignment whose SA tag names an alignment on the same strand: one part ending
                  near a - 1, the other starting near b + 1. Read bases between the two parts are inserted
                  at the junction (a complex deletion); bases in both parts are microhomology
  CIGAR deletion  a deletion of at least MIN_CIGAR_DELETION bases inside one alignment (with the bases of an
                  adjacent insertion), both ends within the windows
  soft clip       an alignment ending near a - 1 with at least MIN_SOFT_CLIP clipped bases whose first
                  CLIP_PROBE bases occur exactly once in the reference within W of b + 1 (or the mirror case:
                  an alignment starting near b + 1 whose clipped bases end once within W of a - 1): the
                  junction without inserted bases
A junction is written as its deleted interval and inserted bases. A junction without inserted bases is
left-normalised (moved 5' while the base before the deletion equals its last base), so microhomology gives
one junction whatever read placed it; the length does not change. A fragment (read name) supports a junction
when one of its reads gives it. The deletion is resolved when one junction has at least
large_deletion.breakpoint_min_reads fragments and no other junction has as many. Otherwise the status is
'IS6110' when at least that many fragments have a clipped part or a supplementary alignment at a breakpoint
inside an IS6110 copy of the reference (the mobile elements named IS6110 in the gma_rdb snpEff annotation),
else 'unresolved'.
Reads: primary alignments that are not duplicates, not QC-failed and have mapping quality >= MIN_MAPQ; an SA
part needs MIN_MAPQ too (an IS6110 part may have any mapping quality). Read names are kept only as a hash.
The same records are read from the BAM (run, interpret) or from the evidence archive (batch mode,
batch.evidence: <s>.breakpoint_reads.tsv), so both give the same result.
"""

from __future__ import annotations

import gzip
import hashlib
import re
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

CHROM = "NC_000962.3"
MIN_MAPQ = 1
MIN_CIGAR_DELETION = 10
MIN_SOFT_CLIP = 10
CLIP_PROBE = 20
FLAG_REVERSE, FLAG_SECONDARY, FLAG_QCFAIL, FLAG_DUP, FLAG_SUPPLEMENTARY = 0x10, 0x100, 0x200, 0x400, 0x800
RESOLVED, UNRESOLVED, IS6110 = "resolved", "unresolved", "IS6110"
READ_COLUMNS = ["fragment", "flag", "pos", "mapq", "cigar", "sa", "seq"]
_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def fragment_id(qname: str) -> str:
    """The read name as a hash (fragments are only told apart; no read name is stored)."""
    return hashlib.sha256(qname.encode()).hexdigest()[:16]


def parse_cigar(cigar: str) -> list[tuple[str, int]]:
    ops = [(op, int(n)) for n, op in _CIGAR.findall(cigar)]
    if "".join(f"{n}{op}" for op, n in ops) != cigar:
        raise ValueError(f"malformed CIGAR {cigar!r}")
    return ops


@dataclass(frozen=True)
class Part:
    """One alignment of a read, in reference orientation: aligned reference bases ref_start..ref_end (1-based)
    and query bases q_start..q_end - 1 (counted with hard clips)."""

    ref_start: int
    ref_end: int
    q_start: int
    q_end: int
    reverse: bool
    mapq: int
    lead_soft: int
    trail_soft: int

    @classmethod
    def of(cls, pos: int, cigar: str, reverse: bool, mapq: int) -> Part:
        ops = parse_cigar(cigar)
        lead = 0
        i = 0
        while i < len(ops) and ops[i][0] in "SH":
            lead += ops[i][1]
            i += 1
        lead_soft = sum(n for op, n in ops[:i] if op == "S")
        j = len(ops)
        while j > i and ops[j - 1][0] in "SH":
            j -= 1
        trail_soft = sum(n for op, n in ops[j:] if op == "S")
        ref_len = sum(n for op, n in ops[i:j] if op in "MDN=X")
        q_len = sum(n for op, n in ops[i:j] if op in "MI=X")
        return cls(pos, pos + ref_len - 1, lead, lead + q_len, reverse, mapq, lead_soft, trail_soft)


@dataclass(frozen=True)
class ReadRec:
    """A primary alignment near a breakpoint (the fields the rule reads; one row of breakpoint_reads.tsv)."""

    fragment: str
    flag: int
    pos: int
    mapq: int
    cigar: str
    sa: str
    seq: str

    @classmethod
    def from_pysam(cls, r) -> ReadRec:
        sa = r.get_tag("SA") if r.has_tag("SA") else ""
        return cls(fragment_id(r.query_name), r.flag, r.reference_start + 1, r.mapping_quality, r.cigarstring,
                   sa, r.query_sequence or "")

    @classmethod
    def from_row(cls, row: dict[str, str]) -> ReadRec:
        return cls(row["fragment"], int(row["flag"]), int(row["pos"]), int(row["mapq"]), row["cigar"],
                   "" if row["sa"] == "-" else row["sa"], "" if row["seq"] == "-" else row["seq"])

    def row(self) -> list[str]:
        return [self.fragment, str(self.flag), str(self.pos), str(self.mapq), self.cigar, self.sa or "-",
                self.seq or "-"]

    @property
    def part(self) -> Part:
        return Part.of(self.pos, self.cigar, bool(self.flag & FLAG_REVERSE), self.mapq)

    def sa_parts(self) -> list[tuple[str, Part]]:
        out = []
        for item in filter(None, self.sa.split(";")):
            f = item.split(",")
            if len(f) < 5:
                continue
            out.append((f[0], Part.of(int(f[1]), f[3], f[2] == "-", int(f[4]))))
        return out


def usable(flag: int) -> bool:
    return not flag & (FLAG_SECONDARY | FLAG_SUPPLEMENTARY | FLAG_QCFAIL | FLAG_DUP | 0x4)


def windows(regions: Iterable[tuple[int, int]], window: int) -> list[tuple[int, int]]:
    """Reference intervals (1-based) whose reads are collected: W around a - 1 and b + 1 of each region."""
    out = []
    for a, b in regions:
        out += [(max(1, a - 1 - window), a - 1 + window), (max(1, b + 1 - window), b + 1 + window)]
    return out


def informative(rec: ReadRec) -> bool:
    """A read that can show a junction: an SA tag, a clip, or a CIGAR deletion of MIN_CIGAR_DELETION bases."""
    if rec.sa:
        return True
    return any(op in "SH" or (op == "D" and n >= MIN_CIGAR_DELETION) for op, n in parse_cigar(rec.cigar))


def collect(bam, regions: Iterable[tuple[int, int]], window: int) -> list[ReadRec]:
    """The usable, informative primary alignments overlapping the windows of the regions, each once, in a
    fixed order."""
    seen: dict[tuple[str, int], ReadRec] = {}
    for lo, hi in windows(regions, window):
        for r in bam.fetch(CHROM, lo - 1, hi):
            if not usable(r.flag) or r.cigarstring is None:
                continue
            rec = ReadRec.from_pysam(r)
            if informative(rec):
                seen.setdefault((rec.fragment, rec.flag), rec)
    return sorted(seen.values(), key=lambda x: (x.pos, x.fragment, x.flag))


@dataclass(frozen=True)
class Junction:
    start: int      # first deleted base (1-based)
    end: int        # last deleted base
    inserted: str   # bases inserted at the junction ('' for a plain deletion)
    fragments: int = 0

    @property
    def deleted(self) -> int:
        return self.end - self.start + 1

    @property
    def net(self) -> int:
        """Deleted minus inserted bases: the length that decides the frame (registration 3.2 R4)."""
        return self.deleted - len(self.inserted)


@dataclass(frozen=True)
class Breakpoints:
    region: tuple[int, int]
    status: str             # resolved / unresolved / IS6110
    junction: Junction | None = None


def left_normalise(start: int, end: int, inserted: str, ref) -> tuple[int, int, str]:
    if inserted:
        return start, end, inserted
    while start > 1 and ref.fetch(start - 1, start - 1) == ref.fetch(end, end):
        start, end = start - 1, end - 1
    return start, end, inserted


def _near(x: int, centre: int, window: int) -> bool:
    return abs(x - centre) <= window


def _split_junction(rec: ReadRec, chrom: str, other: Part) -> tuple[int, int, str] | None:
    me = rec.part
    if chrom != CHROM or other.reverse != me.reverse or other.mapq < MIN_MAPQ or me.mapq < MIN_MAPQ:
        return None
    left, right = (me, other) if me.ref_start <= other.ref_start else (other, me)
    if left.q_start >= right.q_start or right.ref_start <= left.ref_end + 1:
        return None
    qe1, qs2 = left.q_end, right.q_start
    if qs2 >= qe1:  # bases between the parts are inserted
        k = qs2 - qe1
        hard = me.q_start - me.lead_soft  # hard-clipped bases before the stored sequence
        a, b = qe1 - hard, qs2 - hard
        ins = rec.seq[a:b] if rec.seq and 0 <= a and b <= len(rec.seq) else "N" * k
        start, end = left.ref_end + 1, right.ref_start - 1
    else:  # microhomology: the overlap belongs to both parts
        ins = ""
        start, end = left.ref_end + 1, right.ref_start + (qe1 - qs2) - 1
    return (start, end, ins) if end >= start else None


def _cigar_junctions(rec: ReadRec) -> list[tuple[int, int, str]]:
    out = []
    ops = parse_cigar(rec.cigar)
    ref, q = rec.pos, 0  # q: index in the stored sequence (soft clips stored, hard clips not)
    for idx, (op, n) in enumerate(ops):
        if op == "D" and n >= MIN_CIGAR_DELETION:
            ins = ""
            if idx > 0 and ops[idx - 1][0] == "I":
                k = ops[idx - 1][1]
                ins = rec.seq[q - k:q] if rec.seq else "N" * k
            if idx + 1 < len(ops) and ops[idx + 1][0] == "I":
                k = ops[idx + 1][1]
                ins += rec.seq[q:q + k] if rec.seq else "N" * k
            out.append((ref, ref + n - 1, ins))
        if op in "MDN=X":
            ref += n
        if op in "MIS=X":
            q += n
    return out


def _find_once(text: str, probe: str) -> int | None:
    i = text.find(probe)
    if i < 0 or text.find(probe, i + 1) >= 0:
        return None
    return i


def _clip_junctions(rec: ReadRec, a: int, b: int, window: int, ref) -> list[tuple[int, int, str]]:
    """Junctions of soft clips at the left or right breakpoint of region a..b (exact unique probe)."""
    out = []
    p = rec.part
    if rec.seq and p.trail_soft >= MIN_SOFT_CLIP and _near(p.ref_end, a - 1, window):
        probe = rec.seq[len(rec.seq) - p.trail_soft:][:CLIP_PROBE]
        lo = max(1, b + 1 - window)
        text = ref.fetch(lo, min(ref_len(ref), b + 1 + window + len(probe)))
        o = _find_once(text, probe)
        if o is not None and lo + o > p.ref_end + 1:
            out.append((p.ref_end + 1, lo + o - 1, ""))
    if rec.seq and p.lead_soft >= MIN_SOFT_CLIP and _near(p.ref_start, b + 1, window):
        probe = rec.seq[:p.lead_soft][-CLIP_PROBE:]
        lo = max(1, a - 1 - window - len(probe) + 1)
        text = ref.fetch(lo, a - 1 + window)
        o = _find_once(text, probe)
        if o is not None:
            left_end = lo + o + len(probe) - 1
            if left_end + 1 < p.ref_start:
                out.append((left_end + 1, p.ref_start - 1, ""))
    return out


def ref_len(ref) -> int:
    return len(ref.seq) if hasattr(ref, "seq") else 4411532


@dataclass(frozen=True)
class MobileElements:
    """IS6110 copies of the reference (1-based intervals) and their sequences (both strands)."""

    intervals: tuple[tuple[int, int], ...]
    sequences: tuple[str, ...]

    @classmethod
    def from_gff(cls, gff: Path, ref) -> MobileElements:
        ivs = []
        opener = gzip.open if str(gff).endswith(".gz") else open
        with opener(gff, "rt", encoding="utf-8") as h:
            for line in h:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 9 and f[2] == "mobile_genetic_element" and "IS6110" in f[8]:
                    ivs.append((int(f[3]), int(f[4])))
        ivs.sort()
        seqs = []
        for s, e in ivs:
            x = ref.fetch(s, e)
            seqs += [x, x[::-1].translate(str.maketrans("ACGTN", "TGCAN"))]
        return cls(tuple(ivs), tuple(seqs))

    def inside(self, pos: int) -> bool:
        return any(s <= pos <= e for s, e in self.intervals)

    def has(self, probe: str) -> bool:
        return len(probe) >= MIN_SOFT_CLIP and any(probe in s for s in self.sequences)


def _is6110_fragment(rec: ReadRec, a: int, b: int, window: int, mobile: MobileElements) -> bool:
    p = rec.part
    at_left = _near(p.ref_end, a - 1, window) and p.trail_soft > 0
    at_right = _near(p.ref_start, b + 1, window) and p.lead_soft > 0
    if not (at_left or at_right):
        return False
    for chrom, other in rec.sa_parts():
        if chrom == CHROM and mobile.inside(other.ref_start):
            return True
    if rec.seq and at_left and p.trail_soft >= MIN_SOFT_CLIP:
        if mobile.has(rec.seq[len(rec.seq) - p.trail_soft:][:CLIP_PROBE]):
            return True
    if rec.seq and at_right and p.lead_soft >= MIN_SOFT_CLIP:
        if mobile.has(rec.seq[:p.lead_soft][-CLIP_PROBE:]):
            return True
    return False


def resolve(reads: Iterable[ReadRec], region: tuple[int, int], window: int, min_fragments: int, ref,
            mobile: MobileElements | None = None) -> Breakpoints:
    """The breakpoints of the low-depth region a..b (module text)."""
    a, b = region
    support: dict[tuple[int, int, str], set[str]] = {}
    is6110: set[str] = set()
    for rec in reads:
        if not usable(rec.flag):
            continue
        found: list[tuple[int, int, str]] = []
        if rec.mapq >= MIN_MAPQ:
            for chrom, other in rec.sa_parts():
                j = _split_junction(rec, chrom, other)
                if j is not None:
                    found.append(j)
            found += _cigar_junctions(rec)
            found += _clip_junctions(rec, a, b, window, ref)
        for s, e, ins in found:
            if not (_near(s - 1, a - 1, window) and _near(e + 1, b + 1, window)):
                continue
            key = left_normalise(s, e, ins, ref)
            support.setdefault(key, set()).add(rec.fragment)
        if mobile is not None and _is6110_fragment(rec, a, b, window, mobile):
            is6110.add(rec.fragment)
    ranked = sorted(support.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    qualified = [kv for kv in ranked if len(kv[1]) >= min_fragments]
    if len(qualified) == 1:
        (s, e, ins), frags = qualified[0]
        return Breakpoints(region, RESOLVED, Junction(s, e, ins, len(frags)))
    if len(qualified) == 0 and len(is6110) >= min_fragments:
        return Breakpoints(region, IS6110)
    return Breakpoints(region, UNRESOLVED)
