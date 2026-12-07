"""Allele-specific recount from the v1 BAM (fast path; F9 step 4-2, DECISIONS §79).

Counts: the v1 variant-calling pileup (`bcftools mpileup -B -d N -L N -f <ref>`, as
the v1 launchers) with `-a FORMAT/AD,FORMAT/ADF,FORMAT/ADR` added, over windows of
+-5 kb around the target positions (`-R`; counting only at the target position, as
`-T`, changed 180 of 15,662 indel counts in gate 3e87d4e, the +-5 kb windows equal
v1), then `bcftools view -T <targets>` keeps the target positions. Allele-specific
VAF = AD[alt] / sum(AD).

Fragments (for the minor-variant evidence criteria and the MNV co-occurrence): the
read set of gates 3e87d4e and eb41e56: flags 0xF04 dropped (unmapped, secondary,
QC fail, duplicate, supplementary), paired reads that are not proper pairs dropped,
no base- or mapping-quality filter; mates are one fragment (query name). An alt
fragment has at least one read with the allele (gate 3e87d4e); for the MNV
co-occurrence a fragment whose mates disagree is not counted (gate eb41e56).
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path

from ..errors import InputError
from .normalize import Key, left_normalize
from .reference import CHROM, Genome

WINDOW = 5000
FLAG_DROP = 0x4 | 0x100 | 0x200 | 0x400 | 0x800
HAP_FLANK = 10


def windows(spans: Iterable[tuple[int, int]], pad: int = WINDOW) -> list[tuple[int, int]]:
    out: list[list[int]] = []
    for a, b in sorted((max(1, s - pad), e + pad) for s, e in spans):
        if out and a <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [(a, b) for a, b in out]


def regions_text(intervals: Iterable[tuple[int, int]]) -> str:
    return "".join(f"{CHROM}\t{a}\t{b}\n" for a, b in intervals)


def recount_argv(max_depth: int, reference: Path, regions: Path, bcf: Path, bam: Path) -> list:
    n = str(max_depth)
    return ["bcftools", "mpileup", "-B", "-d", n, "-L", n, "-a", "FORMAT/AD,FORMAT/ADF,FORMAT/ADR",
            "-f", reference, "-R", regions, "-Ob", "-o", bcf, bam]


def view_targets_argv(bcf: Path, targets: Path, out_vcf: Path) -> list:
    return ["bcftools", "view", "--no-version", "-T", targets, "-Ov", "-o", out_vcf, bcf]


@dataclass(frozen=True)
class Site:
    pos: int
    ref: str
    alleles: tuple[str, ...]      # REF first
    ad: tuple[int, ...]
    adf: tuple[int, ...]
    adr: tuple[int, ...]
    dp: int
    indel: bool


def parse_pileup(path: Path) -> tuple[dict[int, Site], dict[int, list[Site]]]:
    snv: dict[int, Site] = {}
    indel: dict[int, list[Site]] = defaultdict(list)
    for line in path.read_text(encoding="ascii").splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        fmt = dict(zip(f[8].split(":"), f[9].split(":"), strict=True))
        info = f[7].split(";")
        kv = dict(x.split("=", 1) for x in info if "=" in x)
        s = Site(pos=int(f[1]), ref=f[3], alleles=(f[3], *f[4].split(",")),
                 ad=tuple(int(x) for x in fmt["AD"].split(",")),
                 adf=tuple(int(x) for x in fmt["ADF"].split(",")),
                 adr=tuple(int(x) for x in fmt["ADR"].split(",")), dp=int(kv["DP"]),
                 indel="INDEL" in info)
        if s.indel:
            indel[s.pos].append(s)
        else:
            snv.setdefault(s.pos, s)
    return snv, indel


@dataclass(frozen=True)
class Counts:
    found: bool
    depth: int = 0          # sum(AD) of the record that carries the allele
    ad_ref: int = 0
    ad_alt: int = 0
    adf_alt: int = 0
    adr_alt: int = 0
    record_dp: int = 0      # INFO/DP of that record

    @property
    def allele_vaf(self) -> float:
        return self.ad_alt / self.depth if self.depth else 0.0


def _pick(s: Site, i: int) -> Counts:
    return Counts(True, sum(s.ad), s.ad[0], s.ad[i], s.adf[i], s.adr[i], s.dp)


def lookup(key: Key, raw: Key | None, snv: dict[int, Site], indel: dict[int, list[Site]],
           genome: Genome) -> Counts:
    """Counts of one normalised allele (SNV or indel; MNVs are counted by component)."""
    if key.kind == "SNV":
        s = snv.get(key.pos)
        if s is None or s.ref[0] != key.ref:
            return Counts(False)
        return _pick(s, s.alleles.index(key.alt)) if key.alt in s.alleles else \
            Counts(False, sum(s.ad), s.ad[0], 0, 0, 0, s.dp)
    if key.kind != "INDEL":
        raise InputError(f"lookup of {key.text()}: MNVs are counted by component")
    near = sorted({key.pos, *([raw.pos] if raw else [])})
    for p in near:
        for s in indel.get(p, []):
            for i, a in enumerate(s.alleles[1:], start=1):
                if a != "<*>" and left_normalize(s.pos, s.ref, a, genome) == key:
                    return _pick(s, i)
    return Counts(False)


# ---------------------------------------------------------------------------------------------
# fragments (pysam)
def _base_at(read, pos: int) -> str | None:
    for qp, rp in read.get_aligned_pairs(matches_only=False):
        if rp == pos - 1:
            return None if qp is None else read.query_sequence[qp]
        if rp is not None and rp > pos - 1:
            return None
    return None


def _window_seq(read, ws: int, we: int) -> str | None:
    """Read sequence over reference window [ws, we] (insertions inside included), or None
    when the read does not span the window."""
    if read.reference_start > ws - 1 or read.reference_end < we:
        return None
    out = []
    prev_rp = None
    for qp, rp in read.get_aligned_pairs(matches_only=False):
        if rp is None:
            if prev_rp is not None and ws - 1 <= prev_rp < we - 1 and qp is not None:
                out.append(read.query_sequence[qp])
            continue
        prev_rp = rp
        if ws - 1 <= rp <= we - 1 and qp is not None:
            out.append(read.query_sequence[qp])
    return "".join(out)


def iter_reads(bam, start: int, end: int):
    for read in bam.fetch(CHROM, max(0, start - 1), end):
        if read.flag & FLAG_DROP:
            continue
        if read.is_paired and not read.is_proper_pair:
            continue
        yield read


def snv_observations(bam, positions: Sequence[tuple[int, str, str]]) -> dict[str, list[tuple]]:
    """qname -> list of per-read observations at the component positions:
    'A' (alt), 'R' (ref), 'O' (other base), None (not covered)."""
    lo = min(p for p, _, _ in positions)
    hi = max(p for p, _, _ in positions)
    obs: dict[str, list[tuple]] = defaultdict(list)
    for read in iter_reads(bam, lo, hi):
        o = []
        for p, rb, ab in positions:
            b = _base_at(read, p)
            o.append(None if b is None else "A" if b == ab else "R" if b == rb else "O")
        if any(x is not None for x in o):
            obs[read.query_name].append(tuple(o))
    return obs


@dataclass(frozen=True)
class Cooccurrence:
    joint: int
    partial: int
    ref: int
    other: int
    conflict: int
    incomplete: int

    @property
    def informative(self) -> int:
        return self.joint + self.partial + self.ref

    @property
    def fraction(self) -> float | None:
        return self.joint / self.informative if self.informative else None


def cooccurrence(bam, positions: Sequence[tuple[int, str, str]]) -> Cooccurrence:
    """Fragments carrying all component alts among fragments informative at every position
    (gate eb41e56 summarize_site for SNV chains)."""
    c = defaultdict(int)
    n = len(positions)
    for _q, obs in snv_observations(bam, positions).items():
        state, bad = [], False
        for i in range(n):
            vals = {o[i] for o in obs if o[i] is not None}
            if len(vals) > 1:
                bad = True
            state.append(vals.pop() if len(vals) == 1 else None)
        if bad:
            c["conflict"] += 1
        elif any(x is None for x in state):
            c["incomplete"] += 1
        elif any(x == "O" for x in state):
            c["other"] += 1
        elif all(x == "A" for x in state):
            c["joint"] += 1
        elif all(x == "R" for x in state):
            c["ref"] += 1
        else:
            c["partial"] += 1
    return Cooccurrence(c["joint"], c["partial"], c["ref"], c["other"], c["conflict"],
                        c["incomplete"])


def alt_fragments(bam, key: Key, genome: Genome) -> int:
    """Fragments with at least one read carrying the allele (mates counted once; the
    definition of gate 3e87d4e, criterion C2). SNV: base at the position; indel: the read
    sequence over the event +-10 bp equals the alternative haplotype."""
    if key.kind == "SNV":
        obs = snv_observations(bam, [(key.pos, key.ref, key.alt)])
        return sum(1 for o in obs.values() if any(x[0] == "A" for x in o))
    ws = key.pos - HAP_FLANK
    we = key.pos + len(key.ref) - 1 + HAP_FLANK
    ref_win = genome.fetch(ws, we)
    off = key.pos - ws
    alt_win = ref_win[:off] + key.alt + ref_win[off + len(key.ref):]
    per_q: dict[str, set[str]] = defaultdict(set)
    for read in iter_reads(bam, ws, we):
        w = _window_seq(read, ws, we)
        if w is None:
            continue
        per_q[read.query_name].add("A" if w == alt_win else "R" if w == ref_win else "O")
    return sum(1 for v in per_q.values() if "A" in v)
