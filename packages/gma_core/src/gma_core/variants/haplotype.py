"""Same-codon variants by haplotype counting (§84; replaces the §83 cis rule).

A codon of a WHO protein-coding gene (gma_rdb gene_regions; codons_of) in which SNV components
of the v1 calls sit at two or more positions is a codon group. Fragments (recount.iter_reads:
flags 0xF04 dropped, improper pairs dropped; mates of one query name are one fragment) that
cover every group position with a base of quality >= MIN_BQ (13, the v1 bcftools mpileup
default) and whose mates agree are 'spanning'; a fragment with a mate disagreement at a position
is a conflict and is not counted (as recount.cooccurrence). A fragment with a base that is neither
the reference nor a candidate alt (an alt of the group's components) at a group position does not
span the codon either (§85: it is taken as not passing that position); it stays in the position
counts, so an alt seen only in such fragments goes to the fallback below. The haplotype of a
spanning fragment is its base at each group position.

Every non-reference haplotype made of reference or candidate-alt bases is one variant:
  - one position differs from the reference -> SNV; two or more -> merged change, REF/ALT from
    the first to the last differing position (normalize.Key; left alignment unchanged)
  - VAF = fragments with the haplotype / spanning fragments; AD = those fragments; depth =
    spanning fragments; ADF/ADR = reads of those fragments, by strand, that cover every group
    position with the haplotype
  - recorded when VAF >= the record VAF lower bound and fragments >= the record alt lower bound
    (gma_rdb record_filter_min_vaf, record_filter_min_alt_reads)
  - window = group positions span with the haplotype bases (evidence criteria against the
    reference haplotype; judge.evidence)
Fallback paths ('Phase not resolved', per-position SNV with the recount counts; CSQ_check N/A):
  - fewer than variants.codon_haplotype_min_spanning_fragments spanning fragments: every SNV
    component of the group (mnv 'phase_not_resolved')
  - a candidate alt with at least the record alt lower bound of fragments at its position (the
    record alt_fragments definition, recount.alt_fragments: fragments with at least one read
    carrying the allele) while every haplotype carrying it has fewer fragments than that bound
    (mnv 'phase_not_resolved:haplotypes_below_floor'; §84: evidence is not dropped silently)
Consistency check: at every position, the fragments with base b (mates agree, quality >= MIN_BQ)
equal the sum over haplotypes with b at that position plus the non-spanning fragments (incomplete
or conflicting at another position) with b there; the haplotype sums equal the spanning
per-position counts; for every candidate alt these strict fragments do not exceed the record
alt_fragments (ValueError otherwise). Haplotypes are ordered by their bases.

Nearby variants with an indel (v2.1 E4 + L14; PI 11-29; runs before the codon groups, which keep
their SNVs only when not taken here). A nearby group is a chain of components (sorted by position)
in the body of one WHO protein-coding gene (codons_of of the first affected base; a component in two
genes or in none is not grouped), with at least one indel, each next component starting at most
variants.nearby_merge_max_gap bases after the end of the chain (REF bases, anchor included) and the
whole chain at most variants.nearby_merge_max_span bases long (0 turns the merge off); chains of more
than NEARBY_MAX_COMPONENTS components are left alone. Haplotypes are counted on the read sequence:
  - window = chain REF bases +- HAP_FLANK (10); candidate sequences = the window with every subset of
    non-overlapping components applied (the smallest subset first; a subset giving the sequence of an
    earlier one is that one, so equivalent representations are one haplotype); the reference window is
    the empty subset
  - a fragment spans the group when a read covers the whole window (recount._window_seq: aligned
    bases and inserted bases inside; no base-quality filter, as the indel alt_fragments of gate
    3e87d4e); mates with different window sequences are a conflict; a sequence that is no candidate is
    'other' (not spanning); spanning = fragments with a candidate sequence
  - every non-reference haplotype with VAF >= the record VAF lower bound and fragments >= the record
    alt lower bound is one record: one component -> that component (mnv 'nearby:single'), two or more
    -> one allele from the first to the last component (left-normalised; mnv 'nearby:merged'); counts
    as the codon haplotypes (depth = spanning fragments); window = the group window with the
    haplotype applied (evidence criteria against the reference window)
  - fewer spanning fragments than variants.codon_haplotype_min_spanning_fragments: every component of
    the group per position with 'Phase not resolved' (mnv 'phase_not_resolved'); a component with at
    least the record alt lower bound of alt fragments at its position (recount.alt_fragments) but in no
    haplotype at that bound: per position with 'Phase not resolved' (FALLBACK_MNV), as §84
codon_group of the group records: '<locus_tag>:<first codon>-<last codon>' (1-based codons).
"""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Sequence
from dataclasses import dataclass, field
from itertools import combinations

from . import recount as rc
from .genes import GeneModels
from .normalize import Key, left_normalize
from .recount import iter_reads
from .reference import Genome

MIN_BQ = 13
PHASE_NOTE = "Phase not resolved"
FALLBACK_MNV = "phase_not_resolved:haplotypes_below_floor"
NEARBY_SINGLE = "nearby:single"
NEARBY_MERGED = "nearby:merged"
NEARBY_MAX_COMPONENTS = 8


@dataclass(frozen=True)
class HaplotypeThresholds:
    min_spanning_fragments: int = 4
    min_vaf: float = 0.01
    min_fragments: int = 4
    nearby_max_gap: int = 10
    nearby_max_span: int = 30


@dataclass
class Hap:
    bases: tuple[str, ...]
    fragments: int
    reads_fwd: int
    reads_rev: int


@dataclass
class CodonCount:
    positions: tuple[int, ...]
    ref: tuple[str, ...]
    spanning: int
    haps: list[Hap]
    conflict: int
    incomplete: int
    position_fragments: list[Counter] = field(default_factory=list)  # all fragments, per position
    noncandidate: int = 0  # fragments with a non-candidate base at a group position (§85)


@dataclass
class Record:
    key: Key
    components: list[Key] = field(default_factory=list)
    mnv: str = "-"            # '-' / haplotype:snv / haplotype:merged / phase_not_resolved[:...]
    phase: str = "-"          # haplotype text '<first>:<ref_w>><alt_w> <fragments>/<spanning>'
    note: str = "-"           # PHASE_NOTE for the fallback
    group: str = "-"          # codon group '<locus_tag>:<codon>'
    depth: int | None = None  # haplotype counts (None: counts of the recount)
    ad_alt: int | None = None
    ad_ref: int | None = None
    adf_alt: int | None = None
    adr_alt: int | None = None
    window: str = "-"         # '<start>:<ref_w>><alt_w>' for the evidence criteria

    @property
    def joint_vaf(self) -> float | None:
        return self.ad_alt / self.depth if self.depth else None


def merged_key(components: Sequence[Key], genome: Genome) -> Key:
    s = min(c.pos for c in components)
    e = max(c.pos for c in components)
    ref = genome.fetch(s, e)
    alt = list(ref)
    for c in components:
        alt[c.pos - s] = c.alt
    return Key(s, ref, "".join(alt))


def codon_groups(snvs: Sequence[Key], genes: GeneModels) -> dict[tuple[str, int], list[Key]]:
    groups: dict[tuple[str, int], list[Key]] = {}
    for k in snvs:
        for g, idx in genes.codons_of(k.pos):
            groups.setdefault((g.locus_tag, idx), []).append(k)
    return groups


def _bases(read, positions: Sequence[int]) -> list[str | None]:
    want = {p - 1: i for i, p in enumerate(positions)}
    out: list[str | None] = [None] * len(positions)
    qual = read.query_qualities
    seq = read.query_sequence
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        i = want.get(rp)
        if i is not None and qual[qp] >= MIN_BQ:
            out[i] = seq[qp]
    return out


def count_codon(bam, positions: Sequence[int], ref: Sequence[str],
                cand: dict[int, set[str]] | None = None) -> CodonCount:
    """Haplotype counts of the group positions; with cand (position -> candidate alts), fragments with
    another base at a group position are not spanning (§85)."""
    allowed = None if cand is None else [{r} | cand.get(p, set())
                                         for p, r in zip(positions, ref, strict=True)]
    per_q: dict[str, list[tuple[list, bool]]] = defaultdict(list)
    for read in iter_reads(bam, min(positions), max(positions)):
        per_q[read.query_name].append((_bases(read, positions), read.is_reverse))
    haps: dict[tuple[str, ...], list[int]] = {}
    conflict = incomplete = noncand = 0
    by_pos: list[Counter] = [Counter() for _ in positions]
    pos_all: list[Counter] = [Counter() for _ in positions]   # every fragment, per position
    nonspan: list[Counter] = [Counter() for _ in positions]   # fragments not spanning, per position
    for q in sorted(per_q):
        obs = per_q[q]
        state, bad = [], False
        for i in range(len(positions)):
            vals = {o[0][i] for o in obs if o[0][i] is not None}
            if len(vals) > 1:
                bad = True
            state.append(vals.pop() if len(vals) == 1 else None)
        for i, b in enumerate(state):
            if b is not None:
                pos_all[i][b] += 1
        other = allowed is not None and any(b is not None and b not in allowed[i]
                                            for i, b in enumerate(state))
        if bad or other or any(x is None for x in state):
            if bad:
                conflict += 1
            elif other:
                noncand += 1
            else:
                incomplete += 1
            for i, b in enumerate(state):
                if b is not None:
                    nonspan[i][b] += 1
            continue
        t = tuple(state)
        h = haps.setdefault(t, [0, 0, 0])
        h[0] += 1
        for bases, rev in obs:
            if tuple(bases) == t:
                h[2 if rev else 1] += 1
        for i, b in enumerate(t):
            by_pos[i][b] += 1
    out = [Hap(t, v[0], v[1], v[2]) for t, v in sorted(haps.items())]
    for i in range(len(positions)):  # consistency: per-position counts = haplotype sums
        summed = Counter()
        for h in out:
            summed[h.bases[i]] += h.fragments
        if summed != by_pos[i] or pos_all[i] != summed + nonspan[i]:
            raise ValueError(f"haplotype counts inconsistent at {positions[i]}")
    return CodonCount(tuple(positions), tuple(ref), sum(h.fragments for h in out), out, conflict,
                      incomplete, pos_all, noncand)


def _ref_span(k: Key) -> tuple[int, int]:
    """Reference bases of a component (REF, anchor included)."""
    return k.pos, k.pos + len(k.ref) - 1


def _first_affected(k: Key) -> int:
    """First affected reference base (annotate.affected_interval): the base after the anchor of an
    anchored deletion, POS otherwise (an insertion: its anchor)."""
    if len(k.ref) != len(k.alt) and k.ref[0] == k.alt[0] and len(k.ref) > 1:
        return k.pos + 1
    return k.pos


def _gene_codon(k: Key, genes: GeneModels) -> tuple[str, int] | None:
    hits = genes.codons_of(_first_affected(k))
    return (hits[0][0].locus_tag, hits[0][1]) if len(hits) == 1 else None


def nearby_groups(keys: Sequence[Key], genes: GeneModels, th: HaplotypeThresholds) -> list[list[Key]]:
    """Chains of nearby components with at least one indel in one protein-coding gene (module text)."""
    if th.nearby_max_span <= 0:
        return []
    chains: list[tuple[str | None, list[Key]]] = []
    lt_cur: str | None = None
    cur: list[Key] = []
    c_start = c_end = 0
    for k in sorted(set(keys), key=lambda k: (k.pos, k.ref, k.alt)):
        gc = _gene_codon(k, genes)
        lt = gc[0] if gc else None
        a, b = _ref_span(k)
        if (cur and lt is not None and lt == lt_cur and a - c_end - 1 <= th.nearby_max_gap
                and max(b, c_end) - c_start + 1 <= th.nearby_max_span):
            cur.append(k)
            c_end = max(c_end, b)
            continue
        if cur:
            chains.append((lt_cur, cur))
        lt_cur, cur, c_start, c_end = lt, [k], a, b
    if cur:
        chains.append((lt_cur, cur))
    return [c for lt, c in chains if lt is not None and 2 <= len(c) <= NEARBY_MAX_COMPONENTS
            and any(k.kind == "INDEL" for k in c)]


def _apply(ref_w: str, ws: int, comps: Sequence[Key]) -> str | None:
    """Window sequence with the components applied; None when their REF bases overlap."""
    out, cur = [], ws
    for c in sorted(comps, key=lambda c: (c.pos, c.ref, c.alt)):
        if c.pos < cur:
            return None
        out.append(ref_w[cur - ws:c.pos - ws])
        out.append(c.alt)
        cur = c.pos + len(c.ref)
    out.append(ref_w[cur - ws:])
    return "".join(out)


@dataclass
class WindowCount:
    spanning: int
    haps: dict[tuple[int, ...], list[int]]  # subset -> [fragments, reads fwd, reads rev]
    conflict: int
    incomplete: int
    other: int


def count_window(bam, ws: int, we: int, seqs: dict[str, tuple[int, ...]]) -> WindowCount:
    """Fragments by the candidate sequence of their reads over [ws, we] (module text)."""
    per_q: dict[str, list[tuple[str | None, bool]]] = defaultdict(list)
    for read in iter_reads(bam, ws, we):
        per_q[read.query_name].append((rc._window_seq(read, ws, we), read.is_reverse))
    haps: dict[tuple[int, ...], list[int]] = {}
    conflict = incomplete = other = 0
    for q in sorted(per_q):
        vals = {s for s, _ in per_q[q] if s is not None}
        if not vals:
            incomplete += 1
            continue
        if len(vals) > 1:
            conflict += 1
            continue
        s = vals.pop()
        sub = seqs.get(s)
        if sub is None:
            other += 1
            continue
        h = haps.setdefault(sub, [0, 0, 0])
        h[0] += 1
        for s2, rev in per_q[q]:
            if s2 == s:
                h[2 if rev else 1] += 1
    return WindowCount(sum(v[0] for v in haps.values()), haps, conflict, incomplete, other)


def nearby_records(group: Sequence[Key], bam, genes: GeneModels, genome: Genome,
                   th: HaplotypeThresholds) -> tuple[list[Record], dict]:
    """Records of one nearby group and its summary row (module text)."""
    group = sorted(group, key=lambda k: (k.pos, k.ref, k.alt))
    ws = min(_ref_span(k)[0] for k in group) - rc.HAP_FLANK
    we = max(_ref_span(k)[1] for k in group) + rc.HAP_FLANK
    ref_w = genome.fetch(ws, we)
    seqs: dict[str, tuple[int, ...]] = {ref_w: ()}
    seq_of: dict[tuple[int, ...], str] = {(): ref_w}
    for n in range(1, len(group) + 1):
        for sub in combinations(range(len(group)), n):
            s = _apply(ref_w, ws, [group[i] for i in sub])
            if s is not None and s not in seqs:
                seqs[s] = sub
                seq_of[sub] = s
    first, last = _gene_codon(group[0], genes), _gene_codon(group[-1], genes)
    gid = f"{first[0]}:{first[1] + 1}-{last[1] + 1}"
    wc = count_window(bam, ws, we, seqs)
    row = {"group": gid, "positions": ",".join(k.text() for k in group), "spanning": wc.spanning,
           "haplotypes": len(wc.haps), "conflict": wc.conflict, "incomplete": wc.incomplete,
           "noncandidate": wc.other}
    if wc.spanning < th.min_spanning_fragments:
        row.update(status="phase_not_resolved", recorded=0)
        return [Record(k, [k], "phase_not_resolved", f"-/{wc.spanning}", PHASE_NOTE, gid)
                for k in group], row
    ref_frags = wc.haps.get((), [0])[0]
    records: list[Record] = []
    for sub, (frags, fwd, rev) in sorted(wc.haps.items()):
        if not sub or frags / wc.spanning < th.min_vaf or frags < th.min_fragments:
            continue
        comps = [group[i] for i in sub]
        alt_w = seq_of[sub]
        if len(comps) == 1:
            key, mnv = comps[0], NEARBY_SINGLE
        else:
            s, e = min(_ref_span(c)[0] for c in comps), max(_ref_span(c)[1] for c in comps)
            ref = genome.fetch(s, e)
            key, mnv = left_normalize(s, ref, _apply(ref, s, comps) or ref, genome), NEARBY_MERGED
        records.append(Record(key, comps, mnv, f"{ws}:{ref_w}>{alt_w} {frags}/{wc.spanning}", "-", gid,
                              depth=wc.spanning, ad_alt=frags, ad_ref=ref_frags, adf_alt=fwd,
                              adr_alt=rev, window=f"{ws}:{ref_w}>{alt_w}"))
    n_fb = 0
    for i, k in enumerate(group):  # fallback: alt seen at its position, but in no haplotype at the floor
        hap_max = max((v[0] for sub, v in wc.haps.items() if i in sub), default=0)
        if hap_max >= th.min_fragments:
            continue
        at_pos = rc.alt_fragments(bam, k, genome)
        if at_pos >= th.min_fragments:
            records.append(Record(k, [k], FALLBACK_MNV, f"{at_pos} at position, haplotype max "
                                  f"{hap_max}/{wc.spanning}", PHASE_NOTE, gid))
            n_fb += 1
    row.update(status="haplotype", recorded=len(records) - n_fb, fallback=n_fb)
    return records, row


def codon_records(keys: Sequence[Key], bam, genes: GeneModels, genome: Genome,
                  th: HaplotypeThresholds) -> tuple[list[Record], list[dict]]:
    """Records of every key (sorted) and one summary row per nearby group and codon group."""
    used: set[Key] = set()
    records: list[Record] = []
    summary: list[dict] = []
    for group in nearby_groups(keys, genes, th):
        recs, row = nearby_records(group, bam, genes, genome, th)
        records += recs
        summary.append(row)
        used.update(group)
    snvs = sorted({k for k in keys if k.kind == "SNV" and k not in used}, key=lambda k: (k.pos, k.alt))
    for (lt, idx), group in sorted(codon_groups(snvs, genes).items(),
                                   key=lambda kv: (min(k.pos for k in kv[1]), kv[0])):
        group = sorted({k for k in group if k not in used}, key=lambda k: (k.pos, k.alt))
        positions = sorted({k.pos for k in group})
        if len(positions) < 2:
            continue
        gid = f"{lt}:{idx + 1}"
        ref = [genome.base(p) for p in positions]
        cand = {p: {k.alt for k in group if k.pos == p} for p in positions}
        cc = count_codon(bam, positions, ref, cand)
        used.update(group)
        row = {"group": gid, "positions": ",".join(map(str, positions)), "spanning": cc.spanning,
               "haplotypes": len(cc.haps), "conflict": cc.conflict, "incomplete": cc.incomplete,
               "noncandidate": cc.noncandidate}
        if cc.spanning < th.min_spanning_fragments:
            records += [Record(k, [k], "phase_not_resolved", f"-/{cc.spanning}", PHASE_NOTE, gid)
                        for k in group]
            row.update(status="phase_not_resolved", recorded=0)
            summary.append(row)
            continue
        ref_frags = next((h.fragments for h in cc.haps if h.bases == tuple(ref)), 0)
        start, end = positions[0], positions[-1]
        ref_w = genome.fetch(start, end)
        n_rec = n_other = 0
        for h in cc.haps:
            if h.bases == tuple(ref):
                continue
            if any(b != r and b not in cand[p] for p, b, r in zip(positions, h.bases, ref, strict=True)):
                n_other += h.fragments
                continue
            vaf = h.fragments / cc.spanning
            if vaf < th.min_vaf or h.fragments < th.min_fragments:
                continue
            comps = [Key(p, r, b) for p, b, r in zip(positions, h.bases, ref, strict=True) if b != r]
            key = comps[0] if len(comps) == 1 else merged_key(comps, genome)
            alt_w = list(ref_w)
            for p, b in zip(positions, h.bases, strict=True):
                alt_w[p - start] = b
            alt_w = "".join(alt_w)
            records.append(Record(key, comps, "haplotype:" + ("snv" if len(comps) == 1 else "merged"),
                                  f"{start}:{ref_w}>{alt_w} {h.fragments}/{cc.spanning}", "-", gid,
                                  depth=cc.spanning, ad_alt=h.fragments, ad_ref=ref_frags,
                                  adf_alt=h.reads_fwd, adr_alt=h.reads_rev,
                                  window=f"{start}:{ref_w}>{alt_w}"))
            n_rec += 1
        n_fb = 0
        for k in group:  # fallback: alt seen at its position, but in no haplotype at the floor
            i = positions.index(k.pos)
            at_pos = rc.alt_fragments(bam, k, genome)
            if cc.position_fragments[i][k.alt] > at_pos:
                raise ValueError(f"haplotype counts inconsistent at {k.pos}: strict fragments exceed "
                                 "the record alt_fragments")
            hap_max = max((h.fragments for h in cc.haps if h.bases[i] == k.alt), default=0)
            if at_pos >= th.min_fragments and hap_max < th.min_fragments:
                records.append(Record(k, [k], FALLBACK_MNV, f"{at_pos} at position, haplotype max "
                                      f"{hap_max}/{cc.spanning}", PHASE_NOTE, gid))
                n_fb += 1
        row.update(status="haplotype", recorded=n_rec, other_base_fragments=n_other, fallback=n_fb)
        summary.append(row)
    for k in sorted(set(keys), key=lambda k: (k.pos, k.ref, k.alt)):
        if k not in used:
            records.append(Record(k, [k]))
    records.sort(key=lambda r: (r.key.pos, r.key.ref, r.key.alt))
    return records, summary
