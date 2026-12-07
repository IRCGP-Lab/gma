"""Minor-variant evidence criteria (DECISIONS §77, §79; port of the read set and metrics of
the minor-variant evidence criteria study, build_v2_minor_variant_evidence_criteria_b1_dev_v1.py,
DESIGN_v1 section 3). A variant with VAF in [heteroresistance lower bound, r_vaf_threshold) makes an R
call only when every criterion passes (gma_rdb rc3 parameters):
  C1 allele VAF  >= minor_evidence_min_allele_vaf
  C2 alt fragments (read names with the allele; overlapping mates once) >=
     minor_evidence_min_alt_fragments
  C3 two-sided Fisher p of (ref fwd, ref rev / alt fwd, alt rev) >= minor_evidence_strand_fisher_min_p
  C4 median ref BQ - median alt BQ <= minor_evidence_max_bq_difference
  C5 median alt NM - median ref NM (NM minus the variant's edit distance for alt reads) <=
     minor_evidence_max_extra_mismatch_difference
An undefined statistic (no read in a group) is not evaluated (passes).
Reads: recount.iter_reads (flags 0xF04 dropped, improper pairs dropped). SNV: base at the
position (BQ of that base); same-length multi-base change: every base of the window aligned
(BQ = minimum), or, for a read with an indel inside the window whose first and last window bases are
aligned, the read sequence over the window (v2.1 E4, a nearby merged allele of the same length; BQ =
minimum over the query bases between them); indel: read sequence over the event +-10 bp equals the
alternative or the reference haplotype (BQ = minimum of the anchor base and the next base).
"""

from __future__ import annotations

import math
import statistics
from dataclasses import dataclass

from ..variants.recount import HAP_FLANK, _window_seq, iter_reads
from ..variants.reference import Genome


def levenshtein(a: str, b: str) -> int:
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]


def _lchoose(n: int, k: int) -> float:
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fisher_two_sided(a: int, b: int, c: int, d: int) -> float:
    """Two-sided Fisher exact p of [[a, b], [c, d]] (tables no more probable than observed,
    relative tolerance 1e-7; as the gate)."""
    r1, c1, n = a + b, a + c, a + b + c + d
    if n == 0:
        return 1.0
    lo, hi = max(0, r1 - (n - c1)), min(r1, c1)
    base = _lchoose(n, r1)
    lp = {x: _lchoose(c1, x) + _lchoose(n - c1, r1 - x) - base for x in range(lo, hi + 1)}
    p0 = lp[a]
    return min(1.0, sum(math.exp(v) for v in lp.values() if v <= p0 + math.log1p(1e-7)))


def _qpos(read, pos: int) -> int | None:
    for qp, rp in read.get_aligned_pairs(matches_only=False):
        if rp == pos - 1:
            return qp
        if rp is not None and rp > pos - 1:
            return None
    return None


@dataclass
class Evidence:
    alt_reads: int
    ref_reads: int
    alt_fragments: int
    alt_fwd: int
    alt_rev: int
    ref_fwd: int
    ref_rev: int
    strand_p: float | None
    delta_bq: float | None
    delta_nm: float | None

    def failed(self, vaf: float, params: dict) -> list[str]:
        out = []
        if vaf < float(params["minor_evidence_min_allele_vaf"]):
            out.append("allele VAF")
        if self.alt_fragments < int(params["minor_evidence_min_alt_fragments"]):
            out.append("alt fragments")
        if self.strand_p is not None and self.strand_p < float(params["minor_evidence_strand_fisher_min_p"]):
            out.append("strand bias")
        if self.delta_bq is not None and self.delta_bq > float(params["minor_evidence_max_bq_difference"]):
            out.append("base quality")
        if self.delta_nm is not None and \
                self.delta_nm > float(params["minor_evidence_max_extra_mismatch_difference"]):
            out.append("extra mismatches")
        return out


def collect(bam, pos: int, ref: str, alt: str, genome: Genome, require_nm: bool = True) -> list[tuple]:
    """(qname, allele 'alt'|'ref', reverse, BQ, NM excluding the variant) per informative read.
    require_nm False (allele counts only, e.g. on a samtools ampliconclip BAM, which drops NM/MD of
    clipped reads): reads without NM are kept with NM None."""
    edit = levenshtein(ref, alt)
    snv = len(ref) == 1 and len(alt) == 1
    same_len = len(ref) == len(alt)
    if snv or same_len:
        ws, we, ref_w, alt_w = pos, pos + len(ref) - 1, ref, alt
    else:
        ws, we = pos - HAP_FLANK, pos + len(ref) - 1 + HAP_FLANK
        ref_w = genome.fetch(ws, we)
        off = pos - ws
        alt_w = ref_w[:off] + alt + ref_w[off + len(ref):]
    out = []
    for read in iter_reads(bam, ws, we):
        has_nm = read.has_tag("NM")
        if require_nm and not has_nm:
            continue
        qual = read.query_qualities
        if same_len:
            qs = [_qpos(read, p) for p in range(ws, we + 1)]
            if any(q is None for q in qs):
                # v2.1 E4: a read with an indel inside a multi-base window (a nearby merged allele of
                # the same length) counts by its sequence over the window, BQ = minimum over the query
                # bases from the first to the last window base (both aligned)
                q0, q1 = qs[0], qs[-1]
                if snv or q0 is None or q1 is None:
                    continue
                seq = _window_seq(read, ws, we)
                if seq is None:
                    continue
                bq = min(qual[q0:q1 + 1])
            else:
                seq = "".join(read.query_sequence[q] for q in qs)
                bq = min(qual[q] for q in qs)
        else:
            seq = _window_seq(read, ws, we)
            if seq is None:
                continue
            qp = _qpos(read, pos)
            if qp is None:
                continue
            bq = min(qual[qp], qual[qp + 1]) if qp + 1 < len(qual) else qual[qp]
        al = "alt" if seq == alt_w else "ref" if seq == ref_w else None
        if al is None:
            continue
        nm = read.get_tag("NM") - (edit if al == "alt" else 0) if has_nm else None
        out.append((read.query_name, al, read.is_reverse, bq, nm))
    return out


def evidence(bam, pos: int, ref: str, alt: str, genome: Genome) -> Evidence:
    reads = collect(bam, pos, ref, alt, genome)
    A = [x for x in reads if x[1] == "alt"]
    R = [x for x in reads if x[1] == "ref"]
    af, ar = sum(not x[2] for x in A), sum(x[2] for x in A)
    rf, rr = sum(not x[2] for x in R), sum(x[2] for x in R)

    def med(xs):
        return statistics.median(xs) if xs else None
    both = bool(A and R)
    return Evidence(
        alt_reads=len(A), ref_reads=len(R), alt_fragments=len({x[0] for x in A}),
        alt_fwd=af, alt_rev=ar, ref_fwd=rf, ref_rev=rr,
        strand_p=fisher_two_sided(rf, rr, af, ar) if both else None,
        delta_bq=(med([x[3] for x in R]) - med([x[3] for x in A])) if both else None,
        delta_nm=(med([x[4] for x in A]) - med([x[4] for x in R])) if both else None)
