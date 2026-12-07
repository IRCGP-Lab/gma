"""Amp primer overlap note (§84; v2.0 provisional).

Position classes (gate 3d99e2c definition, as reports/amp_primer_clip_compare_v1), from the
pinned gmaamp design BEDs (amp_primers.bed: name '<amplicon>|F/R'; amp_inserts.bed: name
'<amplicon>'):
  (a) inside an insert only; (b) a primer of one amplicon inside the insert of another;
  (c) primer only.
A variant whose affected interval touches a (b) or (c) position gets the note
'VAF may be underestimated (primer overlap, primer-trimmed VAF <x>%, DP <n>)' ('... no reads without
primer bases)' when the primer-trimmed DP is 0), with the VAF and
depth of the allele on the primer-trimmed BAM (samtools ampliconclip --soft-clip --both-ends):
SNVs by bcftools mpileup -a AD (v1 Amp mpileup settings, non-indel record), other changes by
read classification over the event (judge.evidence.collect: alt / (alt + ref) reads). The call
keeps the unclipped VAF (v1).
"""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path

from ..variants.annotate import affected_interval


def _bed(path: Path) -> list[tuple[int, int, str]]:
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        f = line.split("\t")
        if len(f) >= 4:
            out.append((int(f[1]) + 1, int(f[2]), f[3]))
    return out


class PositionClasses:
    def __init__(self, primers_bed: Path, inserts_bed: Path):
        self.prim: dict[int, set[str]] = defaultdict(set)
        self.ins: dict[int, set[str]] = defaultdict(set)
        for s, e, name in _bed(primers_bed):
            for p in range(s, e + 1):
                self.prim[p].add(name.split("|")[0])
        for s, e, name in _bed(inserts_bed):
            for p in range(s, e + 1):
                self.ins[p].add(name)

    def cls(self, p: int) -> str:
        pr, ins = self.prim.get(p, set()), self.ins.get(p, set())
        if pr and (ins - pr):
            return "b"
        if pr:
            return "c"
        return "a" if ins else "d"

    def overlaps_primer(self, pos: int, ref: str, alt: str) -> list[str]:
        a, b = affected_interval(pos, ref, alt)
        return sorted({self.cls(p) for p in range(a, b + 1)} & {"b", "c"})


def note_text(vaf: float | None, dp: int) -> str:
    """§84: primer-trimmed DP >= 1 -> VAF and DP; DP 0 -> no reads without primer bases (no list separator
    inside the phrase, §92 draft output rule 2)."""
    if not dp:
        return "VAF may be underestimated (primer overlap, no reads without primer bases)"
    v = "-" if vaf is None else f"{vaf * 100:.2f}%"
    return f"VAF may be underestimated (primer overlap, primer-trimmed VAF {v}, DP {dp})"


def snv_ad(vcf_text: str) -> dict[int, dict[str, int]]:
    """pos -> {allele: AD} of the non-indel records of `bcftools mpileup -a AD -O v`."""
    out = {}
    for ln in vcf_text.splitlines():
        if ln.startswith("#"):
            continue
        f = ln.split("\t")
        if "INDEL" in f[7].split(";"):
            continue
        fmt = f[8].split(":")
        vals = f[9].split(":")[fmt.index("AD")].split(",")
        alleles = [f[3]] + f[4].split(",")
        out[int(f[1])] = {al: int(v) for al, v in zip(alleles, vals, strict=False) if al != "<*>"}
    return out


def alt_softclip(bam, pos: int, alt: str) -> tuple[int, int]:
    """v2.2 registration 3.5: (alt reads, soft-clipped alt reads) of an SNV over the reads of the evidence
    criteria (variants.recount.iter_reads; base at the position)."""
    from ..variants.recount import iter_reads
    from .evidence import _qpos
    n = clipped = 0
    for read in iter_reads(bam, pos, pos):
        q = _qpos(read, pos)
        if q is None or read.query_sequence[q] != alt:
            continue
        n += 1
        if any(op == 4 for op, _ in read.cigartuples or ()):
            clipped += 1
    return n, clipped
