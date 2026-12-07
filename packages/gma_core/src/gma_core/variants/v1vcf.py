"""v1 final VCF records and the components of v1 merge products (fast path).

v1 merge_vcf_Array_v1.2.py (DECISIONS §81 F14) appends an SNV at POS+1 of the previous
record to it (REF and ALT concatenated, INFO of the first record), repeatedly. Each v1
record is decomposed into the alleles that exist in the reads (the recount pileup):
  - SNV (one base each): itself;
  - INDEL-flagged record whose normalised allele is in the pileup: itself;
  - otherwise a merge product: a first record (REF/ALT minus a tail of k bases; SNV or
    indel) and the tail SNVs at POS+1..POS+k, every one an allele of the pileup; the
    smallest k that works is used (one k qualified for every record of gate eb41e56);
  - a multi-allelic first record: the tail went to the last ALT only, so the other ALTs
    are not alleles of the reads ('malformed', dropped; gate 3e87d4e found 4).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from .normalize import Key, left_normalize
from .recount import Site, lookup
from .reference import Genome


@dataclass
class V1Record:
    pos: int
    ref: str
    alts: list[str]
    indel: bool
    dp: int
    dp4: tuple[int, ...]

    @property
    def dp4_vaf(self) -> float:
        tot = sum(self.dp4)
        return (self.dp4[2] + self.dp4[3]) / tot if tot else 0.0


def read_v1_vcf(path: Path) -> list[V1Record]:
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        info = f[7].split(";")
        kv = dict(x.split("=", 1) for x in info if "=" in x)
        dp4 = tuple(int(x) for x in kv.get("DP4", "0,0,0,0").split(","))
        out.append(V1Record(int(f[1]), f[3], f[4].split(","), "INDEL" in info, int(kv.get("DP", 0)),
                            dp4))
    return out


@dataclass
class Decomposed:
    record: str                     # v1 record text POS:REF:ALT (one ALT)
    kind: str                       # SNV / INDEL / MERGE_SNV_CHAIN / MERGE_INDEL_SNV / MALFORMED / ABSENT
    components: list[Key] = field(default_factory=list)


def decompose(rec: V1Record, snv: dict[int, Site], indel: dict[int, list[Site]],
              genome: Genome) -> list[Decomposed]:
    out = []
    for i, alt in enumerate(rec.alts):
        label = f"{rec.pos}:{rec.ref}:{alt}"
        if alt in (".", "*"):
            continue
        if not rec.indel and len(rec.ref) > 1 and len(rec.alts) > 1 and i < len(rec.alts) - 1:
            out.append(Decomposed(label, "MALFORMED"))
            continue
        if len(rec.ref) == len(alt) == 1:
            out.append(Decomposed(label, "SNV", [Key(rec.pos, rec.ref, alt)]))
            continue
        if rec.indel:
            key = left_normalize(rec.pos, rec.ref, alt, genome)
            if key.kind == "INDEL" and lookup(key, Key(rec.pos, rec.ref, alt), snv, indel,
                                              genome).found:
                out.append(Decomposed(label, "INDEL", [key]))
                continue
        found = None
        for k in range(1, min(len(rec.ref), len(alt))):
            r0, a0 = rec.ref[:-k], alt[:-k]
            tail = [(rec.pos + j, rec.ref[len(r0) + j - 1], alt[len(a0) + j - 1]) for j in range(1, k + 1)]
            if any(rb == ab for _, rb, ab in tail):
                continue
            first = left_normalize(rec.pos, r0, a0, genome)
            if first.ref == first.alt:
                continue
            if first.kind == "MNV":
                continue
            if not lookup(first, Key(rec.pos, r0, a0), snv, indel, genome).found:
                continue
            comps = [first]
            ok = True
            for q, rb, ab in tail:
                c = Key(q, rb, ab)
                if not lookup(c, None, snv, indel, genome).found:
                    ok = False
                    break
                comps.append(c)
            if ok:
                found = comps
                break
        if found:
            kind = "MERGE_SNV_CHAIN" if all(c.kind == "SNV" for c in found) else "MERGE_INDEL_SNV"
            out.append(Decomposed(label, kind, found))
            continue
        if not rec.indel and len(rec.ref) == len(alt) and len(alt) > 1:
            comps = [Key(rec.pos + j, rec.ref[j], alt[j]) for j in range(len(alt))
                     if rec.ref[j] != alt[j]]
            out.append(Decomposed(label, "MERGE_SNV_CHAIN", comps))
            continue
        key = left_normalize(rec.pos, rec.ref, alt, genome)
        out.append(Decomposed(label, "ABSENT", [key]))
    return out
