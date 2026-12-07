"""WHO v3 gene models and regions.

Ported from the GMA database build v2db/annot/who_regions.py (W3/W5/W7 helpers). The
source table is gma_rdb regions/gene_regions.tsv (the 74 genes of Annex B
Gene_Coordinates with strand; upstream segments 'a-b' as distances from the first
coding/transcript base, several separated by ';', possibly written high-low).
Coordinates are 1-based inclusive on NC_000962.3; dnaA upstream wraps to the
genome end.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

from ..errors import ResourceError
from .reference import GENOME_LEN


@dataclass(frozen=True)
class Gene:
    gene: str
    locus_tag: str
    strand: str
    left: int
    right: int
    upstream: tuple[tuple[int, int], ...] = field(default_factory=tuple)
    is_rna: bool = False

    @property
    def start_codon(self) -> int:
        return self.left if self.strand == "+" else self.right

    def g(self, tok: str | int) -> int:
        """Genomic coordinate of an HGVS c./n. position token ('123', '-45', '*12')."""
        tok = str(tok)
        if tok.startswith("*"):
            n = int(tok[1:])
            pos = self.right + n if self.strand == "+" else self.left - n
        else:
            n = int(tok)
            if n == 0:
                raise ValueError("position 0 does not exist in HGVS")
            if self.strand == "+":
                pos = self.left + n - 1 if n > 0 else self.left + n
            else:
                pos = self.right - n + 1 if n > 0 else self.right - n
        if pos < 1:
            pos += GENOME_LEN
        elif pos > GENOME_LEN:
            pos -= GENOME_LEN
        return pos

    def upstream_intervals(self) -> list[tuple[int, int]]:
        out = []
        for dmin, dmax in self.upstream:
            if self.strand == "+":
                a, b = self.left - dmax, self.left - dmin
            else:
                a, b = self.right + dmin, self.right + dmax
            if a < 1 and b < 1:
                out.append((a + GENOME_LEN, b + GENOME_LEN))
            elif a < 1:
                out.append((a + GENOME_LEN, GENOME_LEN))
                out.append((1, b))
            else:
                out.append((a, b))
        return out

    def intervals(self) -> list[tuple[int, int, str]]:
        """[(start, end, part)] with part 'body' or 'upstream'."""
        return [(self.left, self.right, "body")] + [(a, b, "upstream")
                                                     for a, b in self.upstream_intervals()]


def parse_upstream(text: str) -> tuple[tuple[int, int], ...]:
    segs = []
    for seg in str(text).split(";"):
        seg = seg.strip()
        if not seg:
            continue
        a, b = (int(x) for x in seg.split("-"))
        segs.append((min(a, b), max(a, b)))
    return tuple(segs)


class GeneModels:
    def __init__(self, gene_regions: Path):
        self.path = Path(gene_regions)
        self.genes = _load(str(self.path))
        self.by_lt = {g.locus_tag: g for g in self.genes.values()}

    def regions_overlapping(self, start: int, end: int) -> list[tuple[Gene, str]]:
        """WHO genes whose body or upstream segment overlaps [start, end]: [(Gene, part)]."""
        hits = []
        for g in self.genes.values():
            parts = [p for a, b, p in g.intervals() if a <= end and start <= b]
            if parts:
                hits.append((g, "body" if "body" in parts else "upstream"))
        return hits

    def codons_of(self, pos: int) -> list[tuple[Gene, int]]:
        """[(Gene, codon index from 0)] for WHO protein-coding genes whose body contains pos."""
        out = []
        for g in self.genes.values():
            if g.is_rna or not (g.left <= pos <= g.right):
                continue
            k = (pos - g.left) // 3 if g.strand == "+" else (g.right - pos) // 3
            out.append((g, k))
        return out


@lru_cache(maxsize=4)
def _load(path: str) -> dict[str, Gene]:
    try:
        with open(path, encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
    except OSError as exc:
        raise ResourceError(f"cannot read {path}: {exc}") from exc
    genes = {}
    for r in rows:
        genes[r["gene"]] = Gene(gene=r["gene"], locus_tag=r["locus_tag"], strand=r["strand"],
                                left=int(r["left"]), right=int(r["right"]),
                                upstream=parse_upstream(r["upstream_regions_who"]),
                                is_rna=r["is_rna"] == "yes")
    if not genes:
        raise ResourceError(f"{path}: no genes")
    return genes
