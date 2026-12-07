"""Reference sequence NC_000962.3 (the pinned v1 REFER; DECISIONS §79)."""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path

from ..errors import ResourceError

CHROM = "NC_000962.3"
GENOME_LEN = 4411532
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


@lru_cache(maxsize=4)
def _load(path: str) -> str:
    try:
        lines = Path(path).read_text(encoding="ascii").splitlines()
    except (OSError, UnicodeDecodeError) as exc:
        raise ResourceError(f"cannot read reference {path}: {exc}") from exc
    if not lines or not lines[0].startswith(">"):
        raise ResourceError(f"reference {path}: no FASTA header")
    seq = "".join(line.strip() for line in lines[1:]).upper()
    if len(seq) != GENOME_LEN:
        raise ResourceError(f"reference {path}: length {len(seq)}, expected {GENOME_LEN}")
    return seq


class Genome:
    """1-based access to the reference sequence."""

    def __init__(self, fasta: Path):
        self.path = Path(fasta)
        self.seq = _load(str(self.path))

    def fetch(self, start: int, end: int) -> str:
        """Bases start..end (1-based, inclusive)."""
        if start < 1 or end > GENOME_LEN or end < start - 1:
            raise ValueError(f"reference interval out of range: {start}-{end}")
        return self.seq[start - 1:end]

    def base(self, pos: int) -> str:
        return self.fetch(pos, pos)


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]
