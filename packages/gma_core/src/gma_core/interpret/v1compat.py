"""v1 behaviour kept for comparison with v1 only (not used by the engine's calls).

DECISIONS §79: the MTBC gate of v2 counts Bracken rows by taxonomy ID (the
subtree of taxid 77643 of the Kraken2 database). The 11 S-level labels of the
v1 launchers (§22) stay here for the v1 comparison tests and scripts only.
"""

from __future__ import annotations

from collections.abc import Sequence

from .v1files import BrackenRow

# v1 MTBC gate labels: S-level Bracken names fixed in the v1 launchers
# (gmawgs/gmahyb/gmaamp "MTBC fraction cutoff" block; DECISIONS §22).
V1_MTBC_LABELS = (
    "Mycobacterium tuberculosis",
    "Mycobacterium africanum",
    "Mycobacterium bovis",
    "Mycobacterium canettii",
    "Mycobacterium caprae",
    "Mycobacterium microti",
    "Mycobacterium orygis",
    "Mycobacterium pinnipedii",
    "Mycobacterium mungi",
    "Mycobacterium suricattae",
    "Mycobacterium dassie",
)


def label_mtbc_fraction(rows: Sequence[BrackenRow],
                        labels: Sequence[str] = V1_MTBC_LABELS) -> tuple[float, int]:
    """v1 launcher sum: fraction_total_reads of rows whose name is a label (file order)."""
    label_set = set(labels)
    total = 0.0
    n = 0
    for row in rows:
        if row.name in label_set:
            total += row.fraction
            n += 1
    return total, n
