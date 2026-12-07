"""WGS second round helpers (§89).

(a) Reads that the first Kraken2 run (standard database) put in the Mycobacteriaceae subtree (NCBI taxid
    1762 of that database's taxo.k2d) are classified with the gma_sdb Kraken2 database and Bracken
    (species level, the Bracken read length closest below the mean read length). The per-read output of
    the first run is the v1 file 8_Kraken2/<s>.kraken when v1 kept it; otherwise the engine runs Kraken2
    with the v1 options on the same filtered FASTQ.
(c) ANI: SKESA assembly of the filtered reads and skani dist against the gma_sdb genomes with
    ani_use=yes; the assembly, its statistics and the skani output are a cache outside the determined
    outputs (cache/species_ani/<sample>/), keyed by the inputs and parameters.
"""

from __future__ import annotations

import gzip
import os
import re
from collections.abc import Iterator
from pathlib import Path

from ..errors import InputError

FAMILY_TAXID = 1762
_TAXID = re.compile(r"\(taxid (\d+)\)$")


def kraken_line_taxid(field: str) -> str:
    """Taxid of a Kraken2 per-read output column 3 ('name (taxid N)' with --use-names, or 'N')."""
    m = _TAXID.search(field)
    return m.group(1) if m else field.strip()


def read_name(header: str) -> str:
    name = header[1:].split()[0] if header.startswith("@") else header.split()[0]
    return name[:-2] if name.endswith(("/1", "/2")) else name


def family_read_ids(kraken_out: Path, family: frozenset[str]) -> set[str]:
    ids = set()
    opener = gzip.open if kraken_out.suffix == ".gz" else open
    with opener(kraken_out, "rt", encoding="utf-8") as h:
        for lineno, line in enumerate(h, start=1):
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                raise InputError(f"malformed Kraken2 per-read output: {kraken_out}:{lineno}")
            if f[0] == "C" and kraken_line_taxid(f[2]) in family:
                ids.add(read_name(f[1]))
    return ids


def _fastq(path: Path) -> Iterator[tuple[str, str, str, str]]:
    with gzip.open(path, "rt", encoding="ascii") as h:
        while True:
            head = h.readline()
            if not head:
                return
            seq, plus, qual = h.readline(), h.readline(), h.readline()
            if not head.startswith("@") or not plus.startswith("+") or not qual:
                raise InputError(f"malformed FASTQ record in {path}")
            yield head.rstrip("\n"), seq.rstrip("\n"), plus.rstrip("\n"), qual.rstrip("\n")


def subset_pairs(r1: Path, r2: Path, ids: set[str], out1: Path, out2: Path) -> tuple[int, float]:
    """Write the pairs whose name is in ids (input order). Returns (pairs, mean read length)."""
    n = 0
    total = 0
    reads = 0
    with (
        gzip.open(out1, "wt", encoding="ascii", compresslevel=1) as o1,
        gzip.open(out2, "wt", encoding="ascii", compresslevel=1) as o2,
    ):
        for a, b in zip(_fastq(r1), _fastq(r2), strict=True):
            na = read_name(a[0])
            if na != read_name(b[0]):
                raise InputError(f"FASTQ mates out of order: {na} / {read_name(b[0])}")
            if na in ids:
                o1.write("\n".join(a) + "\n")
                o2.write("\n".join(b) + "\n")
                n += 1
                total += len(a[1]) + len(b[1])
                reads += 2
    return n, (total / reads if reads else 0.0)


def bracken_length(mean_length: float, available: tuple[int, ...]) -> int:
    below = [x for x in available if x <= mean_length]
    return max(below) if below else min(available)


def kraken2_argv(db: Path, threads: int, r1: Path, r2: Path, report: Path, output: Path | str) -> list[str]:
    """v1 Kraken2 options (kraken.kraken2_argv) with memory mapping."""
    return [
        "kraken2",
        "--db",
        os.fspath(db),
        "--memory-mapping",
        "--paired",
        "--threads",
        str(threads),
        "--minimum-base-quality",
        "1",
        "--minimum-hit-groups",
        "3",
        "--report-minimizer-data",
        "--report",
        os.fspath(report),
        "--output",
        os.fspath(output),
        "--use-names",
        os.fspath(r1),
        os.fspath(r2),
    ]


def skesa_argv(r1: Path, r2: Path, threads: int, memory_gb: int, out: Path) -> list[str]:
    return [
        "skesa",
        "--reads",
        f"{os.fspath(r1)},{os.fspath(r2)}",
        "--use_paired_ends",
        "--cores",
        str(threads),
        "--memory",
        str(memory_gb),
        "--contigs_out",
        os.fspath(out),
    ]


def skani_argv(query: Path, ref_list: Path, threads: int, out: Path) -> list[str]:
    return [
        "skani",
        "dist",
        "-q",
        os.fspath(query),
        "--rl",
        os.fspath(ref_list),
        "-t",
        str(threads),
        "-o",
        os.fspath(out),
    ]


def assembly_stats(contigs: Path) -> dict[str, str]:
    lengths = []
    cur = 0
    with contigs.open(encoding="ascii") as h:
        for line in h:
            if line.startswith(">"):
                if cur:
                    lengths.append(cur)
                cur = 0
            else:
                cur += len(line.strip())
    if cur:
        lengths.append(cur)
    lengths.sort(reverse=True)
    total = sum(lengths)
    acc, n50 = 0, 0
    for x in lengths:
        acc += x
        if acc * 2 >= total:
            n50 = x
            break
    return {
        "contigs": str(len(lengths)),
        "total_length": str(total),
        "n50": str(n50),
        "largest": str(lengths[0] if lengths else 0),
    }


def parse_skani(path: Path, refs: dict[str, dict[str, str]]) -> list[dict[str, str]]:
    """skani dist output -> rows (ref_id, species, subspecies, ani, af_ref, af_query) sorted by ANI (then
    aligned fraction, ref_id). refs: genome file name -> references.tsv row."""
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines:
        return []
    head = lines[0].split("\t")
    try:
        i_ref, i_ani = head.index("Ref_file"), head.index("ANI")
        i_afr, i_afq = head.index("Align_fraction_ref"), head.index("Align_fraction_query")
    except ValueError as exc:
        raise InputError(f"unexpected skani header in {path}: {head}") from exc
    rows = []
    for line in lines[1:]:
        f = line.split("\t")
        ref = refs.get(Path(f[i_ref]).name)
        if ref is None:
            raise InputError(f"skani reference not in gma_sdb references.tsv: {f[i_ref]}")
        rows.append(
            {
                "ref_id": ref["ref_id"],
                "species": ref["species"],
                "subspecies": ref["subspecies"],
                "ani": f"{float(f[i_ani]):.2f}",
                "af_ref": f"{float(f[i_afr]):.2f}",
                "af_query": f"{float(f[i_afq]):.2f}",
            }
        )
    rows.sort(key=lambda r: (-float(r["ani"]), -float(r["af_query"]), r["ref_id"]))
    return rows
