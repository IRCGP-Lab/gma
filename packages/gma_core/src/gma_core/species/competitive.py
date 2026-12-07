"""MTBC-only reads by competitive alignment (v2.1 H1 option 2; PI 11-29 1-2).

For a coinfection candidate (MTBC gate passed while an NTM is rank 1 in Bracken, species.coinfection_rule
on), the read pairs of the v1 BAM over the target regions (WHO gene regions of gma_rdb +- REGION_PAD,
gma_ldb lineage markers +- MARKER_PAD) are aligned again with bwa mem -a (both mates as single-end reads, so
that every hit carries its AS) to one reference: H37Rv plus one gma_sdb genome per species of
coinfection.ntm_reference_species (SELECTION_RULE; the reference folder is named by the list and the chosen
genomes, ensure_reference; PI 11-29 pm 3). Per fragment
(query name) and side (H37Rv contigs 'MTB|...', NTM contigs 'NTM|<species>|...'), the score is the sum over
the mates of the best AS of that side (a mate without an alignment on a side scores 0 there; an NTM copy
too divergent for the bwa seeds gives no alignment):
  MTBC-specific  score(H37Rv) - score(best NTM) > coinfection.min_score_margin
  NTM-specific   score(best NTM) - score(H37Rv) > coinfection.min_score_margin
  ambiguous      otherwise
MTBC-specific loci = target genes (gene_regions body) holding >= 1 MTBC-specific fragment of the v1 BAM.
Fragments at positions of coinfection.homologous_positions (a TSV chrom, start, end, gene, note from
the development evaluation; empty = none) are counted; with coinfection.homologous_positions_action mask
(not the default, PI 11-29 pm) they are never MTBC-specific. The MTBC-only BAM holds the v1
BAM records of the MTBC-specific fragments (the original H37Rv alignments). Values (margin, positions list,
panel) from the development evaluation and the PI; the stage is interpret.coinfection_stages.
"""

from __future__ import annotations

import csv
import fcntl
import gzip
import hashlib
import os
from collections import defaultdict
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

REGION_PAD = 500
MARKER_PAD = 150
MTB_PREFIX, NTM_PREFIX = "MTB|", "NTM|"
PANEL_DEFAULT = (
    "Mycobacterium avium", "Mycobacterium intracellulare", "Mycobacterium abscessus",
    "Mycobacterium kansasii", "Mycobacterium gordonae", "Mycobacterium paragordonae", "Mycobacterium xenopi",
    "Mycobacterium fortuitum", "Mycobacterium malmoense", "Mycobacterium simiae", "Mycobacterium szulgai",
    # PI 11-30 (registration approval): the 19 species of the evaluation extension (registration document 5.4)
    "Mycobacterium algericum", "Mycobacterium arupense", "Mycobacterium attenuatum",
    "Mycobacterium basiliense", "Mycobacterium chelonae", "Mycobacterium colombiense",
    "Mycobacterium decipiens", "Mycobacterium lacus",
    "Mycobacterium lentiflavum", "Mycobacterium mageritense", "Mycobacterium nivoides",
    "Mycobacterium pseudoshottsii", "Mycobacterium riyadhense", "Mycobacterium senegalense",
    "Mycobacterium septicum", "Mycobacterium shinjukuense", "Mycobacterium simulans",
    "Mycobacterium spongiae", "Mycobacterium toneyamaense",
)
PANEL_V20_DEFAULT = PANEL_DEFAULT[:11]  # the list of the engine before the PI 11-30 approval
# H1 tier from the competitive alignment (PI 11-30): the loci count L leaves out the rRNA genes
TIER_EXCLUDED_LOCI = ("rrs", "rrl")


def tier_values(fields: dict[str, str]) -> tuple[float, list[str]]:
    """(r, loci of L) of summarize fields: r = MTBC-specific / (MTBC-specific + NTM-specific) fragments (0
    without either), L = the MTBC-specific loci without TIER_EXCLUDED_LOCI."""
    m, n = int(fields["mtbc_specific_fragments"]), int(fields["ntm_specific_fragments"])
    loci = [g for g in fields["mtbc_specific_loci_list"].split(",") if g not in ("-", *TIER_EXCLUDED_LOCI)]
    return (m / (m + n) if m + n else 0.0), loci


@dataclass(frozen=True)
class PanelRef:
    species: str
    ref_id: str
    path: Path
    sha256: str = ""       # gma_sdb references.tsv genome_sha256 (the MANIFEST SHA-256 of the genome file)
    subspecies: str = ""   # gma_sdb subspecies of the chosen row ('' = species-level row)

    def entry(self) -> str:
        """Record form '<species>|<ref_id>|<genome_sha256>' (stage parameter, coinfection.tsv panel)."""
        return f"{self.species}|{self.ref_id}|{self.sha256}"


# Reference choice per species (PI 11-29 pm 3 1a; registration document 3.8): among the gma_sdb references.tsv
# rows whose species is the listed name (no synonyms), the row without a subspecies, else the nominate
# subspecies ('subsp. <epithet>'), else any row; within that tier type before non-type, Complete >
# Chromosome > Scaffold > Contig, no 'fragmented_assembly' qc flag, fewer contigs (genome FASTA records),
# then ref_id. MTBC species (rows with ref_status mtbc_reference) are refused.
SELECTION_RULE = "v2.1-1"
LEVEL_ORDER = ("Complete", "Chromosome", "Scaffold", "Contig")
STATUS_ORDER = ("type", "non_type_reference")


def _contigs(path: Path) -> int:
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as h:
        return sum(1 for line in h if line.startswith(">"))


def _tier(row: dict[str, str]) -> int:
    sub = row["subspecies"]
    if not sub:
        return 0
    return 1 if sub == f"subsp. {row['species'].split()[-1]}" else 2


def _rank(row: dict[str, str]) -> tuple[int, int, int, int]:
    def pos(value: str, order: tuple[str, ...]) -> int:
        return order.index(value) if value in order else len(order)

    flags = {f.strip() for f in row.get("qc_flags", "").split(",")}
    return (_tier(row), pos(row["ref_status"], STATUS_ORDER), pos(row["assembly_level"], LEVEL_ORDER),
            int("fragmented_assembly" in flags))


def choose_reference(rows: list[dict[str, str]], sdb_root: Path) -> dict[str, str]:
    """The row of one species by SELECTION_RULE (rows: its references.tsv rows, at least one)."""
    best = min(_rank(r) for r in rows)
    tied = [r for r in rows if _rank(r) == best]
    if len(tied) == 1:
        return tied[0]
    return min(tied, key=lambda r: (_contigs(sdb_root / r["genome_path"]), r["ref_id"]))


def panel_references(sdb_root: Path, species: list[str]) -> list[PanelRef]:
    """One gma_sdb genome per listed species (SELECTION_RULE). ValueError: a name without a references.tsv
    row, an MTBC species or a name listed twice."""
    with (sdb_root / "references.tsv").open(encoding="utf-8", newline="") as h:
        rows = list(csv.DictReader(h, delimiter="\t"))
    out = []
    for sp in species:
        cand = [r for r in rows if r["species"] == sp]
        if not cand:
            raise ValueError(f"coinfection.ntm_reference_species: {sp} has no gma_sdb reference")
        if any(r["ref_status"] == "mtbc_reference" for r in cand):
            raise ValueError(f"coinfection.ntm_reference_species: {sp} is an MTBC species (H37Rv is the MTBC "
                             "side of the competitive alignment)")
        if sp in [r.species for r in out]:
            raise ValueError(f"coinfection.ntm_reference_species: {sp} listed twice")
        pick = choose_reference(cand, sdb_root)
        out.append(PanelRef(sp, pick["ref_id"], sdb_root / pick["genome_path"], pick["genome_sha256"],
                            pick["subspecies"]))
    return out


def _fasta_records(path: Path):
    opener = gzip.open if str(path).endswith(".gz") else open
    name, seq = None, []
    with opener(path, "rt", encoding="utf-8") as h:
        for line in h:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            elif line:
                seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def write_reference(h37rv: Path, panel: list[PanelRef], out: Path) -> str:
    """Combined FASTA (H37Rv 'MTB|<contig>', NTM 'NTM|<species with _>|<ref_id>|<contig>'); returns its
    SHA-256."""
    tmp = out.with_suffix(".tmp")
    with tmp.open("w", encoding="utf-8") as w:
        for name, seq in _fasta_records(h37rv):
            w.write(f">{MTB_PREFIX}{name}\n")
            for i in range(0, len(seq), 80):
                w.write(seq[i:i + 80] + "\n")
        for ref in panel:
            for name, seq in _fasta_records(ref.path):
                w.write(f">{NTM_PREFIX}{ref.species.replace(' ', '_')}|{ref.ref_id}|{name}\n")
                for i in range(0, len(seq), 80):
                    w.write(seq[i:i + 80] + "\n")
    os.replace(tmp, out)
    return _sha256_file(out)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def reference_key_text(h37rv_sha256: str, panel: list[PanelRef]) -> str:
    """What the combined reference is made of (H37Rv file SHA-256, then per listed species in list order:
    species, ref_id, genome SHA-256; the selection rule). Its SHA-256 names the reference folder."""
    lines = [f"selection_rule\t{SELECTION_RULE}", f"MTB\tH37Rv\t-\t{h37rv_sha256}"]
    lines += [f"NTM\t{r.species}\t{r.ref_id}\t{r.sha256}" for r in panel]
    return "".join(x + "\n" for x in lines)


KEY_LENGTH = 16  # hex digits of the folder name


@dataclass(frozen=True)
class BuiltReference:
    fasta: Path
    sha256: str    # SHA-256 of the combined FASTA
    key: str       # folder name: the first KEY_LENGTH hex digits of SHA-256(reference_key_text)


def ensure_reference(root: Path, h37rv: Path, panel: list[PanelRef],
                     run: Callable[[list, str], None]) -> BuiltReference:
    """Build the combined reference and its bwa index once per content (PI 11-29 pm 3 1b): the folder
    root/<key> is named by the reference list and the chosen genomes, so another list in the same output
    folder builds its own index and an equal list reuses it (file lock; later samples reuse it). The folder
    holds panel.tsv (reference_key_text) and competitive.done (SHA-256 of the FASTA, written last)."""
    text = reference_key_text(_sha256_file(h37rv), panel)
    key = hashlib.sha256(text.encode("utf-8")).hexdigest()[:KEY_LENGTH]
    folder = root / key
    folder.mkdir(parents=True, exist_ok=True)
    fa = folder / "competitive.fa"
    done = folder / "competitive.done"
    listed = folder / "panel.tsv"
    with (folder / ".lock").open("w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        try:
            if done.is_file() and listed.is_file() and listed.read_text(encoding="utf-8") != text:
                raise ValueError(f"{folder}: panel.tsv differs from the reference list of this run")
            if not done.is_file():
                listed.write_text(text, encoding="utf-8")
                sha = write_reference(h37rv, panel, fa)
                run(["bwa", "index", fa], "bwa_index")
                done.write_text(sha + "\n", encoding="utf-8")
        finally:
            fcntl.flock(lock, fcntl.LOCK_UN)
    return BuiltReference(fa, done.read_text(encoding="utf-8").strip(), key)


def ensure_h37rv_index(root: Path, h37rv: Path, run: Callable[[list, str], None]) -> Path:
    """H37Rv alone (contig names unchanged) with its bwa index, once per output folder and H37Rv file
    (root/h37rv_<SHA-256 prefix>; file lock): the alignment of the v1 filtered reads of a competitive
    candidate that has no v1 BAM (PI 11-30; interpret of a sample below the v1 MTBC gate)."""
    sha = _sha256_file(h37rv)
    folder = root / f"h37rv_{sha[:KEY_LENGTH]}"
    folder.mkdir(parents=True, exist_ok=True)
    fa, done = folder / "h37rv.fa", folder / "h37rv.done"
    with (folder / ".lock").open("w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        try:
            if not done.is_file():
                tmp = fa.with_suffix(".tmp")
                tmp.write_bytes(h37rv.read_bytes())
                os.replace(tmp, fa)
                run(["bwa", "index", fa], "bwa_index_h37rv")
                done.write_text(sha + "\n", encoding="utf-8")
        finally:
            fcntl.flock(lock, fcntl.LOCK_UN)
    return fa


def regions_bed(gene_regions: Path, marker_positions: list[int], out: Path) -> list[tuple[str, int, int]]:
    """Target regions: gene_regions.tsv body and upstream rows +- REGION_PAD, markers +- MARKER_PAD (BED)."""
    iv: list[tuple[int, int]] = []
    genes: list[tuple[str, int, int]] = []
    with gene_regions.open(encoding="utf-8", newline="") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            a, b = int(r["left"]), int(r["right"])
            genes.append((r["gene"], a, b))
            iv.append((max(1, a - REGION_PAD), b + REGION_PAD))
    iv += [(max(1, p - MARKER_PAD), p + MARKER_PAD) for p in marker_positions]
    merged: list[list[int]] = []
    for a, b in sorted(iv):
        if merged and a <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    out.write_text("".join(f"NC_000962.3\t{a - 1}\t{b}\n" for a, b in merged), encoding="utf-8")
    return genes


def extract_argv(bam: Path, bed: Path, out_bam: Path, threads: int) -> list:
    return ["samtools", "view", "--no-PG", "-b", "-F", "0xF04", "-@", str(threads), "-L", bed, "-o", out_bam,
            bam]  # no @PG with the output folder and threads in the MTBC-only BAM (determinism check 11-30)


def fastq_argv(sub_bam: Path, r1: Path, r2: Path, single: Path, other: Path) -> list:
    """Reads by name (samtools collate then fastq): pairs to r1 / r2, a mate whose partner is outside the
    regions to single, unpaired reads to other (all are classified; single-end names <query>#1)."""
    return ["samtools", "fastq", "-n", "-1", r1, "-2", r2, "-s", single, "-0", other, sub_bam]


def collate_argv(sub_bam: Path, out: Path, threads: int) -> list:
    return ["samtools", "collate", "-@", str(threads), "-o", out, sub_bam]


def single_end_fastq(parts: list[tuple[int, Path]], out: Path) -> int:
    """Every read as a single-end read named <query>#<mate> (bwa mem -a reports every hit with its AS for
    single-end reads; with pairs it keeps the secondary hits back). parts: (mate, FASTQ); a missing file is
    skipped. Returns the number of reads."""
    n = 0
    with out.open("w", encoding="utf-8") as w:
        for mate, path in parts:
            if not path.is_file():
                continue
            with path.open(encoding="utf-8") as h:
                while True:
                    head = h.readline()
                    if not head:
                        break
                    seq, plus, qual = h.readline(), h.readline(), h.readline()
                    name = head[1:].split()[0]
                    if name.endswith(("/1", "/2")):
                        name = name[:-2]
                    w.write(f"@{name}#{mate}\n{seq}{plus}{qual}")
                    n += 1
    return n


BWA_K = 160000000  # bases per batch whatever -t (as upstream.BWA_K): same output for any thread count


def align_argv(fa: Path, reads: Path, threads: int) -> list:
    return ["bwa", "mem", "-a", "-v", "1", "-K", str(BWA_K), "-t", str(threads), fa, reads]


@dataclass
class Classification:
    labels: dict[str, str]          # query name -> mtbc / ntm / ambiguous
    scores: dict[str, tuple[int, int, str]]  # query name -> (H37Rv score, best NTM score, best NTM species)


def classify(sam: Path, margin: float) -> Classification:
    """Fragment sides by the best AS per mate and side (module text)."""
    best: dict[tuple[str, int], dict[str, int]] = defaultdict(dict)  # (qname, mate) -> side -> best AS
    with sam.open(encoding="utf-8") as h:
        for line in h:
            if line.startswith("@"):
                continue
            f = line.split("\t", 12)
            flag = int(f[1])
            if flag & 0x4:
                continue
            q, _, m = f[0].rpartition("#")
            if not q:
                q, m = f[0], "1" if flag & 0x40 else "2"
            mate = int(m) if m in ("1", "2") else 1
            contig = f[2]
            side = "MTB" if contig.startswith(MTB_PREFIX) else contig.split("|")[1] if contig.startswith(
                NTM_PREFIX) else None
            if side is None:
                continue
            tags = f[11:]  # every optional field (the last split holds the rest)
            as_tag = next((t for x in tags for t in x.rstrip("\n").split("\t") if t.startswith("AS:i:")),
                          None)
            if as_tag is None:
                continue
            score = int(as_tag[5:])
            d = best[(q, mate)]
            if score > d.get(side, -1):
                d[side] = score
    per_q: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for (q, _mate), d in best.items():
        for side, s in d.items():
            per_q[q][side] += s
    labels, scores = {}, {}
    for q in sorted(per_q):
        d = per_q[q]
        mtb = d.get("MTB", 0)
        ntm_side, ntm = max(((k, v) for k, v in d.items() if k != "MTB"), key=lambda kv: (kv[1], kv[0]),
                            default=("-", 0))
        scores[q] = (mtb, ntm, ntm_side.replace("_", " "))
        labels[q] = "mtbc" if mtb - ntm > margin else "ntm" if ntm - mtb > margin else "ambiguous"
    return Classification(labels, scores)


def read_positions(path: Path | None) -> list[tuple[int, int, str]]:
    """coinfection.homologous_positions TSV (chrom, start, end, gene, note; 1-based closed)."""
    if path is None or str(path) in ("", "-"):
        return []
    out = []
    with Path(path).open(encoding="utf-8", newline="") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            out.append((int(r["start"]), int(r["end"]), r.get("gene", "-")))
    return out


def fragment_spans(sub_bam: Path) -> dict[str, list[tuple[int, int]]]:
    """Query name -> reference spans (1-based closed) of its v1 BAM records."""
    import pysam

    spans: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with pysam.AlignmentFile(str(sub_bam)) as bam:
        for r in bam.fetch(until_eof=True):
            if r.is_unmapped or r.reference_end is None:
                continue
            spans[r.query_name].append((r.reference_start + 1, r.reference_end))
    return spans


def summarize(cls: Classification, spans: dict[str, list[tuple[int, int]]], genes: list[tuple[str, int, int]],
              listed: list[tuple[int, int, str]], mask: bool = False) -> tuple[dict[str, str], set[str]]:
    """(fields, MTBC-specific query names). listed: coinfection.homologous_positions; MTBC-specific fragments
    there are counted (listed_position_mtbc_fragments) and, with mask (action 'mask'), removed."""
    def hits(sp: list[tuple[int, int]], iv: list[tuple[int, int, str]]) -> bool:
        return any(a <= y and x <= b for a, b in sp for x, y, _ in iv)

    keep, n_listed = set(), 0
    counts = {"mtbc": 0, "ntm": 0, "ambiguous": 0}
    for q, lab in cls.labels.items():
        counts[lab] += 1
        if lab == "mtbc":
            at = bool(listed) and hits(spans.get(q, []), listed)
            n_listed += at
            if not (at and mask):
                keep.add(q)
    loci = sorted({g for q in keep for g, a, b in genes for x, y in spans.get(q, []) if x <= b and a <= y})
    fields = {"fragments_classified": str(len(cls.labels)), "mtbc_specific_fragments": str(len(keep)),
              "ntm_specific_fragments": str(counts["ntm"]), "ambiguous_fragments": str(counts["ambiguous"]),
              "listed_position_mtbc_fragments": str(n_listed),
              "masked_mtbc_fragments": str(n_listed if mask else 0), "mtbc_specific_loci": str(len(loci)),
              "mtbc_specific_loci_list": ",".join(loci) or "-"}
    return fields, keep
