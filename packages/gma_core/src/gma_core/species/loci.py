"""Locus judgement, panels and WGS (§87-§89; SPEC 4).

1. Competitive alignment: the read pairs of the sample FASTQ against every included allele of every
   locus of the assay (loci_definition.tsv; wgs_only loci for WGS only): minimap2 -ax sr with
   secondary alignments (--secondary=yes -N <n> -p <ratio>).
2. Assignment per read pair: a mate alignment counts when it covers >= species.read_min_aligned_fraction
   of the read at identity >= species.read_min_identity (1 - NM / aligned length); pair score of an
   allele = sum of the AS of its counting mates; the best alleles (highest pair score) give the bucket:
   one species -> that species; several species of one group (group_table.tsv) -> the group; else
   'ambiguous'. Pairs without a counting alignment are not locus reads.
3. Per locus: read pairs and fraction per bucket.
4. Consensus of the dominant species (most pairs among species buckets): its allele with the most best
   hits; the pairs whose best alleles include an allele of that species are aligned to it (minimap2 -ax
   sr) and samtools consensus -m simple gives the consensus (min depth species.consensus_min_depth,
   call fraction species.consensus_call_fraction; deletions kept as '*', insertions marked).
   Region = judgement window (rpoB region V, hsp65 Telenti) x assay covered ranges of the allele
   (Hyb / Amp insert ranges; WGS whole). The consensus inside the region, split at uncovered bases,
   is compared with every included allele of the locus by blastn (one HSP per segment and allele):
   identity = sum identical / sum alignment columns; aligned length ratio = aligned consensus bases /
   region length. Per species its best allele among those with ratio >= species.min_aligned_fraction.
5. Locus result: top identity below the locus identity_threshold -> 'below_threshold'; else the species
   within separation_threshold of the top (and the indistinguishable partners of the top species of
   this locus and scope) -> 'species' (one), 'group' (one group holds them) or 'ambiguous'. No
   consensus or ratio below the minimum -> 'not_assessable'. Thresholds come from loci_definition.tsv.
"""

from __future__ import annotations

import gzip
import os
from collections import Counter, defaultdict
from collections.abc import Callable, Iterator
from dataclasses import dataclass, field
from pathlib import Path

from ..errors import InputError
from .sdb import Allele, Sdb, species_part

AMBIGUOUS = "ambiguous"
SPECIES, GROUP, BELOW, NOT_ASSESSABLE = "species", "group", "below_threshold", "not_assessable"
BLAST_FMT = "qseqid sseqid nident length qstart qend"

Runner = Callable[[list[str], str, Path | None], None]  # argv, log name, stdout path


def assay_scope(assay: str, windowed: bool) -> str:
    """Matrix / indistinguishable scope of an assay: Hyb 'hyb', Amp 'amp', WGS 'window' or 'full'."""
    if assay == "Hyb":
        return "hyb"
    if assay == "Amp":
        return "amp"
    return "window" if windowed else "full"


def loci_for(sdb: Sdb, assay: str) -> list[str]:
    return [n for n, loc in sdb.loci.items() if loc.role != "wgs_only" or assay == "WGS"]


def write_reference(sdb: Sdb, loci: list[str], out: Path) -> dict[str, Allele]:
    """Included alleles of the loci as one FASTA (sequences from loci/<locus>.fasta)."""
    table: dict[str, Allele] = {}
    with out.open("w", encoding="ascii") as h:
        for locus in loci:
            inc = {a.allele_id: a for a in sdb.alleles[locus] if a.include}
            for name, seq in read_fasta(sdb.file(f"loci/{locus}.fasta")):
                if name in inc:
                    h.write(f">{name}\n{seq}\n")
                    table[name] = inc[name]
    return table


def read_fasta(path: Path) -> Iterator[tuple[str, str]]:
    name, parts = None, []
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="ascii") as h:
        for line in h:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].split()[0], []
            elif line:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def minimap2_competitive_argv(
    ref: Path, r1: Path, r2: Path, threads: int, n_secondary: int, secondary_ratio: float
) -> list[str]:
    return [
        "minimap2",
        "-ax",
        "sr",
        "-t",
        str(threads),
        "--secondary=yes",
        "-N",
        str(n_secondary),
        "-p",
        repr(secondary_ratio),
        "--sam-hit-only",
        os.fspath(ref),
        os.fspath(r1),
        os.fspath(r2),
    ]


def minimap2_single_argv(ref: Path, reads: Path, threads: int) -> list[str]:
    """Single-end alignment of the consensus reads (both mates as separate reads) to one allele."""
    return ["minimap2", "-ax", "sr", "-t", str(threads), "--secondary=no", os.fspath(ref), os.fspath(reads)]


@dataclass
class PairHit:
    best: frozenset[str]
    score: int
    seqs: tuple[str, str, str, str]  # seq1, qual1, seq2, qual2 (original read orientation)


@dataclass
class Assignment:
    pairs_total: int = 0
    counts: dict[str, Counter] = field(default_factory=lambda: defaultdict(Counter))  # locus -> bucket
    hits: dict[str, dict[str, PairHit]] = field(default_factory=lambda: defaultdict(dict))  # locus -> qname


def _rc(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def _parse_sam(path: Path) -> Iterator[list[list[str]]]:
    """Records grouped by read name (minimap2 writes the records of a pair together)."""
    group: list[list[str]] = []
    seen: set[str] = set()
    with path.open(encoding="ascii") as h:
        for line in h:
            if line.startswith("@"):
                continue
            f = line.rstrip("\n").split("\t")
            if group and f[0] != group[0][0]:
                if group[0][0] in seen:
                    raise InputError(f"{path}: records of read {group[0][0]} are not together")
                seen.add(group[0][0])
                yield group
                group = []
            group.append(f)
    if group:
        yield group


def _cigar_lengths(cigar: str) -> tuple[int, int, int]:
    """(query length incl. clips, aligned query bases, aligned columns)."""
    qlen = aq = cols = 0
    num = ""
    for ch in cigar:
        if ch.isdigit():
            num += ch
            continue
        n = int(num)
        num = ""
        if ch in "M=X":
            qlen += n
            aq += n
            cols += n
        elif ch == "I":
            qlen += n
            aq += n
            cols += n
        elif ch == "D":
            cols += n
        elif ch in "SH":
            qlen += n
    return qlen, aq, cols


def assign_pairs(
    sam: Path, alleles: dict[str, Allele], sdb: Sdb, assay: str, min_aligned: float, min_identity: float
) -> Assignment:
    out = Assignment()
    for recs in _parse_sam(sam):
        out.pairs_total += 1
        score: dict[str, dict[int, int]] = defaultdict(dict)
        seqs = {1: ("", ""), 2: ("", "")}
        for f in recs:
            flag = int(f[1])
            mate = 1 if flag & 64 else 2
            if not flag & 256 and not flag & 2048:
                seq, qual = f[9], f[10]
                if flag & 16 and seq != "*":
                    seq, qual = _rc(seq), qual[::-1]
                seqs[mate] = (seq, qual)
            if flag & 4 or flag & 2048 or f[2] not in alleles:
                continue
            qlen, aq, cols = _cigar_lengths(f[5])
            tags = {t[:2]: t[5:] for t in f[11:]}
            nm, as_ = int(tags.get("NM", "0")), int(tags.get("AS", "0"))
            if qlen == 0 or aq < min_aligned * qlen or cols == 0 or 1 - nm / cols < min_identity:
                continue
            prev = score[f[2]].get(mate)
            if prev is None or as_ > prev:
                score[f[2]][mate] = as_
        if not score:
            continue
        pair = {a: sum(v.values()) for a, v in score.items()}
        top = max(pair.values())
        best = frozenset(a for a, s in pair.items() if s == top)
        locus = min(alleles[a].locus for a in best)
        best = frozenset(a for a in best if alleles[a].locus == locus)
        species = {alleles[a].taxon for a in best}
        if len(species) == 1:
            bucket = next(iter(species))
        elif len({species_part(t) for t in species}) == 1:
            bucket = species_part(next(iter(species)))  # tie between taxa of one species
        else:
            g = sdb.group_of_all(species, assay)
            bucket = f"group:{g.group_id}" if g else AMBIGUOUS
        out.counts[locus][bucket] += 1
        out.hits[locus][recs[0][0]] = PairHit(best, top, (*seqs[1], *seqs[2]))
    return out


def dominant(hits: dict[str, PairHit], alleles: dict[str, Allele]) -> str | None:
    """Species with the most read pairs whose best alleles include one of its alleles (pairs tied
    between species count for each of them); ties: name order."""
    credit: Counter = Counter()
    for h in hits.values():
        for sp in {alleles[a].taxon for a in h.best}:
            credit[sp] += 1
    if not credit:
        return None
    return sorted(credit.items(), key=lambda x: (-x[1], x[0]))[0][0]


@dataclass
class Consensus:
    allele: Allele
    reads: int
    region: list[tuple[int, int]]
    segments: list[tuple[str, int]]  # (sequence, region positions it covers)
    covered: int


def reference_columns(consensus: str) -> list[tuple[str, str]]:
    """samtools consensus text (-a, --show-del yes, --mark-ins: '+' before every inserted base) ->
    per allele position (1-based order): (base or '*' or 'N', inserted bases after it)."""
    cols: list[tuple[str, str]] = []
    i = 0
    text = consensus.upper()
    while i < len(text):
        if text[i] == "+":
            if cols and i + 1 < len(text):
                b, ins = cols[-1]
                cols[-1] = (b, ins + text[i + 1])
            i += 2
            continue
        cols.append((text[i], ""))
        i += 1
    return cols


def parse_consensus(
    consensus: str, region: list[tuple[int, int]], min_segment: int
) -> tuple[list[tuple[str, int]], int]:
    """Consensus inside the region split at uncovered ('N') positions and region gaps: segments (sequence,
    region positions covered) of at least min_segment bases, and the covered region positions."""
    cols = reference_columns(consensus)
    inreg = {p for s, e in region for p in range(s, e + 1)}
    segs: list[tuple[str, int]] = []
    cur: list[str] = []
    n_pos = covered = 0
    for pos in range(1, len(cols) + 1):
        base, ins = cols[pos - 1]
        if pos not in inreg or base == "N" or (pos - 1) not in inreg:
            if cur or n_pos:
                segs.append(("".join(cur), n_pos))
            cur, n_pos = [], 0
            if pos not in inreg or base == "N":
                continue
        covered += 1
        n_pos += 1
        if base != "*":
            cur.append(base)
        cur.append(ins)
    if cur or n_pos:
        segs.append(("".join(cur), n_pos))
    return [(x, n) for x, n in segs if len(x) >= min_segment], covered


@dataclass(frozen=True)
class SpeciesIdentity:
    species: str
    allele_id: str
    identity: float
    aligned_ratio: float


@dataclass
class LocusResult:
    locus: str
    role: str
    pairs: int
    counts: Counter
    dominant: str | None
    allele: str
    region_length: int
    covered: int
    identities: list[SpeciesIdentity]
    result: str
    taxa: tuple[str, ...]
    reason: str
    consensus_seq: str = ""
    allele_identities: list[SpeciesIdentity] = field(default_factory=list)

    @property
    def top(self) -> SpeciesIdentity | None:
        return self.identities[0] if self.identities else None

    @property
    def separation(self) -> float | None:
        if len(self.identities) < 2:
            return None
        return self.identities[0].identity - self.identities[1].identity


def blast_identities(
    segments: list[tuple[str, int]],
    subject: Path,
    work: Path,
    run: Runner,
    region_length: int,
    alleles: dict[str, Allele],
    min_ratio: float,
) -> tuple[list[SpeciesIdentity], list[SpeciesIdentity]]:
    """(best allele per species, every allele) with aligned length ratio >= min_ratio, best first."""
    q = work / "consensus_segments.fa"
    q.write_text("".join(f">seg{i}\n{s}\n" for i, (s, _) in enumerate(segments)), encoding="ascii")
    out = work / "blast.tsv"
    run(
        [
            "blastn",
            "-task",
            "blastn",
            "-query",
            os.fspath(q),
            "-subject",
            os.fspath(subject),
            "-dust",
            "no",
            "-soft_masking",
            "false",
            "-evalue",
            "1e-5",
            "-max_target_seqs",
            "100000",
            "-max_hsps",
            "1",
            "-outfmt",
            f"6 {BLAST_FMT}",
        ],
        "blastn",
        out,
    )
    agg: dict[str, list[int]] = defaultdict(lambda: [0, 0, 0])
    best: dict[tuple[str, str], tuple[int, int, int]] = {}
    for line in out.read_text(encoding="ascii").splitlines():
        qid, sid, nident, length, qs, qe = line.split("\t")
        key = (qid, sid)
        val = (int(nident), int(length), abs(int(qe) - int(qs)) + 1)
        if key not in best or val > best[key]:
            best[key] = val
    for (_q, sid), (nid, length, span) in sorted(best.items()):
        a = agg[sid]
        a[0] += nid
        a[1] += length
        a[2] += span
    per_species: dict[str, SpeciesIdentity] = {}
    every: list[SpeciesIdentity] = []
    for sid, (nid, length, span) in sorted(agg.items()):
        if sid not in alleles or length == 0:
            continue
        ratio = min(1.0, span / region_length) if region_length else 0.0
        if ratio < min_ratio:
            continue
        ident = 100.0 * nid / length
        al = alleles[sid]
        cand = SpeciesIdentity(al.taxon, sid, ident, ratio)
        every.append(cand)
        cur = per_species.get(al.taxon)
        if cur is None or (cand.identity, cand.aligned_ratio, _neg(cand.allele_id)) > (
            cur.identity,
            cur.aligned_ratio,
            _neg(cur.allele_id),
        ):
            per_species[al.taxon] = cand
    key = lambda x: (-x.identity, -x.aligned_ratio, x.species, x.allele_id)  # noqa: E731
    return sorted(per_species.values(), key=key), sorted(every, key=key)


def _neg(text: str) -> tuple[int, ...]:
    return tuple(-ord(c) for c in text)


def judge_locus(
    sdb: Sdb, assay: str, locus: str, identities: list[SpeciesIdentity]
) -> tuple[str, tuple[str, ...], str]:
    loc = sdb.loci[locus]
    top = identities[0]
    if top.identity < loc.identity_threshold:
        return BELOW, (top.species,), f"top identity {top.identity:.2f} < {loc.identity_threshold:g}"
    scope = assay_scope(assay, loc.windowed)
    close = [x.species for x in identities if top.identity - x.identity < loc.separation_threshold]
    partners = sorted(
        {
            x.species
            for x in identities
            if x.species != top.species and sdb.indistinct(locus, scope, top.species, x.species)
        }
    )
    taxa = tuple(sorted(set(close) | set(partners)))
    if len(taxa) == 1:
        return SPECIES, taxa, "-"
    if len({species_part(t) for t in taxa}) == 1:  # subspecies / variants of one species not separated
        return SPECIES, (species_part(taxa[0]),), f"taxa of one species: {', '.join(taxa)}"
    why = []
    if len(close) > 1:
        why.append(f"separation < {loc.separation_threshold:g} %p")
    if partners:
        why.append(f"indistinguishable at {locus}/{scope}: {', '.join(partners)}")
    g = sdb.group_of_all(set(taxa), assay)
    if g:
        return GROUP, (g.group_id,), ", ".join(why)
    return AMBIGUOUS, taxa, ", ".join(why)


def allowed_species(sdb: Sdb, assay: str, r: LocusResult) -> frozenset[str]:
    """Species a supporting locus allows (§91 locus intersection rules): at or above the locus identity
    threshold and within its separation threshold of the top, plus the indistinguishable partners of the top
    taxon at this locus and scope; species parts of the labels."""
    top = r.top
    if top is None:
        return frozenset()
    loc = sdb.loci[r.locus]
    scope = assay_scope(assay, loc.windowed)
    keep = {
        x.species
        for x in r.identities
        if (loc.identity_threshold is None or x.identity >= loc.identity_threshold)
        and top.identity - x.identity < (loc.separation_threshold or 0.0)
    } | {
        x.species
        for x in r.identities
        if x.species != top.species and sdb.indistinct(r.locus, scope, top.species, x.species)
    }
    return frozenset(species_part(s) for s in keep | {top.species})


def locus_results(
    sdb: Sdb, assay: str, r1: Path, r2: Path, work: Path, threads: int, run: Runner, params: dict
) -> tuple[list[LocusResult], Assignment]:
    loci = loci_for(sdb, assay)
    ref = work / "alleles.fa"
    alleles = write_reference(sdb, loci, ref)
    sam = work / "competitive.sam"
    run(
        minimap2_competitive_argv(
            ref,
            r1,
            r2,
            threads,
            params["species.align_max_secondary"],
            params["species.align_secondary_ratio"],
        ),
        "minimap2_competitive",
        sam,
    )
    asg = assign_pairs(
        sam,
        alleles,
        sdb,
        assay,
        params["species.read_min_aligned_fraction"],
        params["species.read_min_identity"],
    )
    sam.unlink()
    seqs = dict(read_fasta(ref))
    results = []
    for locus in loci:
        loc = sdb.loci[locus]
        counts = asg.counts.get(locus, Counter())
        pairs = sum(counts.values())
        hits = asg.hits.get(locus, {})
        dom = dominant(hits, alleles)
        base = LocusResult(locus, loc.role, pairs, counts, dom, "-", 0, 0, [], NOT_ASSESSABLE, (), "")
        if dom is None:
            base.reason = "no read pairs assigned to a species"
            results.append(base)
            continue
        mine = {q: h for q, h in hits.items() if any(alleles[a].taxon == dom for a in h.best)}
        per_allele = Counter(a for h in mine.values() for a in h.best if alleles[a].taxon == dom)
        chosen = sorted(per_allele.items(), key=lambda x: (-x[1], x[0]))[0][0]
        al = alleles[chosen]
        base.allele = chosen
        region = al.region(assay, loc.windowed)
        rlen = sum(e - s + 1 for s, e in region)
        base.region_length = rlen
        if rlen == 0:
            base.reason = f"allele {chosen}: no {assay} coverage inside the judgement region"
            results.append(base)
            continue
        ldir = work / locus
        ldir.mkdir()
        afa = ldir / "allele.fa"
        afa.write_text(f">{chosen}\n{seqs[chosen]}\n", encoding="ascii")
        fq = ldir / "reads.fq"
        with fq.open("w", encoding="ascii") as h:
            for q in sorted(mine):
                s1, q1, s2, q2 = mine[q].seqs
                for mate, sq, ql in ((1, s1, q1), (2, s2, q2)):
                    if sq and sq != "*":
                        h.write(f"@{q}/{mate}\n{sq}\n+\n{ql}\n")
        lsam = ldir / "consensus.sam"
        run(minimap2_single_argv(afa, fq, threads), "minimap2_consensus", lsam)
        bam = ldir / "consensus.bam"
        run(["samtools", "sort", "-o", os.fspath(bam), os.fspath(lsam)], "samtools_sort", None)
        cfa = ldir / "consensus.fa"
        run(
            [
                "samtools",
                "consensus",
                "-a",
                "-m",
                "simple",
                "-c",
                repr(params["species.consensus_call_fraction"]),
                "-d",
                str(params["species.consensus_min_depth"]),
                "--show-del",
                "yes",
                "--show-ins",
                "yes",
                "--mark-ins",
                "-f",
                "fasta",
                "-l",
                "0",
                "-o",
                os.fspath(cfa),
                os.fspath(bam),
            ],
            "samtools_consensus",
            None,
        )
        cons = "".join(s for _, s in read_fasta(cfa))
        segments, covered = parse_consensus(cons.upper(), region, params["species.min_segment_length"])
        base.covered = covered
        base.consensus_seq = cons
        if not segments:
            base.reason = "no consensus inside the judgement region"
            results.append(base)
            continue
        locus_fa = ldir / "locus_alleles.fa"
        locus_fa.write_text(
            "".join(f">{a}\n{seqs[a]}\n" for a in sorted(alleles) if alleles[a].locus == locus),
            encoding="ascii",
        )
        idents, every = blast_identities(
            segments, locus_fa, ldir, run, rlen, alleles, params["species.min_aligned_fraction"]
        )
        base.identities = idents
        base.allele_identities = every
        if not idents:
            base.reason = (
                f"aligned length ratio below {params['species.min_aligned_fraction']:g} "
                f"(covered {covered}/{rlen})"
            )
            results.append(base)
            continue
        if loc.identity_threshold is None:  # state locus without thresholds (erm41)
            base.result, base.taxa, base.reason = "state", (idents[0].species,), "state locus (no threshold)"
        else:
            base.result, base.taxa, base.reason = judge_locus(sdb, assay, locus, idents)
        results.append(base)
    return results, asg


LOCUS_COLUMNS = [
    "locus",
    "role",
    "read_pairs",
    "dominant",
    "allele",
    "region_length",
    "covered_positions",
    "aligned_ratio",
    "top_species",
    "top_identity",
    "second_species",
    "second_identity",
    "separation",
    "result",
    "taxa",
    "reason",
]


def locus_rows(results: list[LocusResult]) -> list[dict[str, str]]:
    out = []
    for r in results:
        top = r.top
        sec = r.identities[1] if len(r.identities) > 1 else None
        out.append(
            {
                "locus": r.locus,
                "role": r.role,
                "read_pairs": str(r.pairs),
                "dominant": r.dominant or "-",
                "allele": r.allele,
                "region_length": str(r.region_length),
                "covered_positions": str(r.covered),
                "aligned_ratio": f"{top.aligned_ratio:.4f}" if top else "-",
                "top_species": top.species if top else "-",
                "top_identity": f"{top.identity:.3f}" if top else "-",
                "second_species": sec.species if sec else "-",
                "second_identity": f"{sec.identity:.3f}" if sec else "-",
                "separation": f"{r.separation:.3f}" if r.separation is not None else "-",
                "result": r.result,
                "taxa": ";".join(r.taxa) or "-",
                "reason": r.reason or "-",
            }
        )
    return out


def read_rows(results: list[LocusResult]) -> list[dict[str, str]]:
    out = []
    for r in results:
        for bucket, n in sorted(r.counts.items(), key=lambda x: (-x[1], x[0])):
            out.append(
                {
                    "locus": r.locus,
                    "bucket": bucket,
                    "read_pairs": str(n),
                    "fraction": f"{n / r.pairs:.6f}" if r.pairs else "0",
                }
            )
    return out


def identity_rows(results: list[LocusResult], top_n: int = 5) -> list[dict[str, str]]:
    out = []
    for r in results:
        for i, x in enumerate(r.identities[:top_n], start=1):
            out.append(
                {
                    "locus": r.locus,
                    "rank": str(i),
                    "species": x.species,
                    "allele": x.allele_id,
                    "identity": f"{x.identity:.3f}",
                    "aligned_ratio": f"{x.aligned_ratio:.4f}",
                }
            )
    return out


def erm41_state(
    results: list[LocusResult], alleles: dict[str, list[Allele]], min_pairs: int
) -> tuple[str, str]:
    """erm(41) of the WGS erm41 locus: (state full / truncated / absent / not determined, function).
    State = completeness of the consensus allele (truncated = M. massiliense deletion type); function of a
    full gene from consensus nt 28 (T28 functional, C28 non-functional)."""
    r = next((x for x in results if x.locus == "erm41"), None)
    if r is None:
        return "not determined", "-"
    if r.pairs < min_pairs:
        return "absent", "-"
    if r.allele == "-" or not r.consensus_seq:
        return "not determined", "-"
    al = next(a for a in alleles["erm41"] if a.allele_id == r.allele)
    if al.completeness == "truncated":
        return "truncated", "non-functional (truncated)"
    cols = reference_columns(r.consensus_seq)
    nt28 = cols[27][0] if len(cols) >= 28 else "N"
    return "full", {"T": "functional (T28)", "C": "non-functional (C28)"}.get(nt28, "not determined")
