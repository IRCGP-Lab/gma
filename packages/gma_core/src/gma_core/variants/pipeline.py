"""Fast path of one sample: v1 calls -> normalised, recounted, codon-merged, annotated records.

Scope: v1 final VCF records whose affected interval overlaps a WHO gene region (body or
upstream segment, gma_rdb regions/gene_regions.tsv) or a row of the assay's
regions/drug_assessability_<assay>_whov3_tbp_lit.tsv (literature regions). Steps:
  1. recount (+-5 kb windows) at every position of the in-scope v1 records
  2. v1 records -> components (v1 merge products decomposed)
  3. components normalised (bcftools norm -m- + positional trimming)
  4. allele counts and alt fragments per component
  5. same-codon variants by haplotype counting (§84, variants.haplotype): every
     recorded non-reference haplotype of a codon group is one record (SNV or merged change)
     with fragment counts; fewer spanning fragments than
     variants.codon_haplotype_min_spanning_fragments -> per-position SNVs with the note
     'Phase not resolved'; an alt seen at its position in at least 4 fragments but in no haplotype
     with 4 is also reported per position with 'Phase not resolved'. The v2db rule that split
     silent codon merges back into SNVs is removed (§84).
  6. SnpEff + selection layer; same-codon merged changes named c.<start>_<end>del<ref>ins<alt> (§85)
     with the protein text from the reference codon (annotate.codon_nomenclature, §84); other synonymous
     multi-base HGVS.p 'p.<n>' rewritten from the reference codon (fix_synonymous_mnp); csq on the
     record components in rounds (csq_rounds: the
     haplotypes of one codon group, two alleles at one position and overlapping records in
     separate rounds, so that each round is one haplotype); CSQ_check
     (N/A for 'Phase not resolved' SNVs and downstream of a frameshift or in-frame indel of the
     same gene; §83)
Rows: one per record, sorted by position. Haplotype records carry fragment counts (depth =
spanning fragments, AD = haplotype fragments, ADF/ADR = its reads by strand); other records the
recount counts (merged v1 records do not occur any more: their components are codon groups).
mnv: '-' / haplotype:snv / haplotype:merged / nearby:single / nearby:merged (v2.1 E4: nearby variants
with an indel, haplotype.nearby_records) / phase_not_resolved[:haplotypes_below_floor] (§84
fallbacks); mnv_phase: haplotype window and fragments/spanning; codon_group: '<locus_tag>:<codon>'
('<locus_tag>:<first>-<last>' for a nearby group); window: evidence-criteria window. A nearby merged
change of more than one base that is not an anchored indel is named as a same-codon merged change
(codon_nomenclature: c.<start>_<end>del<ref>ins<alt>; the protein text from the reference codon only
inside one codon); one that normalises to an SNV or an anchored indel keeps the SnpEff name; csq
annotates the merged allele itself (csq_parts).
F13 option D (§85, WGS / Hyb): with Inputs.candidates (pileup stage recall), the candidate records are
decomposed with the v1 records; their components that are components of v1 records count as v1;
the others ('recall') are kept unless they overlap a v1 component or share a codon with a v1 SNV
component (decomposition row kind RECALL_EXCLUDED), so that every record is either v1 or recall.
source: 'v1' / 'recall' (every component from the recall only); the judgement keeps a recall record
only as an option D R.
"""

from __future__ import annotations

import csv
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import pysam

from . import annotate as an
from . import recount as rc
from .genes import GeneModels
from .haplotype import NEARBY_MERGED, HaplotypeThresholds, Record, codon_records
from .normalize import Key, bcftools_normalize
from .reference import Genome
from .v1vcf import decompose, read_v1_vcf

TABLE_COLUMNS = [
    "pos", "ref", "alt", "kind", "components", "v1_records", "v1_record_kinds", "depth", "ad_ref",
    "ad_alt", "adf_alt", "adr_alt", "allele_vaf", "alt_fragments", "v1_dp4_vaf", "mnv",
    "mnv_phase", "note", "codon_group", "window", "gene", "locus_tag", "who_region", "effect",
    "hgvs_c", "hgvs_p", "name",
    "is_lof", "is_silent", "lof_excluded", "other_names", "csq_check", "csq_detail", "ann", "source",
]
DECOMP_COLUMNS = ["v1_record", "kind", "components"]


@dataclass(frozen=True)
class Inputs:
    v1_vcf: Path
    bam: Path
    reference: Path
    gene_regions: Path
    tbp_lit_regions: Path
    snpeff_config: Path
    gff_gz: Path
    candidates: Path | None = None  # option D candidates of the pileup stage recall (§85)


def scope_intervals(genes: GeneModels, tbp_lit_regions: Path) -> list[tuple[int, int]]:
    out = [(a, b) for g in genes.genes.values() for a, b, _ in g.intervals()]
    with tbp_lit_regions.open(encoding="utf-8", newline="") as h:
        out += [(int(r["start"]), int(r["end"])) for r in csv.DictReader(h, delimiter="\t")]
    return sorted(set(out))


def _overlaps(a: int, b: int, scope: list[tuple[int, int]]) -> bool:
    return any(s <= b and a <= e for s, e in scope)


def _fmt(x: float) -> str:
    return f"{x:.4f}"


def run(inp: Inputs, work: Path, max_depth: int, hap: HaplotypeThresholds,
        runner: Callable[[list, str, Path | None], None]) -> tuple[str, str]:
    """Return (variants table text, decomposition table text)."""
    genome = Genome(inp.reference)
    genes = GeneModels(inp.gene_regions)
    scope = scope_intervals(genes, inp.tbp_lit_regions)
    recs = [r for r in read_v1_vcf(inp.v1_vcf) if _overlaps(r.pos, r.pos + len(r.ref), scope)]
    cands = [] if inp.candidates is None else [
        r for r in read_v1_vcf(inp.candidates) if _overlaps(r.pos, r.pos + len(r.ref), scope)]
    work.mkdir(parents=True, exist_ok=True)
    targets = sorted({p for r in recs + cands for p in range(r.pos, r.pos + len(r.ref))})
    if targets:
        (work / "targets.tsv").write_text(rc.regions_text((p, p) for p in targets))
        (work / "windows.tsv").write_text(rc.regions_text(rc.windows((p, p) for p in targets)))
        runner(rc.recount_argv(max_depth, inp.reference, work / "windows.tsv", work / "p.bcf",
                               inp.bam), "recount_mpileup", None)
        runner(rc.view_targets_argv(work / "p.bcf", work / "targets.tsv", work / "t.vcf"),
               "recount_view", None)
        snv, indel = rc.parse_pileup(work / "t.vcf")
    else:
        snv, indel = {}, {}
    decomp_rows, comp_source = [], {}
    raw_comps = []
    origin: dict[Key, set[str]] = {}
    for src, rr in (("v1", recs), ("recall", cands)):
        for r in rr:
            for d in decompose(r, snv, indel, genome):
                label, kind = ((d.record, d.kind) if src == "v1"
                               else (f"recall:{d.record}", f"RECALL_{d.kind}"))
                decomp_rows.append([label, kind, ";".join(c.text() for c in d.components) or "-"])
                if d.kind in ("MALFORMED", "ABSENT"):
                    continue
                for c in d.components:
                    comp_source.setdefault(c, []).append((label, kind, r.dp4_vaf))
                    origin.setdefault(c, set()).add(src)
                    raw_comps.append(c)
    uniq = sorted(set(raw_comps), key=lambda k: (k.pos, k.ref, k.alt))
    normed = bcftools_normalize([(f"c{i}", k.pos, k.ref, k.alt) for i, k in enumerate(uniq)],
                                genome, work / "norm", runner) if uniq else []
    key_of = {f"c{i}": k for i, k in enumerate(uniq)}
    norm_map: dict[Key, Key] = {}
    for n in normed:
        norm_map[key_of[n.id]] = n.key
    sources: dict[Key, list] = {}
    origins: dict[Key, set[str]] = {}
    for raw, src in comp_source.items():
        sources.setdefault(norm_map.get(raw, raw), []).extend(src)
        origins.setdefault(norm_map.get(raw, raw), set()).update(origin[raw])
    for k in recall_excluded(origins, genes):
        decomp_rows.append([f"recall:{k.text()}", "RECALL_EXCLUDED", k.text()])
        del sources[k]
    keys = sorted(sources, key=lambda k: (k.pos, k.ref, k.alt))
    counts = {k: rc.lookup(k, None, snv, indel, genome) for k in keys}
    with pysam.AlignmentFile(str(inp.bam)) as bam:
        frags = {k: rc.alt_fragments(bam, k, genome) for k in keys}
        records, _ = codon_records(keys, bam, genes, genome, hap)
    results = _annotate(records, inp, genes, work / "snpeff", runner)
    for r in records:
        res = results.get(_rid(r))
        if res is None:
            continue
        k = r.key
        anchored = len(k.ref) != len(k.alt) and k.ref[0] == k.alt[0]
        delins = (len(k.ref) > 1 or len(k.alt) > 1) and not anchored
        if r.mnv == "haplotype:merged" or (r.mnv == NEARBY_MERGED and delins):
            an.codon_nomenclature(res, genes, genome)
        else:
            an.fix_synonymous_mnp(res, genes, genome)
    gff3 = work / "csq.gff3"
    an.gff3_for_csq(inp.gff_gz, gff3)
    csq: dict = {}
    for k, comp_recs in sorted(csq_rounds(records).items()):
        csq.update(an.run_csq(comp_recs, inp.reference, gff3, work / f"csq{k}", runner=runner))
    fs = an.shift_sites(results)
    rows = []
    for r in records:
        rid = _rid(r)
        res = results[rid]
        status, per = an.csq_check(res, csq, [f"{rid}_{i}" for i in range(len(csq_parts(r)))], genes,
                                   key=rid, frameshifts=fs, phase_unresolved=r.note != "-")
        hapr = r.depth is not None
        if hapr:
            depth, ad_ref, ad_alt, adf, adr = r.depth, r.ad_ref, r.ad_alt, r.adf_alt, r.adr_alt
            vaf, alt_frag = r.joint_vaf, r.ad_alt
        else:
            low = counts[r.key]
            depth, ad_ref, ad_alt = low.depth, low.ad_ref, low.ad_alt
            adf, adr = low.adf_alt, low.adr_alt
            vaf, alt_frag = low.allele_vaf, frags[r.key]
        src = [s for c in r.components for s in sources[c]]
        sel = res.selected

        def j(attr: str, items=sel) -> str:
            return "|".join(str(getattr(s, attr)) for s in items) or "-"

        rows.append([
            str(r.key.pos), r.key.ref, r.key.alt, r.key.kind,
            ";".join(c.text() for c in r.components),
            ";".join(sorted({s[0] for s in src})), ";".join(sorted({s[1] for s in src})),
            str(depth), str(ad_ref), str(ad_alt), str(adf), str(adr),
            _fmt(vaf), str(alt_frag),
            ";".join(sorted({_fmt(s[2]) for s in src})) or "-", r.mnv, r.phase, r.note, r.group,
            r.window,
            j("gene"), j("locus_tag"), j("who_region"), j("effect"), j("hgvs_c"), j("hgvs_p"),
            j("name"), j("is_lof"), j("is_silent"), j("lof_excluded"),
            ";".join(res.other_names) or "-", status,
            "|".join(f"{n}:{st}:{why}" for n, st, why in per) or "-", res.ann_raw or "-",
            "recall" if all("v1" not in origins[c] for c in r.components) else "v1",
        ])
    table = "\t".join(TABLE_COLUMNS) + "\n" + "".join("\t".join(x) + "\n" for x in rows)
    decomp = "\t".join(DECOMP_COLUMNS) + "\n" + "".join("\t".join(x) + "\n" for x in decomp_rows)
    return table, decomp


def recall_excluded(origins: dict[Key, set[str]], genes: GeneModels) -> list[Key]:
    """Recall-only components that overlap a v1 component or share a codon with a v1 SNV component
    (option D, §85: a record is either v1 or recall)."""
    v1 = [k for k, o in origins.items() if "v1" in o]
    spans = [an.affected_interval(k.pos, k.ref, k.alt) for k in v1]
    codons = {(g.locus_tag, i) for k in v1 if k.kind == "SNV" for g, i in genes.codons_of(k.pos)}
    out = []
    for k, o in sorted(origins.items(), key=lambda kv: (kv[0].pos, kv[0].ref, kv[0].alt)):
        if "v1" in o:
            continue
        a, b = an.affected_interval(k.pos, k.ref, k.alt)
        if any(x <= b and a <= y for x, y in spans) or (
                k.kind == "SNV" and any((g.locus_tag, i) in codons for g, i in genes.codons_of(k.pos))):
            out.append(k)
    return out


def csq_rounds(records: list[Record]) -> dict[int, list[dict]]:
    """csq input records by round: a record goes to the first round where none of its component
    positions (affected intervals) is taken and, for a record of a codon group (haplotype or
    fallback SNV), no other record of its codon group is present. Each round is one csq
    haplotype: two alleles at one position, overlapping records and the records of one codon are
    kept apart (csq gives one consequence per position of a haplotype)."""
    rounds: dict[int, list[dict]] = {}
    taken: dict[int, set[int]] = {}
    groups: dict[int, set[str]] = {}
    for r in records:
        span = set()
        for c in r.components:
            a, b = an.affected_interval(c.pos, c.ref, c.alt)
            span.update(range(a, b + 1))
        grp = r.group if r.group != "-" else None  # every record of a codon group (haplotype, fallback)
        k = 0
        while span & taken.get(k, set()) or (grp is not None and grp in groups.get(k, set())):
            k += 1
        taken.setdefault(k, set()).update(span)
        if grp is not None:
            groups.setdefault(k, set()).add(grp)
        rounds.setdefault(k, []).extend(dict(id=f"{_rid(r)}_{i}", pos=c.pos, ref=c.ref, alt=c.alt)
                                        for i, c in enumerate(csq_parts(r)))
    return rounds


def csq_parts(r: Record) -> list[Key]:
    """What csq annotates for a record: its components; for a nearby merged allele (v2.1 E4) the allele
    itself (indel components of one allele are representation, and csq would see two frameshifts)."""
    return [r.key] if r.mnv == NEARBY_MERGED else r.components


def _rid(r: Record) -> str:
    return f"{r.key.pos}_{r.key.ref}_{r.key.alt}"


def _annotate(records: list[Record], inp: Inputs, genes: GeneModels, work: Path, runner):
    if not records:
        return {}
    snp = an.run_snpeff([dict(id=_rid(r), pos=r.key.pos, ref=r.key.ref, alt=r.key.alt)
                         for r in records], inp.snpeff_config, work, runner)
    return {rid: an.select(pos, ref, alt, anns, genes, raw)
            for rid, (pos, ref, alt, raw, anns) in snp.items()}
