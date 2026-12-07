"""Nearby variants with an indel counted as haplotypes on the read sequence (v2.1 E4 + L14; PI 11-29)
on synthetic BAMs (pinned reference; rpoB body, + strand, reads 761100-761199).

(a) a 2 bp deletion and a 2 bp insertion within 4 bp on every fragment -> one merged allele with no
    length change (no two frameshift records)
(b) the two indels on different fragments (trans) -> two single records, VAF 0.5 each
(c) the pair on 60 % of the fragments, the rest reference -> one merged allele, VAF 0.6
(d) fewer spanning fragments than the floor -> per component, 'Phase not resolved'
(e) the indels farther apart than the gap -> not grouped (v2.0 records)
(f) an SNV next to a deletion on the same fragments -> one merged allele
(g) variants.nearby_merge_max_span 0 -> merge off (v2.0 records)
(h) the evidence reads of a merged same-length window count reads aligned with the two indels
"""

from __future__ import annotations

from pathlib import Path

import pytest
from conftest import read_reference

from gma_core.judge.evidence import collect
from gma_core.variants.genes import GeneModels
from gma_core.variants.haplotype import (
    NEARBY_MERGED,
    NEARBY_SINGLE,
    PHASE_NOTE,
    HaplotypeThresholds,
    codon_records,
    nearby_groups,
)
from gma_core.variants.normalize import Key
from gma_core.variants.reference import Genome

pytestmark = [pytest.mark.integration, pytest.mark.resources]
START, LENGTH = 761100, 100


def read_of(seq: str, s0: int, comps: list[Key]) -> tuple[str, str]:
    """Query sequence and CIGAR of a read over reference s0 .. s0 + LENGTH - 1 carrying comps."""
    q: list[str] = []
    cig: list[list] = []

    def push(op: str, n: int) -> None:
        if cig and cig[-1][0] == op:
            cig[-1][1] += n
        else:
            cig.append([op, n])

    by_pos = {c.pos: c for c in comps}
    p, end = s0, s0 + LENGTH - 1
    while p <= end:
        c = by_pos.get(p)
        if c is None:
            q.append(seq[p - 1])
            push("M", 1)
            p += 1
        elif len(c.ref) == len(c.alt):
            q.append(c.alt)
            push("M", len(c.alt))
            p += len(c.ref)
        elif len(c.alt) == 1:  # anchored deletion
            q.append(c.ref[0])
            push("M", 1)
            push("D", len(c.ref) - 1)
            p += len(c.ref)
        else:  # anchored insertion
            q.append(c.alt)
            push("M", 1)
            push("I", len(c.alt) - 1)
            p += 1
    return "".join(q), "".join(f"{n}{op}" for op, n in cig)


def make_bam(tmp: Path, seq: str, frags: list[list[Key]], start: int = START) -> Path:
    import pysam

    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "NC_000962.3", "LN": len(seq)}]}
    bam = tmp / "n.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=header) as h:
        for i, comps in enumerate(frags):
            qs, cigar = read_of(seq, start, comps)
            for flag in (99, 147):
                a = pysam.AlignedSegment(h.header)
                a.query_name, a.flag, a.reference_id, a.reference_start = f"f{i}", flag, 0, start - 1
                a.mapping_quality, a.cigarstring, a.query_sequence = 60, cigar, qs
                a.query_qualities = pysam.qualitystring_to_array("I" * len(qs))
                a.next_reference_id, a.next_reference_start = 0, start - 1
                a.template_length = LENGTH if flag == 99 else -LENGTH
                a.set_tag("NM", len(comps))
                h.write(a)
    out = tmp / "n.sorted.bam"
    pysam.sort("-o", str(out), str(bam))
    pysam.index(str(out))
    return out


@pytest.fixture(scope="module")
def env(resources_dir_module: Path):
    fasta = resources_dir_module / "reference/NC_000962.3/NC_000962.3.fasta"
    seq = read_reference(fasta)
    genome = Genome(fasta)
    genes = GeneModels(resources_dir_module / "gma_rdb_2.0.0-rc5/regions/gene_regions.tsv")

    def dele(pos: int, n: int) -> Key:
        return Key(pos, seq[pos - 1:pos + n], seq[pos - 1])

    def ins(pos: int, bases: str) -> Key:
        return Key(pos, seq[pos - 1], seq[pos - 1] + bases)

    def snv(pos: int) -> Key:
        b = seq[pos - 1]
        return Key(pos, b, "A" if b != "A" else "C")

    return dict(seq=seq, genome=genome, genes=genes, dele=dele, ins=ins, snv=snv)


def records(env, tmp_path, frags, keys, th=None):
    import pysam

    bam = make_bam(tmp_path, env["seq"], frags)
    with pysam.AlignmentFile(str(bam)) as h:
        return codon_records(keys, h, env["genes"], env["genome"], th or HaplotypeThresholds())[0]


def pair(env) -> tuple[Key, Key]:
    # deletion of 761151-761152 (anchor 761150) and insertion after 761154: 2 bp apart
    return env["dele"](761150, 2), env["ins"](761154, "GT")


def test_a_cis_pair_is_one_allele(env, tmp_path) -> None:
    d, i = pair(env)
    recs = records(env, tmp_path, [[d, i]] * 20, [d, i])
    assert [r.mnv for r in recs] == [NEARBY_MERGED]
    r = recs[0]
    assert r.components == [d, i] and (r.depth, r.ad_alt, r.ad_ref) == (20, 20, 0)
    assert len(r.key.ref) == len(r.key.alt)  # no length change: not a frameshift
    assert r.group.startswith("Rv0667:") and r.note == "-"
    ws, change = r.window.split(":", 1)
    ref_w, alt_w = change.split(">")
    assert int(ws) == 761150 - 10 and len(ref_w) == len(alt_w)


def test_b_trans_pair_two_singles(env, tmp_path) -> None:
    d, i = pair(env)
    recs = records(env, tmp_path, [[d]] * 10 + [[i]] * 10, [d, i])
    assert [(r.key, r.mnv, r.ad_alt, r.depth) for r in recs] == [
        (d, NEARBY_SINGLE, 10, 20), (i, NEARBY_SINGLE, 10, 20)]


def test_c_partial_cis(env, tmp_path) -> None:
    d, i = pair(env)
    recs = records(env, tmp_path, [[d, i]] * 12 + [[]] * 8, [d, i])
    assert [(r.mnv, r.ad_alt, r.ad_ref, r.depth) for r in recs] == [(NEARBY_MERGED, 12, 8, 20)]


def test_d_too_few_spanning_fragments(env, tmp_path) -> None:
    d, i = pair(env)
    recs = records(env, tmp_path, [[d, i]] * 3, [d, i])
    assert [(r.key, r.mnv, r.note) for r in recs] == [
        (d, "phase_not_resolved", PHASE_NOTE), (i, "phase_not_resolved", PHASE_NOTE)]


def test_e_farther_than_the_gap(env, tmp_path) -> None:
    d = env["dele"](761150, 2)
    i = env["ins"](761170, "GT")  # 17 bases after the deletion
    assert nearby_groups([d, i], env["genes"], HaplotypeThresholds()) == []
    recs = records(env, tmp_path, [[d, i]] * 20, [d, i])
    assert [(r.key, r.mnv, r.depth) for r in recs] == [(d, "-", None), (i, "-", None)]


def test_f_snv_next_to_a_deletion(env, tmp_path) -> None:
    d = env["dele"](761150, 2)
    s = env["snv"](761156)
    recs = records(env, tmp_path, [[d, s]] * 20, [d, s])
    assert [r.mnv for r in recs] == [NEARBY_MERGED]
    assert recs[0].components == [d, s] and recs[0].ad_alt == 20


def test_g_merge_off(env, tmp_path) -> None:
    d, i = pair(env)
    th = HaplotypeThresholds(nearby_max_span=0)
    recs = records(env, tmp_path, [[d, i]] * 20, [d, i], th)
    assert [(r.key, r.mnv) for r in recs] == [(d, "-"), (i, "-")]


def test_h_evidence_of_a_merged_same_length_window(env, tmp_path) -> None:
    import pysam

    d, i = pair(env)
    bam = make_bam(tmp_path, env["seq"], [[d, i]] * 6 + [[]] * 4)
    with pysam.AlignmentFile(str(bam)) as h:
        r = codon_records([d, i], h, env["genes"], env["genome"], HaplotypeThresholds())[0][0]
        ws, change = r.window.split(":", 1)
        ref_w, alt_w = change.split(">")
        reads = collect(h, int(ws), ref_w, alt_w, env["genome"])
    assert sum(1 for x in reads if x[1] == "alt") == 12  # 6 fragments x 2 reads
    assert sum(1 for x in reads if x[1] == "ref") == 8


@pytest.mark.parametrize("gene_lt, offset, name, hgvs_c", [
    # Rv0678 (BDQ, CFZ; WHO LoF rule): two frameshifts on one molecule -> one in-frame change
    ("Rv0678", 60, "Rv0678_p.GluGln21AlaVal", "c.62_65delAACAinsCAGT"),
    # rpoB: the same pair normalises to one SNV -> the SnpEff SNV name
    ("Rv0667", 1343, "rpoB_p.Leu449Val", "c.1345C>G"),
])
def test_i_merged_allele_annotation(env, tmp_path, resources_dir_module, gene_lt, offset, name,
                                    hgvs_c) -> None:
    """The merged allele is annotated as one change (no frameshift, no LoF); csq annotates the merged
    allele itself (pipeline.csq_parts) and agrees with SnpEff."""
    from conftest import require_tools

    from gma_core.variants import annotate as an
    from gma_core.variants import pipeline
    from gma_core.variants.haplotype import Record

    require_tools("snpEff", "bcftools")
    rdb = resources_dir_module / "gma_rdb_2.0.0-rc5"
    g = env["genes"].by_lt[gene_lt]
    base = g.left + offset
    d, i = env["dele"](base, 2), env["ins"](base + 4, "GT")
    import pysam
    bam = make_bam(tmp_path, env["seq"], [[d, i]] * 10, start=base - 50)
    with pysam.AlignmentFile(str(bam)) as h:
        (r,) = codon_records([d, i], h, env["genes"], env["genome"], HaplotypeThresholds())[0]
    assert isinstance(r, Record) and r.mnv == NEARBY_MERGED
    rid = pipeline._rid(r)
    snp = an.run_snpeff([dict(id=rid, pos=r.key.pos, ref=r.key.ref, alt=r.key.alt)],
                        rdb / "snpeff/snpEff.config", tmp_path / "snpeff")
    (p, ref, alt, raw, anns), = snp.values()
    res = an.select(p, ref, alt, anns, env["genes"], raw)
    if len(ref) > 1 or len(alt) > 1:
        an.codon_nomenclature(res, env["genes"], env["genome"])
    s = res.selected[0]
    assert (s.name, s.hgvs_c, s.is_lof, s.effect) == (name, hgvs_c, False, "missense_variant")
    gff3 = tmp_path / "csq.gff3"
    an.gff3_for_csq(rdb / "snpeff/data/H37Rv_who/genes.gff.gz", gff3)
    (comp,) = pipeline.csq_rounds([r]).values()
    assert [(c["pos"], c["ref"], c["alt"]) for c in comp] == [(r.key.pos, r.key.ref, r.key.alt)]
    csq = an.run_csq(comp, env["genome"].path, gff3, tmp_path / "csq")
    status, _ = an.csq_check(res, csq, [f"{rid}_0"], env["genes"], key=rid,
                             frameshifts=an.shift_sites({rid: res}))
    assert status == "agree"


def test_j_normalized_vcf_passes_bcftools_norm_check(env, tmp_path, resources_dir_module) -> None:
    """L14: the normalised VCF holds the v1-source records (a nearby merged allele and its neighbours),
    REF equal to the reference (bcftools norm -c e), sorted, no recall-only record."""
    import subprocess

    from conftest import require_tools

    from gma_core.variants.normvcf import normalized_vcf
    from gma_core.variants.pipeline import TABLE_COLUMNS

    require_tools("bcftools")
    d, i = pair(env)
    recs = records(env, tmp_path, [[d, i]] * 20, [d, i])
    snv = env["snv"](761300)
    rows = []
    for r, src in ((recs[0], "v1"), (None, "v1"), (None, "recall")):
        row = dict.fromkeys(TABLE_COLUMNS, "-")
        if r is not None:
            row.update(pos=str(r.key.pos), ref=r.key.ref, alt=r.key.alt, mnv=r.mnv, depth=str(r.depth),
                       ad_alt=str(r.ad_alt), allele_vaf="1", codon_group=r.group,
                       components=";".join(c.text() for c in r.components), v1_records="761150:ACT:A")
        else:
            k = snv if src == "v1" else env["snv"](761400)
            row.update(pos=str(k.pos), ref=k.ref, alt=k.alt, depth="30", ad_alt="30", allele_vaf="1")
        row["source"] = src
        rows.append(row)
    table = tmp_path / "v.tsv"
    table.write_text("\t".join(TABLE_COLUMNS) + "\n" + "".join(
        "\t".join(r[c] for c in TABLE_COLUMNS) + "\n" for r in rows))
    vcf = tmp_path / "n.vcf"
    vcf.write_text(normalized_vcf(table))
    body = [x for x in vcf.read_text().splitlines() if not x.startswith("#")]
    assert [int(x.split("\t")[1]) for x in body] == sorted([recs[0].key.pos, snv.pos])
    assert "MNV=nearby:merged" in body[0] and "COMPONENTS=" in body[0]
    fasta = resources_dir_module / "reference/NC_000962.3/NC_000962.3.fasta"
    import os
    argv = ["bcftools", "norm", "-c", "e", "-f", str(fasta), "-Ov", "-o", str(tmp_path / "o.vcf"), str(vcf)]
    out = subprocess.run(argv, capture_output=True, text=True,
                         env={"OMP_NUM_THREADS": "1", "PATH": os.environ["PATH"]})
    assert out.returncode == 0, out.stderr
