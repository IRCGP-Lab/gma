"""Catalogue lookup order and protein-level equivalence (v2.1 L16, L15; PI 11-29).

L16: the amino-acid steps come before the overlap with a sequence-less WHO deletion; gid
p.Pro84_Arg137del (STM) and ethA p.Met263_Phe320delinsIle (ETO) now match their own WHO rows (Group 3)
instead of the sequence-less deletions gid_c.248_398del / ethA_c.780_948del (Group 2, v2.0 over-call).
L15: an in-frame insertion, duplication, deletion or delins inside a repeat matches the amino-acid-only WHO
row with the same protein (rpoB p.Pro15_Ser16insSerPro written p.Ser16_Arg17insProSer or p.Pro15_Ser16dup).
Catalogue-wide: every amino-acid-only WHO v3 row of an in-frame change is turned into a genomic change
(left-normalised), named by SnpEff and looked up; each is found by the amino-acid steps (no sample).
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path

import pytest
from conftest import require_tools

from gma_core.judge import lookup as lk
from gma_core.judge.rdb import Rdb
from gma_core.variants import annotate as an
from gma_core.variants.annotate import Selected
from gma_core.variants.genes import GeneModels
from gma_core.variants.normalize import Key, left_normalize
from gma_core.variants.reference import Genome, revcomp

PARAMS = {"mode": "whov3", "r_vaf_threshold": 0.75, "heteroresistance_lower_bound_WGS": 0.10,
          "u_min_vaf": 0.75, "seqless_deletion_min_reciprocal_overlap": 0.90,
          "additive_vaf_sum_excess": 0.01}


def test_inframe_change_canonical() -> None:
    prot = "MKPSRTAAAG"
    ins_a = lk.inframe_change("p.Pro3_Ser4insSerPro", prot)
    ins_b = lk.inframe_change("p.Ser4_Arg5insProSer", prot)
    dup = lk.inframe_change("p.Pro3_Ser4dup", prot)
    assert ins_a == ins_b == dup == (4, 0, "PS")
    assert lk.inframe_change("p.Ala7del", prot) == lk.inframe_change("p.Ala9del", prot) == (8, 1, "")
    assert lk.inframe_change("p.Ala7_Ala8del", prot) == (7, 2, "")
    assert lk.inframe_change("p.Thr6_Ala7delinsThrGly", prot) == (6, 1, "G")  # trimmed to Ala7Gly
    assert lk.inframe_change("p.Ser4Leu", prot) is None  # missense: not an in-frame indel
    assert lk.inframe_change("p.Pro4del", prot) is None  # residue does not match the protein
    assert lk.inframe_change("p.Lys2_Pro3insTer", prot) is None  # stop: out of scope


@pytest.fixture(scope="module")
def env(resources_dir_module: Path):
    rdbp = resources_dir_module / "gma_rdb_2.0.0-rc5"
    genome = Genome(resources_dir_module / "reference/NC_000962.3/NC_000962.3.fasta")
    rdb = Rdb.load(rdbp, PARAMS)
    return dict(rdbp=rdbp, genome=genome, rdb=rdb, genes=GeneModels(rdbp / "regions/gene_regions.tsv"),
                equiv=lk.equivalence(rdb, genome))


def record(key: Key, selected: list[Selected]) -> lk.Record:
    return lk.Record(pos=key.pos, ref=key.ref, alt=key.alt, kind="INDEL", components=[key.text()], depth=100,
                     ad_ref=0, ad_alt=100, adf_alt=50, adr_alt=50, vaf=1.0, alt_fragments=50, mnv="-",
                     note="-", selected=selected, other_names=[], csq_check="agree")


def sel(gene: str, lt: str, effect: str, hgvs_p: str) -> Selected:
    return Selected(gene=gene, locus_tag=lt, who_region="body", effect_raw=effect, effect=effect,
                    hgvs_c="c.?", hgvs_p=hgvs_p, name=f"{gene}_{hgvs_p}", is_silent=False, is_lof=False)


@pytest.mark.parametrize("hgvs_p", ["p.Ser16_Arg17insProSer", "p.Pro15_Ser16dup", "p.Pro15_Ser16insSerPro"])
def test_l15_rpob_repeat_insertion(env, hgvs_p) -> None:
    r = record(Key(759850, "C", "CCCGTCG"), [sel("rpoB", "Rv0667", "inframe_insertion", hgvs_p)])
    hits, _ = lk.lookup(env["rdb"], r, "whov3", env["equiv"])
    rif = [h for h in hits if h.drug == "RIF"]
    assert len(rif) == 1 and rif[0].grade == "3"
    expected = "Amino acid" if hgvs_p == "p.Pro15_Ser16insSerPro" else "Amino acid (equivalent)"
    assert rif[0].overlap_level == expected
    assert any(e for e in rif[0].entry_ids)
    hits0, _ = lk.lookup(env["rdb"], r, "whov3")  # no equivalence: v2.0 behaviour (unlisted Group 3)
    rif0 = [h for h in hits0 if h.drug == "RIF"]
    assert rif0[0].overlap_level == ("Amino acid" if expected == "Amino acid" else "")


CODON: dict[str, str] = {}
for _c, _a in an.CODON_AA1.items():
    CODON.setdefault(_a, _c)


def genomic_change(row: dict, genes: GeneModels, genome: Genome) -> Key | None:
    m = lk._INFRAME.match(row["variant"].split("_p.", 1)[1])
    res = lk._one_letter(m["res"]) if m else None
    if m is None or res is None or (m["kind"] in ("ins", "delins") and not res):
        return None
    g = genes.by_lt[row["locus_tag"]]
    n1 = int(m["n1"])
    n2 = int(m["n2"]) if m["n2"] else n1

    def seg(a: int, b: int) -> tuple[int, int]:  # genomic interval of codons a..b
        if g.strand == "+":
            return g.left + 3 * (a - 1), g.left + 3 * b - 1
        return g.right - 3 * b + 1, g.right - 3 * (a - 1)

    cs = "".join(CODON[a] for a in res)
    cs = cs if g.strand == "+" else revcomp(cs)
    kind = m["kind"]
    if kind == "del":
        s, e = seg(n1, n2)
        return left_normalize(s - 1, genome.fetch(s - 1, e), genome.base(s - 1), genome)
    if kind == "dup":
        s, e = seg(n1, n2)
        p = e if g.strand == "+" else s - 1
        return left_normalize(p, genome.base(p), genome.base(p) + genome.fetch(s, e), genome)
    if kind == "ins":
        p = seg(n1, n1)[1] if g.strand == "+" else seg(n2, n2)[1]
        return left_normalize(p, genome.base(p), genome.base(p) + cs, genome)
    s, e = seg(n1, n2)
    return left_normalize(s, genome.fetch(s, e), cs, genome)


def test_catalogue_inframe_rows_found_by_the_amino_acid_steps(env, tmp_path) -> None:
    require_tools("snpEff")
    rows = [r for r in env["rdb"].catalogue if r["source"] == "WHO_v3" and not r["pos"] and r["aa_key"]
            and "_p." in r["variant"] and lk._INFRAME.match(r["variant"].split("_p.", 1)[1])]
    keys: dict[Key, list[dict]] = {}
    skipped = set()
    for r in rows:
        k = genomic_change(r, env["genes"], env["genome"])
        if k is None:
            skipped.add(r["variant"])
        else:
            keys.setdefault(k, []).append(r)
    assert skipped == {"Rv2752c_p.Lys115_Cys116insTer"}  # a stop insertion: no in-frame protein change
    snp = an.run_snpeff([dict(id=f"{k.pos}_{k.ref}_{k.alt}", pos=k.pos, ref=k.ref, alt=k.alt) for k in keys],
                        env["rdbp"] / "snpeff/snpEff.config", tmp_path / "snpeff")
    basis: Counter = Counter()
    by_variant = {}
    for k, rs in keys.items():
        p, ref, alt, raw, anns = snp[f"{k.pos}_{k.ref}_{k.alt}"]
        res = an.select(p, ref, alt, anns, env["genes"], raw)
        hits, _ = lk.lookup(env["rdb"], record(k, res.selected), "whov3", env["equiv"])
        for r in rs:
            h = [x for x in hits if x.drug == r["drug"] and r["entry_id"] in x.entry_ids]
            b = h[0].overlap_level if h else "not found"
            basis[b] += 1
            by_variant[r["variant"]] = (b, h[0].grade if h else "")
    assert set(basis) <= {"Amino acid", "Amino acid (equivalent)"}, basis
    assert sum(basis.values()) == len(rows) - 3 and basis["Amino acid (equivalent)"] >= 1
    # L16: these used to match a sequence-less Group 2 deletion first
    assert by_variant["gid_p.Pro84_Arg137del"][0] == "Amino acid"
    assert by_variant["ethA_p.Met263_Phe320delinsIle"][0] == "Amino acid"
    assert by_variant["gid_p.Pro84_Arg137del"][1] == "3"
    assert by_variant["ethA_p.Met263_Phe320delinsIle"][1] == "3"
