"""F9 step 4-4: SnpEff (gma_rdb DB), selection layer and CSQ_check against the v2db tests.

Expected values are those of the GMA database build v2db/annot/csq_check_tests.tsv (52 rows:
16 scenarios x haplotype/local csq mode) and v2db/annot/selection_tests.tsv (observed
names of the passing cases). Records of one scenario form one synthetic sample (GT=1);
two SNVs of one record are the codon merge (P1).
"""

from __future__ import annotations

from collections import defaultdict

import pytest
from conftest import require_tools

from gma_core.variants import annotate as an
from gma_core.variants.genes import GeneModels
from gma_core.variants.haplotype import merged_key
from gma_core.variants.normalize import Key
from gma_core.variants.reference import Genome

pytestmark = [pytest.mark.integration, pytest.mark.resources]

CSQ_CASES = [
    ("S1", "haplotype", "S1", "761155 C>T", "agree"),
    ("S1", "local", "S1", "761155 C>T", "agree"),
    ("S2", "haplotype", "S2", "4237885 T>C", "agree"),
    ("S2", "local", "S2", "4237885 T>C", "agree"),
    ("S3", "haplotype", "S3", "1673425 C>T", "N/A"),
    ("S3", "local", "S3", "1673425 C>T", "N/A"),
    ("S4", "haplotype", "S4", "1674048 G>A", "N/A"),
    ("S4", "local", "S4", "1674048 G>A", "N/A"),
    ("S5", "haplotype", "S5", "1473246 A>G", "N/A"),
    ("S5", "local", "S5", "1473246 A>G", "N/A"),
    ("S6", "haplotype", "S6", "2156111 C>T", "N/A"),
    ("S6", "local", "S6", "2156111 C>T", "N/A"),
    ("S7", "haplotype", "S7", "2519274 G>A", "N/A"),
    ("S7", "local", "S7", "2519274 G>A", "N/A"),
    ("S8", "haplotype", "S8", "2154999 TG>T", "agree"),
    ("S8", "local", "S8", "2154999 TG>T", "agree"),
    ("S9", "haplotype", "S9", "2289214 G>A", "agree"),
    ("S9", "local", "S9", "2289214 G>A", "agree"),
    ("S10", "haplotype", "S10", "761138 CCACAAG>C", "agree"),
    ("S10", "local", "S10", "761138 CCACAAG>C", "agree"),
    ("S11", "haplotype", "S11", "3840393 A>G", "agree"),
    ("S11", "local", "S11", "3840393 A>G", "agree"),
    ("S12", "haplotype", "S12", "4411460 CTGC>G", "N/A"),
    ("S12", "local", "S12", "4411460 CTGC>G", "N/A"),
    ("P1", "haplotype", "P1a+P1b", "761139 C>A; 761140 A>C", "agree"),
    ("P1", "local", "P1a+P1b", "761139 C>A; 761140 A>C", "disagree"),
    ("P2", "haplotype", "P2a", "761155 C>T", "agree"),
    ("P2", "haplotype", "P2b", "761158 C>T", "agree"),
    ("P2", "local", "P2a", "761155 C>T", "agree"),
    ("P2", "local", "P2b", "761158 C>T", "agree"),
    ("P3", "haplotype", "P3a", "761139 C>T", "agree"),
    ("P3", "haplotype", "P3b", "761155 C>T", "agree"),
    ("P3", "local", "P3a", "761139 C>T", "agree"),
    ("P3", "local", "P3b", "761155 C>T", "agree"),
    ("P4", "haplotype", "P4a", "2154999 TG>T", "agree"),
    ("P4", "haplotype", "P4b", "2154911 G>C", "N/A"),
    ("P4", "local", "P4a", "2154999 TG>T", "agree"),
    ("P4", "local", "P4b", "2154911 G>C", "N/A"),
    ("P5", "haplotype", "P5a", "2154999 TG>T", "agree"),
    ("P5", "haplotype", "P5b", "2155091 A>C", "agree"),
    ("P5", "local", "P5a", "2154999 TG>T", "agree"),
    ("P5", "local", "P5b", "2155091 A>C", "agree"),
    ("P6", "haplotype", "P6a", "761004 AC>A", "agree"),
    ("P6", "haplotype", "P6b", "761155 C>T", "N/A"),
    ("P6", "haplotype", "P6c", "760314 G>T", "agree"),
    ("P6", "local", "P6a", "761004 AC>A", "agree"),
    ("P6", "local", "P6b", "761155 C>T", "N/A"),
    ("P6", "local", "P6c", "760314 G>T", "agree"),
    ("P7", "haplotype", "P7a", "2154999 TG>T", "agree"),
    ("P7", "haplotype", "P7b", "761155 C>T", "agree"),
    ("P7", "local", "P7a", "2154999 TG>T", "agree"),
    ("P7", "local", "P7b", "761155 C>T", "agree"),
]


@pytest.fixture(scope="module")
def env(resources_dir_module, tmp_path_factory):
    require_tools("snpEff", "bcftools")
    rdb = resources_dir_module / "gma_rdb_2.0.0-rc5"
    genome = Genome(resources_dir_module / "reference/NC_000962.3/NC_000962.3.fasta")
    genes = GeneModels(rdb / "regions/gene_regions.tsv")
    work = tmp_path_factory.mktemp("annot")
    gff3 = work / "csq.gff3"
    an.gff3_for_csq(rdb / "snpeff/data/H37Rv_who/genes.gff.gz", gff3)
    return dict(genome=genome, genes=genes, config=rdb / "snpeff/snpEff.config", gff3=gff3, work=work)


def parse(text: str) -> list[Key]:
    out = []
    for part in text.split(";"):
        pos, change = part.strip().split(" ")
        ref, alt = change.split(">")
        out.append(Key(int(pos), ref, alt))
    return out


def annotate_sample(env, records: dict[str, list[Key]], local: bool, tag: str):
    keys = {rid: (merged_key(c, env["genome"]) if len(c) > 1 else c[0]) for rid, c in records.items()}
    snp = an.run_snpeff([dict(id=r, pos=k.pos, ref=k.ref, alt=k.alt) for r, k in keys.items()],
                        env["config"], env["work"] / f"snpeff_{tag}")
    results = {rid: an.select(pos, ref, alt, anns, env["genes"], raw)
               for rid, (pos, ref, alt, raw, anns) in snp.items()}
    comps = [dict(id=f"{rid}_{i}", pos=c.pos, ref=c.ref, alt=c.alt)
             for rid, cs in records.items() for i, c in enumerate(cs)]
    csq = an.run_csq(comps, env["genome"].path, env["gff3"], env["work"] / f"csq_{tag}", local=local)
    fs = an.shift_sites(results)
    status = {rid: an.csq_check(results[rid], csq, [f"{rid}_{i}" for i in range(len(cs))],
                                env["genes"], key=rid, frameshifts=fs)[0]
              for rid, cs in records.items()}
    return results, status


def test_csq_check_table(env) -> None:
    by_scenario = defaultdict(list)
    for scen, mode, rec, inp, expected in CSQ_CASES:
        by_scenario[(scen, mode)].append((rec, inp, expected))
    failures = []
    for (scen, mode), rows in sorted(by_scenario.items()):
        records = {rec: parse(inp) for rec, inp, _ in rows}
        _, status = annotate_sample(env, records, mode == "local", f"{scen}_{mode}")
        for rec, inp, expected in rows:
            if status[rec] != expected:
                failures.append((scen, mode, rec, inp, expected, status[rec]))
    assert not failures, failures
    assert len(CSQ_CASES) == 52


@pytest.mark.parametrize("inp, names, other", [
    ("1674048 G>A", ["inhA_c.-154G>A"], ["fabG1 c.609G>A p.Leu203Leu"]),
    ("1673425 C>T", ["inhA_c.-777C>T"], ["fabG1 c.-15C>T"]),
    ("1673457 T>A", ["inhA_c.-745T>A"], ["fabG1 c.18T>A p.Thr6Thr"]),
    ("2156595 T>TAGACA", ["katG_c.-485_-484insTGTCT"], ["furA c.-4_-3insTGTCT"]),
    ("4237885 T>C", ["dprE2_c.721T>C", "embC_c.-1978T>C"], []),
    ("4243146 AGA>A", ["embC_c.3285_*1delGA", "embA_c.-86_-85delGA"], []),
    ("1305494 CG>C", ["fbiC_c.2566delG"], []),
    ("4411460 CTGC>G", ["dnaA_c.-73_-70delCTGCinsG"], []),
])
def test_selection_cases(env, inp: str, names: list[str], other: list[str]) -> None:
    results, _ = annotate_sample(env, {"r": parse(inp)}, False, inp.replace(" ", "_").replace(">", "-"))
    res = results["r"]
    assert sorted(s.name for s in res.selected) == sorted(names)
    for o in other:
        assert o in res.other_names
    if inp == "1305494 CG>C":
        assert res.selected[0].is_lof  # another fbiC deletion at the same POS stays LoF


def test_codon_merge_and_fbic_exclusion(env) -> None:
    results, _ = annotate_sample(env, {"m": parse("761139 C>A; 761140 A>C")}, False, "merge")
    s = results["m"].selected[0]
    assert s.name == "rpoB_p.His445Thr" and "rpoB H526T" in results["m"].other_names
    f62 = an.F62
    results, _ = annotate_sample(env, {"d": [Key(1305494, f62, "C")]}, False, "fbic")
    s = results["d"].selected[0]
    assert s.effect == "frameshift" and not s.is_lof and s.lof_excluded == "fbiC_repeat_deletion_1305494"


def test_csq_na_rules_of_section_83(env) -> None:
    """CSQ_check N/A (DECISIONS §83): a change downstream of an in-frame indel of the same
    gene, and a same-codon SNV reported separately (phase)."""
    records = {"D": parse("761138 CCACAAG>C"), "X": parse("761155 C>T"),
               "Y": parse("760314 G>T")}  # 760314 lies upstream of the deletion
    results, status = annotate_sample(env, records, False, "inframe83")
    assert status == {"D": "agree", "X": "N/A", "Y": "agree"}
    fs = an.shift_sites(results)
    per = an.csq_check(results["X"], {}, ["X_0"], env["genes"], key="X", frameshifts=fs)[1]
    assert per[0][1] == "N/A" and per[0][2].startswith("downstream of in-frame indel rpoB_")
    assert per[0][2].endswith("(same gene)")
    _, single = annotate_sample(env, {"X": parse("761155 C>T")}, False, "phase83")
    assert single["X"] == "agree"
    res, _ = annotate_sample(env, {"X": parse("761155 C>T")}, False, "phase83b")
    st, per = an.csq_check(res["X"], {}, ["X_0"], env["genes"], key="X", phase_unresolved=True)
    assert st == "N/A" and per[0][1:] == ("N/A", "same codon, reported separately (phase)")


def test_two_alleles_at_one_position_get_csq_consequences(env) -> None:
    """Step 6 fix: two alleles at one position (rpoC codon 173: C>A synonymous, C>G Arg173Gly) are
    annotated by csq in separate rounds and both agree with SnpEff."""
    from gma_core.variants.haplotype import Record
    from gma_core.variants.pipeline import csq_rounds

    keys = [Key(763884, "C", "T"), Key(763886, "C", "A"), Key(763886, "C", "G")]
    recs = [Record(key=k, components=[k]) for k in keys]
    rid = {k: f"{k.pos}_{k.ref}_{k.alt}" for k in keys}
    snp = an.run_snpeff([dict(id=rid[k], pos=k.pos, ref=k.ref, alt=k.alt) for k in keys], env["config"],
                        env["work"] / "snpeff_two_alleles")
    results = {r: an.select(pos, ref, alt, anns, env["genes"], raw)
               for r, (pos, ref, alt, raw, anns) in snp.items()}
    csq: dict = {}
    for k, comps in sorted(csq_rounds(recs).items()):
        csq.update(an.run_csq(comps, env["genome"].path, env["gff3"], env["work"] / f"csq_two_alleles_{k}"))
    fs = an.shift_sites(results)
    status = {rid[k]: an.csq_check(results[rid[k]], csq, [f"{rid[k]}_0"], env["genes"], key=rid[k],
                                   frameshifts=fs)[0] for k in keys}
    assert status == {"763884_C_T": "agree", "763886_C_A": "agree", "763886_C_G": "agree"}


@pytest.mark.parametrize("pos, ref, alt, name, hgvs_p", [
    (1291, "CTT", "TTA", "dnaA_c.1291_1293delCTTinsTTA", "p.Leu431Leu"),      # + strand
    (2726679, "CGA", "AGG", "ahpC_c.487_489delCGAinsAGG", "p.Arg163Arg"),     # + strand
    (2783432, "CT", "GA", "Rv2477c_c.610_611delAGinsTC", "p.Ser204Ser"),      # - strand, two bases
])
def test_synonymous_multi_base_protein_text(env, pos, ref, alt, name, hgvs_p) -> None:
    """Step 6 fix: SnpEff writes 'p.<codon + 1>' for synonymous multi-base changes; the selected
    annotation gets the SNV form from the reference codon, the name stays the c. form and csq agrees."""
    rid = f"{pos}_{ref}_{alt}"
    snp = an.run_snpeff([dict(id=rid, pos=pos, ref=ref, alt=alt)], env["config"],
                        env["work"] / f"snpeff_{rid}")
    (p, r, a, raw, anns), = snp.values()
    res = an.select(p, r, a, anns, env["genes"], raw)
    assert res.selected[0].hgvs_p.startswith("p.") and res.selected[0].hgvs_p != hgvs_p  # SnpEff text
    an.fix_synonymous_mnp(res, env["genes"], env["genome"])
    assert (res.selected[0].name, res.selected[0].hgvs_p) == (name, hgvs_p)
    csq = an.run_csq([dict(id=f"{rid}_0", pos=pos, ref=ref, alt=alt)], env["genome"].path, env["gff3"],
                     env["work"] / f"csq_{rid}")
    assert an.csq_check(res, csq, [f"{rid}_0"], env["genes"], key=rid)[0] == "agree"


@pytest.mark.parametrize("pos, ref, alt, name, hgvs_c, hgvs_p", [
    # silent MNP (+ strand)
    (1291, "CTT", "TTA", "dnaA_c.1291_1293delCTTinsTTA", "c.1291_1293delCTTinsTTA", "p.Leu431Leu"),
    # missense MNP, two positions (rpoB codon 450 TCG -> CCA)
    (761154, "TCG", "CCA", "rpoB_p.Ser450Pro", "c.1348_1350delTCGinsCCA", "p.Ser450Pro"),
    # three positions changed (rpoB codon 450 TCG -> GGA)
    (761154, "TCG", "GGA", "rpoB_p.Ser450Gly", "c.1348_1350delTCGinsGGA", "p.Ser450Gly"),
    # minus strand, two bases, silent
    (2783432, "CT", "GA", "Rv2477c_c.610_611delAGinsTC", "c.610_611delAGinsTC", "p.Ser204Ser"),
])
def test_codon_merged_nomenclature(env, pos, ref, alt, name, hgvs_c, hgvs_p) -> None:
    """§85: same-codon merged changes are written c.<start>_<end>del<ref>ins<alt> (WHO catalogue, v1;
    coding strand); the protein text comes from the reference codon (synonymous p.Leu431Leu, §84)."""
    rid = f"{pos}_{ref}_{alt}"
    snp = an.run_snpeff([dict(id=rid, pos=pos, ref=ref, alt=alt)], env["config"],
                        env["work"] / f"snpeff_nom_{rid}")
    (p, r, a, raw, anns), = snp.values()
    res = an.select(p, r, a, anns, env["genes"], raw)
    an.codon_nomenclature(res, env["genes"], env["genome"])
    s = res.selected[0]
    assert (s.name, s.hgvs_c, s.hgvs_p) == (name, hgvs_c, hgvs_p)
