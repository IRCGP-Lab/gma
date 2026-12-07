"""v2.2 registration 3.1 end to end (gmahyb interpret): one synthetic run with two MTB samples of different
genotypes and an H1 candidate (NTM rank 1, MTBC-specific reads) whose MTBC reads carry the genotype of the
first. With the run_qc keys on, the run-level stage runs once after coinfection_reads; the candidate matches
the first MTB sample, keeps its tier without drug calls, and the summary Note says why. With the keys off
the stage does not apply (v2.1). No sample data.
"""

from __future__ import annotations

import csv
import json
import subprocess
from pathlib import Path

import pytest
from conftest import (
    QC_MTBC,
    make_v1_sample,
    pin_threads,
    read_reference,
    require_command,
    require_tools,
    write_v1_bam,
)

pytestmark = [pytest.mark.integration, pytest.mark.resources]

TIER = ["--set", "species.coinfection_rule=true", "--set", "species.coinfection_tier_basis=competitive_ratio",
        "--set", "species.coinfection_entry_min_fraction=0.02", "--set", "coinfection.trace_min_ratio=0.2125",
        "--set", "coinfection.mixed_min_ratio=0.6", "--set", "coinfection.tier_min_loci=1",
        "--set", "coinfection.ntm_reference_species=Mycobacterium avium"]
RUN_QC = ["--set", "run_qc.genotype_check=true", "--set", "run_qc.genotype_min_positions=3",
          "--set", "run_qc.lob_enabled=true", "--set", "run_qc.identical_genotype_note=true"]
OTHER = {"A": "C", "C": "G", "G": "T", "T": "A"}


def run(cmd: list[str], resources: Path) -> subprocess.CompletedProcess[str]:
    import os
    return subprocess.run(pin_threads(cmd), capture_output=True, text=True, check=False,
                          env={**os.environ, "GMA_V2_RESOURCES": str(resources)})


def _fields(path: Path) -> dict[str, str]:
    return dict(line.split("\t", 1) for line in path.read_text().splitlines()[1:])


def _ad_vcf(out: Path, sample: str, seq: str, snvs: dict[int, str]) -> None:
    """The v1 Hyb filtered VCF form (GT:PL:AD, haploid GT 1)."""
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=NC_000962.3,length=4411532>",
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample"]
    lines += [f"NC_000962.3\t{p}\t.\t{seq[p - 1]}\t{b}\t200\t.\tDP=40;DP4=0,0,40,0\tGT:PL:AD\t1:255,0:0,40"
              for p, b in sorted(snvs.items())]
    (out / "6_Variant_Call" / f"{sample}_filtered.vcf").write_text("\n".join(lines) + "\n")


def test_run_qc_genotype_match_end_to_end(resources_dir: Path, tmp_path: Path) -> None:
    exe = require_command("gmahyb")
    require_tools("bwa", "samtools", "bcftools", "bedtools")
    reference = resources_dir / "reference" / "NC_000962.3" / "NC_000962.3.fasta"
    seq = read_reference(reference)
    first = {p: OTHER[seq[p - 1]] for p in (761100, 761115, 761130)}
    second = {p: OTHER[seq[p - 1]] for p in (761090, 761105, 761140)}
    v1 = tmp_path / "v1"
    lines = ["sample_id\tv1_output_dir\trun_id\tntc"]
    for s, snvs in (("MTB1", first), ("MTB2", second)):
        out = make_v1_sample(v1, s, [("Mycobacterium tuberculosis", 1773, 900, 1.0)], qc=QC_MTBC, assay="Hyb")
        write_v1_bam(out, s, reference, snvs=snvs)
        _ad_vcf(out, s, seq, snvs)
        lines.append(f"{s}\t{out}\tR1\tno")
    mix = make_v1_sample(v1, "MIX1", [("Mycobacterium avium", 1764, 800, 0.8),
                                      ("Mycobacterium tuberculosis", 1773, 200, 0.2)],
                         qc=QC_MTBC, assay="Hyb")
    write_v1_bam(mix, "MIX1", reference, snvs=first)
    lines.append(f"MIX1\t{mix}\tR1\t")
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text("\n".join(lines) + "\n")
    base = [exe, "interpret", "--samplesheet", str(sheet), "--batch", "T", "--set", "species.enabled=false",
            "--set", "low_depth.rule=A", *TIER]
    on = tmp_path / "on"
    cp = run([*base, "--outdir", str(on), *RUN_QC], resources_dir)
    assert cp.returncode == 0, cp.stderr
    co = _fields(on / "12_Coinfection" / "MIX1.coinfection.tsv")
    assert (co["coinfection_tier"], co["dr_reads"]) == ("mixed_infection_suspected", "mtbc_only")
    rq = _fields(on / "12_Coinfection" / "MIX1.run_qc.tsv")
    assert (rq["run_id"], rq["run_id_source"], rq["role"], rq["tier_before"]) == (
        "R1", "sheet", "candidate", "mixed_infection_suspected")
    assert (rq["genotype_positions"], rq["genotype_compared"], rq["genotype_best"], rq["genotype_second"],
            rq["genotype_result"]) == ("6", "6", "1.0000", "0.0000", "match")
    assert rq["genotype_best_sample"] in ("MTB1", "MTB2") and rq["genotype_second_sample"] != "-"
    assert (rq["lob_reference"], rq["lob_result"]) == ("none", "not_assessable")  # no NTC, no other sample
    assert (rq["tier_after"], rq["dr_reads_after"]) == ("mixed_infection_suspected", "none")
    for s in ("MTB1", "MTB2"):
        m = _fields(on / "12_Coinfection" / f"{s}.run_qc.tsv")
        assert (m["role"], m["identical_genotype"], m["note"]) == ("mtb", "0", "-")
    assert (on / "12_Coinfection" / "run_qc_runs.tsv").read_text().splitlines()[1] == \
        "R1\t3\t0\t2\t1\t6\tnone\t-\t-"  # the candidate had no blank
    man = json.loads((on / "provenance" / "run_manifest.json").read_text())
    st = {(r["sample"], r["stage"]): r["status"] for r in man["stages"]}
    assert st[("_batch", "run_qc")] == "executed"
    assert st[("MIX1", "judgement")] == "not_applicable" and st[("MTB1", "judgement")] == "executed"
    order = [r["stage"] for r in man["stages"] if r["sample"] in ("MIX1", "_batch")]
    assert order.index("coinfection_reads") < order.index("run_qc") < order.index("qc")
    rec = json.loads((on / "provenance" / "stages" / "MIX1" / "qc.json").read_text())
    assert rec["inputs"]["run_qc"]["path"].endswith("12_Coinfection/MIX1.run_qc.tsv")
    with (on / "T.gDST_summary.tsv").open() as h:
        rows = {r["Sample"]: r for r in csv.DictReader(h, delimiter="\t")}
    assert rows["MIX1"]["Mixed_infection_status"] == "mixed_infection_suspected"
    assert rows["MIX1"]["Note"] == (
        "Mixed infection suspected (NTM rank 1, MTBC rank 2, MTBC-specific fragment ratio 1.0000, "
        "loci 1), no DR call (same-run genotype match);MTBC signal matches a same-run sample genotype "
        "(possible run contamination)")
    assert rows["MIX1"]["RIF_gDST"] == "N/A"
    with (on / "T.provenance.tsv").open() as h:  # r6.15 R6.15-1, -2
        prov = {r["Sample"]: r for r in csv.DictReader(h, delimiter="\t")}
    assert [prov["MIX1"][c] for c in ("Run_LoB_rule", "Run_LoB_factor", "Run_genotype_check", "Run_id",
                                      "Run_LoB", "Run_genotype_match", "Filtered_fastq_source")] == [
        "on", "1.0", "on", "R1", "not_assessable", "match", "v1"]
    assert [prov["MTB1"][c] for c in ("Run_id", "Run_LoB", "Run_genotype_match")] == ["R1", "-", "-"]
    # keys off: the stage does not apply; the candidate is judged from its MTBC-only reads (v2.1)
    off = tmp_path / "off"
    cp = run([*base, "--outdir", str(off)], resources_dir)
    assert cp.returncode == 0, cp.stderr
    man = json.loads((off / "provenance" / "run_manifest.json").read_text())
    st = {(r["sample"], r["stage"]): r["status"] for r in man["stages"]}
    assert st[("_batch", "run_qc")] == "not_applicable" and st[("MIX1", "judgement")] == "executed"
    assert not list((off / "12_Coinfection").glob("*run_qc*"))
    with (off / "T.gDST_summary.tsv").open() as h:
        rows = {r["Sample"]: r for r in csv.DictReader(h, delimiter="\t")}
    with (off / "T.provenance.tsv").open() as h:
        prov = {r["Sample"]: r for r in csv.DictReader(h, delimiter="\t")}
    assert [prov["MIX1"][c] for c in ("Run_LoB_rule", "Run_id", "Run_LoB", "Run_genotype_match")] == [
        "off", "-", "-", "-"]
    note = rows["MIX1"]["Note"]
    assert "same-run" not in note and "run blank" not in note
    assert rows["MIX1"]["RIF_gDST"] != "N/A"
