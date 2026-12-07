"""H1 option 2 end to end (v2.1; PI 11-29 1-2): a synthetic v1 sample whose MTBC gate passes while M. avium
is rank 1 in Bracken (mixed tier with species.coinfection_rule on) gets the coinfection_reads stage:
competitive alignment against H37Rv + the pinned gma_sdb M. avium genome, the MTBC-only BAM and its v1-block
calls, and the resistance stages read them. With the rule off the stage does not apply (v2.0). No sample
data.
"""

from __future__ import annotations

import csv
import json
import subprocess
from pathlib import Path

import pytest
from conftest import (
    QC_MTBC,
    keys_off,
    make_v1_sample,
    pin_threads,
    require_command,
    require_tools,
    write_v1_bam,
)

pytestmark = [pytest.mark.integration, pytest.mark.resources]


def run(cmd: list[str], resources: Path) -> subprocess.CompletedProcess[str]:
    import os
    return subprocess.run(pin_threads(cmd), capture_output=True, text=True, check=False,
                          env={**os.environ, "GMA_V2_RESOURCES": str(resources)})


def _fields(path: Path) -> dict[str, str]:
    return dict(line.split("\t", 1) for line in path.read_text().splitlines()[1:])


def test_mixed_infection_reads_end_to_end(resources_dir: Path, tmp_path: Path) -> None:
    exe = require_command("gmawgs")
    require_tools("bwa", "samtools", "bcftools", "bedtools")
    reference = resources_dir / "reference" / "NC_000962.3" / "NC_000962.3.fasta"
    v1 = tmp_path / "v1"
    out = make_v1_sample(v1, "MIX1", [("Mycobacterium avium", 1764, 80000, 0.8),
                                      ("Mycobacterium tuberculosis", 1773, 20000, 0.2)], qc=QC_MTBC)
    write_v1_bam(out, "MIX1", reference, snvs={761110: "T"})
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text(f"sample_id\tv1_output_dir\nMIX1\t{out}\n")
    base = [exe, "interpret", "--samplesheet", str(sheet), "--batch", "T", "--set", "species.enabled=false",
            "--set", "low_depth.rule=A"]
    h1 = ["--set", "species.coinfection_rule=true", "--set", "species.coinfection_trace_min_reads=10",
          "--set", "species.coinfection_mixed_min_reads=100",
          "--set", "coinfection.ntm_reference_species=Mycobacterium avium"]
    on = tmp_path / "on"
    cp = run([*base, "--outdir", str(on), *h1], resources_dir)
    assert cp.returncode == 0, cp.stderr
    call = _fields(on / "8_Kraken2" / "MIX1.species_call.tsv")
    assert (call["mtbc_gate"], call["coinfection_status"]) == ("MTBC_DETECTED", "mixed_infection_suspected")
    co = _fields(on / "12_Coinfection" / "MIX1.coinfection.tsv")
    assert co["mtbc_specific_fragments"] == "40" and co["ntm_specific_fragments"] == "0"
    assert co["panel"].startswith("Mycobacterium avium|") and len(co["reference_sha256"]) == 64
    # the chosen genome (ref_id, SHA-256) in coinfection.tsv, the stage record and the run manifest; the
    # reference folder named by the list (PI 11-29 pm 3)
    species, ref_id, genome_sha = co["panel"].split("|")
    assert (ref_id, len(genome_sha), co["panel_selection"]) == ("GCF_042658145.1", 64, "v2.1-1")
    rec = json.loads((on / "provenance" / "stages" / "MIX1" / "coinfection_reads.json").read_text())
    assert rec["params"]["panel"] == [co["panel"]] and rec["inputs"][f"ntm:{ref_id}"]["sha256"] == genome_sha
    man = json.loads((on / "provenance" / "run_manifest.json").read_text())
    assert man["resources"]["coinfection_panel"]["references"] == [
        {"species": species, "ref_id": ref_id, "subspecies": "-", "genome_sha256": genome_sha}]
    first = on / "coinfection" / "reference" / co["reference_key"]
    assert (first / "competitive.done").read_text().strip() == co["reference_sha256"]
    vcf = (on / "12_Coinfection" / "MIX1.mtbc_only.vcf").read_text().splitlines()
    assert [x.split("\t")[1] for x in vcf if not x.startswith("#")] == ["761110"]
    stage = json.loads((on / "provenance" / "stages" / "MIX1" / "variants.json").read_text())
    assert stage["inputs"]["v1_vcf"]["path"].endswith("12_Coinfection/MIX1.mtbc_only.vcf")
    with (on / "T.gDST_summary.tsv").open() as h:
        row = next(csv.DictReader(h, delimiter="\t"))
    assert row["Mixed_infection_status"] == "mixed_infection_suspected"
    # no species module: the H1 note goes to the summary Note
    assert row["Note"].startswith("Mixed infection suspected (NTM rank 1, MTBC rank 2), DR from "
                                  "MTBC-specific reads only (competitive alignment)")
    prov = (on / "T.provenance.tsv").read_text().splitlines()
    assert "\ton\t10\t100\t" in prov[1]  # Coinfection_rule, trace and mixed minimum (GPDB 045-2)
    # option D is not used for the MTBC-only sample; its threshold has the call DP floor of this engine (E5)
    ap = json.loads((on / "provenance" / "stages" / "MIX1" / "assessability.json").read_text())["params"]
    assert ap["f13_option_d"] is False and ap["call_dp_floor_source"] == "upstream.call_final_dp_cutoff"
    assert ap["low_depth_min_dp"] == 30 and co["scope"] == "mixed_infection_tier"
    # another reference list in the same output folder (--resume): a new index in its own folder, the first
    # folder kept as it was (PI 11-29 pm 3 1b; the 2.1 development code reused the first index)
    other = [*h1[:-2], "--set", "coinfection.ntm_reference_species=Mycobacterium intracellulare"]
    cp = run([*base, "--outdir", str(on), *other, "--resume"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    co2 = _fields(on / "12_Coinfection" / "MIX1.coinfection.tsv")
    assert co2["panel"].startswith("Mycobacterium intracellulare|GCF_023278525.2|")
    assert co2["reference_key"] != co["reference_key"] and co2["reference_sha256"] != co["reference_sha256"]
    second = on / "coinfection" / "reference" / co2["reference_key"]
    assert (second / "competitive.done").read_text().strip() == co2["reference_sha256"]
    assert "\tMycobacterium intracellulare\tGCF_023278525.2\t" in (second / "panel.tsv").read_text()
    assert (first / "competitive.done").read_text().strip() == co["reference_sha256"]
    assert co2["mtbc_specific_fragments"] == "40"
    # coinfection.mtbc_only_reads false (the release fallback, PI 11-29 1-2): same tier, all reads
    fb = tmp_path / "fallback"
    cp = run([*base, "--outdir", str(fb), *h1, "--set", "coinfection.mtbc_only_reads=false"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    fb_call = _fields(fb / "8_Kraken2" / "MIX1.species_call.tsv")
    assert fb_call["coinfection_status"] == "mixed_infection_suspected"
    with (fb / "T.gDST_summary.tsv").open() as h:
        fb_row = next(csv.DictReader(h, delimiter="\t"))
    assert "DR from all reads (no MTBC-only read filter)" in fb_row["Note"]
    stage = json.loads((fb / "provenance" / "stages" / "MIX1" / "variants.json").read_text())
    assert stage["inputs"]["v1_vcf"]["path"].endswith("6_Variant_Call/MIX1_filtered.vcf")
    assert not (fb / "12_Coinfection").exists()
    # rule off: no tier, the stage does not apply, the variants read the v1 calls (v2.0)
    off = tmp_path / "off"
    cp = run([*base, "--outdir", str(off)], resources_dir)
    assert cp.returncode == 0, cp.stderr
    man = json.loads((off / "provenance" / "run_manifest.json").read_text())
    st = {(r["sample"], r["stage"]): r["status"] for r in man["stages"]}
    assert st[("MIX1", "coinfection_reads")] == "not_applicable"
    stage = json.loads((off / "provenance" / "stages" / "MIX1" / "variants.json").read_text())
    assert stage["inputs"]["v1_vcf"]["path"].endswith("6_Variant_Call/MIX1_filtered.vcf")
    # default rule (PI 11-29 pm 3 2): gma_sdb is not read, no reference is chosen, and the judgement files
    # do not depend on the H1 option 2 settings (reference list; MTBC-only reads off)
    assert "not read" in man["resources"]["gma_sdb"]["version"]
    assert "coinfection_panel" not in man["resources"]
    assert not (off / "coinfection").exists() and not (off / "12_Coinfection").exists()
    for name, extra in (("list", ["--set", "coinfection.ntm_reference_species=Mycobacterium fortuitum"]),
                        ("all_reads", ["--set", "coinfection.mtbc_only_reads=false"])):
        cp = run([*base, "--outdir", str(tmp_path / name), *extra], resources_dir)
        assert cp.returncode == 0, cp.stderr
        assert _judgement(tmp_path / name) == _judgement(off), name


def _judgement(out: Path) -> dict[str, bytes]:
    """The judgement files of an interpret folder (as scripts/determinism_compare.py)."""
    files = [out / "T.drug_calls.tsv", out / "T.variants.tsv", out / "T.gDST_summary.tsv",
             *(out / "10_Judgement").rglob("*")]
    found = {p.relative_to(out).as_posix(): p.read_bytes() for p in files if p.is_file()}
    assert "T.drug_calls.tsv" in found and any(k.startswith("10_Judgement/") for k in found)
    return found


def test_competitive_scope_by_ntm_fraction(resources_dir: Path, tmp_path: Path) -> None:
    """coinfection.competitive_min_ntm_fraction (PI 11-29 am 3 2b): an MTBC rank 1 sample with a large NTM
    fraction gets the competitive alignment only when the key is set (default 0 = off, the tier only)."""
    exe = require_command("gmawgs")
    require_tools("bwa", "samtools", "bcftools", "bedtools")
    reference = resources_dir / "reference" / "NC_000962.3" / "NC_000962.3.fasta"
    out = make_v1_sample(tmp_path / "v1", "NTF1", [("Mycobacterium tuberculosis", 1773, 70000, 0.7),
                                                    ("Mycobacterium avium", 1764, 30000, 0.3)], qc=QC_MTBC)
    write_v1_bam(out, "NTF1", reference, snvs={761110: "T"})
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text(f"sample_id\tv1_output_dir\nNTF1\t{out}\n")
    base = [exe, "interpret", "--samplesheet", str(sheet), "--batch", "T", "--set", "species.enabled=false",
            "--set", "low_depth.rule=A", "--set", "coinfection.ntm_reference_species=Mycobacterium avium"]
    off = tmp_path / "off"
    cp = run([*base, "--outdir", str(off)], resources_dir)
    assert cp.returncode == 0, cp.stderr
    man = json.loads((off / "provenance" / "run_manifest.json").read_text())
    assert {(r["sample"], r["stage"]): r["status"] for r in man["stages"]}[("NTF1", "coinfection_reads")] \
        == "not_applicable"
    on = tmp_path / "on"
    cp = run([*base, "--outdir", str(on), "--set", "coinfection.competitive_min_ntm_fraction=0.25"],
             resources_dir)
    assert cp.returncode == 0, cp.stderr
    co = _fields(on / "12_Coinfection" / "NTF1.coinfection.tsv")
    assert co["scope"] == "ntm_fraction" and co["mtbc_specific_fragments"] == "40"
    stage = json.loads((on / "provenance" / "stages" / "NTF1" / "variants.json").read_text())
    assert stage["inputs"]["v1_vcf"]["path"].endswith("12_Coinfection/NTF1.mtbc_only.vcf")
    with (on / "T.gDST_summary.tsv").open() as h:
        row = next(csv.DictReader(h, delimiter="\t"))
    note = "Non-MTBC fraction 0.300 (Mycobacterium avium) at or above 0.25, DR from MTBC-specific reads only"
    assert [k for k, v in row.items() if note in v] == ["Note"], row


TIER = ["--set", "species.coinfection_rule=true", "--set", "species.coinfection_tier_basis=competitive_ratio",
        "--set", "species.coinfection_entry_min_fraction=0.02", "--set", "coinfection.trace_min_ratio=0.2125",
        "--set", "coinfection.mixed_min_ratio=0.6",
        "--set", "coinfection.ntm_reference_species=Mycobacterium avium"]


def _filtered_reads(out: Path, sample: str, reference: Path, start: int = 761000, pairs: int = 40) -> None:
    """v1 filtered read pairs (2_Filtered_Fastq) from H37Rv rpoB: 100-bp mates of 300-bp fragments, one start
    per pair (no duplicates)."""
    import gzip

    from conftest import read_reference
    seq = read_reference(reference)
    comp = str.maketrans("ACGT", "TGCA")
    d = out / "2_Filtered_Fastq"
    d.mkdir(parents=True, exist_ok=True)
    with gzip.open(d / f"{sample}_Filtered_R1.fastq.gz", "wt") as r1, \
            gzip.open(d / f"{sample}_Filtered_R2.fastq.gz", "wt") as r2:
        for i in range(pairs):
            a = start + 3 * i - 1
            m1, m2 = seq[a:a + 100], seq[a + 200:a + 300].translate(comp)[::-1]
            r1.write(f"@p{i}/1\n{m1}\n+\n{'I' * 100}\n")
            r2.write(f"@p{i}/2\n{m2}\n+\n{'I' * 100}\n")


def test_competitive_tier_end_to_end(resources_dir: Path, tmp_path: Path) -> None:
    """PI 11-30 option (ra) (species.coinfection_tier_basis competitive_ratio): an NTM-rank-1 sample with an
    MTBC fraction >= the entry value goes to the competitive alignment whatever its gate (here below the WGS
    E1 minimum); r and L set the tier. MIX1 (v1 BAM, 40 MTBC-specific fragments in rpoB: r 1.0, L 1): mixed
    with L >= 1, DR from the MTBC-only reads; not reported with L >= 3 (the Hyb value). LOW1 (MTBC fraction
    0.05, no v1 BAM: v1 stops below its gate): the v1 filtered reads are aligned to H37Rv for the tier; mixed
    without DR call."""
    exe = require_command("gmawgs")
    require_tools("bwa", "samtools", "bcftools", "bedtools")
    reference = resources_dir / "reference" / "NC_000962.3" / "NC_000962.3.fasta"
    v1 = tmp_path / "v1"
    mix = make_v1_sample(v1, "MIX1", [("Mycobacterium avium", 1764, 800, 0.8),
                                      ("Mycobacterium tuberculosis", 1773, 200, 0.2)], qc=QC_MTBC)
    write_v1_bam(mix, "MIX1", reference, snvs={761110: "T"})
    low = make_v1_sample(v1, "LOW1", [("Mycobacterium avium", 1764, 950, 0.95),
                                      ("Mycobacterium tuberculosis", 1773, 50, 0.05)])
    _filtered_reads(low, "LOW1", reference)
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text(f"sample_id\tv1_output_dir\nMIX1\t{mix}\nLOW1\t{low}\n")
    base = [exe, "interpret", "--samplesheet", str(sheet), "--batch", "T", "--set", "species.enabled=false",
            "--set", "low_depth.rule=A", *TIER, *keys_off("WGS")]  # the v2.1 H1 tier (PI 12-03 night 19)
    on = tmp_path / "on"
    cp = run([*base, "--outdir", str(on), "--set", "coinfection.tier_min_loci=1"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    for s in ("MIX1", "LOW1"):  # the species stage marks the candidate; the gate comes from the tier
        call = _fields(on / "8_Kraken2" / f"{s}.species_call.tsv")
        assert (call["mtbc_gate"], call["coinfection_status"]) == ("MTBC_NOT_DETECTED",
                                                                   "competitive_candidate")
    co = _fields(on / "12_Coinfection" / "MIX1.coinfection.tsv")
    assert (co["scope"], co["read_source"], co["mtbc_ratio"], co["tier_loci"], co["tier_loci_list"]) == (
        "competitive_tier", "v1 BAM", "1.0", "1", "rpoB")
    assert (co["coinfection_tier"], co["dr_reads"], co["tier_min_loci"]) == ("mixed_infection_suspected",
                                                                             "mtbc_only", "1")
    stage = json.loads((on / "provenance" / "stages" / "MIX1" / "variants.json").read_text())
    assert stage["inputs"]["v1_vcf"]["path"].endswith("12_Coinfection/MIX1.mtbc_only.vcf")
    lo = _fields(on / "12_Coinfection" / "LOW1.coinfection.tsv")
    assert lo["read_source"].startswith("v1 filtered reads aligned to H37Rv by this engine")
    assert (lo["mtbc_specific_fragments"], lo["tier_loci_list"]) == ("40", "rpoB")
    assert (lo["coinfection_tier"], lo["dr_reads"]) == ("mixed_infection_suspected", "none")
    assert any((on / "coinfection" / "reference").glob("h37rv_*/h37rv.done"))
    # no output-folder path in the MTBC-only files (determinism check 11-30): the synthetic v1 BAM has no @RG,
    # so the VCF sample column is the sample, and no @PG lines with paths are added
    import pysam
    for s in ("MIX1", "LOW1"):
        chrom = next(x for x in (on / "12_Coinfection" / f"{s}.mtbc_only.vcf").read_text().splitlines()
                     if x.startswith("#CHROM"))
        assert chrom.split("\t")[9] == s, chrom
        with pysam.AlignmentFile(str(on / "12_Coinfection" / f"{s}.mtbc_only.bam")) as b:
            assert str(on) not in str(b.header) and str(tmp_path) not in str(b.header)
    man = json.loads((on / "provenance" / "run_manifest.json").read_text())
    st = {(r["sample"], r["stage"]): r["status"] for r in man["stages"]}
    assert st[("MIX1", "judgement")] == "executed" and st[("LOW1", "judgement")] == "not_applicable"
    with (on / "T.gDST_summary.tsv").open() as h:
        rows = {r["Sample"]: r for r in csv.DictReader(h, delimiter="\t")}
    assert rows["MIX1"]["Mixed_infection_status"] == "mixed_infection_suspected"
    assert rows["MIX1"]["Note"].startswith("Mixed infection suspected (NTM rank 1, MTBC rank 2), DR from "
                                           "MTBC-specific reads only (competitive alignment)")
    assert rows["MIX1"]["RIF_gDST"] == "R"
    assert rows["LOW1"]["Mixed_infection_status"] == "mixed_infection_suspected"
    assert rows["LOW1"]["Note"] == ("Mixed infection suspected (NTM rank 1, MTBC rank 2, MTBC-specific "
                                    "fragment ratio 1.0000, loci 1), no DR call (no v1 alignment: below the "
                                    "v1 MTBC gate)")
    assert rows["LOW1"]["RIF_gDST"] == "N/A"
    prov = {r.split("\t")[0]: r for r in (on / "T.provenance.tsv").read_text().splitlines()[1:]}
    assert "\tcompetitive_ratio\t0.02\t0.2125\t0.6\t1\t" in prov["MIX1"]
    # L >= 3 (the Hyb value): one locus is not enough for any tier
    three = tmp_path / "three"
    cp = run([*base, "--outdir", str(three), "--set", "coinfection.tier_min_loci=3"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    with (three / "T.gDST_summary.tsv").open() as h:
        rows = {r["Sample"]: r for r in csv.DictReader(h, delimiter="\t")}
    assert rows["MIX1"]["Mixed_infection_status"] == "not_reported"
    assert rows["MIX1"]["Note"] == ("MTBC not detected (MTBC-specific fragment ratio 1.0000, loci 1: below "
                                    "the trace criteria, NTM rank 1)")
    assert rows["MIX1"]["RIF_gDST"] == "N/A"
