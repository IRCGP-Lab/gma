"""CLI end to end on synthetic v1 folders (installed wrapper commands)."""

from __future__ import annotations

import gzip
import json
import subprocess
from pathlib import Path

import pytest
from conftest import QC_MTBC, make_v1_sample, pin_threads, require_command, write_v1_bam

from gma_core.interpret import read_stats as rs

pytestmark = pytest.mark.resources


# species module (§89) off: the synthetic v1 folders hold no FASTQ; low_depth.rule (default B+, §92 draft) is
# set to A for the F13 expectations below and stays the last pair (the resume test replaces it)
RULE = ["--set", "species.enabled=false", "--set", "low_depth.rule=A"]


def run(cmd: list[str], env_resources: Path) -> subprocess.CompletedProcess[str]:
    import os
    env = {**os.environ, "GMA_V2_RESOURCES": str(env_resources)}
    return subprocess.run(pin_threads(cmd), capture_output=True, text=True, env=env, check=False)


def ref(resources: Path) -> Path:
    return resources / "reference" / "NC_000962.3" / "NC_000962.3.fasta"


@pytest.mark.parametrize("command, assay", [("gmawgs", "WGS"), ("gmahyb", "Hyb"), ("gmaamp", "Amp")])
def test_version(command: str, assay: str, resources_dir: Path) -> None:
    # version strings from the packages (release checklist B1 changes them without touching this test)
    import importlib

    import gma_core

    exe = require_command(command)
    wrapper = importlib.import_module(command).__version__
    assert wrapper == gma_core.__version__
    for args in (["--version"], ["version"]):
        cp = run([exe, *args], resources_dir)
        assert cp.returncode == 0, cp.stderr
        assert cp.stdout.startswith(f"{command} {wrapper} (gma-core {gma_core.__version__};")
        assert "; release;" in cp.stdout
        assert cp.stdout.rstrip().endswith(f"assay {assay}")


def test_config_show(resources_dir: Path, tmp_path: Path) -> None:
    exe = require_command("gmawgs")
    cp = run([exe, "config", "show"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    assert "species.mtbc_gate_min_fraction" in cp.stdout and "assay_default" in cp.stdout
    assert "interpretation.r_vaf_threshold" in cp.stdout and "gma_rdb" in cp.stdout
    assert "Non-default parameters: none" in cp.stdout
    user = tmp_path / "user.toml"
    user.write_text("[interpretation]\nr_vaf_threshold = 0.8\n")
    cp = run([exe, "config", "show", "--json", "--config", str(user), "--threads", "4"], resources_dir)
    obj = json.loads(cp.stdout)
    assert obj["parameters"]["interpretation.r_vaf_threshold"]["source"] == "config_file"
    assert obj["parameters"]["run.threads"]["source"] == "cli"
    assert [p["name"] for p in obj["non_default_parameters"]] == [
        "interpretation.r_vaf_threshold", "run.threads"]
    cp = run([exe, "config", "show", "--set", "species.mtbc_gate_min_fraction=0.2"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    assert "Non-default parameters: species.mtbc_gate_min_fraction=0.2 (cli)" in cp.stdout
    assert "Resource: mtbc_taxids database=K2_DB_standard_251015 entries=171" in cp.stdout
    for item in ("species.kraken2_db=species_v1", "species.mtbc_root_taxid=1"):
        cp = run([exe, "config", "show", "--set", item], resources_dir)
        assert cp.returncode == 2 and "not user-overridable" in cp.stderr


def test_interpret_refuses_bracken_threshold_override(resources_dir: Path, tmp_path: Path) -> None:
    exe = require_command("gmahyb")
    v1 = tmp_path / "v1"
    make_v1_sample(v1, "A", [("Mycobacterium tuberculosis", 1773, 900, 1.0)], qc=QC_MTBC, assay="Hyb")
    sheet = _sheet(tmp_path, v1, ["A"])
    cp = run([exe, "interpret", "--samplesheet", str(sheet), "--outdir", str(tmp_path / "o"),
              *RULE, "--set", "species.bracken_threshold=0"], resources_dir)
    assert cp.returncode == 2 and "existing v1 Bracken output" in cp.stderr


def test_interpret_refuses_calling_block_thresholds(resources_dir: Path, tmp_path: Path) -> None:
    """v2.0.1 (§92 D4): upstream.call_* apply to run only; the default value is accepted."""
    exe = require_command("gmahyb")
    v1 = tmp_path / "v1"
    make_v1_sample(v1, "A", [("Mycobacterium tuberculosis", 1773, 900, 1.0)], qc=QC_MTBC, assay="Hyb")
    sheet = _sheet(tmp_path, v1, ["A"])
    cp = run([exe, "interpret", "--samplesheet", str(sheet), "--outdir", str(tmp_path / "o"),
              *RULE, "--set", "upstream.call_qual_cutoff=50"], resources_dir)
    assert cp.returncode == 2 and "upstream.call_qual_cutoff: the calling-block thresholds" in cp.stderr
    assert not (tmp_path / "o").exists()


def test_config_show_calling_block_thresholds(resources_dir: Path) -> None:
    """v2.0.1 (§92 D4): assay defaults of upstream.call_* (v1 launcher values); mpileup -d/-L stay fixed."""
    for exe, q, d in (("gmawgs", "30", "0.01"), ("gmahyb", "100", "0.1"), ("gmaamp", "30", "0.03")):
        cp = run([require_command(exe), "config", "show"], resources_dir)
        assert cp.returncode == 0, cp.stderr
        rows = {x.split()[0]: x.split() for x in cp.stdout.splitlines() if x.startswith("upstream.call_")}
        assert len(rows) == 8
        assert rows["upstream.call_qual_cutoff"][1:3] == [q, q]  # value, default
        assert rows["upstream.call_final_min_alt_fraction"][1:3] == [d, d]
        cp = run([require_command(exe), "config", "show", "--set", "upstream.call_qual_cutoff=60"],
                 resources_dir)
        assert cp.returncode == 0
        assert "Non-default parameters: upstream.call_qual_cutoff=60 (cli)" in cp.stdout
        cp = run([require_command(exe), "config", "show", "--set", "low_depth.mpileup_max_depth=100"],
                 resources_dir)
        assert cp.returncode == 2 and "not user-overridable" in cp.stderr


def test_run_refuses_missing_fastq_before_any_output(resources_dir: Path, tmp_path: Path) -> None:
    exe = require_command("gmawgs")
    sheet = tmp_path / "run.tsv"
    sheet.write_text("sample_id\tfastq_r1\tfastq_r2\nA\t/x_R1.fq.gz\t/x_R2.fq.gz\n")
    cp = run([exe, "run", "--samplesheet", str(sheet), "--outdir", str(tmp_path / "o")], resources_dir)
    assert cp.returncode == 3 and "fastq_r1 not found" in cp.stderr
    assert not (tmp_path / "o").exists()


def test_run_from_bam_sheet_columns(resources_dir: Path, tmp_path: Path) -> None:
    exe = require_command("gmawgs")
    sheet = tmp_path / "run_bam.tsv"
    sheet.write_text("sample_id\tfastq_r1\tfastq_r2\nA\t/x_R1.fq.gz\t/x_R2.fq.gz\n")
    cp = run([exe, "run", "--from-bam", "--samplesheet", str(sheet), "--outdir", str(tmp_path / "o")],
             resources_dir)
    assert cp.returncode != 0 and "bam" in cp.stderr
    assert not (tmp_path / "o").exists()


def test_missing_resources_fails(tmp_path: Path) -> None:
    exe = require_command("gmawgs")
    cp = run([exe, "config", "show", "--resources", str(tmp_path / "none")], tmp_path / "none")
    assert cp.returncode == 4 and "resource directory does not exist" in cp.stderr


def _sheet(tmp_path: Path, v1root: Path, samples: list[str], name: str = "sheet.tsv") -> Path:
    sheet = tmp_path / name
    sheet.write_text("sample_id\tv1_output_dir\n"
                     + "".join(f"{s}\t{v1root / s / 'output'}\n" for s in samples))
    return sheet


def _stage_status(outdir: Path) -> dict[tuple[str, str], str]:
    m = json.loads((outdir / "provenance" / "run_manifest.json").read_text())
    return {(r["sample"], r["stage"]): r["status"] for r in m["stages"]}


def test_interpret_manifests_resume_and_parameter_change(resources_dir: Path, tmp_path: Path) -> None:
    exe = require_command("gmawgs")
    v1 = tmp_path / "v1"
    out_mtb = make_v1_sample(v1, "MTB1", [("Mycobacterium tuberculosis", 1773, 90000, 0.9),
                                          ("Mycobacterium avium", 1764, 10000, 0.1)], qc=QC_MTBC)
    write_v1_bam(out_mtb, "MTB1", ref(resources_dir), snvs={761110: "T"})
    # v2.2 item 24 sources of MTB1 (read_stats): seqkit logs, filtered reads (100 per file = FastQC), markdup
    (out_mtb / "1_fastq_validate").mkdir()
    (out_mtb / "2_Filtered_Fastq").mkdir()
    for r in ("R1", "R2"):
        (out_mtb / "1_fastq_validate" / f"MTB1_{r}.log").write_text(
            "file format type num_seqs sum_len min_len avg_len max_len\n"
            f"MTB1_{r}.fastq.gz FASTQ DNA 100 15,000 150 150.0 150\n")
        with gzip.open(out_mtb / "2_Filtered_Fastq" / f"MTB1_Filtered_{r}.fastq.gz", "wt") as fq:
            fq.write("".join(f"@m{i}\n{'A' * 120}\n+\n{'5' * 20}{'I' * 100}\n" for i in range(100)))
    (out_mtb / "4_Aligned_Bams" / "MTB1_dup_removed.out").write_text("PAIRED: 1000\nDUPLICATE PAIR: 30\n")
    make_v1_sample(v1, "NTM1", [("Mycobacteroides abscessus", 36809, 990, 0.99)])
    make_v1_sample(v1, "NOBR1", None, kreport=True)
    sheet = _sheet(tmp_path, v1, ["MTB1", "NTM1", "NOBR1"])
    out = tmp_path / "out"
    base = [exe, "interpret", "--samplesheet", str(sheet), "--outdir", str(out), "--batch", "T"]
    # low_depth.rule default B+ (§92 draft output rule 6): no --set needed
    out_default = tmp_path / "out_default"
    cp = run([*base[:-4], "--outdir", str(out_default), "--batch", "T", "--set", "species.enabled=false"],
             resources_dir)
    assert cp.returncode == 0, cp.stderr
    rc = json.loads((out_default / "provenance" / "resolved_config.json").read_text())
    assert rc["parameters"]["low_depth.rule"]["value"] == "B+"
    assert rc["parameters"]["low_depth.rule"]["source"] != "cli"
    assert "low_depth.rule" not in rc["non_default_parameters"]
    # §95 R1: the effective stage limits in resolved_config.json, the peaks in run_manifest.json
    assert rc["resources"]["stage_limits"]["ani"] == 1
    m0 = json.loads((out_default / "provenance" / "run_manifest.json").read_text())
    assert "stage_peak" in m0["capacity"] and m0["capacity"]["stage_limits"]["ani"] == 1
    base += RULE
    cp = run(base, resources_dir)
    assert cp.returncode == 0, cp.stderr
    prov = out / "provenance"
    manifest = json.loads((prov / "run_manifest.json").read_text())
    assert manifest["status"] == "completed" and manifest["development_build"] is False
    assert manifest["build_status"] == "release" and manifest["development_value"] is None
    assert manifest["unimplemented_columns"] == []  # v2.2 item 24: the seven QC columns are implemented
    assert manifest["not_applicable_columns"] == {
        "species module off (species.enabled false, or batch mode)": sorted([
            "Species_call", "Species_category", "Species_group", "Species_evidence", "Species_ANI",
            "Species_second", "Species_note", "Species_erm41_state", "Species_level", "Species_level_score",
            "Species_candidates", "Species_confidence"]),  # v2.1: spec v2.5 #13-#16
        rs.NO_RAW_READS: ["Q30_bases_rate_raw"], rs.WGS_NO_KREPORT_RUN: ["Classified_rate"]}  # v2.2 item 24
    assert manifest["resolved_config_sha256"]
    assert (prov / "resolved_config.json").is_file()
    for s in ("MTB1", "NTM1", "NOBR1"):
        assert json.loads((prov / "stages" / s / "v1_inputs.json").read_text())["status"] == "completed"
    summary = (out / "T.gDST_summary.tsv").read_text().splitlines()
    assert len(summary) == 4
    st = _stage_status(out)
    # species stages (§89): switched off here (species.enabled false; the synthetic v1 folders hold no FASTQ)
    species_stages = ("species_reads", "species_loci", "species_ani", "species_call")
    assert {k: v for k, v in st.items() if v != "executed"} == {
        **{(s, stage): "not_applicable" for s in ("NTM1", "NOBR1")
           for stage in ("depth", "pileup", "assessability", "variants", "lineage", "spoligotype_value",
                         "judgement")},
        **{(s, stage): "not_applicable" for s in ("MTB1", "NTM1", "NOBR1") for stage in species_stages},
        **{(s, "coinfection_reads"): "not_applicable" for s in ("MTB1", "NTM1", "NOBR1")},  # v2.1 H1 off
        **{(s, "filtered_fastq"): "not_applicable" for s in ("MTB1", "NTM1", "NOBR1")},  # v2.2 3.6 none
        ("_batch", "run_qc"): "not_applicable",  # v2.2 3.1 (Hyb only, switches off)
    }
    prov_rows = (out / "T.provenance.tsv").read_text().splitlines()
    assert prov_rows[0].split("\t")[:3] == ["Sample", "Upstream", "Upstream_server"]
    ptab = {r.split("\t")[0]: r.split("\t") for r in prov_rows[1:]}
    assert ptab["NTM1"][5:7] == ["no BAM", "not compared"] and ptab["MTB1"][1] == "v1 output folder"
    assert ptab["MTB1"][7:10] == [ptab["MTB1"][7], "0.1", "v1 Bracken"] and float(ptab["MTB1"][7]) >= 0.1
    # v2.1 E3 (PI 11-29, on for every assay): the gate from the Kraken2 report when Bracken output is missing
    assert ptab["NOBR1"][7:10] == ["0.000000", "0.1", "Kraken2 report (no Bracken output)"]
    from gma_core.interpret.provenance_table import PROVENANCE_COLUMNS
    nob = dict(zip(PROVENANCE_COLUMNS, ptab["NOBR1"], strict=True))  # v2.1 GPDB 045-2 rule settings
    assert [nob[c] for c in ("MTBC_gate_min_reads", "Coinfection_rule", "Coinfection_trace_min_reads",
                             "Coinfection_mixed_min_reads", "Not_in_database_rule", "Kraken_report_gate",
                             "Coinfection_MTBC_only_reads", "Coinfection_competitive_min_NTM_fraction",
                             "Coinfection_tier_basis", "Coinfection_entry_min_fraction",
                             "Coinfection_trace_min_ratio", "Coinfection_mixed_min_ratio",
                             "Coinfection_tier_min_loci", "Evidence_engine_check")] == [
        "14473", "off", "0", "0", "on", "on", "on", "0.0", "bracken_reads", "0.0", "0.0", "0.0", "0",
        "-"]  # WGS E1 14473 (PI 11-30); H1 off; v2.2 3.4 not_in_database_rule on (WGS profile)
    from gma_core.interpret.provenance_table import PROVENANCE_COLUMNS_V22  # r6.15 R6.15-1, -2
    assert [nob[c] for c in PROVENANCE_COLUMNS_V22] == [  # v2.2 release defaults (PI 12-03 night 19)
        "on", "non_r", "100", "3", "lineage_associated_deletions_v1.tsv 1a8af4473606", "on", "all", "0.02",
        "off", "1.0", "off", "note", "refilter", "-", "-", "-", "v1", "-"]  # GPDB 049-1: batch-interpret only
    sp = json.loads((prov / "stages" / "MTB1" / "species_call.json").read_text())
    assert sp["reason"] == "species.enabled false (species module off)"
    head = summary[0].split("\t")
    assert head[4:11] == ["Species_call", "Species_category", "Species_group", "Species_evidence",
                          "Species_ANI", "Species_second", "Species_note"]
    assert all(r.split("\t")[4] == "N/A" for r in summary[1:])
    assert not any("NA_DEV" in r for r in summary)
    # F13: depth 40 at 761050-761149 (synthetic BAM); WGS with option D (§85): assessable from DP 10
    drugs = {r.split("\t")[1]: r.split("\t") for r in
             (out / "9_Assessability" / "MTB1.drug_assessability.tsv").read_text().splitlines()[1:]}
    cols = (out / "9_Assessability" / "MTB1.drug_assessability.tsv").read_text().splitlines()[0]
    rif = dict(zip(cols.split("\t"), drugs["RIF"], strict=True))
    assert rif["b_positions"] == "90" and rif["rule_A"] == "Not assessable (low depth)"
    assert rif["rule_B"] == "Assessable" and rif["b_partial"] == "yes"
    assert rif["rule_C"] == "Not assessable (low depth)" and rif["result"] == rif["rule_A"]
    assert 0 < int(rif["b_below"]) < 90  # rpoB B positions in 761050-761149 are deep
    inh = dict(zip(cols.split("\t"), drugs["INH"], strict=True))
    assert inh["rule_B"] == "Not assessable (low depth)" and inh["b_outside_regions"] == "0"
    assert inh["b_large_deletion_excluded"] == "907"  # katG 3' large deletions (DECISIONS §81)
    assert rif["rule_Bplus"] == "Not assessable (low depth)"  # RRDR partly at depth 0
    table = (out / "T.low_depth_assessability.tsv").read_text().splitlines()
    assert len(table) == 1 + 20 and all(r.startswith("MTB1\t") for r in table[1:])
    # F9 fast path: the synthetic rpoB SNV, recounted from the BAM, annotated, csq checked
    var = (out / "6_Variant_Call" / "MTB1.variants_annotated.tsv").read_text().splitlines()
    head = var[0].split("\t")
    v = dict(zip(head, var[1].split("\t"), strict=True))
    assert len(var) == 2 and (v["pos"], v["alt"], v["gene"]) == ("761110", "T", "rpoB")
    assert v["ad_alt"] == "40" and v["allele_vaf"] == "1.0000" and v["alt_fragments"] == "40"
    assert v["csq_check"] in ("agree", "N/A") and v["name"].startswith("rpoB_")
    header = summary[0].split("\t")
    rows = {r.split("\t")[0]: dict(zip(header, r.split("\t"), strict=True)) for r in summary[1:]}
    # non-MTBC sample: read-level QC filled, alignment-based columns N/A (DECISIONS §79)
    ntm = rows["NTM1"]
    assert ntm["Total_reads_raw"] == "200" and ntm["Q30_reads_rate_filtered"] == "90.00"
    for col in ("Coverage_depth", "Mapped_reads", "Mapping_quality", "1X_coverage_rate",
                "Duplication_rate", "QC_Status", "RIF_gDST", "Main_lineage"):
        assert ntm[col] == "N/A", col
    assert ntm["Note"] == "MTBC not detected (fraction 0.000 < 0.10)"
    assert rows["MTB1"]["Coverage_depth"] == "70.17" and rows["MTB1"]["QC_Status"] == "PASS"
    # MTBC fraction 0.900 is below the WGS T (0.90868): flagged, calls unchanged (DECISIONS §81)
    assert rows["MTB1"]["Note"].startswith("Possible mixed or contaminated sample (MTBC fraction 0.900, "
                                           "top non-MTBC: Mycobacterium avium 0.100);")
    # the synthetic BAM covers 761050-761149 only: every other large-deletion gene has no reads
    # (v1 method: deleted), R by the WHO LoF rule in v2.1 (DECISIONS §75); v2.2 3.10 (release default,
    # PI 12-03 night 19): the sample fails the WHO depth QC (median 0x), so these deletion calls are not
    # assessable
    assert "Other resistance" not in rows["MTB1"]["Note"] and rows["MTB1"]["INH_gDST"] != "R"
    assert "DR type incomplete: RIF, INH," in rows["MTB1"]["Note"]
    qc_mtb = dict(line.split("\t", 1) for line in
                  (out / "5_QC" / "MTB1.qc_summary.tsv").read_text().splitlines()[1:])
    assert qc_mtb["Mixed_flag"] == "yes" and qc_mtb["Mixed_threshold_status"] == "final"
    # Bracken failed: v2.1 E3 (PI 11-29, §81 change) evaluates the gate from the Kraken2 report (0 reads ->
    # MTBC not detected); species not determined; no alignment or resistance input is read
    nobr = rows["NOBR1"]
    assert nobr["Species"] == "Not determined" and nobr["Main_lineage"] == "N/A"
    assert nobr["RIF_gDST"] == "N/A" == nobr["RIF_Mutation"]
    assert nobr["QC_Status"] == "N/A" and nobr["Coverage_depth"] == "N/A"
    assert nobr["Note"] == "MTBC not detected (Kraken2 report, no Bracken output: fraction 0.000 < 0.10)"
    assert nobr["Total_reads_raw"] == "200"
    # v2.2 item 24 (read_stats): exact values from the v1 files; N/A where the v1 folder has no source
    mtb = rows["MTB1"]
    assert (mtb["Total_bases_raw"], mtb["Total_bases_filtered"], mtb["Q30_bases_rate_filtered"]) == (
        "30000", "24000", "83.33")
    assert (mtb["Duplicated_reads"], mtb["Duplication_rate"]) == ("30", "3.00")
    assert mtb["Q30_bases_rate_raw"] == mtb["Classified_rate"] == "N/A"  # interpret; WGS v1 without kreport
    assert nobr["Classified_rate"] == "0.00"  # Bracken failed: the Kraken2 report is kept (all unclassified)
    assert rows["NTM1"]["Total_bases_raw"] == rows["NTM1"]["Duplicated_reads"] == "N/A"
    for s in ("NTM1", "NOBR1"):
        qc_inputs = json.loads((prov / "stages" / s / "qc.json").read_text())["inputs"]
        assert not [k for k in qc_inputs if k.startswith("qc_")], s
    # one mpileup pass (§88(draft)): the pileup stage writes the depth QC and the option D recall
    # from a single whole-reference bcftools mpileup
    pile = json.loads((prov / "stages" / "MTB1" / "pileup.json").read_text())
    mp = [c["argv"] for c in pile["commands"] if c["argv"][:2] == ["bcftools", "mpileup"]]
    assert len(mp) == 1 and "-R" not in mp[0] and mp[0][2:7] == ["-B", "-d", "8000", "-L", "8000"]
    assert set(pile["outputs"]) == {"depth_qc", "nodp", "v1filters", "candidates"}
    depth_qc = dict(line.split("\t") for line in
                    (out / "5_QC" / "MTB1.sample_depth.tsv").read_text().splitlines()[1:])
    assert depth_qc["scope"] == "genome" and depth_qc["who_depth_qc"] == "FAIL"
    assert depth_qc["note"].startswith("Sample depth below WHO QC (median 0x, 0.00% of genome")
    species_inputs = json.loads((prov / "stages" / "MTB1" / "species.json").read_text())["inputs"]
    assert species_inputs["mtbc_taxids"]["sha256"] == (
        "db0c2abad732f9f9556343fbd50e0d0d8f21f0be22b6ac0db709b7be89c2166f")

    # v2.0.1 (§97): the same command in the existing folder continues there (same settings and inputs):
    # every stage skipped (or again not applicable)
    cp = run(base, resources_dir)
    assert cp.returncode == 0, cp.stderr
    assert "continuing the earlier run" in cp.stderr
    assert set(_stage_status(out).values()) == {"skipped", "not_applicable"}
    # other settings without --resume: the run does not start and names the difference
    cp = run([*base[:-2], "--set", "low_depth.rule=B"], resources_dir)
    assert cp.returncode != 0 and "setting low_depth.rule" in cp.stderr and "--restart" in cp.stderr

    # --resume: every stage skipped (or again not applicable)
    cp = run([*base, "--resume"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    assert set(_stage_status(out).values()) == {"skipped", "not_applicable"}

    # rule change: assessability, judgement and the assessability table re-run (depth is kept)
    cp = run([*base[:-2], "--resume", "--set", "low_depth.rule=B"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    st = _stage_status(out)
    assert st[("MTB1", "assessability")] == "executed" and st[("MTB1", "depth")] == "skipped"
    assert st[("_batch", "assessability_table")] == "executed"
    # v2.1: the deletion R calls hid the rule change, so the judgement was unchanged and the summary skipped;
    # v2.2 3.10 (release default): MTB1 fails the WHO depth QC, its deletion calls are not assessable and
    # rule B (Partial low depth: rpoB = Assessable) turns RIF from not assessable into U, so the summary
    # re-runs
    assert st[("_batch", "summary")] == "executed"
    lines = (out / "T.gDST_summary.tsv").read_text().splitlines()
    mtb1 = [dict(zip(lines[0].split("\t"), r.split("\t"), strict=True)) for r in lines[1:]
            if r.startswith("MTB1\t")][0]
    assert mtb1["RIF_gDST"] == "U" and "Uncertain: RIF" in mtb1["Note"]
    rif = [r for r in (out / "T.low_depth_assessability.tsv").read_text().splitlines()
           if "\tRIF\t" in r][0].split("\t")
    assert rif[-3:] == ["B", "Assessable", "Partial low depth: rpoB"]

    # parameter change: only the stage that uses it re-runs
    cp = run([*base, "--resume", "--mode", "whov3_tbp_lit"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    st = _stage_status(out)
    assert st[("_batch", "summary")] == "executed"
    assert all(v == "skipped" for (s, stage), v in st.items() if stage == "v1_inputs")
    assert "WHO v3 + TB-Profiler + Literature" in (out / "T.gDST_summary.tsv").read_text()
    runs = sorted((prov / "runs").glob("*.run_manifest.json"))
    assert len(runs) == 5  # first run, continued run, three --resume runs (the refused run wrote nothing)

    # a changed gate cutoff re-runs species, qc and summary; the Note shows the resolved value
    cp = run([*base, "--resume", "--set", "species.mtbc_gate_min_fraction=0.95"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    st = _stage_status(out)
    assert all(v == "executed" for (_, stage), v in st.items() if stage in ("species", "summary"))
    assert all(v == "skipped" for (_, stage), v in st.items() if stage == "v1_inputs")
    rows = {r.split("\t")[0]: r for r in (out / "T.gDST_summary.tsv").read_text().splitlines()}
    assert "MTBC not detected (fraction 0.900 < 0.95)" in rows["MTB1"]
    manifest = json.loads((prov / "run_manifest.json").read_text())
    # run.max_threads: the fixed thread cap of the tests (conftest.pin_threads), a scheduling key that the
    # manifest lists among the non-default values
    assert [k for k in manifest["non_default_parameters"] if k != "run.max_threads"] == [
        "low_depth.rule", "species.enabled", "species.mtbc_gate_min_fraction"]
    # MTB1 fell below the gate: its F13 stages no longer apply
    st = _stage_status(out)
    assert st[("MTB1", "depth")] == "not_applicable"


@pytest.mark.parametrize("defect", ["no_kraken_output", "corrupt_bracken", "no_v1_dir", "truncated_fastqc"])
def test_interpret_fails_clearly_on_missing_or_corrupt_input(resources_dir: Path, tmp_path: Path,
                                                             defect: str) -> None:
    exe = require_command("gmawgs")
    v1 = tmp_path / "v1"
    out_a = make_v1_sample(v1, "A", [("Mycobacterium tuberculosis", 1773, 900, 1.0)], qc=QC_MTBC)
    out_b = make_v1_sample(v1, "B", [("Mycobacterium tuberculosis", 1773, 900, 1.0)], qc=QC_MTBC)
    write_v1_bam(out_a, "A", ref(resources_dir))
    write_v1_bam(out_b, "B", ref(resources_dir))
    if defect == "no_kraken_output":
        (out_a / "8_Kraken2" / "A.S.braken").unlink()
        expected = "no Kraken2/Bracken output"
    elif defect == "corrupt_bracken":
        (out_a / "8_Kraken2" / "A.S.braken").write_text("garbage\n")
        expected = "malformed Bracken output"
    elif defect == "no_v1_dir":
        (out_a / "8_Kraken2" / "A.S.braken").unlink()
        (out_a / "8_Kraken2").rmdir()
        out_a = out_a.parent / "renamed"
        (v1 / "A" / "output").rename(out_a)
        expected = "v1_output_dir not found"
    else:
        p = out_a / "3_fastqc" / "A_R1_fastqc" / "fastqc_data.txt"
        p.write_text(p.read_text().rsplit(">>END_MODULE", 1)[0])
        expected = "truncated"
    sheet = _sheet(tmp_path, v1, ["A", "B"])
    out = tmp_path / "out"
    cp = run([exe, "interpret", "--samplesheet", str(sheet), "--outdir", str(out), *RULE],
             resources_dir)
    assert cp.returncode == 7, cp.stderr
    assert expected in cp.stderr
    manifest = json.loads((out / "provenance" / "run_manifest.json").read_text())
    assert manifest["status"] == "failed"
    st = _stage_status(out)
    assert st[("A", "v1_inputs")] == "failed" and st[("B", "v1_inputs")] == "executed"
    assert st[("_batch", "summary")] == "not_run"
    assert not list(out.glob("*.gDST_summary.tsv"))


def test_ani_max_concurrent_option(resources_dir: Path) -> None:
    """§95 R1: --ani-max-concurrent sets run.ani_max_parallel (order of the ANI stages only)."""
    exe = require_command("gmawgs")
    cp = run([exe, "config", "show", "--json", "--ani-max-concurrent", "2"], resources_dir)
    assert cp.returncode == 0, cp.stderr
    assert json.loads(cp.stdout)["parameters"]["run.ani_max_parallel"]["value"] == 2
    assert json.loads(cp.stdout)["parameters"]["run.ani_max_parallel"]["source"] == "cli"
