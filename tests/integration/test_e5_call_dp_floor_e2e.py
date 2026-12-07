"""v2.1 E5 safeguard end to end (PI 11-29 am 3, 2a): with the gma_rdb threshold lowered below the call DP
of the v1 run, the assessable threshold of the interpret path stays at the call DP (header of the v1 final
VCF), or at the v1 launcher value when the header does not give it. Synthetic v1 sample; no sample data.
"""

from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import pytest
from conftest import QC_MTBC, make_v1_sample, pin_threads, require_command, require_tools, write_v1_bam

pytestmark = [pytest.mark.integration, pytest.mark.resources]

FRAC = "(DP4[2]+DP4[3])/(DP4[0]+DP4[1]+DP4[2]+DP4[3])"


def interpret(exe: str, v1: Path, sample: str, outdir: Path, resources: Path, *extra: str) -> dict:
    sheet = outdir.parent / f"{outdir.name}.sheet.tsv"
    sheet.write_text(f"sample_id\tv1_output_dir\n{sample}\t{v1}\n")
    cmd = [exe, "interpret", "--samplesheet", str(sheet), "--batch", "T", "--outdir", str(outdir),
           "--set", "species.enabled=false", "--set", "low_depth.rule=A", *extra]
    cp = subprocess.run(pin_threads(cmd), capture_output=True, text=True, check=False,
                        env={**os.environ, "GMA_V2_RESOURCES": str(resources)})
    assert cp.returncode == 0, cp.stderr
    return json.loads((outdir / "provenance" / "stages" / sample / "assessability.json").read_text())


def test_threshold_not_below_the_v1_call_dp(resources_dir: Path, tmp_path: Path) -> None:
    exe = require_command("gmawgs")
    require_tools("samtools", "bcftools")
    reference = resources_dir / "reference" / "NC_000962.3" / "NC_000962.3.fasta"
    lowered = ["--set", "f13_option_d.enabled=false", "--set", "interpretation.low_depth_min_dp_WGS=10"]
    # 1. the v1 final VCF header gives the final filter DP 45: lowered rule 10 -> threshold 45
    mtbc = [("Mycobacterium tuberculosis", 1773, 100000, 1.0)]  # above the WGS E1 minimum (PI 11-30)
    out = make_v1_sample(tmp_path / "v1", "DPA", mtbc, qc=QC_MTBC)
    write_v1_bam(out, "DPA", reference)
    vcf = out / "6_Variant_Call" / "DPA_filtered.vcf"
    lines = vcf.read_text().splitlines()
    lines[1:1] = [f"##bcftools_viewCommand=view -e 'QUAL <= 30 || DP <= 30 || {FRAC} < 0.75' a.vcf; Date=x",
                  f"##bcftools_viewCommand=view -e 'DP <= 45 || {FRAC} < 0.01' b.vcf; Date=x"]
    vcf.write_text("\n".join(lines) + "\n")
    st = interpret(exe, out, "DPA", tmp_path / "a", resources_dir, *lowered)
    p = st["params"]
    assert (p["low_depth_min_dp"], p["low_depth_min_dp_rule"], p["call_dp_floor"]) == (45, 10, 45)
    assert p["call_dp_floor_source"] == "v1 final VCF header" and st["inputs"]["v1_vcf"]["path"].endswith(
        "DPA_filtered.vcf")
    # every read covers the RRDR at depth 40: below 45, so rifampicin is not assessable (rule A)
    rows = [r.split("\t") for r in (tmp_path / "a" / "9_Assessability" / "DPA.drug_assessability.tsv")
            .read_text().splitlines()]
    col = {c: i for i, c in enumerate(rows[0])}
    rif = next(r for r in rows[1:] if r[col["drug"]] in ("RIF", "Rifampicin", "rifampicin"))
    assert rif[col["result"]] == "Not assessable (low depth)" and int(rif[col["a_below"]]) > 0
    # 2. no command lines in the header (unknown call DP): the v1 launcher value of WGS (30)
    out = make_v1_sample(tmp_path / "v1b", "DPB", mtbc, qc=QC_MTBC)
    write_v1_bam(out, "DPB", reference)
    p = interpret(exe, out, "DPB", tmp_path / "b", resources_dir, *lowered)["params"]
    assert (p["low_depth_min_dp"], p["call_dp_floor"]) == (30, 30)
    assert p["call_dp_floor_source"] == "v1 launcher value of WGS (call DP unknown)"
    # 3. a rule above the floor is kept (the safeguard only raises)
    p = interpret(exe, out, "DPB", tmp_path / "c", resources_dir, "--set", "f13_option_d.enabled=false",
                  "--set", "interpretation.low_depth_min_dp_WGS=60")["params"]
    assert p["low_depth_min_dp"] == 60
    # 4. option D (the WGS profile default): its absence depth, the recall has no DP filter (no floor)
    p = interpret(exe, out, "DPB", tmp_path / "d", resources_dir)["params"]
    assert p["low_depth_min_dp_parameter"] == "f13_option_d.absence_min_dp" and "call_dp_floor" not in p
