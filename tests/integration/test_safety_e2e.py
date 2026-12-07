"""v2.2 registration 3.10 and 3.11 end to end (interpret, real resources). 3.10: the sparse synthetic WGS
sample of the breakpoint test fails the WHO depth QC, so its whole-gene deletion R (katG, INH) becomes 'Not
assessable (low depth)' with the note. 3.11: a synthetic v1 sample whose Bracken file has M. avium 0.8 and MTB
0.2 (MTBC gate passed, no H1) and an rpoB SNV in every read: with coinfection.ntm_allele_rule all the R of the
SNV becomes U with the note; the NTM fraction file is the same in batch mode. No sample data."""

from __future__ import annotations

import csv
from pathlib import Path

import pytest
from conftest import QC_MTBC, keys_off, make_v1_sample, require_command, require_tools, write_v1_bam
from test_breakpoints_e2e import pza_regions, run, write_deletion_sample

pytestmark = [pytest.mark.integration, pytest.mark.resources]


def calls(out: Path) -> dict[str, dict[str, str]]:
    with (out / "T.drug_calls.tsv").open() as h:
        return {r["Drug"]: r for r in csv.DictReader(h, delimiter="\t")}


def test_depth_qc_rule_end_to_end(resources_dir: Path, tmp_path: Path) -> None:
    exe = require_command("gmawgs")
    require_tools("samtools", "bcftools", "bedtools")
    reference = resources_dir / "reference" / "NC_000962.3" / "NC_000962.3.fasta"
    out = make_v1_sample(
        tmp_path / "v1", "DEL1", [("Mycobacterium tuberculosis", 1773, 100000, 1.0)], qc=QC_MTBC
    )
    write_deletion_sample(out, "DEL1", reference, 2288801, 2289000, pza_regions(resources_dir))
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text(f"sample_id\tv1_output_dir\nDEL1\t{out}\n")
    base = [exe, "interpret", "--samplesheet", str(sheet), "--batch", "T", "--set", "species.enabled=false",
            *keys_off("WGS")]  # one key at a time from the v2.1 behaviour (PI 12-03 night 19)
    off, on = tmp_path / "off", tmp_path / "on"
    for folder, extra in ((off, []), (on, ["--set", "large_deletion.depth_qc_rule=true"])):
        cp = run([*base, "--outdir", str(folder), *extra], resources_dir)
        assert cp.returncode == 0, cp.stderr
    a, b = calls(off), calls(on)
    assert a["INH"]["gDST"] == "R" and "katG_deletion" in a["INH"]["Mutation"]  # whole katG: no reads
    assert b["INH"]["gDST"] == "Not assessable (low depth)" and b["INH"]["Mutation"] == "-"
    note = next(n for n in b["INH"]["Note"].split("; ") if n.startswith("Deletion not used for R"))
    assert note.startswith("Deletion not used for R: sample depth QC not passed (median 0x, ")
    changed = sorted(d for d in a if a[d] != b[d])
    assert changed and all(a[d]["gDST"] == "R" for d in changed)  # only deletion-R rows change
    assert all(b[d]["gDST"] == "Not assessable (low depth)" for d in changed)
    assert a["PZA"] == b["PZA"]  # the partial pncA deletion is U (not R): unchanged


def test_ntm_allele_rule_end_to_end(resources_dir: Path, tmp_path: Path) -> None:
    exe = require_command("gmawgs")
    require_tools("samtools", "bcftools", "bedtools")
    reference = resources_dir / "reference" / "NC_000962.3" / "NC_000962.3.fasta"
    out = make_v1_sample(
        tmp_path / "v1",
        "MIX1",
        [("Mycobacterium avium", 1764, 80000, 0.8), ("Mycobacterium tuberculosis", 1773, 20000, 0.2)],
        qc=QC_MTBC,
    )
    write_v1_bam(out, "MIX1", reference, snvs={761110: "T"})
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text(f"sample_id\tv1_output_dir\nMIX1\t{out}\n")
    base = [
        exe,
        "interpret",
        "--samplesheet",
        str(sheet),
        "--batch",
        "T",
        "--set",
        "species.enabled=false",
        "--set",
        "low_depth.rule=A",
        *keys_off("WGS"),  # one key at a time from the v2.1 behaviour (PI 12-03 night 19)
    ]
    off, on = tmp_path / "off", tmp_path / "on"
    for folder, extra in ((off, []), (on, ["--set", "coinfection.ntm_allele_rule=all"])):
        cp = run([*base, "--outdir", str(folder), *extra], resources_dir)
        assert cp.returncode == 0, cp.stderr
    frac = dict(
        x.split("\t", 1) for x in (on / "8_Kraken2" / "MIX1.ntm_fraction.tsv").read_text().splitlines()[1:]
    )
    assert (frac["status"], frac["ntm_fraction"], frac["ntm_rows"]) == ("OK", "0.800000", "1")
    a, b = calls(off), calls(on)
    r_drugs = [d for d in a if a[d]["gDST"] == "R" and "rpoB" in a[d]["Mutation"]]
    assert "RIF" in r_drugs
    for d in r_drugs:
        # U in a covered sample; this fixture covers 100 bp only, so the drug is otherwise not assessable
        # and the U yields to the low-depth result (the v2.1 order of judge.calls)
        assert b[d]["gDST"] in ("U", "Not assessable (low depth)") and a[d]["gDST"] == "R"
        assert "Possible NTM-derived allele (NTM fraction 0.8000, VAF 1.00): not used for R" in b[d]["Note"]
    with (on / "T.variants.tsv").open() as h:
        row = next(r for r in csv.DictReader(h, delimiter="\t") if r["Position"] == "761110")
    assert row["RAV"] == "-" and "Possible NTM-derived allele" in row["Note"]
    # the file is written whatever the rule (keys off: the same fraction, no judgement change)
    assert (off / "8_Kraken2" / "MIX1.ntm_fraction.tsv").read_bytes() == (
        on / "8_Kraken2" / "MIX1.ntm_fraction.tsv"
    ).read_bytes()
