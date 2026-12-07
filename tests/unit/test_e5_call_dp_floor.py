"""v2.1 E5 safeguard (PI 11-29 am 3, 2a): the call DP of a v1 run from the header of its final VCF, and the
H1 option 2 scope (2b: coinfection.competitive_min_ntm_fraction, off by default). Synthetic headers and
species call records only; no sample data.
"""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

from gma_core.interpret import assessability as asm
from gma_core.interpret.species import (
    GATE_DETECTED,
    GATE_NOT_DETECTED,
    MIXED_SUSPECTED,
    SCOPE_MIXED,
    SCOPE_NTM_FRACTION,
    SpeciesCall,
    competitive_scope,
)

FRAC = "(DP4[2]+DP4[3])/(DP4[0]+DP4[1]+DP4[2]+DP4[3])"


def vcf(tmp_path: Path, *header: str) -> Path:
    p = tmp_path / "x_filtered.vcf"
    p.write_text("\n".join(["##fileformat=VCFv4.2", *header,
                            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS",
                            "NC_000962.3\t10\t.\tA\tG\t200\t.\tDP=80\tGT\t1"]) + "\n")
    return p


def test_v1_launcher_header_gives_the_final_filter_dp(tmp_path: Path) -> None:
    # the v1 launcher block: first filter (high confidence) then the final filter; the last one counts
    p = vcf(tmp_path,
            "##bcftools_callCommand=call -Ov --ploidy 1 -v -c -o a.vcf; Date=x",
            "##bcftools_viewCommand=view -e 'QUAL <= 100 || DP <= 50 || "
            f"{FRAC} < 0.75 || (DP4[2]+DP4[3]) < 4' a.vcf; Date=x",
            f"##bcftools_viewCommand=view -e 'DP <= 20 || {FRAC} < 0.1 || (DP4[2]+DP4[3]) < 4' b.vcf; Date=x")
    assert asm.v1_call_dp_cutoff(p) == 20


def test_other_forms(tmp_path: Path) -> None:
    cases = {"view -e 'INFO/DP < 31' a.vcf": 30, "filter -i 'DP >= 51' a.vcf": 50,
             'view --include "DP > 40 && QUAL > 30" a.vcf': 40, "filter --exclude='DP<=25' a.vcf": 25}
    for i, (cmd, want) in enumerate(cases.items()):
        d = tmp_path / str(i)
        d.mkdir()
        line = ("##bcftools_filterCommand=" if cmd.startswith("filter") else "##bcftools_viewCommand=") + cmd
        assert asm.v1_call_dp_cutoff(vcf(d, line)) == want, cmd


def test_unknown_call_dp(tmp_path: Path) -> None:
    # no file; no command lines (a gma-core run VCF, portable header); the last filter without a DP clause;
    # two DP clauses (ambiguous); records only after the header are not read
    assert asm.v1_call_dp_cutoff(tmp_path / "missing.vcf") is None
    assert asm.v1_call_dp_cutoff(vcf(tmp_path, "##source=gma-core run: v1 Amp calling block")) is None
    for i, line in enumerate([
            f"##bcftools_viewCommand=view -e '{FRAC} < 0.03 || (DP4[2]+DP4[3]) < 4' a.vcf",
            "##bcftools_viewCommand=view -e 'DP <= 20 || DP > 900' a.vcf",
            "##bcftools_viewCommand=view a.vcf -o b.vcf"]):
        d = tmp_path / f"u{i}"
        d.mkdir()
        assert asm.v1_call_dp_cutoff(vcf(d, line)) is None, line
    # the launcher values used when unknown are the v2.0 thresholds (gma_rdb rc5)
    assert asm.V1_LAUNCHER_FINAL_DP == {"WGS": 30, "Hyb": 20, "Amp": 50}


def call(**kw) -> SpeciesCall:
    base = SpeciesCall("S1", "OK", "Mycobacterium tuberculosis", "700", "70.00", "-", "0.700000", "0.7", "1",
                       "0.1", GATE_DETECTED, "-", "Mycobacterium avium", "0.3", "700", "0", "-")
    return replace(base, **kw)


def test_competitive_scope() -> None:
    assert competitive_scope(call(), True, 0.0) == ""                       # default: off
    assert competitive_scope(call(), True, 0.25) == SCOPE_NTM_FRACTION      # MTBC rank 1, NTM 0.30 >= 0.25
    assert competitive_scope(call(), True, 0.35) == ""                      # below the value
    assert competitive_scope(call(), False, 0.25) == ""                     # switch off: every read
    assert competitive_scope(call(mtbc_gate=GATE_NOT_DETECTED), True, 0.25) == ""
    assert competitive_scope(call(top_non_mtbc_fraction="-"), True, 0.25) == ""
    mixed = call(coinfection_status=MIXED_SUSPECTED)
    assert competitive_scope(mixed, True, 0.0) == SCOPE_MIXED               # the tier, whatever the value
    assert competitive_scope(mixed, False, 0.0) == ""
