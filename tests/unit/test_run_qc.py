"""v2.2 registration 3.1 (Hyb run_qc): run identification, informative positions, genotype concordance,
run LoB, the call after the check, the barrier stage order of the runner, and the Hyb-only and sheet
checks. Synthetic values only."""

from __future__ import annotations

import gzip
import json
from dataclasses import replace
from pathlib import Path

import pytest

from gma_core.config import ParamDef, resolve_config
from gma_core.errors import ConfigError, InputError, SampleSheetError, StageError
from gma_core.interpret import run_qc as rq
from gma_core.interpret.species import (
    GATE_DETECTED,
    GATE_NOT_DETECTED,
    MIXED_SUSPECTED,
    MTBC_TRACE,
    NOT_REPORTED,
    SpeciesCall,
)
from gma_core.runner import RunContext, Stage, StagePlan, run_pipeline
from gma_core.samplesheet import read_sample_sheet

P = {"run_qc.genotype_min_positions": 3, "run_qc.genotype_min_concordance": 0.95,
     "run_qc.genotype_min_margin": 0.05}


def test_run_from_illumina_read_names() -> None:
    assert rq.run_from_read_name("@M01234:42:000000000-ABCDE:1:1101:15589:1331 1:N:0:1") \
        == "M01234:42:000000000-ABCDE"
    assert rq.run_from_read_name("@A00123:7:HXXXXDSXY:2:1101:1000:1000") == "A00123:7:HXXXXDSXY"
    for other in ("@read.1 1/1", "@p0/1", "", "@M01234:x:FC:1"):
        assert rq.run_from_read_name(other) is None, other


def test_first_read_name_gzip(tmp_path: Path) -> None:
    fq = tmp_path / "r1.fastq.gz"
    with gzip.open(fq, "wt") as h:
        h.write("@M1:5:FC1:1:1:1:1 1:N:0:1\nACGT\n+\nIIII\n")
    assert rq.run_from_read_name(rq.first_read_name(fq)) == "M1:5:FC1"


def _vcf(path: Path, rows: list[tuple[int, str, str, str, str]]) -> Path:
    """rows: (pos, ref, alt, FORMAT, sample value)."""
    lines = ["##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts"]
    lines += [f"NC_000962.3\t{p}\t.\t{r}\t{a}\t200\t.\tDP=50\t{f}\t{v}" for p, r, a, f, v in rows]
    path.write_text("\n".join(lines) + "\n")
    return path


def test_vcf_snvs_by_ad(tmp_path: Path) -> None:
    vcf = _vcf(tmp_path / "a.vcf", [
        (100, "A", "g", "GT:PL:AD", "1:255,0:0,30"),     # kept (alt upper-cased)
        (200, "C", "T", "GT:PL:AD", "1:255,0:3,27"),     # 27/30 = 0.9: kept
        (300, "C", "T", "GT:PL:AD", "1:255,0:4,26"),     # 0.867 < 0.9
        (400, "G", "A", "GT:PL:AD", "1:255,0:0,9"),      # depth 9 < 10
        (500, "G", "GA", "GT:PL:AD", "1:255,0:0,40"),    # not an SNV
        (600, "T", "C", "GT", "1"),                      # no AD
        (700, "T", "*", "GT:AD", "1:0,40"),
    ])
    assert rq.vcf_snvs(vcf) == {100: "G", 200: "T"}


def _ref(pos: int) -> str:
    return "A"


def test_informative_and_all_snv_positions() -> None:
    snvs = {"M1": {10: "G", 20: "T", 30: "C"}, "M2": {10: "G", 40: "C"}, "M3": {10: "G"}}
    deep = {s: dict.fromkeys((10, 20, 30, 40), 10) for s in snvs}
    info = rq.informative(rq.known_bases(snvs, {}, deep, _ref))
    assert sorted(info) == [20, 30, 40]  # 10 is shared by all: not informative
    assert info[20] == {"M1": "T", "M2": "A", "M3": "A"}
    every = rq.all_snv_bases(snvs, _ref)
    assert sorted(every) == [10, 20, 30, 40] and every[10] == {"M1": "G", "M2": "G", "M3": "G"}
    # two equal samples alone: no informative position, every SNV position for R4
    same = {"M1": {10: "G", 20: "T"}, "M2": {10: "G", 20: "T"}}
    assert rq.informative(rq.known_bases(same, {}, {s: {} for s in same}, _ref)) == {}
    assert sorted(rq.all_snv_bases(same, _ref)) == [10, 20]


def test_reference_base_needs_depth_and_no_vcf_record(tmp_path: Path) -> None:
    """T1 answer 4 (12-03 evening): an mtb sample without the SNV is the reference base only when its BAM
    depth there is >= 10 and its VCF has no record there; else it is left out at that position."""
    snvs = {"M1": {20: "T", 30: "C", 40: "G"}, "M2": {}, "M3": {}}
    depth = {"M1": {}, "M2": {20: 10, 30: 9, 40: 50}, "M3": {20: 30, 30: 30, 40: 30}}
    recorded = {"M3": {40}}  # a record that is not a qualifying SNV (e.g. alt fraction 0.6)
    bases = rq.known_bases(snvs, recorded, depth, _ref)
    assert bases == {20: {"M1": "T", "M2": "A", "M3": "A"}, 30: {"M1": "C", "M3": "A"},
                     40: {"M1": "G", "M2": "A"}}
    # a position known for one sample only is not informative
    one = rq.known_bases({"M1": {20: "T"}, "M2": {}}, {}, {"M1": {}, "M2": {20: 5}}, _ref)
    assert one == {20: {"M1": "T"}} and rq.informative(one) == {}
    vcf = _vcf(tmp_path / "r.vcf", [(100, "A", "G", "GT:AD", "1:0,30"), (200, "ACG", "A", "GT:AD", "1:0,30")])
    assert rq.vcf_record_positions(vcf) == {100, 200, 201, 202}


def test_concordance_and_genotype_result() -> None:
    info = {10: {"M1": "G", "M2": "A"}, 20: {"M1": "T", "M2": "A"}, 30: {"M1": "A", "M2": "C"},
            40: {"M1": "A", "M2": "C"}}
    scores = rq.concordance({10: "G", 20: "T", 30: "A", 99: "C"}, info, ["M1", "M2"])
    assert scores == [(1.0, 3, "M1"), (0.0, 3, "M2")]
    assert rq.genotype_result(scores, 2, P) == ("match", "1.0000", "0.0000", "3")
    assert rq.genotype_result(scores, 2, {**P, "run_qc.genotype_min_positions": 4}) == (
        "no_match", "-", "-", "3")
    assert rq.genotype_result(scores, 1, P) == ("not_assessable", "-", "-", "-")
    # margin: best - second below the minimum
    assert rq.genotype_result([(1.0, 30, "M1"), (0.97, 30, "M2")], 2, P)[0] == "no_match"
    assert rq.genotype_result([(0.94, 30, "M1"), (0.0, 30, "M2")], 2, P)[0] == "no_match"
    # a sample known at fewer positions than the minimum is not ranked (its 1.0 over 2 positions)
    few = rq.concordance({10: "G", 20: "T", 30: "A"}, {10: {"M1": "G", "M2": "G"}, 20: {"M1": "T", "M2": "T"},
                                                    30: {"M2": "C"}}, ["M1", "M2"])
    assert few == [(1.0, 2, "M1"), (0.6666666666666666, 3, "M2")]
    assert rq.genotype_result(few, 2, P) == ("no_match", "0.6667", "0.0000", "3")
    # the ranked samples (PI 12-04 morning 4): M1 is not ranked (2 positions)
    assert rq.ranked_samples(few, 2, P) == ("M2", "-") and rq.ranked_samples(scores, 2, P) == ("M1", "M2")
    assert rq.ranked_samples(scores, 1, P) == ("-", "-")
    # ties in concordance: sample name order
    assert rq.concordance({10: "A"}, {10: {"M2": "A", "M1": "A"}}, ["M2", "M1"]) == [
        (1.0, 1, "M1"), (1.0, 1, "M2")]
    assert rq.concordance({}, info, ["M1", "M2"]) == [(0.0, 0, "M1"), (0.0, 0, "M2")]


def test_read_count_summary() -> None:
    from collections import Counter
    keys = ("genotype_reads_min", "genotype_reads_median", "genotype_reads_max",
            "genotype_single_read_fraction")
    assert rq.read_count_summary({}) == dict.fromkeys(keys, "-")
    counts = {1: Counter(A=1), 2: Counter(A=2, G=1), 3: Counter(T=1), 4: Counter(C=6)}
    assert rq.read_count_summary(counts) == {"genotype_reads_min": "1", "genotype_reads_median": "2",
                                             "genotype_reads_max": "6",
                                             "genotype_single_read_fraction": "0.5000"}
    assert rq.read_count_summary({1: Counter(A=1), 2: Counter(A=2)})["genotype_reads_median"] == "1.5"
    assert rq.majority(counts) == {1: "A", 2: "A", 3: "T", 4: "C"}


def test_lob_is_the_largest_blank_value() -> None:
    assert rq.lob([]) is None
    assert rq.lob([(0.1, 3), (0.05, 7), (0.0, 0)]) == (0.1, 7)


def _call(sample: str = "S1", **kw) -> SpeciesCall:
    base = SpeciesCall(sample, "ok", "Mycobacterium avium", "800", "0.8", "bracken", "0.2", "0.2", "1",
                       "0.01", GATE_DETECTED, "1000", "Mycobacterium avium", "0.8",
                       coinfection_status=MIXED_SUSPECTED, competitive_dr_reads="mtbc_only")
    return replace(base, **kw)


def test_apply_run_qc_changes_candidates_only() -> None:
    lob = {"sample_id": "S1", "role": "candidate", "tier_after": NOT_REPORTED, "dr_reads_after": "-",
           "note": rq.LOB_NOTE.format(r="0.5000", n=4)}
    out = rq.apply_run_qc(_call(), lob)
    assert (out.coinfection_status, out.mtbc_gate, out.competitive_dr_reads) == (NOT_REPORTED,
                                                                                 GATE_NOT_DETECTED, "-")
    assert out.competitive_run_qc_note == "MTBC signal at or below the run blank (LoB r 0.5000, n 4)"
    match = {"sample_id": "S1", "role": "candidate", "tier_after": MIXED_SUSPECTED, "dr_reads_after": "none",
             "note": rq.MATCH_NOTE}
    out = rq.apply_run_qc(_call(), match)
    assert (out.coinfection_status, out.mtbc_gate, out.competitive_dr_reads) == (MIXED_SUSPECTED,
                                                                                 GATE_NOT_DETECTED, "none")
    kept = {"sample_id": "S1", "role": "candidate", "tier_after": MIXED_SUSPECTED,
            "dr_reads_after": "mtbc_only", "note": "-"}
    out = rq.apply_run_qc(_call(), kept)
    assert out.mtbc_gate == GATE_DETECTED and out.competitive_run_qc_note == "-"
    trace = {"sample_id": "S1", "role": "candidate", "tier_after": MTBC_TRACE, "dr_reads_after": "-",
             "note": "-"}
    assert rq.apply_run_qc(_call(coinfection_status=MTBC_TRACE, mtbc_gate=GATE_NOT_DETECTED),
                           trace).mtbc_gate == GATE_NOT_DETECTED
    # an mtb sample: the call is unchanged, the note is passed on
    mtb = {"sample_id": "S1", "role": "mtb", "tier_after": "-", "note": rq.IDENTICAL_NOTE}
    out = rq.apply_run_qc(_call(coinfection_status="-"), mtb)
    assert out == replace(_call(coinfection_status="-"), competitive_run_qc_note=rq.IDENTICAL_NOTE)
    with pytest.raises(InputError, match="run_qc fields of another sample"):
        rq.apply_run_qc(_call(), {**kept, "sample_id": "S2"})


def test_read_alleles_majority_base(tmp_path: Path) -> None:
    import pysam
    ref = "A" * 300
    bam = tmp_path / "c.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "NC_000962.3", "LN": 300}]}
    # position 101: 2 G, 1 A (G); position 111: 1 C, 1 T (tie: not compared); position 121: 3 A
    reads = [{111: "C"}, {101: "G", 111: "T"}, {101: "G"}]
    with pysam.AlignmentFile(str(bam), "wb", header=header) as h:
        for i, alt in enumerate(reads):
            a = pysam.AlignedSegment(h.header)
            a.query_name, a.flag, a.reference_id, a.reference_start = f"r{i}", 0, 0, 90
            a.mapping_quality, a.cigarstring = 60, "50M"
            a.query_sequence = "".join(alt.get(91 + j, ref[90 + j]) for j in range(50))
            a.query_qualities = pysam.qualitystring_to_array("I" * 50)
            h.write(a)
    pysam.index(str(bam))
    with pysam.AlignmentFile(str(bam)) as b:
        assert rq.read_alleles(b, [101, 111, 121, 200]) == {101: "G", 121: "A"}
        assert rq.depth_at(b, [101, 200]) == {101: 3, 200: 0}


# runner: barrier stages (scope "barrier")

RDB = [(ParamDef("interpretation.mode", "str", None, "", "gma_rdb:test", True,
                 choices=("whov3", "whov3_tbp_lit")), "whov3")]
EVENTS: list[str] = []


class Before(Stage):
    name = "before"
    version = "1"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        return StagePlan(inputs={"src": ctx.extra["inputs"] / f"{sample}.txt"}, params={}, tools={},
                         outputs={"out": f"before/{sample}.txt"})

    def execute(self, exe) -> None:
        EVENTS.append(f"before:{exe.sample}")
        exe.write_output("out", exe.plan.inputs["src"].read_text())


class Barrier(Stage):
    name = "barrier"
    version = "1"
    scope = "barrier"

    def __init__(self, applies: bool = True):
        self.applies = applies

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        return None if self.applies else "off"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        return StagePlan(inputs={s: ctx.path(f"before/{s}.txt") for s in ctx.sheet.sample_ids}, params={},
                         tools={}, outputs={"out": "barrier.txt"})

    def execute(self, exe) -> None:
        EVENTS.append("barrier")
        exe.write_output("out", "|".join(p.read_text() for _, p in sorted(exe.plan.inputs.items())))


class After(Stage):
    name = "after"
    version = "1"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        return StagePlan(inputs={"src": ctx.path(f"before/{sample}.txt")}, params={}, tools={},
                         outputs={"out": f"after/{sample}.txt"})

    def execute(self, exe) -> None:
        EVENTS.append(f"after:{exe.sample}")
        exe.write_output("out", exe.plan.inputs["src"].read_text())


def _ctx(tmp_path: Path, samples=("A", "B", "C")) -> RunContext:
    inputs = tmp_path / "inputs"
    inputs.mkdir(exist_ok=True)
    for s in samples:
        (inputs / f"{s}.txt").write_text(f"data-{s}")
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text("sample_id\tv1_output_dir\n" + "".join(f"{s}\t{inputs}\n" for s in samples))
    config = resolve_config(assay="WGS", profile={}, rdb_parameters=RDB, cli_options={})
    return RunContext(outdir=tmp_path / "out", assay="WGS", config=config,
                      sheet=read_sample_sheet(sheet, "interpret"), resume=False,
                      engine_tools={"gma-core": "test"}, extra={"inputs": inputs})


@pytest.mark.parametrize("jobs", [1, 3])
def test_barrier_runs_between_the_sample_stages(tmp_path: Path, jobs: int) -> None:
    EVENTS.clear()
    ctx = _ctx(tmp_path)
    results = run_pipeline(ctx, [Before(), Barrier(), After()], [], jobs=jobs)
    i = EVENTS.index("barrier")
    assert sorted(EVENTS[:i]) == ["before:A", "before:B", "before:C"]
    assert sorted(EVENTS[i + 1:]) == ["after:A", "after:B", "after:C"]
    assert ctx.path("barrier.txt").read_text() == "data-A|data-B|data-C"
    assert [(r.sample, r.stage) for r in results if r.stage == "barrier"] == [(None, "barrier")]
    assert {r.status for r in results} == {"executed"}
    rec = json.loads(ctx.stage_manifest_path("barrier", None).read_text())
    assert sorted(rec["inputs"]) == ["A", "B", "C"]


def test_barrier_does_not_run_after_a_sample_failure(tmp_path: Path) -> None:
    EVENTS.clear()
    ctx = _ctx(tmp_path)
    (tmp_path / "inputs" / "B.txt").unlink()
    with pytest.raises(StageError, match="1 sample stage") as info:
        run_pipeline(ctx, [Before(), Barrier(), After()], [], jobs=2)
    st = {(r.sample, r.stage): (r.status, r.message) for r in info.value.results}
    assert st[("B", "before")][0] == "failed" and st[("A", "before")][0] == "executed"
    assert st[(None, "barrier")] == ("not_run", "sample stage failures")
    assert st[("A", "after")] == ("not_run", "barrier not run (sample stage failures)")
    assert st[("B", "after")] == ("not_run", "earlier stage failed")
    assert "barrier" not in EVENTS and not any(e.startswith("after") for e in EVENTS)


def test_barrier_not_applicable_keeps_the_v21_flow(tmp_path: Path) -> None:
    EVENTS.clear()
    ctx = _ctx(tmp_path)
    (tmp_path / "inputs" / "B.txt").unlink()
    with pytest.raises(StageError) as info:
        run_pipeline(ctx, [Before(), Barrier(applies=False), After()], [], jobs=1)
    st = {(r.sample, r.stage): r.status for r in info.value.results}
    assert st[(None, "barrier")] == "not_applicable"
    assert st[("A", "after")] == "executed" and st[("C", "after")] == "executed"
    assert st[("B", "after")] == "not_run"


# Hyb-only key and the sheet columns


def test_infer_run_from_read_names_is_hyb_only() -> None:
    on = {"run_qc.infer_run_from_read_names": "true"}
    cfg = resolve_config(assay="Hyb", profile={}, rdb_parameters=RDB, cli_options=on)
    assert cfg.value("run_qc.infer_run_from_read_names") is True
    for assay in ("WGS", "Amp"):
        with pytest.raises(ConfigError, match="Hyb only"):
            resolve_config(assay=assay, profile={}, rdb_parameters=RDB, cli_options=on)
    defaults = resolve_config(assay="Hyb", profile={}, rdb_parameters=RDB, cli_options={})
    assert [defaults.value(k) for k in rq.SWITCHES] == [False, False, False]


def test_sheet_run_id_and_ntc(tmp_path: Path) -> None:
    p = tmp_path / "s.tsv"
    p.write_text(f"sample_id\tv1_output_dir\trun_id\tntc\nA\t{tmp_path}\tR1\tyes\nB\t{tmp_path}\t\t\n")
    sheet = read_sample_sheet(p, "interpret")
    assert [(r.get("run_id"), r.get("ntc")) for r in sheet.rows] == [("R1", "yes"), (None, None)]
    p.write_text("sample_id\tfastq_r1\tfastq_r2\trun_id\tntc\nA\t/r1.fq.gz\t/r2.fq.gz\tR1\tno\n")
    assert read_sample_sheet(p, "run").rows[0].get("ntc") == "no"
    p.write_text(f"sample_id\tv1_output_dir\tntc\nA\t{tmp_path}\tYES\n")
    with pytest.raises(SampleSheetError, match="ntc must be yes, no or empty"):
        read_sample_sheet(p, "interpret")


# the stage on a synthetic run set (execute with a plan as RunQcStage.plan writes it)


class _Exe:
    def __init__(self, plan: StagePlan):
        self.plan = plan
        self.out: dict[str, str] = {}

    def write_output(self, key: str, text: str) -> None:
        self.out[key] = text


def _bam(path: Path, n: int, alt: dict[int, str]) -> Path:
    """n reads over 91..190 of the 300-A reference with the bases of alt."""
    import pysam
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "NC_000962.3", "LN": 300}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as h:
        for i in range(n):
            a = pysam.AlignedSegment(h.header)
            a.query_name, a.flag, a.reference_id, a.reference_start = f"r{i}", 0, 0, 90
            a.mapping_quality, a.cigarstring = 60, "100M"
            a.query_sequence = "".join(alt.get(91 + j, "A") for j in range(100))
            a.query_qualities = pysam.qualitystring_to_array("I" * 100)
            h.write(a)
    pysam.index(str(path))
    return path


def _coinf(path: Path, m: int, n: int, dr: str) -> Path:
    path.write_text("field\tvalue\n" + f"mtbc_specific_fragments\t{m}\nntm_specific_fragments\t{n}\n"
                    f"mtbc_specific_loci_list\trpoB\ndr_reads\t{dr}\n")
    return path


def test_run_qc_stage_on_a_synthetic_run_set(tmp_path: Path) -> None:
    ref = tmp_path / "ref.fasta"
    ref.write_text(">NC_000962.3\n" + "A" * 300 + "\n")
    import pysam
    pysam.faidx(str(ref))
    a_snvs = {101: "G", 111: "G", 121: "G"}
    b_snvs = {131: "C", 141: "C", 151: "C"}
    inp: dict[str, Path] = {"reference": ref}

    def vcf(s: str, snvs: dict[int, str]) -> None:
        inp[f"{s}.vcf"] = _vcf(tmp_path / f"{s}.vcf", [(p, "A", b, "GT:PL:AD", "1:255,0:0,30")
                                                       for p, b in snvs.items()])
        inp[f"{s}.bam"] = _bam(tmp_path / f"{s}.bam", 12, snvs)

    vcf("M1", a_snvs)
    vcf("M2", b_snvs)
    vcf("M3", a_snvs)
    vcf("M4", a_snvs)
    inp["C1.coinfection"] = _coinf(tmp_path / "C1.co", 40, 0, "mtbc_only")
    inp["C1.mtbc_only_bam"] = _bam(tmp_path / "C1.bam", 5, a_snvs)  # M1 genotype: match
    inp["C2.coinfection"] = _coinf(tmp_path / "C2.co", 5, 20, "-")
    inp["C2.mtbc_only_bam"] = _bam(tmp_path / "C2.bam", 5, {})      # reference: half of each
    inp["N1.coinfection"] = _coinf(tmp_path / "N1.co", 2, 50, "-")  # the run blank
    inp["C3.coinfection"] = _coinf(tmp_path / "C3.co", 3, 7, "mtbc_only")
    inp["C3.mtbc_only_bam"] = _bam(tmp_path / "C3.bam", 5, {})
    inp["C4.coinfection"] = _coinf(tmp_path / "C4.co", 10, 10, "mtbc_only")
    inp["C4.mtbc_only_bam"] = _bam(tmp_path / "C4.bam", 5, {})
    samples = {"M1": ["R1", "sheet", "no", "mtb", "-"], "M2": ["R1", "sheet", "no", "mtb", "-"],
               "C1": ["R1", "sheet", "no", "candidate", MIXED_SUSPECTED],
               "C2": ["R1", "read_name", "no", "candidate", MTBC_TRACE],
               "N1": ["R1", "sheet", "yes", "ntc", "-"],
               "C3": ["R2", "sheet", "no", "candidate", MIXED_SUSPECTED],
               "C4": ["R2", "sheet", "no", "candidate", MIXED_SUSPECTED],
               "N2": ["R2", "sheet", "no", "ntm", "-"],
               "M3": ["R3", "sheet", "no", "mtb", "-"], "M4": ["R3", "sheet", "no", "mtb", "-"],
               "X1": ["-", "-", "no", "ntm", "-"]}
    params = {"samples": samples, "run_qc.lob_enabled": True, "run_qc.genotype_check": True,
              "run_qc.identical_genotype_note": True, "run_qc.lob_factor": 1.0,
              "run_qc.genotype_min_positions": 3, "run_qc.genotype_min_concordance": 0.95,
              "run_qc.genotype_min_margin": 0.05}
    exe = _Exe(StagePlan(inputs=inp, params=params, tools={}, outputs={}))
    rq.RunQcStage().execute(exe)
    f = {s: dict(x.split("\t", 1) for x in exe.out[f"{s}.fields"].splitlines()[1:]) for s in samples}
    assert all(list(v) == rq.FIELDS for v in f.values())
    # R1: C1 matches M1 (6 of 6 informative positions; M2 0 of 6): tier kept, no drug calls
    assert (f["C1"]["genotype_positions"], f["C1"]["genotype_compared"], f["C1"]["genotype_best"],
            f["C1"]["genotype_second"], f["C1"]["genotype_result"]) == ("6", "6", "1.0000", "0.0000", "match")
    assert (f["C1"]["genotype_best_sample"], f["C1"]["genotype_second_sample"]) == ("M1", "M2")
    assert [f["C1"][k] for k in ("genotype_reads_min", "genotype_reads_median", "genotype_reads_max",
                                 "genotype_single_read_fraction")] == ["5", "5", "5", "0.0000"]
    assert (f["C1"]["tier_after"], f["C1"]["dr_reads_after"]) == (MIXED_SUSPECTED, "none")
    assert (f["C1"]["lob_reference"], f["C1"]["lob_result"]) == ("ntc", "above")
    assert f["C1"]["note"] == rq.MATCH_NOTE
    # C2 (reference at all six: 0.5 with each) does not match; the NTC blank (r 2/52, n 2) is below it
    assert (f["C2"]["genotype_result"], f["C2"]["genotype_best"]) == ("no_match", "0.5000")
    assert (f["C2"]["lob_reference"], f["C2"]["lob_reference_samples"], f["C2"]["lob_n"]) == ("ntc", "1", "2")
    assert (f["C2"]["lob_result"], f["C2"]["tier_after"], f["C2"]["note"]) == ("above", MTBC_TRACE, "-")
    assert (f["N1"]["role"], f["N1"]["r"], f["N1"]["n"]) == ("ntc", repr(2 / 52), "2")
    assert f["M1"]["identical_genotype"] == "0" and f["M1"]["note"] == "-"
    # R2 (no NTC, no MTB): the other candidate and the NTM sample are the blank; C3 (r 0.3, n 3) is at or
    # below C4 (r 0.5, n 10): not reported; C4 is above C3; the genotype check is not assessable
    assert (f["C3"]["lob_reference"], f["C3"]["lob_reference_samples"]) == ("ntm", "2")
    assert (f["C3"]["lob_r"], f["C3"]["lob_n"], f["C3"]["lob_result"]) == ("0.5", "10", "at_or_below")
    assert (f["C3"]["tier_after"], f["C3"]["dr_reads_after"]) == (NOT_REPORTED, "-")
    assert f["C3"]["note"] == ";".join([rq.LOB_NOTE.format(r="0.5000", n=10),
                                        rq.NOT_ASSESSABLE_NOTE.format(n=0)])
    assert (f["C4"]["lob_result"], f["C4"]["tier_after"], f["C4"]["dr_reads_after"]) == (
        "above", MIXED_SUSPECTED, "mtbc_only")
    assert f["C4"]["genotype_result"] == "not_assessable"
    # R3: two equal MTB samples (no informative position; three shared SNV positions covered) get the note
    assert [f[s]["identical_genotype"] for s in ("M3", "M4")] == ["1", "1"]
    assert f["M3"]["note"] == rq.IDENTICAL_NOTE
    # no run: left out
    assert all(f["X1"][k] == "-" for k in rq.FIELDS if k not in ("sample_id", "ntc", "role", "r", "n",
                                                                 "tier_before"))
    runs = exe.out["runs"].splitlines()
    assert runs[0].split("\t") == rq.RUN_FIELDS
    assert runs[1:] == ["R1\t5\t1\t2\t2\t6\tntc\t0.0385\t2", "R2\t3\t0\t0\t2\t0\tntm\t-\t-",
                        "R3\t2\t0\t2\t0\t0\t-\t-\t-"]  # no candidate: no LoB check
    # LoB off, genotype check on: C3 keeps its tier; C1 still matches
    exe = _Exe(StagePlan(inputs=inp, params={**params, "run_qc.lob_enabled": False}, tools={}, outputs={}))
    rq.RunQcStage().execute(exe)
    c3 = dict(x.split("\t", 1) for x in exe.out["C3.fields"].splitlines()[1:])
    assert (c3["lob_result"], c3["tier_after"], c3["dr_reads_after"]) == ("-", MIXED_SUSPECTED, "mtbc_only")
