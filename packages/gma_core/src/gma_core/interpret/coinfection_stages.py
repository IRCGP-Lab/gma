"""H1 mixed infection: resistance from MTBC-specific reads only (v2.1, PI 11-29 1-2; option 2, competitive
alignment; species.competitive).

coinfection_reads (sample; applicable when coinfection.mtbc_only_reads is on and the species call file is
in the scope of interpret.species.competitive_scope: coinfection_status mixed_infection_suspected
(species.coinfection_rule on, gate passed, an NTM rank 1 in Bracken and the MTBC reads at or above
species.coinfection_mixed_min_reads), or, with coinfection.competitive_min_ntm_fraction > 0 (default 0 =
off; PI 11-29 am 3 2b), a gate-passed sample outside the tier whose largest non-MTBC Bracken fraction is at
or above that value):
  1. the combined reference (H37Rv + one gma_sdb genome per coinfection.ntm_reference_species, chosen by
     species.competitive.SELECTION_RULE) and its bwa index, built once per output folder and reference list
     (coinfection/reference/<key>/, the key from the list and the chosen genomes; file lock; PI 11-29 pm 3)
  2. the v1 BAM read pairs over the target regions (species.competitive.regions_bed), bwa mem -a against it
  3. fragments MTBC-specific / NTM-specific / ambiguous (coinfection.min_score_margin); those at
     coinfection.homologous_positions counted (masked only with action mask, not the default)
  4. 12_Coinfection/<s>.mtbc_only.bam (+ .bai): the v1 BAM records of the MTBC-specific fragments
  5. 12_Coinfection/<s>.mtbc_only.vcf: the v1 calling block of the assay (variants.recall functions: high-
     and low-confidence calls with the filters of upstream.call_*, WHODR_v2 for the low calls) on that BAM,
     used as the v1 final VCF of the sample
  6. 12_Coinfection/<s>.coinfection.tsv: fragment counts, MTBC-specific loci, reference SHA-256 and key,
     panel (species|ref_id|genome SHA-256 per listed species)
For such a sample the resistance stages read the MTBC-only BAM and VCF (depth, variants, lineage, judgement,
the batch evidence extract; dr_bam / dr_vcf) and F13 option D is not used (its recall reads every read).
The depth QC, the QC values and the spoligotype keep the v1 BAM. Values (margin, positions list, panel) from
the development evaluation and the PI; if the development check (NTM 403 background, in silico mixtures)
is not passed by 12-11, v2.1 keeps the all-read judgement with its note (PI 11-29).

H1 tier from the competitive alignment (PI 11-30, option (ra); species.coinfection_tier_basis
competitive_ratio): the stage also runs for a competitive candidate (interpret.species H1_CANDIDATE: NTM rank
1, summed MTBC fraction >= species.coinfection_entry_min_fraction, whatever the gate; scope competitive_tier,
whatever coinfection.mtbc_only_reads) and writes its tier: r = MTBC-specific / (MTBC-specific + NTM-specific)
fragments, L = MTBC-specific loci without rrs and rrl (species.competitive.tier_values); MTBC_trace when r >=
coinfection.trace_min_ratio and L >= coinfection.tier_min_loci, mixed_infection_suspected when moreover r >=
coinfection.mixed_min_ratio, else not_reported. final_call gives every later stage the call with that tier
(the mixed tier passes the gate; DR from the MTBC-only reads, or from all reads with
coinfection.mtbc_only_reads off). A candidate without a v1 BAM (interpret: v1 stops below its own MTBC
gate, fraction 0.1, and aligns nothing) has its v1 filtered reads aligned to H37Rv here with the v1
alignment block (upstream.align_pipeline; H37Rv index in coinfection/reference/h37rv_<SHA-256 prefix>/)
for the tier only; such a sample has no v1 QC files, depth or spoligotype, so its mixed tier is reported
without DR (dr_reads none; `run` aligns every candidate, so this happens in interpret only).
"""

from __future__ import annotations

import shutil
from pathlib import Path

from ..errors import InputError
from ..runner import RunContext, Stage, StageExecution, StagePlan, present
from ..species import competitive as cp
from . import v1files
from .species import (
    H1_CANDIDATE,
    MIXED_SUSPECTED,
    MTBC_TRACE,
    NOT_REPORTED,
    SpeciesCall,
    competitive_scope,
    resolve_tier,
)

DIR = "12_Coinfection"
SCOPE_TIER = "competitive_tier"  # PI 11-30: the stage sets the tier of a competitive candidate
READS_V1, READS_ENGINE = "v1 BAM", "v1 filtered reads aligned to H37Rv by this engine (no v1 BAM)"


def rel(sample: str, kind: str) -> str:
    return f"{DIR}/{sample}.{kind}"


def _raw_call(ctx: RunContext, sample: str) -> SpeciesCall | None:
    from .stages import _species_rel

    path = ctx.path(_species_rel(sample))
    return SpeciesCall.from_tsv(path) if path.is_file() else None


def tier_input(ctx: RunContext, sample: str) -> dict[str, Path]:
    """{'coinfection': 12_Coinfection/<s>.coinfection.tsv} for a competitive candidate (a stage input of every
    stage that reads its final call), else {}; with the v2.2 run_qc stage applying (registration 3.1, every
    sample) also {'run_qc': 12_Coinfection/<s>.run_qc.tsv}. Only stages after run_qc read it."""
    from . import run_qc
    out = {}
    call = _raw_call(ctx, sample)
    if call is not None and call.coinfection_status == H1_CANDIDATE:
        out["coinfection"] = ctx.path(rel(sample, "coinfection.tsv"))
    if run_qc.active(ctx):
        out["run_qc"] = ctx.path(run_qc.rel(sample))
    return out


def _fields(path: Path) -> dict[str, str]:
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or lines[0] != "field\tvalue":
        raise InputError(f"malformed key/value file: {path}")
    return dict(line.split("\t", 1) for line in lines[1:])


def call_from_inputs(species_call: Path, coinfection: Path | None, run_qc_fields: Path | None = None
                     ) -> SpeciesCall:
    """The final call from the species call file and, for a competitive candidate, its coinfection.tsv; with
    the run_qc output (v2.2 registration 3.1) its tier after the run check and its notes."""
    from .run_qc import apply_run_qc
    call = SpeciesCall.from_tsv(species_call)
    call = resolve_tier(call, _fields(coinfection) if coinfection is not None and coinfection.is_file()
                        else None)
    return call if run_qc_fields is None else apply_run_qc(call, _fields(run_qc_fields))


def final_call(ctx: RunContext, sample: str) -> SpeciesCall:
    """The species call every stage after coinfection_reads reads (interpret.species.resolve_tier; after the
    run_qc stage, with its result)."""
    from .stages import _species_rel

    t = tier_input(ctx, sample)
    rq = t.get("run_qc")  # before run_qc (upstream stages after the gate in `run`): not written yet
    return call_from_inputs(ctx.path(_species_rel(sample)), t.get("coinfection"),
                            rq if rq is not None and rq.is_file() else None)


def stage_scope(ctx: RunContext, sample: str) -> str:
    """Why coinfection_reads runs for the sample: SCOPE_TIER (a competitive candidate), else the
    competitive_scope of its call with coinfection.mtbc_only_reads on ('' = the stage does not run)."""
    call = _raw_call(ctx, sample)
    if call is None:
        return ""
    if call.coinfection_status == H1_CANDIDATE:
        return SCOPE_TIER
    if not ctx.config.value("coinfection.mtbc_only_reads"):
        return ""
    return competitive_scope(call, True, float(ctx.config.value("coinfection.competitive_min_ntm_fraction")))


def scope(ctx: RunContext, sample: str) -> str:
    """competitive_scope of the final call ('' = every read; coinfection.mtbc_only_reads off = every read,
    the v2.1 fallback of PI 11-29 1-2)."""
    if not ctx.config.value("coinfection.mtbc_only_reads") or _raw_call(ctx, sample) is None:
        return ""
    return competitive_scope(final_call(ctx, sample), True,
                             float(ctx.config.value("coinfection.competitive_min_ntm_fraction")))


def mtbc_only(ctx: RunContext, sample: str) -> bool:
    """The resistance stages of the sample read its MTBC-specific reads (H1 option 2)."""
    return bool(scope(ctx, sample))


def tier_of(ratio: float, loci: int, trace_min_ratio: float, mixed_min_ratio: float, min_loci: int) -> str:
    """PI 11-30 (ra): MTBC_trace when r >= the trace minimum and L >= the loci minimum; mixed when moreover
    r >= the mixed minimum; else not reported."""
    if ratio >= trace_min_ratio and loci >= min_loci:
        return MIXED_SUSPECTED if ratio >= mixed_min_ratio else MTBC_TRACE
    return NOT_REPORTED


def dr_bam(ctx: RunContext, sample: str) -> tuple[Path, Path]:
    """The BAM of the resistance stages: the MTBC-only BAM of a sample in the H1 option 2 scope, else the v1
    BAM."""
    if mtbc_only(ctx, sample):
        b = ctx.path(rel(sample, "mtbc_only.bam"))
        return b, b.with_name(b.name + ".bai")
    return v1files.V1Layout.from_row(ctx.row(sample)).aligned_bam()


def dr_vcf(ctx: RunContext, sample: str) -> Path:
    if mtbc_only(ctx, sample):
        return ctx.path(rel(sample, "mtbc_only.vcf"))
    return v1files.V1Layout.from_row(ctx.row(sample)).final_vcf()


def _v1_calls(exe: StageExecution, bam: Path, work: Path) -> str:
    """The v1 calling block (high- and low-confidence calls, v1 filters) on a BAM, canonical VCF text."""
    from ..variants import recall as rc
    p = exe.plan
    block = rc.Block(int(p.params["low_depth.mpileup_max_depth"]), int(p.params["upstream.call_qual_cutoff"]),
                     int(p.params["upstream.call_dp_cutoff"]), int(p.params["upstream.call_final_dp_cutoff"]),
                     rc.number_text(p.params["upstream.call_final_min_alt_fraction"]),
                     rc.number_text(p.params["upstream.call_min_alt_fraction"]),
                     int(p.params["upstream.call_min_alt_reads"]),
                     int(p.params["upstream.call_low_min_alt_reads"]),
                     int(p.params["upstream.call_final_min_alt_reads"]))
    whole = work / "pileup.bcf"
    exe.run_tool(rc.mpileup_argv(block, p.inputs["reference"], bam, whole), log_name="call_mpileup")
    exe.run_tool(rc.call_argv(whole, work / "raw.vcf", False), log_name="call_v")
    exe.run_tool(rc.call_argv(whole, work / "raw_A.vcf", True), log_name="call_A")
    exe.run_tool(rc.view_exclude_argv(block.low_filter(), work / "raw_A.vcf", work / "n_alt.vcf"),
                 log_name="call_n_alt")
    exe.run_tool(rc.intersect_argv(work / "n_alt.vcf", p.inputs["whodr"], False), log_name="call_low",
                 stdout_path=work / "low.vcf")
    _, low_body = rc.split_vcf((work / "low.vcf").read_text(encoding="utf-8"))
    exe.run_tool(rc.view_exclude_argv(block.first_filter(False), work / "raw.vcf", work / "high1.vcf"),
                 log_name="call_high")
    high = rc.merge_adjacent_snvs((work / "high1.vcf").read_text(encoding="utf-8"))
    (work / "high.vcf").write_text(high, encoding="utf-8")
    head, high_body = rc.split_vcf(high)
    if high_body and low_body:
        exe.run_tool(rc.intersect_argv(work / "low.vcf", work / "high.vcf", True), log_name="call_clean",
                     stdout_path=work / "clean.vcf")
        _, clean = rc.split_vcf((work / "clean.vcf").read_text(encoding="utf-8"))
    else:
        clean = low_body
    (work / "merge.vcf").write_text("".join(head + rc.union_first_per_position(high_body, clean)),
                                    encoding="utf-8")
    exe.run_tool(rc.view_exclude_argv(block.final_filter(False), work / "merge.vcf", work / "final.vcf"),
                 log_name="call_final")
    fhead, body = rc.split_vcf((work / "final.vcf").read_text(encoding="utf-8"))
    return sample_column(rc.canonical_vcf(body, fhead, p.params["assay"], "mtbc_only"), bam, exe.sample)


def sample_column(vcf: str, bam: Path, sample: str) -> str:
    """bcftools names the sample column of a BAM without an @RG SM after the BAM path, which holds the output
    folder; that column is named after the sample instead (v2.1 determinism check 11-30: outputs must not
    depend on the output folder). A column from @RG SM (v1 BAMs, this engine's alignment) is kept."""
    lines = vcf.split("\n")
    for i, line in enumerate(lines):
        if line.startswith("#CHROM"):
            cells = line.split("\t")
            if len(cells) == 10 and cells[9] == str(bam):
                cells[9] = sample
                lines[i] = "\t".join(cells)
            break
    return "\n".join(lines)


class CoinfectionReadsStage(Stage):
    name = "coinfection_reads"
    # 2: scope field (coinfection.competitive_min_ntm_fraction, PI 11-29 am 3 2b); 3: bwa -K; 4: reference
    # choice SELECTION_RULE, genome SHA-256 in the panel, reference folder per list (PI 11-29 pm 3); 5: tier
    # of a competitive candidate (r, L; PI 11-30), alignment of the v1 filtered reads without a v1 BAM; 6: no
    # output-folder path in the outputs (MTBC-only VCF sample column, samtools --no-PG; determinism 11-30)
    version = "6"
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        assert sample is not None
        if not stage_scope(ctx, sample):
            return ("not in the H1 option 2 scope (MTBC-only reads: the mixed-infection tier, or "
                    "coinfection.competitive_min_ntm_fraction; coinfection.mtbc_only_reads off) and not a "
                    "competitive candidate")
        return None

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        from ..resources import design_file
        from ..upstream import align_params
        from .species_stages import _fastq
        from .stages import _species_rel, resolve_primer_bed
        assert sample is not None
        layout = v1files.V1Layout.from_row(ctx.row(sample))
        bam, bai = layout.aligned_bam()
        st = stage_scope(ctx, sample)
        ref = ctx.extra["reference"]
        rdb = ctx.extra["bundles"]["gma_rdb"].path
        ldb = ctx.extra["bundles"]["gma_ldb"].path
        sdb = ctx.extra.get("species_db") or ctx.extra.get("coinfection_sdb")
        if sdb is None:
            from ..errors import ConfigError
            raise ConfigError("coinfection_reads needs a pinned gma_sdb (the NTM reference genomes)")
        panel = list(ctx.config.value("coinfection.ntm_reference_species"))
        try:
            refs = cp.panel_references(Path(sdb.path), panel)
        except ValueError as exc:
            from ..errors import ConfigError
            raise ConfigError(str(exc)) from exc
        if st == SCOPE_TIER and not present(ctx, bam):  # interpret: v1 stopped at its MTBC gate (PI 11-30)
            r1, r2 = _fastq(ctx, sample)
            reads = {"filt_r1": r1, "filt_r2": r2}
        else:
            reads = {"bam": bam, "bam_index": bai}
        inputs = {"species_call": ctx.path(_species_rel(sample)), **reads,
                  "reference": ref.fasta, "reference_fai": ref.fai,
                  "gene_regions": rdb / "regions" / "gene_regions.tsv",
                  "lineage_markers": ldb / "lineage_markers.tsv", "whodr": design_file("whodr_v2"),
                  **{f"ntm:{r.ref_id}": r.path for r in refs}}
        positions = str(ctx.config.value("coinfection.homologous_positions") or "")
        if positions:
            inputs["homologous_positions"] = resolve_primer_bed(positions)
        keys = ["coinfection.min_score_margin", "coinfection.homologous_positions_action",
                "low_depth.mpileup_max_depth", "run.threads", *CALL_KEYS]
        if st == SCOPE_TIER:
            keys += TIER_KEYS
        params = {"assay": ctx.assay, "panel": [r.entry() for r in refs],
                  "panel_selection": cp.SELECTION_RULE, "scope": st,
                  "read_source": READS_V1 if "bam" in reads else READS_ENGINE,
                  **ctx.config.subset(keys)}
        if "bam" not in reads:
            params["align"] = align_params(ctx.assay, sample, int(ctx.config.value("run.threads")))
        tools = {t: ctx.extra["tool_pins"][t] for t in ("bwa", "samtools", "bcftools", "bedtools")}
        return StagePlan(inputs=inputs, params=params, tools=tools,
                         outputs={"fields": rel(sample, "coinfection.tsv"),
                                  "bam": rel(sample, "mtbc_only.bam"),
                                  "bai": rel(sample, "mtbc_only.bam.bai"),
                                  "vcf": rel(sample, "mtbc_only.vcf")})

    def execute(self, exe: StageExecution) -> None:
        import csv

        p = exe.plan
        work = exe.ctx.outdir / "tmp" / f"{exe.sample}.coinfection"
        shutil.rmtree(work, ignore_errors=True)
        work.mkdir(parents=True)
        t = max(1, int(p.params["run.threads"]))
        refs = []
        for entry in p.params["panel"]:
            species, ref_id, sha = entry.split("|")
            refs.append(cp.PanelRef(species, ref_id, p.inputs[f"ntm:{ref_id}"], sha))
        root = exe.ctx.outdir / "coinfection" / "reference"
        built = cp.ensure_reference(root, p.inputs["reference"], refs,
                                    lambda argv, name: exe.run_tool(argv, log_name=name))
        fa = built.fasta
        if "bam" in p.inputs:
            source_bam = p.inputs["bam"]
        else:  # PI 11-30: a competitive candidate without a v1 BAM: the v1 alignment block on its reads
            from ..runner import tool_env
            from ..upstream import C_ENV, align_pipeline, bash_argv
            h37rv = cp.ensure_h37rv_index(root, p.inputs["reference"],
                                          lambda argv, name: exe.run_tool(argv, log_name=name))
            raw = work / "aligned.raw.bam"
            exe.run_tool(bash_argv(align_pipeline(p.params["align"], h37rv, p.inputs["filt_r1"],
                                                  p.inputs["filt_r2"], work, raw, None)),
                         log_name="align_v1_block", env={**tool_env(t), **C_ENV})
            # as the align stage (D2): no bwa @PG (paths, threads) in the header
            header = work / "aligned.header.sam"
            exe.run_tool(["samtools", "view", "--no-PG", "-H", raw], log_name="align_header",
                         stdout_path=header)
            header.write_text("".join(x for x in header.read_text(encoding="utf-8").splitlines(True)
                                      if not x.startswith("@PG")), encoding="utf-8")
            source_bam = work / "aligned.bam"
            exe.run_tool(["samtools", "reheader", "--no-PG", header, raw], log_name="align_reheader",
                         stdout_path=source_bam)
            exe.run_tool(["samtools", "index", source_bam], log_name="align_index")
        with p.inputs["lineage_markers"].open(encoding="utf-8", newline="") as h:
            markers = [int(r["pos"]) for r in csv.DictReader(h, delimiter="\t")]
        genes = cp.regions_bed(p.inputs["gene_regions"], markers, work / "regions.bed")
        sub, col = work / "sub.bam", work / "collated.bam"
        exe.run_tool(cp.extract_argv(source_bam, work / "regions.bed", sub, t), log_name="extract")
        exe.run_tool(cp.collate_argv(sub, col, t), log_name="collate")
        r1, r2, single, other = work / "r1.fq", work / "r2.fq", work / "single.fq", work / "other.fq"
        exe.run_tool(cp.fastq_argv(col, r1, r2, single, other), log_name="fastq")
        cp.single_end_fastq([(1, r1), (2, r2), (1, single), (1, other)], work / "se.fq")
        exe.run_tool(cp.align_argv(fa, work / "se.fq", t), log_name="bwa_mem", stdout_path=work / "aln.sam")
        cls = cp.classify(work / "aln.sam", float(p.params["coinfection.min_score_margin"]))
        masked = cp.read_positions(p.inputs.get("homologous_positions"))
        fields, keep = cp.summarize(cls, cp.fragment_spans(sub), genes, masked,
                                    mask=p.params["coinfection.homologous_positions_action"] == "mask")
        (work / "names.txt").write_text("".join(f"{q}\n" for q in sorted(keep)), encoding="utf-8")
        unsorted = work / "mtbc_only.unsorted.bam"
        exe.run_tool(["samtools", "view", "--no-PG", "-b", "-N", work / "names.txt", "-o", unsorted, sub],
                     log_name="filter")
        exe.run_tool(["samtools", "sort", "--no-PG", "-@", str(t), "-o", exe.output_path("bam"), unsorted],
                     log_name="sort")
        exe.run_tool(["samtools", "index", exe.output_path("bam")], log_name="index")
        exe.write_output("vcf", _v1_calls(exe, exe.output_path("bam"), work))
        margin = repr(float(p.params["coinfection.min_score_margin"]))
        ratio, loci = cp.tier_values(fields)
        tier = {"coinfection_tier": "-", "dr_reads": "mtbc_only"}  # the option 2 scopes: DR from MTBC reads
        if p.params["scope"] == SCOPE_TIER:
            status = tier_of(ratio, len(loci), float(p.params["coinfection.trace_min_ratio"]),
                             float(p.params["coinfection.mixed_min_ratio"]),
                             int(p.params["coinfection.tier_min_loci"]))
            dr = "-"
            if status == MIXED_SUSPECTED:
                dr = ("none" if "bam" not in p.inputs
                      else "mtbc_only" if p.params["coinfection.mtbc_only_reads"] else "all")
            tier = {"coinfection_tier": status, "dr_reads": dr,
                    "trace_min_ratio": repr(float(p.params["coinfection.trace_min_ratio"])),
                    "mixed_min_ratio": repr(float(p.params["coinfection.mixed_min_ratio"])),
                    "tier_min_loci": str(int(p.params["coinfection.tier_min_loci"]))}
        fields = {"sample_id": exe.sample, "scope": p.params["scope"], **fields, "score_margin": margin,
                  "homologous_positions": str(len(masked)), "reference_sha256": built.sha256,
                  "reference_key": built.key, "panel_selection": p.params["panel_selection"],
                  "panel": ";".join(p.params["panel"]), "read_source": p.params["read_source"],
                  "mtbc_ratio": repr(ratio), "tier_loci": str(len(loci)),
                  "tier_loci_list": ",".join(loci) or "-",
                  **tier}
        exe.write_output("fields", "field\tvalue\n" + "".join(f"{k}\t{v}\n" for k, v in fields.items()))
        shutil.rmtree(work)


TIER_KEYS = ["coinfection.trace_min_ratio", "coinfection.mixed_min_ratio", "coinfection.tier_min_loci",
             "coinfection.mtbc_only_reads"]
CALL_KEYS =["upstream.call_qual_cutoff", "upstream.call_dp_cutoff", "upstream.call_min_alt_fraction",
             "upstream.call_min_alt_reads", "upstream.call_low_min_alt_reads",
             "upstream.call_final_dp_cutoff", "upstream.call_final_min_alt_fraction",
             "upstream.call_final_min_alt_reads"]
