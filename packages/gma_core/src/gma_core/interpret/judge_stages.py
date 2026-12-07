"""Stages of the resistance judgement (DB connection; DECISIONS §75, §83).

lineage    (sample, gate-passed) gma_ldb caller with abstention -> 7_Lineage/<s>.lineage.tsv
judgement  (sample, gate-passed) catalogue matching, rules, drug calls, DR type ->
           10_Judgement/<s>.variants.tsv, <s>.drug_calls.tsv, <s>.sample_calls.tsv
           (+ <s>.option_d.tsv: decision on every recall record, F13 option D, §85)
judgement_tables (batch) <batch>.variants.tsv and <batch>.drug_calls.tsv
"""

from __future__ import annotations

import csv
import functools
import hashlib
import shutil
from pathlib import Path

import pysam

from ..config import MODE_KEY
from ..errors import InputError
from ..judge import amp as ampmod
from ..judge import largedel
from ..judge import lineage as ln
from ..judge import option_d as odm
from ..judge.calls import Judge
from ..judge.evidence import collect
from ..judge.lookup import Record, equivalence, lookup
from ..judge.rdb import Rdb
from ..judge.tables import drug_call_rows, summary_fields, variant_rows
from ..outputs import check_list_cells, render_table
from ..outputs import columns_for as _columns_for
from ..runner import RunContext, Stage, StageExecution, StagePlan
from ..variants.reference import Genome
from . import v1files

RDB_TABLES = ["catalogue.tsv", "drugs.tsv", "match/seqless_deletions.tsv", "match/exclusions.tsv",
              "match/lineage_marker_positions.tsv", "rules/lof_rules.tsv", "rules/rrdr.tsv",
              "rules/silent_rule.tsv", "rules/noisy_positions.tsv", "rules/ahpc_rule.tsv",
              "rules/epistasis_pairs.tsv", "rules/species_rules.tsv", "rules/additive_rules.tsv",
              "rules/resistance_level_rules.tsv", "rules/large_deletion_genes.tsv",
              "rules/interpretation_params.tsv", "regions/gene_regions.tsv"]
LDB_FILES = ["lineage_markers.tsv", "lineage_labels.tsv", "caller_params.tsv"]
# v2.1 (PI 11-29 pm, §77): position lists from the development evaluation give notes only (judgement
# unchanged; whether they act on the judgement is decided at the registration approval): config key, stage
# input name, variant note
# v2.2 registration 3.2 keys (default = v2.1) and the IS6110 copies of the reference (gma_rdb annotation)
BREAKPOINT_KEYS = ["large_deletion.breakpoint_rule", "large_deletion.breakpoint_window",
                   "large_deletion.breakpoint_min_reads", "large_deletion.breakpoint_scope",
                   "large_deletion.lineage_associated_deletions", "large_deletion.lineage_associated_window",
                   "large_deletion.depth_qc_rule", "qc.who_min_median_depth", "qc.who_min_fraction_ge20x",
                   "coinfection.ntm_allele_rule", "coinfection.ntm_allele_min_fraction"]
JUNCTION_KEYS = ["amp.junction_artefact_action", "amp.junction_artefact_max_distance",
                 "amp.junction_artefact_min_softclip_fraction"]  # v2.2 registration 3.5 (Amp)
MOBILE_ELEMENTS_GFF = "snpeff/data/H37Rv_who/genes.gff.gz"
POSITION_LISTS = [("coinfection.homologous_positions", "homologous_positions"),
                  ("variants.noise_positions", "noise_positions")]
POSITION_NOTES = {"homologous_positions": "NTM-homologous position (list)",
                  "noise_positions": "Listed noise position"}


JUNCTION_NOTE = "Near amplicon dropout: possible junction artefact"
JUNCTION_EXCLUDED_NOTE = "Excluded from the call: junction artefact"


def junction_artefact_notes(records: list, deletions: list, inserts_bed: Path) -> None:
    """v2.1 E8 (PI 11-29 1-1: note only, the judgement is unchanged; a rule that removes the record is v2.2):
    Amp records inside an amplicon insert that overlaps an 'Amplicon dropout' region (a junction of the
    deletion) get JUNCTION_NOTE."""
    from ..variants.annotate import affected_interval
    from .sample_qc import named_inserts
    regions = [(a, b) for d in deletions if any(n.startswith("Amplicon dropout") for n in d.notes)
               for a, b in d.regions]
    if not regions:
        return
    near = [(a, b) for a, b, _ in named_inserts(inserts_bed) if any(a <= y and x <= b for x, y in regions)]
    for r in records:
        x, y = affected_interval(r.pos, r.ref, r.alt)
        if any(a <= y and x <= b for a, b in near) and JUNCTION_NOTE not in r.extra_notes:
            r.extra_notes.append(JUNCTION_NOTE)


def junction_artefact_exclusions(records: list, deletions: list, bam, max_distance: int,
                                 min_softclip_fraction: float) -> int:
    """v2.2 registration 3.5 (amp.junction_artefact_action exclude): a record with JUNCTION_NOTE is left out
    of the call (Record.exclusion) when it is an SNV within max_distance bases of an end of an 'Amplicon
    dropout' region and at least min_softclip_fraction of its alt reads are soft-clipped. Returns the
    count."""
    ends = sorted({x for d in deletions if any(n.startswith("Amplicon dropout") for n in d.notes)
                   for a, b in d.regions for x in (a, b)})
    n = 0
    for r in records:
        if JUNCTION_NOTE not in r.extra_notes or not (len(r.ref) == 1 == len(r.alt)) or not ends:
            continue
        if min(abs(r.pos - e) for e in ends) > max_distance:
            continue
        alt, clipped = ampmod.alt_softclip(bam, r.pos, r.alt)
        if alt and clipped / alt >= min_softclip_fraction:
            r.exclusion = JUNCTION_EXCLUDED_NOTE
            n += 1
    return n


def position_list_notes(records: list, inputs: dict) -> None:
    """Add the note of each position list to the records whose affected interval overlaps a listed one."""
    from ..species.competitive import read_positions
    from ..variants.annotate import affected_interval
    for name, note in POSITION_NOTES.items():
        if name not in inputs:
            continue
        iv = read_positions(inputs[name])
        for r in records:
            a, b = affected_interval(r.pos, r.ref, r.alt)
            if any(x <= b and a <= y for x, y, _ in iv) and note not in r.extra_notes:
                r.extra_notes.append(note)
FIELD_HEADER = "field\tvalue\n"


def lineage_rel(sample: str) -> str:
    return f"7_Lineage/{sample}.lineage.tsv"


def judgement_rel(sample: str, kind: str) -> str:
    return f"10_Judgement/{sample}.{kind}.tsv"


def read_fields(path: Path) -> dict[str, str]:
    with path.open(encoding="utf-8", newline="") as h:
        return {r["field"]: r["value"] for r in csv.DictReader(h, delimiter="\t", quoting=csv.QUOTE_NONE)}


def fields_text(d: dict[str, str]) -> str:
    return FIELD_HEADER + "".join(f"{k}\t{v}\n" for k, v in d.items())


def _gate(ctx: RunContext, sample: str | None) -> str | None:
    from .stages import _gate_reason
    return _gate_reason(ctx, sample)


def _interp_params(ctx: RunContext) -> dict:
    return {k[len("interpretation."):]: p.value for k, p in sorted(ctx.config.params.items())
            if k.startswith("interpretation.")}


MIXED_LINEAGE_KEYS = ["lineage.mixed_lineage_min_depth", "lineage.mixed_lineage_min_minor",
                      "lineage.mixed_lineage_min_markers"]


class LineageStage(Stage):
    name = "lineage"
    version = "6"  # 4: MTBC mixed-lineage note (§92 draft output rule 4); 5: V21-01 T; 6: H1 MTBC-only BAM
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        return _gate(ctx, sample)

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        ldb = ctx.extra["bundles"]["gma_ldb"].path
        ref = ctx.extra["reference"]
        params = ctx.config.subset(["interpretation.lineage_caller_min_depth", "lineage.min_markers_used",
                                    "lineage.min_main_score_gap", "lineage.min_branch_score_gap",
                                    "lineage.caprae_tie_rule",
                                    "low_depth.mpileup_max_depth", *MIXED_LINEAGE_KEYS])
        if ctx.extra.get("evidence_mode"):  # batch mode interpretation layer (§91): the stored evidence
            from ..batch.evidence import ev_rel
            inputs = {"lineage_markers": ctx.path(ev_rel(sample, "lineage_markers")),
                      "lineage_marker_depth": ctx.path(ev_rel(sample, "lineage_marker_depth")),
                      "lineage_marker_ad": ctx.path(ev_rel(sample, "lineage_marker_ad")),
                      "evidence_extract": ctx.path(ev_rel(sample, "evidence_extract")),
                      **{f"ldb_{n}": ldb / n for n in LDB_FILES}}
            return StagePlan(inputs=inputs, params=params, tools={}, outputs={"lineage": lineage_rel(sample)})
        from .coinfection_stages import dr_bam, mtbc_only
        layout = v1files.V1Layout.from_row(ctx.row(sample))
        bam, bai = dr_bam(ctx, sample)  # v2.1 H1: the MTBC-only BAM of a mixed-infection sample
        inputs = {"bam": bam, "bam_index": bai, "reference": ref.fasta, "reference_fai": ref.fai,
                  **{f"ldb_{n}": ldb / n for n in LDB_FILES}}
        if not ctx.extra.get("upstream_run") and not mtbc_only(ctx, sample):  # else marker depth from the BAM
            inputs["depth"] = layout.qc_file("_dup_removed.depth")
        tools = {"bcftools": ctx.extra["tool_pins"]["bcftools"]}
        return StagePlan(inputs=inputs, params=params, tools=tools,
                         outputs={"lineage": lineage_rel(sample)})

    def execute(self, exe: StageExecution) -> None:
        p = exe.plan
        work = exe.ctx.outdir / "tmp" / f"{exe.sample}.lineage"
        shutil.rmtree(work, ignore_errors=True)
        work.mkdir(parents=True)
        bc = ln.Barcode(p.inputs["ldb_lineage_markers.tsv"].parent,
                        p.params["interpretation.lineage_caller_min_depth"])
        if "bam" in p.inputs:
            (work / "markers.tsv").write_text(bc.regions_text())
            exe.run_tool(ln.mpileup_argv(p.params["low_depth.mpileup_max_depth"], p.inputs["reference"],
                                         work / "markers.tsv", p.inputs["bam"], work / "m.bcf"),
                         log_name="mpileup")
            exe.run_tool(ln.call_argv(work / "m.bcf", work / "m.vcf"), log_name="call")
            calls = ln.parse_vcf(work / "m.vcf")
            if "depth" in p.inputs:
                depths = ln.parse_depth(p.inputs["depth"], set(bc.pos))
            else:  # run (E3, D13): samtools depth -aa at the markers, as the batch evidence layer
                from ..batch.evidence import marker_depth_argv

                (work / "markers.bed").write_text(
                    "".join(f"NC_000962.3\t{q - 1}\t{q}\n" for q in sorted(set(bc.pos))))
                exe.run_tool(marker_depth_argv(work / "markers.bed", p.inputs["bam"]),
                             log_name="marker_depth", stdout_path=work / "marker_depth.tsv")
                depths = ln.parse_depth(work / "marker_depth.tsv", set(bc.pos))
            exe.run_tool(ln.marker_ad_argv(p.inputs["reference"], work / "markers.tsv", p.inputs["bam"],
                                           work / "ad.bcf"), log_name="mixlin_mpileup")
            exe.run_tool(ln.marker_ad_query_argv(work / "ad.bcf"), log_name="mixlin_query",
                         stdout_path=work / "ad.tsv")
            ad_text = (work / "ad.tsv").read_text()
        else:  # batch mode: the marker call set and depths of the evidence layer
            import hashlib

            from ..batch.evidence import check_stored
            check_stored("lineage_regions", hashlib.sha256(bc.regions_text().encode()).hexdigest(),
                         p.inputs["evidence_extract"])
            with p.inputs["lineage_markers"].open(encoding="utf-8", newline="") as h:
                calls = {int(r["pos"]): (r["ref"], r["alt"]) for r in csv.DictReader(h, delimiter="\t")}
            depths = ln.parse_depth(p.inputs["lineage_marker_depth"], set(bc.pos))
            ad_text = p.inputs["lineage_marker_ad"].read_text()
        mm = p.params["lineage.min_markers_used"]
        mg = p.params["lineage.min_main_score_gap"]
        mb = p.params["lineage.min_branch_score_gap"]
        c = ln.call(bc, calls, depths, mm if mm > 0 else None, mg, mb,
                    caprae_tie=bool(p.params["lineage.caprae_tie_rule"]))
        def f6(x: float | None) -> str:
            return "-" if x is None else f"{x:.6f}"
        out = {"status": c.status, "lineage_call_v1": c.lineage_call, "best": c.best or "-",
               "second": c.second or "-", "v1_second": c.v1_second or "-",
               "main_other": c.main_other or "-", "branch_other": c.branch_other or "-",
               "branch_score_gap": f6(c.branch_score_gap),
               "final": c.final or "-", "ancestors_final": ";".join(c.ancestors_final) or "-",
               "sub_lowered": c.sub_lowered or "-", "tie_rule": c.tie_rule or "-", **c.fields()}
        md, mn, mk = (p.params[k] for k in MIXED_LINEAGE_KEYS)
        deep, mixed = ln.mixed_lineage_counts(ad_text, int(md), float(mn))
        out["mixed_lineage_markers_deep"] = str(deep)
        out["mixed_lineage_markers_minor"] = str(mixed)
        out["mixed_lineage_note"] = ln.mixed_lineage_note(deep, mixed, int(mk), int(md), float(mn))
        exe.write_output("lineage", fields_text(out))
        shutil.rmtree(work)


def deletion_genes_for_lof(assay: str, deletions: list) -> set[str]:
    """Genes with a large deletion of the large deletion module, left out of the LoF gene supplement
    (§85): WGS and Hyb (Hyb judged inside the capture); Amp gives dropout notes only."""
    return {d.gene for d in deletions} if assay in ("WGS", "Hyb") else set()


def large_deletion_targets(assay: str, manifest: Path, manifest_lit: Path) -> list[tuple[int, int]] | None:
    """Positions where low depth counts for large deletions: Amp the whov3 manifest target, Hyb the
    capture of the literature manifest (outside the capture the depth is 0; §85), WGS everywhere."""
    if assay == "Amp":
        return largedel.target_intervals(manifest)
    if assay == "Hyb":
        return largedel.target_intervals(manifest_lit)
    return None


def f13_value(row: dict[str, str], deleted: set[str]) -> tuple[str, str]:
    """(value, note) of one F13 drug-table row. LoF genes with a large deletion of the large
    deletion module (WGS, Hyb; §84, §85) are left out of the LoF gene supplement; without the
    remaining genes the rule result stands."""
    from . import assessability as asm
    value, note = row["result"], ("" if row["note"] == "-" else row["note"])
    over = [g for g in row["lof_genes_over"].split(",") if g != "-"]
    keep = [g for g in over if g not in deleted]
    if not over or keep == over:
        return value, note
    if keep:
        counts = {g: (int(b), int(n)) for g, bn in (x.split(":") for x in row["lof_genes_below"].split(","))
                  for b, n in [bn.split("/")]}
        return asm.NOT_ASSESSABLE, asm.lof_note([(g, *counts[g]) for g in keep])
    base = row[asm.rule_column(row["rule"])]
    if base == asm.ASSESSABLE and row["b_partial"] == "yes":
        genes = [x.split(":")[0] for x in row["b_genes_below"].split(",") if x != "-"]
        return base, asm.PARTIAL_PREFIX + ", ".join(genes)
    return base, ""


def sample_median_depth(path: Path) -> float | None:
    """median_depth of 5_QC/<s>.sample_depth.tsv (WGS the genome, Hyb the target); None when absent."""
    try:
        return float(read_fields(path)["median_depth"])
    except (KeyError, ValueError):
        return None


def low_depth_from_deletion(row: dict[str, str], deleted: set[str], gene: str) -> bool:
    """v2.1 (PI 11-30 pm 3): the drug's F13 result is 'Not assessable (low depth)' because of the large
    deletion of gene: the result with the deleted LoF genes left out of the supplement (f13_value) is not
    assessable, no LoF gene without a deletion is over the supplement limit, gene has B positions below the
    threshold, and every gene with B positions below has a deletion (b_genes_below; under rule A the A
    positions are not split by gene)."""
    from . import assessability as asm
    value, note = f13_value(row, deleted)
    if value != asm.NOT_ASSESSABLE or note.startswith(asm.LOF_NOTE_PREFIX):
        return False
    genes = {x.split(":")[0] for x in row["b_genes_below"].split(",") if x not in ("-", "")}
    return gene in genes and genes <= deleted


def partial_deletion_calls(deletions: list, f13_rows: list[dict[str, str]], deleted: set[str]) -> None:
    """v2.1 (PI 11-30 pm 3): per drug of a whov3 partial deletion of a WHO LoF gene, R (start codon in the
    region, WHO LoF rule) or U when the drug's low depth comes from the deletion; other drugs keep their
    result with the note 'Partial deletion detected: ...' only."""
    rows = {r["drug"]: r for r in f13_rows}
    for d in deletions:
        if not d.lof_partial:
            continue
        for drug in d.drugs:
            row = rows.get(drug)
            if row is not None and low_depth_from_deletion(row, deleted, d.gene):
                d.drug_calls[drug] = "R" if d.start_lost and d.lof_r else "U"


GRADE_CALL = {"1": "R", "2": "R", "3": "U", "4": "S", "5": "S"}  # R11: the catalogue row decides (Groups 1-5)


def catalogue_exact_call(rdb: Rdb, genome: Genome, gene: str, drug: str, j) -> str | None:
    """R11 (v2.2 registration 3.2): the call of the WHO v3 row with the exact left-normalised POS/REF/ALT of a
    resolved deletion (lookup step 1), or None. A junction with unknown inserted bases has no key."""
    from ..variants.normalize import left_normalize
    if "N" in j.inserted:
        return None
    pos = j.start - 1
    k = left_normalize(pos, genome.fetch(pos, j.end), genome.fetch(pos, pos) + j.inserted, genome)
    rows = [r for r in rdb.by_key.get((k.pos, k.ref, k.alt), [])
            if r["source"] == "WHO_v3" and r["drug"] == drug and r["gene"] == gene]
    return GRADE_CALL.get(rows[0]["grade"]) if rows else None


def breakpoint_drug_call(g, bps: list, lof_r: bool, catalogue) -> str | None:
    """The call of one drug row in the range from the breakpoints of the deletion's regions (registration
    3.2):
    start codon -> R (WHO LoF rule); an exact catalogue row (R11) -> its call; frameshift -> R (WHO LoF
    rule); in-frame -> U. None = the v2.1 result (a region unresolved or IS6110, past the 3′ end, outside the
    gene body, or a frameshift of a gene whose LoF grade is not 1-2)."""
    from ..judge.breakpoints import RESOLVED
    if not bps or any(bp.status != RESOLVED for bp in bps):
        return None
    classes = [largedel.junction_class(g, bp.junction.start, bp.junction.end, bp.junction.net) for bp in bps]
    if largedel.START_CODON in classes:
        return "R" if lof_r else None
    if len(bps) == 1:
        got = catalogue(bps[0].junction)
        if got is not None:
            return got
    if any(c in (largedel.PAST_3PRIME, largedel.OUTSIDE_GENE) for c in classes):
        return None
    if sum(bp.junction.net for bp in bps) % 3:
        return "R" if lof_r else None
    return "U"


def sample_condition(assay: str, lineage: ln.LineageCall, sample_depth: Path | None) -> str | None:
    """R15 (registration draft 4): None when the sample may get new calls from the breakpoints (a determined
    Main_lineage; WGS also WHO_depth_QC PASS), else the reason (the note of breakpoint_calls)."""
    reasons = []
    main = (lineage.main or "").strip()
    if main in ("", "-", "N/A") or main.startswith("Not determined"):
        reasons.append(largedel.LINEAGE_NOT_DETERMINED)
    if assay == "WGS":
        who = read_fields(sample_depth).get("who_depth_qc", "") if sample_depth is not None else ""
        if who != "PASS":
            reasons.append(largedel.WHO_QC_NOT_PASSED)
    return ", ".join(reasons) or None


def breakpoint_calls(deletions: list, f13_rows: list[dict[str, str]], deleted: set[str], spans: dict,
                     breakpoints: dict[str, list] | None, scope: str, catalogue,
                     lineage_intervals: dict[str, list[tuple[int, int]]] | None, lineage_window: int,
                     sample_condition: str | None = None) -> None:
    """v2.2 registration 3.2 on the definite partial deletions of WHO LoF genes (after
    partial_deletion_calls).
    breakpoints (gene -> one judge.breakpoints.Breakpoints per region; None = large_deletion.breakpoint_rule
    off): the note 'Partial deletion detected: ...' gets the breakpoints; in whov3 the rows in the range
    (scope not_assessable: the rows the deletion made not assessable; non_r: also S and U rows) that are not
    R are judged by breakpoint_drug_call. A row R by a variant is outside the range (Deletion.r_row_calls).
    lineage_intervals (R12; None = no list): a listed deletion is not used for R: its R and not-assessable
    rows are U, S and U rows stay; whov3_tbp_lit: its gene call R becomes U.
    sample_condition (R15; None = the sample meets it): the reason why the sample does not meet the condition
    for new calls; then the breakpoints change no call (v2.1 calls) and the rows in the range get the note
    'Breakpoints not used for the call (<reason>)'."""
    rows = {r["drug"]: r for r in f13_rows}
    for d in deletions:
        if not d.definite_partial:
            continue
        g = spans[d.gene]
        bps = breakpoints.get(d.gene) if breakpoints is not None else None
        if bps:
            tail = " / ".join(largedel.breakpoint_tail(g, bp) for bp in bps)
            d.notes = [f"{n} ({tail})" if n.startswith("Partial deletion detected: ") else n for n in d.notes]
        r12 = lineage_intervals is not None and largedel.lineage_associated(d, lineage_intervals,
                                                                              lineage_window)
        if r12:
            d.notes.append(largedel.LINEAGE_ASSOCIATED_NOTE)
        if not d.lof_partial:  # whov3_tbp_lit: the gene call (start codon, literature) - R12 only
            if r12 and d.call == "R":
                d.call, d.evidence = "U", "-"
            continue
        v21 = dict(d.drug_calls)
        if r12:
            d.drug_calls = {k: ("U" if v in ("R", "U") else v) for k, v in v21.items()}
            d.r_row_calls = dict(d.drug_calls)
            continue
        if bps is None:
            continue
        d.r_row_calls = v21
        new = dict(v21)
        in_range = []
        for drug in d.drugs:
            row = rows.get(drug)
            low = row is not None and low_depth_from_deletion(row, deleted, d.gene)
            if v21.get(drug) == "R" or (scope == "not_assessable" and not low):
                continue
            in_range.append(drug)
            if sample_condition is not None:  # R15: no call from the breakpoints in this sample
                continue
            call = breakpoint_drug_call(g, bps, d.lof_r,
                                        lambda j, drug=drug, gene=d.gene: catalogue(gene, drug, j))
            if call is None or (call == "S" and not low):
                continue  # v2.1 result (an S from the catalogue only ends a low depth the deletion caused)
            new[drug] = call
        if sample_condition is not None and in_range:
            d.notes.append(largedel.SAMPLE_CONDITION_NOTE.format(reason=sample_condition))
        d.drug_calls = new


def depth_qc_reason(assay: str, sample_depth: Path, min_median: float, min_fraction: float) -> str | None:
    """v2.2 registration 3.10: None when the sample passes the depth QC (WGS: WHO_depth_QC PASS; Hyb: target
    median depth and >= 20x share at the WHO values), else the note of depth_qc_calls."""
    f = read_fields(sample_depth)
    median, rate = f.get("median_depth", "-"), f.get("ge20x_rate", "-")
    if assay == "WGS":
        ok = f.get("who_depth_qc") == "PASS"
    else:
        try:
            ok = float(median) >= min_median and float(rate) >= 100 * min_fraction
        except ValueError:
            ok = False
    return None if ok else largedel.DEPTH_QC_NOTE.format(median=median, rate=rate)


def depth_qc_calls(deletions: list, reason: str | None) -> None:
    """v2.2 registration 3.10 (after breakpoint_calls): in a sample below the depth QC every deletion R (whole
    gene, start codon, breakpoint frameshift or catalogue row) becomes 'NA' (judge.calls: Not assessable (low
    depth)); a row R by a variant keeps R without the deletion. The note goes to the drugs whose deletion
    call was R. S, U and note-only rows are unchanged."""
    if reason is None:
        return
    for d in deletions:
        if d.lof_partial:
            hit = sorted({x for x, c in d.drug_calls.items() if c == "R"}
                         | {x for x, c in (d.r_row_calls or {}).items() if c == "R"})
            d.drug_calls = {x: ("NA" if c == "R" else c) for x, c in d.drug_calls.items()}
            if d.r_row_calls is not None:
                d.r_row_calls = {x: ("NA" if c == "R" else c) for x, c in d.r_row_calls.items()}
            for x in hit:
                d.drug_notes.setdefault(x, []).append(reason)
        elif d.call == "R":
            d.call, d.evidence = "NA", "-"
            d.notes.append(reason)


def ntm_allele_rule(params: dict, inputs: dict):
    """v2.2 registration 3.11: the rule object for the Judge when the rule is on and the sample's NTM fraction
    (8_Kraken2/<s>.ntm_fraction.tsv) is at or above coinfection.ntm_allele_min_fraction; else None."""
    from ..judge.calls import NtmAlleleRule
    from ..species.competitive import read_positions
    from .species import NTM_FRACTION_UNITS, ntm_at_or_above, read_ntm_units
    scope = str(params.get("coinfection.ntm_allele_rule", "off"))
    if scope == "off" or "ntm_fraction" not in inputs:
        return None
    units = read_ntm_units(inputs["ntm_fraction"])  # exact 1e-5 units (GPDB 054-1, PI 12-03 night 26 B)
    if units is None or not ntm_at_or_above(units, params["coinfection.ntm_allele_min_fraction"]):
        return None
    fraction = units / NTM_FRACTION_UNITS
    listed: tuple[tuple[int, int], ...] = ()
    if scope == "listed":
        if "homologous_positions" not in inputs:
            raise InputError("coinfection.ntm_allele_rule listed needs coinfection.homologous_positions")
        listed = tuple((x, y) for x, y, _ in read_positions(inputs["homologous_positions"]))
    return NtmAlleleRule(scope, fraction, listed)


def read_lineage(path: Path) -> ln.LineageCall:
    f = read_fields(path)

    def num(x: str):
        return None if x == "-" else float(x)
    score = num(f["Lineage_score"])
    gap = num(f["Lineage_score_gap"])
    def blank(x: str) -> str:
        return "" if x == "-" else x
    return ln.LineageCall(f["lineage_call_v1"], blank(f["best"]), blank(f["second"]), score,
                          None if score is None or gap is None else score - gap,
                          int(f["Lineage_markers_used"]), "", "", f["Main_lineage"], f["Sub_lineage"],
                          f["status"], main_score_gap=num(f["Lineage_main_score_gap"]),
                          main_other=blank(f["main_other"]), final=blank(f["final"]),
                          sub_lowered=blank(f["sub_lowered"]),
                          ancestors_final=tuple(x for x in f["ancestors_final"].split(";") if x != "-"),
                          branch_other=blank(f["branch_other"]),
                          branch_score_gap=num(f["branch_score_gap"]), v1_second=blank(f["v1_second"]),
                          tie_rule=blank(f.get("tie_rule", "-")))


class JudgementStage(Stage):
    name = "judgement"
    version = "13"
    # 5: v2.1 normalised VCF (L14), lookup order and equivalence (L16, L15); 6: position lists;
    # 7: Amp dropout threshold = the assessable threshold of the sample (E5 call DP floor); 8: LoF partial
    # deletions (PI 11-30); 9: their PI 11-30 pm 3 definition (start codon only; whov3 per drug, only where
    # the deletion made the drug not assessable); 10: definite deletions only (PI 11-30 pm 5); 11: v2.2
    # registration 3.2 breakpoint rule and R12; 12: 3.10 deletion R needs the depth QC, 3.11 NTM-derived
    # alleles (outputs as version 10 with the keys off); 13: 3.5 Amp junction artefact exclusion (keys
    # amp.junction_artefact_*; outputs as version 10 with the action 'note')
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        return _gate(ctx, sample)

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        from .stages import _drug_rel, _variants_rel
        assert sample is not None
        rdb = ctx.extra["bundles"]["gma_rdb"].path
        ref = ctx.extra["reference"]
        if ctx.extra.get("evidence_mode"):  # batch mode interpretation layer (§91): no BAM
            if ctx.assay != "WGS":
                raise InputError("batch mode: WGS only")
            from ..batch.evidence import ev_rel
            reads = {k: ctx.path(ev_rel(sample, k)) for k in ("read_evidence", "linkage", "largedel_depth",
                                                               "evidence_extract")}
        else:
            from .coinfection_stages import dr_bam
            bam, bai = dr_bam(ctx, sample)  # v2.1 H1: the MTBC-only BAM of a mixed-infection sample
            reads = {"bam": bam, "bam_index": bai}
        inputs = {"variants": ctx.path(_variants_rel(sample)), "drug_table": ctx.path(_drug_rel(sample)),
                  "lineage": ctx.path(lineage_rel(sample)), **reads,
                  "reference": ref.fasta, "reference_fai": ref.fai,
                  "assessability_manifest": rdb / f"regions/drug_assessability_{ctx.assay}_whov3.tsv",
                  "assessability_manifest_lit":
                      rdb / f"regions/drug_assessability_{ctx.assay}_whov3_tbp_lit.tsv",
                  **{f"rdb_{n}": rdb / n for n in RDB_TABLES}}
        params = {"assay": ctx.assay, "interpretation": _interp_params(ctx),
                  **ctx.config.subset(["low_depth.rule", "large_deletion.min_length",
                                       "large_deletion.max_depth", "low_depth.mpileup_max_depth",
                                       "large_deletion.partial_max_depth_ratio", *BREAKPOINT_KEYS])}
        if ctx.assay == "Amp":  # v2.2 registration 3.5
            params.update(ctx.config.subset(JUNCTION_KEYS))
        if ctx.assay in ("WGS", "Hyb") and params["large_deletion.breakpoint_rule"]:  # v2.2 registration 3.2
            inputs["mobile_elements"] = rdb / MOBILE_ELEMENTS_GFF  # IS6110 copies (judge.breakpoints)
            if ctx.extra.get("evidence_mode"):
                from ..batch.evidence import ev_rel
                inputs["breakpoint_reads"] = ctx.path(ev_rel(sample, "breakpoint_reads"))
        if ctx.assay in ("WGS", "Hyb") and str(params["coinfection.ntm_allele_rule"]) != "off":  # 3.11
            from .stages import ntm_fraction_rel
            inputs["ntm_fraction"] = ctx.path(ntm_fraction_rel(sample))
        lineage_list = str(params["large_deletion.lineage_associated_deletions"] or "")
        if lineage_list:  # R12: 'design:<name>' (a pinned design file)
            from .stages import resolve_primer_bed
            inputs["lineage_associated"] = resolve_primer_bed(lineage_list)
        if ctx.assay in ("WGS", "Hyb"):  # v2.1 definite partial deletions (PI 11-30 pm 5): sample median
            from .stages import sample_depth_rel
            inputs["sample_depth"] = ctx.path(sample_depth_rel(sample))
        from .stages import resolve_primer_bed  # 'design:<name>' = a pinned design file (PI 11-30 list)
        for key, name in POSITION_LISTS:  # v2.1 (PI 11-29 pm): note only
            if str(ctx.config.value(key) or ""):
                inputs[name] = resolve_primer_bed(str(ctx.config.value(key)))
        if ctx.assay == "Amp":
            from ..resources import design_file
            from .stages import _depth_rel as _drel
            inputs["amp_primers"] = design_file("amp_primers")
            inputs["amp_inserts"] = design_file("amp_inserts")
            inputs["position_depth"] = ctx.path(_drel(sample))  # v2.1 E8: amplicon dropout (F13 depth)
            from .stages import f13_min_dp  # the assessable threshold of the sample (v2.1 E5 call DP floor)
            params["amplicon_dropout_at_or_below"] = f13_min_dp(ctx, sample)[0]["low_depth_min_dp"]
            params["primer_overlap_note"] = "ampliconclip --soft-clip --both-ends; mpileup -a AD"
        outputs = {k: judgement_rel(sample, k) for k in ("variants", "drug_calls", "sample_calls")}
        outputs["normalized_vcf"] = f"6_Variant_Call/{sample}.normalized.vcf"
        from .stages import _depth_rel, option_d_for
        params["f13_option_d"] = option_d_for(ctx, sample)  # v2.1 H1: not for an MTBC-only sample
        if params["f13_option_d"]:
            inputs["position_depth"] = ctx.path(_depth_rel(sample))
            params.update(ctx.config.subset(["f13_option_d.r_min_dp", "f13_option_d.r_min_alt_fragments",
                                             "f13_option_d.r_min_vaf", "f13_option_d.absence_min_dp"]))
            note_key = f"interpretation.low_depth_min_dp_{ctx.assay}"
            params["low_depth_note_at_or_below"] = ctx.config.value(note_key)
            outputs["option_d"] = judgement_rel(sample, "option_d")
        tools = {"samtools": ctx.extra["tool_pins"]["samtools"]} if "bam" in inputs else {}
        return StagePlan(inputs=inputs, params=params, tools=tools, outputs=outputs)

    def execute(self, exe: StageExecution) -> None:
        p = exe.plan
        assay, ip = p.params["assay"], p.params["interpretation"]
        mode = ip["mode"]
        rdb = Rdb.load(p.inputs["rdb_catalogue.tsv"].parent, ip)
        with p.inputs["variants"].open(encoding="utf-8", newline="") as h:
            records = [Record.from_row(r) for r in csv.DictReader(h, delimiter="\t", quoting=csv.QUOTE_NONE)]
        with p.inputs["drug_table"].open(encoding="utf-8", newline="") as h:
            f13_rows = list(csv.DictReader(h, delimiter="\t"))
        for r in f13_rows:
            if r["rule"] != p.params["low_depth.rule"]:
                raise InputError(f"F13 table rule {r['rule']} differs from low_depth.rule")
        lineage = read_lineage(p.inputs["lineage"])
        if p.params["f13_option_d"]:
            records = self.option_d(exe, rdb, records)
        position_list_notes(records, p.inputs)
        work = exe.ctx.outdir / "tmp" / f"{exe.sample}.judgement"
        shutil.rmtree(work, ignore_errors=True)
        work.mkdir(parents=True)
        largedel.windows_bed(rdb, assay, work / "windows.bed")
        if "bam" in p.inputs:
            exe.run_tool(largedel.depth_argv(work / "windows.bed", p.inputs["bam"]), log_name="depth",
                         stdout_path=work / "depth.tsv")
            depth = largedel.parse_depth(work / "depth.tsv")
        else:  # batch mode: the window depth of the evidence layer (same windows required)
            from ..batch.evidence import check_stored, windows_sha256
            check_stored("largedel_windows", windows_sha256(work / "windows.bed"),
                         p.inputs["evidence_extract"])
            depth = largedel.parse_depth(p.inputs["largedel_depth"])
        targets = large_deletion_targets(assay, p.inputs["assessability_manifest"],
                                         p.inputs["assessability_manifest_lit"])
        found = largedel.detect(rdb, assay, depth, p.params["large_deletion.min_length"],
                                p.params["large_deletion.max_depth"], targets)
        sure = None  # v2.1 (PI 11-30 pm 5): the new LoF rule for definite deletions only (WGS, Hyb)
        if "sample_depth" in p.inputs:
            sure = functools.partial(largedel.definite_deletion, depth,
                                     sample_median=sample_median_depth(p.inputs["sample_depth"]),
                                     ratio=float(p.params["large_deletion.partial_max_depth_ratio"]))
        deletions = largedel.judge(rdb, assay, mode, found, targets, sure)
        if assay == "Amp":  # v2.1 E8: dropout of any targeted gene (F13 depth), besides the v1 rule above
            from . import assessability as asm
            deletions += largedel.amplicon_dropouts(
                p.inputs["assessability_manifest"], asm.read_depth_table(p.inputs["position_depth"]),
                int(p.params["amplicon_dropout_at_or_below"]), int(p.params["large_deletion.min_length"]),
                {d.gene for d in deletions})
            junction_artefact_notes(records, deletions, p.inputs["amp_inserts"])  # v2.1 E8 (PI 11-29 1-1)
            if p.params.get("amp.junction_artefact_action", "note") == "exclude":  # v2.2 registration 3.5
                with pysam.AlignmentFile(str(p.inputs["bam"])) as jb:
                    junction_artefact_exclusions(
                        records, deletions, jb, int(p.params["amp.junction_artefact_max_distance"]),
                        float(p.params["amp.junction_artefact_min_softclip_fraction"]))
        deleted = deletion_genes_for_lof(assay, deletions)
        f13 = {r["drug"]: f13_value(r, deleted) for r in f13_rows}
        partial_deletion_calls(deletions, f13_rows, deleted)  # v2.1 LoF partial deletions (PI 11-30 pm 3)
        genome = Genome(p.inputs["reference"])
        self.breakpoint_rule(exe, rdb, genome, deletions, f13_rows, deleted, lineage)  # v2.2 registration 3.2
        if p.params["large_deletion.depth_qc_rule"] and assay in ("WGS", "Hyb") \
                and "sample_depth" in p.inputs:
            depth_qc_calls(deletions, depth_qc_reason(  # v2.2 registration 3.10
                assay, p.inputs["sample_depth"], float(p.params["qc.who_min_median_depth"]),
                float(p.params["qc.who_min_fraction_ge20x"])))
        ntm = ntm_allele_rule(p.params, p.inputs)  # v2.2 registration 3.11
        if assay == "Amp":
            self.primer_notes(exe, records, work, genome)
        if "bam" in p.inputs:
            with pysam.AlignmentFile(str(p.inputs["bam"])) as bam:
                sj = Judge(rdb, assay, mode, bam, genome, ntm).judge(records, f13, deletions, lineage)
        else:  # batch mode: read evidence and linkage of the evidence layer in place of the BAM
            from ..batch.evidence import (
                StoredEvidence,
                _fields,
                catalogue_regions,
                check_stored,
                regions_text,
            )
            cat = regions_text(catalogue_regions(p.inputs["rdb_regions/gene_regions.tsv"]))
            check_stored("catalogue_regions", hashlib.sha256(cat.encode()).hexdigest(),
                         p.inputs["evidence_extract"])  # §92 D7: the gene regions of the evidence layer
            stored = StoredEvidence(p.inputs["read_evidence"], p.inputs["linkage"],
                                    int(_fields(p.inputs["evidence_extract"])["linkage_max_distance"]))
            sj = Judge(rdb, assay, mode, stored, genome, ntm).judge(records, f13, deletions, lineage)
        sample = exe.sample
        vrows = variant_rows(sample, sj, rdb)
        drows = drug_call_rows(sample, sj)
        for name, rows in (("variants.tsv", vrows), ("drug_calls.tsv", drows)):
            check_list_cells(name, _columns_for(name, assay), rows)
        exe.write_output("variants", render_table(_columns_for("variants.tsv", assay), vrows))
        exe.write_output("drug_calls", render_table(_columns_for("drug_calls.tsv", assay), drows))
        exe.write_output("sample_calls", fields_text(summary_fields(sj, vrows)))
        from ..variants.normvcf import normalized_vcf
        exe.write_output("normalized_vcf", normalized_vcf(p.inputs["variants"]))
        shutil.rmtree(work)


    @staticmethod
    def breakpoint_rule(exe: StageExecution, rdb: Rdb, genome: Genome, deletions: list,
                        f13_rows: list[dict[str, str]], deleted: set[str], lineage: ln.LineageCall) -> None:
        """v2.2 registration 3.2 (breakpoint_calls): the breakpoints of the definite partial deletions of WHO
        LoF genes from the BAM (run, interpret) or the stored breakpoint reads (batch mode), and R12. Nothing
        is done with large_deletion.breakpoint_rule off and no lineage-associated list (v2.1)."""
        from ..judge import breakpoints as bpm
        p = exe.plan
        on = bool(p.params["large_deletion.breakpoint_rule"]) and "mobile_elements" in p.inputs
        listed = (largedel.read_lineage_associated(p.inputs["lineage_associated"])
                  if "lineage_associated" in p.inputs else None)
        if not on and listed is None:
            return
        found: dict[str, list] | None = None
        if on:
            window = int(p.params["large_deletion.breakpoint_window"])
            regions = {d.gene: d.regions for d in deletions if d.definite_partial}
            found = {}
            if regions:
                every = [r for regs in regions.values() for r in regs]
                if "bam" in p.inputs:
                    with pysam.AlignmentFile(str(p.inputs["bam"])) as bam:
                        reads = bpm.collect(bam, every, window)
                else:
                    from ..batch.evidence import stored_breakpoint_reads
                    reads = stored_breakpoint_reads(p.inputs["breakpoint_reads"],
                                                    p.inputs["evidence_extract"], window)
                mobile = bpm.MobileElements.from_gff(p.inputs["mobile_elements"], genome)
                n = int(p.params["large_deletion.breakpoint_min_reads"])
                found = {g: [bpm.resolve(reads, r, window, n, genome, mobile) for r in regs]
                         for g, regs in regions.items()}
        breakpoint_calls(deletions, f13_rows, deleted, largedel.gene_spans(rdb, p.params["assay"]), found,
                         str(p.params["large_deletion.breakpoint_scope"]),
                         lambda gene, drug, j: catalogue_exact_call(rdb, genome, gene, drug, j), listed,
                         int(p.params["large_deletion.lineage_associated_window"]),
                         sample_condition(p.params["assay"], lineage, p.inputs.get("sample_depth")))

    @staticmethod
    def option_d(exe: StageExecution, rdb: Rdb, records: list[Record]) -> list[Record]:
        """F13 option D (§85): keep a recall record only as a WHO Group 1-2 R (judge.option_d)."""
        from . import assessability as asm
        p = exe.plan
        od = odm.OptionD(p.params["f13_option_d.r_min_dp"], p.params["f13_option_d.r_min_alt_fragments"],
                         p.params["f13_option_d.r_min_vaf"], p.params["f13_option_d.absence_min_dp"])
        depth = asm.read_depth_table(p.inputs["position_depth"])
        keep, rows = [], []
        for r in records:
            if r.row.get("source", "v1") != "recall":
                keep.append(r)
                continue
            hits, excl = lookup(rdb, r, "whov3", equivalence(rdb, Genome(p.inputs["reference"])))
            g12 = sorted({h.drug for h in hits if h.call == "R" and h.grade in ("1", "2")}
                         ) if excl is None else []
            dp, dsrc = odm.record_depth(r.pos, r.ref, r.alt, depth, r.depth)
            ok, decision, note = odm.decide(od, g12, dp, r.vaf, r.alt_fragments,
                                            int(p.params["low_depth_note_at_or_below"]))
            if ok:
                if note != "-":
                    r.extra_notes.append(note)
                keep.append(r)
            names = sorted({s.name for s in r.selected if s.name}) or ["-"]
            rows.append({"pos": str(r.pos), "ref": r.ref, "alt": r.alt, "names": "|".join(names),
                         "group12_r": ",".join(g12) or "-", "depth": str(dp), "depth_source": dsrc,
                         "vaf": f"{r.vaf:.4f}", "alt_fragments": str(r.alt_fragments), "decision": decision,
                         "note": note})
        exe.write_output("option_d", "\t".join(odm.DECISION_COLUMNS) + "\n" + "".join(
            "\t".join(x[c] for c in odm.DECISION_COLUMNS) + "\n" for x in rows))
        return keep

    @staticmethod
    def primer_notes(exe: StageExecution, records: list[Record], work: Path, genome: Genome) -> None:
        """Amp: note on variants at primer-overlap positions with the primer-trimmed VAF (§84). Non-SNV
        changes: read classification on the clipped BAM without the NM requirement (ampliconclip drops
        NM/MD of clipped reads)."""
        p = exe.plan
        classes = ampmod.PositionClasses(p.inputs["amp_primers"], p.inputs["amp_inserts"])
        targets = [r for r in records if classes.overlaps_primer(r.pos, r.ref, r.alt)]
        if not targets:
            return
        from . import assessability as asm
        clipped, sorted_bam = work / "clipped.bam", work / "clipped.sorted.bam"
        exe.run_tool(asm.ampliconclip_argv(p.inputs["amp_primers"], p.inputs["bam"], clipped),
                     log_name="ampliconclip")
        exe.run_tool(asm.sort_argv(clipped, sorted_bam), log_name="sort")
        exe.run_tool(asm.index_argv(sorted_bam), log_name="index")
        snvs = sorted({r.pos for r in targets if len(r.ref) == 1 == len(r.alt)})
        ad = {}
        if snvs:
            (work / "snv_sites.tsv").write_text("".join(f"NC_000962.3\t{q}\t{q}\n" for q in snvs))
            n = str(p.params["low_depth.mpileup_max_depth"])
            exe.run_tool(["bcftools", "mpileup", "-B", "-d", n, "-L", n, "-a", "AD", "-f",
                          p.inputs["reference"], "-R", work / "snv_sites.tsv", "-O", "v", sorted_bam],
                         log_name="primer_trimmed_ad", stdout_path=work / "snv_ad.vcf")
            ad = ampmod.snv_ad((work / "snv_ad.vcf").read_text(encoding="utf-8"))
        with pysam.AlignmentFile(str(sorted_bam)) as cb:
            for r in targets:
                if len(r.ref) == 1 == len(r.alt):
                    a = ad.get(r.pos, {})
                    dp = sum(a.values())
                    vaf = a.get(r.alt, 0) / dp if dp else None
                else:
                    reads = collect(cb, r.pos, r.ref, r.alt, genome, require_nm=False)
                    alt = sum(1 for x in reads if x[1] == "alt")
                    dp = len(reads)
                    vaf = alt / dp if dp else None
                r.extra_notes.append(ampmod.note_text(vaf, dp))


class JudgementTablesStage(Stage):
    name = "judgement_tables"
    version = "1"
    scope = "batch"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        from .coinfection_stages import tier_input
        from .stages import _species_rel
        inputs: dict[str, Path] = {}
        for sid in ctx.sheet.sample_ids:
            inputs[f"{sid}.species_call"] = ctx.path(_species_rel(sid))
            inputs.update({f"{sid}.{k}": v for k, v in tier_input(ctx, sid).items()})  # v2.1 H1 (PI 11-30)
            if _gate(ctx, sid) is None:
                inputs[f"{sid}.variants"] = ctx.path(judgement_rel(sid, "variants"))
                inputs[f"{sid}.drug_calls"] = ctx.path(judgement_rel(sid, "drug_calls"))
        b = ctx.extra["batch"]
        return StagePlan(inputs=inputs, params={"assay": ctx.assay, MODE_KEY: ctx.config.value(MODE_KEY)},
                         tools={}, outputs={"variants": f"{b}.variants.tsv",
                                            "drug_calls": f"{b}.drug_calls.tsv"})

    def execute(self, exe: StageExecution) -> None:
        assay = exe.plan.params["assay"]
        for kind, file in (("variants", "variants.tsv"), ("drug_calls", "drug_calls.tsv")):
            header = "\t".join(_columns_for(file, assay))
            lines = [header]
            for sid in sorted(exe.ctx.sheet.sample_ids):
                key = f"{sid}.{kind}"
                if key not in exe.plan.inputs:
                    continue
                body = exe.plan.inputs[key].read_text(encoding="utf-8").splitlines()
                if not body or body[0] != header:
                    raise InputError(f"unexpected header in {exe.plan.inputs[key]}")
                lines.extend(body[1:])
            exe.write_output(kind, "\n".join(lines) + "\n")

