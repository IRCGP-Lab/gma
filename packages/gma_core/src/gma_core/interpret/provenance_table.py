"""Per-sample provenance table <batch>.provenance.tsv (§92 draft output rule 5; output map r6.9).

bam_header        (sample) samtools versions of the BAM @PG lines (PN samtools, VN; 'no BAM' without one;
                  run: the pinned samtools version, the BAM carries one v2 @PG line)
                  and the upstream sheet values of the sample (batch mode, §92 D4; '-' without a sheet) ->
                  provenance/inputs/<s>.bam_header.tsv. In the batch mode an evidence stage (the archive
                  carries it), so the interpretation layer needs neither the BAM nor the upstream sheet.
provenance_table  (batch) one row per sample (PROVENANCE_COLUMNS): upstream (the run's input: 'v1
                  output folder' for interpret and the batch mode, 'GMA v2' for run), the upstream sheet
                  values of the batch mode (server, samtools version, how the value was determined; '-'
                  without a sheet), the BAM @PG samtools version and its comparison with the sheet value
                  (match / mismatch / unreadable / not compared; neither value is overwritten, §92 draft
                  D9), the MTBC gate of the species stage (MTBC fraction = sum of the Bracken species
                  fractions of the pinned MTBC taxid list, cut-off species.mtbc_gate_min_fraction, source:
                  v1 Bracken or v2 Kraken2/Bracken; §94), the engine commits of the evidence and
                  interpretation layers, gma_rdb / gma_ldb versions, interpretation mode, low_depth.rule,
                  non-default parameters (yes / no) and the exclusion list version (batch mode).
                  v2.1 rule settings (RULE_SETTINGS); v2.2 (output map r6.15): the settings of the
                  registration items (RULE_SETTINGS_V22) and per sample the run_qc run, LoB and genotype
                  results and the source of the filtered reads; batch-interpret's comparison of the
                  evidence stage settings with its own (Evidence_settings_check, GPDB 049-1).
                  v2.0.1: an engine commit carries '-dirty' (as --version and the log) when the engine work
                  tree was not clean: the interpretation engine by `git status` (tracked changes allowed for
                  tests, or untracked files); the evidence engine of the batch mode by the tracked changes in
                  EVIDENCE.json (the archive does not record untracked files, §92 D10).
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pysam

from ..config import MODE_KEY, MODE_LABELS
from ..outputs import render_table
from ..runner import RunContext, Stage, StageExecution, StagePlan, present
from . import v1files

PROVENANCE_COLUMNS = [
    "Sample", "Upstream", "Upstream_server", "Upstream_samtools_version", "Upstream_value_source",
    "BAM_PG_samtools_version", "BAM_PG_check", "MTBC_fraction", "MTBC_gate_cutoff", "MTBC_gate_source",
    "Evidence_engine_commit", "Interpretation_engine_commit",
    "gma_rdb_version", "gma_ldb_version", "Interpretation_mode", "Low_depth_rule", "Non_default_parameters",
    "Exclusion_list_version",
]
# v2.1 (GPDB 045-2, 045-3; output column spec v2.5 section 7): the 3b rule settings of the run (the same for
# every row; resolved_config.json keeps every key) and the evidence engine check of the batch mode
RULE_SETTINGS = [  # column, config key
    ("MTBC_gate_min_reads", "species.mtbc_gate_min_reads"),
    ("Coinfection_rule", "species.coinfection_rule"),
    ("Coinfection_trace_min_reads", "species.coinfection_trace_min_reads"),
    ("Coinfection_mixed_min_reads", "species.coinfection_mixed_min_reads"),
    ("Not_in_database_rule", "species.not_in_database_rule"),
    ("Kraken_report_gate", "species.kraken_report_gate"),
    ("Coinfection_MTBC_only_reads", "coinfection.mtbc_only_reads"),  # H1 option 2 (r6.14-5)
    ("Coinfection_competitive_min_NTM_fraction", "coinfection.competitive_min_ntm_fraction"),
    # H1 tier from the competitive alignment (PI 11-30, r6.14-6)
    ("Coinfection_tier_basis", "species.coinfection_tier_basis"),
    ("Coinfection_entry_min_fraction", "species.coinfection_entry_min_fraction"),
    ("Coinfection_trace_min_ratio", "coinfection.trace_min_ratio"),
    ("Coinfection_mixed_min_ratio", "coinfection.mixed_min_ratio"),
    ("Coinfection_tier_min_loci", "coinfection.tier_min_loci"),
]
PROVENANCE_COLUMNS_V21 = [*(c for c, _ in RULE_SETTINGS), "Evidence_engine_check"]
# v2.2 (output map r6.15 R6.15-1): the settings of the registration items (the same for every row);
# Lineage_associated_deletions is '<design file name> <first 12 of its SHA-256>' or '-'
RULE_SETTINGS_V22 = [  # column, config key
    ("Breakpoint_rule", "large_deletion.breakpoint_rule"),  # 3.2
    ("Breakpoint_scope", "large_deletion.breakpoint_scope"),
    ("Breakpoint_window", "large_deletion.breakpoint_window"),
    ("Breakpoint_min_reads", "large_deletion.breakpoint_min_reads"),
    ("Lineage_associated_deletions", "large_deletion.lineage_associated_deletions"),
    ("Deletion_depth_QC_rule", "large_deletion.depth_qc_rule"),  # 3.10
    ("NTM_allele_rule", "coinfection.ntm_allele_rule"),  # 3.11
    ("NTM_allele_min_fraction", "coinfection.ntm_allele_min_fraction"),
    ("Run_LoB_rule", "run_qc.lob_enabled"),  # 3.1
    ("Run_LoB_factor", "run_qc.lob_factor"),
    ("Run_genotype_check", "run_qc.genotype_check"),
    ("Junction_artefact_action", "amp.junction_artefact_action"),  # 3.5
    ("Filtered_fastq_fallback", "upstream.filtered_fastq_fallback"),  # 3.6
]
# v2.2 (R6.15-2): per sample. Run_*: the run_qc stage (3.1; '-' when it does not apply).
# Filtered_fastq_source: the source of the filtered reads (3.6: v1 | refilter | bam; '-' for run with FASTQ
# input, which has its own reads)
SAMPLE_COLUMNS_V22 = ["Run_id", "Run_LoB", "Run_genotype_match", "Filtered_fastq_source"]
PROVENANCE_COLUMNS_V22 = [*(c for c, _ in RULE_SETTINGS_V22), *SAMPLE_COLUMNS_V22]
# v2.2 (GPDB 049-1, r6.15 R6.15-15): batch-interpret's comparison of the evidence stage settings with its own
# ('same settings (<n> compared)', 'settings differ, accepted (development): ...'; '-' in the other modes)
PROVENANCE_COLUMNS_V22 += ["Evidence_settings_check"]
PROVENANCE_COLUMNS = [*PROVENANCE_COLUMNS, *PROVENANCE_COLUMNS_V21, *PROVENANCE_COLUMNS_V22]
UPSTREAM_V1 = "v1 output folder"
UPSTREAM_V2 = "GMA v2"
UNREADABLE = "unreadable"
GATE_SOURCE_V1 = "v1 Bracken"  # <v1_output_dir>/8_Kraken2/<s>.S.braken (interpret, batch, run --from-bam)
GATE_SOURCE_V2 = "v2 Kraken2/Bracken"  # run: the run's own Kraken2 and Bracken
GATE_SOURCE_NONE = "none (no Bracken output)"  # Bracken output missing: gate not evaluated
GATE_SOURCE_KREPORT = "Kraken2 report (no Bracken output)"  # v2.1 E3 (species.kraken_report_gate)
# float keys written like the species call file (14473, 24.24)
READ_MINIMUMS = ("species.mtbc_gate_min_reads",)


def _setting(value, key: str = "") -> str:
    if isinstance(value, bool):
        return "on" if value else "off"
    if key in READ_MINIMUMS:
        from .species import number_text
        return number_text(value)
    return str(value)


def dirty_commit(commit: str | None, dirty: bool) -> str:
    """Engine commit for the provenance table: '-' when unknown, '<commit>-dirty' when the work tree was not
    clean (v2.0.1; as --version and the log)."""
    if not commit:
        return "-"
    return f"{commit}-dirty" if dirty else commit


def bam_header_rel(sample: str) -> str:
    return f"provenance/inputs/{sample}.bam_header.tsv"


def samtools_pg_versions(header: dict) -> list[str]:
    """Sorted distinct VN of the @PG lines whose PN (or ID) is samtools."""
    out = set()
    for pg in header.get("PG", []):
        name = str(pg.get("PN") or pg.get("ID") or "")
        if name.split(".")[0] == "samtools" and pg.get("VN"):
            out.add(str(pg["VN"]))
    return sorted(out)


def pg_check(sheet_value: str, bam_value: str) -> str:
    if sheet_value in ("", "-"):
        return "not compared"
    if bam_value in (UNREADABLE, "no BAM", "-"):
        return UNREADABLE
    return "match" if bam_value == sheet_value else "mismatch"


UPSTREAM_FIELDS = ("upstream_server", "upstream_samtools_version", "upstream_source")


class BamHeaderStage(Stage):
    name = "bam_header"
    version = "2"  # 2: upstream sheet values (§92 D4)
    scope = "sample"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        bam, _ = v1files.V1Layout.from_row(ctx.row(sample)).aligned_bam()
        up = (ctx.extra.get("upstream_sheet") or {}).get(sample, {})
        params = {k: up.get(k, "-") for k in UPSTREAM_FIELDS}
        if ctx.extra.get("upstream_run") and not ctx.extra.get("upstream_from_bam"):
            params["v2_samtools"] = ctx.extra["tool_pins"]["samtools"]  # run: the BAM carries the v2 @PG
        return StagePlan(inputs={"bam": bam} if present(ctx, bam) else {},
                         params=params, tools={},
                         outputs={"bam_header": bam_header_rel(sample)})

    def execute(self, exe: StageExecution) -> None:
        if "bam" not in exe.plan.inputs:
            value = "no BAM"
        elif "v2_samtools" in exe.plan.params:  # run: made by this engine (one v2 @PG line, D2)
            value = str(exe.plan.params["v2_samtools"])
        else:
            try:
                with pysam.AlignmentFile(str(exe.plan.inputs["bam"]), check_sq=False) as f:
                    versions = samtools_pg_versions(f.header.to_dict())
                value = "/".join(versions) if versions else UNREADABLE
            except (OSError, ValueError):
                value = UNREADABLE
        fields = {"sample_id": exe.sample, "samtools_pg_version": value,
                  **{k: exe.plan.params[k] for k in UPSTREAM_FIELDS}}
        exe.write_output("bam_header", "field\tvalue\n" + "".join(f"{k}\t{v}\n" for k, v in fields.items()))


def _fields(path: Path) -> dict[str, str]:
    with path.open(encoding="utf-8", newline="") as h:
        return {r["field"]: r["value"] for r in csv.DictReader(h, delimiter="\t", quoting=csv.QUOTE_NONE)}


def _gate_fields(path: Path | None, source: str) -> dict[str, str]:
    """MTBC_fraction, MTBC_gate_cutoff, MTBC_gate_source from the species stage record (§94)."""
    from .species import BRACKEN_MISSING, GATE_NOT_EVALUATED, SpeciesCall

    keys = ("MTBC_fraction", "MTBC_gate_cutoff", "MTBC_gate_source")
    if path is None:
        return dict.fromkeys(keys, "-")
    call = SpeciesCall.from_tsv(path)
    if call.bracken_status == BRACKEN_MISSING and call.mtbc_gate == GATE_NOT_EVALUATED:
        return dict(zip(keys, ("-", call.mtbc_cutoff, GATE_SOURCE_NONE), strict=True))
    if call.bracken_status == BRACKEN_MISSING:
        return dict(zip(keys, (call.mtbc_fraction, call.mtbc_cutoff, GATE_SOURCE_KREPORT), strict=True))
    return dict(zip(keys, (call.mtbc_fraction, call.mtbc_cutoff, source), strict=True))


def _sample_v22(inputs: dict[str, Path], sid: str, filtered_default: str) -> dict[str, str]:
    """Run_id, Run_LoB, Run_genotype_match (run_qc stage fields) and Filtered_fastq_source (R6.15-2)."""
    rq = inputs.get(f"{sid}.run_qc")
    f = _fields(rq) if rq is not None else {}
    ff = inputs.get(f"{sid}.filtered_fastq_source")
    return {"Run_id": f.get("run_id", "-"), "Run_LoB": f.get("lob_result", "-"),
            "Run_genotype_match": f.get("genotype_result", "-"),
            "Filtered_fastq_source": _fields(ff).get("source", "-") if ff is not None else filtered_default}


class ProvenanceTableStage(Stage):
    name = "provenance_table"
    version = "8"  # 2: MTBC fraction, gate cut-off and gate source (§94); 3: scheduling settings not counted;
    # 4: v2.1 E3 gate source "Kraken2 report (no Bracken output)"; 5: v2.1 rule settings, evidence check
    # 6: H1 tier settings (PI 11-30); 7: v2.2 settings and per-sample run / filtered reads (r6.15 R6.15-1, 2)
    # 8: Evidence_settings_check (GPDB 049-1, R6.15-15)
    scope = "batch"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        from . import filtered_fastq, run_qc
        from .stages import _species_rel, resolve_primer_bed

        inputs: dict[str, Path] = {}
        lineage = str(ctx.config.value("large_deletion.lineage_associated_deletions") or "")
        if lineage:
            inputs["lineage_associated"] = resolve_primer_bed(lineage)
        run_qc_on = run_qc.active(ctx)
        for sid in ctx.sheet.sample_ids:
            if run_qc_on:
                inputs[f"{sid}.run_qc"] = ctx.path(run_qc.rel(sid))
            fp = ctx.path(filtered_fastq.rel(sid, "source"))
            if fp.is_file():
                inputs[f"{sid}.filtered_fastq_source"] = fp
            hp = ctx.path(bam_header_rel(sid))
            if hp.is_file():
                inputs[f"{sid}.bam_header"] = hp
            sp = ctx.path(_species_rel(sid))
            if sp.is_file():
                inputs[f"{sid}.species_call"] = sp
            if ctx.extra.get("evidence_mode"):
                from ..batch.evidence import ev_rel
                ej = ctx.path(ev_rel(sid, "EVIDENCE", "json"))
                if ej.is_file():
                    inputs[f"{sid}.evidence_json"] = ej
        excl = ctx.config.resources.get("exclusion_list") or {}
        bundles = ctx.extra["bundles"]
        params = {
            "upstream": ctx.extra.get("upstream", UPSTREAM_V1),
            "engine_commit": dirty_commit(ctx.extra.get("engine_commit"),
                                          bool(ctx.extra.get("engine_dirty"))),
            "gma_rdb_version": bundles["gma_rdb"].pin.version,
            "gma_ldb_version": bundles["gma_ldb"].pin.version,
            "mode": MODE_LABELS[ctx.config.value(MODE_KEY)],
            "low_depth_rule": ctx.config.value("low_depth.rule"),
            "non_default": "yes" if ctx.config.non_default_results() else "no",
            "exclusion_list_version": str(excl.get("manifest_sha256") or excl.get("version") or "-"),
            "evidence_mode": bool(ctx.extra.get("evidence_mode")),
            "gate_source": GATE_SOURCE_V2 if ctx.extra.get("upstream_run") and not ctx.extra.get(
                "upstream_from_bam") else GATE_SOURCE_V1,
            "rules": {c: _setting(ctx.config.value(k), k) for c, k in RULE_SETTINGS},
            "rules_v22": {c: _setting(ctx.config.value(k), k) for c, k in RULE_SETTINGS_V22
                          if c != "Lineage_associated_deletions"},
            "filtered_default": "-" if ctx.extra.get("upstream_run") and not ctx.extra.get(
                "upstream_from_bam") else "v1",
            "evidence_engine_check": dict(ctx.extra.get("evidence_engine_check") or {}),
            "evidence_settings_check": dict(ctx.extra.get("evidence_settings_check") or {}),
        }
        return StagePlan(inputs=inputs, params=params, tools={},
                         outputs={"table": f"{ctx.extra['batch']}.provenance.tsv"})

    def execute(self, exe: StageExecution) -> None:
        import hashlib

        p = exe.plan.params
        lineage = exe.plan.inputs.get("lineage_associated")
        lineage_text = (f"{lineage.name} {hashlib.sha256(lineage.read_bytes()).hexdigest()[:12]}"
                        if lineage is not None else "-")
        rows = []
        for sid in sorted(exe.ctx.sheet.sample_ids):
            hp = exe.plan.inputs.get(f"{sid}.bam_header")
            up = _fields(hp) if hp else {}
            bam_value = up.get("samtools_pg_version", "no BAM")
            sheet_value = up.get("upstream_samtools_version", "-")
            ev_commit = p["engine_commit"]
            if p["evidence_mode"]:
                ej = exe.plan.inputs.get(f"{sid}.evidence_json")
                eng = json.loads(ej.read_text(encoding="utf-8")).get("engine", {}) if ej else {}
                ev_commit = dirty_commit(eng.get("git_commit"), bool(eng.get("git_tracked_changes")))
            gate = _gate_fields(exe.plan.inputs.get(f"{sid}.species_call"), p["gate_source"])
            rows.append({
                "Sample": sid, "Upstream": p["upstream"],
                "Upstream_server": up.get("upstream_server", "-"),
                "Upstream_samtools_version": sheet_value,
                "Upstream_value_source": up.get("upstream_source", "-"),
                "BAM_PG_samtools_version": bam_value, "BAM_PG_check": pg_check(sheet_value, bam_value),
                **gate,
                "Evidence_engine_commit": ev_commit, "Interpretation_engine_commit": p["engine_commit"],
                "gma_rdb_version": p["gma_rdb_version"], "gma_ldb_version": p["gma_ldb_version"],
                "Interpretation_mode": p["mode"], "Low_depth_rule": p["low_depth_rule"],
                "Non_default_parameters": p["non_default"],
                "Exclusion_list_version": p["exclusion_list_version"],
                **p["rules"],
                "Evidence_engine_check": p["evidence_engine_check"].get(sid, "-"),
                **p["rules_v22"], "Lineage_associated_deletions": lineage_text,
                **_sample_v22(exe.plan.inputs, sid, p["filtered_default"]),
                "Evidence_settings_check": p["evidence_settings_check"].get(sid, "-"),
            })
        exe.write_output("table", render_table(PROVENANCE_COLUMNS, rows))
