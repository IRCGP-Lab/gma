"""Stages of the interpret path (F10: every sample in the summary table)."""

from __future__ import annotations

import re
import shutil
from collections import Counter
from pathlib import Path

from .. import NOT_REPORTED
from ..config import MODE_KEY, MODE_LABELS
from ..errors import InputError
from ..outputs import SUMMARY_FILE, columns_for, join_list, write_table
from ..resources.taxonomy import parse_taxid_list
from ..runner import RunContext, Stage, StageExecution, StagePlan
from . import assessability as asm
from . import v1files
from .judge_stages import read_fields
from .read_stats import FIELDS as READ_STATS_FIELDS
from .read_stats import READ_STATS_COLUMNS, stats_rel
from .species import (
    BRACKEN_MISSING,
    GATE_NOT_DETECTED,
    GATE_NOT_EVALUATED,
    H1_CANDIDATE,
    TIER_BRACKEN,
    CoinfectionRule,
    SpeciesCall,
    call_species,
    h1_note,
    is_mixed,
    note_bracken_failure,
    note_mixed,
    note_not_detected,
    ntm_fraction_text,
    read_kv,
    runs_resistance_analysis,
)

NA = "N/A"
NOT_DETERMINED = "Not determined"
QC_FAILED = "Not assessable (sample QC failed)"

FASTQC_COLUMNS = ["Total_reads_raw", "Q30_reads_rate_raw", "Total_reads_filtered",
                  "Q30_reads_rate_filtered"]
MAPPING_COLUMNS = ["Coverage_depth", "1X_coverage_rate", "50X_coverage_rate", "100X_coverage_rate",
                   "Mapped_reads", "Mapped_rate", "Mapping_quality", "Read_length", "Insert_size",
                   "Base_quality"]
PANEL_COLUMNS = ["On_Target_Rate", "SpikeIn_1_Depth", "SpikeIn_2_Depth", "SpikeIn_3_Depth"]
MIXED_KEYS = ["Mixed_flag", "Mixed_threshold", "Mixed_threshold_status", "Mixed_note"]
QC_KEYS = ["sample_id", "mtbc_gate", *FASTQC_COLUMNS, *MAPPING_COLUMNS, *PANEL_COLUMNS, "QC_Status",
           *MIXED_KEYS, *READ_STATS_COLUMNS]  # v2.2 item 24: the seven read and base values (read_stats)

# Columns that the interpret path fills (other columns carry N/A and are listed in run_manifest.json
# unimplemented_columns; §96 C: no development value in the release candidate).
# Sample-level depth QC (§85): WGS WHO criteria; Hyb / Amp target metrics (reference only)
DEPTH_QC_COLUMNS = {"WGS": ["WHO_depth_QC", "Genome_median_depth", "Genome_20X_rate"],
                    "Hyb": ["Target_median_depth", "Target_20X_rate"],
                    "Amp": ["Target_median_depth", "Target_20X_rate", "Amplicon_pass_rate"]}  # v2.1 E2
DEPTH_QC_SOURCE = {"WHO_depth_QC": "who_depth_qc", "Genome_median_depth": "median_depth",
                   "Genome_20X_rate": "ge20x_rate", "Target_median_depth": "median_depth",
                   "Target_20X_rate": "ge20x_rate", "Amplicon_pass_rate": "amplicon_pass_rate"}
LINEAGE_COLUMNS = ["Main_lineage", "Sub_lineage", "Lineage_score", "Lineage_second",
                   "Lineage_score_gap", "Lineage_main_score_gap", "Lineage_markers_used"]
JUDGEMENT_COLUMNS = ["DR_Type", "RAV_count", "Other_variant_count", "Large_deletion"]
# Species identification with gma_sdb (§87-§89, §91; output map r6.7); N/A when the module is off or no
# gma_sdb is pinned (run_manifest.json not_applicable_columns)
SPECIES_COLUMNS = ["Species_call", "Species_category", "Species_group", "Species_evidence", "Species_ANI",
                   "Species_second", "Species_note", "Species_erm41_state",
                   # v2.1 (output column spec v2.5 #13-#16): hierarchical species report, not-in-database rule
                   "Species_level", "Species_level_score", "Species_candidates", "Species_confidence"]
IMPLEMENTED = {"Sample", "Species", "Species_Reads", "Species_Fraction", "Interpretation_mode",
               *FASTQC_COLUMNS, *MAPPING_COLUMNS, *PANEL_COLUMNS, "QC_Status", "Note",
               *LINEAGE_COLUMNS, *JUDGEMENT_COLUMNS, *DEPTH_QC_SOURCE, *SPECIES_COLUMNS, "Spoligotype",
               "Mixed_infection_status", *READ_STATS_COLUMNS}  # v2.2 item 24 (spec v2.6 8; PI 12-03 night)


def unimplemented_columns(assay: str) -> list[str]:
    """Columns not implemented in this release (N/A). None since v2.2 (item 24: the seven read and base
    QC columns)."""
    out = []
    for col in columns_for(SUMMARY_FILE, assay):
        if col in IMPLEMENTED or col.endswith(("_Mutation", "_gDST")):
            continue
        if assay == "Amp" and col in ("Spoligotype", "Duplicated_reads", "Duplication_rate"):
            continue  # N/A for Amp (DECISIONS §76; output map r5)
        out.append(col)
    return out


def _species_rel(sample: str) -> str:
    return f"8_Kraken2/{sample}.species_call.tsv"


def _qc_rel(sample: str) -> str:
    return f"5_QC/{sample}.qc_summary.tsv"


class V1InputsStage(Stage):
    """Locate, validate and record the v1 files that interpretation reads."""

    name = "v1_inputs"
    version = "1"
    scope = "sample"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        layout = v1files.V1Layout.from_row(ctx.row(sample))
        return StagePlan(
            inputs=layout.required_inputs(), params={}, tools={},
            outputs={"inventory": f"provenance/inputs/{sample}.v1_inputs.tsv"},
        )

    def execute(self, exe: StageExecution) -> None:
        for name, path in sorted(exe.plan.inputs.items()):
            v1files.validate_input(name, path)
        lines = ["name\tpath\tsha256\tsize"]
        for name, rec in sorted(exe.input_records.items()):
            lines.append(f"{name}\t{rec['path']}\t{rec['sha256']}\t{rec['size']}")
        exe.write_output("inventory", "\n".join(lines) + "\n")


FAMILY_TAXID = 1762  # Mycobacteriaceae (species.wgs.FAMILY_TAXID)


def ntm_fraction_rel(sample: str) -> str:
    return f"8_Kraken2/{sample}.ntm_fraction.tsv"


def family_list(database: str) -> Path | None:
    """The pinned Mycobacteriaceae taxid list of a first-round Kraken2 database (v2.2 registration 3.11), or
    None when the database has none (test fixtures)."""
    from ..resources import design_file, load_pins
    name = f"mycobacteriaceae_{database}"
    return design_file(name) if name in load_pins().design else None


def _sha256_file(path: Path) -> str:
    import hashlib
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


class SpeciesStage(Stage):
    """Species from the first Bracken run and the MTBC gate (F10, §56, §79).

    The gate counts the pinned MTBC taxid list of the assay's Kraken2 database
    (a stage input, so its SHA-256 is part of the stage key).
    """

    name = "species"
    version = "10"  # 4: run: Bracken file relative; 5: v2.1 E1 MTBC reads; 6: H1 coinfection; 7: E3 gate;
    # 8: E1 fractional minimum (PI 11-30 values), H1 competitive candidate (PI 11-30); 9: v2.2 registration
    # 3.11 NTM fraction (8_Kraken2/<s>.ntm_fraction.tsv; species_call.tsv unchanged); 10: the NTM fraction as
    # exact 1e-5 units, field ntm_fraction_units (GPDB 054-1, PI 12-03 night decision 26 B)
    scope = "sample"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        layout = v1files.V1Layout.from_row(ctx.row(sample))
        input_name, path = layout.species_input()
        inputs = {input_name: path, "mtbc_taxids": ctx.extra["mtbc_taxids"].path}
        family = family_list(str(ctx.config.value("species.kraken2_db")))
        if family is not None:  # v2.2 registration 3.11: the Mycobacteriaceae list of the database
            inputs["family_taxids"] = family
        return StagePlan(
            inputs=inputs,
            params=ctx.config.subset(["species.kraken2_db", "species.mtbc_root_taxid",
                                      "species.mtbc_gate_min_fraction", "species.mtbc_gate_min_reads",
                                      "species.coinfection_rule", "species.coinfection_trace_min_reads",
                                      "species.coinfection_mixed_min_reads", "species.kraken_report_gate",
                                      "species.coinfection_tier_basis",
                                      "species.coinfection_entry_min_fraction"]),
            tools={},
            outputs={"species_call": _species_rel(sample), "ntm_fraction": ntm_fraction_rel(sample)},
        )

    def execute(self, exe: StageExecution) -> None:
        p = exe.plan
        (input_name, path), = ((k, v) for k, v in p.inputs.items()
                               if k not in ("mtbc_taxids", "family_taxids"))
        taxids, _ = parse_taxid_list(p.inputs["mtbc_taxids"], p.params["species.mtbc_root_taxid"])
        try:  # run: the Bracken file of this run folder, relative (no output-root path in the output)
            shown = Path(path).relative_to(exe.ctx.outdir).as_posix()
        except ValueError:  # interpret, batch mode: the v1 file (absolute, as before)
            shown = None
        rule = CoinfectionRule(str(p.params.get("species.coinfection_tier_basis", TIER_BRACKEN)),
                               int(p.params["species.coinfection_trace_min_reads"]),
                               int(p.params["species.coinfection_mixed_min_reads"]),
                               float(p.params.get("species.coinfection_entry_min_fraction", 0.0)))
        call = call_species(exe.sample, input_name, path, taxids,
                            p.params["species.mtbc_gate_min_fraction"], source_path=shown,
                            min_reads=float(p.params["species.mtbc_gate_min_reads"]),
                            coinfection=rule if p.params["species.coinfection_rule"] else None,
                            kreport_root=str(p.params["species.mtbc_root_taxid"])
                            if p.params["species.kraken_report_gate"] else None)
        exe.write_output("species_call", call.to_tsv())
        family = None
        if "family_taxids" in p.inputs:
            family, _ = parse_taxid_list(p.inputs["family_taxids"], FAMILY_TAXID)
        exe.write_output("ntm_fraction", ntm_fraction_text(
            exe.sample, input_name, path, family, taxids, shown or str(path),
            _sha256_file(p.inputs["family_taxids"]) if family is not None else "",
            _sha256_file(p.inputs["mtbc_taxids"])))


class QcStage(Stage):
    """v1 QC values and QC_Status (criteria stay v1 until validated, §75); the seven read and base values of
    read_stats (v2.2 item 24; values only, QC_Status does not read them)."""

    name = "qc"
    version = "3"  # 3: v2.2 item 24, the read_stats values (Classified_rate, Total_bases_*, Q30_bases_rate_*,
    # Duplicated_reads, Duplication_rate) in 5_QC/<s>.qc_summary.tsv
    scope = "sample"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        from .coinfection_stages import final_call, tier_input
        assert sample is not None
        layout = v1files.V1Layout.from_row(ctx.row(sample))
        species_path = ctx.path(_species_rel(sample))
        call = final_call(ctx, sample)  # v2.1 H1: a competitive candidate with its tier (PI 11-30)
        raw_r1, raw_r2 = layout.fastqc_raw()
        filt_r1, filt_r2 = layout.fastqc_filtered()
        inputs = {"species_call": species_path, "fastqc_raw_r1": raw_r1, "fastqc_raw_r2": raw_r2,
                  "fastqc_filtered_r1": filt_r1, "fastqc_filtered_r2": filt_r2,
                  "read_stats": ctx.path(stats_rel(sample)), **tier_input(ctx, sample)}
        if runs_resistance_analysis(call.mtbc_gate):
            inputs.update(v1files.mapping_qc_inputs(layout, ctx.assay))
        params = ctx.config.subset(["qc.min_q30_reads_rate_filtered", "qc.min_coverage_depth",
                                    "qc.min_species_fraction", "qc.mixed_min_mtbc_fraction"])
        params["assay"] = ctx.assay
        t = ctx.config.params["qc.mixed_min_mtbc_fraction"]
        params["mixed_threshold_status"] = ("user" if t.is_non_default()
                                            else "provisional" if t.provisional else "final")
        return StagePlan(inputs=inputs, params=params, tools={},
                         outputs={"qc_summary": _qc_rel(sample)})

    def execute(self, exe: StageExecution) -> None:
        from .coinfection_stages import call_from_inputs
        p = exe.plan
        call = call_from_inputs(p.inputs["species_call"], p.inputs.get("coinfection"), p.inputs.get("run_qc"))
        assay = p.params["assay"]
        values = dict.fromkeys(QC_KEYS, NA)
        values["sample_id"] = exe.sample
        values["mtbc_gate"] = call.mtbc_gate
        values["Total_reads_raw"], values["Q30_reads_rate_raw"] = v1files.fastqc_pair_reads(
            p.inputs["fastqc_raw_r1"], p.inputs["fastqc_raw_r2"])
        values["Total_reads_filtered"], values["Q30_reads_rate_filtered"] = v1files.fastqc_pair_reads(
            p.inputs["fastqc_filtered_r1"], p.inputs["fastqc_filtered_r2"])
        if runs_resistance_analysis(call.mtbc_gate):
            values.update(v1files.mapping_qc_values(p.inputs, assay))
            values["QC_Status"] = v1files.judge_qc(
                values["Q30_reads_rate_filtered"], values["Coverage_depth"], call.species_fraction,
                min_q30=p.params["qc.min_q30_reads_rate_filtered"],
                min_depth=p.params["qc.min_coverage_depth"],
                min_fraction=p.params["qc.min_species_fraction"])
        elif call.mtbc_gate == GATE_NOT_EVALUATED:
            values["QC_Status"] = "FAIL"  # species not determined (DECISIONS §81)
        elif call.mtbc_gate != GATE_NOT_DETECTED:
            raise InputError(f"unknown MTBC gate value {call.mtbc_gate}")
        threshold = p.params["qc.mixed_min_mtbc_fraction"]
        mixed = is_mixed(call, threshold)
        values["Mixed_flag"] = "yes" if mixed else ("no" if runs_resistance_analysis(call.mtbc_gate)
                                                    else NA)
        values["Mixed_threshold"] = repr(threshold)
        values["Mixed_threshold_status"] = p.params["mixed_threshold_status"]
        values["Mixed_note"] = note_mixed(call) if mixed else "-"
        if assay == "WGS":
            for col in PANEL_COLUMNS:
                values[col] = NA  # not in the WGS schema; kept for a uniform file
        stats = read_kv(p.inputs["read_stats"], READ_STATS_FIELDS)
        if stats.get("sample_id") != exe.sample:
            raise InputError(f"sample mismatch in {p.inputs['read_stats']}")
        for col in READ_STATS_COLUMNS:
            values[col] = stats[col]
        exe.write_output("qc_summary", "field\tvalue\n"
                         + "".join(f"{k}\t{values[k]}\n" for k in QC_KEYS))


DEPTH_WARNING_NOTE = ("Sample depth below {x}x: minority variants (VAF {h}) and partial deletions may be "
                      "missed")


def depth_warning_note(assay: str, depth_qc: dict[str, str] | None, below: float, vaf: float) -> str | None:
    """v2.1 WGS depth warning (PI 11-30 pm 5; qc.wgs_depth_warning_median, 0 = off): a WGS sample whose WHO
    depth QC passed and whose genome median depth is below the value. Note only."""
    if assay != "WGS" or below <= 0 or not depth_qc or depth_qc.get("who_depth_qc") != "PASS":
        return None
    try:
        median = float(depth_qc["median_depth"])
    except (KeyError, ValueError):
        return None
    if median >= below:
        return None
    x = str(int(below)) if float(below).is_integer() else repr(below)
    return DEPTH_WARNING_NOTE.format(x=x, h=f"{vaf:.2f}")


def summary_row(columns: list[str], assay: str, mode: str, call: SpeciesCall,
                qc: dict[str, str], lineage: dict[str, str] | None = None,
                judged: dict[str, str] | None = None,
                depth_qc: dict[str, str] | None = None,
                species: dict[str, str] | None = None, batch_mode: bool = False,
                spoligotype: str | None = None, amp_min_pass_rate: float = 0.0,
                h1: str | None = None, depth_warning: tuple[float, float] = (0.0, 0.1)) -> dict[str, str]:
    """One summary row. Non-MTBC samples: N/A for MTBC-only and alignment columns (§75, §79). Batch mode:
    N/A in the species columns (the species module is off by design, §91; §92 draft output rule 3)."""
    gate = call.mtbc_gate
    row = dict.fromkeys(columns, NOT_REPORTED)  # unimplemented (v2.1) or not reported: N/A (§96 C)
    row["Sample"] = call.sample_id
    row["Species"] = call.species
    row["Species_Reads"] = call.species_reads
    row["Species_Fraction"] = call.species_fraction
    row["Mixed_infection_status"] = call.coinfection_status  # v2.1 H1 (spec v2.5 #17; '-' when off)
    row["Interpretation_mode"] = MODE_LABELS[mode]
    for col in [*FASTQC_COLUMNS, *MAPPING_COLUMNS, *PANEL_COLUMNS, "QC_Status", *READ_STATS_COLUMNS]:
        if col in row:
            row[col] = qc[col]
    for col in DEPTH_QC_COLUMNS[assay]:
        if col in row:
            row[col] = depth_qc.get(DEPTH_QC_SOURCE[col], NA) if depth_qc else NA
    if species is not None:
        for col in SPECIES_COLUMNS:
            if col in row:
                row[col] = species[col]
    elif batch_mode:
        for col in SPECIES_COLUMNS:
            if col in row:
                row[col] = NA
    if call.bracken_status == BRACKEN_MISSING:  # v2.1 E3 gate from the Kraken2 report: species not determined
        row["Species"] = NOT_DETERMINED
        row["Species_Reads"] = row["Species_Fraction"] = NA
    if gate == GATE_NOT_DETECTED:
        for col in columns:
            if col in ("Main_lineage", "Sub_lineage", "Spoligotype", "DR_Type", "RAV_count",
                       "Lineage_score", "Lineage_second", "Lineage_score_gap",
                       "Lineage_main_score_gap", "Lineage_markers_used",
                       "Other_variant_count", "Large_deletion", "Duplicated_reads",
                       "Duplication_rate") or col.endswith(("_Mutation", "_gDST")):
                row[col] = NA
        row["Note"] = note_not_detected(call)
    elif gate == GATE_NOT_EVALUATED:
        # Bracken failed: species, lineage and resistance not determined (DECISIONS §81, F15)
        row["Species"] = NOT_DETERMINED
        row["Species_Reads"] = row["Species_Fraction"] = NA
        for col in columns:
            if col in ("Main_lineage", "Sub_lineage", "Spoligotype"):
                row[col] = NOT_DETERMINED
            elif col in ("Lineage_score", "Lineage_second", "Lineage_score_gap",
                         "Lineage_main_score_gap", "Lineage_markers_used"):
                row[col] = NA
            elif col in ("DR_Type", "RAV_count", "Other_variant_count", "Large_deletion") \
                    or col.endswith(("_Mutation", "_gDST")):
                row[col] = QC_FAILED
            elif col in ("Duplicated_reads", "Duplication_rate"):
                row[col] = NA
        row["Note"] = note_bracken_failure(call)
    else:
        notes = [h1] if h1 else []  # v2.1 H1 note without the species module (h1_note)
        if call.bracken_status == BRACKEN_MISSING:  # v2.1 E3
            notes.append(f"MTBC gate from the Kraken2 report (no Bracken output, MTBC reads "
                         f"{call.mtbc_reads})")
        if qc.get("Mixed_flag") == "yes":
            notes.append(qc["Mixed_note"])
        if depth_qc and depth_qc.get("note", "-") != "-":
            notes.append(depth_qc["note"])  # WGS WHO depth QC FAIL (§85)
        elif (warn := depth_warning_note(assay, depth_qc, *depth_warning)) is not None:
            notes.append(warn)  # v2.1 WGS depth warning (PI 11-30 pm 5; a FAIL sample has only the FAIL note)
        rate = (depth_qc or {}).get("amplicon_pass_rate", "-")
        if (assay == "Amp" and amp_min_pass_rate > 0 and rate not in ("-", NA)
                and float(rate) < amp_min_pass_rate):
            row["QC_Status"] = "FAIL"  # v2.1 E2 (the v1 QC values stay in 5_QC/<s>.qc_summary.tsv)
            notes.append(f"Amplicon QC: {rate}% of amplicons at median depth >= "
                         f"{depth_qc['amplicon_min_median_depth']} (below {amp_min_pass_rate:g}%)")
        if spoligotype is not None and "Spoligotype" in row:  # §96 A, D11: Hyb Research Use Only (r6.8)
            hyb = assay == "Hyb" and spoligotype != "-"
            row["Spoligotype"] = f"{spoligotype} (Research Use Only)" if hyb else spoligotype
        if lineage is not None:
            for col in LINEAGE_COLUMNS:
                row[col] = lineage[col]
            if lineage.get("tie_rule", "-") != "-":  # v2.1 V21-01 T
                notes.append(f"Lineage: {lineage['tie_rule']}")
            if lineage.get("mixed_lineage_note", "-") != "-":  # §92 draft output rule 4 (every mode)
                notes.append(lineage["mixed_lineage_note"])
        if judged is not None:
            for col, value in judged.items():
                if col == "Note":
                    notes += [x for x in value.split(";") if x and x != "-"]
                elif col in row:
                    row[col] = value
        row["Note"] = join_list(notes, ";", "summary Note")
    if call.competitive_run_qc_note not in ("", "-"):  # v2.2 registration 3.1 (run_qc stage)
        kept = [x for x in row["Note"].split(";") if x and x != "-"]
        row["Note"] = join_list([*kept, *call.competitive_run_qc_note.split(";")], ";", "summary Note")
    if assay == "Amp":
        for col in ("Spoligotype", "Duplicated_reads", "Duplication_rate"):
            row[col] = NA  # Amp spoligotype not reported (§76); duplication N/A for Amp (r5)
    if mode == "whov3":
        row["PAS_Mutation"] = row["PAS_gDST"] = NA  # PAS is judged only in whov3_tbp_lit (§75)
    return row


def spoligotype_value_rel(sample: str) -> str:
    return f"7_Lineage/{sample}.spoligotype.tsv"


def read_spoligotype(path: Path | None) -> str:
    """v1 read_spoligotype (make_variants_WGS_v1.5 / Hyb v1.0): the last 15-digit number of
    <s>.spologityping.out (the octal code); '-' when the file is missing or holds none."""
    if path is None or not path.is_file():
        return "-"
    found = re.findall(r"(\d{15})", path.read_text(encoding="utf-8", errors="replace"))
    return found[-1] if found else "-"


class SpoligotypeValueStage(Stage):
    """Spoligotype of a sample past the MTBC gate (WGS, Hyb; §96 A, D11): read from 7_spoligotyping/<name>.
    spologityping.out of the v1 output folder (interpret, batch mode, run --from-bam) or of the run folder
    (run: the spoligotype stage) by the v1 rule -> 7_Lineage/<s>.spoligotype.tsv (an evidence-layer output in
    the batch mode, so the interpretation layer needs no v1 folder)."""

    name = "spoligotype_value"
    version = "1"
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        if ctx.assay == "Amp":
            return "no spoligotype for Amp"
        return _gate_reason(ctx, sample)

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        from ..runner import present

        layout = v1files.V1Layout.from_row(ctx.row(sample))
        path = layout.root / "7_spoligotyping" / f"{layout.v1_name}.spologityping.out"
        run = bool(ctx.extra.get("upstream_run")) and not ctx.extra.get("upstream_from_bam")
        return StagePlan(inputs={"spologityping_out": path} if present(ctx, path) else {},
                         params={"source": "run (SpoTyping 2.1)" if run else "v1 output folder"}, tools={},
                         outputs={"spoligotype": spoligotype_value_rel(sample)})

    def execute(self, exe: StageExecution) -> None:
        value = read_spoligotype(exe.plan.inputs.get("spologityping_out"))
        source = exe.plan.params["source"]
        exe.write_output("spoligotype", f"field\tvalue\nspoligotype\t{value}\nsource\t{source}\n")


class SummaryStage(Stage):
    """Batch summary table <batch>.gDST_summary.tsv with a row for every sample."""

    name = "summary"
    # 8: r6.9 (batch-mode species N/A, mixed-lineage note, list separator check); 9: Spoligotype (§96 A);
    # 10: v2.1 V21-01 T lineage tie note
    version = "18"  # 11: v2.1 E3 Kraken2-report gate; 12: spec v2.5 columns; 13: E2 Amp amplicon QC; 14: H1
    # note in the summary Note without the species module (h1_note); 15: H1 tier from the competitive
    # alignment (PI 11-30); 16: WGS depth warning note (PI 11-30 pm 5); 17: v2.2 3.1 run_qc notes and tier;
    # 18: v2.2 item 24, the seven read and base QC columns from qc_summary
    scope = "batch"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        from .coinfection_stages import tier_input
        from .judge_stages import judgement_rel, lineage_rel
        from .species_stages import rel as species_rel
        inputs: dict[str, Path] = {}
        for sid in ctx.sheet.sample_ids:
            inputs[f"{sid}.species_call"] = ctx.path(_species_rel(sid))
            inputs.update({f"{sid}.{k}": v for k, v in tier_input(ctx, sid).items()})
            inputs[f"{sid}.qc_summary"] = ctx.path(_qc_rel(sid))
            if ctx.extra.get("species_db") is not None and ctx.config.value("species.enabled"):
                inputs[f"{sid}.species_id"] = ctx.path(species_rel(sid, "species"))
            if _gate_reason(ctx, sid) is None:
                inputs[f"{sid}.lineage"] = ctx.path(lineage_rel(sid))
                inputs[f"{sid}.sample_calls"] = ctx.path(judgement_rel(sid, "sample_calls"))
                inputs[f"{sid}.sample_depth"] = ctx.path(sample_depth_rel(sid))
                if ctx.assay != "Amp":
                    inputs[f"{sid}.spoligotype"] = ctx.path(spoligotype_value_rel(sid))
        return StagePlan(
            inputs=inputs, params={MODE_KEY: ctx.config.value(MODE_KEY), "assay": ctx.assay,
                                   "batch_mode": bool(ctx.extra.get("evidence_mode")),
                                   "amp_min_amplicon_pass_rate": float(  # v2.1 E2
                                       ctx.config.value("qc.amp_min_amplicon_pass_rate")),
                                   **ctx.config.subset(["coinfection.mtbc_only_reads",  # v2.1 H1 note
                                                        "coinfection.competitive_min_ntm_fraction",
                                                        "qc.wgs_depth_warning_median"]),  # PI 11-30 pm 5
                                   "depth_warning_vaf": float(ctx.config.value(
                                       "interpretation.heteroresistance_lower_bound_WGS"))
                                   if ctx.assay == "WGS" else 0.0},
            tools={}, outputs={"summary": f"{ctx.extra['batch']}.{SUMMARY_FILE}"},
        )

    def execute(self, exe: StageExecution) -> None:
        from .coinfection_stages import call_from_inputs
        ctx = exe.ctx
        mode = exe.plan.params[MODE_KEY]
        if mode not in MODE_LABELS:
            raise InputError(f"unknown interpretation mode {mode}")
        columns = columns_for(SUMMARY_FILE, ctx.assay)
        rows = []
        for sid in sorted(ctx.sheet.sample_ids):
            call = call_from_inputs(exe.plan.inputs[f"{sid}.species_call"],
                                    exe.plan.inputs.get(f"{sid}.coinfection"),
                                    exe.plan.inputs.get(f"{sid}.run_qc"))
            qc = read_kv(exe.plan.inputs[f"{sid}.qc_summary"], QC_KEYS)
            if call.sample_id != sid or qc["sample_id"] != sid:
                raise InputError(f"sample mismatch in stage outputs of {sid}")
            lin = exe.plan.inputs.get(f"{sid}.lineage")
            judged = exe.plan.inputs.get(f"{sid}.sample_calls")
            dq = exe.plan.inputs.get(f"{sid}.sample_depth")
            sp = exe.plan.inputs.get(f"{sid}.species_id")
            spo = exe.plan.inputs.get(f"{sid}.spoligotype")
            h1 = None if sp else h1_note(  # without the species module: H1 note in the summary Note
                call, bool(exe.plan.params.get("coinfection.mtbc_only_reads", True)),
                float(exe.plan.params.get("coinfection.competitive_min_ntm_fraction", 0.0)))
            rows.append(summary_row(columns, ctx.assay, mode, call, qc,
                                    read_fields(lin) if lin else None,
                                    read_fields(judged) if judged else None,
                                    read_fields(dq) if dq else None,
                                    read_fields(sp) if sp else None,
                                    batch_mode=exe.plan.params["batch_mode"],
                                    spoligotype=read_fields(spo)["spoligotype"] if spo else None,
                                    amp_min_pass_rate=exe.plan.params.get("amp_min_amplicon_pass_rate", 0.0),
                                    h1=h1, depth_warning=(
                                        float(exe.plan.params.get("qc.wgs_depth_warning_median", 0.0)),
                                        float(exe.plan.params.get("depth_warning_vaf", 0.0)))))
        write_table(exe.output_path("summary"), SUMMARY_FILE, ctx.assay, rows)


# ---------------------------------------------------------------------------
# F13 stage 1: position depth and drug-level low-depth assessability (§72, §79)
# ---------------------------------------------------------------------------
def _depth_rel(sample: str) -> str:
    return f"9_Assessability/{sample}.position_depth.tsv.gz"


def _regions_rel(sample: str) -> str:
    return f"9_Assessability/{sample}.pileup_regions.tsv"


def _drug_rel(sample: str) -> str:
    return f"9_Assessability/{sample}.drug_assessability.tsv"


def _gate_reason(ctx: RunContext, sample: str | None, candidates: bool = False) -> str | None:
    """None when the sample goes on to resistance analysis: the gate of its final call (a v2.1 H1
    competitive candidate resolved with its tier, coinfection_stages.final_call). candidates: also None for
    a competitive candidate before its tier (the upstream stages after the gate, PI 11-30)."""
    from .coinfection_stages import final_call
    assert sample is not None
    if candidates:
        raw = SpeciesCall.from_tsv(ctx.path(_species_rel(sample)))
        if raw.coinfection_status == H1_CANDIDATE:
            return None
    call = final_call(ctx, sample)
    if runs_resistance_analysis(call.mtbc_gate):
        return None
    return f"MTBC gate {call.mtbc_gate}: no resistance analysis"


def option_d_on(ctx: RunContext) -> bool:
    """F13 option D (§85): on by the WGS and Hyb profiles; Amp has no recall block (refused by the CLI)."""
    from ..variants.recall import V1_BLOCKS
    return bool(ctx.config.value("f13_option_d.enabled")) and ctx.assay in V1_BLOCKS


def option_d_for(ctx: RunContext, sample: str) -> bool:
    """Option D for this sample: not for a sample whose resistance stages read its MTBC-specific reads
    (v2.1 H1 option 2; the recall reads every read)."""
    from .coinfection_stages import mtbc_only
    return option_d_on(ctx) and not mtbc_only(ctx, sample)


def call_dp_floor(ctx: RunContext, sample: str) -> tuple[int, str, Path | None]:
    """v2.1 E5 safeguard (PI 11-29 am 3, 2a; assessability.v1_call_dp_cutoff): (final-filter DP of the
    calling block that made the sample's calls, its source, the v1 VCF read). Calls made by this engine
    (`run`, the H1 MTBC-only calls): upstream.call_final_dp_cutoff. Calls of a v1 run (interpret, batch
    evidence): the header of the v1 final VCF; unknown -> the v1 launcher value of the assay (the
    threshold is not lowered below v2.0)."""
    from .coinfection_stages import mtbc_only
    if ctx.extra.get("upstream_run") or mtbc_only(ctx, sample):
        return int(ctx.config.value("upstream.call_final_dp_cutoff")), "upstream.call_final_dp_cutoff", None
    vcf = v1files.V1Layout.from_row(ctx.row(sample)).final_vcf()
    found = asm.v1_call_dp_cutoff(vcf)
    if found is not None:
        return found, "v1 final VCF header", vcf
    return (asm.V1_LAUNCHER_FINAL_DP[ctx.assay], f"v1 launcher value of {ctx.assay} (call DP unknown)",
            vcf if vcf.is_file() else None)


def f13_min_dp(ctx: RunContext, sample: str) -> tuple[dict, Path | None]:
    """(threshold of 'assessable when DP > value' with its sources, the v1 VCF read). Option D (§85): the
    absence depth f13_option_d.absence_min_dp (DP >= value) for every F13 position, the core positions
    (Group 1, RRDR) and the LoF gene supplement included (its recall re-calls without the DP filters, so
    the call DP does not bind). Otherwise gma_rdb low_depth_min_dp_<assay> raised to the call DP floor
    (call_dp_floor; v2.1 E5 safeguard; the defaults are equal: WGS 30, Hyb 20, Amp 50)."""
    if option_d_for(ctx, sample):
        return {"low_depth_min_dp": int(ctx.config.value("f13_option_d.absence_min_dp")) - 1,
                "low_depth_min_dp_parameter": "f13_option_d.absence_min_dp"}, None
    key = f"interpretation.low_depth_min_dp_{ctx.assay}"
    rule = int(ctx.config.value(key))
    floor, source, vcf = call_dp_floor(ctx, sample)
    return {"low_depth_min_dp": max(rule, floor), "low_depth_min_dp_parameter": key,
            "low_depth_min_dp_rule": rule, "call_dp_floor": floor, "call_dp_floor_source": source}, vcf


def resolve_primer_bed(value: str) -> Path:
    """'design:<name>' -> the pinned design file of a wrapper package (§84(draft)); else a path."""
    if value.startswith("design:"):
        from ..resources import design_file
        return design_file(value.split(":", 1)[1])
    return Path(value)


class DepthStage(Stage):
    """Depth of every A/B-set position from the v1 BAM, as v1 variant calling counts it."""

    name = "depth"
    version = "2"
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        return _gate_reason(ctx, sample)

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        from .coinfection_stages import dr_bam
        assert sample is not None
        bam, bai = dr_bam(ctx, sample)  # v2.1 H1: the MTBC-only BAM of a mixed-infection sample
        ref = ctx.extra["reference"]
        inputs = {"bam": bam, "bam_index": bai, "reference": ref.fasta, "reference_fai": ref.fai,
                  **asm.rdb_inputs(ctx.extra["bundles"]["gma_rdb"].path, ctx.assay)}
        params = ctx.config.subset(["low_depth.mpileup_max_depth"])
        params.update({"assay": ctx.assay, "position_sets": asm.POSITION_SETS})
        tools = {"bcftools": ctx.extra["tool_pins"]["bcftools"]}
        primer_bed = ctx.config.value("low_depth.primer_bed")
        params["primer_clip"] = "samtools ampliconclip --soft-clip --both-ends" if primer_bed else "none"
        if primer_bed:
            inputs["primer_bed"] = resolve_primer_bed(primer_bed)
            tools["samtools"] = ctx.extra["tool_pins"]["samtools"]
        return StagePlan(inputs=inputs, params=params, tools=tools,
                         outputs={"depth": _depth_rel(sample), "regions": _regions_rel(sample)})

    def execute(self, exe: StageExecution) -> None:
        p = exe.plan
        sets = asm.load_position_sets(p.inputs)
        intervals = asm.pileup_regions(sets.values())
        exe.write_output("regions", asm.regions_text(intervals))
        work = exe.ctx.outdir / "tmp" / f"{exe.sample}.depth"
        shutil.rmtree(work, ignore_errors=True)
        work.mkdir(parents=True)
        bcf = work / "pileup.bcf"
        query = work / "pileup.query.tsv"
        bam = p.inputs["bam"]
        if "primer_bed" in p.inputs:  # Amp effective depth: primer-derived bases removed (§81)
            clipped, sorted_bam = work / "clipped.bam", work / "clipped.sorted.bam"
            exe.run_tool(asm.ampliconclip_argv(p.inputs["primer_bed"], bam, clipped),
                         log_name="ampliconclip")
            exe.run_tool(asm.sort_argv(clipped, sorted_bam), log_name="sort")
            exe.run_tool(asm.index_argv(sorted_bam), log_name="index")
            bam = sorted_bam
        exe.run_tool(asm.mpileup_argv(p.params["low_depth.mpileup_max_depth"], p.inputs["reference"],
                                      exe.output_path("regions"), bcf, bam),
                     log_name="mpileup")
        exe.run_tool(asm.query_argv(query, bcf), log_name="query")
        depth = asm.parse_query(query)
        positions = [q for s, e in intervals for q in range(s, e + 1)]
        exe.output_path("depth").write_bytes(asm.depth_table(positions, depth))
        shutil.rmtree(work)


class AssessabilityStage(Stage):
    """Per-drug A/B-set counts below the depth threshold and the rule results (F13)."""

    name = "assessability"
    version = "6"  # 6: v2.1 E5 call DP floor (call_dp_floor); option D not for an H1 MTBC-only sample
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        return _gate_reason(ctx, sample)

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        inputs = {"depth": ctx.path(_depth_rel(sample)),
                  **asm.rdb_inputs(ctx.extra["bundles"]["gma_rdb"].path, ctx.assay)}
        threshold, vcf = f13_min_dp(ctx, sample)
        if vcf is not None:  # the header gives the call DP floor (v2.1 E5)
            inputs["v1_vcf"] = vcf
        params = ctx.config.subset(["low_depth.rule", "low_depth.lof_gene_max_fraction_below"])
        params.update({"assay": ctx.assay, "position_sets": asm.POSITION_SETS, **threshold,
                       "f13_option_d": option_d_for(ctx, sample)})
        return StagePlan(inputs=inputs, params=params, tools={},
                         outputs={"drug_table": _drug_rel(sample)})

    def execute(self, exe: StageExecution) -> None:
        p = exe.plan
        sets = asm.load_position_sets(p.inputs)
        depth = asm.read_depth_table(p.inputs["depth"])
        missing = [q for s in sets.values() for q in (*s.a, *s.b) if q not in depth]
        if missing:
            raise InputError(f"depth table lacks {len(missing)} set positions (first {min(missing)})")
        rows = [asm.drug_row(exe.sample, asm.count_drug(s, depth, p.params["low_depth_min_dp"]),
                             p.params["low_depth.rule"], p.params["low_depth.lof_gene_max_fraction_below"])
                for _, s in sorted(sets.items())]
        exe.write_output("drug_table", asm.table_text(rows))


class AssessabilityTableStage(Stage):
    """Batch table <batch>.low_depth_assessability.tsv of the gate-passed samples."""

    name = "assessability_table"
    version = "1"
    scope = "batch"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        from .coinfection_stages import tier_input
        inputs: dict[str, Path] = {}
        for sid in ctx.sheet.sample_ids:
            inputs[f"{sid}.species_call"] = ctx.path(_species_rel(sid))
            inputs.update({f"{sid}.{k}": v for k, v in tier_input(ctx, sid).items()})  # v2.1 H1 (PI 11-30)
            if _gate_reason(ctx, sid) is None:
                inputs[f"{sid}.drug_table"] = ctx.path(_drug_rel(sid))
        return StagePlan(inputs=inputs, params={"assay": ctx.assay}, tools={},
                         outputs={"table": f"{ctx.extra['batch']}.low_depth_assessability.tsv"})

    def execute(self, exe: StageExecution) -> None:
        lines = ["\t".join(asm.DRUG_TABLE_COLUMNS)]
        for sid in sorted(exe.ctx.sheet.sample_ids):
            key = f"{sid}.drug_table"
            if key not in exe.plan.inputs:
                continue
            body = exe.plan.inputs[key].read_text(encoding="utf-8").splitlines()
            if not body or body[0] != lines[0]:
                raise InputError(f"unexpected header in {exe.plan.inputs[key]}")
            lines.extend(body[1:])
        exe.write_output("table", "\n".join(lines) + "\n")


# ---------------------------------------------------------------------------
# F9: variant representation and annotation, fast path on v1 calls (§74, §79, §81)
# ---------------------------------------------------------------------------
def _variants_rel(sample: str) -> str:
    return f"6_Variant_Call/{sample}.variants_annotated.tsv"


def _components_rel(sample: str) -> str:
    return f"6_Variant_Call/{sample}.v1_record_components.tsv"


class VariantsStage(Stage):
    """Normalised, recounted, codon-merged and annotated records of the v1 calls (F9)."""

    name = "variants"
    version = "6"  # 6: v2.1 E4 nearby variants (haplotype.nearby_records), L14
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        return _gate_reason(ctx, sample)

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        from ..variants import pipeline
        from .coinfection_stages import dr_bam, dr_vcf
        assert sample is not None
        bam, bai = dr_bam(ctx, sample)  # v2.1 H1: MTBC-only BAM and its calls for a mixed-infection sample
        ref = ctx.extra["reference"]
        rdb = ctx.extra["bundles"]["gma_rdb"].path
        snpeff = rdb / "snpeff" / "data" / "H37Rv_who"
        inputs = {"v1_vcf": dr_vcf(ctx, sample), "bam": bam, "bam_index": bai,
                  "reference": ref.fasta, "reference_fai": ref.fai,
                  "gene_regions": rdb / "regions" / "gene_regions.tsv",
                  "tbp_lit_regions": rdb / "regions" / f"drug_assessability_{ctx.assay}_whov3_tbp_lit.tsv",
                  "snpeff_config": rdb / "snpeff" / "snpEff.config",
                  "snpeff_predictor": snpeff / "snpEffectPredictor.bin",
                  "snpeff_sequence": snpeff / "sequence.NC_000962.3.bin",
                  "gff": snpeff / "genes.gff.gz"}
        params = ctx.config.subset(["variants.codon_haplotype_min_spanning_fragments",
                                    "variants.nearby_merge_max_gap", "variants.nearby_merge_max_span",
                                    "interpretation.record_filter_min_vaf",
                                    "interpretation.record_filter_min_alt_reads",
                                    "low_depth.mpileup_max_depth"])
        params.update({"assay": ctx.assay, "recount_window": 5000,
                       "columns": ",".join(pipeline.TABLE_COLUMNS),
                       "f13_option_d": option_d_for(ctx, sample)})
        if params["f13_option_d"]:  # not for a mixed-infection sample (the recall reads every read)
            inputs["recall_candidates"] = ctx.path(recall_rel(sample, "candidates"))
        tools = {t: ctx.extra["tool_pins"][t] for t in ("bcftools", "snpEff")}
        return StagePlan(inputs=inputs, params=params, tools=tools,
                         outputs={"variants": _variants_rel(sample),
                                  "components": _components_rel(sample)})

    def execute(self, exe: StageExecution) -> None:
        from ..variants import pipeline
        from ..variants.haplotype import HaplotypeThresholds
        p = exe.plan
        work = exe.ctx.outdir / "tmp" / f"{exe.sample}.variants"
        shutil.rmtree(work, ignore_errors=True)
        work.mkdir(parents=True)

        def runner(argv, log_name, stdout_path):
            exe.run_tool(argv, log_name=log_name, stdout_path=stdout_path)

        inp = pipeline.Inputs(v1_vcf=p.inputs["v1_vcf"], bam=p.inputs["bam"],
                              reference=p.inputs["reference"], gene_regions=p.inputs["gene_regions"],
                              tbp_lit_regions=p.inputs["tbp_lit_regions"],
                              snpeff_config=p.inputs["snpeff_config"], gff_gz=p.inputs["gff"],
                              candidates=p.inputs.get("recall_candidates"))
        th = HaplotypeThresholds(p.params["variants.codon_haplotype_min_spanning_fragments"],
                                 float(p.params["interpretation.record_filter_min_vaf"]),
                                 int(p.params["interpretation.record_filter_min_alt_reads"]),
                                 int(p.params["variants.nearby_merge_max_gap"]),
                                 int(p.params["variants.nearby_merge_max_span"]))
        table, decomp = pipeline.run(inp, work, p.params["low_depth.mpileup_max_depth"], th, runner)
        exe.write_output("variants", table)
        exe.write_output("components", decomp)
        shutil.rmtree(work)


# ---------------------------------------------------------------------------
# One mpileup pass per sample (§88(draft)): sample-level depth QC (§85; WGS WHO criteria, Hyb / Amp
# target metrics) and, with F13 option D (WGS, Hyb; §85), the recall of the v1 calling block in the
# Group 1-2 windows
# ---------------------------------------------------------------------------
def recall_rel(sample: str, mode: str) -> str:
    return f"6_Variant_Call/{sample}.recall_{mode}.vcf"


def sample_depth_rel(sample: str) -> str:
    return f"5_QC/{sample}.sample_depth.tsv"


SAMPLE_DEPTH_KEYS = ["sample_id", "scope", "positions", "median_depth", "ge20x_positions",
                     "ge20x_rate", "who_depth_qc", "note"]


class PileupStage(Stage):
    """One bcftools mpileup pass of the variant-calling BAM per sample (§88(draft)); it replaces the
    separate §85 stages sample_depth and recall, which ran the same whole-reference pileup twice
    (same outputs).

    WGS / Hyb: whole-reference pileup with the v1 calling-block parameters (bcftools mpileup -B -d N
    -L N, default read filters; N = low_depth.mpileup_max_depth, which must equal the v1 block depth
    8000 when F13 option D is on), indexed when the recall runs.
      - sample depth (§85): INFO/DP of the non-indel record of every position of the scope (WGS: every
        H37Rv position, WHO criteria median >= qc.who_min_median_depth and share >= 20x >=
        qc.who_min_fraction_ge20x, flag only; Hyb: the capture intervals, pinned MycoChase_Hyb_v2.bed,
        reference only); positions without a record count 0.
      - recall (F13 option D on): the v1 calling block without and with its DP conditions on the
        records of the Group 1-2 windows +- margin (bcftools view -R after the whole-reference pileup,
        as v1: indel likelihoods depend on the pileup region); option D candidates are the 'nodp'
        records at Group 1-2 positions that the v1 final VCF lacks.
    Amp: the primer-clipped BAM (samtools ampliconclip), pileup over the amplicon inserts (pinned
    amp_inserts.bed): target depth metrics only (option D is off for Amp, §85)."""

    name = "pileup"
    # 2: the recall VCFs keep the bcftools header definitions (variants.recall.portable_header; v2.0.1, L18)
    # 3: v2.1 E2 Amp per-amplicon median depth
    version = "3"
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        return _gate_reason(ctx, sample)

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        from ..errors import ConfigError
        from ..resources import design_file
        from ..variants.recall import FLANK, MARGIN, MODES, V1_BLOCKS, call_block
        assert sample is not None
        layout = v1files.V1Layout.from_row(ctx.row(sample))
        bam, bai = layout.aligned_bam()
        ref = ctx.extra["reference"]
        inputs = {"bam": bam, "bam_index": bai, "reference": ref.fasta, "reference_fai": ref.fai}
        tools = {"bcftools": ctx.extra["tool_pins"]["bcftools"]}
        params = {"assay": ctx.assay, **ctx.config.subset(["low_depth.mpileup_max_depth",
                                                           "qc.who_min_median_depth",
                                                           "qc.who_min_fraction_ge20x"])}
        outputs = {"depth_qc": sample_depth_rel(sample)}
        if ctx.assay == "Hyb":
            inputs["targets"] = design_file("hyb_capture")
        elif ctx.assay == "Amp":
            inputs["targets"] = design_file("amp_inserts")
            inputs["primer_bed"] = design_file("amp_primers")
            tools["samtools"] = ctx.extra["tool_pins"]["samtools"]
            params["primer_clip"] = "samtools ampliconclip --soft-clip --both-ends"
            params.update(ctx.config.subset(["qc.amp_amplicon_min_median_depth"]))  # v2.1 E2
            outputs["amplicon_depth"] = f"5_QC/{sample}.amplicon_depth.tsv"
        params["scope"] = "genome" if ctx.assay == "WGS" else "target"
        params["pileup"] = ("amplicon inserts of the primer-clipped BAM" if ctx.assay == "Amp" else
                            "whole reference, once (depth QC and recall)")
        if option_d_on(ctx):
            block = V1_BLOCKS[ctx.assay]
            run = bool(ctx.extra.get("upstream_run"))
            if run:  # run: the recall follows the calling block of the run (upstream.call_*; v2.0.1, §92 D4)
                block = call_block(ctx.config, block.max_depth)
            if int(params["low_depth.mpileup_max_depth"]) != block.max_depth:
                raise ConfigError(
                    f"low_depth.mpileup_max_depth ({params['low_depth.mpileup_max_depth']}) differs from "
                    f"the v1 {ctx.assay} calling-block depth ({block.max_depth}): the single pileup of the "
                    "depth QC and the F13 option D recall needs the same value")
            rdb = ctx.extra["bundles"]["gma_rdb"].path
            inputs.update({"v1_vcf": layout.final_vcf(), "group12": rdb / asm.GROUP12_FILE,
                           "whodr": design_file("whodr_v2")})
            params.update({"recall_window_flank": FLANK, "recall_window_margin": MARGIN,
                           "recall_first_filter_v1": block.first_filter(False),
                           "recall_first_filter_nodp": block.first_filter(True),
                           "recall_final_filter_v1": block.final_filter(False),
                           "recall_final_filter_nodp": block.final_filter(True),
                           **ctx.config.subset(["f13_option_d.enabled"])})
            if run:  # interpret and the batch mode: the v1 value (NALT_FILTER; upstream.call_* refused there)
                params["recall_low_filter"] = block.low_filter()
            tools["bedtools"] = ctx.extra["tool_pins"]["bedtools"]
            outputs.update({m: recall_rel(sample, m) for m in MODES})
            outputs["candidates"] = recall_rel(sample, "candidates")
        return StagePlan(inputs=inputs, params=params, tools=tools, outputs=outputs)

    def execute(self, exe: StageExecution) -> None:
        from . import sample_qc
        p = exe.plan
        work = exe.ctx.outdir / "tmp" / f"{exe.sample}.pileup"
        shutil.rmtree(work, ignore_errors=True)
        work.mkdir(parents=True)
        bam, regions = p.inputs["bam"], None
        if "primer_bed" in p.inputs:
            clipped, sorted_bam = work / "clipped.bam", work / "clipped.sorted.bam"
            exe.run_tool(asm.ampliconclip_argv(p.inputs["primer_bed"], bam, clipped), log_name="ampliconclip")
            exe.run_tool(asm.sort_argv(clipped, sorted_bam), log_name="sort")
            exe.run_tool(asm.index_argv(sorted_bam), log_name="index")
            bam = sorted_bam
        if "targets" in p.inputs:
            intervals = sample_qc.bed_intervals(p.inputs["targets"])
            if "primer_bed" in p.inputs:
                (work / "regions.tsv").write_text(sample_qc.regions_text(intervals))
                regions = work / "regions.tsv"
        else:
            intervals = [(1, sample_qc.reference_length(p.inputs["reference_fai"]))]
        bcf = work / "pileup.bcf"
        exe.run_tool(sample_qc.mpileup_argv(p.params["low_depth.mpileup_max_depth"], p.inputs["reference"],
                                            regions, bcf, bam), log_name="mpileup")
        exe.run_tool(asm.query_argv(work / "q.tsv", bcf), log_name="query")
        seen = sample_qc.position_depths(work / "q.tsv", intervals)
        hist = Counter(seen.values())
        hist[0] += sum(b - a + 1 for a, b in intervals) - len(seen)
        result = sample_qc.summarize(hist, p.params["scope"],
                                     p.params["assay"] == "WGS", p.params["qc.who_min_median_depth"],
                                     p.params["qc.who_min_fraction_ge20x"])
        if "amplicon_depth" in exe.plan.outputs:  # v2.1 E2
            text, fields = sample_qc.amplicon_depths(seen, sample_qc.named_inserts(p.inputs["targets"]),
                                                     int(p.params["qc.amp_amplicon_min_median_depth"]))
            exe.write_output("amplicon_depth", text)
            result.update(fields)
        exe.write_output("depth_qc", "field\tvalue\n" + "".join(
            f"{k}\t{v}\n" for k, v in {"sample_id": exe.sample, **result}.items()))
        (work / "q.tsv").unlink()
        if "group12" in p.inputs:
            _recall(exe, bcf, work)
        shutil.rmtree(work)


def _recall(exe: StageExecution, whole: Path, work: Path) -> None:
    """F13 option D recall (§85) on the whole-reference pileup `whole` (variants.recall)."""
    from ..variants import recall as rc
    p = exe.plan
    rows = rc.group12_rows(p.inputs["group12"])
    win = rc.windows(rows, p.params["recall_window_flank"])
    (work / "margin.tsv").write_text(rc.regions_text(rc.margin(win, p.params["recall_window_margin"])))
    exe.run_tool(rc.index_argv(whole), log_name="index")
    exe.run_tool(rc.view_regions_argv(whole, work / "margin.tsv", work / "p.bcf"), log_name="windows")
    exe.run_tool(rc.call_argv(work / "p.bcf", work / "raw.vcf", False), log_name="call_v")
    exe.run_tool(rc.call_argv(work / "p.bcf", work / "raw_A.vcf", True), log_name="call_A")
    low_filter = p.params.get("recall_low_filter", rc.NALT_FILTER)  # run: the calling block of the run
    exe.run_tool(rc.view_exclude_argv(low_filter, work / "raw_A.vcf", work / "n_alt.vcf"),
                 log_name="n_alt")
    exe.run_tool(rc.intersect_argv(work / "n_alt.vcf", p.inputs["whodr"], False), log_name="low",
                 stdout_path=work / "low.vcf")
    _, low_body = rc.split_vcf((work / "low.vcf").read_text(encoding="utf-8"))
    finals: dict[str, list[str]] = {}
    heads: dict[str, list[str]] = {}
    for mode in rc.MODES:
        key = "nodp" if mode == "nodp" else "v1"  # the filters recorded by PileupStage.plan
        exe.run_tool(rc.view_exclude_argv(p.params[f"recall_first_filter_{key}"], work / "raw.vcf",
                                          work / f"high1_{mode}.vcf"), log_name=f"high_{mode}")
        high = rc.merge_adjacent_snvs((work / f"high1_{mode}.vcf").read_text(encoding="utf-8"))
        (work / f"high_{mode}.vcf").write_text(high, encoding="utf-8")
        head, high_body = rc.split_vcf(high)
        if high_body and low_body:
            exe.run_tool(rc.intersect_argv(work / "low.vcf", work / f"high_{mode}.vcf", True),
                         log_name=f"clean_{mode}", stdout_path=work / f"clean_{mode}.vcf")
            _, clean = rc.split_vcf((work / f"clean_{mode}.vcf").read_text(encoding="utf-8"))
        else:
            clean = low_body
        union = rc.union_first_per_position(high_body, clean)
        (work / f"merge_{mode}.vcf").write_text("".join(head + union), encoding="utf-8")
        exe.run_tool(rc.view_exclude_argv(p.params[f"recall_final_filter_{key}"], work / f"merge_{mode}.vcf",
                                          work / f"final_{mode}.vcf"), log_name=f"final_{mode}")
        fhead, body = rc.split_vcf((work / f"final_{mode}.vcf").read_text(encoding="utf-8"))
        finals[mode] = rc.inside(body, win)
        heads[mode] = fhead
    assay = p.params["assay"]
    for mode in rc.MODES:
        exe.write_output(mode, rc.canonical_vcf(finals[mode], heads[mode], assay, mode))
    cand = rc.candidates(finals["nodp"], p.inputs["v1_vcf"], rc.group12_positions(rows))
    exe.write_output("candidates", rc.canonical_vcf(cand, heads["nodp"], assay, "candidates"))
