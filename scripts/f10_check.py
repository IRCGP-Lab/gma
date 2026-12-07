#!/usr/bin/env python3
"""F10 development-set check (TASK B-2, criteria a-e) for one configuration.

(a) summary rows == number of samples in the sheet
(b) species == the v1 species of the sample: v1's own read_bracken_top_species (lifted unchanged from
    the v1 launcher's make_variants script with ast, as the B1 scoring tool does; --v1-species-script)
    on the v1 8_Kraken2/<s>.S.braken; a Bracken-failure row ('-') must read 'Not determined' (§81).
    §85: the B1 scoring table is not opened (--scoring kept only for older records); the v1 gate and
    Bracken status of the batch record (evidence/run_record.json) are listed.
(c) v2 MTBC gate == v1 pass-1 log statement. v2 counts the pinned taxid list
    (DECISIONS §79); the v1 labels (v1compat) are applied to the same Bracken
    file and compared with the logged v1 fraction (6 decimals); samples whose
    taxid fraction differs from the label fraction are listed with the size
(d) the summary tables of two runs are byte-identical
(e) (§84 definition) MTBC samples with a v1 summary row: carried-over columns (every implemented
    column with a v1 counterpart, schema v1_column, WGS_QC -> QC_Status, except the judgement
    columns; the step 5 column set) equal the v1 values byte for byte. Judgement columns (drug
    calls, DR_Type, lineage, variant counts, Large_deletion) are judged by the cause-classified
    regression (db_regression.py, f10_change_causes.py): pass when no difference is unexplained
    (--regression RESULT.json, --change-causes TSV); their values are listed, not compared.
Also (step 3, 2-1/2-2/2-5): Note wording of samples below the gate; non-MTBC
rows: read-level QC filled, alignment-based columns N/A; samples that did not
pass the gate read no alignment input and every later stage is 'not_applicable'.
Step 4 (DECISIONS §81): Bracken-failure rows (Species / lineage 'Not determined',
drug columns 'Not assessable (sample QC failed)', QC_Status FAIL, Note with the
classified reads); the mixed/contamination flag (listed per sample); with
--previous RUN_DIR, every (sample, column) that differs from the previous summary
table, and whether it is an intended change (Bracken-failure rows, mixed-flag Note).

Inputs are read only. Usage:
  f10_check.py --config wgs --sheet S --run1 DIR --run2 DIR --batch B
               --v1-runs RUNS_B1/<config> --v1-species-script make_variants_*.py --report DIR
"""

from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path

from gma_core.interpret import v1files
from gma_core.interpret.species import SpeciesCall, note_not_detected
from gma_core.interpret.stages import FASTQC_COLUMNS, MAPPING_COLUMNS
from gma_core.interpret.v1compat import label_mtbc_fraction
from gma_core.outputs import SUMMARY_FILE, _schema_rows

DEVELOPMENT_VALUE = "NA_DEV"  # value of builds before 2.0.0-rc1 (read in older run folders; §96 C)

GATE_FREE_STAGES = {"v1_inputs", "species", "qc"}

V1_VERDICTS = {
    ">>> MTBC fraction >= cutoff. Proceeding.": "MTBC_DETECTED",
    ">>> MTBC fraction < cutoff. Skipping sample:": "MTBC_NOT_DETECTED",
    "[WARNING] Bracken result not found. Skipping MTBC check.": "NOT_EVALUATED",
}
ASSAY = {"wgs": "WGS", "hyb_primary": "Hyb", "hybv2_primary": "Hyb", "ampv2_primary": "Amp",
         "ampv3_primary": "Amp"}


def v1_species_function(path: Path):
    """read_bracken_top_species lifted unchanged from a v1 make_variants script (no import, no bytecode)."""
    import ast
    import glob
    import os
    import re
    tree = ast.parse(path.read_text(encoding="utf-8"))
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "read_bracken_top_species")
    ns = {"os": os, "csv": csv, "re": re, "glob": glob}
    exec(compile(ast.Module(body=[fn], type_ignores=[]), str(path), "exec"), ns)  # noqa: S102
    return ns


def v1_species(ns: dict, bracken_dir: Path, sample: str) -> str:
    ns["BRACKEN_DIR"] = str(bracken_dir)
    return ns["read_bracken_top_species"](sample)[0]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def v1_log_gate(log: Path) -> tuple[str, str]:
    verdicts, fractions = [], []
    for line in log.read_text(encoding="utf-8", errors="replace").splitlines():
        for text, gate in V1_VERDICTS.items():
            if line.startswith(text):
                verdicts.append(gate)
        if line.startswith(">>> MTBC total fraction = "):
            fractions.append(line.split("=")[1].split("(")[0].strip())
    gate = verdicts[0] if len(verdicts) == 1 else f"AMBIGUOUS({len(verdicts)})"
    frac = fractions[0] if len(fractions) == 1 else ("-" if not fractions else "AMBIGUOUS")
    return gate, frac


JUDGEMENT_COLUMNS = {"DR_Type", "Main_lineage", "Sub_lineage", "Lineage_score", "Lineage_second",
                     "Lineage_score_gap", "Lineage_main_score_gap", "Lineage_markers_used", "RAV_count",
                     "Other_variant_count", "Large_deletion", "Note"}


def is_judgement(column: str) -> bool:
    """Judgement columns of the summary (F10 (e), §84): judged by the regression, not by v1 equality."""
    return column in JUDGEMENT_COLUMNS or column.endswith(("_gDST", "_Mutation"))


def main() -> int:
    ap = argparse.ArgumentParser()
    for name in ("config", "batch"):
        ap.add_argument(f"--{name}", required=True)
    for name in ("sheet", "run1", "run2", "v1-runs", "report"):
        ap.add_argument(f"--{name}", type=Path, required=True)
    ap.add_argument("--scoring", type=Path, help="B1 scoring runner output (older records only; §85)")
    ap.add_argument("--v1-species-script", type=Path, help="v1 make_variants script (species function)")
    ap.add_argument("--previous", type=Path, help="run folder of the previous build (same batch)")
    ap.add_argument("--regression", type=Path, help="db_regression.py RESULT.json ((e) judgement columns)")
    ap.add_argument("--change-causes", type=Path, action="append", default=[],
                    help="f10_change_causes.py table(s) ((e) judgement columns)")
    a = ap.parse_args()
    assay = ASSAY[a.config]
    a.report.mkdir(parents=True, exist_ok=True)
    samples = [r["sample_id"] for r in read_tsv(a.sheet)]
    s1 = a.run1 / f"{a.batch}.{SUMMARY_FILE}"
    s2 = a.run2 / f"{a.batch}.{SUMMARY_FILE}"
    rows = {r["Sample"]: r for r in read_tsv(s1)}
    if (a.scoring is None) == (a.v1_species_script is None):
        ap.error("give exactly one of --v1-species-script and --scoring")
    scoring = ({r["biosample"]: r for r in read_tsv(a.scoring) if r["config"] == a.config}
               if a.scoring else {})
    v1fn = v1_species_function(a.v1_species_script) if a.v1_species_script else None
    v1_map = {r[3]: r[6] for r in _schema_rows() if r[0] == SUMMARY_FILE and r[1] == assay and r[6]}
    v1_summary_name = f"B1_{a.config}.{SUMMARY_FILE}"

    out_rows, e_rows = [], []
    for s in samples:
        v2 = rows.get(s)
        call = SpeciesCall.from_tsv(a.run1 / "8_Kraken2" / f"{s}.species_call.tsv")
        if v1fn is not None:
            sc = {"species_call": v1_species(v1fn, a.v1_runs / s / "output" / "8_Kraken2", s)}
            rr = a.v1_runs / s / "evidence" / "run_record.json"
            rec = json.loads(rr.read_text()) if rr.is_file() else {}
            sc["gated"] = str(rec.get("gate_skipped", ""))
            sc["bracken_failed"] = str(not rec.get("s_braken", True)) if rec else ""
        else:
            sc = scoring.get(s)
        log_gate, log_frac = v1_log_gate(a.v1_runs / s / "evidence" / "pass1.log")
        v1_sum_path = a.v1_runs / s / "output" / v1_summary_name
        v1_row = None
        if v1_sum_path.is_file():
            v1_row = next((r for r in read_tsv(v1_sum_path) if r["Sample"] == s), None)
        compared, mismatches = 0, []
        if call.mtbc_gate == "MTBC_DETECTED" and v1_row is not None and v2 is not None:
            for v2col, v1col in sorted(v1_map.items()):
                if v2[v2col] in (DEVELOPMENT_VALUE, "N/A") or v1col not in v1_row:
                    continue
                if not is_judgement(v2col):
                    compared += 1
                    if v2[v2col] != v1_row[v1col]:
                        mismatches.append(f"{v2col}:{v2[v2col]}|v1:{v1_row[v1col]}")
                e_rows.append({"sample": s, "column": v2col, "v1_column": v1col, "v2": v2[v2col],
                               "v1": v1_row[v1col], "equal": str(v2[v2col] == v1_row[v1col]),
                               "kind": "judgement" if is_judgement(v2col) else "carried"})
        label_frac, total = "-", 0.0
        inventory = {r["name"]: r["path"] for r in
                     read_tsv(a.run1 / "provenance" / "inputs" / f"{s}.v1_inputs.tsv")}
        if call.bracken_status == "OK":
            total, _ = label_mtbc_fraction(v1files.parse_bracken(Path(inventory["bracken_species"])))
            label_frac = f"{total:.6f}"
        diff = (abs(float(call.mtbc_fraction_exact) - total) if label_frac != "-" else 0.0)
        extra = []
        if v2 is not None and call.mtbc_gate == "MTBC_NOT_DETECTED":
            if v2["Note"] != note_not_detected(call) or not v2["Note"].endswith(" < 0.10)"):
                extra.append(f"note:{v2['Note']}")
            for col in FASTQC_COLUMNS:
                if v2[col] in ("N/A", DEVELOPMENT_VALUE, ""):
                    extra.append(f"read_qc_empty:{col}")
            for col in [*MAPPING_COLUMNS, "QC_Status"]:
                if v2.get(col, "N/A") != "N/A":
                    extra.append(f"alignment_not_NA:{col}")
        qcv = dict(line.split("\t", 1) for line in
                   (a.run1 / "5_QC" / f"{s}.qc_summary.tsv").read_text().splitlines()[1:])
        if v2 is not None and call.mtbc_gate == "NOT_EVALUATED":
            want = {"Species": "Not determined", "Main_lineage": "Not determined",
                    "Sub_lineage": "Not determined", "QC_Status": "FAIL",
                    "Note": f"Species not determined ({call.classified_reads} classified reads)"}
            for col, val in want.items():
                if v2.get(col) != val:
                    extra.append(f"bracken_failure_{col}:{v2.get(col)}")
            bad = [c for c in v2 if c.endswith(("_gDST", "_Mutation")) and not c.startswith("PAS_")
                   and v2[c] != "Not assessable (sample QC failed)"]
            if bad:
                extra.append("bracken_failure_drug_columns:" + ",".join(bad[:3]))
        # the mixed note comes first in Note; the judgement adds its sample notes after ';'
        mixed_note = qcv.get("Mixed_note", "")
        if v2 is not None and qcv.get("Mixed_flag") == "yes" and not (
                v2["Note"] == mixed_note or v2["Note"].startswith(mixed_note + ";")):
            extra.append("mixed_note_missing")
        stage_dir = a.run1 / "provenance" / "stages" / s
        stages = {q.stem for q in stage_dir.glob("*.json")}
        if call.mtbc_gate != "MTBC_DETECTED":
            qc_inputs = json.loads((stage_dir / "qc.json").read_text())["inputs"]
            if [k for k in qc_inputs if k.startswith("qc_")]:
                extra.append("alignment_input_read")
            ran = sorted(q for q in stages - GATE_FREE_STAGES
                         if json.loads((stage_dir / f"{q}.json").read_text())["status"]
                         != "not_applicable")
            if ran:
                extra.append("stages_beyond_qc:" + ",".join(ran))
        out_rows.append({
            "sample": s, "summary_row": "yes" if v2 else "no",
            "v2_species": v2["Species"] if v2 else "",
            "v1_species": sc["species_call"] if sc else "NO_SCORING_ROW",
            # Bracken failed: the scoring tool has '-', v2 reports 'Not determined' (DECISIONS §81)
            "species_match": str(bool(v2 and sc and (
                v2["Species"] == sc["species_call"]
                or (call.mtbc_gate == "NOT_EVALUATED" and sc["species_call"] == "-"
                    and v2["Species"] == "Not determined")))),
            "species_source": call.species_source,
            "v2_gate": call.mtbc_gate, "v1_log_gate": log_gate,
            "gate_match": str(call.mtbc_gate == log_gate),
            "v2_mtbc_fraction": call.mtbc_fraction, "v1_log_mtbc_fraction": log_frac,
            "fraction_match": str(call.mtbc_fraction == log_frac),
            "v1_label_fraction": label_frac, "label_fraction_match_v1_log": str(label_frac == log_frac),
            "taxid_minus_label": f"{float(call.mtbc_fraction_exact) - total:.6f}"
            if label_frac != "-" else "-",
            "taxid_label_differ": str(diff > 0.0),
            "note": v2["Note"] if v2 else "",
            "mixed_flag": qcv.get("Mixed_flag", ""),
            "mixed_threshold": qcv.get("Mixed_threshold", ""),
            "mixed_threshold_status": qcv.get("Mixed_threshold_status", ""),
            "stages": ",".join(sorted(stages)),
            "step3_checks": ";".join(extra) or "-",
            "v1_gate_skipped_or_scoring_gated": sc["gated"] if sc else "",
            "v1_bracken_missing_or_scoring_failed": sc["bracken_failed"] if sc else "",
            "v1_summary_row": "yes" if v1_row else "no",
            "e_compared": str(compared), "e_mismatches": ";".join(mismatches) or "-",
        })

    def write(path: Path, records: list[dict[str, str]]) -> None:
        with path.open("w", encoding="utf-8", newline="") as handle:
            w = csv.DictWriter(handle, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(records)

    write(a.report / f"f10_{a.config}_per_sample.tsv", out_rows)
    diff_rows = []
    if a.previous is not None:
        prev = {r["Sample"]: r for r in read_tsv(a.previous / f"{a.batch}.{SUMMARY_FILE}")}
        gates = {r["sample"]: r["v2_gate"] for r in out_rows}
        mixed = {r["sample"]: r["mixed_flag"] for r in out_rows}
        for sid, row in sorted(rows.items()):
            for col, val in row.items():
                old = prev.get(sid, {}).get(col)
                if old == val:
                    continue
                intended = (gates[sid] == "NOT_EVALUATED"
                            or (col == "Note" and mixed[sid] == "yes" and gates[sid] == "MTBC_DETECTED"))
                diff_rows.append({"sample": sid, "column": col, "previous": old, "now": val,
                                  "intended": str(intended)})
        if diff_rows:
            write(a.report / f"f10_{a.config}_changes_vs_previous.tsv", diff_rows)
    if e_rows:
        write(a.report / f"f10_{a.config}_e_values.tsv", e_rows)
    h1 = hashlib.sha256(s1.read_bytes()).hexdigest()
    h2 = hashlib.sha256(s2.read_bytes()).hexdigest()
    n = len(samples)
    e_samples = [r for r in out_rows if int(r["e_compared"]) > 0]
    result = {
        "config": a.config, "assay": assay, "samples": n,
        "a_summary_rows": len(rows), "a_pass": len(rows) == n and set(rows) == set(samples),
        "b_species_match": sum(r["species_match"] == "True" for r in out_rows),
        "c_gate_match": sum(r["gate_match"] == "True" for r in out_rows),
        "c_fraction_match": sum(r["fraction_match"] == "True" for r in out_rows),
        "c_label_fraction_match_v1_log": sum(r["label_fraction_match_v1_log"] == "True"
                                             for r in out_rows if r["v1_label_fraction"] != "-"),
        "c_label_fraction_evaluated": sum(r["v1_label_fraction"] != "-" for r in out_rows),
        "taxid_vs_label_samples_differ": sum(r["taxid_label_differ"] == "True" for r in out_rows),
        "taxid_vs_label_max_abs_diff": max([abs(float(r["taxid_minus_label"])) for r in out_rows
                                            if r["taxid_minus_label"] != "-"] or [0.0]),
        "taxid_vs_label_differ_by_gate": {
            g: sum(r["taxid_label_differ"] == "True" and r["v2_gate"] == g for r in out_rows)
            for g in sorted({r["v2_gate"] for r in out_rows})},
        "step3_check_failures": sum(r["step3_checks"] != "-" for r in out_rows),
        "mixed_flagged": sorted(r["sample"] for r in out_rows if r["mixed_flag"] == "yes"),
        "mixed_threshold": sorted({r["mixed_threshold"] for r in out_rows}),
        "changes_vs_previous": len(diff_rows),
        "changes_by_column": dict(sorted(collections.Counter(d["column"] for d in diff_rows).items())),
        "changes_unintended": sum(d["intended"] == "False" for d in diff_rows),
        "d_summary_sha256_run1": h1, "d_summary_sha256_run2": h2, "d_pass": h1 == h2,
        "e_samples_compared": len(e_samples),
        "e_samples_all_equal": sum(r["e_mismatches"] == "-" for r in e_samples),
        "e_values_compared": sum(r["kind"] == "carried" for r in e_rows),
        "e_values_equal": sum(r["equal"] == "True" for r in e_rows if r["kind"] == "carried"),
        "e_carried_columns": sorted({r["column"] for r in e_rows if r["kind"] == "carried"}),
        "e_judgement_values_listed": sum(r["kind"] == "judgement" for r in e_rows),
        "e_judgement_values_differ_from_v1": sum(r["kind"] == "judgement" and r["equal"] == "False"
                                                 for r in e_rows),
        "gate_counts_v2": {g: sum(r["v2_gate"] == g for r in out_rows)
                           for g in sorted({r["v2_gate"] for r in out_rows})},
    }
    result["b_pass"] = result["b_species_match"] == n
    result["c_pass"] = result["c_gate_match"] == n
    result["e_carried_pass"] = result["e_samples_all_equal"] == result["e_samples_compared"]
    unexplained = None
    if a.regression is not None:  # UNEXPLAINED.tsv and CHANGES_VS_PREVIOUS.tsv next to RESULT.json
        unexplained = 0
        for name in ("UNEXPLAINED.tsv", "CHANGES_VS_PREVIOUS.tsv"):
            f = a.regression.parent / name
            if f.is_file():
                unexplained += sum(1 for r in read_tsv(f)
                                   if r.get("config") == a.config and r.get("cause") == "unexplained")
    for t in a.change_causes:
        unexplained = (unexplained or 0) + sum(r["cause"] == "unexplained" for r in read_tsv(t))
    result["e_judgement_unexplained"] = unexplained
    result["e_judgement_pass"] = None if unexplained is None else unexplained == 0
    result["e_pass"] = result["e_carried_pass"] and result["e_judgement_pass"] is not False
    (a.report / f"f10_{a.config}_result.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
