"""Report content (v2.2 report layer; layout spec v1, PI 2026-12-01).

Reads the outputs of a finished run folder (summary table, drug_calls, variants, the Kraken2 species call,
the run manifest) and arranges them for one sample's report. No decision is made or changed here: every
call, type, tier and note is copied from those files. Only the display form changes: codes to names, VAF
percent to a fraction, the summary Note list split into its phrases and placed by their fixed prefixes.
The one derived number is the alternative read count of a heteroresistant variant, Depth x VAF of its
variants.tsv row (VAF = alternative reads / depth, two decimals in percent: exact below depth 10,000).
"""

from __future__ import annotations

import csv
import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from ..errors import InputError
from . import viewer

SUMMARY_SUFFIX = ".gDST_summary.tsv"
MISSING = ("", "-", "N/A")

# (code, name); the 21 drugs of gma_rdb drugs.tsv (names as there)
DRUG_NAMES: dict[str, str] = {
    "RIF": "Rifampicin", "INH": "Isoniazid", "EMB": "Ethambutol", "PZA": "Pyrazinamide",
    "LFX": "Levofloxacin", "MFX": "Moxifloxacin", "BDQ": "Bedaquiline", "LZD": "Linezolid",
    "CFZ": "Clofazimine", "CYC": "Cycloserine", "DLM": "Delamanid", "AMK": "Amikacin",
    "STM": "Streptomycin", "ETO": "Ethionamide", "PAS": "Para-aminosalicylic acid", "PMD": "Pretomanid",
    "RPT": "Rifapentine", "PTO": "Prothionamide", "TRD": "Terizidone", "KAN": "Kanamycin",
    "CAP": "Capreomycin",
}
# genotypic drug susceptibility summary (layout spec 4): one row of 17 circles in this order (the 16 of the
# approved mockup + CYC after ETO, PI 2026-12-02 question 1)
SUMMARY_DRUGS = ("RIF", "INH", "EMB", "PZA", "LFX", "MFX", "BDQ", "LZD", "CFZ", "DLM", "PMD", "AMK", "KAN",
                 "CAP", "STM", "ETO", "CYC")
FIRST_LINE = ("RIF", "INH", "EMB", "PZA")
SECOND_LINE = ("LFX", "MFX", "BDQ", "LZD", "CFZ", "CYC", "DLM", "PMD", "AMK", "KAN", "CAP", "STM", "ETO",
               "PAS", "RPT", "PTO", "TRD")
DERIVED_FROM = {"RPT": "RIF", "PTO": "ETO", "TRD": "CYC"}  # gma_rdb drugs.tsv inherit_from (WHO v3 Table 1)
RESEARCH_USE = ("KAN", "CAP")  # gma_rdb drugs.tsv research_use = yes

ASSAY_TITLES = {
    "WGS": ("WGS", "MYCOBACTERIUM DRUG-RESISTANCE REPORT"),
    "Amp": ("AMPLICON", "MYCOBACTERIUM DRUG-RESISTANCE REPORT"),
    "Hyb": ("HYBRID CAPTURE", "MYCOBACTERIUM IDENTIFICATION AND RESISTANCE REPORT"),
}

# summary Note phrases placed by their fixed prefixes (engine texts: interpret.stages, judge.calls,
# judge.lineage); every phrase also stays in the notes list of the report
DEPTH_WARNING_PREFIX = "Sample depth below "  # interpret.stages.DEPTH_WARNING_NOTE / sample_qc.WHO_NOTE
MIXED_LINEAGE_PREFIX = "Possible mixed lineage"  # judge.lineage.mixed_lineage_note

GATE_TEXT = {
    "MTBC_DETECTED": "PASS",
    "MTBC_NOT_DETECTED": "Not detected",
    "NOT_EVALUATED": "Not evaluated",
}


DELETION_RULE_V21 = ("A deletion is shown as <gene>_deletion with its interval; a partial deletion is R only "
                     "when it removes the start codon, otherwise U with a note.")
DELETION_RULE_AMP = ("Amplicon: large deletions are not called; an amplicon dropout over a resistance gene "
                     "is noted ('deletion not excluded') and the drug is not assessable where it lost depth.")
DELETION_RULE_V22 = ("A deletion is shown as <gene>_deletion with its interval; a partial deletion is R when "
                     "it removes the start codon or its breakpoints show a frameshift, U when they show an "
                     "in-frame deletion; the note gives the breakpoints.")


def present(value: str | None) -> bool:
    return value is not None and value.strip() not in MISSING


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_fields(path: Path) -> dict[str, str]:
    """A two-column field/value table (8_Kraken2/<s>.species_call.tsv, 11_Species/<s>.species.tsv)."""
    if not path.is_file():
        return {}
    out: dict[str, str] = {}
    with path.open(encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        next(reader, None)
        for row in reader:
            if len(row) >= 2:
                out[row[0]] = row[1]
    return out


def split_list(value: str, sep: str = ";") -> list[str]:
    if not present(value):
        return []
    return [x.strip() for x in value.split(sep.strip()) if x.strip() and x.strip() != "-"]


def find_batch(outdir: Path, batch: str | None = None) -> str:
    """The batch name of a run folder: given, or the one <batch>.gDST_summary.tsv in it."""
    if batch:
        if not (outdir / f"{batch}{SUMMARY_SUFFIX}").is_file():
            raise InputError(f"{outdir}: no {batch}{SUMMARY_SUFFIX}")
        return batch
    found = sorted(p.name[: -len(SUMMARY_SUFFIX)] for p in outdir.glob(f"*{SUMMARY_SUFFIX}"))
    if len(found) != 1:
        raise InputError(f"{outdir}: expected one *{SUMMARY_SUFFIX}, found {len(found)}; give --batch")
    return found[0]


@dataclass
class RunOutputs:
    """The batch tables and run manifest of a finished run folder."""

    outdir: Path
    batch: str
    manifest: dict[str, Any]
    summary: dict[str, dict[str, str]]
    drug_calls: dict[str, dict[str, dict[str, str]]]
    variants: dict[str, list[dict[str, str]]]
    resolved_config: dict[str, Any] = field(default_factory=dict)

    @classmethod
    def load(cls, outdir: Path, batch: str | None = None) -> RunOutputs:
        outdir = Path(outdir)
        batch = find_batch(outdir, batch)
        manifest_path = outdir / "provenance" / "run_manifest.json"
        if not manifest_path.is_file():
            raise InputError(f"{outdir}: no provenance/run_manifest.json (not a finished GMA v2 run folder)")
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        summary = {r["Sample"]: r for r in read_tsv(outdir / f"{batch}{SUMMARY_SUFFIX}")}
        drug_calls: dict[str, dict[str, dict[str, str]]] = {}
        for r in read_tsv(outdir / f"{batch}.drug_calls.tsv"):
            drug_calls.setdefault(r["Sample"], {})[r["Drug"]] = r
        variants: dict[str, list[dict[str, str]]] = {}
        vpath = outdir / f"{batch}.variants.tsv"
        if vpath.is_file():
            for r in read_tsv(vpath):
                variants.setdefault(r["Sample"], []).append(r)
        cfg_path = outdir / "provenance" / "resolved_config.json"
        cfg = json.loads(cfg_path.read_text(encoding="utf-8")) if cfg_path.is_file() else {}
        return cls(outdir, batch, manifest, summary, drug_calls, variants, cfg)

    @property
    def assay(self) -> str:
        return str(self.manifest.get("assay", ""))

    def config_value(self, key: str, default: Any = None) -> Any:
        """A resolved configuration value (provenance/resolved_config.json)."""
        params = self.resolved_config.get("parameters", self.resolved_config)
        item = params.get(key) if isinstance(params, dict) else None
        if isinstance(item, dict):
            return item.get("value", default)
        return default if item is None else item


def _fraction(vaf_percent: str) -> str:
    try:
        return f"{float(vaf_percent) / 100:.2f}"
    except ValueError:
        return vaf_percent


def _alt_reads(depth: str, vaf_percent: str) -> int | None:
    try:
        return round(int(depth) * float(vaf_percent) / 100)
    except ValueError:
        return None


def _variant_label(name: str) -> str:
    """'rpoB_p.Ser450Leu' -> 'rpoB p.Ser450Leu'; '<gene>_deletion' stays."""
    if name.endswith("_deletion"):
        return name
    gene, _, change = name.partition("_")
    return f"{gene} {change}" if change else name


def _drug_field(row: dict[str, str], column: str, drug: str) -> str:
    """The value of a per-drug list column of a variants row (Drug and WHO_group are aligned lists)."""
    drugs = row.get("Drug", "").split(";")
    values = row.get(column, "").split(";")
    if drug in drugs and len(values) == len(drugs):
        return values[drugs.index(drug)]
    return "-"


def _mutation_items(mutation: str) -> list[tuple[str, str | None]]:
    """drug_calls Mutation 'rpoB_p.Asp435Val_100.00;katG_deletion' -> [(name, vaf percent | None)]."""
    out: list[tuple[str, str | None]] = []
    for item in split_list(mutation):
        if item.endswith("_deletion"):
            out.append((item, None))
            continue
        m = re.match(r"^(.*)_(\d+(?:\.\d+)?)$", item)
        out.append((m.group(1), m.group(2)) if m else (item, None))
    return out


def call_state(value: str) -> str:
    """Engine drug call -> one of the four summary states (layout spec 4)."""
    if value in ("R", "S", "U"):
        return value
    return "NA"


def _na_note(code: str, value: str, mode: str) -> str:
    if value.startswith("Not assessable"):
        return value
    if code == "PAS" and mode == "whov3":
        return "Not in WHO catalogue v3: not judged in the WHO v3 mode"
    return "Not applicable"


def drug_rows(run: RunOutputs, sample: str) -> dict[str, list[dict[str, Any]]]:
    """Section 1 table rows by group (layout spec 5). Each row: code, name, call (engine value), state,
    variants (label, vaf, depth, who group, deletion regions), notes."""
    calls = run.drug_calls.get(sample, {})
    variants = run.variants.get(sample, [])
    by_name: dict[str, list[dict[str, str]]] = {}
    for v in variants:
        by_name.setdefault(v["Variant"], []).append(v)
    mode = str(run.manifest.get("interpretation_mode", "whov3"))
    groups: dict[str, list[dict[str, Any]]] = {"FIRST-LINE": [], "SECOND-LINE AND NEW DRUGS": []}
    for group, codes in (("FIRST-LINE", FIRST_LINE), ("SECOND-LINE AND NEW DRUGS", SECOND_LINE)):
        for code in codes:
            c = calls.get(code)
            if c is None:
                continue
            value = c["gDST"]
            state = call_state(value)
            items = []
            hetero = "Heteroresistance" in split_list(c.get("Note", ""), "; ")
            if state in ("R", "U"):
                for name, vaf in _mutation_items(c.get("Mutation", "")):
                    row = next((v for v in by_name.get(name, []) if code in v.get("Drug", "").split(";")),
                               None)
                    item: dict[str, Any] = {"name": name, "label": _variant_label(name)}
                    if name.endswith("_deletion"):
                        regions = row["NC_Change"] if row and present(row.get("NC_Change")) else ""
                        item.update(deletion=True, regions=regions.replace("-", "–").replace(",", ", "),
                                    regions_raw=regions, who_group=("2 (LoF)" if state == "R" else "—"))
                    else:
                        depth = row["Depth"] if row else "-"
                        vaf_pct = row["VAF"] if row else (vaf or "-")
                        group_value = _drug_field(row, "WHO_group", code) if row else "-"
                        item.update(deletion=False, vaf=_fraction(vaf_pct), depth=depth,
                                    who_group=group_value if present(group_value) else "—",
                                    alt_reads=_alt_reads(depth, vaf_pct),
                                    pos=row.get("Position", "") if row else "",
                                    ref=row.get("REF", "") if row else "")
                    items.append(item)
            notes = []
            for note in split_list(c.get("Note", ""), "; "):
                if note == "Heteroresistance":
                    for it in items:
                        if not it["deletion"] and it.get("vaf") not in (None, "-"):
                            alt = f", {it['alt_reads']} alt reads" if it.get("alt_reads") is not None else ""
                            notes.append(f"Heteroresistance (VAF {it['vaf']}{alt})")
                    continue
                notes.append(note)
            if state == "NA" and not any(n.startswith("Not assessable") for n in notes):
                notes.insert(0, _na_note(code, value, mode))
            if code in DERIVED_FROM:
                notes.append(f"Inferred from {DERIVED_FROM[code]} (WHO catalogue v3, Table 1)")
            if code in RESEARCH_USE:
                notes.append("Research use")
            groups[group].append({
                "code": code, "name": DRUG_NAMES.get(code, code), "call": value, "state": state,
                "heteroresistance": hetero, "variants": items, "notes": notes,
            })
    return groups


def resistant_summary(run: RunOutputs, sample: str) -> tuple[list[str], bool]:
    """Resistant drugs for the profile card (summary drugs order; LFX and MFX together as FQ; derived drugs
    left out, as their parent is listed) and whether any R call is heteroresistant."""
    calls = run.drug_calls.get(sample, {})
    r = [d for d in (*SUMMARY_DRUGS, "PAS") if calls.get(d, {}).get("gDST") == "R"]
    hetero = {d for d in r if "Heteroresistance" in split_list(calls[d].get("Note", ""), "; ")}
    out: list[str] = []
    for d in r:
        if d in ("LFX", "MFX"):
            if "FQ" not in [x.split(" ")[0] for x in out]:
                fq = [x for x in ("LFX", "MFX") if x in r]
                both_het = all(x in hetero for x in fq)
                out.append("FQ (heteroresistant)" if both_het else "FQ")
            continue
        out.append(f"{d} (heteroresistant)" if d in hetero else d)
    return out, bool(hetero)


def evidence_targets(rows: dict[str, list[dict[str, Any]]]) -> list[dict[str, Any]]:
    """Section 2 (layout spec 6): the variants and deletions that determine an R call, one entry per
    variant (drugs listed): WHO group 1-2 variants (heteroresistance included) and LoF deletions."""
    seen: dict[str, dict[str, Any]] = {}
    for group in rows.values():
        for d in group:
            if d["state"] != "R" or d["code"] in DERIVED_FROM:
                continue
            for it in d["variants"]:
                grp = str(it.get("who_group", ""))
                if not (it["deletion"] or grp.split(" ")[0] in ("1", "2")):
                    continue
                e = seen.setdefault(it["name"], {**it, "drugs": []})
                e["drugs"].append(d["code"])
    return list(seen.values())


def _num(value: str, digits: int = 1, suffix: str = "") -> str:
    try:
        return f"{float(value):,.{digits}f}{suffix}"
    except (TypeError, ValueError):
        return value if present(value) else "—"


def _lineage_label(value: str) -> str:
    return value.replace("lineage", "Lineage ", 1) if value.startswith("lineage") else value


# ------------------------------------------------------------------------- Amp section (layout spec 1)
DROPOUT_PREFIX = "Amplicon dropout: "  # judge.largedel (v1 rule and v2.1 E8)
JUNCTION_NOTE = "Near amplicon dropout: possible junction artefact"  # interpret.judge_stages (v2.1 E8)
LOW_AMPLICON_DEPTH = 20  # the 20x of the target QC: amplicons counted as low in the report (display only)


def amplicon_qc(run: RunOutputs, sample: str, s: dict[str, str]) -> dict[str, Any]:
    """Amplicon QC (Amp report: WGS layout plus this section): the amplicon depth table (5_QC), the pass
    rate and its minimum (sample_depth.tsv; '-' when no minimum is set), the dropout genes of the drug notes
    and the junction-artefact notes of the variants. Values are read, not judged."""
    amps = read_rows(run.outdir / "5_QC" / f"{sample}.amplicon_depth.tsv")
    depth = read_fields(run.outdir / "5_QC" / f"{sample}.sample_depth.tsv")
    medians = []
    for a in amps:
        try:
            medians.append((float(a["median_depth"]), a["amplicon"], a["start"], a["end"]))
        except (KeyError, ValueError):
            continue
    medians.sort()
    values = [m[0] for m in medians]
    n = len(values)
    mid = (values[n // 2] if n % 2 else (values[n // 2 - 1] + values[n // 2]) / 2) if n else None
    genes: list[str] = []
    for c in run.drug_calls.get(sample, {}).values():
        for note in split_list(c.get("Note", ""), "; "):
            if note.startswith(DROPOUT_PREFIX):
                g = note[len(DROPOUT_PREFIX):].split(",")[0]
                if g not in genes:
                    genes.append(g)
    junction = sum(1 for v in run.variants.get(sample, []) if JUNCTION_NOTE in v.get("Note", ""))
    minimum = depth.get("amplicon_min_median_depth", "-")
    rate = s.get("Amplicon_pass_rate", "-")
    rows: list[tuple[str, str]] = [
        ("Amplicons", depth.get("amplicons", str(n) if n else "—")),
        ("Median of amplicon median depths", f"{_num(str(mid), 0)}×" if mid is not None else "—"),
        (f"Amplicons below {LOW_AMPLICON_DEPTH}×", str(sum(1 for v in values if v < LOW_AMPLICON_DEPTH))
         if n else "—"),
        ("Amplicon pass rate",
         f"{_num(rate, 1, '%')} (median ≥ {minimum}×)" if present(rate) and minimum not in ("0", "-")
         else "Not set (no amplicon depth minimum in this run)"),
        ("Dropout genes (deletion not excluded)", ", ".join(genes) if genes else "None"),
        ("Variants near a dropout (possible junction artefact)", str(junction)),
    ]
    lowest = [{"amplicon": name, "interval": f"{a}–{b}", "depth": _num(str(d), 0)}
              for d, name, a, b in medians[:5]]
    return {"rows": rows, "lowest": lowest}


# ------------------------------------------------------------------------- Hyb sections (layout spec 10)
LEVEL_NAMES = {"group": "Group", "species": "Species", "subspecies": "Subspecies"}
TIERS = ("not_reported", "MTBC_trace", "mixed_infection_suspected")
TIER_LABELS = {"not_reported": "Below threshold", "MTBC_trace": "Trace",
               "mixed_infection_suspected": "Mixed infection suspected"}
TRACE_CAVEAT = "Cross-contamination from another sample in the same run cannot be excluded."
MTBC_NOTE_PREFIXES = ("MTBC trace", "Mixed infection suspected", "MTBC not detected")


def read_rows(path: Path) -> list[dict[str, str]]:
    return read_tsv(path) if path.is_file() else []


def _criterion(text: str) -> str:
    """'support_ratio>=0.5;loci>=1' -> 'support ratio ≥ 0.5, loci ≥ 1'; 'as v2.0' stays."""
    if text in ("", "-", "as v2.0"):
        return "as the v2.0 call"
    parts = [p.replace(">=", " ≥ ").replace(">", " > ").replace("_", " ") for p in text.split(";") if p]
    return ", ".join(parts)


def identification_levels(run: RunOutputs, sample: str, s: dict[str, str]) -> list[dict[str, Any]]:
    """Cards of the identification by level: 11_Species/<s>.species_levels.tsv (v2.2), else the final level
    from the summary (Species_level, Species_level_score). Status: Met (criteria met), Reported (met as the
    v2.0 call, no criteria of its own), Not met."""
    rows = read_rows(run.outdir / "11_Species" / f"{sample}.species_levels.tsv")
    out = []
    for r in rows:
        if r["candidate"] in MISSING:
            continue
        met = r["met"] == "yes"
        status = "Not met" if not met else ("Reported" if r["criteria"] == "as v2.0" else "Met")
        if r["level"] == "species" or r["criteria"].startswith("support_ratio"):
            evidence = f"Support ratio {r['loci']} / {r['assessed']} = {_num(r['support_ratio'], 2)}"
        else:
            evidence = f"Supporting loci {r['loci']} / {r['assessed']} assessed"
        if present(r.get("margin", "-")):
            evidence += f" · margin {_num(r['margin'], 2)}"
        out.append({"level": LEVEL_NAMES.get(r["level"], r["level"]), "name": r["candidate"],
                    "status": status,
                    "final": r["final"] == "yes", "evidence": evidence,
                    "criterion": _criterion(r["criteria"])})
    if not out and present(s.get("Species_level", "-")) and present(s.get("Species_level_score", "-")):
        level = s["Species_level"]
        out.append({"level": LEVEL_NAMES.get(level, level.capitalize()), "name": s.get("Species_call", "—"),
                    "status": "Met", "final": True, "evidence": s["Species_level_score"], "criterion": ""})
    return out


def locus_rows(run: RunOutputs, sample: str) -> list[dict[str, str]]:
    """The locus table: 11_Species/<s>.loci.tsv (primary loci first, file order)."""
    rows = read_rows(run.outdir / "11_Species" / f"{sample}.loci.tsv")
    out = []
    for r in sorted(rows, key=lambda x: x.get("role") != "primary"):
        result = r.get("result", "-")
        if result == "not_assessable":
            reason = r.get("reason", "-")
            supports = f"not assessable ({reason})" if present(reason) else "not assessable"
        else:
            names = [x for x in r.get("taxa", "-").split(";") if present(x)]
            if len(names) > 4:  # an ambiguous locus can name a dozen taxa: the first three and the count
                names = [*names[:3], f"and {len(names) - 3} more"]
            supports = f"{result}: {', '.join(names)}" if names else result
        out.append({
            "locus": r.get("locus", "-"), "role": r.get("role", "-"),
            "best": r.get("top_species", "—") if present(r.get("top_species")) else "—",
            "identity": _num(r.get("top_identity", "-"), 2, "%"),
            "margin": _num(r.get("separation", "-"), 2, " %p"),
            "supports": supports,
        })
    return out


def mtbc_signal(run: RunOutputs, sample: str, s: dict[str, str], kraken: dict[str, str],
                notes: list[str]) -> dict[str, Any]:
    """MTBC signal and co-infection (layout spec 10): the H1 tier of the sample (summary
    Mixed_infection_status, 12_Coinfection/<s>.coinfection.tsv) with its thresholds, the Bracken MTBC fraction
    and the message of the summary Note."""
    co = read_fields(run.outdir / "12_Coinfection" / f"{sample}.coinfection.tsv")
    status = s.get("Mixed_infection_status", "-")
    if status not in TIERS:
        status = co.get("coinfection_tier", "-")
    gate = kraken.get("mtbc_gate", "")
    if status in TIERS:
        tier = status
        value = TIER_LABELS[status]
    elif gate == "MTBC_DETECTED":
        tier, value = "detected", "MTBC detected"
    else:
        tier, value = "none", "Not detected"
    trace = co.get("trace_min_ratio") or run.config_value("coinfection.trace_min_ratio", "-")
    mixed = co.get("mixed_min_ratio") or run.config_value("coinfection.mixed_min_ratio", "-")
    min_loci = co.get("tier_min_loci") or run.config_value("coinfection.tier_min_loci", "-")
    strip = []
    if tier in TIERS:
        t, m = _num(str(trace), 4), _num(str(mixed), 2)
        strip = [
            {"tier": "not_reported", "label": TIER_LABELS["not_reported"],
             "rule": f"r < {t} or loci < {min_loci} · not reported"},
            {"tier": "MTBC_trace", "label": TIER_LABELS["MTBC_trace"],
             "rule": f"{t} ≤ r < {m} · possible contamination, no drug calls"},
            {"tier": "mixed_infection_suspected", "label": TIER_LABELS["mixed_infection_suspected"],
             "rule": f"r ≥ {m} · drug calls from MTBC-specific reads only"},
        ]
    metrics: list[tuple[str, str]] = []
    if present(co.get("mtbc_ratio")):
        metrics.append(("MTBC-specific fragment ratio (r)", _num(co["mtbc_ratio"], 4)))
        metrics.append(("MTBC-specific loci (excl. rrs, rrl)", co.get("tier_loci", "—")))
    if kraken:
        frac = _num(kraken.get("mtbc_fraction", "-"), 2)
        cut = kraken.get("mtbc_cutoff", "-")
        below = " (below the MTBC detection cutoff " + _num(cut, 2) + ")" if gate != "MTBC_DETECTED" else ""
        metrics.append(("Bracken MTBC fraction", frac + below))
    if present(co.get("panel")):
        n = len([x for x in co["panel"].split(";") if x])
        metrics.append(("Competitive reference panel", f"H37Rv + {n} NTM species"))
    message = next((n for n in notes if n.startswith(MTBC_NOTE_PREFIXES)), "")
    if message and not message.endswith("."):
        message += "."
    caveat = TRACE_CAVEAT if tier == "MTBC_trace" else ""
    detail = {"MTBC_trace": "Possible contamination · no drug calls",
              "mixed_infection_suspected": "Drug calls from MTBC-specific reads",
              "not_reported": "Below the trace criteria", "detected": "MTBC detection passed",
              "none": "No MTBC signal above the cutoff"}[tier]
    return {"tier": tier, "value": value, "detail": detail, "strip": strip, "metrics": metrics,
            "message": message, "caveat": caveat}


@dataclass
class SampleReport:
    """Everything the template shows for one sample."""

    data: dict[str, Any]


def sample_report(run: RunOutputs, sample: str, generated: str, report_version: str,
                  with_viewer: bool = True) -> SampleReport:
    if sample not in run.summary:
        raise InputError(f"{run.outdir}: sample {sample} not in {run.batch}{SUMMARY_SUFFIX}")
    s = run.summary[sample]
    assay = run.assay
    engine = run.manifest.get("engine", {})
    resources = run.manifest.get("resources", {})
    kraken = read_fields(run.outdir / "8_Kraken2" / f"{sample}.species_call.tsv")
    notes = split_list(s.get("Note", ""))
    gate = kraken.get("mtbc_gate", "")
    mtbc = gate not in ("MTBC_NOT_DETECTED",) and s.get("DR_Type", "N/A") not in ("N/A",)

    rows = drug_rows(run, sample)
    evidence = evidence_targets(rows)
    resistant, any_het = resistant_summary(run, sample)
    calls = run.drug_calls.get(sample, {})

    # sample QC tier (WGS: WHO depth QC and the 50x warning; Hyb, Amp: QC_Status)
    depth_warning = next((n for n in notes if n.startswith(DEPTH_WARNING_PREFIX) and "WHO QC" not in n), None)
    if assay == "WGS":
        who = s.get("WHO_depth_QC", "N/A")
        if s.get("QC_Status") == "FAIL" or who == "FAIL":
            tier = "FAIL"
        elif depth_warning:
            tier = "WARN"
        else:
            tier = s.get("QC_Status", "N/A")
        tier_detail = (f"Median depth {_num(s.get('Genome_median_depth', '-'), 0)}×"
                       + (" (below 50×)" if depth_warning else ""))
    else:
        tier = s.get("QC_Status", "N/A")
        tier_detail = f"Target median depth {_num(s.get('Target_median_depth', '-'), 0)}×"

    mixed_lineage = next((n for n in notes if n.startswith(MIXED_LINEAGE_PREFIX)), None)
    coinf = s.get("Mixed_infection_status", "-")
    if present(coinf):
        mixed_value, mixed_detail = coinf.replace("_", " "), "Species-level mixed infection status"
    elif mixed_lineage:
        mixed_value, mixed_detail = "Possible mixed lineage", mixed_lineage
    else:
        mixed_value, mixed_detail = "Not detected", "No mixed lineage note"

    product, title = ASSAY_TITLES.get(assay, (assay.upper(), "REPORT"))
    version = engine.get("wrapper_version", "?")
    end = str(run.manifest.get("end_utc", ""))
    run_date = end[:10] if end else "—"
    # the document time (HTML dcterms, PDF creation time) is the run end, so a report made again from the same
    # run folder has the same bytes (PI 2026-12-02 question 2, 12-03); the header says it is the analysis end,
    # not a generation time (PI 12-03). A given generation time is added as such.
    document_time = f"{end[:19]}Z" if len(end) >= 19 else "1970-01-01T00:00:00Z"
    time_line = "Analysis completed " + (f"{end[:10]} {end[11:16]} UTC" if len(end) >= 16 else "—")
    if generated:
        time_line += f" · Report generated {generated}"

    species_call = s.get("Species_call", "-")
    species_line = species_call if present(species_call) else s.get("Species", "—")
    lineage = s.get("Sub_lineage") if present(s.get("Sub_lineage")) else s.get("Main_lineage", "-")

    qc_rows: list[tuple[str, str]] = []
    if assay == "WGS":
        qc_rows += [
            ("Genome median depth", f"{_num(s.get('Genome_median_depth', '-'), 0)}×"),
            ("Genome ≥ 20× (WHO QC)", f"{_num(s.get('Genome_20X_rate', '-'), 1, '%')} · "
                                     f"{s.get('WHO_depth_QC', 'N/A')}"),
            ("Depth tier", f"{tier} (PASS ≥ 50×)"),
        ]
    else:
        qc_rows += [
            ("Target median depth", f"{_num(s.get('Target_median_depth', '-'), 0)}×"),
            ("Target ≥ 20×", _num(s.get('Target_20X_rate', '-'), 1, "%")),
            ("On-target rate", _num(s.get('On_Target_Rate', '-'), 1, "%")),
        ]
    q30 = s.get("Q30_bases_rate_filtered", "N/A")
    if present(q30):
        qc_rows.append(("Q30 bases", _num(q30, 1, "%")))
    else:
        qc_rows.append(("Q30 reads", _num(s.get('Q30_reads_rate_filtered', '-'), 1, "%")))
    qc_rows.append(("Sample QC", s.get("QC_Status", "N/A")))
    if kraken:
        frac = kraken.get("mtbc_fraction", "-")
        qc_rows.append(("MTBC reads (Bracken)",
                        f"{_num(kraken.get('mtbc_reads', '-'), 0)} · fraction {_num(frac, 2)}"))
        detected = GATE_TEXT.get(gate, gate or "—")
        if gate == "MTBC_DETECTED":
            detected = (f"PASS (MTBC reads ≥ {_num(kraken.get('mtbc_min_reads', '-'), 0)} and fraction ≥ "
                        f"{_num(kraken.get('mtbc_cutoff', '-'), 2)})")
        qc_rows.append(("MTBC detection", detected))

    spol = s.get("Spoligotype", "N/A")
    species_rows: list[tuple[str, str]] = [("Species", species_line)]
    if present(s.get("Species_ANI")):
        species_rows.append(("Species ANI", s["Species_ANI"]))
    if present(lineage):
        markers, score = s.get("Lineage_markers_used", "-"), s.get("Lineage_score")
        species_rows.append(("Lineage", f"{_lineage_label(lineage)}"
                             + (f" · score {score}" if present(score) else "")
                             + (f" · {markers} markers used" if present(markers) else "")))
    if assay != "Amp":
        species_rows.append(("Spoligotype (octal)", spol if present(spol) else "—"))
    species_rows.append(("Mixed lineage", mixed_lineage or "Not detected"))
    large = split_list(s.get("Large_deletion", "-"))
    species_rows.append(("Large deletions", "; ".join(large) if large else "None detected"))

    limitations = [
        "Genotypic prediction from the WHO catalogue v3; phenotypic confirmation is recommended for U and NA "
        "calls.",
        "Resistance mechanisms outside the catalogued genes are not detected.",
        "Kanamycin (KAN) and capreomycin (CAP) are kept in WHO catalogue v3 for research use only; "
        "their calls are for research use.",
        "Full provenance (commands, parameters, file checksums) is in the run's provenance folder.",
    ]
    breakpoints_on = run.config_value("large_deletion.breakpoint_rule", False) is True
    if assay != "Amp":  # Amp reports no spoligotype (layout spec 1)
        limitations.insert(len(limitations) - 1, "Spoligotype is shown as the octal code only (no licensable "
                                                  "SIT / family reference table).")
    hyb = None
    if assay == "Hyb":
        limitations.insert(3, "Spoligotype from hybrid capture is research use only.")
        limitations.insert(0, "Identification is reported at the deepest level whose criteria are met; "
                              "deeper candidates are shown with their scores.")
        if "abscessus" in species_line:
            limitations.insert(1, "M. abscessus subspecies (massiliense) is called from ITS; erm(41) is not "
                                  "covered by the panel.")
        level, category = s.get("Species_level", "-"), s.get("Species_category", "-")
        if present(level):
            final_detail = f"Reported to {level} level"
        elif category == "E":
            final_detail = "MTBC detected (no species level for the MTBC call)"
        else:
            final_detail = f"Category {category}"
        hyb = {
            "final": {"value": species_line, "detail": final_detail},
            "levels_empty": ("MTBC call: the identification levels are for non-tuberculous mycobacteria."
                             if category == "E" else "No identification level was reported for this sample."),
            "levels": identification_levels(run, sample, s),
            "loci": locus_rows(run, sample),
            "mtbc": mtbc_signal(run, sample, s, kraken, notes),
        }
    if hyb is not None and hyb["mtbc"]["tier"] == "MTBC_trace":
        no_dr = "TB drug resistance is not reported: the MTBC component is at trace level."
    elif hyb is not None:
        no_dr = "TB drug resistance is not reported: MTBC is not detected."
    else:
        no_dr = f"TB drug resistance is not reported: {species_line}."
    if assay in ("Hyb", "Amp") and not mtbc:
        no_dr += " Resistance interpretation for NTM (rrs, rrl, erm) is not part of this version."

    data: dict[str, Any] = {
        "assay": assay,
        "product_line": f"GENOMYCANALYZER v{version} · {product} · {title}",
        "sample": sample,
        "run_date": run_date,
        "generated": generated,
        "time_line": time_line,
        "document_time": document_time,
        "mtbc": mtbc,
        "cards": {
            "organism": {"value": species_line,
                         "detail": _lineage_label(lineage) if present(lineage) else "Lineage not determined"},
            "profile": {"value": s.get("DR_Type", "N/A"),
                        "detail": " · ".join(resistant) if resistant else "No resistance detected",
                        "heteroresistance": any_het},
            "qc": {"value": tier, "detail": tier_detail},
            "mixed": {"value": mixed_value, "detail": mixed_detail},
        },
        "depth_warning": depth_warning,
        "circles": [{"code": d, "state": call_state(calls[d]["gDST"]) if d in calls else "NA"}
                    for d in SUMMARY_DRUGS],
        "drug_groups": rows,
        "evidence": evidence,
        "viewer": viewer.build(run, sample, evidence) if mtbc and with_viewer else
        {"available": False, "reason": "", "targets": []},
        "qc_rows": qc_rows,
        "species_rows": species_rows,
        "notes": notes,
        "versions": {
            "engine": f"{engine.get('wrapper', '?')} {version}",
            "fingerprint": str(engine.get("engine_fingerprint", "?")),
            "commit": str(engine.get("git_commit") or "—")[:12],
            "gma_rdb": resources.get("gma_rdb", {}).get("version", "—"),
            "gma_ldb": resources.get("gma_ldb", {}).get("version", "—"),
            "gma_sdb": resources.get("gma_sdb", {}).get("version", "—"),
            "mode": s.get("Interpretation_mode", "—"),
            "report": report_version,
        },
        "limitations": limitations,
        "hyb": hyb,
        "amp": amplicon_qc(run, sample, s) if assay == "Amp" else None,
        "no_dr": no_dr,
        "deletion_rule": (DELETION_RULE_AMP if assay == "Amp"
                          else DELETION_RULE_V22 if breakpoints_on else DELETION_RULE_V21),
    }
    return SampleReport(data)
