"""Species call and MTBC gate from the first Kraken2/Bracken run (DECISIONS §56, F10).

Species: the v1 baseline read_bracken_top_species rule on <s>.S.braken: the
first row with the largest fraction_total_reads (file order, strict '>'),
reported as name, new_est_reads and fraction x 100 with two decimals. The
source file and line are recorded (as in B1 scoring ES31-ES32).

MTBC gate (DECISIONS §79): sum of fraction_total_reads of the rows whose
taxonomy_id is in the pinned MTBC taxid list of the Kraken2 database (subtree
of NCBI taxid 77643), in file order; the gate passes when the sum is >= the
cutoff (v1 MTBC_CUTOFF=0.1, user-overridable). The 11 S-level labels of the
v1 launchers (§22) are kept only for comparison with v1 (v1compat). v2
computes the gate itself from Bracken; it does not read v1 logs.
v2.1 E1 (PI 11-29): the gate also needs the summed new_est_reads of the MTBC rows
to be >= species.mtbc_gate_min_reads (0 = no minimum, the v2.0 gate; the value per
assay profile comes from the development evaluation and the PI). The species call file records mtbc_reads
and mtbc_min_reads (files of v2.0 without them read as '-' and '0').
v2.1 H1 (PI 11-29; species.coinfection_rule, default false = v2.0): when the gate passes
but an NTM is rank 1 in Bracken (the largest non-MTBC fraction above the summed MTBC
fraction), the MTBC reads set a tier (coinfection_status):
  below species.coinfection_trace_min_reads  not_reported: gate not detected (no MTBC report)
  below species.coinfection_mixed_min_reads  MTBC_trace: gate not detected, note 'MTBC trace
                                             (possible contamination ...), no DR call'
  otherwise                                  mixed_infection_suspected: gate detected (DR runs),
                                             species NTM rank 1 and MTBC rank 2 (species stage)
Boundaries from the development evaluation and the PI. DR from MTBC reads only: option 2, competitive
alignment (interpret.coinfection_stages; competitive_scope below decides which samples). With
coinfection.mtbc_only_reads off the mixed tier judges drugs from all reads and says so.
v2.1 H1 tiers from the competitive alignment (PI 11-30, option (ra); species.coinfection_tier_basis
competitive_ratio, the Hyb profile): an NTM-rank-1 sample whose summed MTBC fraction is > 0 and >=
species.coinfection_entry_min_fraction is a candidate whatever its gate (coinfection_status
competitive_candidate, gate written as not detected); the stage coinfection_reads sets its tier from the
MTBC-specific fragment ratio r and the MTBC-specific loci L (rrs and rrl left out), and resolve_tier gives the
call every later stage reads (final_call): r >= coinfection.trace_min_ratio and L >= coinfection.tier_min_loci
MTBC_trace, and r >= coinfection.mixed_min_ratio on top of that mixed_infection_suspected (gate detected, DR
from the MTBC-specific reads), else not_reported. The Bracken read boundaries above are not used then.

When v1 Bracken failed (no S.braken, Kraken2 report kept), the species is not
determined and the gate is not evaluated (the v1 launcher skipped the MTBC
check in that case). v2.1 E3 (PI 11-29 c; species.kraken_report_gate, default false
= v2.0): the gate is evaluated from the Kraken2 report instead: fraction = clade reads
of the MTBC root taxon / classified reads (root clade), reads = the MTBC clade reads,
with the same cutoff and read minimum; the species stays not determined.
"""

from __future__ import annotations

import math
from collections.abc import Sequence, Set
from dataclasses import dataclass, fields, replace
from decimal import Decimal, InvalidOperation
from pathlib import Path

from ..errors import InputError
from .v1files import kraken_classified_reads, parse_bracken

GATE_DETECTED = "MTBC_DETECTED"
GATE_NOT_DETECTED = "MTBC_NOT_DETECTED"
GATE_NOT_EVALUATED = "NOT_EVALUATED"
NOT_REPORTED, MTBC_TRACE, MIXED_SUSPECTED = "not_reported", "MTBC_trace", "mixed_infection_suspected"  # H1
H1_CANDIDATE = "competitive_candidate"  # v2.1 H1 (PI 11-30): tier set by the competitive alignment
RUN_QC_LOB, RUN_QC_MATCH = "lob", "genotype_match"  # v2.2 registration 3.1 (run_qc stage)
TIER_BRACKEN, TIER_COMPETITIVE = "bracken_reads", "competitive_ratio"  # species.coinfection_tier_basis
H1_TIERS = (NOT_REPORTED, MTBC_TRACE, MIXED_SUSPECTED)
BRACKEN_OK = "OK"
BRACKEN_MISSING = "BRACKEN_OUTPUT_MISSING"


@dataclass(frozen=True)
class CoinfectionRule:
    """v2.1 H1 settings of the species stage (species.coinfection_*)."""
    basis: str = TIER_BRACKEN
    trace_min_reads: float = 0
    mixed_min_reads: float = 0
    entry_min_fraction: float = 0.0


def number_text(value: float | int) -> str:
    """A read minimum as written in the files: integral values without '.0' (14473), others as given."""
    return str(int(value)) if float(value).is_integer() else repr(float(value))


@dataclass(frozen=True)
class SpeciesCall:
    sample_id: str
    bracken_status: str
    species: str
    species_reads: str
    species_fraction: str
    species_source: str
    mtbc_fraction: str
    mtbc_fraction_exact: str
    mtbc_rows: str
    mtbc_cutoff: str
    mtbc_gate: str
    classified_reads: str
    top_non_mtbc_name: str
    top_non_mtbc_fraction: str
    mtbc_reads: str = "-"       # v2.1 E1: summed new_est_reads of the MTBC rows
    mtbc_min_reads: str = "0"   # v2.1 E1: species.mtbc_gate_min_reads used
    coinfection_status: str = "-"  # v2.1 H1: not_reported / MTBC_trace / mixed_infection_suspected /
    # competitive_candidate (written by the species stage only; resolve_tier replaces it)
    # v2.1 H1 (PI 11-30): set by resolve_tier from 12_Coinfection/<s>.coinfection.tsv, not in the file
    competitive_ratio: str = "-"
    competitive_loci: str = "-"
    competitive_dr_reads: str = "-"  # 'none': mixed tier without an alignment for DR (no v1 BAM)
    # v2.2 registration 3.1: notes of the run_qc stage (';'-joined, for the summary Note), not in the file
    competitive_run_qc_note: str = "-"
    competitive_run_qc: str = "-"  # 3.1: why run_qc changed the tier (RUN_QC_LOB, RUN_QC_MATCH); not in file

    def to_tsv(self) -> str:
        return "field\tvalue\n" + "".join(f"{k}\t{getattr(self, k)}\n" for k in file_fields())

    @classmethod
    def from_tsv(cls, path: Path) -> SpeciesCall:
        names = file_fields()
        for n in (len(names), len(names) - 1, len(names) - 3):  # v2.1, v2.1 before H1, v2.0 (no E1, H1)
            try:
                return cls(**_read_kv(path, names[:n]))
            except InputError:
                continue
        raise InputError(f"unexpected fields in {path}")


def file_fields() -> list[str]:
    """Fields of 8_Kraken2/<s>.species_call.tsv (the competitive_* fields are not written)."""
    return [f.name for f in fields(SpeciesCall) if not f.name.startswith("competitive_")]


def resolve_tier(call: SpeciesCall, tier: dict[str, str] | None) -> SpeciesCall:
    """v2.1 H1 (PI 11-30): the call of a competitive candidate with the tier of its competitive alignment
    (fields of 12_Coinfection/<s>.coinfection.tsv); other calls unchanged. The mixed tier passes the gate
    (DR runs) unless the sample has no alignment for DR (interpret of a sample below the v1 MTBC gate: v1 made
    no BAM, the stage aligned the v1 filtered reads for the tier only)."""
    if call.coinfection_status != H1_CANDIDATE:
        return call
    if tier is None:
        raise InputError(f"{call.sample_id}: competitive candidate without the coinfection_reads output")
    status = tier.get("coinfection_tier", "-")
    if status not in H1_TIERS:
        raise InputError(f"{call.sample_id}: unexpected coinfection_tier {status!r}")
    dr = tier.get("dr_reads", "-")
    gate = GATE_DETECTED if status == MIXED_SUSPECTED and dr != "none" else GATE_NOT_DETECTED
    return replace(call, mtbc_gate=gate, coinfection_status=status, competitive_ratio=tier["mtbc_ratio"],
                   competitive_loci=tier["tier_loci"], competitive_dr_reads=dr)


def _read_kv(path: Path, keys: Sequence[str]) -> dict[str, str]:
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or lines[0] != "field\tvalue":
        raise InputError(f"malformed key/value file: {path}")
    data = {}
    for line in lines[1:]:
        key, sep, value = line.partition("\t")
        if not sep or key in data:
            raise InputError(f"malformed key/value file: {path}")
        data[key] = value
    if list(data) != list(keys):
        raise InputError(f"unexpected fields in {path}")
    return data


def call_species(sample_id: str, input_name: str, path: Path, mtbc_taxids: Set[str],
                 cutoff: float, source_path: str | None = None, min_reads: float = 0,
                 coinfection: CoinfectionRule | tuple[float, float] | None = None,
                 kreport_root: str | None = None) -> SpeciesCall:
    """coinfection: the H1 rule (a tuple = (trace minimum, mixed minimum) MTBC reads of the Bracken tiers),
    None = rule off. kreport_root: the MTBC root taxid of the E3 gate from a Kraken2 report, None = no gate
    (v2.0). min_reads: species.mtbc_gate_min_reads (may be fractional, e.g. 24.24: reads >= the value)."""
    if isinstance(coinfection, tuple):
        coinfection = CoinfectionRule(TIER_BRACKEN, *coinfection)
    min_text = number_text(min_reads)
    if input_name == "kraken2_report" and kreport_root is not None:
        mtbc, classified = kraken_report_mtbc(path, kreport_root)
        frac = mtbc / classified if classified else 0.0
        gate = GATE_DETECTED if frac >= cutoff and mtbc >= min_reads else GATE_NOT_DETECTED
        return SpeciesCall(sample_id, BRACKEN_MISSING, "-", "-", "-", "-", f"{frac:.6f}", repr(frac), "0",
                           repr(cutoff), gate, str(classified), "-", "-", str(mtbc), min_text)
    if input_name == "kraken2_report":
        return SpeciesCall(sample_id, BRACKEN_MISSING, "-", "-", "-", "-", "-", "-", "0",
                           repr(cutoff), GATE_NOT_EVALUATED, str(kraken_classified_reads(path)),
                           "-", "-", "-", min_text)
    if input_name != "bracken_species":
        raise InputError(f"unexpected species input {input_name}")
    rows = parse_bracken(path)
    top = None
    max_frac = -1.0
    for row in rows:
        if row.fraction > max_frac:
            max_frac = row.fraction
            top = row
    total = 0.0
    n_mtbc = reads_mtbc = 0
    for row in rows:
        if row.taxonomy_id in mtbc_taxids:
            total += row.fraction
            n_mtbc += 1
            reads_mtbc += int(row.new_est_reads)
    other = None
    for row in rows:  # largest non-MTBC row, first in file order on ties (strict '>')
        if row.taxonomy_id not in mtbc_taxids and (other is None or row.fraction > other.fraction):
            other = row
    if other is not None and other.fraction == 0.0:
        other = None
    gate = GATE_DETECTED if total >= cutoff and reads_mtbc >= min_reads else GATE_NOT_DETECTED
    status = "-"
    ntm_rank1 = other is not None and other.fraction > total
    if coinfection is not None and coinfection.basis == TIER_COMPETITIVE:
        # PI 11-30 (ra): entry whatever the gate; the tier comes from the competitive alignment
        if ntm_rank1 and total > 0 and total >= coinfection.entry_min_fraction:
            gate, status = GATE_NOT_DETECTED, H1_CANDIDATE
    elif coinfection is not None and gate == GATE_DETECTED and ntm_rank1:
        if reads_mtbc < coinfection.trace_min_reads:
            gate, status = GATE_NOT_DETECTED, NOT_REPORTED
        elif reads_mtbc < coinfection.mixed_min_reads:
            gate, status = GATE_NOT_DETECTED, MTBC_TRACE
        else:
            status = MIXED_SUSPECTED
    if top is None:
        species = reads = frac = source = "-"
    else:
        species, reads = top.name, top.new_est_reads
        frac = f"{top.fraction * 100:.2f}"
        source = f"{source_path or path}:{top.line}"
    return SpeciesCall(sample_id, BRACKEN_OK, species, reads, frac, source, f"{total:.6f}",
                       repr(total), str(n_mtbc), repr(cutoff), gate, "-",
                       other.name if other else "none",
                       repr(other.fraction) if other else "0.0", str(reads_mtbc), min_text, status)


SCOPE_MIXED, SCOPE_NTM_FRACTION = "mixed_infection_tier", "ntm_fraction"
_H1 = "Mixed infection suspected (NTM rank 1, MTBC rank 2), DR from "
H1_MIXED_NOTE = {True: _H1 + "MTBC-specific reads only (competitive alignment)",
                 False: _H1 + "all reads (no MTBC-only read filter)"}
H1_NTM_FRACTION_NOTE = ("Non-MTBC fraction {f} ({name}) at or above {m}, DR from MTBC-specific reads only "
                        "(competitive alignment)")


def competitive_scope(call: SpeciesCall, mtbc_only_reads: bool, min_ntm_fraction: float) -> str:
    """v2.1 H1 option 2: '' (the resistance stages read every read), SCOPE_MIXED (the mixed-infection
    tier) or SCOPE_NTM_FRACTION (coinfection.competitive_min_ntm_fraction > 0, PI 11-29 am 3 2b: a
    gate-passed sample outside the tier whose largest non-MTBC Bracken fraction, the value the tier
    compares, is at or above the value). Nothing without coinfection.mtbc_only_reads."""
    if not mtbc_only_reads:
        return ""
    if call.coinfection_status == MIXED_SUSPECTED and call.mtbc_gate == GATE_DETECTED:
        return SCOPE_MIXED
    if min_ntm_fraction > 0 and call.mtbc_gate == GATE_DETECTED:
        try:
            other = float(call.top_non_mtbc_fraction)
        except ValueError:
            return ""
        if other >= min_ntm_fraction:
            return SCOPE_NTM_FRACTION
    return ""


def h1_note(call: SpeciesCall, mtbc_only_reads: bool, min_ntm_fraction: float) -> str | None:
    """The H1 note of a gate-passed sample (which reads the drugs were judged from), None outside H1: the
    mixed-infection tier (MTBC-only reads, or all reads with coinfection.mtbc_only_reads off) and the
    coinfection.competitive_min_ntm_fraction scope. Species_note with the species module; the summary Note
    without it (batch mode, species.enabled false)."""
    scope = competitive_scope(call, mtbc_only_reads, min_ntm_fraction)
    if scope == SCOPE_NTM_FRACTION:
        return H1_NTM_FRACTION_NOTE.format(f=f"{float(call.top_non_mtbc_fraction):.3f}",
                                           name=call.top_non_mtbc_name, m=repr(min_ntm_fraction))
    if call.coinfection_status == MIXED_SUSPECTED and call.mtbc_gate == GATE_DETECTED:
        return H1_MIXED_NOTE[scope == SCOPE_MIXED]
    return None


def ratio_text(call: SpeciesCall) -> str:
    """'MTBC-specific fragment ratio r, loci L' of a call resolved with its competitive tier (PI 11-30)."""
    return f"MTBC-specific fragment ratio {float(call.competitive_ratio):.4f}, loci {call.competitive_loci}"


def kraken_report_mtbc(path: Path, root_taxid: str) -> tuple[int, int]:
    """(clade reads of root_taxid, classified reads) of a Kraken2 report (6 or 8 columns; taxid second to
    last, clade reads second)."""
    classified = kraken_classified_reads(path)
    mtbc = 0
    for line in path.read_text(encoding="utf-8").splitlines():
        cells = line.split("\t")
        if len(cells) in (6, 8) and cells[-2].strip() == root_taxid and cells[1].strip().isdigit():
            mtbc = int(cells[1])
    return mtbc, classified


def note_bracken_failure(call: SpeciesCall) -> str:
    """Note of a sample whose species was not determined (Bracken failed; DECISIONS §81)."""
    return f"Species not determined ({call.classified_reads} classified reads)"


def is_mixed(call: SpeciesCall, threshold: float) -> bool:
    """Possible mixed or contaminated sample: passed the MTBC gate, MTBC fraction below T (§81)."""
    return call.mtbc_gate == GATE_DETECTED and float(call.mtbc_fraction_exact) < threshold


def note_mixed(call: SpeciesCall) -> str:
    """'Possible mixed or contaminated sample (MTBC fraction <x>, top non-MTBC: <taxon> <y>)' (no list
    separator inside the phrase, §92 draft output rule 2)."""
    return (f"Possible mixed or contaminated sample (MTBC fraction "
            f"{float(call.mtbc_fraction_exact):.3f}, top non-MTBC: {call.top_non_mtbc_name} "
            f"{float(call.top_non_mtbc_fraction):.3f})")


def runs_resistance_analysis(gate: str) -> bool:
    """Only samples that passed the MTBC gate go on to resistance analysis (§7, §79).

    NOT_EVALUATED (v1 Bracken failed) and MTBC_NOT_DETECTED samples do not.
    """
    return gate == GATE_DETECTED


def read_kv(path: Path, keys: Sequence[str]) -> dict[str, str]:
    return _read_kv(path, keys)


def format_cutoff(cutoff: float) -> str:
    """Cutoff text for the Note: two decimals, more only when needed (0.1 -> 0.10)."""
    text = f"{cutoff:.2f}"
    return text if float(text) == cutoff else repr(cutoff)


def format_fraction(fraction: float, cutoff: float) -> str:
    """Fraction text for the Note: three decimals (DECISIONS §79).

    If rounding to three decimals would print a value that is not below the
    cutoff (fraction within 0.0005 under it), more decimals are used, so the
    printed comparison stays true.
    """
    for digits in (3, 4, 5, 6):
        text = f"{fraction:.{digits}f}"
        if float(text) < cutoff:
            return text
    return f"{math.floor(fraction * 1e6) / 1e6:.6f}"


def note_not_detected(call: SpeciesCall) -> str:
    """Note of a sample below the MTBC gate: 'MTBC not detected (fraction x < cutoff)'; v2.1 E1, fraction
    at or above the cutoff but too few MTBC reads: 'MTBC not detected (MTBC reads n < minimum)'."""
    cutoff = float(call.mtbc_cutoff)
    fraction = float(call.mtbc_fraction_exact)
    if call.bracken_status == BRACKEN_MISSING:  # v2.1 E3 gate from the Kraken2 report
        why = (f"fraction {format_fraction(fraction, cutoff)} < {format_cutoff(cutoff)}" if fraction < cutoff
               else f"MTBC reads {call.mtbc_reads} < {call.mtbc_min_reads}")
        return f"MTBC not detected (Kraken2 report, no Bracken output: {why})"
    competitive = call.competitive_ratio != "-"  # v2.1 H1 tier from the competitive alignment (PI 11-30)
    if call.coinfection_status == MTBC_TRACE:
        what = ratio_text(call) if competitive else f"MTBC reads {call.mtbc_reads}"
        return f"MTBC trace (possible contamination, {what}, NTM rank 1), no DR call"
    if call.coinfection_status == NOT_REPORTED:
        if call.competitive_run_qc == RUN_QC_LOB:  # v2.2 registration 3.1 R1
            return f"MTBC not detected ({ratio_text(call)}: at or below the run blank, NTM rank 1)"
        if competitive:
            return f"MTBC not detected ({ratio_text(call)}: below the trace criteria, NTM rank 1)"
        return f"MTBC not detected (MTBC reads {call.mtbc_reads} below the trace minimum, NTM rank 1)"
    if call.coinfection_status == MIXED_SUSPECTED:  # the mixed tier without an alignment for DR
        why = ("same-run genotype match" if call.competitive_run_qc == RUN_QC_MATCH  # v2.2 3.1 R2
               else "no v1 alignment: below the v1 MTBC gate")
        return f"Mixed infection suspected (NTM rank 1, MTBC rank 2, {ratio_text(call)}), no DR call ({why})"
    if fraction >= cutoff and call.mtbc_reads != "-" and float(call.mtbc_reads) < float(call.mtbc_min_reads):
        return f"MTBC not detected (MTBC reads {call.mtbc_reads} < {call.mtbc_min_reads})"
    return (f"MTBC not detected (fraction {format_fraction(fraction, cutoff)}"
            f" < {format_cutoff(cutoff)})")


# ------------------------------------------------------------------------------- v2.2 registration 3.11
NTM_NOT_DETERMINED = "not determined"


NTM_FRACTION_UNITS = 100_000  # GPDB 054-1: Bracken writes fraction_total_reads with 5 decimals


def fraction_units(text: str, where: str) -> int:
    """fraction_total_reads as an exact count of 1e-5 units ('0.01996' -> 1996; GPDB 054-1, PI 12-03 night
    decision 26 B): the decimal text is read exactly, never as a binary double."""
    try:
        value = Decimal(text) * NTM_FRACTION_UNITS
    except InvalidOperation as exc:
        raise InputError(f"malformed Bracken output (fraction): {where}") from exc
    if value != value.to_integral_value():
        raise InputError(f"Bracken fraction with more than 5 decimals ({text}): {where}")
    return int(value)


def units_text(units: int, decimals: int = 5) -> str:
    """An exact decimal text of a count of 1e-5 units ('2000' -> '0.02000'; 6 decimals adds a 0)."""
    text = f"{units // NTM_FRACTION_UNITS}.{units % NTM_FRACTION_UNITS:05d}"
    return text + "0" * (decimals - 5)


def ntm_fraction_text(sample_id: str, input_name: str, path: Path, family: frozenset[str] | None,
                      mtbc: frozenset[str], source: str, family_sha256: str, mtbc_sha256: str) -> str:
    """8_Kraken2/<s>.ntm_fraction.tsv (v2.2 registration 3.11; calculation GPDB 054-1): the summed
    fraction_total_reads of the v1 S.braken rows whose taxid is in the Mycobacteriaceae list (NCBI 1762
    subtree of the first-round Kraken2 database) and not in the MTBC list, summed exactly as integer 1e-5
    units (ntm_fraction_units; ntm_fraction_exact = the same value with 5 decimals, ntm_fraction = 6
    decimals). The file of the E1 gate (call_species), so every mode gives the same value. Without a Bracken
    species file (v1 Bracken failed) or without a pinned list the fraction is not determined."""
    fields = {"sample_id": sample_id, "status": "OK", "ntm_fraction": "-", "ntm_fraction_exact": "-",
              "ntm_fraction_units": "-", "ntm_rows": "0", "source": source,
              "family_list_sha256": family_sha256 or "-", "mtbc_list_sha256": mtbc_sha256}
    if input_name != "bracken_species":
        fields["status"] = f"{NTM_NOT_DETERMINED} (no Bracken species file)"
    elif family is None:
        fields["status"] = f"{NTM_NOT_DETERMINED} (no Mycobacteriaceae list for this database)"
    else:
        rows = [r for r in parse_bracken(path) if r.taxonomy_id in family and r.taxonomy_id not in mtbc]
        units = sum(fraction_units(r.fraction_total_reads, f"{path}:{r.line}") for r in rows)
        fields.update(ntm_fraction=units_text(units, 6), ntm_fraction_exact=units_text(units),
                      ntm_fraction_units=str(units), ntm_rows=str(len(rows)))
    return "field\tvalue\n" + "".join(f"{k}\t{v}\n" for k, v in fields.items())


def read_ntm_units(path: Path) -> int | None:
    """The exact NTM fraction of 8_Kraken2/<s>.ntm_fraction.tsv in 1e-5 units; None when not determined. A
    file without ntm_fraction_units (an earlier v2.2 development engine, double sum) is refused."""
    data = dict(line.split("\t", 1) for line in path.read_text(encoding="utf-8").splitlines()[1:])
    if data.get("status") != "OK":
        return None
    value = data.get("ntm_fraction_units")
    if value is None or not value.isdigit():
        raise InputError(f"{path}: no ntm_fraction_units (written by an earlier v2.2 development engine); "
                         "run the evidence layer again")
    return int(value)


def read_ntm_fraction(path: Path) -> float | None:
    """The NTM fraction of 8_Kraken2/<s>.ntm_fraction.tsv as a number (for notes and the VAF comparison); None
    when not determined. The 3.11 threshold is compared exactly with ntm_at_or_above."""
    units = read_ntm_units(path)
    return None if units is None else units / NTM_FRACTION_UNITS


def ntm_at_or_above(units: int, min_fraction: float | str) -> bool:
    """units / 1e5 >= min_fraction, exactly (the threshold read as its decimal text; equal counts as
    above)."""
    return Decimal(units) >= Decimal(str(min_fraction)) * NTM_FRACTION_UNITS
