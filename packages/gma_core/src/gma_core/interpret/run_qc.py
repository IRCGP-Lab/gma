"""v2.2 registration 3.1 (Hyb): run-level blank (LoB) and same-run genotype check of the H1 MTBC signal.

Stage run_qc (scope "barrier": once, after coinfection_reads of every sample and before the resistance stages;
runner.run_pipeline) applies to Hyb when run_qc.lob_enabled, run_qc.genotype_check or
run_qc.identical_genotype_note is on; otherwise it is not applicable and nothing changes (v2.1).

Run of a sample: the sheet column run_id; empty and run_qc.infer_run_from_read_names on: instrument:run
number:flowcell of the first R1 read name (Illumina names). No run: the sample is left out of the check.
Roles: ntc (sheet ntc yes), candidate (H1 tier MTBC_trace or mixed_infection_suspected from
coinfection_reads), mtb (gate passed, not an H1 candidate), ntm (every other sample).
  R2 genotype check (run_qc.genotype_check, before the LoB): the base of an mtb sample at an SNV position of
     the run = its VCF SNV (v1 filtered VCF; REF and ALT one base, AD alt fraction >= 0.9, AD depth >= 10);
     at a position without any record of its VCF, the reference base when its v1 BAM depth there is >= 10
     (evaluation answer 4, 12-03 evening), else unknown (left out of that sample's comparison; a position
     with a VCF record that is not such an SNV is unknown too). Informative positions = positions where the
     known bases of the mtb samples differ. A candidate's allele at a position is the majority base of its
     MTBC-only reads (12_Coinfection/<s>.mtbc_only.bam; recount.iter_reads, >= GENOTYPE_MIN_READS reads;
     ties are not compared). Concordance with each mtb sample over the positions where both are known; the
     samples with >= run_qc.genotype_min_positions such positions are ranked; match when the best ranked
     sample has concordance >= _min_concordance and best - second ranked >= _min_margin (second 0 without
     one); fewer than two mtb samples: not assessable (note only). A match keeps the tier, without drug
     calls (a mixed sample gets dr_reads none, as a trace sample). The MTBC-only read counts at the
     informative positions with a read (minimum, median, maximum, share of one-read positions) are recorded
     (evaluation answer 2).
  R1 LoB (run_qc.lob_enabled): blank samples = the ntc samples of the run (run_qc.lob_source ntc_then_ntm),
     else its ntm and candidate samples without the sample itself and the samples with a genotype match. A
     sample without a competitive alignment has r = n = 0. LoB_r, LoB_n = the largest r (MTBC-specific
     fragment ratio) and n (MTBC-specific fragments) of the blanks; a candidate with r <= LoB_r x
     run_qc.lob_factor and n <= LoB_n x factor is not reported (no drug calls). No blank: not assessable.
  R4 identical genotypes (run_qc.identical_genotype_note): two mtb samples of a run equal at >=
     run_qc.genotype_min_positions SNV positions both cover (v1 BAM depth >= 10) and different at none: note
     on both. Calls unchanged. Positions: every SNV position of the run's mtb samples (as R2, but also the
     positions all of them share; two equal samples alone have no informative position).
Outputs: 12_Coinfection/<s>.run_qc.tsv (field/value, every sample; read by final_call: tier, drug reads
and the notes of the summary Note) and 12_Coinfection/run_qc_runs.tsv (one row per run, no sample IDs).
"""

from __future__ import annotations

import gzip
import re
from collections import Counter
from dataclasses import replace
from pathlib import Path

from ..errors import InputError
from ..runner import RunContext, Stage, StageExecution, StagePlan
from . import v1files
from .species import (
    GATE_DETECTED,
    GATE_NOT_DETECTED,
    H1_CANDIDATE,
    MIXED_SUSPECTED,
    MTBC_TRACE,
    NOT_REPORTED,
    RUN_QC_LOB,
    RUN_QC_MATCH,
    SpeciesCall,
)

DIR = "12_Coinfection"
RUNS_REL = f"{DIR}/run_qc_runs.tsv"
SWITCHES = ("run_qc.lob_enabled", "run_qc.genotype_check", "run_qc.identical_genotype_note")
KEYS = [*SWITCHES, "run_qc.lob_source", "run_qc.lob_factor", "run_qc.infer_run_from_read_names",
        "run_qc.genotype_min_positions", "run_qc.genotype_min_concordance", "run_qc.genotype_min_margin"]
MIN_ALT_FRACTION, MIN_DEPTH = 0.9, 10  # informative SNVs (registration 3.1 R2, precount definition)
GENOTYPE_MIN_READS = 1  # MTBC-only reads at a position for a candidate allele (design 5, question 2)
LOB_NOTE = "MTBC signal at or below the run blank (LoB r {r}, n {n})"
MATCH_NOTE = "MTBC signal matches a same-run sample genotype (possible run contamination)"
NOT_ASSESSABLE_NOTE = "Same-run genotype check not assessable ({n} MTB samples in the run)"
IDENTICAL_NOTE = "Identical genotype to another sample in the run"
FIELDS = ["sample_id", "run_id", "run_id_source", "ntc", "role", "tier_before", "r", "n", "lob_reference",
          "lob_reference_samples", "lob_r", "lob_n", "lob_result", "genotype_positions", "genotype_compared",
          "genotype_best", "genotype_second", "genotype_best_sample", "genotype_second_sample",
          "genotype_result", "genotype_reads_min",
          "genotype_reads_median", "genotype_reads_max", "genotype_single_read_fraction",
          "identical_genotype", "tier_after", "dr_reads_after", "note"]
RUN_FIELDS = ["run_id", "samples", "ntc", "mtb", "candidates", "informative_positions", "lob_reference",
              "lob_r", "lob_n"]
READ_NAME = re.compile(r"^@?([^:\s]+):(\d+):([^:\s]+):")


def rel(sample: str) -> str:
    return f"{DIR}/{sample}.run_qc.tsv"


def active(ctx: RunContext) -> bool:
    """The stage applies: Hyb with a run_qc switch on."""
    return ctx.assay == "Hyb" and any(bool(ctx.config.value(k)) for k in SWITCHES)


def run_from_read_name(name: str) -> str | None:
    """instrument:run number:flowcell of an Illumina read name, None for another form."""
    m = READ_NAME.match(name)
    return f"{m.group(1)}:{m.group(2)}:{m.group(3)}" if m else None


def first_read_name(path: Path) -> str:
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as h:
        return h.readline().strip()


def vcf_snvs(path: Path) -> dict[int, str]:
    """{position: alt base} of the SNVs of a v1 filtered VCF with AD alt fraction >= MIN_ALT_FRACTION and AD
    depth >= MIN_DEPTH."""
    out: dict[int, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#"):
            continue
        c = line.split("\t")
        if len(c) < 10 or len(c[3]) != 1 or len(c[4]) != 1 or c[4] in (".", "*"):
            continue
        keys = c[8].split(":")
        if "AD" not in keys:
            continue
        try:
            ad = [int(x) for x in c[9].split(":")[keys.index("AD")].split(",")]
        except (ValueError, IndexError):
            continue
        depth = sum(ad)
        if len(ad) >= 2 and depth >= MIN_DEPTH and ad[1] / depth >= MIN_ALT_FRACTION:
            out[int(c[1])] = c[4].upper()
    return out


def vcf_record_positions(path: Path) -> set[int]:
    """The positions covered by the REF of any record of a VCF (R2: such a position is not filled with the
    reference base)."""
    out: set[int] = set()
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#"):
            continue
        c = line.split("\t")
        if len(c) > 3:
            out.update(range(int(c[1]), int(c[1]) + max(len(c[3]), 1)))
    return out


def all_snv_bases(snvs: dict[str, dict[int, str]], ref_base) -> dict[int, dict[str, str]]:
    """{position: {mtb sample: base}} of every SNV position of the samples (absent = reference; R4, which
    then keeps the positions both samples cover)."""
    out = {}
    for pos in sorted({p for s in snvs.values() for p in s}):
        ref = ref_base(pos)
        out[pos] = {s: v.get(pos, ref) for s, v in snvs.items()}
    return out


def known_bases(snvs: dict[str, dict[int, str]], recorded: dict[str, set[int]],
                depth: dict[str, dict[int, int]], ref_base) -> dict[int, dict[str, str]]:
    """R2 (answer 4): {position: {mtb sample: base}} over every SNV position of the samples: the sample's
    SNV; else the reference base when its VCF has no record there and its BAM depth is >= MIN_DEPTH; else
    the sample is left out at that position."""
    out = {}
    for pos in sorted({p for s in snvs.values() for p in s}):
        ref = ref_base(pos)
        out[pos] = {s: v[pos] if pos in v else ref for s, v in snvs.items()
                    if pos in v or (pos not in recorded.get(s, set()) and depth[s].get(pos, 0) >= MIN_DEPTH)}
    return out


def informative(bases: dict[int, dict[str, str]]) -> dict[int, dict[str, str]]:
    """The positions where the known bases of the mtb samples differ."""
    return {p: b for p, b in bases.items() if len(set(b.values())) > 1}


def base_counts(bam, positions: list[int]) -> dict[int, Counter]:
    """{position: Counter of read bases} (recount.iter_reads; positions without a read base left out)."""
    from ..variants.recount import _base_at, iter_reads
    out = {}
    for pos in positions:
        c: Counter = Counter()
        for read in iter_reads(bam, pos, pos):
            b = _base_at(read, pos)
            if b is not None:
                c[b.upper()] += 1
        if c:
            out[pos] = c
    return out


def majority(counts: dict[int, Counter]) -> dict[int, str]:
    """Majority base at each position: at least GENOTYPE_MIN_READS reads; no tie."""
    out = {}
    for pos, c in counts.items():
        top = c.most_common(2)
        if top and top[0][1] >= GENOTYPE_MIN_READS and (len(top) == 1 or top[0][1] > top[1][1]):
            out[pos] = top[0][0]
    return out


def read_alleles(bam, positions: list[int]) -> dict[int, str]:
    """Majority base of the reads at each position (recount.iter_reads; >= GENOTYPE_MIN_READS reads, no
    tie)."""
    return majority(base_counts(bam, positions))


def read_count_summary(counts: dict[int, Counter]) -> dict[str, str]:
    """Answer 2: the read counts of the positions with a read: minimum, median, maximum and the share of
    one-read positions (4 decimals); '-' without such a position."""
    n = sorted(sum(c.values()) for c in counts.values())
    if not n:
        return dict.fromkeys(("genotype_reads_min", "genotype_reads_median", "genotype_reads_max",
                              "genotype_single_read_fraction"), "-")
    k = len(n)
    med = n[k // 2] if k % 2 else (n[k // 2 - 1] + n[k // 2]) / 2
    return {"genotype_reads_min": str(n[0]), "genotype_reads_median": f"{med:g}",
            "genotype_reads_max": str(n[-1]),
            "genotype_single_read_fraction": f"{sum(1 for x in n if x == 1) / k:.4f}"}


def depth_at(bam, positions: list[int]) -> dict[int, int]:
    from ..variants.recount import _base_at, iter_reads
    return {
        pos: sum(1 for r in iter_reads(bam, pos, pos) if _base_at(r, pos) is not None)
        for pos in positions
    }


def concordance(
    alleles: dict[int, str], info: dict[int, dict[str, str]], samples: list[str]
) -> list[tuple[float, int, str]]:
    """[(concordance, compared positions, mtb sample)] best first, then sample name; a sample is compared at
    the positions where the candidate allele and its base are both known."""
    scores = []
    for s in sorted(samples):
        pos = [p for p in sorted(info) if p in alleles and s in info[p]]
        same = sum(1 for p in pos if info[p][s] == alleles[p])
        scores.append((same / len(pos) if pos else 0.0, len(pos), s))
    scores.sort(key=lambda x: (-x[0], x[2]))
    return scores


def genotype_result(scores: list[tuple[float, int, str]], n_mtb: int, p: dict) -> tuple[str, str, str, str]:
    """(result, best, second, compared): not_assessable (< 2 mtb samples), match or no_match. Only the
    samples compared at >= run_qc.genotype_min_positions positions are ranked; compared = the best ranked
    sample's positions (without one: the most compared positions of any sample)."""
    if n_mtb < 2:
        return "not_assessable", "-", "-", "-"
    ranked = [x for x in scores if x[1] >= int(p["run_qc.genotype_min_positions"])]
    if not ranked:
        return "no_match", "-", "-", str(max((x[1] for x in scores), default=0))
    best = ranked[0][0]
    second = ranked[1][0] if len(ranked) > 1 else 0.0
    ok = (best >= float(p["run_qc.genotype_min_concordance"])
          and best - second >= float(p["run_qc.genotype_min_margin"]))
    return ("match" if ok else "no_match"), f"{best:.4f}", f"{second:.4f}", str(ranked[0][1])


def ranked_samples(scores: list[tuple[float, int, str]], n_mtb: int, p: dict) -> tuple[str, str]:
    """(best, second) ranked mtb sample of genotype_result ('-' when none; PI 12-04 morning 4:
    values only, not in the provenance table)."""
    if n_mtb < 2:
        return "-", "-"
    ranked = [x[2] for x in scores if x[1] >= int(p["run_qc.genotype_min_positions"])]
    return (ranked[0] if ranked else "-"), (ranked[1] if len(ranked) > 1 else "-")


def lob(blanks: list[tuple[float, int]]) -> tuple[float, int] | None:
    """(LoB_r, LoB_n): the largest r and n of the blank samples; None without a blank."""
    if not blanks:
        return None
    return max(r for r, _ in blanks), max(n for _, n in blanks)


def apply_run_qc(call: SpeciesCall, f: dict[str, str]) -> SpeciesCall:
    """The call of a sample with its run_qc fields.

    The tier and drug reads of an H1 candidate after the check, and the notes (competitive_run_qc_note,
    for the summary Note).
    """
    if f.get("sample_id") != call.sample_id:
        raise InputError(f"{call.sample_id}: run_qc fields of another sample ({f.get('sample_id')})")
    note = f.get("note", "-")
    if f.get("role") == "candidate" and f.get("tier_after", "-") != "-":
        tier, dr = f["tier_after"], f.get("dr_reads_after", "-")
        # the gate as species.resolve_tier
        gate = GATE_DETECTED if tier == MIXED_SUSPECTED and dr != "none" else GATE_NOT_DETECTED
        why = (RUN_QC_LOB if f.get("lob_result") == "at_or_below"
               else RUN_QC_MATCH if f.get("genotype_result") == "match" else "-")
        call = replace(call, coinfection_status=tier, competitive_dr_reads=dr, mtbc_gate=gate,
                       competitive_run_qc=why)
    return replace(call, competitive_run_qc_note=note)


def read_fields(path: Path) -> dict[str, str]:
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or lines[0] != "field\tvalue":
        raise InputError(f"malformed key/value file: {path}")
    return dict(line.split("\t", 1) for line in lines[1:])


class RunQcStage(Stage):
    name = "run_qc"
    # 2: run table lob_reference '-' without a LoB check, 'none' when no candidate had a blank; 3: R2 mtb
    # reference base only with BAM depth >= 10 and no VCF record (answer 4), candidate read counts; 4: the
    # best and second ranked mtb samples (genotype_best_sample, genotype_second_sample; PI 12-04 morning 4)
    version = "4"
    scope = "barrier"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        if ctx.assay != "Hyb":
            return "Hyb only (v2.2 registration 3.1)"
        if not active(ctx):
            return ("run_qc switches off (run_qc.lob_enabled, run_qc.genotype_check, "
                    "run_qc.identical_genotype_note)")
        return None

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        from .coinfection_stages import call_from_inputs
        from .coinfection_stages import rel as crel
        from .stages import _species_rel
        samples = sorted(ctx.sheet.sample_ids)
        inputs: dict[str, Path] = {}
        info: dict[str, list[str]] = {}
        infer = bool(ctx.config.value("run_qc.infer_run_from_read_names"))
        for s in samples:
            row = ctx.row(s)
            sp = ctx.path(_species_rel(s))
            inputs[f"{s}.species_call"] = sp
            raw = SpeciesCall.from_tsv(sp)
            coinf = None
            if raw.coinfection_status == H1_CANDIDATE:
                coinf = ctx.path(crel(s, "coinfection.tsv"))
                inputs[f"{s}.coinfection"] = coinf
            call = call_from_inputs(sp, coinf)
            run, source = row.get("run_id", "") or "", "sheet"
            if not run and infer:
                from .species_stages import _fastq
                r1 = Path(row.get("fastq_r1")) if row.get("fastq_r1") else _fastq(ctx, s)[0]
                inputs[f"{s}.r1"] = r1
                run, source = run_from_read_name(first_read_name(r1)) or "", "read_name"
            ntc = "yes" if row.get("ntc", "") == "yes" else "no"
            tier = call.coinfection_status if coinf is not None else "-"
            role = ("ntc" if ntc == "yes" else "candidate" if tier in (MTBC_TRACE, MIXED_SUSPECTED)
                    else "mtb" if call.mtbc_gate == GATE_DETECTED and coinf is None else "ntm")
            if run and role == "candidate":
                b = ctx.path(crel(s, "mtbc_only.bam"))
                inputs[f"{s}.mtbc_only_bam"], inputs[f"{s}.mtbc_only_bai"] = b, b.with_name(b.name + ".bai")
            if run and role == "mtb" and (ctx.config.value("run_qc.genotype_check")
                                          or ctx.config.value("run_qc.identical_genotype_note")):
                layout = v1files.V1Layout.from_row(row)
                inputs[f"{s}.vcf"] = layout.final_vcf()
                inputs[f"{s}.bam"], inputs[f"{s}.bai"] = layout.aligned_bam()  # depth (R2, R4)
            info[s] = [run or "-", source if run else "-", ntc, role, tier]
        inputs["reference"] = ctx.extra["reference"].fasta
        params = {"assay": ctx.assay, "samples": info, "min_alt_fraction": MIN_ALT_FRACTION,
                  "min_depth": MIN_DEPTH, "genotype_min_reads": GENOTYPE_MIN_READS,
                  **ctx.config.subset(KEYS)}
        outputs = {f"{s}.fields": rel(s) for s in samples}
        outputs["runs"] = RUNS_REL
        return StagePlan(inputs=inputs, params=params, tools={}, outputs=outputs)

    def execute(self, exe: StageExecution) -> None:
        import pysam

        from ..species import competitive as cp
        p, inp = exe.plan.params, exe.plan.inputs
        fa = pysam.FastaFile(str(inp["reference"]))
        chrom = fa.references[0]

        def ref_base(pos: int) -> str:
            return fa.fetch(chrom, pos - 1, pos).upper()

        rows: dict[str, dict[str, str]] = {}
        signal: dict[str, tuple[float, int]] = {}
        for s, (run, source, ntc, role, tier) in p["samples"].items():
            r, n = 0.0, 0
            if f"{s}.coinfection" in inp:
                fields = read_fields(inp[f"{s}.coinfection"])
                r = cp.tier_values(fields)[0]
                n = int(fields["mtbc_specific_fragments"])
            signal[s] = (r, n)
            rows[s] = dict.fromkeys(FIELDS, "-")
            rows[s].update({"sample_id": s, "run_id": run, "run_id_source": source, "ntc": ntc, "role": role,
                            "tier_before": tier, "r": repr(r), "n": str(n)})
        runs: dict[str, list[str]] = {}
        for s, (run, *_rest) in p["samples"].items():
            if run != "-":
                runs.setdefault(run, []).append(s)
        notes: dict[str, list[str]] = {s: [] for s in rows}
        run_rows = []
        for run in sorted(runs):
            members = sorted(runs[run])
            role = {s: rows[s]["role"] for s in members}
            mtb = [s for s in members if role[s] == "mtb"]
            cands = [s for s in members if role[s] == "candidate"]
            snvs = {s: vcf_snvs(inp[f"{s}.vcf"]) for s in mtb if f"{s}.vcf" in inp}
            info: dict[int, dict[str, str]] = {}
            if p["run_qc.genotype_check"] and snvs:  # R2 (evaluation answer 4)
                every = sorted({q for v in snvs.values() for q in v})
                depth = {}
                for s in snvs:
                    with pysam.AlignmentFile(str(inp[f"{s}.bam"])) as bam:
                        depth[s] = depth_at(bam, every)
                recorded = {s: vcf_record_positions(inp[f"{s}.vcf"]) for s in snvs}
                info = informative(known_bases(snvs, recorded, depth, ref_base))
            matched: set[str] = set()
            for s in cands:
                if not p["run_qc.genotype_check"]:
                    continue
                rows[s]["genotype_positions"] = str(len(info))
                with pysam.AlignmentFile(str(inp[f"{s}.mtbc_only_bam"])) as bam:
                    counts = base_counts(bam, sorted(info))
                scores = concordance(majority(counts), info, mtb)
                result, best, second, compared = genotype_result(scores, len(mtb), p)
                best_sample, second_sample = ranked_samples(scores, len(mtb), p)
                rows[s].update({"genotype_compared": compared, "genotype_best": best,
                                "genotype_second": second, "genotype_best_sample": best_sample,
                                "genotype_second_sample": second_sample, "genotype_result": result,
                                **read_count_summary(counts)})
                if result == "match":
                    matched.add(s)
                    notes[s].append(MATCH_NOTE)
                elif result == "not_assessable":
                    notes[s].append(NOT_ASSESSABLE_NOTE.format(n=len(mtb)))
            ntcs = [s for s in members if role[s] == "ntc"]
            ref_kind = "ntc" if ntcs else "ntm"
            lob_text = ("-", "-")
            run_ref = "-"  # the run row: '-' without a LoB check, 'none' when no candidate had a blank
            for s in cands:
                tier, dr = rows[s]["tier_before"], "-"
                if s in matched and tier == MIXED_SUSPECTED:
                    dr = "none"
                if p["run_qc.lob_enabled"]:
                    blanks = ntcs or [x for x in members if role[x] in ("ntm", "candidate") and x != s
                                      and x not in matched]
                    value = lob([signal[x] for x in blanks])
                    rows[s].update({"lob_reference": ref_kind if blanks else "none",
                                    "lob_reference_samples": str(len(blanks))})
                    run_ref = ref_kind if blanks else run_ref if run_ref != "-" else "none"
                    if value is None:
                        rows[s]["lob_result"] = "not_assessable"
                    else:
                        f = float(p["run_qc.lob_factor"])
                        lob_r, lob_n = value
                        rows[s].update({"lob_r": repr(lob_r), "lob_n": str(lob_n)})
                        r, n = signal[s]
                        below = r <= lob_r * f and n <= lob_n * f
                        rows[s]["lob_result"] = "at_or_below" if below else "above"
                        if below:
                            tier, dr = NOT_REPORTED, "-"
                            notes[s].insert(0, LOB_NOTE.format(r=f"{lob_r:.4f}", n=lob_n))
                        if ntcs:
                            lob_text = (f"{lob_r:.4f}", str(lob_n))
                if tier == MIXED_SUSPECTED and dr == "-":
                    dr = self._dr_before(inp, s)
                rows[s].update({"tier_after": tier, "dr_reads_after": dr})
            if p["run_qc.identical_genotype_note"] and len(mtb) >= 2:
                self._identical(inp, mtb, all_snv_bases(snvs, ref_base), rows, notes,
                                int(p["run_qc.genotype_min_positions"]))
            run_rows.append({"run_id": run, "samples": str(len(members)), "ntc": str(len(ntcs)),
                             "mtb": str(len(mtb)), "candidates": str(len(cands)),
                             "informative_positions": str(len(info)) if p["run_qc.genotype_check"] else "-",
                             "lob_reference": run_ref,
                             "lob_r": lob_text[0], "lob_n": lob_text[1]})
        for s, row in rows.items():
            row["note"] = ";".join(notes[s]) or "-"
            exe.write_output(f"{s}.fields", "field\tvalue\n" + "".join(f"{k}\t{row[k]}\n" for k in FIELDS))
        exe.write_output("runs", "\t".join(RUN_FIELDS) + "\n"
                         + "".join("\t".join(r[k] for k in RUN_FIELDS) + "\n" for r in run_rows))

    @staticmethod
    def _dr_before(inp: dict[str, Path], s: str) -> str:
        return read_fields(inp[f"{s}.coinfection"]).get("dr_reads", "-")

    @staticmethod
    def _identical(inp, mtb, info, rows, notes, min_positions: int) -> None:
        import pysam
        pos = sorted(info)
        covered = {}  # the BAM depth is read again here (R2 reads it only with the genotype check)
        for s in mtb:
            with pysam.AlignmentFile(str(inp[f"{s}.bam"])) as bam:
                d = depth_at(bam, pos)
            covered[s] = {p for p in pos if d[p] >= MIN_DEPTH}
        same: dict[str, int] = dict.fromkeys(mtb, 0)
        for i, a in enumerate(mtb):
            for b in mtb[i + 1:]:
                both = sorted(covered[a] & covered[b])
                if len(both) >= min_positions and all(info[p][a] == info[p][b] for p in both):
                    same[a] += 1
                    same[b] += 1
        for s in mtb:
            rows[s]["identical_genotype"] = str(same[s])
            if same[s]:
                notes[s].append(IDENTICAL_NOTE)
