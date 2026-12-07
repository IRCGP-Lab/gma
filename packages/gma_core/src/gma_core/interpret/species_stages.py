"""Species identification stages with gma_sdb (§87-§89).

    species_reads (sample; WGS second round) Mycobacteriaceae reads of the first Kraken2 run -> gma_sdb
                  Kraken2 + Bracken (11_Species/<s>.sdb_reads.tsv, <s>.sdb_bracken.tsv)
    species_loci  (sample; panels every sample, WGS second round) locus judgement, locus category,
                  panel mixture, abscessus subspecies votes, erm(41) (11_Species/<s>.loci.tsv,
                  locus_reads.tsv, locus_identity.tsv, locus_mixture.tsv, locus_call.tsv)
    species_ani   (sample; WGS non-MTBC with a dominant species or group, §91 A1) SKESA + skani; assembly,
                  statistics and skani output cached in cache/species_ani/<s>/ (11_Species/<s>.ani.tsv: the
                  best reference of each taxon label, top 10)
    species_call  (sample; every sample) category E for the MTBC gate, the §89 WGS final call, mixture
                  display (11_Species/<s>.species.tsv,
                  <s>.species_detail.tsv, <s>.species_levels.tsv: the level scores of the panels' hierarchical
                  report, v2.2 report layer; header only when there is no hierarchical report)
WGS second round (§89): a sample below the MTBC gate, a sample whose species was not determined, or an
MTBC sample whose non-MTBC Mycobacteriaceae fraction of the first Bracken run is >= the setting.
The stages do not apply when no gma_sdb is pinned (species columns N/A, run_manifest not_applicable_columns).
Input reads: the v1 filtered FASTQ (2_Filtered_Fastq/<s>_Filtered_R1/R2.fastq.gz), the reads v1 Kraken2
classified.
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import shutil
from collections import Counter
from pathlib import Path

from ..errors import InputError, ToolError
from ..runner import RunContext, Stage, StageExecution, StagePlan, present, write_text_atomic
from ..species import call as sc
from ..species import hierarchy
from ..species import loci as sl
from ..species import wgs as sw
from ..species.sdb import Sdb, species_part
from . import v1files
from .judge_stages import fields_text, read_fields
from .species import GATE_DETECTED, MIXED_SUSPECTED, SpeciesCall, h1_note, ratio_text, read_kv

DIR = "11_Species"
PARAMS_LOCI = [
    "species.read_min_aligned_fraction",
    "species.read_min_identity",
    "species.align_max_secondary",
    "species.align_secondary_ratio",
    "species.consensus_min_depth",
    "species.consensus_call_fraction",
    "species.min_segment_length",
    "species.min_aligned_fraction",
    "species.genus_locus",
    "species.genus_min_identity",
    "species.novel_max_identity",
    "species.mixture_min_fraction",
    "species.mixture_min_reads",
    "species.mixture_min_loci",
    "species.erm41_min_pairs",
    "species.locus_intersection_rule",
    "species.mtbc_root_taxid",
    "species.not_in_database_rule",
]
PARAMS_ANI = [
    "species.ani_enabled",
    "species.ani_dominant_min_fraction",
    "species.wgs_mixture_report_from",
    "species.skesa_memory_gb",
]
PARAMS_CALL = [
    "species.mtbc_root_taxid",
    "species.ani_species_min",
    "species.ani_species_margin_pp",
    "species.ani_hold_min",
    "species.ani_abscessus_subspecies_min",
    "species.report_abscessus_subspecies_panel",
    "species.wgs_mixture_ignore_below",
    "species.wgs_mixture_report_from",
    "species.hierarchy_criteria_group",
    "species.hierarchy_criteria_species",
    "species.hierarchy_criteria_subspecies",
    "coinfection.mtbc_only_reads",
    "coinfection.competitive_min_ntm_fraction",
    "species.not_in_database_rule",  # v2.2 registration 3.4 (WGS): with the ANI entry values below
    "species.ani_enabled",
    "species.ani_dominant_min_fraction",
]
SPECIES_FIELDS = [
    "Species_call",
    "Species_category",
    "Species_group",
    "Species_evidence",
    "Species_ANI",
    "Species_second",
    "Species_note",
    "Species_erm41_state",
]
MTBC_CALL = sc.MTBC_NAME
ANI_COLS = ["ref_id", "species", "subspecies", "ani", "af_ref", "af_query"]
MIX_COLS = ["species", "level", "loci", "ntc"]


def rel(sample: str, kind: str) -> str:
    return f"{DIR}/{sample}.{kind}.tsv"


def _sdb(ctx: RunContext) -> Sdb | None:
    return ctx.extra.get("species_db")


def _mtbc(ctx: RunContext) -> tuple[frozenset[str], frozenset[str]]:
    """(taxids of the species.mtbc_root_taxid subtree of the gma_sdb Kraken2 taxonomy, species of the gma_sdb
    references inside it): the MTBC entry of the mixture display (§91)."""
    got = ctx.extra.get("sdb_mtbc")
    if got is None:
        from ..resources.taxonomy import read_taxo_k2d, subtree

        sdb = _sdb(ctx)
        root = int(ctx.config.value("species.mtbc_root_taxid"))
        taxids = frozenset(str(n.taxid) for n in subtree(read_taxo_k2d(sdb.kraken2_db / "taxo.k2d"), root))
        parts = frozenset(species_part(sc.ani_label(r)) for r in sdb.references if r["taxid"] in taxids)
        got = ctx.extra["sdb_mtbc"] = (taxids, parts)
    return got


def _fastq(ctx: RunContext, sample: str) -> tuple[Path, Path]:
    """The v1 filtered reads, or the reads of the stage filtered_fastq (v2.2 registration 3.6)."""
    from .filtered_fastq import filtered_reads
    return filtered_reads(ctx, sample)


def _call(ctx: RunContext, sample: str) -> SpeciesCall:
    """The final species call (v2.1 H1: a competitive candidate with its tier, PI 11-30)."""
    from .coinfection_stages import final_call
    return final_call(ctx, sample)


def nonmtbc_family_fraction(ctx: RunContext, sample: str) -> float:
    """Sum of the first Bracken fractions of Mycobacteriaceae rows outside the MTBC subtree."""
    layout = v1files.V1Layout.from_row(ctx.row(sample))
    name, path = layout.species_input()
    if name != "bracken_species":
        return 0.0
    family, mtbc = ctx.extra["family_taxids"], ctx.extra["mtbc_taxids_set"]
    return sum(
        r.fraction
        for r in v1files.parse_bracken(path)
        if r.taxonomy_id in family and r.taxonomy_id not in mtbc
    )


def wgs_round2_reason(ctx: RunContext, sample: str) -> str | None:
    """None when the WGS second round applies (§89), else the reason it does not."""
    call = _call(ctx, sample)
    if call.mtbc_gate != GATE_DETECTED:
        return None
    t = ctx.config.value("species.wgs_round2_min_nonmtbc_fraction")
    f = nonmtbc_family_fraction(ctx, sample)
    if f >= t:
        return None
    return f"MTBC gate passed; non-MTBC Mycobacteriaceae fraction {f:.6f} < {t!r} (no second round)"


def _base_reason(ctx: RunContext, sample: str | None) -> str | None:
    assert sample is not None
    if not ctx.config.value("species.enabled"):
        return "species.enabled false (species module off)"
    if _sdb(ctx) is None:
        return "gma_sdb not pinned in this build (species module off)"
    return None


def _work(exe: StageExecution, name: str) -> Path:
    work = exe.ctx.outdir / "tmp" / f"{exe.sample}.{name}"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    return work


def _tsv_text(cols: list[str], rows: list[dict[str, str]]) -> str:
    buf = io.StringIO()
    w = csv.DictWriter(
        buf, fieldnames=cols, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, escapechar=None
    )
    w.writeheader()
    for r in rows:
        w.writerow({c: r.get(c, "-") for c in cols})
    return buf.getvalue()


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as h:
        return list(csv.DictReader(h, delimiter="\t", quoting=csv.QUOTE_NONE))


def _sdb_inputs(sdb: Sdb) -> dict[str, Path]:
    return {"gma_sdb_manifest": sdb.file("MANIFEST.tsv")}


class SpeciesReadsStage(Stage):
    """WGS second round (a): gma_sdb Kraken2 and Bracken on the Mycobacteriaceae reads."""

    name = "species_reads"
    version = "1"
    scope = "sample"
    resource_class = "kraken2"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        if (r := _base_reason(ctx, sample)) is not None:
            return r
        if ctx.assay != "WGS":
            return "WGS only"
        return wgs_round2_reason(ctx, sample)

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        sdb = _sdb(ctx)
        r1, r2 = _fastq(ctx, sample)
        layout = v1files.V1Layout.from_row(ctx.row(sample))
        inputs = {
            "r1": r1,
            "r2": r2,
            **_sdb_inputs(sdb),
            "first_taxo_k2d": ctx.extra["first_kraken_db"] / "taxo.k2d",
        }
        kraken_out = layout.root / "8_Kraken2" / f"{layout.v1_name}.kraken"
        params = ctx.config.subset(["species.sdb_bracken_threshold", "run.threads"])
        if present(ctx, kraken_out):  # also when removed by the run's intermediate-file policy
            inputs["first_kraken_output"] = kraken_out
            params["first_per_read"] = "v1 8_Kraken2/<s>.kraken"
        else:
            inputs["first_opts_k2d"] = ctx.extra["first_kraken_db"] / "opts.k2d"
            params["first_per_read"] = "engine kraken2 (v1 options) on the filtered FASTQ"
            params["first_kraken_db"] = ctx.extra.get("first_kraken_db_record", {})
        return StagePlan(
            inputs=inputs,
            params=params,
            tools={t: ctx.extra["tool_pins"][t] for t in ("kraken2", "bracken")},
            outputs={"reads": rel(sample, "sdb_reads"), "bracken": rel(sample, "sdb_bracken")},
        )

    def execute(self, exe: StageExecution) -> None:
        from ..resources.taxonomy import read_taxo_k2d, subtree

        p, sdb = exe.plan, _sdb(exe.ctx)
        work = _work(exe, "species_reads")
        threads = int(p.params["run.threads"])
        if "first_kraken_output" in p.inputs:
            per_read = p.inputs["first_kraken_output"]
        else:
            per_read = work / "first.kraken"
            exe.run_tool(
                sw.kraken2_argv(
                    exe.ctx.extra["first_kraken_db"],
                    threads,
                    p.inputs["r1"],
                    p.inputs["r2"],
                    work / "first.kreport",
                    per_read,
                ),
                log_name="kraken2_first",
            )
        family = frozenset(
            str(n.taxid) for n in subtree(read_taxo_k2d(p.inputs["first_taxo_k2d"]), sw.FAMILY_TAXID)
        )
        ids = sw.family_read_ids(per_read, family)
        sub1, sub2 = work / "myco_R1.fastq.gz", work / "myco_R2.fastq.gz"
        pairs, mean_len = sw.subset_pairs(p.inputs["r1"], p.inputs["r2"], ids, sub1, sub2)
        info = {
            "sample_id": exe.sample,
            "first_per_read": p.params["first_per_read"],
            "family_taxid": str(sw.FAMILY_TAXID),
            "family_read_pairs": str(pairs),
            "mean_read_length": f"{mean_len:.2f}",
            "bracken_read_length": "-",
            "status": "NO_READS",
            "gma_sdb_version": sdb.version,
        }
        bracken_text = "\t".join(v1files.BRACKEN_HEADER) + "\n"
        if pairs:
            length = sw.bracken_length(mean_len, sdb.bracken_lengths)
            info["bracken_read_length"] = str(length)
            rep = work / "sdb.kreport"
            exe.run_tool(
                sw.kraken2_argv(sdb.kraken2_db, threads, sub1, sub2, rep, "/dev/null"), log_name="kraken2_sdb"
            )
            out = work / "sdb.bracken"
            try:
                exe.run_tool(
                    [
                        "bracken",
                        "-d",
                        str(sdb.bracken_dir),
                        "-i",
                        str(rep),
                        "-o",
                        str(out),
                        "-r",
                        str(length),
                        "-l",
                        "S",
                        "-t",
                        str(p.params["species.sdb_bracken_threshold"]),
                    ],
                    log_name="bracken_sdb",
                )
                v1files.parse_bracken(out)
                bracken_text = out.read_text(encoding="utf-8")
                info["status"] = "OK"
            except (ToolError, InputError) as exc:
                info["status"] = f"BRACKEN_FAILED ({type(exc).__name__})"
        exe.write_output("reads", fields_text(info))
        exe.write_output("bracken", bracken_text)
        shutil.rmtree(work)


def bracken_species(
    path: Path, sdb: Sdb, mtbc_taxids: frozenset[str] = frozenset()
) -> list[tuple[str, float]]:
    """(canonical species, fraction) of a gma_sdb Bracken table, largest first; rows of the MTBC subtree are
    one entry 'Mycobacterium tuberculosis complex' (§91)."""
    text = path.read_text(encoding="utf-8").splitlines()
    if len(text) <= 1:
        return []
    rows = v1files.parse_bracken(path)
    agg: Counter = Counter()
    for r in rows:
        agg[MTBC_CALL if str(r.taxonomy_id) in mtbc_taxids else sdb.canonical(r.name)] += r.fraction
    return sorted(agg.items(), key=lambda x: (-x[1], x[0]))


class SpeciesLociStage(Stage):
    """Locus judgement and the locus category (panels: every sample; WGS: second round)."""

    name = "species_loci"
    version = (  # 2: intersection rules; 3: single-locus support at group level; 4: MTBC entry; 5: display
        "8"      # names; 6: v2.1 notes V21-08 (Hyb group-level call: WGS recommended), V21-10 (one-locus D);
    )            # 7: v2.1 not-in-database rule (species.not_in_database_rule), Species_confidence;
    #              8: v2.2 3.4 WGS: field not_in_database_note (only when the rule gives a note; call as v2.1)
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        if (r := _base_reason(ctx, sample)) is not None:
            return r
        if ctx.assay == "WGS":
            return wgs_round2_reason(ctx, sample)
        return None

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        sdb = _sdb(ctx)
        r1, r2 = _fastq(ctx, sample)
        params = ctx.config.subset([*PARAMS_LOCI, "run.threads"])
        params["assay"] = ctx.assay
        params["loci"] = sl.loci_for(sdb, ctx.assay)
        tools = {t: ctx.extra["tool_pins"][t] for t in ("minimap2", "samtools", "blastn")}
        return StagePlan(
            inputs={"r1": r1, "r2": r2, **_sdb_inputs(sdb)},
            params=params,
            tools=tools,
            outputs={
                k: rel(sample, k)
                for k in ("loci", "locus_reads", "locus_identity", "locus_mixture", "locus_call")
            },
        )

    def execute(self, exe: StageExecution) -> None:
        p, sdb, assay = exe.plan, _sdb(exe.ctx), exe.ctx.assay
        work = _work(exe, "species_loci")

        def run(argv: list[str], log_name: str, stdout: Path | None) -> None:
            exe.run_tool(argv, log_name=log_name, stdout_path=stdout)

        results, asg = sl.locus_results(
            sdb, assay, p.inputs["r1"], p.inputs["r2"], work, int(p.params["run.threads"]), run, p.params
        )
        res = sc.locus_category(sdb, assay, results, p.params)
        if res.category == "A":
            call_sp = {res.call}
        elif res.category == "B":
            call_sp = set(next((g.members for g in sdb.groups if g.group_id == res.group), {res.call}))
        else:  # no species call: the dominant species of the loci are the main organism, not a mixture
            call_sp = {r.dominant for r in results if r.dominant}
        mix, second = sc.panel_mixture(results, call_sp, p.params, _mtbc(exe.ctx)[1], sdb.display_alias)
        votes = sc.subspecies_votes(sdb, assay, results)
        erm, func = (
            sl.erm41_state(results, sdb.alleles, p.params["species.erm41_min_pairs"])
            if assay == "WGS"
            else ("-", "-")
        )
        exe.write_output("loci", _tsv_text(sl.LOCUS_COLUMNS, sl.locus_rows(results)))
        exe.write_output(
            "locus_reads", _tsv_text(["locus", "bucket", "read_pairs", "fraction"], sl.read_rows(results))
        )
        exe.write_output(
            "locus_identity",
            _tsv_text(
                ["locus", "rank", "species", "allele", "identity", "aligned_ratio"], sl.identity_rows(results)
            ),
        )
        exe.write_output("locus_mixture", _tsv_text(MIX_COLS, mix))
        fields = {
            "sample_id": exe.sample,
            "read_pairs_with_hits": str(asg.pairs_total),
            "locus_call": res.call,
            "locus_category": res.category,
            "locus_group": res.group,
            "evidence": res.evidence,
            "notes": ";".join(res.notes) or "-",
            "panel_second": second,
            "subspecies_votes": sc.votes_text(votes),
            "erm41_state": erm,
            "erm41_function": func,
            "locus_confidence": res.confidence,
            "gma_sdb_version": sdb.version,
        }
        if res.not_in_database:  # v2.2 3.4 (WGS, rule on): the file of the rule off is unchanged
            fields["not_in_database_note"] = res.not_in_database
        exe.write_output("locus_call", fields_text(fields))
        shutil.rmtree(work)


class SpeciesAniStage(Stage):
    """WGS (c): ANI of a non-MTBC sample with a dominant species or group (§91 A1)."""

    name = "species_ani"
    version = "2"  # 2: entry by species or group share (§91 A1); best reference per taxon label, top 10
    scope = "sample"
    resource_class = "ani"  # run.ani_max_parallel (§95 R1): concurrency only, not in the stage key

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        if (r := _base_reason(ctx, sample)) is not None:
            return r
        if ctx.assay != "WGS":
            return "WGS only"
        if not ctx.config.value("species.ani_enabled"):
            return "species.ani_enabled false"
        if _call(ctx, sample).mtbc_gate == GATE_DETECTED:
            return "MTBC sample: no ANI (non-MTBC only)"
        ok, why = sc.ani_entry(
            _sdb(ctx),
            bracken_species(ctx.path(rel(sample, "sdb_bracken")), _sdb(ctx), _mtbc(ctx)[0]),
            ctx.config.value("species.ani_dominant_min_fraction"),
            ctx.config.value("species.wgs_mixture_report_from"),
        )
        return None if ok else f"{why}: no ANI"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        assert sample is not None
        sdb = _sdb(ctx)
        r1, r2 = _fastq(ctx, sample)
        params = ctx.config.subset([*PARAMS_ANI, "run.threads"])
        params["references"] = sorted(r["ref_id"] for r in sdb.references if r["ani_use"] == "yes")
        return StagePlan(
            inputs={
                "r1": r1,
                "r2": r2,
                **_sdb_inputs(sdb),
                "sdb_bracken": ctx.path(rel(sample, "sdb_bracken")),
            },
            params=params,
            tools={t: ctx.extra["tool_pins"][t] for t in ("skesa", "skani")},
            outputs={"ani": rel(sample, "ani")},
        )

    def execute(self, exe: StageExecution) -> None:
        p, sdb = exe.plan, _sdb(exe.ctx)
        cache = exe.ctx.outdir / "cache" / "species_ani" / exe.sample
        key_obj = {
            "r1": exe.input_records["r1"]["sha256"],
            "r2": exe.input_records["r2"]["sha256"],
            "gma_sdb_manifest": exe.input_records["gma_sdb_manifest"]["sha256"],
            "tools": dict(p.tools),
            "threads": p.params["run.threads"],
            "memory_gb": p.params["species.skesa_memory_gb"],
        }
        key = hashlib.sha256(json.dumps(key_obj, sort_keys=True).encode()).hexdigest()
        refs = {Path(r["genome_path"]).name: r for r in sdb.references if r["ani_use"] == "yes"}
        skani_out = cache / "skani.tsv"
        if not (
            (cache / "key.txt").is_file()
            and (cache / "key.txt").read_text().strip() == key
            and skani_out.is_file()
        ):
            shutil.rmtree(cache, ignore_errors=True)
            cache.mkdir(parents=True)
            contigs = cache / "contigs.fa"
            threads = int(p.params["run.threads"])
            exe.run_tool(
                sw.skesa_argv(
                    p.inputs["r1"], p.inputs["r2"], threads, int(p.params["species.skesa_memory_gb"]), contigs
                ),
                log_name="skesa",
            )
            write_text_atomic(cache / "assembly_stats.tsv", fields_text(sw.assembly_stats(contigs)))
            reflist = cache / "references.txt"
            reflist.write_text("".join(f"{sdb.file(refs[n]['genome_path'])}\n" for n in sorted(refs)))
            exe.run_tool(sw.skani_argv(contigs, reflist, threads, skani_out), log_name="skani")
            (cache / "key.txt").write_text(key + "\n")
        rows = sc.best_per_label(sw.parse_skani(skani_out, refs), 10)
        exe.write_output("ani", _tsv_text(ANI_COLS, rows))


class SpeciesCallStage(Stage):
    """Final species fields of every sample (category E for the MTBC gate; §89 WGS final call)."""

    name = "species_call"
    # 2: Bracken synonyms; 3: ANI margin; 4: MTBC entry; 5: Amp policy, erm41; 6: display names, limitations;
    # 7: the mixed-lineage note moved to the lineage stage (§92 draft output rule 4); 8: note and limitation
    # of locus-only A calls (§93-1); 9: v2.1 hierarchical species report (Species_level, _level_score,
    # _candidates; species.hierarchy); 10: v2.1 H1 mixed infection tier; 11: H1 option 2 scope note; 12: H1
    # tier from the competitive alignment (PI 11-30); 13: v2.2 <s>.species_levels.tsv (level scores for the
    # report; the other outputs unchanged); 14: v2.2 registration 3.4 WGS not-in-database rule; 15: v2.2 3.1
    # run_qc result in the final call (Hyb, run_qc on)
    version = "15"
    scope = "sample"

    def not_applicable(self, ctx: RunContext, sample: str | None) -> str | None:
        return _base_reason(ctx, sample)

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        from .coinfection_stages import tier_input
        assert sample is not None
        sdb = _sdb(ctx)
        inputs = {"species_call": ctx.path(f"8_Kraken2/{sample}.species_call.tsv"), **_sdb_inputs(sdb),
                  **tier_input(ctx, sample)}
        for kind in (
            "locus_call",
            "loci",
            "locus_reads",
            "locus_identity",
            "locus_mixture",
            "sdb_reads",
            "sdb_bracken",
            "ani",
        ):
            path = ctx.path(rel(sample, kind))
            stage = {
                "locus_call": "species_loci",
                "loci": "species_loci",
                "locus_reads": "species_loci",
                "locus_identity": "species_loci",
                "locus_mixture": "species_loci",
                "sdb_reads": "species_reads",
                "sdb_bracken": "species_reads",
                "ani": "species_ani",
            }[kind]
            if _stage_completed(ctx, stage, sample):
                inputs[kind] = path
        params = ctx.config.subset(PARAMS_CALL)
        params["assay"] = ctx.assay
        return StagePlan(
            inputs=inputs,
            params=params,
            tools={},
            outputs={
                "species": rel(sample, "species"),
                "detail": rel(sample, "species_detail"),
                "levels": rel(sample, "species_levels"),
                "limitations": rel(sample, "limitations"),
            },
        )

    def execute(self, exe: StageExecution) -> None:
        from .coinfection_stages import call_from_inputs
        p, sdb, assay = exe.plan, _sdb(exe.ctx), exe.ctx.assay
        gate = call_from_inputs(p.inputs["species_call"], p.inputs.get("coinfection"), p.inputs.get("run_qc"))
        loc = read_fields(p.inputs["locus_call"]) if "locus_call" in p.inputs else None
        ani_rows = _read_tsv(p.inputs["ani"]) if "ani" in p.inputs else None
        mtbc_taxids, mtbc_parts = _mtbc(exe.ctx)
        br = bracken_species(p.inputs["sdb_bracken"], sdb, mtbc_taxids) if "sdb_bracken" in p.inputs else None
        br_entry = br  # the rows SpeciesAniStage decides the ANI entry from (before the display entries)
        if br is not None and sdb.display_alias:  # taxa of limitation_note groups: one display entry
            agg: Counter = Counter()
            for name, f in br:
                agg[sdb.display_alias.get(species_part(name), name)] += f
            br = sorted(agg.items(), key=lambda x: (-x[1], x[0]))
        out = sc.SpeciesCallResult()
        if loc is not None:
            out.call, out.category, out.group = loc["locus_call"], loc["locus_category"], loc["locus_group"]
            out.evidence = loc["evidence"]
            out.notes = [x for x in loc["notes"].split(";") if x and x != "-"]
            out.erm41, out.erm41_function = loc["erm41_state"], loc["erm41_function"]
            out.confidence = loc.get("locus_confidence", "-")
        mixture: list[dict[str, str]] = []
        hier: hierarchy.Hierarchy | None = None
        mixed_h1 = gate.coinfection_status == MIXED_SUSPECTED  # v2.1 H1: NTM rank 1, MTBC rank 2, DR runs
        if gate.mtbc_gate == GATE_DETECTED and not mixed_h1:
            out.call, out.category, out.group = MTBC_CALL, "E", "MTBC"
            out.notes = []
            out.confidence = "-"
            out.ani = "-"
            out.erm41 = out.erm41_function = "-"
            if assay == "WGS" and br is not None:
                mixture, out.second = sc.wgs_mixture(br, {MTBC_CALL}, p.params, mtbc_parts)
            elif loc is not None:  # the MTBC entry is not a mixture of an MTBC sample (§91)
                mixture = _read_tsv(p.inputs["locus_mixture"])
                mixture = [
                    m
                    for m in mixture
                    if m["species"] != MTBC_CALL and species_part(m["species"]) not in mtbc_parts
                ]
                out.second = _second_text(mixture)
        else:
            if assay == "WGS":
                if ani_rows is not None:
                    out = sc.wgs_final(sdb, out, ani_rows, p.params)
                elif (loc is not None and br_entry is not None and gate.mtbc_gate != GATE_DETECTED
                      and p.params["species.ani_enabled"] and p.params["species.not_in_database_rule"]):
                    entry_ok, _ = sc.ani_entry(sdb, br_entry, p.params["species.ani_dominant_min_fraction"],
                                               p.params["species.wgs_mixture_report_from"])
                    sc.wgs_not_in_database(out, loc.get("not_in_database_note", ""), entry_ok, p.params)
                if br is not None:
                    call_sp = _call_species(sdb, out)
                    if out.category not in ("A", "B") and br:  # no species call: the top species is the
                        call_sp = {br[0][0]}  # main organism, not a mixture
                    call_sp |= {sdb.display_alias.get(species_part(x), x) for x in call_sp}
                    mixture, out.second = sc.wgs_mixture(br, call_sp, p.params, mtbc_parts)
            elif loc is not None:
                mixture = _read_tsv(p.inputs["locus_mixture"])
                out.second = loc["panel_second"]
                if "loci" in p.inputs:  # v2.1 hierarchical species report (panels)
                    hier = hierarchy.build(
                        _read_tsv(p.inputs["loci"]), _read_tsv(p.inputs["locus_identity"]),
                        _read_tsv(p.inputs["locus_reads"]), sdb, assay, out.call, out.category, out.group,
                        {lv: p.params[f"species.hierarchy_criteria_{lv}"] for lv in hierarchy.LEVELS})
                    out.call, out.category, out.group = hier.call, hier.category, hier.group
                    if hier.note:
                        out.notes.append(hier.note)
            if loc is not None:
                sc.abscessus_subspecies(
                    sdb,
                    assay,
                    out,
                    sc.parse_votes(loc["subspecies_votes"]),
                    bool(p.params["species.report_abscessus_subspecies_panel"]),
                    ani_rows,
                    float(p.params["species.ani_abscessus_subspecies_min"]),
                )
            ab = sc.abscessus_group(sdb, assay)
            in_ab = ab is not None and (
                species_part(out.call) in {species_part(m) for m in ab.members} or out.group == ab.group_id
            )
            if not in_ab:
                out.erm41 = out.erm41_function = "-"  # erm(41) is reported for the M. abscessus group only
        if mixed_h1:  # v2.1 H1: the MTBC is the second organism; DR is judged
            out.second = (f"{MTBC_CALL} (rank 2, MTBC reads {gate.mtbc_reads})"  # PI 11-30: tier from r, L
                          if gate.competitive_ratio == "-" else f"{MTBC_CALL} (rank 2, {ratio_text(gate)})")
        h1 = h1_note(gate, bool(p.params["coinfection.mtbc_only_reads"]),  # which reads (H1 option 2 scope)
                     float(p.params["coinfection.competitive_min_ntm_fraction"]))
        if h1 is not None:
            out.notes.append(h1)
        locus_only: list[dict[str, str]] = []
        if loc is not None and gate.mtbc_gate != GATE_DETECTED:  # §93-1: A from loci only (not ANI)
            loc_notes = [x for x in loc["notes"].split(";") if x and x != "-"]
            if sc.locus_only_a(loc["locus_category"], loc_notes, out, ani_rows if assay == "WGS" else None,
                               p.params):
                out.notes.append(sc.LOCUS_ONLY_NOTE)
                locus_only = sc.single_reference_rows(sdb, species_part(out.call))
        if assay == "Amp":
            sc.amp_report_policy(sdb, out, gate.mtbc_gate == GATE_DETECTED)
        sc.apply_display(out, sdb.display_alias)  # PI decision 2026-11-23: result columns
        exe.write_output("limitations", _tsv_text(["Topic", "Limitation"],
                                                  sc.limitation_rows(sdb, out) + locus_only))
        f = out.fields()
        f.update(hier.columns() if hier is not None else
                 {"Species_level": "-", "Species_level_score": "-", "Species_candidates": "-"})
        f["sample_id"] = exe.sample
        f["mtbc_gate"] = gate.mtbc_gate
        f["gma_sdb_version"] = sdb.version
        exe.write_output(
            "species",
            fields_text({"sample_id": exe.sample, **{k: v for k, v in f.items() if k != "sample_id"}}),
        )
        detail = []
        for kind, cols in (
            ("locus_reads", ["locus", "bucket", "read_pairs", "fraction"]),
            ("locus_identity", ["locus", "rank", "species", "allele", "identity", "aligned_ratio"]),
            ("ani", ANI_COLS),
        ):
            if kind in p.inputs:
                for r in _read_tsv(p.inputs[kind]):
                    detail.append(
                        {
                            "section": kind,
                            "key": ";".join(r[c] for c in cols[:2]),
                            "value": ";".join(f"{c}={r[c]}" for c in cols[2:]),
                        }
                    )
        for m in mixture:
            detail.append(
                {
                    "section": "mixture",
                    "key": m["species"],
                    "value": f"level={m['level']};loci={m['loci']};ntc={m['ntc']}",
                }
            )
        exe.write_output("detail", _tsv_text(["section", "key", "value"], detail))
        crit = {lv: p.params[f"species.hierarchy_criteria_{lv}"] for lv in hierarchy.LEVELS}
        exe.write_output("levels", _tsv_text(hierarchy.LEVEL_COLUMNS,
                                             hier.level_rows(crit) if hier is not None else []))


class LimitationsStage(Stage):
    """<batch>.limitations.tsv: the limitation rows of every sample (Sample, Topic, Limitation; PI decision
    2026-11-23: limitations are not result columns, they go to the report's separate paragraph)."""

    name = "limitations"
    version = "1"
    scope = "batch"

    def plan(self, ctx: RunContext, sample: str | None) -> StagePlan:
        inputs = {
            sid: ctx.path(rel(sid, "limitations"))
            for sid in ctx.sheet.sample_ids
            if _stage_completed(ctx, "species_call", sid)
        }
        return StagePlan(
            inputs=inputs, params={}, tools={}, outputs={"table": f"{ctx.extra['batch']}.limitations.tsv"}
        )

    def execute(self, exe: StageExecution) -> None:
        lines = ["Sample\tTopic\tLimitation"]
        for sid in sorted(exe.plan.inputs):
            body = exe.plan.inputs[sid].read_text(encoding="utf-8").splitlines()
            if not body or body[0] != "Topic\tLimitation":
                raise InputError(f"unexpected header in {exe.plan.inputs[sid]}")
            lines += [f"{sid}\t{ln}" for ln in body[1:]]
        exe.write_output("table", "\n".join(lines) + "\n")


def _second_text(mixture: list[dict[str, str]]) -> str:
    if not mixture:
        return "-"
    x = mixture[0]
    return f"{x['species']} ({x['level']})"


def _call_species(sdb: Sdb, out: sc.SpeciesCallResult) -> set[str]:
    base = out.call.split(" subsp. ")[0]
    if out.group != "-":
        g = next((g for g in sdb.groups if g.group_id == out.group), None)
        if g is not None:
            return set(g.members)
    return {base}


def _stage_completed(ctx: RunContext, stage: str, sample: str) -> bool:
    path = ctx.stage_manifest_path(stage, sample)
    if not path.is_file():
        return False
    return json.loads(path.read_text(encoding="utf-8")).get("status") == "completed"


def species_fields(path: Path) -> dict[str, str]:
    return read_kv(
        path,
        [
            "sample_id",
            *SPECIES_FIELDS,
            "abscessus_subspecies_candidate",
            "abscessus_subspecies_evidence",
            "erm41_state",
            "erm41_function",
            "Species_confidence",
            "Species_level",
            "Species_level_score",
            "Species_candidates",
            "mtbc_gate",
            "gma_sdb_version",
        ],
    )
