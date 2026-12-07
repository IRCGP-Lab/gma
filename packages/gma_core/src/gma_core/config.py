"""Parameter definitions, layered configuration and the resolved configuration.

Precedence (DECISIONS §78 draft), lowest to highest:
    assay_default  engine definition default, replaced by the assay profile value
    gma_rdb        interpretation defaults from gma_rdb rules/interpretation_params.tsv
    config_file    user TOML file (--config)
    cli            command-line options (--set KEY=VALUE, --threads, --jobs, --mode)

A parameter with user_overridable = false cannot be set in the config file or
on the command line; any attempt fails (DECISIONS §74, §75). Unknown keys fail.
The resolved configuration is written as JSON with sorted keys and a fixed
representation, so equal inputs give byte-identical files.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import tomllib
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .errors import ConfigError, ResourceError

TYPES = ("int", "float", "str", "bool", "list[str]")
LAYERS = ("assay_default", "gma_rdb", "config_file", "cli")
RESOLVED_SCHEMA = "gma.resolved_config.v1"

@dataclass(frozen=True)
class ParamDef:
    """Definition of one parameter."""

    name: str
    type: str
    default: Any
    unit: str
    origin: str
    user_overridable: bool
    description: str = ""
    choices: tuple[str, ...] = ()
    minimum: float | None = None
    maximum: float | None = None

    def __post_init__(self) -> None:
        if self.type not in TYPES:
            raise ConfigError(f"parameter {self.name}: unknown type {self.type!r}")


_COINFECTION_PANEL = (  # species.competitive.PANEL_DEFAULT (no import cycle)
    "Mycobacterium avium", "Mycobacterium intracellulare", "Mycobacterium abscessus",
    "Mycobacterium kansasii", "Mycobacterium gordonae", "Mycobacterium paragordonae", "Mycobacterium xenopi",
    "Mycobacterium fortuitum", "Mycobacterium malmoense", "Mycobacterium simiae", "Mycobacterium szulgai",
    "Mycobacterium algericum", "Mycobacterium arupense", "Mycobacterium attenuatum",
    "Mycobacterium basiliense", "Mycobacterium chelonae", "Mycobacterium colombiense",
    "Mycobacterium decipiens", "Mycobacterium lacus",
    "Mycobacterium lentiflavum", "Mycobacterium mageritense", "Mycobacterium nivoides",
    "Mycobacterium pseudoshottsii", "Mycobacterium riyadhense", "Mycobacterium senegalense",
    "Mycobacterium septicum", "Mycobacterium shinjukuense", "Mycobacterium simulans",
    "Mycobacterium spongiae", "Mycobacterium toneyamaense",
)

# Parameters that change only the order of execution and the resources (outputs byte-identical: determinism
# gate settings A-D; Kraken2 memory mapping: kraken2_mmap_v1; ANI limit: §95 A-3).
SCHEDULING_PARAMETERS = frozenset({
    "run.threads", "run.jobs", "run.max_threads", "run.kraken2_max_parallel", "run.ani_max_parallel",
    "run.memory_limit_gb", "run.min_free_disk_gb", "timing.enabled", "kraken2.memory_mapping",
    "run.spotyping_prefix",  # where the pinned environment is installed; accepted only with the pinned lock
})

# Engine parameters. Defaults equal the v1 behaviour unless stated otherwise.
ENGINE_PARAMETERS: tuple[ParamDef, ...] = (
    ParamDef(
        "run.threads", "int", 0, "threads per sample; 0 = automatic", "engine", True,
        "Threads per sample for external tools. 0 = automatic: at start, min(16, thread cap / "
        "(chunks x jobs)), at least 1. A value given by the user is refused only when jobs x threads "
        "exceeds the thread cap.", minimum=0,
    ),
    ParamDef(
        "run.jobs", "int", 1, "samples in parallel", "engine", True,
        "Samples processed in parallel (v1 --jobs, default 1).", minimum=1,
    ),
    ParamDef(
        "run.max_threads", "int", 0, "threads (run.jobs x run.threads); 0 = automatic",
        "engine", True,
        "Thread cap of the run (DECISIONS §82): run.jobs x run.threads must not exceed it. "
        "0 = at start, min(70% of logical CPUs, logical CPUs - 1-minute load average - 20% of "
        "logical CPUs).", minimum=0,
    ),
    ParamDef(
        "run.kraken2_max_parallel", "int", 4, "Kraken2 processes at a time", "engine", True,
        "Stage concurrency of Kraken2 (DECISIONS §82); further limited by memory when "
        "kraken2.memory_mapping is false (each process loads the database index).", minimum=1,
    ),
    ParamDef(
        "run.ani_max_parallel", "int", 0, "ANI stages at a time; 0 = automatic", "engine", True,
        "Stage concurrency of the WGS species ANI stage (skani; §95 R1): the order of the stages only, "
        "results unchanged. 0 = automatic: run.jobs, limited by the memory budget at 16 GB per ANI stage "
        "(development set maximum 12.3 GB, §95).", minimum=0,
    ),
    ParamDef(
        "run.memory_limit_gb", "float", 0.0, "GB; 0 = available memory at start", "engine", True,
        "Memory budget of memory-heavy stages (DECISIONS §82): Kraken2 processes without "
        "memory mapping are limited to budget / index size.", minimum=0.0,
    ),
    ParamDef(
        "run.min_free_disk_gb", "float", 50.0, "GB free on the output file system", "engine",
        True, "The run does not start with less free space in the output folder (DECISIONS §82).",
        minimum=0.0,
    ),
    ParamDef(
        "run.spotyping_prefix", "str", "", "folder; empty = $GMA_V2_SPOTYPING_PREFIX, else engine default",
        "engine", True,
        "Location of the pinned SpoTyping environment that run uses for WGS and Hyb (spoligotype). "
        "Empty: the environment variable GMA_V2_SPOTYPING_PREFIX, else the laboratory installation. "
        "The environment is accepted only when its conda-meta lock table has the pinned SHA-256, so the "
        "location does not change results.",
    ),
    ParamDef(
        "f13_option_d.enabled", "bool", False, "true | false", "engine", True,
        "F13 option D (§85): WGS and Hyb profiles set true (default of v2.0); Amp has no recall block "
        "and interpret refuses true there. On: the v1 calling block is recalled without its DP "
        "conditions in the Group 1-2 windows (pileup stage recall); a fixed WHO Group 1-2 variant down to "
        "f13_option_d.r_min_dp is R (note 'Low depth (DP=<x>)' at or below the assay threshold) and F13 "
        "positions are assessable from f13_option_d.absence_min_dp. Structure (§84): absence_min_dp >= "
        "r_min_dp.",
    ),
    ParamDef(
        "f13_option_d.r_min_dp", "int", 10, "reads (F13 depth of the variant)", "engine", True,
        "Option D: lowest depth at which a fixed WHO Group 1-2 variant of the recall is reported R "
        "(§85: 10).", minimum=1,
    ),
    ParamDef(
        "f13_option_d.r_min_alt_fragments", "int", 4, "fragments", "engine", True,
        "Option D: alt fragments needed for an R from the recall (§85: 4).", minimum=1,
    ),
    ParamDef(
        "f13_option_d.r_min_vaf", "float", 0.75, "fraction", "engine", True,
        "Option D: VAF needed for an R from the recall (fixed variant, §85: 0.75).", minimum=0.0,
        maximum=1.0,
    ),
    ParamDef(
        "f13_option_d.absence_min_dp", "int", 10, "reads (assessable when DP >= value)", "engine", True,
        "Option D: F13 depth from which a position is assessable (core positions, Group 1 / RRDR, and "
        "the LoF gene supplement included; §85: 10).", minimum=1,
    ),
    ParamDef(
        "timing.enabled", "bool", True, "true | false", "engine", True,
        "Write provenance/timing.tsv and timing_summary.tsv (wall time, CPU incl. child processes, "
        "peak RSS per sample and stage; §84(draft)). Not part of the determined outputs.",
    ),
    ParamDef(
        "kraken2.memory_mapping", "bool", True, "true | false", "engine", True,
        "Kraken2 --memory-mapping (DECISIONS §82: default on; output byte-identical to off on "
        "the development samples).",
    ),
    ParamDef(
        "species.kraken2_db", "str", "", "database name", "engine", False,
        "Kraken2/Bracken database of the assay (v1 runtime database; DECISIONS §41 R4). Selects "
        "the pinned MTBC taxid list (§79). Set by the assay profile.",
    ),
    ParamDef(
        "species.mtbc_root_taxid", "int", 77643, "NCBI taxid", "engine", False,
        "MTBC gate: Bracken rows whose taxonomy ID lies in the subtree of this taxid of the "
        "database (pinned list) are summed (DECISIONS §79).",
    ),
    ParamDef(
        "species.mtbc_gate_min_fraction", "float", 0.1, "fraction_total_reads (sum, >=)",
        "engine", True,
        "MTBC gate: resistance analysis runs when the summed fraction is >= this value "
        "(v1 MTBC_CUTOFF; DECISIONS §79: user-overridable).", minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "species.mtbc_gate_min_reads", "float", 0.0, "reads (summed Bracken new_est_reads of MTBC, >=)",
        "engine", True,
        "MTBC gate, v2.1 E1: the summed Bracken new_est_reads of the MTBC rows must also reach this "
        "value (0 = no minimum, the v2.0 gate). Assay profile values (PI 11-30, registration document 5.1): "
        "WGS 14473, Hyb and Amp in their profiles; a fractional value (24.24) means reads >= that value.",
        minimum=0.0,
    ),
    ParamDef(
        "qc.amp_amplicon_min_median_depth", "int", 0, "reads (median depth of an amplicon insert)", "engine",
        True, "v2.1 E2: Amp amplicons whose insert median depth (primer-clipped pileup) reaches this value "
        "count as passing (5_QC/<s>.amplicon_depth.tsv, Amplicon_pass_rate); 0 = not counted (v2.0). Value "
        "from the development evaluation and the PI.", minimum=0,
    ),
    ParamDef(
        "qc.amp_min_amplicon_pass_rate", "float", 0.0, "% of amplicons", "engine", True,
        "v2.1 E2: Amp QC_Status FAIL when Amplicon_pass_rate is below this value (0 = no amplicon criterion, "
        "v2.0). Value from the development evaluation and the PI.", minimum=0.0, maximum=100.0,
    ),
    ParamDef(
        "coinfection.ntm_reference_species", "list[str]", list(_COINFECTION_PANEL), "gma_sdb species",
        "engine", True,
        "v2.1 H1 option 2: NTM species whose gma_sdb genome joins H37Rv in the competitive alignment of a "
        "mixed-infection sample (PI 11-29: MAC, MABC, M. kansasii, M. gordonae / paragordonae, M. xenopi, "
        "M. fortuitum and others). Names as gma_sdb species (no synonyms, no MTBC species); per species the "
        "row without a subspecies, else the nominate subspecies, then type, assembly level, not fragmented, "
        "fewer contigs, ref_id (PI 11-29 pm 3).",
    ),
    ParamDef(
        "coinfection.mtbc_only_reads", "bool", True, "true | false", "engine", True,
        "v2.1 H1: resistance of a mixed-infection sample from its MTBC-specific reads (competitive "
        "alignment, stage coinfection_reads); false = from all reads with a note (the release fallback if "
        "the development check is not passed, PI 11-29 1-2).",
    ),
    ParamDef(
        "coinfection.competitive_min_ntm_fraction", "float", 0.0, "Bracken fraction (0-1; 0 = off)", "engine",
        True, "v2.1 H1 option 2 scope (PI 11-29 am 3 2b): > 0 also runs the competitive alignment "
        "(MTBC-only reads for the resistance stages) for a gate-passed sample outside the mixed-infection "
        "tier (MTBC rank 1) whose largest non-MTBC Bracken fraction is at or above this value; needs "
        "coinfection.mtbc_only_reads. 0 = off (the tier only). Use and value: "
        "development check, then the PI.",
        minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "coinfection.min_score_margin", "float", 0.0, "bwa AS points (fragment, H37Rv - best NTM)", "engine",
        True, "v2.1 H1 option 2: a fragment is MTBC-specific when its H37Rv score exceeds its best NTM score "
        "by more than this. Value from the development evaluation and the PI.", minimum=0.0,
    ),
    ParamDef(
        "coinfection.homologous_positions", "str", "design:ntm_homologous_positions",
        "TSV path (chrom, start, end, gene, note) or design:<name>", "engine",
        True, "v2.1: H37Rv positions homologous to NTM sequence (empty = none). Default: the "
        "combined list of 29 variants of the in-house evaluation (PI 11-30; pinned design file "
        "ntm_homologous_positions). Action by coinfection.homologous_positions_action.",
    ),
    ParamDef(
        "coinfection.trace_min_ratio", "float", 0.0, "MTBC-specific fragment ratio r (0-1)", "engine", True,
        "v2.1 H1 tier from the competitive alignment (species.coinfection_tier_basis competitive_ratio, PI "
        "11-30): MTBC trace (note, no DR call) when r = MTBC-specific / (MTBC-specific + NTM-specific) "
        "fragments >= this and L >= coinfection.tier_min_loci. Hyb profile 0.2125.",
        minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "coinfection.mixed_min_ratio", "float", 0.0, "MTBC-specific fragment ratio r (0-1)", "engine", True,
        "v2.1 H1 tier from the competitive alignment: mixed infection suspected (DR from the MTBC-specific "
        "reads) when the trace criteria hold and r >= this. Hyb profile 0.60 (PI 11-30).",
        minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "coinfection.tier_min_loci", "int", 0, "MTBC-specific loci L (rrs, rrl left out)", "engine", True,
        "v2.1 H1 tier from the competitive alignment: both tiers need at least this many target genes with "
        "an MTBC-specific fragment, rrs and rrl not counted (PI 11-30). Hyb profile 3.", minimum=0,
    ),
    ParamDef(
        "coinfection.homologous_positions_action", "str", "note", "note | mask", "engine", True,
        "v2.1 (PI 11-29 pm, §77): note = variants at the listed positions get the note 'NTM-homologous "
        "position (list)' and the H1 counts list the MTBC-specific fragments there; no judgement change. "
        "mask = those fragments leave the MTBC-only reads of H1 (judgement change; only after the "
        "registration approval).", choices=("note", "mask"),
    ),
    ParamDef(
        "variants.noise_positions", "str", "", "TSV path (chrom, start, end, gene, note)", "engine", True,
        "v2.1 (PI 11-29 pm): positions with per-position noise (list from the "
        "development evaluation; empty = none); "
        "variants there get the note 'Listed noise position'. Note only (variants.noise_positions_action).",
    ),
    ParamDef(
        "variants.noise_positions_action", "str", "note", "note", "engine", True,
        "v2.1: note only; an action that changes the judgement is decided at the registration approval.",
        choices=("note",),
    ),
    ParamDef(
        "lineage.caprae_tie_rule", "bool", True, "true | false", "engine", True,
        "v2.1 V21-01 T: a Bovis / Caprae tie decided by the Caprae marker L175 (default on); false = the "
        "v2.0 tie (lineage not determined), e.g. when the sealed second round does not meet the Caprae "
        "criterion (PI 11-29 pm).",
    ),
    ParamDef(
        "species.kraken_report_gate", "bool", True, "true | false", "engine", True,
        "v2.1 E3: without Bracken output, evaluate the MTBC gate from the Kraken2 report (MTBC clade reads / "
        "classified reads, same cutoff and read minimum; species not determined). On for every assay (PI "
        "11-29, §81 change); false = gate not evaluated (v2.0).",
    ),
    ParamDef(
        "species.coinfection_rule", "bool", False, "true | false", "engine", True,
        "v2.1 H1: tiers of a sample whose gate passes while an NTM is rank 1 in Bracken (not reported, "
        "MTBC trace without DR call, mixed infection suspected); false = the v2.0 gate.",
    ),
    ParamDef(
        "species.coinfection_tier_basis", "str", "bracken_reads", "bracken_reads | competitive_ratio",
        "engine", True, "v2.1 H1 (PI 11-30): what sets the tiers of an NTM-rank-1 sample. bracken_reads = "
        "the Bracken MTBC reads of a gate-passed sample (species.coinfection_trace_min_reads, "
        "_mixed_min_reads); "
        "competitive_ratio = option (ra): a sample whose summed MTBC fraction reaches "
        "species.coinfection_entry_min_fraction goes to the competitive alignment whatever the gate and its "
        "MTBC-specific fragment ratio and loci set the tier (coinfection.trace_min_ratio, mixed_min_ratio, "
        "tier_min_loci; the Bracken read boundaries are not used). Hyb profile competitive_ratio.",
        choices=("bracken_reads", "competitive_ratio"),
    ),
    ParamDef(
        "species.coinfection_entry_min_fraction", "float", 0.0, "Bracken MTBC fraction (sum, >=; > 0)",
        "engine", True,
        "v2.1 H1 tier from the competitive alignment: an NTM-rank-1 sample enters it when its summed MTBC "
        "fraction is > 0 and >= this, whether or not it passes the MTBC gate (fraction and read minimum). "
        "Hyb profile 0.02 (PI 11-30).", minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "species.coinfection_trace_min_reads", "int", 0, "MTBC reads (Bracken new_est_reads)", "engine", True,
        "v2.1 H1: below this the MTBC of an NTM-rank-1 sample is not reported. Value from the "
        "development evaluation and the PI.",
        minimum=0,
    ),
    ParamDef(
        "species.coinfection_mixed_min_reads", "int", 0, "MTBC reads (Bracken new_est_reads)", "engine", True,
        "v2.1 H1: from this on an NTM-rank-1 sample is 'mixed infection suspected' (DR runs); between the "
        "trace minimum and this, 'MTBC trace' without DR call. Value from the "
        "development evaluation and the PI.", minimum=0,
    ),
    ParamDef(
        "species.bracken_threshold", "int", 0, "reads (bracken -t)", "engine", True,
        "Bracken minimum reads per taxon (v1 launcher -t: WGS 0, Hyb 10, Amp 0). Applies where "
        "Bracken runs (run command); interpret reads existing v1 Bracken output and accepts only "
        "the default.", minimum=0,
    ),
    ParamDef(
        "qc.mixed_min_mtbc_fraction", "float", 0.0, "fraction (sample flagged when below)", "engine",
        True,
        "Possible mixed or contaminated sample: a sample that passed the MTBC gate is flagged when "
        "its MTBC fraction is below this value (DECISIONS §81; per-assay value from the development "
        "set, reports/mixed_flag_v1/T_RECORD.md). Flag only; calls are not changed.",
        minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "low_depth.rule", "str", "B+", "A | B | B+ | C", "engine", True,
        "Drug-level low-depth rule (DECISIONS §79, §81, F13): A = any Tier 1 position below the "
        "depth threshold; B = all positions of the B set below (some below: S with 'Partial low "
        "depth'); B+ = B, or any Group 1 / RRDR position below (§81, §84-§85); C = any B-set "
        "position below. Default B+ (§92 draft output rule 6).",
        choices=("A", "B", "B+", "C"),
    ),
    ParamDef(
        "low_depth.lof_gene_max_fraction_below", "float", 0.50, "fraction of LoF-gene positions",
        "engine", True,
        "F13 LoF gene supplement (§84, f13_lof_gene_max_fraction_below; rules B and B+): a drug is "
        "'Not assessable (low depth)' when, for one of its Group 1-2 LoF genes (gma_rdb rule rows), "
        "this fraction or more of the targeted gene-body positions is below the depth threshold; an "
        "R call stands; WGS: a LoF gene with a large deletion is left out.", minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "low_depth.primer_bed", "str", "", "path or design:<pinned design file>", "engine", True,
        "Amp effective depth (DECISIONS §81, §84(draft)): when set, bases from primer sequences are "
        "soft-clipped (samtools ampliconclip --soft-clip --both-ends) before the depth pileup of F13; "
        "variants are still detected on the unclipped BAM. 'design:amp_primers' = the pinned Amp "
        "primer BED of the assay pack (Amp default); empty = no clipping (unclipped depth, by setting only).",
    ),
    ParamDef(
        "low_depth.mpileup_max_depth", "int", 8000, "reads (bcftools mpileup -d and -L)",
        "engine", False,
        "Depth definition = v1 variant calling: bcftools mpileup -B -d N -L N with default "
        "filters (v1 launcher: WGS and Hyb 8000, Amp 100000).", minimum=1,
    ),
    ParamDef(
        "variants.codon_haplotype_min_spanning_fragments", "int", 4, "fragments over every position",
        "engine", True,
        "Same-codon variants by haplotype counting (§84(draft)): with fewer fragments covering every "
        "variant position of the codon, the SNVs are reported per position with 'Phase not "
        "resolved'.", minimum=1,
    ),
    ParamDef(
        "variants.nearby_merge_max_gap", "int", 10, "bases between neighbouring variants",
        "engine", True,
        "Nearby variants with an indel (v2.1 E4): variants of one protein-coding gene, at most this "
        "many bases apart, with at least one indel, are counted as haplotypes on the read sequence; "
        "variants on one fragment become one allele (the same fragment count rules as the codon "
        "haplotypes).", minimum=0,
    ),
    ParamDef(
        "variants.nearby_merge_max_span", "int", 30, "bases (0 = no merge)", "engine", True,
        "Nearby variants with an indel (v2.1 E4): longest chain of nearby variants, first to last "
        "reference base; 0 turns the merge off (v2.0 behaviour).", minimum=0,
    ),
    ParamDef(
        "lineage.min_markers_used", "int", 0, "marker positions (0 = no minimum)", "engine", True,
        "Lineage abstention (DECISIONS §83): 'Not determined (insufficient markers)' when fewer "
        "marker positions were compared; per-assay value = minimum of the development single-isolate "
        "MTBC samples, recorded before use (reports/lineage_threshold_v1/THRESHOLD_RECORD.md).",
        minimum=0,
    ),
    ParamDef(
        "lineage.min_main_score_gap", "float", 0.0,
        "score points (best - best of another main lineage)", "engine", True,
        "Lineage abstention (DECISIONS §83, §84): 'Not determined (ambiguous: <1st> vs <best of "
        "another main lineage>)' when the main score gap is below this value; a tie with another main "
        "lineage always abstains. Per-assay value recorded before use "
        "(reports/lineage_threshold_v2/THRESHOLD_RECORD.md).", minimum=0.0,
    ),
    ParamDef(
        "lineage.min_branch_score_gap", "float", 0.0,
        "score points (best - best candidate of another branch of the same main lineage)", "engine", True,
        "Lineage Sub_lineage (§84): lowered to the nearest common ancestor when the branch score gap "
        "is below this value or 0; candidates that are ancestors or descendants of the best are not "
        "competitors. Per-assay value recorded before use "
        "(reports/lineage_threshold_v3/THRESHOLD_RECORD.md).", minimum=0.0,
    ),
    ParamDef(
        "large_deletion.min_length", "int", 50, "consecutive positions", "engine", False,
        "Large deletion (v1 method, WGS and Hyb; Amp amplicon dropout): a run of at least this many "
        "positions with depth <= large_deletion.max_depth overlapping the gene (DECISIONS §75).",
        minimum=1,
    ),
    ParamDef(
        "large_deletion.max_depth", "int", 10, "reads (samtools depth -a)", "engine", False,
        "Large deletion: positions with depth <= this value are low (v1 method).", minimum=0,
    ),
    ParamDef(
        "large_deletion.partial_max_depth_ratio", "float", 0.1,
        "fraction of the sample median depth (region median <=)", "engine", True,
        "v2.1 (PI 11-30 pm 5): the LoF partial-deletion rule (start codon R, U in whov3 where the deletion "
        "made the drug not assessable) and its note apply to a definite deletion only: the median depth of "
        "the region (samtools depth -a) is at most this fraction of the sample median depth (5_QC sample "
        "depth: WGS the genome, Hyb the target). Other partial deletions keep the v2.0 rule.",
        minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "large_deletion.breakpoint_rule", "bool", False, "true | false", "engine", True,
        "v2.2 registration 3.2: the breakpoints of a definite partial deletion of a WHO LoF gene from split "
        "and soft-clipped reads (judge.breakpoints) decide the frame: a frameshift is R by the WHO LoF rule, "
        "an in-frame deletion U, an exact catalogue row of the resolved deletion is followed first; an "
        "unresolved deletion keeps the v2.1 result. The note gets the breakpoints. false = v2.1.",
    ),
    ParamDef(
        "large_deletion.breakpoint_window", "int", 100, "bases around each end of the low-depth region",
        "engine", True,
        "v2.2 registration 3.2: a breakpoint is looked for within this distance of each end of the low-depth "
        "region of the deletion.", minimum=1, maximum=1000,
    ),
    ParamDef(
        "large_deletion.breakpoint_min_reads", "int", 3, "fragments", "engine", True,
        "v2.2 registration 3.2: fragments (read pairs) supporting the same junction needed to resolve the "
        "deletion.", minimum=1,
    ),
    ParamDef(
        "large_deletion.breakpoint_scope", "str", "not_assessable", "not_assessable | non_r", "engine", True,
        "v2.2 registration 3.2: the drug rows the breakpoint rule judges: not_assessable = the rows the "
        "deletion made not assessable (the v2.1 range); non_r = every row with the partial-deletion note "
        "that is not R (S and U rows too).", choices=("not_assessable", "non_r"),
    ),
    ParamDef(
        "large_deletion.lineage_associated_deletions", "str", "", "'design:<name>' or empty", "engine", True,
        "v2.2 registration 3.2 (R12): pinned list of lineage-associated deletion intervals (gene, start, "
        "end); a deletion whose low-depth region ends both lie within "
        "large_deletion.lineage_associated_window of a listed interval of its gene is not used for R (note "
        "'Lineage-associated deletion: not used for R'). Empty = none (v2.1).",
    ),
    ParamDef(
        "large_deletion.lineage_associated_window", "int", 50, "bases", "engine", True,
        "v2.2 registration 3.2 (R12): the end tolerance of the lineage-associated interval match.",
        minimum=0,
    ),
    ParamDef(
        "large_deletion.depth_qc_rule", "bool", False, "true | false", "engine", True,
        "v2.2 registration 3.10: a deletion gives R (whole gene, start codon, breakpoint frameshift or "
        "catalogue row) only in a sample that passes the depth QC: WGS WHO_depth_QC PASS; Hyb target median "
        "depth >= qc.who_min_median_depth and >= 20x share >= qc.who_min_fraction_ge20x. Otherwise the drug "
        "row is 'Not assessable (low depth)' with a note (a row R by a variant stays R, the deletion leaves "
        "its evidence). false = v2.1.",
    ),
    ParamDef(
        "coinfection.ntm_allele_rule", "str", "off", "off | listed | all | all_vaf", "engine", True,
        "v2.2 registration 3.11 (WGS, Hyb): when the NTM fraction of the v1 S.braken "
        "(8_Kraken2/<s>.ntm_fraction.tsv) is >= coinfection.ntm_allele_min_fraction, a WHO Group 1-2 R "
        "variant is not used for R (U with the note 'Possible NTM-derived allele ...'): listed = at the "
        "positions of coinfection.homologous_positions; all = every such variant; all_vaf = every such "
        "variant whose VAF is <= the NTM fraction. off = v2.1.",
        choices=("off", "listed", "all", "all_vaf"),
    ),
    ParamDef(
        "coinfection.ntm_allele_min_fraction", "float", 0.02, "Bracken fraction (0-1)", "engine", True,
        "v2.2 registration 3.11: the NTM fraction from which coinfection.ntm_allele_rule applies (the H1 "
        "entry value).", minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "run_qc.lob_enabled", "bool", False, "true | false", "engine", True,
        "v2.2 registration 3.1 (Hyb): an H1 MTBC_trace / mixed sample whose MTBC-specific fragment ratio and "
        "count are both at or below the run blank (LoB x run_qc.lob_factor) is not reported (note 'MTBC "
        "signal at or below the run blank (LoB ...)'). Stage run_qc between coinfection_reads and the "
        "resistance stages.",
    ),
    ParamDef(
        "run_qc.lob_source", "str", "ntc_then_ntm", "ntc_then_ntm", "engine", True,
        "v2.2 registration 3.1: the blank samples of a run: its NTC samples (sheet column ntc yes), else its "
        "NTM-called samples without the sample itself and the samples whose MTBC signal matches a same-run "
        "genotype; LoB = the largest value of the blank samples.", choices=("ntc_then_ntm",),
    ),
    ParamDef(
        "run_qc.lob_factor", "float", 1.0, "factor (> 0)", "engine", True,
        "v2.2 registration 3.1: the LoB multiplier.", minimum=1e-9,
    ),
    ParamDef(
        "run_qc.infer_run_from_read_names", "bool", False, "true | false", "engine", True,
        "v2.2 registration 3.1: a sample without a sheet run_id gets the run from its first R1 read name "
        "(instrument:run number:flowcell). Hyb only: a configuration error for WGS and Amp (and so for the "
        "batch mode).",
    ),
    ParamDef(
        "run_qc.genotype_check", "bool", False, "true | false", "engine", True,
        "v2.2 registration 3.1 (Hyb): the MTBC-specific reads of an H1 MTBC_trace / mixed sample against the "
        "MTB samples of its run at the informative positions (SNVs of the run's MTB samples, alt fraction "
        ">= 0.9, depth >= 10, alt in some of them only); a match gets the note 'MTBC signal matches a "
        "same-run sample genotype (possible run contamination)' and no drug calls.",
    ),
    ParamDef(
        "run_qc.genotype_min_positions", "int", 20, "positions", "engine", True,
        "v2.2 registration 3.1: informative positions compared, at least.", minimum=1,
    ),
    ParamDef(
        "run_qc.genotype_min_concordance", "float", 0.95, "fraction (0-1)", "engine", True,
        "v2.2 registration 3.1: concordance of the best same-run MTB sample, at least.",
        minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "run_qc.genotype_min_margin", "float", 0.05, "fraction (0-1)", "engine", True,
        "v2.2 registration 3.1: the best concordance minus the second, at least.", minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "run_qc.identical_genotype_note", "bool", False, "true | false", "engine", True,
        "v2.2 registration 3.1: two MTB samples of a run equal at every informative position both cover "
        "(depth >= 10, at least run_qc.genotype_min_positions) get the note 'Identical genotype to another "
        "sample in the run' (calls unchanged).",
    ),
    ParamDef(
        "amp.junction_artefact_action", "str", "note", "note | exclude", "engine", True,
        "v2.2 registration 3.5 (Amp): a record with the note 'Near amplicon dropout: possible junction "
        "artefact' (v2.1 E8) is left out of the call when action = exclude and it is an SNV within "
        "amp.junction_artefact_max_distance bases of an end of the amplicon dropout region with at least "
        "amp.junction_artefact_min_softclip_fraction of its alt reads soft-clipped; the record stays in "
        "variants.tsv (Reported No) with the note 'Excluded from the call: junction artefact'. note = v2.1.",
        choices=("note", "exclude"),
    ),
    ParamDef(
        "amp.junction_artefact_max_distance", "int", 20, "bases", "engine", True,
        "v2.2 registration 3.5: largest distance of the SNV from an end of the amplicon dropout region.",
        minimum=0,
    ),
    ParamDef(
        "amp.junction_artefact_min_softclip_fraction", "float", 0.8, "fraction (0-1, >=)", "engine", True,
        "v2.2 registration 3.5: smallest share of soft-clipped reads among the alt reads of the SNV (reads "
        "of the evidence criteria: judge.evidence).", minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "qc.min_q30_reads_rate_filtered", "float", 80.0, "percent (strictly greater)", "engine",
        True, "QC_Status PASS needs Q30_reads_rate_filtered > value (v1 judge_wgs_qc).",
        minimum=0.0, maximum=100.0,
    ),
    ParamDef(
        "qc.min_coverage_depth", "float", 30.0, "x (strictly greater)", "engine", True,
        "QC_Status PASS needs Coverage_depth > value (v1 judge_wgs_qc).", minimum=0.0,
    ),
    ParamDef(
        "qc.who_min_median_depth", "float", 15.0, "x (>=)", "engine", True,
        "WGS sample depth QC (§85; WHO catalogue v3 Annex A): PASS needs the median depth over the "
        "reference >= value (bcftools mpileup depth of the variant-calling BAM). Flag only.",
        minimum=0.0,
    ),
    ParamDef(
        "qc.who_min_fraction_ge20x", "float", 0.95, "fraction of reference positions with depth >= 20",
        "engine", True,
        "WGS sample depth QC (§85): PASS also needs this share of the reference positions at depth "
        ">= 20. Flag only.", minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "qc.wgs_depth_warning_median", "float", 0.0, "x (median below this: warning)", "engine", True,
        "v2.1 (PI 11-30 pm 5): WGS sample with the WHO depth QC PASS and a median depth below this value "
        "gets the summary Note 'Sample depth below <x>x: minority variants (VAF <h>) and partial deletions "
        "may be missed' (h = the heteroresistance lower bound). Note only, calls unchanged; a FAIL sample "
        "keeps only its FAIL note. 0 = off (Hyb, Amp); WGS profile 50.", minimum=0.0,
    ),
    ParamDef(
        "qc.min_species_fraction", "float", 50.0, "percent (strictly greater)", "engine", True,
        "QC_Status PASS needs Species_Fraction > value (v1 judge_wgs_qc).",
        minimum=0.0, maximum=100.0,
    ),
    # Species identification with gma_sdb (DECISIONS §87-§89; locus thresholds come from
    # gma_sdb loci/loci_definition.tsv, not from these parameters)
    ParamDef(
        "species.enabled", "bool", True, "true | false", "engine", True,
        "Species identification with the pinned gma_sdb (§87-§89; stages species_reads, species_loci, "
        "species_ani, species_call). false: the stages do not apply and the species summary columns are "
        "N/A (listed in run_manifest.json not_applicable_columns).",
    ),
    ParamDef(
        "species.read_min_aligned_fraction", "float", 0.8, "fraction of the read", "engine", True,
        "Locus judgement: a mate alignment to a locus allele counts when it covers at least this share "
        "of the read (design detail, step 10).", minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "species.read_min_identity", "float", 0.9, "1 - NM / aligned columns", "engine", True,
        "Locus judgement: a mate alignment counts when its identity is at least this value (keeps reads "
        "of other genera out of the locus counts; design detail, step 10).", minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "species.align_max_secondary", "int", 200, "alignments (minimap2 -N)", "engine", True,
        "Competitive alignment: secondary alignments kept per read, so equal best alleles are seen.",
        minimum=1,
    ),
    ParamDef(
        "species.align_secondary_ratio", "float", 0.9, "minimap2 -p", "engine", True,
        "Competitive alignment: minimum secondary-to-primary score ratio of a kept alignment.",
        minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "species.consensus_min_depth", "int", 3, "reads (samtools consensus -d)", "engine", True,
        "Consensus of the dominant species: positions with fewer reads are not called (N).", minimum=1,
    ),
    ParamDef(
        "species.consensus_call_fraction", "float", 0.75, "fraction (samtools consensus -c)", "engine", True,
        "Consensus of the dominant species: share of the reads that must agree (simple mode).",
        minimum=0.5, maximum=1.0,
    ),
    ParamDef(
        "species.min_segment_length", "int", 30, "bases", "engine", True,
        "Consensus segments (between uncovered positions) shorter than this are not compared.", minimum=1,
    ),
    ParamDef(
        "species.min_aligned_fraction", "float", 0.90, "aligned bases / judgement region", "engine", True,
        "Locus identity is used only when the aligned length ratio in the judgement window x covered "
        "region is at least this value (§89: 0.90).", minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "species.genus_locus", "str", "rrs", "locus name", "engine", True,
        "Category C (genus level, §87): the locus whose identity range gives the genus level (CLSI rrs).",
    ),
    ParamDef(
        "species.genus_min_identity", "float", 99.0, "percent", "engine", True,
        "Category C: genus level from this identity of the genus locus (CLSI 99.0-99.9%, §87).",
        minimum=0.0, maximum=100.0,
    ),
    ParamDef(
        "species.novel_max_identity", "float", 97.0, "percent", "engine", True,
        "Category D: every assessable locus below this identity (novel species suspected, §87).",
        minimum=0.0, maximum=100.0,
    ),
    ParamDef(
        "species.wgs_round2_min_nonmtbc_fraction", "float", 0.002, "fraction of the first Bracken run",
        "engine", True,
        "WGS second round (§89) for an MTBC sample whose non-MTBC Mycobacteriaceae fraction is at least "
        "this value (default 0.2%); always for samples below the gate or without a species.",
        minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "species.sdb_bracken_threshold", "int", 0, "reads (bracken -t)", "engine", True,
        "Bracken minimum reads of the gma_sdb run (WGS second round).", minimum=0,
    ),
    ParamDef(
        "species.locus_intersection_rule", "str", "L2R", "none | L2R | L2b", "engine", True,
        "Locus intersection rule for category A (§91): the species allowed by the supporting primary loci "
        "intersect in one species and no primary locus supports another; L2R: species-level support at "
        "rpoB or hsp65 (ITS alone is not enough); L2b: species-level support at two or more primary loci. "
        "Default L2R: §91 rule selection (species development set, post hoc rule selection "
        "RULE_SELECTION_s91_v1.tsv).", choices=("none", "L2R", "L2b"),
    ),
    *[ParamDef(
        f"species.hierarchy_criteria_{level}", "str", "", "<metric><op><value>;... (empty = as v2.0)",
        "engine", True,
        f"Hierarchical species report of the panels (v2.1, PI 11-29): criteria of the {level} level, "
        "metrics loci, assessed, margin, depth, reads, support_ratio (= loci / assessed, PI 12-01) "
        "(species.hierarchy). All three levels empty: the v2.0 call (scores reported only). Values from the "
        "development calibration and the PI.",
    ) for level in ("group", "species", "subspecies")],
    ParamDef(
        "species.not_in_database_rule", "bool", False, "true | false", "engine", True,
        "v2.1 (PI 11-29): when no primary locus reaches its species threshold, report 'Mycobacterium sp.' "
        "with 'Possible species not in database (nearest group <X>)' and Species_confidence low (false: "
        "the v2.0 genus / novel species notes). WGS (v2.2 registration 3.4): the same call when the best ANI "
        "is below species.ani_hold_min (note 'Possible species not in database (nearest <species>, ANI "
        "<x>%)'), or when the ANI entry fails and no primary locus reaches its species threshold (the panel "
        "note); the hold band and every other ANI result are unchanged.",
    ),
    ParamDef(
        "species.ani_enabled", "bool", True, "true | false", "engine", True,
        "WGS ANI (§89; SKESA + skani against gma_sdb genomes with ani_use=yes).",
    ),
    ParamDef(
        "species.ani_dominant_min_fraction", "float", 0.90, "fraction of the mycobacterial reads", "engine",
        True, "ANI entry (§91 A1, non-MTBC): the top gma_sdb Bracken species has this share, or the widest "
        "group holding the top species has it together; no ANI when a species outside that group reaches "
        "species.wgs_mixture_report_from (mixture).",
        minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "species.ani_species_min", "float", 96.0, "percent (strictly greater)", "engine", True,
        "ANI above this value: that species (its group when another group member is above it too; §88).",
        minimum=0.0, maximum=100.0,
    ),
    ParamDef(
        "species.ani_species_margin_pp", "str", "0.5", "percentage points | none", "engine", True,
        "ANI species margin (§91): with a value, ANI reports a species only when the best ANI is above "
        "species.ani_species_min and every other species is at least this many percentage points lower; "
        "else the group or indistinguishable pair of the species within the margin. 'none': every species "
        "above species.ani_species_min counts (group when there are two or more). Default 0.5: §91 rule "
        "selection (species development set, post hoc rule selection "
        "RULE_SELECTION_s91_v1.tsv).",
    ),
    ParamDef(
        "species.ani_hold_min", "float", 95.0, "percent", "engine", True,
        "ANI from this value up to species.ani_species_min: hold band, locus category used; below it: "
        "novel species suspected (§88).", minimum=0.0, maximum=100.0,
    ),
    ParamDef(
        "species.ani_abscessus_subspecies_min", "float", 98.0, "percent", "engine", True,
        "M. abscessus subspecies by ANI (WGS; §88, about 98%).", minimum=0.0, maximum=100.0,
    ),
    ParamDef(
        "species.skesa_memory_gb", "int", 16, "GB (skesa --memory)", "engine", True,
        "Memory of the SKESA assembly (WGS ANI).", minimum=1,
    ),
    ParamDef(
        "species.report_abscessus_subspecies_panel", "bool", False, "true | false", "engine", True,
        "Panels: show the M. abscessus subspecies candidate in Species_call (§89: default false until "
        "the PI decides from real samples; the candidate and its evidence are always recorded).",
    ),
    ParamDef(
        "species.erm41_min_pairs", "int", 5, "read pairs", "engine", True,
        "erm(41) (WGS): fewer read pairs on the erm41 locus = absent.", minimum=1,
    ),
    ParamDef(
        "species.mixture_min_fraction", "float", 0.03, "fraction of the locus read pairs", "engine", True,
        "Panel mixture display (§87, research only): co-detection needs this share at a locus.",
        minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "species.mixture_min_reads", "int", 20, "read pairs", "engine", True,
        "Panel mixture display (§87): co-detection needs at least this many read pairs at a locus.",
        minimum=1,
    ),
    ParamDef(
        "species.mixture_min_loci", "int", 2, "independent loci", "engine", True,
        "Panel mixture display (§87): co-detection needs this many independent loci (rrs and ITS are "
        "one rrn unit).", minimum=1,
    ),
    ParamDef(
        "species.wgs_mixture_ignore_below", "float", 0.002, "gma_sdb Bracken fraction", "engine", True,
        "WGS mixture display (§87): fractions below are ignored.", minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "species.wgs_mixture_report_from", "float", 0.05, "gma_sdb Bracken fraction", "engine", True,
        "WGS mixture display (§87): from this fraction 'reported', below it 'low-level'.",
        minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "upstream.adapter_r1", "str", "", "adapter sequence", "engine", True,
        "run (D4): cutadapt -a; empty = the assay's v1 adapter (WGS, Hyb TruSeq; Amp "
        "Nextera).",
    ),
    ParamDef(
        "upstream.adapter_r2", "str", "", "adapter sequence", "engine", True,
        "run (D4): cutadapt -A; empty = the assay's v1 adapter.",
    ),
    ParamDef(
        "upstream.min_length", "int", 0, "bases", "engine", True,
        "run (D4, D21): cutadapt -m; 0 = the assay's v1 value (WGS 50, Hyb 50, Amp 150).", minimum=0,
    ),
    ParamDef(
        "upstream.filtered_fastq_fallback", "str", "none", "none | refilter | bam", "engine", True,
        "v2.2 registration 3.6 (interpret, run --from-bam): when the v1 2_Filtered_Fastq reads are missing, "
        "the stage filtered_fastq writes reads in their place for the species and H1 stages: refilter = the "
        "run trim command on the raw reads of the sheet columns fastq_r1 / fastq_r2; bam = samtools fastq "
        "from the v1 BAM (samples with a v1 BAM only). none = v2.1 (those stages stop without the v1 reads). "
        "The v2.2 assay profiles set refilter (PI 12-04 morning 2); with refilter or bam a sample that lacks "
        "what the setting reads fails the start-of-run check.",
        choices=("none", "refilter", "bam"),
    ),
    ParamDef(
        "upstream.nextseq_trim", "bool", False, "true | false", "engine", True,
        "run (D4; v1 -n): cutadapt --nextseq-trim=20 in place of -q 20 (two-colour instruments, E1).",
    ),
    ParamDef(
        "upstream.merge_adjacent_snvs", "bool", True, "true | false", "engine", True,
        "run (D4; v1 -c consequence on): adjacent SNVs of the high-confidence calls merged (v1 "
        "merge_vcf_Array).",
    ),
    ParamDef(
        "upstream.single_mpileup", "bool", False, "true | false", "engine", True,
        "run (D5): one pileup BCF for both calls of the v1 block; default false (the two v1 pileups) until "
        "byte identity with the v1 VCF is shown.",
    ),
    # v2.0.1 (§92 D4): thresholds of the v1 calling block, run only (interpret and the batch mode read v1 VCFs
    # made with the v1 values: a non-default value is refused there). Assay values in the profiles (= the v1
    # launcher values: WGS 30/30/30/0.01, Hyb 100/50/20/0.1, Amp 30/50/50/0.03; 0.75 and 4 for all).
    ParamDef(
        "upstream.call_qual_cutoff", "int", 30, "QUAL", "engine", True,
        "run (D4): high-confidence calls (bcftools call -v -c) with QUAL <= value are excluded (v1 "
        "'QUAL <= q').",
        minimum=0,
    ),
    ParamDef(
        "upstream.call_dp_cutoff", "int", 30, "reads (INFO/DP)", "engine", True,
        "run (D4): high-confidence calls with DP <= value are excluded (v1 'DP <= d1').", minimum=0,
    ),
    ParamDef(
        "upstream.call_min_alt_fraction", "float", 0.75, "alt fraction (DP4)", "engine", True,
        "run (D4): high-confidence calls with alt fraction (DP4) < value are excluded (v1 0.75).",
        minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "upstream.call_min_alt_reads", "int", 4, "alt reads (DP4)", "engine", True,
        "run (D4): high-confidence calls with alt reads (DP4) < value are excluded (v1 4).", minimum=0,
    ),
    ParamDef(
        "upstream.call_low_min_alt_reads", "int", 4, "alt reads (DP4)", "engine", True,
        "run (D4): low-confidence calls (bcftools call -A -c, WHO regions) with alt reads < value are "
        "excluded (v1 4).", minimum=0,
    ),
    ParamDef(
        "upstream.call_final_dp_cutoff", "int", 30, "reads (INFO/DP)", "engine", True,
        "run (D4): final filter, records with DP <= value are excluded (v1 'DP <= d').", minimum=0,
    ),
    ParamDef(
        "upstream.call_final_min_alt_fraction", "float", 0.01, "alt fraction (DP4)", "engine", True,
        "run (D4): final filter, records with alt fraction (DP4) < value are excluded (v1 f).",
        minimum=0.0, maximum=1.0,
    ),
    ParamDef(
        "upstream.call_final_min_alt_reads", "int", 4, "alt reads (DP4)", "engine", True,
        "run (D4): final filter, records with alt reads (DP4) < value are excluded (v1 4).", minimum=0,
    ),
    ParamDef(
        "batch.remove_evidence_folders", "bool", True, "true | false", "engine", True,
        "Batch mode (§92 D5): after the evidence archive of a sample is re-read and its members match "
        "EVIDENCE.json, the sample's evidence files in the run folder are removed (listed with size and "
        "SHA-256 in provenance/cleanup/<s>.evidence_cleanup.tsv). false keeps them.",
    ),
    ParamDef(
        "lineage.mixed_lineage_min_minor", "float", 0.10, "minor allele fraction", "engine", True,
        "MTBC mixed lineage note (§87; lineage stage, summary Note, §92 draft output rule 4): lineage marker "
        "with a minor allele at least this fraction.",
        minimum=0.0, maximum=0.5,
    ),
    ParamDef(
        "lineage.mixed_lineage_min_depth", "int", 40, "reads", "engine", True,
        "MTBC mixed lineage note (§87): only lineage markers with at least this depth count.", minimum=1,
    ),
    ParamDef(
        "lineage.mixed_lineage_min_markers", "int", 2, "lineage markers", "engine", True,
        "MTBC mixed lineage note: lineage markers needed for the note (§91: 2; §87 minor allele and depth).",
        minimum=1,
    ),
)

# gma_rdb interpretation_params.tsv: unit -> engine type.
_RDB_FLOAT_UNITS = {"fraction", "fraction of N_c", "fraction (VAF sum - 1)"}
_RDB_INT_UNITS = {"reads", "reads (DP > 30)", "fragments", "isolates"}
_RDB_HEADER = ["param", "value", "unit", "status", "user_overridable", "basis"]
_RDB_MODE_PARAM = "default_judgement_mode"
MODE_KEY = "interpretation.mode"
MODE_LABELS = {"whov3": "WHO v3", "whov3_tbp_lit": "WHO v3 + TB-Profiler + Literature"}


def rdb_key(param: str) -> str:
    """Engine key of a gma_rdb interpretation parameter."""
    return MODE_KEY if param == _RDB_MODE_PARAM else f"interpretation.{param}"


@dataclass
class ResolvedParam:
    name: str
    type: str
    value: Any
    default: Any
    source: str
    origin: str
    unit: str
    user_overridable: bool
    provisional: bool = False

    def is_non_default(self) -> bool:
        if self.source == "automatic":  # chosen by the engine for its default 0 (capacity.resolve_threads)
            return False
        return _canonical(self.value) != _canonical(self.default)


@dataclass
class ResolvedConfig:
    assay: str
    params: dict[str, ResolvedParam]
    resources: dict[str, dict[str, str]] = field(default_factory=dict)

    def value(self, name: str) -> Any:
        try:
            return self.params[name].value
        except KeyError as exc:
            raise ConfigError(f"parameter not defined: {name}") from exc

    def non_default(self) -> list[ResolvedParam]:
        return [p for _, p in sorted(self.params.items()) if p.is_non_default()]

    def non_default_results(self) -> list[ResolvedParam]:
        """Non-default parameters that can change outputs: SCHEDULING_PARAMETERS (threads, jobs, stage limits,
        memory and disk limits, timing, Kraken2 memory mapping; order of execution and resources only) do not
        count (the provenance table column Non_default_parameters; run_manifest.json lists every one)."""
        return [p for p in self.non_default() if p.name not in SCHEDULING_PARAMETERS]

    def provisional(self) -> list[ResolvedParam]:
        """Parameters whose default is provisional for this assay (profile [provisional])."""
        return [p for _, p in sorted(self.params.items()) if p.provisional]

    def to_json_obj(self) -> dict[str, Any]:
        return {
            "schema": RESOLVED_SCHEMA,
            "assay": self.assay,
            "parameters": {
                name: {
                    "value": p.value,
                    "default": p.default,
                    "source": p.source,
                    "origin": p.origin,
                    "type": p.type,
                    "unit": p.unit,
                    "user_overridable": p.user_overridable,
                    "provisional": p.provisional,
                }
                for name, p in sorted(self.params.items())
            },
            "non_default_parameters": [
                {"name": p.name, "value": p.value, "default": p.default, "source": p.source}
                for p in self.non_default()
            ],
            "resources": self.resources,
        }

    def to_json(self) -> str:
        return canonical_json(self.to_json_obj())

    def sha256(self) -> str:
        return hashlib.sha256(self.to_json().encode("utf-8")).hexdigest()

    def subset(self, names: Iterable[str]) -> dict[str, Any]:
        """Values of the named parameters (for stage manifests)."""
        return {name: self.value(name) for name in sorted(names)}


def canonical_json(obj: Any) -> str:
    """Deterministic JSON text: sorted keys, 2-space indent, ASCII, final newline."""
    return json.dumps(obj, sort_keys=True, indent=2, ensure_ascii=True, allow_nan=False) + "\n"


def _canonical(value: Any) -> str:
    return json.dumps(value, sort_keys=True, ensure_ascii=True, allow_nan=False)


# ---------------------------------------------------------------------------
# value coercion
# ---------------------------------------------------------------------------
_INT_TEXT = re.compile(r"[+-]?[0-9]+")
_FLOAT_TEXT = re.compile(r"[+-]?[0-9]*\.[0-9]+")


def coerce_value(defn: ParamDef, raw: Any, *, from_text: bool, where: str) -> Any:
    """Convert raw to the parameter type and validate it. Raises ConfigError."""
    prefix = f"{where}: parameter {defn.name}"
    t = defn.type
    if from_text:
        if not isinstance(raw, str):
            raise ConfigError(f"{prefix}: expected text")
        text = raw.strip()
        if t == "int":
            if not _INT_TEXT.fullmatch(text):
                raise ConfigError(f"{prefix}: expected an integer, got {raw!r}")
            value: Any = int(text)
        elif t == "float":
            try:
                value = float(text)
            except ValueError as exc:
                raise ConfigError(f"{prefix}: expected a number, got {raw!r}") from exc
        elif t == "bool":
            if text not in ("true", "false"):
                raise ConfigError(f"{prefix}: expected true or false, got {raw!r}")
            value = text == "true"
        elif t == "list[str]":
            value = [part.strip() for part in text.split(",")]
            if not text or any(not part for part in value):
                raise ConfigError(f"{prefix}: expected a comma-separated list, got {raw!r}")
        else:
            value = text
    else:
        if t == "int":
            if isinstance(raw, bool) or not isinstance(raw, int):
                raise ConfigError(f"{prefix}: expected an integer, got {raw!r}")
            value = raw
        elif t == "float":
            if isinstance(raw, bool) or not isinstance(raw, (int, float)):
                raise ConfigError(f"{prefix}: expected a number, got {raw!r}")
            value = float(raw)
        elif t == "bool":
            if not isinstance(raw, bool):
                raise ConfigError(f"{prefix}: expected true or false, got {raw!r}")
            value = raw
        elif t == "list[str]":
            if not isinstance(raw, list) or not raw or not all(
                isinstance(x, str) and x for x in raw
            ):
                raise ConfigError(f"{prefix}: expected a non-empty list of strings, got {raw!r}")
            value = list(raw)
        else:
            if not isinstance(raw, str):
                raise ConfigError(f"{prefix}: expected a string, got {raw!r}")
            value = raw
    if t == "float" and not math.isfinite(value):
        raise ConfigError(f"{prefix}: value must be finite, got {raw!r}")
    if defn.choices and value not in defn.choices:
        raise ConfigError(f"{prefix}: {value!r} is not one of {', '.join(defn.choices)}")
    if defn.minimum is not None and t in ("int", "float") and value < defn.minimum:
        raise ConfigError(f"{prefix}: {value!r} is below the minimum {defn.minimum}")
    if defn.maximum is not None and t in ("int", "float") and value > defn.maximum:
        raise ConfigError(f"{prefix}: {value!r} is above the maximum {defn.maximum}")
    return value


# ---------------------------------------------------------------------------
# layer sources
# ---------------------------------------------------------------------------
def load_assay_defaults(profile: Mapping[str, Any], assay: str) -> dict[str, Any]:
    """Return the [defaults] table of an assay profile (validated later)."""
    defaults = profile.get("defaults", {})
    if not isinstance(defaults, dict):
        raise ConfigError(f"assay profile {assay}: [defaults] must be a table")
    return _flatten(defaults, where=f"assay profile {assay}")


def load_rdb_parameters(params_tsv: Path, bundle_label: str) -> list[tuple[ParamDef, Any]]:
    """Read gma_rdb rules/interpretation_params.tsv into definitions and values."""
    try:
        with params_tsv.open("r", encoding="utf-8", newline="") as handle:
            rows = list(csv.reader(handle, delimiter="\t"))
    except (OSError, UnicodeDecodeError) as exc:
        raise ResourceError(f"cannot read {params_tsv}: {exc}") from exc
    if not rows or rows[0] != _RDB_HEADER:
        raise ResourceError(f"unexpected header in {params_tsv}: {rows[0] if rows else 'empty'}")
    out: list[tuple[ParamDef, Any]] = []
    seen: set[str] = set()
    for lineno, row in enumerate(rows[1:], start=2):
        if len(row) != len(_RDB_HEADER):
            raise ResourceError(f"{params_tsv}:{lineno}: expected {len(_RDB_HEADER)} fields")
        param, raw, unit, status, overridable, _basis = row
        if param in seen:
            raise ResourceError(f"{params_tsv}:{lineno}: duplicate parameter {param}")
        seen.add(param)
        if status != "decided":
            raise ResourceError(f"{params_tsv}:{lineno}: parameter {param} has status {status!r}")
        if overridable not in ("yes", "no"):
            raise ResourceError(f"{params_tsv}:{lineno}: user_overridable must be yes or no")
        choices: tuple[str, ...] = ()
        if param == _RDB_MODE_PARAM:
            ptype = "str"
            choices = tuple(part.strip() for part in unit.split("|"))
        elif unit in _RDB_FLOAT_UNITS:
            ptype = "float"
        elif unit in _RDB_INT_UNITS:
            ptype = "int"
        elif _INT_TEXT.fullmatch(raw.strip()):
            ptype = "int"     # numeric value with a descriptive unit (rc3 rows)
        elif _FLOAT_TEXT.fullmatch(raw.strip()):
            ptype = "float"
        else:
            ptype = "str"
        defn = ParamDef(
            name=rdb_key(param), type=ptype, default=None, unit=unit,
            origin=f"gma_rdb:{bundle_label}", user_overridable=overridable == "yes",
            choices=choices, minimum=0.0 if ptype in ("int", "float") else None,
        )
        try:
            value = coerce_value(defn, raw, from_text=True, where=f"{params_tsv}:{lineno}")
        except ConfigError as exc:
            raise ResourceError(str(exc)) from exc
        out.append((defn, value))
    return out


def _flatten(table: Mapping[str, Any], *, where: str, prefix: str = "") -> dict[str, Any]:
    flat: dict[str, Any] = {}
    for key, value in table.items():
        name = f"{prefix}{key}"
        if isinstance(value, dict):
            flat.update(_flatten(value, where=where, prefix=f"{name}."))
        else:
            if name in flat:
                raise ConfigError(f"{where}: duplicate key {name}")
            flat[name] = value
    return flat


def read_config_file(path: Path) -> dict[str, Any]:
    try:
        with path.open("rb") as handle:
            data = tomllib.load(handle)
    except FileNotFoundError as exc:
        raise ConfigError(f"config file not found: {path}") from exc
    except OSError as exc:
        raise ConfigError(f"cannot read config file {path}: {exc}") from exc
    except tomllib.TOMLDecodeError as exc:
        raise ConfigError(f"config file {path} is not valid TOML: {exc}") from exc
    return _flatten(data, where=f"config file {path}")


def parse_set_options(items: Sequence[str]) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in items:
        key, sep, value = item.partition("=")
        key = key.strip()
        if not sep or not key:
            raise ConfigError(f"--set expects KEY=VALUE, got {item!r}")
        if key in out:
            raise ConfigError(f"--set given twice for {key}")
        out[key] = value
    return out


# ---------------------------------------------------------------------------
# resolution
# ---------------------------------------------------------------------------
def resolve_config(
    *,
    assay: str,
    profile: Mapping[str, Any],
    rdb_parameters: Sequence[tuple[ParamDef, Any]],
    config_file: Path | None = None,
    cli_set: Sequence[str] = (),
    cli_options: Mapping[str, str | None] | None = None,
    resources: Mapping[str, Mapping[str, str]] | None = None,
) -> ResolvedConfig:
    """Merge the four layers. cli_options maps parameter names to option text."""
    defs: dict[str, ParamDef] = {d.name: d for d in ENGINE_PARAMETERS}
    values: dict[str, Any] = {d.name: d.default for d in ENGINE_PARAMETERS}
    sources: dict[str, str] = dict.fromkeys(defs, "assay_default")
    origins: dict[str, str] = {d.name: d.origin for d in ENGINE_PARAMETERS}

    rdb_defs = {defn.name: defn for defn, _ in rdb_parameters}

    # Layer 1: assay profile values replace engine defaults. A profile may also
    # give a value for a gma_rdb key; layer 2 then overrides it (precedence).
    for name, raw in sorted(load_assay_defaults(profile, assay).items()):
        defn = defs.get(name) or rdb_defs.get(name)
        if defn is None:
            raise ConfigError(f"assay profile {assay}: unknown parameter {name}")
        values[name] = coerce_value(defn, raw, from_text=False, where=f"assay profile {assay}")
        sources[name] = "assay_default"
        origins[name] = f"assay_profile:{assay}"

    # Layer 2: gma_rdb interpretation defaults.
    for defn, value in rdb_parameters:
        defs[defn.name] = defn
        values[defn.name] = value
        sources[defn.name] = "gma_rdb"
        origins[defn.name] = defn.origin

    defaults = dict(values)

    def apply(name: str, raw: Any, *, from_text: bool, layer: str, where: str) -> None:
        if name not in defs:
            raise ConfigError(f"{where}: unknown parameter {name}")
        defn = defs[name]
        if not defn.user_overridable:
            raise ConfigError(
                f"{where}: parameter {name} is not user-overridable "
                f"(definition: {defn.origin})"
            )
        values[name] = coerce_value(defn, raw, from_text=from_text, where=where)
        sources[name] = layer

    # Layer 3: config file.
    if config_file is not None:
        for name, raw in sorted(read_config_file(config_file).items()):
            apply(name, raw, from_text=False, layer="config_file", where=f"config file {config_file}")

    # Layer 4: command line.
    set_items = parse_set_options(cli_set)
    option_items = {k: v for k, v in (cli_options or {}).items() if v is not None}
    for name in sorted(set(set_items) & set(option_items)):
        raise ConfigError(f"parameter {name} given both as an option and with --set")
    for name, raw in sorted({**set_items, **option_items}.items()):
        apply(name, raw, from_text=True, layer="cli", where="command line")
    if values.get("run_qc.infer_run_from_read_names") and assay != "Hyb":  # v2.2 registration 3.1 (R3)
        raise ConfigError(f"run_qc.infer_run_from_read_names can be on for Hyb only (assay {assay}; "
                          f"source {sources['run_qc.infer_run_from_read_names']})")

    provisional = profile.get("provisional", {}).get("parameters", [])
    if not isinstance(provisional, list) or any(name not in defs for name in provisional):
        raise ConfigError(f"assay profile {assay}: [provisional] parameters must list known keys")
    params = {
        name: ResolvedParam(
            name=name, type=defs[name].type, value=values[name], default=defaults[name],
            source=sources[name], origin=origins[name], unit=defs[name].unit,
            user_overridable=defs[name].user_overridable, provisional=name in provisional,
        )
        for name in defs
    }
    return ResolvedConfig(
        assay=assay, params=params,
        resources={k: dict(v) for k, v in sorted((resources or {}).items())},
    )


def format_value(value: Any) -> str:
    if value == "":
        return "(none)"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, list):
        return ",".join(str(v) for v in value)
    return str(value)


def render_table(config: ResolvedConfig) -> str:
    """Human-readable table for 'config show'."""
    header = ["parameter", "value", "default", "source", "user_overridable", "unit"]
    rows = [header]
    for name, p in sorted(config.params.items()):
        rows.append([
            name, format_value(p.value), format_value(p.default), p.source,
            "yes" if p.user_overridable else "no", p.unit,
        ])
    widths = [min(max(len(r[i]) for r in rows), 60) for i in range(len(header) - 1)]
    lines = []
    for r in rows:
        cells = [r[i].ljust(widths[i]) for i in range(len(widths))] + [r[-1]]
        lines.append("  ".join(cells).rstrip())
    nd = config.non_default()
    lines.append("")
    lines.append(f"Assay: {config.assay}")
    for name, info in sorted(config.resources.items()):
        if "manifest_sha256" in info:
            lines.append(f"Resource: {name} {info.get('version', '')} "
                         f"(MANIFEST sha256 {info['manifest_sha256']})")
        else:
            lines.append(f"Resource: {name} " + " ".join(
                f"{k}={v}" for k, v in sorted(info.items())))
    prov = config.provisional()
    if prov:
        lines.append("Provisional defaults: " + "; ".join(p.name for p in prov))
    lines.append("Non-default parameters: " + (
        "; ".join(f"{p.name}={format_value(p.value)} ({p.source})" for p in nd) if nd else "none"))
    return "\n".join(lines) + "\n"
