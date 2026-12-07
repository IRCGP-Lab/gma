"""v2 interpretation of existing v1 outputs (fast path, DECISIONS §74, §78 draft).

Stages:
    v1_inputs  (sample) locate, validate and record the v1 files read
    bam_header (sample) samtools versions of the BAM @PG lines (provenance table, §92 draft output rule 5)
    species    (sample) species from the first Bracken run; MTBC gate (F10, §56)
    filtered_fastq (sample, v2.2 3.6) reads in place of missing v1 filtered reads (setting
               upstream.filtered_fastq_fallback; not applicable by default)
    coinfection_reads (sample) H1 competitive alignment (tier, MTBC-only reads)
    run_qc     (barrier, v2.2 3.1, Hyb) run blank (LoB) and same-run genotype check of the H1 MTBC
               signal, once after coinfection_reads of every sample (run_qc.*; not applicable by default)
    read_stats (sample, v2.2 item 24) Classified_rate, Total_bases_raw / _filtered, Q30_bases_rate_raw /
               _filtered, Duplicated_reads, Duplication_rate (5_QC/<s>.read_stats.tsv; values only)
    qc         (sample) v1 QC values and QC_Status (and the read_stats values)
    depth      (sample, gate-passed) depth of the A/B-set positions (F13, §79)
    pileup     (sample, gate-passed) one mpileup pass (§88(draft)): WGS WHO depth QC, Hyb / Amp
               target depth metrics (§85); with F13 option D (WGS / Hyb) also the v1 calling block
               without the DP conditions in the Group 1-2 windows, option D candidates (§85)
    assessability (sample, gate-passed) drug-level low-depth assessability (F13)
    summary    (batch)  <batch>.gDST_summary.tsv with a row for every sample
    variants   (sample, gate-passed) F9 fast path: <s>.variants_annotated.tsv (+ option D candidates)
    lineage    (sample, gate-passed) gma_ldb caller with abstention (§83)
    judgement  (sample, gate-passed) gma_rdb matching, rules, drug calls, DR type (§75, §83)
    assessability_table (batch) <batch>.low_depth_assessability.tsv
    judgement_tables    (batch) <batch>.variants.tsv, <batch>.drug_calls.tsv
    species_reads (sample, WGS second round) gma_sdb Kraken2 + Bracken on the Mycobacteriaceae reads
    species_loci  (sample) locus judgement with gma_sdb (panels: every sample; WGS: second round)
    species_ani   (sample, WGS non-MTBC, one dominant species) SKESA + skani ANI (cached)
    species_call  (sample) species fields (category A-E, §87-§89, §91), 11_Species/<s>.limitations.tsv
    limitations   (batch)  <batch>.limitations.tsv (limitation outputs, not result columns; PI 2026-11-23)
    provenance_table (batch) <batch>.provenance.tsv (one row per sample; §92 draft output rule 5)

Columns that are not implemented in this release carry N/A (run_manifest.json unimplemented_columns).
"""

from __future__ import annotations

from .coinfection_stages import CoinfectionReadsStage
from .filtered_fastq import FilteredFastqStage
from .judge_stages import JudgementStage, JudgementTablesStage, LineageStage
from .provenance_table import BamHeaderStage, ProvenanceTableStage
from .read_stats import ReadStatsStage
from .run_qc import RunQcStage
from .species_stages import (
    LimitationsStage,
    SpeciesAniStage,
    SpeciesCallStage,
    SpeciesLociStage,
    SpeciesReadsStage,
)
from .stages import (
    AssessabilityStage,
    AssessabilityTableStage,
    DepthStage,
    PileupStage,
    QcStage,
    SpeciesStage,
    SpoligotypeValueStage,
    SummaryStage,
    V1InputsStage,
    VariantsStage,
    unimplemented_columns,
)

__all__ = ["AssessabilityStage", "AssessabilityTableStage", "DepthStage", "JudgementStage",
           "JudgementTablesStage", "LineageStage", "PileupStage", "QcStage", "ReadStatsStage",
           "SpeciesAniStage",
           "SpeciesCallStage", "SpeciesLociStage", "SpeciesReadsStage",
           "SpeciesStage", "SummaryStage", "V1InputsStage", "VariantsStage", "batch_stages",
           "sample_stages", "unimplemented_columns"]


def sample_stages() -> list:
    return [V1InputsStage(), BamHeaderStage(), SpeciesStage(), FilteredFastqStage(), CoinfectionReadsStage(),
            RunQcStage(), ReadStatsStage(), QcStage(),
            DepthStage(), PileupStage(),
            AssessabilityStage(), VariantsStage(), LineageStage(), SpoligotypeValueStage(), JudgementStage(),
            SpeciesReadsStage(),
            SpeciesLociStage(), SpeciesAniStage(), SpeciesCallStage()]


def run_sample_stages(from_bam: bool) -> list:
    """run: upstream stages before the MTBC gate, the v1-input and species stages, the
    upstream stages after the gate, then the interpretation stages (BAM header after the alignment)."""
    from ..upstream import post_gate_stages, upstream_stages

    head = [] if from_bam else upstream_stages()
    fallback = [FilteredFastqStage()] if from_bam else []  # v2.2 registration 3.6 (run: its own trim)
    return [*head, V1InputsStage(), SpeciesStage(), *fallback, *post_gate_stages(), BamHeaderStage(),
            CoinfectionReadsStage(), RunQcStage(), ReadStatsStage(), QcStage(),
            DepthStage(), PileupStage(), AssessabilityStage(), VariantsStage(), LineageStage(),
            SpoligotypeValueStage(), JudgementStage(), SpeciesReadsStage(), SpeciesLociStage(),
            SpeciesAniStage(), SpeciesCallStage()]


def run_batch_stages() -> list:
    from ..upstream import RunCleanupStage

    return [*batch_stages(), RunCleanupStage()]


def batch_stages() -> list:
    return [SummaryStage(), AssessabilityTableStage(), JudgementTablesStage(), LimitationsStage(),
            ProvenanceTableStage()]
