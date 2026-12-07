# GenoMycAnalyzer (GMA) 2.0.0 — release notes

> Release 2.0.0, 2026-11-27 (PI decision, sync 17). Released for research use inside the institute; tag `v2.0.0`
> (local). A public release comes after 2.0.1 (distribution plan, section 6). Earlier drafts 1–3 (2026-11-27,
> terminal 2) are in the git history (`docs/release/RELEASE_NOTES_v2.0.0_draft_en.md`).

## Summary

GenoMycAnalyzer (GMA) 2.0.0 reports drug resistance of *Mycobacterium tuberculosis* complex (MTBC) samples by the
WHO catalogue of mutations, third edition. It also reports DR type, lineage, spoligotype, QC and, for
non-tuberculous mycobacteria, the species. Three commands share one engine (`gma-core`): `gmawgs` (whole genome
sequencing), `gmahyb` (hybrid capture panel) and `gmaamp` (amplicon panel).

## What is new compared with GMA 1.x

- **One engine for three assays:** the same options, outputs and records. Per-assay values (databases,
  thresholds, spike-in check, duplicate removal, SpoTyping) come from assay profiles.
- **Fixed databases:**
  - gma_rdb 2.0.0-rc5 (WHO v3 catalogue and rules)
  - gma_ldb 2.0.0-rc2 (lineage markers)
  - gma_sdb 2.0.0-rc3 (species identification by loci and ANI)
  - Each is pinned by the SHA-256 of its manifest and checked before every run.
- **Modes:**
  - `run`: FASTQ to report.
  - `run --from-bam`: from a given BAM.
  - `interpret`: reinterpretation of existing GMA 1.x output folders.
  - Batch reinterpretation (`batch-evidence`, `batch-interpret`, `batch-run`): large sets of 1.x outputs, with an
    evidence archive per sample.
- **Records:**
  - `run_manifest.json`: engine version, build status, git commit and work-tree state, resources, tool versions.
  - Stage manifests with input hashes; `--resume` skips unchanged stages.
  - A provenance table per batch.
- **Checks:** `preflight` (tools, resources, sheet, output folder); the engine refuses to run from a source tree
  with changed tracked files (exit code 9).
- **Determinism:** outputs are the same for different `--jobs` / `--threads` settings (determinism gate, settings
  16/1, 1/8, 4/4) and for different chunk counts in batch mode (batch gate).

## Requirements and installation

- Linux x86-64, conda (conda-forge and bioconda only), git. Two conda environments are installed from lock files:
  the engine environment (Python 3.12) and the SpoTyping environment (Python 2.7).
- Disk: about 104 GB of resources. The distribution package holds about 2.5 GB of them: gma_rdb (with the SnpEff
  database), gma_ldb, gma_sdb, H37Rv, the Hyb / Amp Kraken2 database and the MTBC taxid lists.
- The WGS Kraken2 standard database (2025-10-15, 101.5 GB) is not included. Users obtain it and check its 17 files
  against the pinned hashes with `scripts/check_kraken2_db.py`.
- Data sources and licences: `DATA_LICENSES` file of the package (draft `docs/release/DATA_LICENSES_draft_en.md`;
  its open items are settled before a public release and do not affect use inside the institute).
- Installation: `docs/manual/GMA_v2_INSTALL_en.md`. Usage: `docs/manual/GMA_v2_MANUAL_en.md`.

## Databases and main tools

| Item | Version |
|---|---|
| gma_rdb | 2.0.0-rc5 (manifest SHA-256 `cd21bed3…`) |
| gma_ldb | 2.0.0-rc2 (`b443df9b…`) |
| gma_sdb | 2.0.0-rc3 (`4f918860…`) |
| Reference | NC_000962.3 |
| Tools | bwa 0.7.19, samtools / bcftools / htslib 1.23, Kraken2 2.17.1, Bracken 3.1, SnpEff 5.2, FastQC 0.12.1, cutadapt 5.2, SpoTyping 2.1, blast 2.17.0, minimap2 2.31, SKESA 2.5.1, skani 0.4.0 (full list: `env/TOOL_VERSIONS.tsv`) |

## Validation

The engine evaluated is `3c76d72`; its engine files equal those of this release except the version strings and the
build-status label (engine identity, below). Values come from the release-decision summary of terminal 1 (evidence
repository gate `release_decision_summary_v2_0_v1`, `bb8b6ce`), built from section 11 of the sealed evaluation report (gate
`sealed_scoring_full_v3`, `307c3d4`) and the second WGS resistance-agreement run (gate
`sealed_scoring_v2_resistance_wgs_2nd_v1`). Pre-registered criteria: ES5 v3, section 3.2 (evidence repository); *M. caprae*
lineage was registered as outside the capability of both versions before the results (DECISIONS §73-5).

### Sealed evaluation

Pre-registered lower bounds of v2 (locked holdout):

| Measure | WGS | Hyb | Amp | Result |
|---|---|---|---|---|
| Species / complex identification, P1 (Amp: MTBC sensitivity) | 219/220 (Wilson lower bound 0.975) | 211/220 (0.924) | 144/144 (0.974) | met |
| MTBC ↔ NTM cross-misclassification (holdout and challenge) | 0 | 0 | 0 | met |
| MTBC names given to NOVELTY / out-of-distribution samples | 0 / 0 | 0 / 0 | 0 / 0 | met |
| Non-tuberculous mycobacteria species, M2 | 125/128 (0.933–0.992) | 122/128 (0.902–0.978) | not computed (descriptive; no sealed Amp template status) | met |
| MTBC lineage, P3 | 116/144 | 116/144 | 116/144 | **not met** |

- MTBC lineage: the 28 *M. caprae* records were left undetermined in each assay (tie between the Bovis and Caprae
  markers of gma_ldb); within the registered capability the result was 116/116 in each assay (Wilson lower bound
  0.968). GMA 1.x called the same 28 records wrongly.
- Wrong non-tuberculous species names (MISMATCH): WGS 1, Hyb 1. Both are mixed samples, for which v2 reports the
  dominant species (mixture reporting is planned for 2.1).

Paired comparison with GMA 1.x (non-inferiority in the primary categories: P1 for WGS and Hyb, MTBC sensitivity for
Amp):

| Assay | Measure | v2 | GMA 1.x | Difference (v2 − v1), 95% Tango interval | Result |
|---|---|---|---|---|---|
| Hyb | Species / complex identification, P1 | 211/220 | 219/220 | −3.6 points (−7.0 to −1.9) | inferior |

- The release-decision summary gives the values of the category that was not non-inferior (Hyb P1). The WGS and Amp
  values are in the sealed evaluation report, section 11.
- Hyb P1 in detail: the 8 records that GMA 1.x named correctly and v2 did not are all v2 abstentions (all
  *M. colombiense*, reported within an indistinguishable species pair); no record went the other way. v2 made 0
  wrong calls (GMA 1.x: 1). Among the 211 records that both versions called, the difference was 0.0 points
  (−1.8 to 1.8).
- Pre-registered combined judgement (non-inferior in every primary category and all v2 lower bounds met):
  **NOT_SUPPORTED**.

#### Combined judgement NOT_SUPPORTED

**Sealed benchmark — combined non-inferiority claim against GMA v1: not supported (pre-registered result).** GMA v2.0 met its pre-registered lower bounds in the three primary categories of the locked holdout (species/complex identification by WGS 219/220, Wilson lower bound 0.975 and by Hyb 211/220, Wilson lower bound 0.924; Amp MTBC sensitivity 144/144, 0.974), with no MTBC/NTM cross-misclassification. The pre-registered combined claim required both non-inferiority to v1 in every primary category and all v2 lower bounds (species/complex identification and MTBC lineage); neither condition was met. (a) In the paired comparison, Hyb species/complex identification was inferior to v1 (difference −3.6 percentage points, 95% Tango interval −7.0 to −1.9): v2 withheld a species-level result for 8 records that v1 named correctly (a species group or no determination instead of the species name), and no record went the other way. v2 made 0 wrong calls in this category (v1: 1), and among the 211 records both versions called, the difference was 0.0 points. The withheld results come from the v2 species database rule that treats closely related species pairs as indistinguishable (all 8 records are M. colombiense); trading Hyb species resolution for fewer wrong names was accepted before the sealed evaluation. (b) The v2 lower bound for MTBC lineage (P3) was not met (116/144 in each assay) because all 28 M. caprae records were left undetermined (tie between the Bovis and Caprae markers). M. caprae lineage had been registered before the results as outside the capability of both v1 and v2; within the registered capability the lineage result was 116/116 in each assay, and v1 called the same M. caprae records wrongly. Both causes are candidates for a later version; v2.0 is unchanged.

Interpretation: The pre-registered combined criterion was not met. Both contributing components are abstentions, not errors. (i) On Hyb, v2 withheld species calls for 8 M. colombiense isolates that v1 called correctly, because v2 reports this species within an indistinguishable pair. v2 made no incorrect species calls, and where both versions made a call, accuracy was identical. (ii) The lineage floor was not met because all 28 M. caprae isolates were left unassigned. M. caprae was pre-registered as outside the capability of both versions, and v1 misassigned the same 28 isolates. GenoMycAnalyzer v2.0 is released for research use with these limitations documented. Improvements for both are planned for v2.1.

#### Other categories below their bounds

Supporting and descriptive categories, outside the combined judgement. All with 0 wrong calls; the results were
withheld:

- Amp, *M. abscessus* species (holdout): 16/35 (19 withheld).
- Amp, *M. avium* (challenge set): 1/9 (8 withheld).
- Hyb, species / complex identification (challenge set): 9/36 without self-inclusion (27 withheld), 20/50 with
  self-inclusion (30 withheld).
- *M. caprae* lineage rows: 0/28 in each assay (28 withheld; see above).

#### Drug resistance agreement with TB-Profiler 7.0

All drugs pooled. Descriptive, with no pre-registered threshold; agreement with another tool, not with phenotypic
testing (accuracy against phenotypic DST is assessed separately on the in-house WGS set).

| Assay | PPA | NPA | OPA | v2 not assessable | TB-Profiler no call |
|---|---|---|---|---|---|
| WGS (second run) | 364/364 | 1,819/1,822 | 2,183/2,186 | 155 | 0 |
| WGS (first run) | 355/355 | 1,810/1,813 | 2,165/2,168 | 155 | 21 |
| Hyb | 364/364 | 1,621/1,624 | 1,985/1,988 | 444 | 0 |
| Amp | 357/359 | 1,807/1,810 | 2,164/2,169 | 270 | 0 |

- WGS second run: in the first TB-Profiler run, 18 samples ended on a Java heap error of Trimmomatic inside
  TB-Profiler. Only those 18 were run once more with a 16 GB heap (comparison tool v1.1); this did not involve the
  GMA engine. The first result is kept as recorded.

### TB-GPDB test set (test550)

- Samples: 550 = T150 + T400. Side A reinterprets the production GMA 1.1.6 outputs in batch mode; side B is a full
  v2 run.
- Acceptance (TB-GPDB TASK09, terminal 3):
  - Decision set (400): **PASS** (0 of 5,844 discordant).
  - Equivalence set (150): **PASS** on copies of the side-B final VCFs whose headers were restored with the official
    2.0 definition file (`scripts/vcf_header_definitions_v2_0.txt`, limitation L18; E3a 1.0, E3b 1.0). The result of
    the fixed procedure on the VCFs as delivered is recorded as well: **INCOMPLETE**, because their headers lack the
    INFO / FORMAT definitions. Other equivalence measures: 0 of 2,220 discordant, E2a 1.0.
  - GMA 1.1.6 compared with v2: the one unexplained pair was an omission on the 1.1.6 side (ETO, *inhA*
    c.-770T>C); v2 was correct.
- Five side-A samples are not in the delivered batches:
  - three lack v1 input files;
  - two were excluded as a v2.0 performance limit (see below).

### Clean installation test

- PASS (PI decision, sync 15): a new installation from the lock files and the package, offline, then the three c5
  fixtures compared with the development installation. Judgement files byte-identical. The registered evaluation
  marked one criterion (other files) as failed only for the `##reference` line of 24 intermediate VCFs, which holds
  the resource folder of each installation.
- Not tested: installation and runs by an account other than the owner of the source tree.

## Known limitations

- **VCF headers without INFO / FORMAT definitions (L18).** The final VCF (`6_Variant_Call/<s>_filtered.vcf`) and
  the recall VCFs (`<s>.recall_*.vcf`) have a four-line header (`##fileformat`, `##contig`, `##source`,
  `#CHROM`); the `##FILTER`, `##ALT`, `##INFO` and `##FORMAT` definitions written by bcftools are missing, so tools
  that check the header (for example `bcftools norm`) refuse the files. Records and calls are not affected.
  Workaround for 2.0.0: `scripts/restore_vcf_header_definitions.py` adds the definitions from
  `scripts/vcf_header_definitions_v2_0.txt` to copies of the files (records byte-identical; works on runs whose
  intermediate files were removed; user manual, section 5.5). Fixed in 2.0.1.
- **Species and lineage abstentions.** On Hyb, *M. colombiense* is reported within an indistinguishable species
  pair (a species group or no determination instead of the species name). *M. caprae* lineage is left undetermined
  (tie between the Bovis and Caprae markers; registered as outside the capability of v1 and v2). Mixed samples are
  reported by their dominant species. Improvements are planned for 2.1.
- The limitations L1–L18 of the user manual, section 9, among them:
  - species: *M. avium* / *M. timonense*, *M. fortuitum* group on Hyb, Amp not recommended for NTM
  - Hyb spoligotype is Research Use Only
  - seven QC columns are `N/A`
  - two WHO v3 in-frame indel naming cases (L15, L16), accepted as v2.0 limitations
- **Batch evidence layer and samples with thousands of low-frequency records.** Batch mode computes the linkage of
  every allele pair within 2 kb in advance. For samples with thousands of records of allele frequency below 0.1, this
  takes hours to days per sample (about 84 s per 1,000 pairs). The number of pairs can be counted from the v1 final
  VCF before a run. This is fixed in 2.0.1 with identical outputs. `run` is not affected.
- **SpoTyping environment location.** It is fixed by the resource pins; it becomes a setting in 2.0.1.
- **Shared installations (not tested).** Installation and runs by an account other than the owner of the source
  tree were not tested; the clean installation test ran under the owner account only. Such an account needs git
  `safe.directory` for the source tree, otherwise the commit is not recorded (installation guide, section 3).
- **Platforms.** Windows (WSL) and macOS come after 2.1.

## Planned for 2.0.1

- Final and recall VCFs keep the bcftools header definitions (records unchanged).
- Removal of stage work folders recorded in the cleanup record.
- Batch evidence linkage in one pass over the reads (same outputs).
- SpoTyping environment location as a setting.
- Work-tree mark in the provenance table's engine commit columns.
- A notice when the engine cannot read its commit.
- User-visible variant-calling thresholds.

## Planned for 2.1

- Species: the indistinguishable-pair rule behind the Hyb *M. colombiense* abstentions; reporting of mixtures.
- Lineage: the Bovis / Caprae marker tie behind the *M. caprae* abstentions.

## Engine identity

- Tag `v2.0.0` (annotated, local). The tagged commit holds the engine files of the version commit `82e4154`. They
  equal those of `3c76d72` (the engine of the sealed evaluation and of test550) except 12 lines:
  - the 11 version strings, `2.0.0-rc1` → `2.0.0`: four `__version__`, four package `version`, three `gma-core`
    dependency pins (distribution plan, section 3.3);
  - the build-status label `BUILD_STATUS`, `release candidate` → `release` (shown by `--version`, recorded as
    `build_status` in `run_manifest.json`; no code depends on it).
- A file cannot hold the hash of its own commit: `git rev-parse v2.0.0^{commit}` gives it, and the package
  `SHA256SUMS` records it.
- `engine_fingerprint` (SHA-256 over the source and data files of `gma-core` and the wrapper package):
  - `gmawgs`: `37d46e2f4507bc5c9566a7e0a6c8cedb76fbaf8982c87edd0e2a8456cabe6a34`
  - `gmahyb`: `00062b1265ed20901fead6ead51787270abe95c09a16e5977d99b5f8b313f503`
  - `gmaamp`: `5689c5f4ef75b9077c338c225b24de13d1498412fb97a60ba50b87c553b23f00`
- Release check (release checklist B0 steps 2–3, 2026-11-27):
  - Engine files compared with `3c76d72`: no changed line outside the version strings and `BUILD_STATUS`; 24
    changed lines (12 removed, 12 added).
  - Unit tests: 421 passed, 4 skipped. `--version` of the three wrappers: `2.0.0`, commit `82e4154`, `release`.
  - The three c5 fixtures (WGS, Hyb, Amp) were run with the release commit and compared with the same runs of the
    clean-installation baseline (commit `45cd19b`, engine files equal to `3c76d72`), using the determinism gate tool
    (normalisation N0–N11). The judgement files (11/11) and the batch tables `drug_calls`, `variants` and
    `gDST_summary` (9/9) are byte-identical. The only other difference is the engine commit in the two
    engine-commit columns of the batch provenance table. Unclassified differences: 0.
  - Record (outside git): `runtime/v2-dev/reports/release_check_v2_0_0_v1/` (`SHA256SUMS` SHA-256 `cf783d26…`).
