# GenoMycAnalyzer (GMA) 2.2.0 — release notes

> 2.2.0 = version commit `a3188cec85a20e6cd08f98fd5515090c99da3796` (version strings only; engine source files =
> release candidate `2.2.0rc1` `cdd7e960047175e82ed991154ed9093eee39030c`, package metadata with the licence lines
> of Distribution). The tag `v2.2.0` is on the documents commit
> that completes this file; its engine files are those of the version commit. Research use inside the institute.
> 2.2.0 is tagged locally and not published; the public distribution is 2.2.1 (Distribution). Release order: rc1
> checks (tests, keys-off round 7, determinism, public snapshot) → binding TB-GPDB test550 with rc1 and terminal 1
> scoring → version commit `2.2.0` → release gate (terminal 1) → documents commit → PI approval → tag `v2.2.0`
> (local).

## Summary

GMA 2.2.0 adds the rules registered for v2.2 (registration document draft 5, PI approval 2026-12-03, section 3)
and makes the approved values the release defaults of the assay profiles (PI 12-03 night decision 19). A run
without `--config` or `--set` uses them. The engine defaults of the new keys are the 2.1.0 behaviour; with the
keys-off configuration `tests/configs/keys_off_v2_1_<assay>.toml` the judgement files are those of 2.1.0
(keys-off rounds 6 and 7).

With the release defaults, judgements change as follows (how many: Validation).
- **WGS** (including the TB-GPDB batch mode):
  - a definite partial deletion of a WHO LoF gene is judged from its breakpoints (split and soft-clipped reads):
    a resolved frameshift is R by the WHO LoF rule, an in-frame deletion U (3.2);
  - a deletion-based R needs the sample depth QC (`WHO_depth_QC` PASS), otherwise the drug is 'Not assessable
    (low depth)' (3.10);
  - with an NTM fraction of at least 0.02 in the v1 Bracken species file, WHO Group 1-2 R variants give U with a
    note (3.11);
  - a sample whose best ANI is below 95 is 'Mycobacterium sp.' with a note (species not in the database, 3.4;
    normal mode only).
- **Hyb**: 3.2, 3.10 (target median >= 15x and >= 95 % of the target at 20x) and 3.11.
- **Amp**: SNVs next to an amplicon dropout that look like junction artefacts are left out of the call (3.5,
  `exclude`); the row stays in `variants.tsv` with a note.
- **All assays**: when the v1 filtered reads are missing, interpret and `run --from-bam` rebuild them from the
  raw reads of the sheet (3.6 `refilter`). In the normal mode gma_sdb 2.0.0-rc4 moves *M. vulneris* into MAC and
  *M. toneyamaense* into MUC (species category D → B for such samples; 3.7); the batch mode does not read gma_sdb.

Highlights:
- Report layer: `report` writes one self-contained HTML page and its A4 PDF per sample from a finished run
  folder (offline igv.js read viewer for the R calls in the HTML; depth pictures in the PDF).
- The 7 QC columns of the summary have values (`Classified_rate`, `Total_bases_raw`, `Q30_bases_rate_raw`,
  `Total_bases_filtered`, `Q30_bases_rate_filtered`, `Duplicated_reads`, `Duplication_rate`; new evidence stage
  `read_stats`, `5_QC/<s>.read_stats.tsv`).
- Provenance table 32 → 50 columns: settings of the v2.2 rules (33-45), per-sample values (46-49) and the batch
  evidence settings check (50, GPDB 049-1).
- Batch mode: the evidence layer is version 2.2 (new members: breakpoint reads, NTM fraction, read statistics);
  2.2 interpretation refuses 2.1.x evidence archives, so the TB-GPDB set is run again from the evidence layer.
- SpoTyping environment location as a setting (`run.spotyping_prefix`, `GMA_V2_SPOTYPING_PREFIX`).

## Changes

The full list is in `CHANGELOG.md` (2.2.0). Registration items (section 3 of the registration document):

| Item | Key (release default) | Assays | What it does |
|---|---|---|---|
| 3.2 | `large_deletion.breakpoint_rule` on, scope `non_r`, lineage-associated deletion list | WGS, Hyb | breakpoints of definite partial deletions of WHO LoF genes; frameshift R, in-frame U, exact WHO v3 row first; unresolved, IS6110 and 3′-end deletions keep the 2.1 result |
| 3.10 | `large_deletion.depth_qc_rule` on | WGS, Hyb | deletion-based R only with the sample depth QC |
| 3.11 | `coinfection.ntm_allele_rule` `all`, `coinfection.ntm_allele_min_fraction` 0.02 | WGS, Hyb | WGS-Hyb NTM-derived alleles: U with 'Possible NTM-derived allele (NTM fraction x, VAF v): not used for R'; the fraction is summed exactly in units of 1e-5 (GPDB 054-1) |
| 3.4 | `species.not_in_database_rule` on | WGS | species not in the database (normal mode) |
| 3.5 | `amp.junction_artefact_action` `exclude` | Amp | junction-artefact SNVs left out of the call |
| 3.6 | `upstream.filtered_fastq_fallback` `refilter` | all | missing v1 filtered reads rebuilt from the sheet's raw reads (`fastq_r1`, `fastq_r2`) |
| 3.7 | gma_sdb 2.0.0-rc4 | WGS, Hyb, Amp (normal mode) | group table (V21-04) |
| 3.1 | `run_qc.*` off | (Hyb) | experimental, not validated, off in 2.2.0 (Known limitations) |
| 3.3 | H1 for WGS: off | WGS | not in 2.2 (PI 12-03 pm 1) |

No judgement code changed between the item validations of terminal 1 and rc1 except as listed in the release
record (`ITEMS.tsv`, gate G2).

## New settings (keys and defaults)

| Key | Engine default (= 2.1.0) | Release default (profile) |
|---|---|---|
| `large_deletion.breakpoint_rule`, `_scope`, `_window`, `_min_reads`, `large_deletion.lineage_associated_deletions` | off | WGS, Hyb on (registration 4) |
| `large_deletion.depth_qc_rule` | off | WGS, Hyb on |
| `coinfection.ntm_allele_rule`, `coinfection.ntm_allele_min_fraction` | off, 0.02 | WGS, Hyb `all`, 0.02 |
| `species.not_in_database_rule` | off | WGS on |
| `amp.junction_artefact_action`, `_max_distance`, `_min_softclip_fraction` | note, 20, 0.8 | Amp `exclude` |
| `upstream.filtered_fastq_fallback` | none | all `refilter` |
| `run_qc.*` (3.1) | off | off |
| `run.spotyping_prefix` | none (environment variable, then the folder next to the engine environment) | same |

## Output changes

- Provenance table: columns 33-50 (output map r6.15); column 32 `Evidence_engine_check` and column 50
  `Evidence_settings_check` record the batch development options whenever they are given (L24).
- Summary: the 7 QC columns have values; in batch mode the values the v1 folder cannot give stay `N/A`
  (`Q30_bases_rate_raw` always; `Classified_rate` only with a v1 Kraken2 report).
- New files: `13_Report/<s>.report.html|pdf` (with `report`), `8_Kraken2/<s>.ntm_fraction.tsv`,
  `5_QC/<s>.read_stats.tsv`, `12_Evidence/<s>.breakpoint_reads.tsv` (batch evidence),
  `11_Species/<s>.species_levels.tsv` (Hyb, Amp), `2_Filtered_Fastq/<s>.filtered_fastq_source.tsv`.
- TB-GPDB output column specification v2.6 (RC version, `docs/interfaces/TBGPDB_OUTPUT_COLUMNS_v2.6.md`): no new
  column in the summary, drug_calls or variants.

## Batch mode (TB-GPDB)

- Evidence layer 2.2 (stage versions `evidence_extract` 5, `species` 10, `qc` 3, `read_stats` 1, `evidence_pack`
  4); 2.2 interpretation refuses 2.1.x archives (GPDB 045-3) and archives made with other evidence settings
  (GPDB 049-1).
- Processing time (spec v2.6 section 8 item 25; 550 A timing 2026-12-04, 149 samples, against 2.1.0 at the same
  time): the run took 1.16 times as long; per sample the evidence layer took 1.13 times as long (median 99 s
  against 85 s). The increase is `read_stats` (12.5 % of the evidence layer, median 12 s per sample); breakpoint
  reads 0.33 s and the NTM fraction under 0.01 s per sample. The dry run of 90,000 rows is estimated at 15-20 min
  on a normal day and up to about 3 h on a day of slow NFS metadata.

## Databases

- gma_rdb 2.0.0-rc5 and gma_ldb 2.0.0-rc2 as in 2.1.0. gma_sdb 2.0.0-rc4 (MANIFEST SHA-256 `f2d9f8cf…`; group
  table only, no genome, locus or Kraken2 rebuild).
- gma_sdb 2.0.0-rc4 (group table: *M. vulneris* → MAC, *M. toneyamaense* → MUC) applies to the species calls of
  WGS and Amp as well as Hyb. In the development sets: species category D → B in 6 WGS and 4 Amp samples, and
  only `Species_second` changed in 6 WGS and 1 Amp samples; drug calls changed in none. In one in-house Hyb sample
  the species report became less specific, from *M. avium* to MAC (group): the top hsp65 candidate is a species
  that rc4 moves into the group (*M. vulneris*), so hsp65 now supports only the group; its drug calls did not
  change. The batch mode does not read gma_sdb, so TB-GPDB batch runs are not affected.

## Validation

Registration document sections 5-6; terminal 1 records in the evidence repository
(`manifests/v2_engine/v22_validation_t1_v1/`).

| Check | Who | Result |
|---|---|---|
| 3.2 breakpoint deletions | terminal 1 | Passed (engine `804fb8e`): synthetic 1,619/1,619, SKESA 7/7; pDST reported both ways |
| 3.10 and 3.11 | terminal 1 | Passed (engine `8fd426f`): 550 A 9/9, mixtures 953/953, safety checks ① and ② 0 |
| 3.5 Amp junction artefacts | terminal 1 | Criterion met (no record lost); the registered expectation was not met, `exclude` adopted as the release default (PI 12-04 am) |
| 3.6 filtered-read replacement | terminal 1 | `refilter` passed 100/100; `bam` only for samples with a v1 BAM (62/62 of those) |
| 3.4 WGS species not in the database | terminal 1 (run by terminal 2) | Passed (engine `706df29`): 217/217, false 0/440 |
| gma_sdb rc4 (3.7) | terminals 1 and 2 | Hyb development set: D → B 18 as listed, no other category or call change. WGS and Amp development sets (terminal 1, development-set regression): D → B 6 and 4, `Species_second` only 6 and 1, drug call changes 0 |
| 3.1 run-level check | terminal 1 | Criterion 1 not met (MAC2 0/2): released off (PI 12-04 am 1) |
| Keys-off = 2.1.0 | terminal 2 | Round 6 (`0ddd5d7`) passed; round 7 on rc1 passed: with the keys-off configuration the judgement files of all 10 cases are byte-identical to 2.1.0, and with the release defaults those of the 7 run, interpret and batch cases too; against round 6 only the engine identity and FastQC dates differ |
| Determinism (procedure 3 cases, report layer rendered twice) | terminal 2 | Passed on rc1: 10 cases (the 3 procedure runs among them), each run twice with the same settings and once with jobs 4 × threads 4; 853 files per pair, judgement files byte-identical, 11 files equal after the known normalisations; report HTML and PDF identical |
| Unit and integration tests | terminal 2 | Passed on rc1: 663 passed, 4 skipped, 0 failed (test files with the thread cap pinned to 16, `8b96629`; engine files equal rc1) |
| TB-GPDB test550, binding (A 547 batch mode, B 550 from FASTQ) | terminal 2 run, terminal 1 scoring | Run with rc1 (A 547 samples in batch mode, B 550 from FASTQ; all batches exit 0 on the first attempt, no failed sample; the three samples without v1 inputs declared as not run); terminal 1 scoring passed: 2.2 meets the registered 550 expectations and both safety checks (registration section 5) |
| Development-set regression and in-house re-evaluation | terminal 1 | Passed on rc1: development-set regression A1 passed with the classifier v2 re-scoring (POST_HOC; the first scoring with classifier v1 failed, and the PI decided on 12-06 that it was not an engine defect); TB-GPDB 550 binding passed (safety checks ① and ② 0); in-house re-evaluation A4 passed (Hyb 796, Amp 74); the 3.6 re-check passed |
| Clean installation, self-check commands, public snapshot (gate G8) | terminal 1 | Passed in the release gate v2 (G8, first attempt): clean installation of R with the installer v2 (`a2fa5a33…`) and the self-check v1 (`2ab54387…`), 9 steps, Hyb and Amp self-checks passed; public snapshot check passed (316 files, sample IDs 0) |

## Known limitations

- **Run-level contamination (3.1).** Run-level cross-sample contamination is not assessed in v2.2 for any assay
  (the Hyb run QC module is present but disabled; WGS and Amp have no run-level check). Contamination below the
  heteroresistance threshold (VAF 0.10) does not produce resistant calls, and the MTBC-trace stage makes no drug
  calls. Contamination by another MTBC strain from the same run at higher fractions may appear as
  heteroresistant R calls; use negative controls and unique dual indexes, and review unexpected minority-variant
  R calls. A run-level QC for all assays is planned for v2.3.
  The Hyb module (`run_qc.*`, stage `run_qc`) is experimental and not validated: it did not pass criterion 1 of
  the in-house registration check (terminal 1: the MTBC reads of the MAC2 run came from several same-run
  samples, so no single sample matched, and without a blank the LoB came from the other candidates). Its keys
  are off in every profile, and results with the keys on are outside the validation. Manual L23.
- **H1 for WGS is off** (registration 3.3, PI 12-03 pm 1): an MTB-dominant MTB + NTM mixture in WGS can still give
  false R from NTM reads of conserved genes; 3.11 covers samples whose NTM fraction is at least 0.02.
- **3.6:** `refilter` (default) rebuilds the reads only for samples with raw reads in the sheet; the others keep
  the 2.1.0 behaviour. `bam` is optional and works only for samples with a v1 BAM: NTM samples that the v1 MTBC
  gate stopped have no BAM, so `bam` cannot help the NTM species call, where the filtered reads matter most.
- **3.11:** a sample without a Bracken species file (Kraken2 report only) has no NTM fraction, and the rule does
  not apply to it. The fraction comes from the v1 (batch: production 1.1.6) Bracken file.
- **3.10:** the WGS depth QC is the sample-level WHO depth QC; a coverage gap in a sample that passes it is
  still judged by 3.2 and the 2.1 rules.
- **3.2:** deletions whose breakpoints are not resolved, IS6110 junctions and deletions past the 3′ end keep the
  2.1.0 result; lineage-associated deletions on the pinned list are not used for R.
- **Batch development options** `--accept-other-engine-evidence` and `--accept-evidence-settings-differences` are
  not for production or TB-GPDB runs; they are recorded whenever given (L24).
- **Batch mode QC columns:** `Q30_bases_rate_raw` is always `N/A` (no raw reads in a v1 folder); TB-GPDB side A
  can use the production 1.1.6 values instead.
- **Thread cap on small machines.** GMA installs and runs on a machine with a single logical CPU. The installation
  script chooses the number of threads for the machine (manual section 2.6). For an analysis, give `--threads` at
  or below the cap in the `capacity` line of `preflight` (with no load 70 % of the logical CPUs, at least 1; the
  default 16 passes only with about 23 or more logical CPUs); otherwise `run`, `interpret` and the batch commands
  stop at the start (exit code 2). The results do not depend on the thread settings (the c5 Hyb and Amp samples
  on one CPU gave byte-identical judgement files).
- **Internal references in the command help.** Some `--help` texts and settings descriptions still cite internal
  design sections (for example `§82` or `design v3`), and some engine files name the internal evidence
  repository. They change no behaviour and are cleaned up in 2.2.1.
- The 2.1.0 limitations stay unless listed above (2.1.0 release notes, Known limitations; manual section 9).

## Distribution

- Licence: the engine code is GPL-3.0-or-later (SPDX), as GMA 1.x. The full text is in the top-level `LICENSE`
  (new in 2.2.0; GNU GPL version 3, byte-identical to the GMA 1.x `LICENSE`, SHA-256 `3972dc97…`). The database
  bundles keep their own licences (`LICENSES/` of each bundle; data licence document). `LICENSE` is not an engine
  file: the engine fingerprints do not change.
- The package metadata declare the same licence:
  - `license = "GPL-3.0-or-later"` in the four `pyproject.toml` files, which now build with setuptools 77 or later. The
    wheels carry `License-Expression: GPL-3.0-or-later`.
  - `license: GPL-3.0-or-later` in the four conda recipes.
  - This changes 16 package-metadata lines and no source file, so the engine fingerprints do not change.
- Installer: `scripts/install_gma.sh` (Linux x86-64, also inside WSL2) creates the locked engine environment
  (offline with a package cache), installs the four packages without a package index, writes `gma_env.sh` and
  runs the start check and `scripts/gma_selfcheck.py`, a known-answer check on simulated reads (no sample data).
  It chooses its threads for the machine (`--threads auto`). Both scripts were run in the release gate G8 (clean
  installation); they are not engine files. Options: manual section 2.6.
- 2.2.0 is tagged locally and not published. The public distribution (GitHub `IRCGP-Lab/gma`, conda channel
  `shyun`) is made with 2.2.1, a clean-up version that gives the same judgements (internal names and paths
  removed from the engine files). The published tree is a `git archive` snapshot of the release commit; the
  development history is not published. The snapshot leaves out `.claude/`, `CLAUDE.md`, `docs/plans/` and the
  development scripts. Public snapshot check of the 2.2.0 documents commit (`scripts/public_tree_check.py`):
  316 files, sample IDs 0, forbidden files 0.
- Tests in the public snapshot: the unit tests of development tools that the snapshot does not ship
  (`test_public_tree_check.py`, `test_test550_*.py`) are left out, and the three general check scripts their
  tests need (`f10_check.py`, `determinism_compare.py`, `ntm_fraction_reference.py`) are shipped; this is applied
  to the public tree list before a public release (no engine change).

## Engine identity

| | Value |
|---|---|
| Release candidate | `2.2.0rc1`, version commit `cdd7e960047175e82ed991154ed9093eee39030c` |
| `--version` | `gmawgs 2.2.0rc1 (gma-core 2.2.0rc1; git cdd7e9600471; release; engine fingerprint 6995ea3e87e5)` (gmahyb `2bdbb7c7f1e1`, gmaamp `e21ee40ae230`) |
| Engine fingerprints (rc1) | gmawgs `6995ea3e87e50235f08f248d31a42c97a454d415db077c0d54b4cfbe7f571555`, gmahyb `2bdbb7c7f1e1047e7813f25dbc4600ee2a8f7d573d4b55f54fc1d753a2d46582`, gmaamp `e21ee40ae2304a36c643122350c1a690b0c08bc046dc51291af96671ffe3716d` |
| Release 2.2.0 | version commit `a3188cec85a20e6cd08f98fd5515090c99da3796` (version strings only); `--version` `gmawgs 2.2.0 (gma-core 2.2.0; git a3188cec85a2; release; engine fingerprint 41ae2b4adccf)` (gmahyb `bc28dfe0c0e9`, gmaamp `bb1176417d36`) |
| Engine fingerprints (2.2.0) | gmawgs `41ae2b4adccfb1d4110813713e9b383e114372b6cf0c429ab4853f8bc6106666`, gmahyb `bc28dfe0c0e912b593e01e94556fe7bd95e6457a8d1098ed4df654070c1296e7`, gmaamp `bb1176417d36ebdd1a4bca816a04f40a75a550baff5af955af9ff8d236da062a` (equal to the command trial on a copy of rc1 with the version strings 2.2.0) |
| Release gate | `release_gate_v2_2_0_v2` passed 9/9 (C0 and G1–G8) on 2026-12-06, evidence repository commit `06326fd`. The first run `release_gate_v2_2_0_v1` stopped at the input check C0 because its builder misread two fields of the release record; no check ran and the judgements were not concerned |
| Tag | `v2.2.0` (local; on the documents commit of these notes) |
