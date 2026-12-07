# Changelog

Development versions carried the `.dev` suffix (2.0.0.dev0) and then the
release-candidate suffix (2.0.0-rc1). Parameter changes are recorded here and
in the release notes (`docs/release/`).

## 2.2.1 (2026-12-07)

Public distribution of 2.2.0 (branch `v221` from tag `v2.2.0`). Same rules, release defaults and databases as
2.2.0; with the same inputs the judgement files are byte-identical to 2.2.0 except the two engine commit columns
of the provenance table. Details: `docs/release/RELEASE_NOTES_v2.2.1_en.md`.

### Changed
- Assay pack (PI decision 2026-12-07, scope 1): the twelve Hyb and Amp files (the three design BEDs of the
  wrapper packages, the spike-in FASTA with its five BWA index files and two BEDs, the GMA 1.x Amp QC BED) leave
  the public tree and the packages; they are given on request as `gma_assay_pack_1.0.0` (16 files with
  `MANIFEST.sha256`, pinned in `pins.toml` `[assay_pack]`). `gmahyb` and `gmaamp` `run` and `interpret` check the
  pack before the sample sheet: missing, exit code 10 (`AssayPackError`) and the GitHub Issues request message;
  changed, exit code 4. `preflight` shows `resource:assay_pack`. WGS does not need the pack; the batch commands
  are WGS only. The run manifest records `resources.assay_pack` (Hyb, Amp); the pack files are
  byte-identical to the 2.2.0 files, so the judgement files do not change. GitHub issue form
  `.github/ISSUE_TEMPLATE/assay_pack_request.yml`. The installer and the self-check look for the pack and treat
  Hyb and Amp as `NOT_INSTALLED` without it.
- `run.threads` default 0 = automatic (`--threads auto`): min(16, thread cap ÷ (chunks × jobs)), at least 1; the
  run manifest records `threads_source`. Logical CPUs = the CPU affinity of the process.
- User-visible texts (help, `config show`, errors, logs, stage reasons, VCF `##source`, BAM `@PG`) without
  internal design references; `EVIDENCE.json` input paths as they are; comments and docstrings without internal
  place words.
- One conda recipe `conda/recipes/gma` (2.2.1, noarch) instead of four placeholders; run requirements pinned to
  the exact versions of the environment lock (`==`; the engine checks the tool versions exactly).
- Test runner without laboratory defaults; strict public tree check; NTM fraction reference implementation 2.
- `tests/unit/test_judge.py`: the Hyb large-deletion test uses synthetic capture coordinates.
- Manuals and README: the batch mode is described as the batch reinterpretation of GMA v1 (1.1.6) WGS result
  folders (v1 files read, differences from `interpret`, which to use).

## 2.2.0 (2026-12-06)

Release of the v2.2 rules (registration document draft 5, PI approval 2026-12-03). Tag `v2.2.0` (local) on the
documents commit after the version commit `a3188ce` = release candidate 2.2.0rc1 `cdd7e96` with the version
strings and the licence metadata (the engine source differs from rc1 only in the version strings). 2.2.0 is
not published; the public distribution is 2.2.1 with the
same judgements. Details: `docs/release/RELEASE_NOTES_v2.2.0_en.md`.

Branch `v22`, with 2.1.0 merged (no rebase). The engine defaults of the new judgement keys are off (the
2.1.0 judgements). The assay profiles set the approved values of the v2.2 registration as the release
defaults (PI 12-03 night decision 19). With the keys-off configuration `tests/configs/keys_off_v2_1_<assay>.toml`
the decision files are those of 2.1.0, except the 7 QC columns below (keys-off round 6, 2026-12-04).

### Release defaults (assay profiles; PI 12-03 night 19, PI 12-04 am 1 and 2)
- WGS: 3.2 (breakpoint rule, scope `non_r`, lineage-associated deletion list), 3.10, 3.11 (`all`, 0.02), 3.4
  (`species.not_in_database_rule`), 3.6 `refilter`.
- Hyb: 3.2, 3.10, 3.11, 3.6 `refilter`.
- Amp: 3.5 `exclude`, 3.6 `refilter`.
- 3.1 (Hyb run-level check, `run_qc.*`) stays off in every profile. It is an experimental feature, not validated
  (it did not pass criterion 1 of the in-house registration check) and not a supported feature of 2.2.0.
  It will be redesigned in 2.3, including the `tier_after` display and the speed (PI 12-04 am 1; manual L23).

### Added (no change to results)
- `report` command: `gmawgs|gmahyb|gmaamp report --outdir <finished run folder> [--format both|html|pdf]`
  writes one self-contained HTML page per sample (`13_Report/<s>.report.html`) and its A4 PDF
  (`<s>.report.pdf`, printed from the same HTML) from the run's outputs only; the same run folder gives the
  same bytes. Read evidence of the R calls (WHO Group 1–2 variants and LoF deletions): in the HTML an
  offline igv.js viewer with the reads near each target embedded (at most 200 read pairs per target chosen
  by a hash of the read name, read names replaced, tags and read groups dropped); in the PDF a depth picture
  per target. Batch-mode run folders keep no alignment and get no viewer (the report says so).
- Location of the SpoTyping environment (WGS and Hyb `run`) for installations outside the laboratory: the
  setting `run.spotyping_prefix`, else the environment variable `GMA_V2_SPOTYPING_PREFIX`, else the folder
  `gma_spo_v2` next to the engine environment (the laboratory installation, unchanged; `pins.toml` no longer
  holds a laboratory path). The environment is still accepted only with the pinned lock SHA-256.
  `preflight --for run` shows where it was found and from which source; the run manifest records it
  (`resources.spotyping_env.prefix_from`).
- `11_Species/<s>.species_levels.tsv`: the group / species / subspecies scores of the panels' hierarchical
  report (for the report's identification cards). Other outputs unchanged.
- Provenance table (output map r6.15, `schemas/output_map_r6_15.tsv`): after `Evidence_engine_check` the
  settings of the v2.2 rules (`Breakpoint_rule`, `Breakpoint_scope`, `Breakpoint_window`,
  `Breakpoint_min_reads`, `Lineage_associated_deletions`, `Deletion_depth_QC_rule`, `NTM_allele_rule`,
  `NTM_allele_min_fraction`, `Run_LoB_rule`, `Run_LoB_factor`, `Run_genotype_check`,
  `Junction_artefact_action`, `Filtered_fastq_fallback`) and per sample `Run_id`, `Run_LoB`,
  `Run_genotype_match` and `Filtered_fastq_source`. Column 50 `Evidence_settings_check` (GPDB 049-1, below).
- The 7 QC columns (PI 12-03 night decision 24 (ga); output map R6.15-13 and -14): `Classified_rate`,
  `Total_bases_raw`, `Q30_bases_rate_raw`, `Total_bases_filtered`, `Q30_bases_rate_filtered`,
  `Duplicated_reads`, `Duplication_rate` have values instead of `N/A`. The new evidence stage `read_stats`
  writes `5_QC/<s>.read_stats.tsv` (values, source counts, `na_reasons`); `qc_summary.tsv` and the summary
  take the values. A value the inputs cannot give stays `N/A` (for example `Q30_bases_rate_raw` from a v1
  output folder), with the reason in `run_manifest.json` `not_applicable_columns`;
  `unimplemented_columns` is empty.
- `12_Coinfection/<s>.run_qc.tsv` (run_qc version 4): `genotype_best_sample` and `genotype_second_sample`.
- Batch mode, evidence settings check (GPDB 049-1): the evidence archive records the settings of every
  evidence stage (`EVIDENCE.json` stage `params`, evidence_pack version 4). `batch-interpret` compares them
  with its own settings. Scheduling keys are left out, and interpretation-only keys such as the v2.2 rule keys
  are not evidence settings. A difference, or an archive without stage params, refuses the batch with exit
  code 3 and the sheets in `<outdir>.evidence_check/`, as for another evidence engine (GPDB 045-3).
  - The provenance column `Evidence_settings_check` records `same settings (<n> compared)`.
  - The development option `--accept-evidence-settings-differences` interprets such archives. It is not for
    production or TB-GPDB batch runs and prints a warning. Whenever it is given, it is recorded in that
    column, even when the settings are the same (PI 12-04 am 2; manual L24).
  - The same now holds for the 2.1 development option `--accept-other-engine-evidence` (GPDB 045-3): it prints
    a warning, and whenever it is given every row of `Evidence_engine_check` records it
    (`same evidence layer; development option --accept-other-engine-evidence given` for archives of the same
    evidence layer; PI 12-04 am decision 2). In 2.1.0 a same-layer row read `same evidence layer` either way.

### Added (judgement rules; engine defaults off = the 2.1.0 judgements; release defaults above)
- Breakpoints of a definite partial deletion of a WHO LoF gene (v2.2 registration 3.2;
  `large_deletion.breakpoint_rule`, `_window`, `_min_reads`, `_scope`): split and soft-clipped reads give the
  junction; a resolved frameshift is R by the WHO LoF rule, an in-frame deletion U, and an exact WHO v3 row of
  the resolved deletion decides first; unresolved deletions, IS6110 junctions and deletions past the 3′ end
  keep the 2.1 result. The note gets '(breakpoints a-b, n bp, frameshift | in-frame | ...)'. Lineage-
  associated deletions (`large_deletion.lineage_associated_deletions`, a pinned design list) are not used
  for R. Batch mode stores the breakpoint reads in the evidence archive (`<s>.breakpoint_reads.tsv`, read
  names hashed; evidence layer version 5).
- Deletion-based R only with the sample depth QC (registration 3.10; `large_deletion.depth_qc_rule`): WGS
  `WHO_depth_QC` PASS, Hyb target median >= 15x and >= 95% of the target at 20x; otherwise the drug is
  'Not assessable (low depth)' with a note.
- NTM-derived alleles (registration 3.11; `coinfection.ntm_allele_rule` off | listed | all | all_vaf,
  `coinfection.ntm_allele_min_fraction` 0.02): with the NTM fraction of the v1 Bracken species file at or
  above the value, a WHO Group 1-2 R variant gives U with the note 'Possible NTM-derived allele (NTM fraction
  x, VAF v): not used for R'. The fraction is written for every sample to `8_Kraken2/<s>.ntm_fraction.tsv`
  (pinned Mycobacteriaceae taxid lists of the two first-round Kraken2 databases; in batch mode inside the
  evidence archive). The 5-decimal values are summed exactly as integer units of 1e-5 and compared with
  the threshold exactly; equal counts as at or above (`ntm_fraction_units`; PI 12-03 night decision 26 B,
  GPDB 054-1). A sample without a Bracken species file (Kraken2 report only) has no fraction, so the rule
  does not apply to it.
- Amp junction artefacts (registration 3.5; `amp.junction_artefact_action` note | exclude,
  `amp.junction_artefact_max_distance` 20, `amp.junction_artefact_min_softclip_fraction` 0.8): with exclude,
  an SNV with the note 'Near amplicon dropout: possible junction artefact' within the distance of an end of
  the dropout region and with at least that share of soft-clipped alt reads is left out of the call; its
  row stays in `variants.tsv` (Reported No) with the note 'Excluded from the call: junction artefact'.
- WGS species not in the database (registration 3.4; `species.not_in_database_rule`, WGS profile false): with
  the rule on, a WGS sample whose best ANI is below `species.ani_hold_min` (95), or whose ANI entry fails and
  whose primary loci reach no species threshold, is 'Mycobacterium sp.' (C) with `Species_confidence` low and
  the note 'Possible species not in database (nearest <species>, ANI <x>%)' (no ANI: the panel note). The hold
  band (95-96) and ANI above 96 keep the 2.1 call. Hyb and Amp are unchanged.
- **Experimental, not validated, off in 2.2.0 (PI 12-04 am 1):** run-level check of the H1 MTBC signal
  (registration 3.1, Hyb; `run_qc.lob_enabled`, `run_qc.lob_source`,
  `run_qc.lob_factor`, `run_qc.genotype_check`, `run_qc.genotype_min_positions`,
  `run_qc.genotype_min_concordance`, `run_qc.genotype_min_margin`, `run_qc.identical_genotype_note`,
  `run_qc.infer_run_from_read_names`): a new run-level stage `run_qc` runs once after `coinfection_reads` of
  every sample. Samples are grouped by the sheet column `run_id` (or the instrument, run number and flowcell
  of the first R1 read name); the sheet column `ntc` (yes | no) marks the blanks. An H1 candidate whose
  MTBC-only reads match the genotype of a same-run MTB sample keeps its tier without drug calls; one whose
  MTBC-specific fragment ratio and count are at or below the run blank (LoB) is not reported. Two MTB samples
  of a run with the same genotype get a note (calls unchanged). Per-sample `12_Coinfection/<s>.run_qc.tsv` and
  the run table `12_Coinfection/run_qc_runs.tsv`; the notes go to the summary `Note`. WGS and Amp: not
  applicable (`run_qc.infer_run_from_read_names` on stops with a configuration error). The runner now
  accepts stages with scope `barrier` in the sample stage list.

### Added (operations; engine default none = 2.1.0, release default refilter)
- Missing v1 filtered reads (registration 3.6; `upstream.filtered_fastq_fallback` none | refilter | bam;
  interpret and `run --from-bam`): when the v1 `2_Filtered_Fastq` reads are missing, the new stage
  `filtered_fastq` writes reads in their place for the species and H1 stages: refilter = the `run` trim command
  on the raw reads of the new optional sheet columns `fastq_r1` / `fastq_r2`; bam = `samtools fastq` from the
  v1 BAM (after duplicate removal for WGS and Hyb). Source table `2_Filtered_Fastq/<s>.filtered_fastq_source.tsv`.
  preflight checks that every such sample has what its replacement reads.
- Release default `refilter` (PI 12-04 am 2). A sample without raw reads in the sheet keeps the 2.1.0
  behaviour. `bam` is optional and only for samples with a v1 BAM. With `bam`, a sample without its v1
  filtered reads and without a v1 BAM stops `interpret` and `run --from-bam` before the start
  (`preflight failed: v1_filtered_fastq: ...`, exit code 4), not in the `filtered_fastq` stage (exit code 7).

### Changed (species database)
- gma_sdb 2.0.0-rc4 (MANIFEST SHA-256 `f2d9f8cf…`; v2.2 registration 3.7, V21-04): the group table of rc3
  with M. vulneris in MAC and M. toneyamaense in MUC. Every other file is byte-equal to rc3 (no genome,
  locus or Kraken2 rebuild). Hyb and Amp species categories can move from D (split across groups) to B;
  no judgement rule changes. The run manifest records the new version (`resources.gma_sdb`).

## 2.1.0 (2026-12-02)

Release of the v2.1 rules (PI 11-29 1; values approved on 11-30, criteria registration document 4; release
approved 12-02 on the determinism check and the terminal 1 gates). Tag `v2.1.0` (local) on the release commit
`a2c92e0` = integration candidate 5 `9633a4e` with the version strings (`6cffb3b`) and one release-notes line. Judgements change by the rules below
(development set 648 changes, sealed round 2 222 changed rows, in-house Hyb 184 changed rows, all in
pre-registered classes). Details: `docs/release/RELEASE_NOTES_v2.1.0_en.md`.

### Changed (judgement, default on)
- Nearby variants of one allele (gap <= 10 bp, span <= 30 bp, with an indel) are judged as one change from
  read haplotypes (E4); `6_Variant_Call/<s>.normalized.vcf` added, final VCF unchanged (L14).
- Catalogue lookup: exact amino-acid name before the overlap with sequence-less WHO deletions (L16);
  protein-level equivalence `Amino acid (equivalent)` (L15).
- A Bovis / Caprae lineage tie is decided by marker L175 (`lineage.caprae_tie_rule`).
- The MTBC gate is taken from the Kraken2 report when Bracken output is missing (E3,
  `species.kraken_report_gate`).
- MTBC gate read minimum (E1, `species.mtbc_gate_min_reads`: WGS 14473, Hyb 144.6, Amp 24.24).
- Hyb: mixed-infection tiers from a competitive alignment against H37Rv + 30 NTM genomes (H1 option (ra));
  trace = no drug calls, mixed = calls from the MTBC-specific reads.
- Hyb: hierarchical species report (`species.hierarchy_criteria_*`: group `loci>=1`, species
  `support_ratio>=0.5`), species not in the database, *M. abscessus* subspecies.
- LoF partial deletions: a definite partial deletion of a WHO LoF gene turns a drug it made 'Not assessable
  (low depth)' into R (start codon) or U; note 'Partial deletion detected: <gene> <a>-<b>'.

### Added
- Notes: WGS depth warning below a 50x genome median (`qc.wgs_depth_warning_median`), NTM-homologous
  positions (29 variants), Amp dropout for every target gene and the junction-artefact note (E8).
- Summary columns #13-#17 (`Species_level`, `Species_level_score`, `Species_candidates`,
  `Species_confidence`, `Mixed_infection_status`), Amp `Amplicon_pass_rate`; provenance table 18 -> 32 columns;
  output map r6.14; TB-GPDB output column spec v2.5.
- Batch mode: the dry run checks the v1 Kraken2 / Bracken and FastQC inputs (L20; `--dry-run-out`,
  `--dry-run-workers`); batch-interpret refuses archives of another evidence engine (GPDB 045-3).
- preflight `v1_filtered_fastq` check; `preflight --from-bam`; poly-G chemistry from the read names (E6);
  assessable-depth floor from the call DP of the run (E5).

### Unchanged
- Databases: gma_rdb 2.0.0-rc5, gma_ldb 2.0.0-rc2, gma_sdb 2.0.0-rc3. Heteroresistance lower bound 0.10, Amp DP 50.

## 2.0.1 (2026-11-28)

Maintenance release of 2.0.0 (PI syncs 18 and 19). Tag `v2.0.1` (local) on the
version commit `94f12d9`. With the default settings the calls and judgement
files are those of 2.0.0. Details: `docs/release/RELEASE_NOTES_v2.0.1_en.md`.

### Changed
- Batch evidence layer: read linkage of all allele pairs within 2 kb in one
  pass over the reads (`judge.phase.linkage_table`); same pairs, order and
  values, hours to minutes for samples with many low-frequency records (L17).
- Final and recall VCFs keep the bcftools header definitions (`##FILTER`,
  `##ALT`, `##INFO`, `##FORMAT`, `##contig`, path-free `##reference`); records
  unchanged (L18). Stage versions: `call` 2 -> 4, `pileup` 1 -> 2.
- An existing output folder of a GMA run continues without an option when the
  command, assay, batch, sample sheet, settings (scheduling settings excluded),
  resources and engine are the same; otherwise the run stops and lists the
  differences (exit code 4). `--resume` continues anyway, as in 2.0.0.
- The temporary file of an output written through stdout is made under
  `tmp/.stdout/` (a stopped run leaves no hidden file next to the outputs).
- Provenance table: engine commits from a work tree that was not clean are
  shown as `<commit>-dirty`.

### Added
- `upstream.call_*`: eight thresholds of the v1 calling block of `run` (§92 D4);
  assay defaults = the 2.0.0 values. `interpret` and the batch mode refuse a
  non-default value (exit code 2). New limitation L19.
- `--restart`: renames an existing GMA run folder to
  `<outdir>.prev_<UTC time>` (nothing removed) and starts again.
- `provenance/cleanup/<s>.call_work.tsv`: the files the call stage removes with
  its work folder (name, size, SHA-256), copied into `run_cleanup.tsv`.

### Unchanged
- Databases: gma_rdb 2.0.0-rc5, gma_ldb 2.0.0-rc2, gma_sdb 2.0.0-rc3 (PI sync 19).

### Documentation
- Batch runbook and user manual: what `--dry-run` does not check (files inside
  the v1 folders; a folder without Kraken2 and Bracken output passes the dry run
  and fails `v1_inputs`, unit test); continuing a run; L17 resolved. New
  limitation L20 (also in 2.0.0): the dry run does not catch Kraken2-failure
  samples; exit code 7 fails only that sample, the other samples finish, the
  batch tables of that run are not made (`batch-run`: exit code 1, nothing
  merged); a stat-only check is a candidate for the next version. User manual
  (ko): section 5.5 moved back after 5.4. Data licences draft 2.1: MIT notices
  kept in the document, gma_sdb table licence at the public release.

## 2.0.0 (2026-11-27)

First release of GenoMycAnalyzer 2, for research use inside the institute
(PI decision, sync 17). Tag `v2.0.0` (local). What it contains, its validation
and its known limitations: `docs/release/RELEASE_NOTES_v2.0.0_en.md`.

### Changed
- Version strings `2.0.0-rc1` -> `2.0.0` (four `__version__`, four package
  `version`, three wrapper `gma-core` pins) and the build-status label
  `BUILD_STATUS` `release candidate` -> `release`. No other engine file differs
  from `3c76d72`, the engine of the sealed evaluation and of test550.

### Added (outside the engine files)
- `scripts/restore_vcf_header_definitions.py` and
  `scripts/vcf_header_definitions_v2_0.txt`: 2.0 workaround for the VCF headers
  without INFO / FORMAT definitions (limitation L18; fixed in 2.0.1).
- `scripts/check_kraken2_db.py`: checks a user-supplied WGS Kraken2 standard
  database against the pinned hashes.
- Installation guide, user manual (ko/en) and release notes.

## 2.0.0-rc1

- The changes from 2.0.0.dev0 to 2.0.0-rc1 are recorded in the development
  decision records, not in this file.

## 2.0.0.dev0 (development)

### Added
- Species identification with gma_sdb (TASK step 10; DECISIONS §87-§89): package `gma_core.species`
  (gma_sdb reader and SPEC format check, locus judgement by competitive alignment, consensus and blastn
  identity, categories A-E with the group table and exception rules, WGS second round with gma_sdb
  Kraken2 / Bracken and SKESA + skani ANI, mixture display), interpret stages `species_reads`,
  `species_loci`, `species_ani`, `species_call`, summary columns of output map r6.6, `species.*`
  parameters, tools minimap2 2.31, SKESA 2.5.1, skani 0.4.0 (blastn 2.17.0 of the lock), fixture
  gma_sdb and tests.
- Development environment `gma_v2_dev` (conda-forge, bioconda): requirement
  spec, explicit lock with MD5, tool-version comparison with the v1 lock,
  network access record (`env/`).
- Engine skeleton `gma_core`: CLI, configuration (TOML, precedence, overridable
  checks, resolved JSON, non-default list), sample sheets, input manifest
  (ported from the earlier v2 prototype), resource pins and MANIFEST verification,
  preflight, runner with stage manifests and resume, run manifest, output
  schemas from output map r5.
- Wrappers `gmawgs`, `gmahyb`, `gmaamp` with assay profiles.
- Resource pins: `gma_rdb 2.0.0-rc2`, `gma_ldb 2.0.0-rc2` (database repository b0c6496).
- `interpret` skeleton: v1 input inventory per sample and the batch summary
  table with the full v2 column schema.
- Tests: unit, integration (synthetic H37Rv reads), regression (outside git).
- F10 (TASK B): interpret stages `species` (first Bracken run, v1 top-species
  rule), MTBC gate computed from Bracken (v1 labels and cutoff), `qc` (v1 QC
  values and QC_Status); the summary table has a row for every sample, with
  `N/A` and a Note for samples where MTBC was not detected.
- `scripts/f10_check.py` (development-set criteria a-e) and F10 regression test.
- F10 additions (DECISIONS §79): Note `MTBC not detected (fraction <x> < <cutoff>)`;
  MTBC gate by taxonomy ID (pinned MTBC taxid list per Kraken2 database, subtree of
  taxid 77643, built from `taxo.k2d` by `scripts/build_mtbc_taxids.py`; the 11 v1
  labels kept for the v1 comparison only); numeric species and QC thresholds
  user-overridable (`species.mtbc_gate_min_fraction`, `species.bracken_threshold`,
  `qc.*`), `species.kraken2_db` and `species.mtbc_root_taxid` not; `--batch` and
  `--resources` approved (§79).
- F13 stage 1 (DECISIONS §72, §79): interpret stages `depth` (v1 variant-calling
  pileup depth of every A/B-set position from the v1 BAM), `assessability`
  (rules A, B, C; `low_depth.rule` without default, `low_depth.min_depth` per
  assay), batch `assessability_table`; stage status `not_applicable` for samples
  below the MTBC gate; pinned reference `NC_000962.3`; `scripts/f13_dp_check.py`
  (v1 INFO/DP agreement) and `scripts/f13_stage1_summary.py` (distributions).
- F10 follow-up (DECISIONS §80, §81): Bracken-failure values (Species and lineage
  `Not determined`, drug columns `Not assessable (sample QC failed)`, QC_Status FAIL,
  Note `Species not determined (<n> classified reads)`); mixed/contamination flag
  (`qc.mixed_min_mtbc_fraction`, per-assay T, provisional for Hyb and Amp; Note and QC
  summary fields; profile `[provisional]`); `scripts/mixed_flag_threshold.py`; output map
  r6 (`schemas/output_map_r6.tsv`, `scripts/build_output_map_r6.py`); README section on
  comparing with TB-Profiler (v2 does not run it).
- F13 follow-up (DECISIONS §81): rule B+ (`low_depth.rule=B+`; B, or any Group 1 /
  RRDR position below); large deletions left out of the depth-judged B positions
  (`b_large_deletion_excluded`); Amp effective depth with primer-derived bases
  soft-clipped (`low_depth.primer_bed`, `samtools ampliconclip --both-ends`).
- F9 (DECISIONS §74, §79, §81): package `gma_core.variants`; normalisation
  (`bcftools norm -f <ref> -m-`, position-based trimming, Python cross-check;
  §71 caller forms and §52 examples tested); allele recount (v1 mpileup + AD/ADF/ADR over
  +-5 kb windows; fragments as gates 3e87d4e/eb41e56; v1 merge products decomposed);
  same-codon MNV merging (`variants.mnv_min_cooccurrence` 0.90 of informative fragments);
  annotation (SnpEff 5.2 gma_rdb DB, WHO-gene selection layer, bcftools csq check; v2db
  tests reproduced); catalogue round trip; interpret stage `variants` (fast path on v1
  calls, `<s>.variants_annotated.tsv`).

### Changed
- `interpret` needs `--set low_depth.rule=A|B|C` (no default until the PI decides).
- Parameters: `species.mtbc_labels` removed (labels are not a parameter);
  `species.kraken2_db`, `species.mtbc_root_taxid`, `species.bracken_threshold`
  added. Stage versions: `species` 2, `summary` 3 (resume re-runs them).
