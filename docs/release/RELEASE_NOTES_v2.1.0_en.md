# GenoMycAnalyzer (GMA) 2.1.0 — release notes

> Release 2.1.0, 2026-12-02 (PI 12-02 am: release approved on the determinism check G1 and the terminal 1 gates
> G6 A1-A3; tag after the release gate). Research use inside the institute, as 2.0.x; tag `v2.1.0` (annotated,
> local; no push) on the release commit `a2c92e0` that the release gate evaluated ("Engine identity"). This final
> text was committed after the tag (documents only). Written for integration candidate 5 `9633a4e` (branch `v21`;
> candidate 3 `b04cfbb` + the two Hyb species changes). After the tag: TB-GPDB test550 (terminal 2; results in
> Validation and "How many", documents commit of 12-02) and the in-house WGS re-evaluation (terminal 1, evidence
> repository `4b12475`; results in Validation and "How many", documents commit of 12-03). Release
> order as for 2.0.x: integration candidate, terminal 1 gates (in-house Hyb and Amp re-evaluation,
> development-set regression, sealed round 2 once), version commit, release gate, local tag (procedure
> `docs/plans/V2_1_RELEASE_PROCEDURE.md`). Drafts 1-6 (2026-11-29 to 12-02) are in the git history.

## Summary

GMA 2.1.0 fixes the judgement rules, the report columns and the parameters that 2.0 left open (PI 11-29 1), with
the values approved on 11-30 (criteria registration document, section 4).

With the default settings, judgements change as follows (how many: Validation; development set 648 changes,
sealed round 2 222 changed rows, in-house Hyb 184 changed rows, in-house WGS 6 changed rows with the tag, all in
pre-registered classes).
- **WGS** (including the TB-GPDB batch mode): nearby indels of one allele are judged as one change (E4: an LoF R
  from two frameshift records can go); some over-calls R → U by the catalogue lookup order (L16); Bovis / Caprae
  lineage ties are decided by marker L175 instead of left open; samples with a Kraken2 report but no Bracken
  output get an MTBC gate from the report (E3; 2.0: not evaluated); samples with fewer than 14,473 Bracken MTBC
  reads are not called MTBC (E1); a drug left 'Not assessable (low depth)' by a definite partial deletion of its
  WHO LoF gene becomes R (deletion on the start codon) or U. Notes only: depth warning below a 50x genome median,
  NTM-homologous positions, the partial-deletion note on drugs that keep their call.
- **Hyb**: the same rules (E1 at 144.6 reads; no depth warning) and the Hyb-only rules: mixed-infection tiers from
  the competitive alignment (H1 option (ra): an NTM-rank-1 sample with an MTBC fraction >= 0.02 is, by its
  MTBC-specific fragment ratio and loci, MTBC not detected, MTBC trace — no drug calls — or mixed — drug calls from
  the MTBC-specific reads), hierarchical species report with species-level criteria (species when at least half
  of the assessed primary loci support it, else the group when a locus supports it), species not in the database,
  *M. abscessus* subspecies.
- **Amp**: E4 and the lookup order, E1 at 24.24 reads, E3, the Bovis / Caprae rule; amplicon dropout notes for
  every targeted gene (notes only). Amp has no large-deletion calls, so the partial-deletion rule does not apply.

Highlights:
- Judgement rules (default on): nearby variants of one allele merged (E4), catalogue lookup by exact
  amino-acid name before the overlap with sequence-less deletions (L16) and protein-level equivalence (L15),
  the Bovis / Caprae lineage tie decided by marker L175 (V21-01), the MTBC gate from the Kraken2 report when
  Bracken output is missing (E3, all assays), *abscessus* subspecies reported by Hyb.
- Approved values (PI 11-30, registration document 4): MTBC gate read minimum (E1: WGS 14,473, Hyb 144.6,
  Amp 24.24 Bracken MTBC reads); Hyb mixed-infection tiers from the competitive alignment (H1 option (ra): an
  NTM-rank-1 sample with an MTBC fraction >= 0.02 is aligned against H37Rv + 30 NTM genomes whatever its
  gate; trace at an MTBC-specific fragment ratio >= 0.2125 with >= 3 loci, mixed at >= 0.60 with resistance
  from the MTBC-specific reads); Hyb species criteria (species: support ratio >= 0.5, that is at least half of
  the assessed primary loci support the species, PI 12-01; group: loci >= 1, a group-level locus result
  counting for its group) and species not in the database; NTM-homologous position list (29 variants, note only). Frameworks that keep 2.0: per-amplicon
  QC (E2), noise position list, heteroresistance 0.10, Amp DP 50.
- LoF partial deletions (PI 11-30, definition pm 3 and pm 5): for a definite partial deletion of a WHO LoF gene
  (median depth of the deletion region at most 0.1 x the sample median depth), in WHO v3 mode a drug that the
  deletion made 'Not assessable (low depth)' is now R by the WHO LoF rule when the deletion overlaps the start
  codon, else U; other drugs keep their call; such a deletion gets the note 'Partial deletion detected: <gene>
  <start>-<end>'. Other partial deletions keep the 2.0 rule. The frame is not judged from the depth run (its
  ends are not breakpoints; breakpoint-level deletions are a v2.2 candidate). The literature mode keeps its rule.
- WGS depth warning (PI 11-30 pm 5): a WGS sample that passes the WHO depth QC with a genome median depth below
  50x gets the note 'Sample depth below 50x: minority variants (VAF 0.10) and partial deletions may be missed'
  (calls unchanged; a FAIL sample keeps only its FAIL note).
- Safeguards: the assessable depth threshold never goes below the call DP of the run that made the calls (E5);
  the batch interpretation refuses evidence archives of another evidence engine (GPDB 045-3).
- Checks and notes: the batch dry run reads the v1 input folders (L20 resolved), poly-G chemistry from the
  read names (E6), amplicon dropout notice for every Amp gene and the junction-artefact note (E8); preflight
  tells beforehand when the v1 filtered reads that interpret and run --from-bam need are missing (reading
  other reads in their place is a v2.2 candidate).
- Output: five summary columns (#13-#17), `Amplicon_pass_rate` (Amp), rule settings in the provenance table
  (18 → 32 columns), `6_Variant_Call/<s>.normalized.vcf`; output map r6.14; TB-GPDB output column spec v2.5.

## Changes

Commits on branch `v21` (registration document 4 lists them with the rules). "Default" = the setting of the
release; "2.0" = same judgement as 2.0.1 with that default.

### Judgement rules

| Item | What | Key (default) | Commit |
|---|---|---|---|
| E4 + L14 | nearby variants (gap <= 10 bp, span <= 30 bp, one indel at least) counted as read haplotypes; one allele per haplotype; final VCF unchanged, `normalized.vcf` added | `variants.nearby_merge_max_gap` 10, `variants.nearby_merge_max_span` 30 | `daba960` |
| L16, L15 | lookup order Nucleotide → Amino acid → Amino acid (equivalent) → Nucleotide (overlap) → Rule | (rule) | `daba960` |
| V21-01 | Bovis / Caprae tie decided by L175 | `lineage.caprae_tie_rule` (true; false = 2.0) | `7858cc1`, `332693f` |
| E3 | MTBC gate from the Kraken2 report without Bracken output | `species.kraken_report_gate` (true; §81 change) | `918a51a`, `738cd2e` |
| massiliense | Hyb reports *abscessus* subspecies | `species.report_abscessus_subspecies_panel` (Hyb true) | `6fd1da2` |
| E5 safeguard | assessable threshold = max(gma_rdb value, v1 call DP from the VCF header; unknown: v1 launcher value) | (rule; equal by default) | `bc8df1c` |
| LoF partial deletions | definite deletions only (`large_deletion.partial_max_depth_ratio` 0.1): whov3: a drug made not assessable by a partial deletion of its WHO LoF gene -> R (deletion on the start codon, WHO LoF rule) or U; other drugs keep their call; note on every such deletion; the frame is not judged from the depth run | (rule) | `cdfaa8c`, `8454498`, `b04cfbb` |
| WGS depth warning | note below a genome median of 50x on WHO-QC-passed samples | `qc.wgs_depth_warning_median` (0; WGS 50) | `b04cfbb` |

### Frameworks and the approved values (PI 11-30)

| Item | Key(s) (engine default; profile values) | Commit |
|---|---|---|
| E1 MTBC gate read minimum | `species.mtbc_gate_min_reads` (0; WGS 14473, Hyb 144.6, Amp 24.24; reads >= the value) | `4a77d16`, `cdfaa8c` |
| H1 mixed-infection tiers | `species.coinfection_rule` (false; Hyb true), `species.coinfection_trace_min_reads`, `species.coinfection_mixed_min_reads` (0) | `09608e6` |
| H1 option (ra): tiers from the competitive alignment | `species.coinfection_tier_basis` (bracken_reads; Hyb competitive_ratio), `species.coinfection_entry_min_fraction` (0; Hyb 0.02), `coinfection.trace_min_ratio` (0; Hyb 0.2125), `coinfection.mixed_min_ratio` (0; Hyb 0.60), `coinfection.tier_min_loci` (0; Hyb 3; rrs and rrl not counted) | `cdfaa8c` |
| H1 option 2: MTBC-specific reads (competitive alignment) | `coinfection.mtbc_only_reads` (true), `coinfection.ntm_reference_species` (30 NTM, PI 11-30; one gma_sdb genome per species: species-level row, else the nominate subspecies, then type, assembly level, not fragmented, fewer contigs, ref_id), `coinfection.min_score_margin` (0), `coinfection.competitive_min_ntm_fraction` (0 = mixed tier only); reference and bwa index per output folder and reference list (`coinfection/reference/<key>/`); bwa `-K` fixed (same output for any thread count) | `a5485b5`, `9de05fc`, `bc8df1c`, `452d38f`, `44f5776` |
| Hierarchical species report | `species.hierarchy_criteria_{group,species,subspecies}` (empty; Hyb `loci>=1`, `support_ratio>=0.5`, empty). Metric `support_ratio` = supporting / assessed primary loci (PI 12-01: option 1 replaced option 2 `loci>=2` after the development-set regression, before sealed round 2). A group-level locus result supports its group (fixed 12-01: before, a Hyb sample supported only by group-level loci became 'Mycobacterium sp.') | `281c1ab`, `80b8ae1`, `9633a4e` |
| Species not in the database | `species.not_in_database_rule` (false; Hyb true) | `281c1ab` |
| E2 per-amplicon QC | `qc.amp_amplicon_min_median_depth`, `qc.amp_min_amplicon_pass_rate` (0) | `409773c` |
| Position lists (note only) | `coinfection.homologous_positions` (terminal 1's 29 variants, pinned design file), `variants.noise_positions` (none); `_action` note | `332693f`, `cdfaa8c` |
| heteroresistance lower bound | gma_rdb `interpretation.heteroresistance_lower_bound_<assay>` (0.10, rc5 unchanged) | — |

### Checks, notes and batch mode

| Item | What | Commit |
|---|---|---|
| L20 | dry run lists the v1 Kraken2 / Bracken and FastQC inputs; FAIL = exit code 3 with `--dry-run-out` sheets; `--dry-run-workers`; batch-run error names `--restart` | `6e98f51`, `2caf936` |
| GPDB 045-3 | batch-interpret refuses archives of another evidence layer (gma-core major.minor and every evidence stage version); exit code 3 with sheets; `--accept-other-engine-evidence` (development) | `738cd2e` |
| E6 | poly-G assessment by instrument chemistry from the first read name | `03454aa`, `964c17f` |
| E8 | Amp `Amplicon dropout` for every gene of the target; `Near amplicon dropout: possible junction artefact` | `3e8cc5f`, `6eaf8b0` |
| V21-08, V21-10 | Hyb group-level note (WGS recommended); one-locus D wording | `c237761` |
| preflight `v1_filtered_fastq` | `preflight --for interpret` and `--for run --from-bam` (new option) check the v1 `2_Filtered_Fastq/<v1 name>_Filtered_R{1,2}.fastq.gz`: FAIL for Hyb and Amp with the species module (their species stages stop without them), else WARN (WGS second-round species stages, H1 tier alignment of a candidate without a v1 BAM) | `b04cfbb` |

### Fixes during the integration (no judgement change)

| Item | What | Commit |
|---|---|---|
| H1 MTBC-only files | the sample column of `12_Coinfection/<s>.mtbc_only.vcf` and the `@PG` lines of `<s>.mtbc_only.bam` held the output folder path, so the same input in two folders gave different bytes (found by the determinism check, round 1) | `15f1249` |
| Determinism comparison tool | `scripts/determinism_compare.py` (not an engine file): rules N0-N12 (N12: file-by-file listed paths and times, PI 11-30 pm 5) | `cbaea5d`, `b04cfbb` |

## New settings (keys and defaults)

Every key is in `provenance/resolved_config.json` of each run with its value and origin. "Engine" = the gma-core
default; the assay columns are the values of the wrapper profiles (`packages/<wrapper>/src/<wrapper>/profile.toml`;
"=" same as the engine default). "2.0 behaviour" = the value that gives the 2.0.1 judgement.

| Key | Engine | WGS | Hyb | Amp | 2.0 behaviour | Provenance column |
|---|---|---|---|---|---|---|
| `variants.nearby_merge_max_gap` / `variants.nearby_merge_max_span` | 10 / 30 | = | = | = | span 0 (no merge) | — |
| `lineage.caprae_tie_rule` | true | = | = | = | false | — |
| `species.kraken_report_gate` | true | = | = | = | false | `Kraken_report_gate` |
| `species.mtbc_gate_min_reads` | 0 | 14473 | 144.6 | 24.24 | 0 | `MTBC_gate_min_reads` |
| `species.coinfection_rule` | false | = | true | = | false | `Coinfection_rule` |
| `species.coinfection_trace_min_reads` / `species.coinfection_mixed_min_reads` | 0 / 0 | = | = | = | — | `Coinfection_trace_min_reads`, `Coinfection_mixed_min_reads` |
| `species.coinfection_tier_basis` | `bracken_reads` | = | `competitive_ratio` | = | — | `Coinfection_tier_basis` |
| `species.coinfection_entry_min_fraction` | 0 | = | 0.02 | = | — | `Coinfection_entry_min_fraction` |
| `coinfection.trace_min_ratio` / `coinfection.mixed_min_ratio` | 0 / 0 | = | 0.2125 / 0.60 | = | — | `Coinfection_trace_min_ratio`, `Coinfection_mixed_min_ratio` |
| `coinfection.tier_min_loci` | 0 | = | 3 | = | — | `Coinfection_tier_min_loci` |
| `coinfection.mtbc_only_reads` | true | = | = | = | false (all reads and a note) | `Coinfection_MTBC_only_reads` |
| `coinfection.competitive_min_ntm_fraction` | 0 (off: mixed tier only) | = | = | = | 0 | `Coinfection_competitive_min_NTM_fraction` |
| `coinfection.ntm_reference_species` | 30 NTM species | = | = | = | — | run manifest `resources.coinfection_panel` |
| `coinfection.min_score_margin` | 0 | = | = | = | — | — |
| `coinfection.homologous_positions` / `_action` | `design:ntm_homologous_positions` (29 variants) / `note` | = | = | = | empty list | — |
| `variants.noise_positions` / `_action` | empty / `note` | = | = | = | empty | — |
| `species.not_in_database_rule` | false | = | true | = | false | `Not_in_database_rule` |
| `species.hierarchy_criteria_group` / `_species` / `_subspecies` | empty | = | `loci>=1` / `support_ratio>=0.5` / empty | = | empty | — |
| `species.report_abscessus_subspecies_panel` (2.0 key) | false | (not a panel) | true | = | false | — |
| `large_deletion.partial_max_depth_ratio` | 0.1 | = | = | (no deletion calls) | — (no partial-deletion rule) | — |
| `qc.wgs_depth_warning_median` | 0 (off) | 50 | = | = | 0 | — |
| `qc.amp_amplicon_min_median_depth` / `qc.amp_min_amplicon_pass_rate` | 0 / 0 | = | = | = | 0 / 0 | — (`Amplicon_pass_rate` `-`) |

- Not settings: the E5 floor (from the VCF header of the calls), the start-codon rule and the "made not assessable
  by the deletion" condition of the partial-deletion rule (registration 3.12d), the E8 dropout rule (uses
  `large_deletion.min_length` and the Amp assessable threshold).
- New command-line options: `--dry-run-out`, `--dry-run-workers` (batch-run, batch-evidence), `--accept-other-engine-
  evidence` (batch-interpret; development only), `preflight --from-bam` (with `--for run`).
- The values of the E1 and H1 keys were fitted on development data (registration document 4); their checks are in
  Validation.

## Output changes

- Summary table: `Species_level`, `Species_level_score`, `Species_candidates`, `Species_confidence`,
  `Mixed_infection_status` after `Species_erm41_state` (#13-#17; GPDB 045). Amp: `Amplicon_pass_rate` after
  `Target_20X_rate`. Consumers read columns by name.
- Provenance table: `MTBC_gate_min_reads`, `Coinfection_rule`, `Coinfection_trace_min_reads`,
  `Coinfection_mixed_min_reads`, `Not_in_database_rule`, `Kraken_report_gate`, `Coinfection_MTBC_only_reads`,
  `Coinfection_competitive_min_NTM_fraction`, `Coinfection_tier_basis`, `Coinfection_entry_min_fraction`,
  `Coinfection_trace_min_ratio`, `Coinfection_mixed_min_ratio`, `Coinfection_tier_min_loci` (R6.14-6),
  `Evidence_engine_check` (18 → 32 columns).
- `variants.tsv`: `Overlap_level` value `Amino acid (equivalent)`; merged-allele rows (E4); the large-deletion row
  of a definite partial deletion gives `RAV`, `WHO_group`, `Evidence_level` and `Resistance_level` per drug.
- Drug calls: `<gene>_deletion` in `Mutation` only where the deletion decided the call (R or U, GPDB 046-1).
- Notes: lineage tie, E1 / H1 / E3 gate notes, H1 (ra) tier notes with the MTBC-specific fragment ratio and loci,
  H1 DR-source notes, position-list notes, junction-artefact note, 'Partial deletion detected: <gene> <a>-<b>'
  (deletion row and the drug calls of its drugs), 'Sample depth below 50x: minority variants (VAF 0.10) and partial
  deletions may be missed' (WGS summary). The depth warning has no column: FAIL = `WHO_depth_QC` FAIL, WARN =
  `WHO_depth_QC` PASS and `Genome_median_depth` < 50, else PASS.
- Files: `6_Variant_Call/<s>.normalized.vcf`, `5_QC/<s>.amplicon_depth.tsv` (Amp), `12_Coinfection/` (H1 option
  2 and H1 (ra) candidates; `coinfection.tsv` `panel` = `<species>|<ref_id>|<genome SHA-256>` per listed species,
  `reference_key`, `panel_selection`, and for (ra) `read_source`, `mtbc_ratio`, `tier_loci`, `tier_loci_list`,
  `coinfection_tier`, `dr_reads`; run manifest `resources.coinfection_panel`), `species_call.tsv` fields
  `mtbc_reads`, `mtbc_min_reads`, `coinfection_status` (value `competitive_candidate` for (ra)).
- preflight report line `v1_filtered_fastq` (`PASS`, `WARN` or `FAIL`).
- Output map r6.14 (`schemas/output_map_r6_14.tsv`, changes R6.14-1 to R6.14-6); TB-GPDB output column spec v2.5
  (delivered after the tag).

## WGS impact

In the order of PI 11-30 night item 1, then the other items. "How many": the per-class counts of the development
set are in terminal 1's regression record (evidence repository `df6fac7`: 648 changes in pre-registered classes,
unclassified 0; "dev. set: T1 record" below). "test550 with the tag": TB-GPDB test550 run with the tag on 12-02,
side A 547 samples against 2.0.1 side A (545 samples in both), side B test T150 (150) against the 2.0 bundle.
"In-house WGS with the tag": terminal 1's re-evaluation of the 691 in-house WGS samples with the tag on 12-02,
against in-house 2.0.1 (evidence repository `4b12475`).

| Item | WGS judgement with the default settings | Batch mode (TB-GPDB) | Where it shows | How many |
|---|---|---|---|---|
| E4 nearby variants | two or more nearby variants with an indel in one protein gene (gap <= 10 bp, span <= 30 bp) are counted as read haplotypes, one allele per haplotype: two frameshift records of one molecule become one in-frame change, so an LoF R can go; the merged allele is looked up as such | yes (evidence layer records; 2.0.x evidence archives are refused, re-run the evidence layer) | `variants.tsv` rows, drug calls | dev. set: T1 record; test550 with the tag: no drug call change from this item (every test550 call change is an LoF partial deletion); `variants.tsv` rows only in the old / only in 2.1.0 (all items together): side A 50 / 10, side B 15 / 3, all from this item (addendum of 12-02: merged alleles, their components and minor records in the merge window; L15 / L16, deletions and others 0); in-house WGS with the tag: no drug call change from this item; nearby variants merged in the Mutation columns of 4 samples (cause level, POST_HOC) |
| L15, L16 lookup | L16: an exact amino-acid name match to a WHO entry comes before the overlap with a WHO deletion without sequence: some over-calls R → U (gid p.Pro84_Arg137del, ethA p.Met263_Phe320delinsIle). L15: an in-frame change in a repeat that gives the same protein as a WHO entry takes that entry (`Amino acid (equivalent)`; group 3 from the list; rpoB p.Pro15_Ser16insSerPro U either way) | yes | `WHO_group`, `Overlap_level`, drug calls | dev. set: T1 record; test550 with the tag: no drug call change from this item; `Amino acid (equivalent)` 0 rows; in-house WGS with the tag: no drug call change from this item |
| Caprae lineage | a Bovis / Caprae score tie (2.0: left open) is decided by marker L175 → Caprae or Bovis, with the note 'Lineage: Bovis/Caprae tie decided by marker L175 (<allele>): <lineage>'; drug calls unchanged (the *M. bovis* PZA note follows the lineage) | yes | `Main_lineage`, `Sub_lineage`, `Note` | terminal 1 §73-5 re-check: 12/12 and 6/6; sealed round 2: criterion M_CAPRAE met 28/28 in WGS, Hyb and Amp, class 3.3 56 changed rows per configuration (evidence repository `27c4c3b`); dev. set: T1 record; test550 with the tag: no tie; in-house WGS with the tag: sample fields (lineage included) unchanged |
| LoF partial deletions | definite deletions only (region median depth <= 0.1 x the sample median depth = `Genome_median_depth`): a drug that the deletion made 'Not assessable (low depth)' → R when the deletion overlaps the start codon (WHO LoF rule), else U; drugs with an S (or another call) keep it and get the note 'Partial deletion detected: <gene> <start>-<end>'; other partial deletions as 2.0 (reference only, the drug can stay not assessable) | yes (interpretation layer; token `<gene>_deletion` and the deletion row unchanged, GPDB 046-1) | drug columns, `variants.tsv` deletion row, `Note` | terminal 1 with `b04cfbb` (definite deletions; drug calls that change, 11-30, evidence repository `d65da7c`): 550 side A R 11 (ETO 9, PZA 2), U 9 (STM 4, CAP 2, PZA 2, ETO 1); side B R 12 (ETO 10, PZA 2), U 9; in-house WGS R 0, U 6 (all pncA). test550 with the tag: side A the same (R 11, U 9; the derived PTO R 9, U 1; 30 calls), side B T150 R 1 (PZA), U 3 (STM 2, CAP 1), each 'Not assessable (low depth)' before; drug rows with the note 'Partial deletion detected': side A 80 (28 samples), side B 18 (6 samples). In-house WGS with the tag: as expected, R 0, U 6 (all PZA, class 3.12d; pDST R 3, S 3); the deletion label newly on 2 rows already R (katG 1, pncA 1). The value 0.1 was set with in-house data (overfitting marked, Validation) |
| E1 | samples whose summed Bracken MTBC reads are below 14,473 (fraction gate passed) become 'MTBC not detected (MTBC reads n < 14473)', drugs N/A | yes (evidence layer species stage) | gate, `Note` | terminal 1: none among the normal MTB samples, 550 A and B 0 near the minimum; dev. set: T1 record; in-house Hyb: none below the minimum (A3); test550 with the tag: 0 (side B: all 150 MTBC detected); in-house WGS with the tag: 0 rows (the 667 samples called MTBC have at least 35,192 MTBC reads; the 24 others were decided by the fraction gate) |
| Depth warning | none (note on WHO-QC-passed samples below a 50x genome median) | yes (interpretation layer) | `Note`; no new column: `WHO_depth_QC` and `Genome_median_depth` give FAIL / WARN / PASS | note only (no call changes); dev. set: T1 record; test550 with the tag: side A 12 samples, side B 4; in-house WGS with the tag: 11 samples (CMC 1, KNIH 10), 0 call changes |
| New columns | summary #13-#16 `N/A` in batch mode (species module off), #17 `Mixed_infection_status` from the gate (`-` with H1 off); columns after #12 move by 5 (WGS 93 → 98); provenance table 18 → 32 columns; no column for the depth warning | yes | summary, provenance table | every sample (no judgement change) |
| E3 | samples with a Kraken2 report but no Bracken output get a gate from the report (2.0: not evaluated); drugs are judged when it passes | yes (report-only folders); folders without any Kraken2 output still fail the dry run (L9, L20) | gate, `Note`, `QC_Status` FAIL | dev. set: T1 record; test550 with the tag: 0 |
| H1 | none (off for WGS) | — | — | — |
| E5 | none (equal thresholds) | yes | provenance | — |
| heteroresistance | none (0.10 kept, PI 11-30) | — | — | — |
| NTM-homologous position list | none (note 'NTM-homologous position (list)' on variants at the 29 listed positions) | yes | `variants.tsv` `Note` | dev. set: T1 record; test550 with the tag: side A 259 samples (568 variant rows), side B 69 (166) |

## Databases

- gma_rdb 2.0.0-rc5, gma_ldb 2.0.0-rc2, gma_sdb 2.0.0-rc3: no rebuild. The approved values change no gma_rdb table
  (heteroresistance 0.10 and the Amp thresholds kept, so no rc6); the LoF partial-deletion rule, the E1 and H1
  values and the position list are in the engine and its profiles (H2 / H3: no change, PI 11-29 am 3).

## Validation

Registration document sections 5-6. Terminal 1 release-gate evidence list evidence repository `118c5da` (A1 `df6fac7`, A2
`27c4c3b`, A3 `25b88cc`; all on engine `9633a4e`). PI approved the release on 12-02 on G1 and G6.

| Check | Who | Result |
|---|---|---|
| In-house re-evaluation, Hyb and Amp (full fitting of the values; overfitting marked; before the tag) | terminal 1 | PASS on candidate 5 `9633a4e` (12-01, evidence repository `25b88cc`; decision script `5bcc9ff` 7/7): Hyb 796 and Amp 74 samples, all parts exit 0. Hyb: 184 changed rows, unclassified 0; NTM primary measure (368 samples) species correct 196 → 199, complex level or better 337 → 341, none moved away from the truth; *M. abscessus* subspecies reported for 88 of 124, all correct; species-level criteria not met 11, species not in the database 0, E1 below the minimum 0; H1: 2 contaminated samples → MTBC trace (drugs N/A), mixed 0; PZA by an LoF gene not assessable → U 4. Amp: no change |
| In-house re-evaluation, WGS (measurement against pDST as reference, no performance criterion; overfitting marked; after the tag) | terminal 1 | PASS with the tag (12-02, engine `a2c92e0`; evidence repository `4b12475`, gate WGS21_INHOUSE 7/7; measurement plan and scripts committed before the run, `6d2a76f`): 691 samples, 48 parts exit 0 (12-02 04:28-19:14 KST). Judgement fields (21 drugs + 8 sample fields) against in-house 2.0.1: 6 rows changed, all PZA by the LoF partial-deletion rule (class 3.12d, 'Not assessable (low depth)' → U; pDST R 3, S 3), unclassified 0, sample fields 0. Per-drug performance (WGS all, 654 isolates): only PZA moves, sensitivity 30/42 = 0.7143 → 30/45 = 0.6667 (the 3 R isolates that were not assessable are now U, so FN), specificity 461/492 = 0.9370 → 464/495 = 0.9374; the other 16 drugs identical in all 4 sets. Depth warning: 11 samples (CMC 1, KNIH 10), 0 call changes; RIF sensitivity 0/5 with the warning, 237/243 = 0.9753 without. E1: 0 rows (MTBC-called samples have at least 35,192 MTBC reads). Columns outside the judgement (POST_HOC, cause level): `Note` 11 (the depth warning), Mutation columns in 33 samples (indel frequency only 22, nearby variants merged 4, deletion labels 8). Overfitting marked: E1 (14,473 = 10% of the in-house normal MTB WGS minimum), the LoF deletion value 0.1 and the 50x depth warning (the depth-tier analysis evidence repository `225cab3` looked at in-house 2.0.1) were set with in-house data, so this result is not an independent evaluation of these values or of the depth-warning split |
| Development-set regression (judgement files, pre-registered change classes, unclassified 0) | terminal 1 | PASS on candidate 5 `9633a4e` (12-01, evidence repository `df6fac7`): unclassified 0, 648 changes, non-inferiority supported in every decision class. Hyb P1 (`db81f4a`): correct → withheld 4 (species criterion: A → B 3, A → C 1), withheld → correct 1 (one locus of one assessed, C → A); paired difference −0.59 percentage points, Tango 95% CI −1.84 to +0.40. History: Hyb P1 on candidate 4 `80b8ae1` was INFERIOR (17 correct calls withheld, all by `loci>=2`, 0 wrong calls prevented), so the species criterion became option 1 in candidate 5 (PI 12-01, after this regression and before the sealed round; the 4 withheld under option 1 were computed after seeing the results, POST_HOC) |
| Sealed round 2 (once, on the integration candidate; 353 samples) | terminal 1 | PASS on candidate 5 `9633a4e` (12-01, evidence repository `27c4c3b`; scoring gate `sealed_scoring_second_v21_v3` 7/7): WGS, Hyb and Amp batches accepted, the same engine to the end; criterion M_CAPRAE met 28/28 in WGS, Hyb and Amp, no criterion failed; paired comparisons WGS P1, Hyb P1 and Amp MTBC sensitivity: non-inferiority supported, discordant pairs 0; 222 changed rows, unclassified 0 (class 3.3 Bovis / Caprae tie 56 per configuration; Hyb 3.4 *M. abscessus* subspecies 32, 3.6 hierarchical species 6, 3.7 species not in the database 14; 3.12d LoF partial deletion 2) |
| H1 option 2 check (part 1: NTM 403 isolates as background and in silico reads of close relatives; part 2: in silico mixtures) | terminal 1 | Passed (PI 12-01; evidence repository `ee18c2f`, `03db204`, `192826e`): new WHO group 1-2 calls 0, true R lost 0 in the MTBC-dominant mixtures. `coinfection.mtbc_only_reads=true` as approved on 11-30; the engine default is unchanged |
| Unit and integration tests | terminal 2 | 560 passed, 4 skipped on `9633a4e` (12-01; `b04cfbb` 558, the two Hyb species changes added 2 tests) |
| Determinism (same inputs twice and other jobs / threads; `docs/plans/V2_1_DETERMINISM_CHECK.md`, `scripts/determinism_compare.py`) | terminal 2 | PASS on integration candidate 5 `9633a4e` (round 5, 12-01 10:04-11:03 KST, procedure 3): 9 cases (c5 run and interpret for the three assays, WGS batch mode, two synthetic H1 cases) x R1-R2 and R1-R3, 30 runs exit 0, judgement files byte-identical; `GATE_SUMMARY.txt` SHA-256 `4bc70ed6…`, `SHA256SUMS` SHA-256 `9d74b031…`. Earlier rounds: round 3 PASS on candidate 3 `b04cfbb` (11-30); round 4 on candidate 4 `80b8ae1` stopped when candidate 5 replaced it. Round 1 found an output-folder path in the H1 MTBC-only VCF (fixed in `15f1249`) |
| TB-GPDB test550 dry run of side A with the candidate | terminal 2 | 547 rows PASS; the original sheets FAIL the 3 rows whose v1 inputs failed in 2.0 (11-30, `b04cfbb`; candidates 4-5 change only the Hyb species stage, which the WGS batch mode does not use: not re-run) |
| TB-GPDB test550 (side A 547 batch mode, side B 150 from FASTQ) | terminal 2 | Done with the tag (12-02, engine `a2c92e0`): side A T150A 149 + T400A 398 = 547 samples, batch-run exit 0; side B T150B 150 from FASTQ, exit 0 (jobs 4 x threads 16, 3 h 44 min). Against 2.0.1 side A (545 samples in both): 30 drug calls changed, all 'Not assessable (low depth)' → R or U by the LoF partial-deletion rule; DR type and lineage changes 0. Side B against the 2.0 bundle (150): 4 calls changed, of the same kind; DR type and lineage 0. Sides A and B agree on T150 (149 samples: drug calls, DR type, lineage and variant rows identical). Hand-over bundle `test550_outputs_v2_1_0_20261202_r2` (README check: 3437 files, engine and database values as expected, 3 missing samples declared: v1 input missing; revision r2 of 12-02 adds to the run record the changed calls by base and derived drug, side A and B files unchanged). Addendum of 12-02 (`TEST550_V2_1_0_ADDENDUM.md`, outside the bundle): the one-side variant rows are all E4; the two samples excluded from 2.0 by the time limit as expected (one ETO R and PTO R by an ethA partial deletion, the other no change) |

## Known limitations

- Resolved in 2.1.0: L14 (normalised VCF; the final VCF stays as v1), L15, L16, L20 (the dry run reads the v1
  input folders), L22 (1) (E4) and (2) (E8 notice for every Amp gene; the junction SNV is noted, not removed), L11
  for Hyb (subspecies reported; Amp keeps L11).
- Handled by the approved values (PI 11-30): L21 (E1 read minimum in every assay; H1 tiers and MTBC-specific reads
  for Hyb). An NTM sample with more MTBC-classified reads than the minimum and an MTBC fraction >= 0.10 is still
  called MTBC in WGS and Amp (H1 is Hyb only).
- Stay: L1-L10 (L10: erm(41) is not in the Hyb or Amp targets), L12 (Amp large deletions not judged), L13 (the
  seven unimplemented QC columns stay `N/A`: v2.2), L17-L19; the removal of stage work folders other than that of
  the call stage is not recorded; the SpoTyping environment location as a setting and a notice when the engine
  cannot read its commit remain planned.
- New in 2.1.0:
  - H1 option 2 uses the reads of the target regions only (WHO genes +-500 bp, lineage markers +-150 bp); the H1
    ratio cannot tell run-level contamination from a minority MTB mixture (MAC contamination cases stay trace;
    run-level genotype check in v2.2).
  - In interpret, an H1 candidate below the v1 MTBC gate (no v1 BAM) gets its tier from its own alignment of the
    v1 filtered reads but no drug calls.
  - interpret and run --from-bam need the v1 filtered reads (`2_Filtered_Fastq`) for the species stages and the H1
    tier alignment; preflight reports missing ones (Hyb, Amp: FAIL; WGS: WARN); reading other reads in their place
    is a v2.2 candidate.
  - LoF partial deletions: the bounds come from the depth run (depth <= 10), not from breakpoints, so the frame is
    not judged and R needs the start codon (breakpoint-level deletions: v2.2 candidate); a deletion with
    background reads above 0.1 x the sample median depth (for example a subclonal deletion) is not definite and
    keeps the 2.0 rule; in an H1 mixed sample the deletion depth comes from the MTBC-specific reads and the sample
    median from the v1 alignment.
  - The depth warning is WGS only and uses one fixed value (50x); Hyb and Amp have no such note.
  - The E8 junction SNV is a note only (removal rule in v2.2); E3-gated samples have `QC_Status` FAIL (no species
    fraction).
  - Position lists (NTM-homologous, noise) add notes only; no position is masked.
  - Batch mode: the gates (E1, E3, H1) are decided in the evidence layer and the provenance table shows the
    settings of the interpretation layer; `batch-run` runs both layers with one setting, separate `batch-evidence`
    and `batch-interpret` runs must use the same settings (not compared automatically).
- Added after the release (12-03, from the v2.2 work; judgements of 2.1.0 unchanged):
  - In a WGS sample that fails the WHO depth QC (low depth), a deletion-based R (whole gene, or a partial
    deletion over the start codon) can come from a chance coverage gap rather than a real deletion.
  - In an MTB + NTM mixture where MTB is the larger part, NTM reads of conserved genes (for example rrs) can give
    false R calls (the H1 mixed-infection rule applies only when an NTM ranks first).

## Engine identity

- Tag `v2.1.0` (annotated, local): tag object `eec483c596021962b12f03986ea29baa6b05918a`, commit
  `a2c92e0dd350eef63d2b6bd66e5d5ce0947c9493` (release commit). The release commit is the version commit
  `6cffb3b659bf5771dcb914ff24204aa6c40d0a22` (the 11 version strings) plus one line of the release-notes header:
  the version commit still had a descriptive bracketed TBD mark there, which the release gate G7 counts as an
  open mark, and history is not rewritten (no amend). The engine files of the two commits are the same.
- Its engine files equal those of integration candidate 5 except the 11 version strings, `2.0.1` → `2.1.0`: four
  `__version__`, four package `version`, three `gma-core` dependency pins (22 changed lines; `BUILD_STATUS` stays
  `release`).
- `engine_fingerprint` (SHA-256 over the source and data files of `gma-core` and the wrapper package):
  - `gmawgs`: `056a04d5f6c425623acc74c8701af72485fb9b54de8df658660ec3628f29c882`
  - `gmahyb`: `22cb0b847e67a3d2b4619f9805f9ee4dd639a26a057fa0d1e1a1a82c36ae1572`
  - `gmaamp`: `6098cf6fc650f62275197543a2bb7ebe077f53d8c22b3a3645cabafc753b92de`
  - 2.0.1 for comparison: `c7ba6588294c…`, `cda0a8bc98c1…`, `4ab0062837cc…`.
- `--version`: `gmawgs 2.1.0 (gma-core 2.1.0; git a2c92e0dd350; release; engine fingerprint 056a04d5f6c4)`, and
  likewise for `gmahyb` (`22cb0b847e67`) and `gmaamp` (`6098cf6fc650`).
- Release gate (terminal 1, evidence repository `release_gate_v2_1_0_v1`, `2830cd4`, 12-02 04:10-04:25 KST), PASS 8/8 on
  the release commit:
  - G1 determinism round 5 (`determinism_v5`); G2 candidate to release commit 22 changed version lines, 46 engine
    files changed from 2.0.1, each with its change; G3 unit and integration tests 560 passed, 4 skipped;
  - G4 versions `2.1.0` / `release` and recomputed fingerprints; G5 the c5 fixtures run with the candidate and with
    the release commit: judgement files 26/26 byte-identical, unclassified 0; G6 terminal 1 gates A1-A4 PASS;
    G7 no open mark in the release notes and the output column specification v2.5 other than the engine-identity
    note of the release commit.
- Terminal 2 record of the release steps (`runtime/v2-dev/reports/v2_1/release_record/`, outside git): the
  same checks on the release commit (fresh clone tests 560 / 4; c5 `run` against determinism round 5 R1:
  judgement files 20/20 byte-identical, the provenance tables differ only in the two engine-commit columns,
  FastQC HTML reports only in their date line; unclassified 0), `ITEMS.tsv` (46 files with commits and items).
- Integration candidate 5 (the commit of the gates from 12-01): `9633a4ecae00fbd5821371fce54eaa1e545defc1`
  (candidate 3 `b04cfbb` + `80b8ae1` Hyb group-level support fix + `9633a4e` Hyb species criterion option 1).
  Fingerprints at the candidate (version strings still `2.0.1`; the release values change with the version
  strings): `gmawgs` `7cf35518f22a06c11c1650a1546ecf99163f4ffa860ae1448b0f9f8cc244da1c`, `gmahyb`
  `d263cc1de9f7203bedbf5f025756f41ef9a2b11a9a3675282574acd30894c8c3`, `gmaamp`
  `91043ea8dccf41f9487ded3ad1eaca144e98415a10d881f06e9049fa050fa07a`. With the version strings 2.1.0 on these
  engine files (trial copy, 12-01): `gmawgs` `056a04d5f6c4…`, `gmahyb` `22cb0b847e67…`, `gmaamp` `6098cf6fc650…`.
- Version commit: the 11 version strings `2.0.1` → `2.1.0` (four `__version__`, four package `version`, three
  `gma-core` dependency pins; `BUILD_STATUS` stays `release`).
- Engine files changed from 2.0.1 (`94f12d9`) to the candidate: 39 (`packages schemas env conda pyproject.toml`;
  46 at the version commit with the 7 files changed only by the version strings), by change:

| Change | Files (`packages/gma_core/src/gma_core/` unless stated) |
|---|---|
| E4 + L14, L15, L16 | `variants/haplotype.py`, `variants/normvcf.py` (new), `variants/pipeline.py`, `judge/lookup.py`, `judge/evidence.py`, `judge/calls.py`, `interpret/judge_stages.py`, `interpret/stages.py`, `config.py` |
| V21-01 caprae, position lists | `judge/lineage.py`, `interpret/judge_stages.py`, `interpret/stages.py`, `config.py`, `resources/design/ntm_homologous_positions_v1.tsv` (new), `resources/pins.toml`, `pyproject.toml` (package data) |
| E1, E3, H1, H1 option 2, H1 (ra) | `interpret/species.py`, `interpret/species_stages.py`, `interpret/coinfection_stages.py` (new), `species/competitive.py` (new), `interpret/stages.py`, `interpret/__init__.py`, `upstream/__init__.py`, `batch/evidence.py`, `cli.py`, `config.py`, the three wrapper `profile.toml` (E1 values; Hyb H1 values) |
| Species report (V21-08, V21-10, hierarchy with the 12-01 group-level fix and support ratio, not in database, massiliense) | `species/call.py`, `species/hierarchy.py` (new), `interpret/species_stages.py`, `config.py`, `packages/gmahyb/src/gmahyb/profile.toml` |
| E2, E8, E5 | `interpret/sample_qc.py`, `interpret/assessability.py`, `judge/largedel.py`, `judge/tables.py`, `interpret/judge_stages.py`, `interpret/stages.py`, `config.py` |
| E6 | `upstream/__init__.py` |
| LoF partial deletions, depth warning, preflight | `judge/largedel.py`, `judge/calls.py`, `judge/tables.py`, `interpret/judge_stages.py`, `interpret/stages.py`, `preflight.py`, `cli.py`, `config.py`, `packages/gmawgs/src/gmawgs/profile.toml` (depth warning 50) |
| L20, GPDB 045-3, provenance columns | `batch/chunks.py`, `batch/evidence.py`, `cli.py`, `interpret/provenance_table.py`, `config.py` |
| Output schema and map | `schemas/output_columns.tsv`, `schemas/SOURCE.tsv` (repository and package copies), `schemas/output_map_r6_14.tsv`, `schemas/output_map_r6_14_changes.tsv` |

- The file-by-file list with commits is `runtime/v2-dev/reports/v2_1/release_prep/ENGINE_FILES_v2_0_1_to_9633a4e.tsv`
  (outside git; the release gate checks it against the version commit).
