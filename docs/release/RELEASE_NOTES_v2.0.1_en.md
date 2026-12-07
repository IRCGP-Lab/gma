# GenoMycAnalyzer (GMA) 2.0.1 — release notes

> Release 2.0.1, 2026-11-28 (PI sync 19 item 5; tag after the terminal 1 gates under the PI's prior approval).
> Research use inside the institute, as 2.0.0; tag `v2.0.1` (annotated, local; no push). The tag is on the version
> commit `94f12d9` that the release gate evaluated (as `v2.0.0` is on its evaluated commit); this final text was
> committed after the tag (documents only). Earlier drafts 1–3 are in the git history
> (`docs/release/RELEASE_NOTES_v2.0.1_draft_en.md`).
>
> Draft 3, 2026-11-28 (terminal 2; PI sync 19 supplement): equivalence wording of test550 side A, confirmation
> gates of terminal 1 (all four PASS), limitation L20 (batch dry run and Kraken2-failure folders, with what an
> exit code 7 stops).
> Draft 2, 2026-11-28 (terminal 2; PI sync 19, item 4): judgements as 2.0.0, databases unchanged, evidence-layer
> times, the dry run and Kraken2-failure folders, where to find the commands. Draft 1, 2026-11-28 (PI sync 18,
> item 7). Research use inside the institute, as 2.0.0. The results of the terminal 1 confirmation gates and the
> engine identity of the release commit are added before the version commit (release order as for 2.0.0: version
> commit, terminal 1 release gate, local tag `v2.0.1`; no push).

## Summary

GenoMycAnalyzer (GMA) 2.0.1 is a maintenance release of 2.0.0 (tag `v2.0.0`, 2026-11-27). **The judgements are those
of 2.0.0:** with the default settings it gives the same calls and judgement files. The databases are those of 2.0.0
(gma_rdb 2.0.0-rc5, gma_ldb 2.0.0-rc2, gma_sdb 2.0.0-rc3), so the databases validated in test550 are those used
for the TB-GPDB runs. The changes are:

- the batch-mode evidence layer computes read linkage in one pass over the reads (same values, minutes instead of
  hours or days; limitation L17 resolved);
- the final and recall VCFs keep the bcftools header definitions (records unchanged; limitation L18 resolved);
- the thresholds of the v1 variant-calling block can be set by the user for `run` (defaults unchanged);
- an existing output folder is continued automatically when the settings and inputs are the same; `--restart`
  starts again after moving the earlier results aside;
- a stopped run leaves no hidden 0-byte temporary file next to the outputs;
- the provenance table marks an engine commit from a work tree that was not clean, and the files the call stage
  removes with its work folder are recorded.

The validation of 2.0.0 (sealed evaluation, test550, clean installation) applies to 2.0.1 with the default settings:
see "Validation" below and the 2.0.0 release notes (`docs/release/RELEASE_NOTES_v2.0.0_en.md`).

## Changes

### Batch evidence layer: linkage in one pass (limitation L17 resolved)

- 2.0.0 computed the fragment linkage of every allele pair within 2 kb by reading the BAM around both sites for
  every pair, which took hours to days for samples with thousands of low-frequency records.
- 2.0.1 reads the reads once (`judge.phase.linkage_table`): per-allele values once, per-pair values from the reads
  that cover both sites. The pairs, their order and every value are the same (`<s>.linkage.tsv` byte-identical).
  `gmawgs run` (which computes only the pairs the judgement asks for) is unchanged.
- Checks: unit tests compare the new and the old computation on the planned cases, the three cases of the terminal 1
  review and 700 random cases (9,858 pairs). test550 side A, 30 samples (heavy 10: the 10 with the most predicted
  pairs; random 20), 2.0.1 against 2.0.0:
  - evidence archives 30/30: of 630 members, 540 byte-identical and 90 differing only by the VCF header change
    below (header definitions added); the 6,110,490 linkage rows are byte-identical;
  - judgement files 120/120 byte-identical.
- Evidence-layer time per sample (all batch-evidence stages; same 30 samples, jobs 1 and threads 1 per chunk in both
  runs; the host load differed):

| Samples | 2.0.0 median / p90 / max / sum (s) | 2.0.1 median / p90 / max / sum (s) |
|---|---|---|
| 10 with the most predicted pairs | 22,937 / 44,971 / 62,408 / 261,962 | 225 / 283 / 334 / 2,176 |
| 20 at random | 110 / 2,033 / 3,857 / 14,860 | 68 / 121 / 203 / 1,563 |
| all 30 | 1,057 / 29,212 / 62,408 / 276,822 | 100 / 246 / 334 / 3,739 |

- The two samples left out of the test550 delivery for run time: 1.12 million predicted pairs, 101,713 s → 145 s
  (`evidence_extract`), byte-identical; 3.01 million predicted pairs, 180 s (its 2.0.0 run had not finished).
- The 30 samples lean towards heavy samples. The whole side A (545 delivered samples) was run again with the tag
  `v2.0.1` after the release (PI sync 19 item 7; 2026-11-28, both batches at once, 16 + 44 chunks, jobs 1 and
  threads 1 per chunk, 60 threads; the v2.0.0 delivery used 25 + 29 chunks):
  - batch tables 10/10 byte-identical (`drug_calls`, `variants`, `gDST_summary`, `low_depth_assessability`,
    `limitations` of both batches); the batch provenance tables differ only in the two engine-commit columns;
    judgement files 2,180/2,180 byte-identical;
  - evidence archives 545/545: of 11,445 members (`EVIDENCE.json` compared apart), 9,810 byte-identical and 1,635
    (the three recall VCFs of each sample) differing only by the VCF header change below (418,512 records equal,
    every 2.0.0 header line kept, only definitions added); `EVIDENCE.json` equal except the engine identity and the
    stage versions; 14,732,046 linkage rows byte-identical;
  - wall time 29–30 minutes for both batches (2.0.0 delivery: about 16 and 20 hours);
  - evidence-layer time per sample (all batch-evidence stages):

| Samples (545) | 2.0.0 median / p90 / max / sum (s) | 2.0.1 median / p90 / max / sum (s) |
|---|---|---|
| all 545 | 119 / 2,661 / 62,408 / 700,499 | 68 / 134 / 364 / 43,647 |
| 10 with the most predicted pairs | 22,937 / 44,971 / 62,408 / 261,962 | 229 / 292 / 335 / 2,207 |
| the other 535 | 111 / 2,230 / 13,840 / 438,537 | 67 / 126 / 364 / 41,440 |

  Record (outside git, no sample IDs in the summary files): `runtime/v2-dev/reports/v2_0_1_v1/a545/`
  (`SHA256SUMS` SHA-256 `4c8d2c22…`).

### VCF headers keep the definitions (limitation L18 resolved)

- The final VCF (`6_Variant_Call/<s>_filtered.vcf`) and the recall VCFs (`<s>.recall_candidates.vcf`,
  `<s>.recall_nodp.vcf`, `<s>.recall_v1filters.vcf`) of 2.0.1 keep the header of the last bcftools step: `##FILTER`,
  `##ALT`, `##INFO`, `##FORMAT`, `##contig`, and `##reference` with the file name only. The `##bcftools*` command and
  version lines and `##fileDate` are dropped, so equal inputs give equal files on any installation. Records are
  unchanged; `bcftools norm` reads the files. **2.0.1 outputs need no workaround.**
- Stage versions: `call` 2 → 4 (3: header; 4: work-folder record, below), `pileup` 1 → 2. In the batch mode the recall
  VCFs inside the evidence archive change in their header lines only.
- The 2.0.0 workaround (`scripts/restore_vcf_header_definitions.py`, user manual section 5.5) stays for outputs made
  with 2.0.0.

### Variant-calling thresholds as settings of `run` (§92 D4)

- Eight keys `upstream.call_*` (high-confidence QUAL, DP, alt fraction and alt reads; low-confidence alt reads; final
  DP, alt fraction and alt reads). Their assay defaults are the v1 launcher values used by 2.0.0 (WGS 30/30/30/0.01,
  Hyb 100/50/20/0.1, Amp 30/50/50/0.03; 0.75 and 4 for all), so the default bcftools filter expressions are those of
  2.0.0. A changed value is recorded as a non-default parameter (`run_manifest.json`, provenance table, stage record,
  bcftools command).
- `run` only: `interpret` and the batch mode, which read v1 VCFs made with the v1 values, refuse a non-default value
  (exit code 2). In `run` the option D re-call of WGS and Hyb follows the same values. mpileup `-d`/`-L` and bwa `-K`
  stay fixed.
- Results with non-default values are not validated (new limitation L19; user manual, section 6.1).

### Continuing a run, and `--restart` (§97)

- Before a run the engine looks at the output folder. A GMA run with the same command, assay, batch name, sample
  sheet (SHA-256), settings (scheduling settings such as threads and jobs excluded), resources and engine continues
  without an option; finished stages are skipped. Otherwise the run does not start and names the differences
  (exit code 4). `--resume` continues anyway (the 2.0 behaviour); `--restart` renames the folder to
  `<outdir>.prev_<UTC time>` (nothing is removed) and starts again. A folder that is not a GMA run is never used or
  moved. `batch-run` follows the same rules chunk by chunk.
- A run stopped between stages or inside a stage and then continued gives the same outputs as a run done in one go
  (unit tests).

### No hidden 0-byte file after a stop

- In 2.0.0 a stage writing a declared output through stdout made its temporary file next to the output
  (`.<output>.<random>`); a run stopped by a signal at that moment left a hidden 0-byte file there, which a resumed
  run did not remove (found by terminal 1; judgements not affected).
- 2.0.1 makes that temporary file under `tmp/.stdout/` of the output folder and moves it into place when the tool has
  finished; it is removed when the tool fails. `run` records and removes `tmp/` at its final clean-up, as in 2.0.0.

### Records

- Provenance table: `Evidence_engine_commit` and `Interpretation_engine_commit` are `<commit>-dirty` when the engine
  work tree was not clean (as `--version`); unchanged for a clean work tree.
- The call stage records the files it removes with its work folder (name, size, SHA-256) in
  `provenance/cleanup/<s>.call_work.tsv`, copied into `provenance/cleanup/run_cleanup.tsv` by the final clean-up.

## Databases

- Unchanged from 2.0.0: gma_rdb 2.0.0-rc5, gma_ldb 2.0.0-rc2, gma_sdb 2.0.0-rc3 (same MANIFEST hashes and pins).
- Data licences: `docs/release/DATA_LICENSES_draft_en.md`. The MIT notices of the WHO `tbsequencing-bioinfoanalysis`
  and `WHOCatalogV3` repositories are kept there, outside the database files. The licence of the gma_sdb tables made
  by GMA is decided at the public release.

## Where to find the commands

| Topic | User manual (`docs/manual/GMA_v2_MANUAL_{ko,en}.md`) | Batch runbook (`docs/manual/BATCH_MODE_RUNBOOK.md`, Korean) |
|---|---|---|
| Pre-run checks: `preflight` (`run`, `interpret`) and `--dry-run` (batch mode) | 2.5 (`preflight`), 3.1 (`--dry-run`) | 3 |
| Continue, `--resume`, `--restart` | 3.3 (output folder rules), 4 | 4 ("이어 하기") |
| Exit codes | 8 | — |
| Kraken2 / Bracken output missing in a v1 folder | 3.1, 9 (L9, L20) | 3, 6, 8 (L9, L20) |

## Validation

- With the default settings 2.0.1 gives the judgement files and batch tables of 2.0.0. The confirmation gates of
  terminal 1 (evidence repository, `manifests/v2_engine/`) check this per change on the candidate commit `0e61c12`:

| Change | Gate | Result |
|---|---|---|
| Linkage in one pass (L17) | `evidence_linkage_perf_v2` (`73d4b64`) | PASS 7/7: test550 side A, 30 samples (heavy 10, random 20): evidence archives 30/30 (630 members: 540 byte-identical, 90 differing only by the VCF header definitions added), judgement files 120/120 byte-identical |
| VCF header definitions (L18) | `vcf_header_fix_eval_v2` (`a30779d`) | PASS 6/6: c5 judgement files 26/26 and development set 356/356 byte-identical; final 96 and recall 192 VCFs: records equal, header definitions added |
| Continue and `--restart` | `resume_restart_v2` (`44bfcae`) | PASS 7/7: a continued run (no option, `--resume`) gives the outputs of a run done in one go; changed settings: exit code 4, folder unchanged; `--restart` moves the folder as it is |
| Thresholds as settings | `threshold_options_v1` (`25fb17c`) | PASS 5/5: defaults equal the 2.0.0 code values 24/24; default runs equal to 2.0.0 (`b92b728`) 21/21; changed values recorded 16/16; refusals (exit code 2) 4/4 |
| Release (version commit `94f12d9`) | `release_gate_v2_0_1_v1` (`c15d344`) | PASS 6/6: below, "Engine identity" |
- The sealed evaluation, test550 and clean installation results of 2.0.0 apply (2.0.0 release notes, "Validation").
  The paired comparison with GMA 1.x, completed with the values of the sealed evaluation report (section 5,
  `PAIRED_v10.tsv`):

| Assay | Measure | v2 | GMA 1.x | Difference (v2 − v1), 95% Tango interval | Result |
|---|---|---|---|---|---|
| WGS | Species / complex identification, P1 | 218/219 | 217/219 | +0.5 points (−1.3 to 2.5) | non-inferior |
| Hyb | Species / complex identification, P1 | 211/220 | 219/220 | −3.6 points (−7.0 to −1.9) | inferior |
| Amp | MTBC sensitivity | 144/144 | 144/144 | 0.0 points (−2.6 to 2.6) | non-inferior |

- WGS: the paired comparison has 219 records; one record outside the pre-registered capability of GMA 1.x is left
  out (v2 called it correctly).
- The combined judgement stays as in 2.0.0 (not supported, pre-registered result; 2.0.0 release notes).

## Known limitations

- L17 and L18 are resolved (above). L19 is new: results with non-default variant-calling thresholds are not
  validated.
- L20 is new (also in 2.0.0): the batch dry run (`--dry-run`) checks the sheet, the exclusion list, the hold and
  upstream sheets and whether the sheet paths (`v1_output_dir`, `bam`, `bai`) exist; it does not look inside the v1
  input folders. It therefore does not catch Kraken2-failure samples (neither `S.braken` nor Kraken2 report in the v1
  folder); such a sample fails the input check `v1_inputs` of `batch-evidence` (exit code 7). Leave these samples out
  when the run sheet is made, and run them with `run` from FASTQ (limitation L9; batch runbook, sections 3 and 6).
  What an exit code 7 stops (unit test `test_kraken2_failure_samples_dry_run_and_evidence`):
  - only that sample is recorded as failed (`v1_inputs` failed, its later stages not run); the other samples of the
    run are processed to the end (evidence archives made);
  - the batch stages of that run (`evidence_sheet`, so no `EVIDENCE_SHEET.tsv`) do not run, and the run ends with
    exit code 7 after every sample was attempted;
  - in `batch-run`, the chunk holding the sample stops after `batch-evidence` (no interpretation); the other chunks
    run evidence and interpretation to the end; then no batch table is merged, `provenance/batch_run.json` has
    status `failed` with each chunk's exit codes, and `batch-run` ends with exit code 1.
  A file-existence check (stat only) of the v1 inputs in the dry run is a candidate for the next version; 2.0.1 does
  not change it.
- Added after the release (2026-11-29, documentation only; user manual, section 9): L21 — the MTBC gate (Bracken
  MTBC fraction >= 0.10) comes before the locus call, so an NTM sample whose MTBC-classified reads pass it is called
  MTBC and its drugs are judged (seen in in-house Hyb data; same rule for the three assays). L22 — Amp: two
  nearby indels of one allele are called as two frameshift records (possible false R by an LoF rule), and a large
  deletion removing amplicons may give no "Amplicon dropout" note (drugs `Not assessable (low depth)` only; seen in
  analytical performance data). Both apply to 2.0.0 and 2.0.1; fixes are v2.1 candidates.
- The other limitations of 2.0.0 stay (user manual, section 9; 2.0.0 release notes), among them the species and
  lineage abstentions (Hyb *M. colombiense*, *M. caprae* lineage), mixed samples reported by the dominant species,
  shared installations not tested, and Linux only.
- The removal of stage work folders other than that of the call stage (align_qc, spikein, pileup) is not recorded
  yet.
- Not in 2.0.1 (PI scope, sync 18): the SpoTyping environment location as a setting and a notice when the engine
  cannot read its commit; they remain planned.

## Engine identity

- Tag `v2.0.1` (annotated, local): tag object `ddecea69600d9aa0d335d4dc0e3702dc889e0e43`, commit
  `94f12d9c32af905b23ef92b7dd9a5625cdff4985` (version commit). Its engine files equal those of the candidate
  `0e61c12` (the commit of the confirmation gates) except the 11 version strings, `2.0.0` → `2.0.1`: four
  `__version__`, four package `version`, three `gma-core` dependency pins (22 changed lines; `BUILD_STATUS` stays
  `release`).
- Engine files changed from 2.0.0 (`b92b728`) to the candidate, by change (release gate `ENGINE_FILES_B_F.tsv`):

| Change | Files (`packages/gma_core/src/gma_core/` unless stated) |
|---|---|
| Linkage in one pass (L17) | `batch/evidence.py`, `judge/phase.py` |
| VCF header definitions (L18) | `interpret/stages.py`, `upstream/__init__.py`, `variants/recall.py` |
| Thresholds as settings | `config.py`, `cli.py`, `interpret/stages.py`, `upstream/__init__.py`, `variants/recall.py`, the three wrapper `profile.toml` |
| Continue and `--restart`, 0-byte file | `outdir.py` (new), `cli.py`, `preflight.py`, `runner.py`, `batch/chunks.py` |
| Records (`-dirty`, call work folder) | `interpret/provenance_table.py`, `cli.py`, `upstream/__init__.py` |

- `engine_fingerprint` (SHA-256 over the source and data files of `gma-core` and the wrapper package):
  - `gmawgs`: `c7ba6588294c0d22f72580a1fa8a2cedc66963b237a80b6da774cc95a0bc007a`
  - `gmahyb`: `cda0a8bc98c1b568640bb9d2b65f9c48c97b557809ecdc3ff087beb8aa2546b9`
  - `gmaamp`: `4ab0062837cc8c285e340f2998e956c18890f77b5ae8aff189b3cb0f5c282ee9`
  - 2.0.0 for comparison: `37d46e2f4507…`, `00062b1265ed…`, `5689c5f4ef75…`.
- `--version`: `gmawgs 2.0.1 (gma-core 2.0.1; git 94f12d9c32af; release; engine fingerprint c7ba6588294c)`, and
  likewise for `gmahyb` and `gmaamp`.
- Release gate (terminal 1, evidence repository `manifests/v2_engine/release_gate_v2_0_1_v1/`, `c15d344`), PASS 6/6:
  - the candidate's engine files differ from the version commit only in the 11 version strings; every engine file
    changed from 2.0.0 is listed with its change (15 files);
  - unit tests 473 passed, 4 skipped; versions `2.0.1` / `release` and recomputed fingerprints;
  - the three c5 fixtures run with 2.0.0 and with the version commit: judgement files 26/26 byte-identical; other
    files byte-identical 488, equal after the run-to-run normalisations N1–N11 24, VCF header definitions added 9
    (L18 change), version or run dependent 3 (engine commit and version); unclassified 0;
  - the four confirmation gates above PASS on a commit with the candidate's engine files.
- Release record (outside git): `runtime/v2-dev/reports/v2_0_1_v1/release_record/` (`RECORD.tsv`, `ITEMS.tsv`,
  `OUTPUT_CHANGES.tsv` with no declared change, `SHA256SUMS`).
