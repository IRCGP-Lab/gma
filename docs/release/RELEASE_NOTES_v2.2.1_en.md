# GenoMycAnalyzer (GMA) 2.2.1 — release notes

> 2.2.1 = engine commit `bd764dc` (engine source files of the release). The tag `v2.2.1` is on the documents commit
> that completes this file; its engine files are those of the engine commit. 2.2.1 is the first public release
> (GitHub `IRCGP-Lab/gma`, conda channel `shyun`). It gives the judgements of 2.2.0.

## Summary

GMA 2.2.1 is the public distribution of GMA 2.2.0. The rules, the release defaults of the assay profiles and the
databases (gma_rdb 2.0.0-rc5, gma_ldb 2.0.0-rc2, gma_sdb 2.0.0-rc4) are those of 2.2.0, and so are the judgement
files: with the same inputs they are byte-identical to 2.2.0, except the two engine commit columns of the
provenance table (Validation).

What changes:
- **Hyb and Amp assay pack.** The Hyb and Amp panel files (Hyb capture targets, Amp primer and insert BEDs,
  spike-in reference with its BWA index and BEDs, the GMA 1.x Amp QC BED) are not part of the public release.
  They are given on request as the *assay pack*: open an issue on GitHub (template "Assay pack request"). WGS does
  not need the pack. Without the pack, `gmahyb` and `gmaamp` stop before the analysis with exit code 10 and this
  message:

  ```
  Hyb/Amp assay pack is not installed. Request it via GitHub Issues: https://github.com/IRCGP-Lab/gma/issues (template: Assay pack request).
  ```
- **Threads per sample are chosen automatically.** `--threads` defaults to `auto`: min(16, thread cap ÷ (chunks ×
  jobs)), at least 1. A run without `--threads` no longer stops on a machine with fewer than about 23 logical CPUs.
  A number given by the user stops the run only when jobs × threads is above the thread cap.
- **No internal references in what users see.** Command help, error messages, log lines, stage reasons and the
  VCF and BAM header texts no longer cite internal design documents; the evidence records write input paths as
  they are.
- **One conda package.** The conda package `gma` 2.2.1 installs the engine and the three commands `gmawgs`,
  `gmahyb` and `gmaamp`.
- **GMA 1.x Hyb and Amp conda packages withdrawn.** The GMA 1.x packages `gmahyb` and `gmaamp` have been removed
  from the conda channel `shyun`; if you need them, request them via GitHub Issues. If you already have them
  installed, do not install GMA 2 into the same conda environment: the commands have the same names.

## Changes

| Item | What changes | Judgement files |
|---|---|---|
| Assay pack | The Hyb and Amp files are read from `<resource root>/gma_assay_pack_1.0.0/`, pinned by the engine (SHA-256 of its `MANIFEST.sha256`). `run` and `interpret` of `gmahyb` and `gmaamp` check the pack first (the batch commands are WGS only); missing: exit code 10 and the message above; present but changed: exit code 4 (resource error). `preflight` of Hyb and Amp shows a `resource:assay_pack` line. The wrapper packages `gmahyb` and `gmaamp` no longer carry the design BEDs | unchanged (the twelve files are byte-identical to those of 2.2.0) |
| Automatic threads | `run.threads` default 0 = automatic, `--threads auto` accepted; the run manifest records the value and its source (`threads_source` `automatic` or `user`). The logical CPUs are those the process may use (CPU affinity, as `nproc`) | unchanged (`run.threads` is a scheduling setting) |
| User-visible texts | No internal design references in `--help`, `config show`, error messages, log lines, stage reasons, the `##source` line of the final and recall VCFs and the BAM `@PG` text | unchanged |
| Evidence records | `EVIDENCE.json` writes input paths as they are (2.2.0 rewrote one laboratory mount name to lower case) | unchanged |
| Installer and self-check | `scripts/install_gma.sh` looks for the assay pack in the resource root; without it, the Hyb and Amp start checks are skipped and the self-check writes `NOT_INSTALLED` "Hyb/Amp assay pack not installed" for Hyb and Amp (not a failure). The self-check reads the Hyb and Amp BEDs from the pack | — |
| Conda recipe | One recipe `conda/recipes/gma` (version 2.2.1, noarch) instead of four placeholders; its run requirements are the exact tool and library versions of the environment lock (`==`), because the engine checks the versions the tools report | — |
| Documentation | The manuals and the README describe the batch mode as the batch reinterpretation of GMA v1 (1.1.6) WGS result folders: the v1 files it reads, the differences from `interpret` and which to use | — |
| Public tree | Test runner without laboratory defaults (`scripts/run_tests.sh`), strict public tree check, GitHub issue form `.github/ISSUE_TEMPLATE/assay_pack_request.yml`; the NTM fraction reference implementation (`scripts/ntm_fraction_reference.py`) reads files as the engine does | — |

## Settings

| Key | 2.2.0 | 2.2.1 |
|---|---|---|
| `run.threads` (`--threads`) | 16 | 0 = automatic (`--threads auto`) |

No judgement setting changes. `run.threads` is a scheduling setting: it is not counted in the provenance table
column `Non_default_parameters`.

## Output changes

- Judgement files (`10_Judgement/`, and the batch tables `drug_calls`, `variants`, `gDST_summary`, `provenance`):
  byte-identical to 2.2.0 with the same inputs, except the provenance table columns `Evidence_engine_commit` and
  `Interpretation_engine_commit`. No new column.
- Other files:
  - final and recall VCFs: the `##source` line without the design reference;
  - `EVIDENCE.json` and the evidence archive (batch mode, WGS): engine identity, stage reasons without design
    references, input paths as they are;
  - stage records (`provenance/stages/`) of Hyb and Amp: the design and spike-in inputs point into the assay pack
    folder (same SHA-256);
  - run manifest: the capacity record with `threads_source`, and for Hyb and Amp `resources.assay_pack` (pack
    version, folder and `MANIFEST.sha256` SHA-256).

## Assay pack

- Contents of pack 1.0.0: Hyb capture BED, Amp primer and insert BEDs, spike-in FASTA with its BWA index (five
  files), spike-in BEDs for Hyb and Amp, GMA 1.x Amp QC BED, with `VERSION`, `README.txt`, `TERMS.txt`,
  `PROVENANCE.tsv` and `MANIFEST.sha256`.
- Request: GitHub Issues of `IRCGP-Lab/gma`, template "Assay pack request". Do not write e-mail addresses, phone
  numbers or patient information in the issue. The pack is never sent through an issue; it is given by an
  invitation of your GitHub account to a private repository.
- Terms: research use only, no redistribution, cite GMA (`TERMS.txt` of the pack).
- Install: extract the pack file into the resource root (the folder of `GMA_V2_RESOURCES` or `--resources`) and
  check with `preflight`:

  ```bash
  tar -xzf gma_assay_pack_1.0.0.tar.gz -C "$GMA_V2_RESOURCES"
  gmahyb preflight --for run        # resource:assay_pack ... ok
  ```

  Do not change files inside `gma_assay_pack_1.0.0/`: the engine accepts the pack only when every file matches.

## Installation

Three ways:
- **Tested way:** the environment lock and the installer `scripts/install_gma.sh` (offline with a package cache, or
  with the network). It checks the installation with a known-answer self-check (manual section 2.6).
- **Convenience way:** the conda package, in its own environment:
  `conda create -n gma -c conda-forge -c bioconda -c shyun gma=2.2.1`. The SpoTyping environment (WGS and Hyb
  `run`) is made separately (manual section 2.6). For the conda way the dependency solve was checked, and the
  judgement equivalence was checked in the locked environment: the package requires the exact tool versions of
  the lock, and conda solves it from conda-forge and bioconda with those tool versions (libraries and other
  packages that are not engine tools can be later versions or other builds than the lock); the judgement files were compared with the package installed
  into the locked environment (`conda install --no-deps`). For results you report, use the tested way.
- **WGS Kraken2 standard database:** downloaded by the user and checked with `scripts/check_kraken2_db.py`.

The database bundles (gma_rdb, gma_ldb, gma_sdb) are not part of this release; they are published after their
licence review (`docs/release/DATA_LICENSES_draft_en.md`).

## Validation

| Check | Result |
|---|---|
| Unit and integration tests | 702 passed, 4 skipped, 0 failed on a clean clone of the engine commit (39 tests new since 2.2.0) |
| Keys-off round 9 (10 cases) against 2.1.0 and against 2.2.0rc1 | Passed: with the keys-off configuration the judgement files of all 10 cases are byte-identical to 2.1.0, and with the release defaults those of the 7 run, interpret and batch cases too (114 files); against round 7 (2.2.0rc1) only the two engine commit columns, the engine fields and archive bytes of the evidence records, the VCF `##source` line and FastQC dates differ |
| Determinism (10 cases, repeated runs, jobs 4 × threads 4, automatic threads, 1 × 1) | Passed: five runs of the 10 cases (1 × 16 twice, 4 × 4, automatic threads, 1 × 1), 853 files per pair, judgement files byte-identical and no other file differing beyond the known run-specific fields; report HTML and PDF identical |
| TB-GPDB test550 side A (547 samples, batch mode) against 2.2.0 | Passed: both batches (60 chunks) exited 0 on the first attempt; of the 2,196 judgement files 2,194 are byte-identical to 2.2.0 and the 2 provenance tables differ only in the two engine commit columns; the other files differ only in the engine fields and archive bytes of the evidence records, the VCF `##source` line and the batch folder written in the evidence sheets. The classification rules written before the run left the 62 evidence sheets (`EVIDENCE_SHEET.tsv`) unclassified (first classification failed); the rule for their batch folder (byte-identical once the 2.2.0 batch folder is replaced) was added after the run and adopted by the PI on 2026-12-07 (POST_HOC) |
| One CPU: installation and Hyb and Amp `run` without `--threads` | Passed: installation on one logical CPU (1 thread chosen) with the self-check passed; Hyb and Amp `run` without `--threads` chose 1 thread and exited 0, judgement files equal to 2.2.0 (only the two engine commit columns differ); installation without the assay pack exited 0 with Hyb and Amp `NOT_INSTALLED` and the WGS self-check passed |
| Assay pack: c5 with the pack = 2.2.0; WGS c5 without the pack = 2.2.0; Hyb and Amp without the pack exit 10 with the message; installation without the pack | Passed: with the pack the judgement files of the 7 run, interpret and batch cases equal 2.2.0; WGS `run` and `interpret` without the pack equal 2.2.0 and the runs with the pack; Hyb and Amp `run`, `interpret` and `preflight` without the pack exit 10 with the message and make no output folder (6 of 6); a changed pack stops with exit code 4; the self-check without the pack exits 0 |
| Conda package (offline build, dependency solve, install, c5 Hyb) | Passed: offline build exit 0; dependency solve of `gma=2.2.1` (dry run) from the 248 lock packages alone exit 0, every solved package the lock's version and build, and from the conda-forge and bioconda indexes (read on 2026-12-07) exit 0, the engine tools at the lock versions, 14 other packages (libraries, `pip`, `packaging`, CA certificates) at later versions and 12 at other builds; installed into the locked environment with `--no-deps`, exit 0, engine fingerprints equal to the engine commit; c5 Hyb `run` judgement files equal 2.2.0 (8 files; only the two engine commit columns differ) |
| Public snapshot check | Passed: strict public tree check (313 files; sample identifiers 0, internal paths 0); assay pack scan: copies, coordinates, panel names and spike-in sequence 0 |
| Release gate (terminal 1) | Passed 10/10 on 2026-12-07 (engine commit `bd764dc`, documents commit `ef43b70`): unit and integration tests 702 passed, 4 skipped, 0 failed (the 39 new tests passed); c5 judgement files 26 byte-identical; test550 side A 2,196 judgement files equal (2 with only the two engine commit columns), the first classification failure shown beside the classification adopted by the PI (POST_HOC); public snapshot of the documents commit 313 files, strict check passed; installation bundle from the documents commit without the assay pack (its only pack-equal files are 6 assay files of the gma_rdb bundle, allowed by the PI), Hyb and Amp `NOT_INSTALLED` |

### In-house WGS re-evaluation (691 samples; research data)

Internal research-use data, not a clinical validation; outside the release gate, with no performance criterion
(phenotypic DST, pDST, for reference). The judgements are those of 2.2.0 (release candidate rc1), which 2.2.1 gives
unchanged (table above). 691 samples from 24 sequencing runs. One run whose pDST reference was judged invalid (62
samples) is left out of the second set of values; the rule that leaves it out and its 20% threshold were fixed after
that run was seen, so those values are POST_HOC.

- pDST rows: 1,143 with all runs, 1,081 without that run.
- Judgement changes from 2.1.0: 1 of 13,986 drug rows (rule 3.2, breakpoint deletions; pyrazinamide `U` → `R`, pDST
  R); no unclassified change, no species change.

| Drug | All runs: sensitivity / specificity | Without that run (POST_HOC): sensitivity / specificity |
|---|---|---|
| Isoniazid | 0.8977 / 0.9043 | 0.9225 / 0.9384 |
| Rifampicin | 0.9556 / 0.9815 | 0.9834 / 0.9857 |
| Ethambutol | 0.7237 / 0.9262 | 0.7483 / 0.9212 |
| Pyrazinamide | 0.6889 / 0.9374 | 0.6889 / 0.9330 |
| Moxifloxacin | 0.9571 / 0.9928 | 0.9851 / 0.9923 |
| Levofloxacin | 0.9474 / 0.9921 | 1.0000 / 0.9915 |
| Amikacin | 0.9000 / 0.9934 | 0.9474 / 0.9930 |

## Known limitations

- Hyb and Amp need the assay pack (Assay pack).
- The 2.2.0 limitations stay (2.2.0 release notes, Known limitations), except two that 2.2.1 removes: a run without
  `--threads` no longer stops on a small machine (automatic threads), and the command help no longer cites
  internal design sections. Comments and docstrings of the source keep section numbers as design references; they
  are not shown to users.

## Engine identity

| | Value |
|---|---|
| Engine commit | `bd764dc15c6888e5db1ad310cccb90873c285fdd` |
| `--version` | `gmawgs 2.2.1 (gma-core 2.2.1; git bd764dc15c68; release; engine fingerprint d8936a925f22); assay WGS` (from a git copy of the engine commit; an installation without `.git` shows `git unknown`) |
| Engine fingerprints | `gmawgs` `d8936a925f228689480acb9184ef1934028f7b977167d5d5d9d61d29bebbb75d`, `gmahyb` `300fda5f35843c49e047a2aed456efadeeb3e417300edd9d4a74d1f06d850aab`, `gmaamp` `72aa53d3ad8b060e2e0bd38fafbcefe0ee717ede4e95dc24759563ab18236a4f` |
| Assay pack | 1.0.0, `MANIFEST.sha256` SHA-256 `eda6598d4438995be7dc3a9db51e9e12153e48646cd31d1cf13fb183761a55ff` |
| Release gate | `release_gate_v2_2_1_v1` passed 10/10 on 2026-12-07, evidence repository commit `83b0474` |
| Tag | `v2.2.1` (on the documents commit of these notes) |
