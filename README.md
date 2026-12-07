# GMA v2 (GenoMycAnalyzer)

GMA v2 reports drug resistance calls (gDST) of *M. tuberculosis* complex samples by the WHO catalogue of mutations,
third edition, with the DR type, lineage, spoligotype and QC, from whole genome sequencing (`gmawgs`), a hybrid
capture panel (`gmahyb`) or an amplicon panel (`gmaamp`). For non-tuberculous mycobacteria it reports the species
columns. The three commands share one engine (`gma-core`) and the same options and output formats.

Version 2.2.1. Release notes: `docs/release/RELEASE_NOTES_v2.2.1_en.md`. User manual:
`docs/manual/GMA_v2_MANUAL_en.md` (Korean: `GMA_v2_MANUAL_ko.md`). Installation guide:
`docs/manual/GMA_v2_INSTALL_en.md` (Korean: `GMA_v2_INSTALL_ko.md`).

## Installation

- Linux x86-64, or WSL2 with Ubuntu on Windows. Any number of logical CPUs (one works).
- The installation script `scripts/install_gma.sh` creates the locked conda environment (offline with a package
  cache), installs the four packages, writes `gma_env.sh` and runs the pre-run check and a self-check on synthetic
  reads (manual section 2.6).
- **Hyb and Amp need the assay pack.** The Hyb and Amp panel files (capture targets, primer and insert BEDs,
  spike-in reference) are not part of the public release; they are given on request. Request the assay pack via
  GitHub Issues: https://github.com/IRCGP-Lab/gma/issues (template: Assay pack request). Extract it into the
  resource root (`tar -xzf gma_assay_pack_1.0.0.tar.gz -C "$GMA_V2_RESOURCES"`). WGS does not need it. Without
  it, `gmahyb` and `gmaamp` `run` and `interpret` stop with exit code 10 and the request message.
- **GMA 1.x Hyb and Amp conda packages withdrawn.** The GMA 1.x conda packages `gmahyb` and `gmaamp` have been
  removed from the conda channel; if you need them, request them via GitHub Issues. If you already have them
  installed, do not install GMA 2 into the same conda environment: the commands have the same names.
- By hand (installation guide):

```bash
export PATH=<ENV_PREFIX>/bin:$PATH
export GMA_V2_RESOURCES=<resource root>

PIP_NO_INDEX=1 python -m pip install --no-deps --no-build-isolation \
  -e packages/gma_core -e packages/gmawgs -e packages/gmahyb -e packages/gmaamp

tar -xzf gma_assay_pack_1.0.0.tar.gz -C "$GMA_V2_RESOURCES"     # Hyb and Amp only
gmawgs --version
gmahyb preflight --for run --samplesheet sheet.tsv --outdir OUT
gmahyb run --samplesheet sheet.tsv --outdir OUT
scripts/run_tests.sh                    # ruff + pytest
```

## Commands

`<assay> run | interpret | preflight | report | config show | version` and, for WGS, `gmawgs batch-evidence |
batch-interpret | batch-run` (batch reinterpretation of GMA v1 results, next section), with
`--samplesheet`, `--outdir`, `--config <toml>`, `--set KEY=VALUE`, `--threads` (auto), `--jobs` (1),
`--mode whov3|whov3_tbp_lit` (whov3), `--resume`, `--batch`, `--resources`.

- `run` goes from FASTQ to report (sheet `sample_id`, `fastq_r1`, `fastq_r2`; `--from-bam` starts from a given
  BAM). `interpret` reads existing GMA 1.x outputs (sheet `sample_id`, `v1_output_dir`).
- Threads per sample: by default (`auto`) min(16, thread cap ÷ jobs), at least 1, so a run without `--threads`
  works on any machine. A number given with `--threads` must keep `--jobs` x `--threads` at or below the thread
  cap shown by `preflight` (with no load 70% of the logical CPUs, at least 1; manual section 7.1).

Details: the user manual.

## Batch reinterpretation of GMA v1 results (WGS)

The batch mode (`gmawgs batch-evidence | batch-interpret | batch-run`) re-interprets existing GMA v1 (1.1.6)
result folders in bulk, without running trimming, Kraken2, alignment or variant calling again (manual section 3.6).

- Input: a sheet with `sample_id` and `v1_output_dir` (a v1 result folder). WGS only: `gmahyb` and `gmaamp` refuse
  the batch commands (exit code 2). Each v1 folder must hold the FastQC data of the raw and trimmed reads, the
  Kraken2 / Bracken output and, for samples that passed the MTBC gate, the BAM, the `5_QC` files and the final VCF.
- Compared with `interpret`: the gma_sdb species second round is off (species detail columns `N/A`,
  `Non_default_parameters` `yes`), the report has no read view, and the evidence is kept in one archive per sample,
  so the calls can be made again without the BAM or the v1 folder.
- Which to use: `interpret` for a few samples; `batch-run` for hundreds of samples or more.
- TB-GPDB was built with this mode.
- `--accept-other-engine-evidence` and `--accept-evidence-settings-differences` are for development only; do not
  use them for routine analysis.

## TB-Profiler

GMA v2 does not run TB-Profiler and writes no `TBP_` columns. The TB-Profiler literature variants (tbdb) are part
of `gma_rdb` and are judged in the `whov3_tbp_lit` mode. To compare with TB-Profiler, run it separately on the
same reads (or on the GMA BAM), with its database version recorded, and compare at the variant level after left
normalisation (`bcftools norm -f <ref> -m-`) and at the drug level; TB-Profiler results are reference information
and are not used for gDST.

## License

The GMA v2 engine code (gma-core, gmawgs, gmahyb, gmaamp) is licensed under GPL-3.0-or-later (SPDX), as GMA 1.x;
the full text is in `LICENSE`. The database bundles (gma_rdb, gma_ldb, gma_sdb) keep their own licences in their
`LICENSES/` folders; see `docs/release/DATA_LICENSES_draft_en.md`.

## Repository rules

* Code, messages, logs, configuration, outputs and reports are in English.
* No sample identifiers or sample data in this repository; test data are synthetic or public reference sequence.
