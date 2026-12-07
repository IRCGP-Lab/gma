# GenoMycAnalyzer (GMA) v2 user manual

| Item | Content |
|---|---|
| Version | 2.2.1 (December 2026) |
| Scope | Linux command-line programs `gmawgs`, `gmahyb` and `gmaamp`. Windows through WSL2 (section 2.6) |
| Intended use | Research use. The results are genotypic predictions and do not replace phenotypic drug susceptibility testing |
| See also | Release notes 2.2.1 (`docs/release/RELEASE_NOTES_v2.2.1_en.md`), installation guide (`docs/manual/GMA_v2_INSTALL_en.md`), output map r6.15 (`schemas/output_map_r6_15.tsv`: every output column with its meaning and format) |
| License | Engine code: GNU GPL v3 or later (`LICENSE`, SPDX `GPL-3.0-or-later`). gma_rdb and gma_ldb carry the licences of their contents in their `LICENSES/` folders; gma_sdb has no licence file. Details: data licence document (`docs/release/DATA_LICENSES_draft_en.md`) |

The Korean edition is `docs/manual/GMA_v2_MANUAL_ko.md`; both editions have the same content.

---

## 1. What GMA v2 does

- From sequencing reads of *Mycobacterium tuberculosis* complex (MTBC) samples, GMA reports genotypic drug
  susceptibility (gDST) for 21 drugs by the WHO catalogue of mutations, third edition (WHO v3), together with the
  DR type, lineage, spoligotype and sample QC. For non-tuberculous mycobacteria (NTM) it reports the species.
- One command per assay:

| Command | Assay | Input |
|---|---|---|
| `gmawgs` | whole genome sequencing (WGS) | paired-end FASTQ |
| `gmahyb` | hybrid capture panel (Hyb, MycoChase-Hyb) | paired-end FASTQ |
| `gmaamp` | amplicon panel (Amp, MycoChase-Amp) | paired-end FASTQ |

- The three commands share one engine (`gma-core`), the same options and the same output formats. They can also
  re-interpret existing GMA v1 (1.x) result folders without re-running the upstream steps (`interpret`). The batch
  mode (`batch-evidence`, `batch-interpret`, `batch-run`) re-interprets existing GMA v1 (1.1.6) WGS result folders
  in bulk (WGS only; section 3.6).
- Call values per drug: `R` (resistant), `S` (no resistance variant found), `U` (uncertain significance, WHO
  group 3, or a resistance variant held back by a rule), `Not assessable (<reason>)` (not targeted, low depth, or
  sample QC failed) and `N/A` (does not apply). See section 5.4 for how to read them.

### 1.1 Settings that differ by assay (release defaults)

The release defaults of each assay are fixed in its assay profile and in gma_rdb. Results meant for reports should
use these defaults (section 6).

| Item | WGS | Hyb | Amp |
|---|---|---|---|
| Kraken2 database | K2 standard 251015 (obtained separately, section 2.4) | `species_v1` (bundled) | `species_v1` (bundled) |
| Bracken threshold (`-t`) | 0 | 10 | 0 |
| MTBC gate: minimum MTBC reads (`species.mtbc_gate_min_reads`) | 14473 | 144.6 | 24.24 |
| Low-depth limit for calls (DP) | 30 | 20 | 50 |
| Duplicate removal | yes | yes | no |
| Spike-in check | no | yes | yes |
| Spoligotype | 15-digit octal code | octal code, Research Use Only | not run (`N/A`) |
| WGS depth warning (median below 50x) | on | off | off |
| MTBC + NTM mixture tiers (competitive alignment) | off | on | off |
| Hierarchical NTM species report (group / species / subspecies) | - | on | - |
| Large deletions judged | yes | yes | no (dropout note only) |
| Deletion breakpoints decide the frame (section 1.2) | on | on | off |
| Deletion R only with depth QC passed | on | on | off |
| NTM-derived allele rule | on | on | off |
| Species not in the database reported | on | on | off |
| Junction SNV next to an amplicon dropout | - | - | excluded from the call |
| Missing v1 filtered reads in `interpret` | re-filtered from raw reads | same | same |
| Run-level contamination check | not available | off (`run_qc.*`, section 6.2) | not available |

### 1.2 Call rules in brief

With the release defaults the rules below apply. Every rule except the species groups has a setting key (section
6.2). How to read the call values is in section 5.4.

- **Deletion breakpoints (WGS, Hyb).** For a definite partial deletion of a WHO loss-of-function (LoF) gene, the
  engine looks for split and soft-clipped reads at both ends of the low-depth region (within 100 bp) and resolves
  the exact deleted bases when at least 3 read pairs support the same junction.
  - A resolved frameshift deletion is R by the WHO LoF rule; a resolved in-frame deletion is U. A resolved deletion
    that matches a catalogue row exactly follows that row first.
  - When the breakpoints are not resolved, the depth region decides for a drug the deletion made not assessable: R
    when the region overlaps the start codon, otherwise U. Other drugs keep their result and get the note. The note
    shows the breakpoints:
    `Partial deletion detected: <gene> <a>-<b> (breakpoints <a'>-<b'>, <n> bp, frameshift)` (or `in-frame`,
    `past 3′ end`, `breakpoints unresolved` or `breakpoints unresolved (IS6110)`).
  - Breakpoints give R only when the lineage is determined and, for WGS, the sample passes the WHO depth QC.
    Otherwise the breakpoints are not used for the call and the note `Breakpoints not used for the call
    (<reason>)` is added.
  - Seven lineage-associated deletion intervals (in gid, fbiB, pepQ and tlyA) are not used for R
    (`Lineage-associated deletion: not used for R`).
- **Deletion R needs the depth QC (WGS, Hyb).** Any R that comes from a large deletion (whole gene, start codon,
  breakpoint frameshift, or a catalogue row matched by resolved breakpoints) is given only when the sample passes
  the depth QC: WGS
  `WHO_depth_QC` PASS (median depth at least 15x and at least 95% of the genome at 20x or more); Hyb target median
  depth at least 15x and at least 95% of target positions at 20x or more. Otherwise the drug is
  `Not assessable (low depth)` with the note `Deletion not used for R: sample depth QC not passed (median <m>x,
  <r>% ≥20x)`. A drug that is R by a variant stays R.
- **NTM-derived alleles (WGS, Hyb).** When the share of non-MTBC *Mycobacteriaceae* reads in the Bracken species
  output is 0.02 or more, a WHO group 1-2 resistance variant is not used for R: the drug becomes U with the note
  `Possible NTM-derived allele (NTM fraction <x>, VAF <v>): not used for R`. A drug that is R by other evidence
  stays R. The fraction is written to `8_Kraken2/<s>.ntm_fraction.tsv` (section 5.1). Reason: reads of an NTM
  present in the sample can carry alleles at homologous positions that look like MTB resistance mutations.
- **Species not in the database (WGS, Hyb).** When the best ANI of a WGS NTM sample is below the species hold
  limit, when WGS ANI could not run and no primary locus reaches its species threshold, or when no primary Hyb
  locus reaches its species threshold, the species call is `Mycobacterium sp.` with
  `Possible species not in database (nearest ...)` and low confidence.
- **Amp junction SNV.** An SNV within 20 bp of an end of an amplicon dropout region whose alternative reads are
  mostly soft-clipped (80% or more) is left out of the call. It stays in `variants.tsv` (`Reported` = `No`) with
  the note `Excluded from the call: junction artefact`.
- **Missing v1 filtered reads (`interpret`, `run --from-bam`).** When a v1 folder has no
  `2_Filtered_Fastq/` reads, the engine re-creates them from the raw reads given in the sheet columns `fastq_r1` /
  `fastq_r2` with the trimming command of `run` (setting `refilter`). The species and mixture stages then run as
  usual. Hyb and Amp: a sample without the reads and without raw reads in the sheet stops the run at the check
  before the start (exit code 4). WGS: the check only warns; such a sample fails in the second-round species stage
  only when that stage applies to it (section 3.2).
- **NTM species groups.** *M. vulneris* belongs to MAC and *M. toneyamaense* to MUC. When the loci cannot separate
  them from the other members, the call is the group.

## 2. Installation

The full steps, with checks, are in the installation guide (`docs/manual/GMA_v2_INSTALL_en.md`). This section is a
summary.

### 2.1 Requirements

| Item | Value |
|---|---|
| Operating system | Linux x86-64; on Windows, WSL2 with Ubuntu (section 2.6) |
| conda | conda or miniconda; channels conda-forge and bioconda only |
| git | the engine records the commit it runs from the source tree |
| CPU | GMA installs and runs on a machine with a single logical CPU. By default (`--threads auto`) the engine chooses the threads per sample at start: min(16, thread cap ÷ jobs), at least 1. The cap is in the `capacity` line of `preflight`: min(70% of logical CPUs, logical CPUs - load - 20% of logical CPUs), at least 1 (section 7.1); at no load it is 1 on 1-2 logical CPUs, 2 on 4, 5 on 8, 8 on 12, 11 on 16. A number given with `--threads` must keep `--jobs` x `--threads` at or below the cap |
| Memory | WGS `run`: the Kraken2 standard index is about 101 GB (shared by memory mapping); ANI of a non-MTBC WGS sample up to about 12 GB |
| Disk | engine environment about 3.5 GB, SpoTyping environment 2.1 GB, bundled resources about 2.5 GB, WGS Kraken2 standard database 101.5 GB (WGS only). At the start of a run at least 50 GB free on the output file system (`run.min_free_disk_gb`) |

### 2.2 Conda environments

- **Engine environment:** created from the explicit lock `env/gma_v2_dev.explicit.txt` (248 packages; no solving).
  Without network, use a copy of the whole package cache folder (archives, extracted folders and `urls.txt`):

```bash
CONDA_PKGS_DIRS=<package cache copy> conda create -p <ENV_PREFIX> --offline --file env/gma_v2_dev.explicit.txt
python3 -B scripts/build_env_lock.py <ENV_PREFIX> /tmp/gma_v2_env.lock.tsv
cmp /tmp/gma_v2_env.lock.tsv env/gma_v2_dev.lock.tsv && echo "engine environment = lock"
```

- **SpoTyping environment** (WGS and Hyb `run`): a separate Python 2.7 environment of 128 packages
  (`env/gma_spo_v2.lock.tsv`). The engine checks it against the lock before `run` and does not start otherwise
  (exit code 4).

### 2.3 Engine

```bash
export PATH=<ENV_PREFIX>/bin:$PATH
PIP_NO_INDEX=1 python -m pip install --no-deps --no-build-isolation \
  -e packages/gma_core -e packages/gmawgs -e packages/gmahyb -e packages/gmaamp
gmawgs --version
```

- Install with `-e` from a git copy of the release commit; the engine reads `.git` to record the commit it runs.
  Without `-e` the commit is not recorded and the installation is identified by its engine fingerprint only.
- Keep `--no-build-isolation`: the packages need setuptools 77 or later, which is in the engine environment
  (84.2.1). Without it pip tries to download setuptools.
- `gmawgs --version` prints, for example, `gmawgs 2.2.1 (gma-core 2.2.1; git <commit>; release; engine
  fingerprint <hash>); assay WGS`.

### 2.4 Resources (database bundles)

The engine reads only pinned bundles from `--resources <folder>` or the environment variable `GMA_V2_RESOURCES`.

| Subfolder | Content | Used by |
|---|---|---|
| `gma_rdb_2.0.0-rc5/` | WHO v3 resistance catalogue, rules, gene regions, SnpEff database, assay BED files | all commands |
| `gma_ldb_2.0.0-rc2/` | lineage markers | all commands |
| `gma_sdb_2.0.0-rc4/` | NTM species calls (locus references, ANI reference genomes) | species stages (not read by the batch mode) |
| `reference/NC_000962.3/` | H37Rv reference genome and BWA index | alignment, variant calling |
| `kraken2/<db>/` | Kraken2 databases: `species_v1` (Hyb, Amp; bundled), `K2_DB_standard_251015` (WGS; obtained separately) | MTBC gate, species, NTM fraction |
| `taxonomy/<db>/` | MTBC taxid lists of both Kraken2 databases (`mtbc_taxids.tsv`; bundled; checked by every `preflight`) | MTBC gate |
| `gma_assay_pack_1.0.0/` | assay pack (Hyb and Amp only; given on request): Hyb capture BED, Amp primer and insert BEDs, spike-in reference with its BWA index and BEDs, GMA 1.x Amp QC BED | `run`, `interpret` (Hyb, Amp) |

- Each bundle is pinned by the SHA-256 of its manifest and checked before a run. Do not change bundle contents.
- The WGS Kraken2 standard database is not in the distribution package because of its size. Obtain it as described
  in the installation guide (section 4.1) and check it with `scripts/check_kraken2_db.py`.
- **Assay pack (Hyb and Amp).** The Hyb and Amp panel files are not part of the public release; they are given on
  request. Request the assay pack via GitHub Issues: https://github.com/IRCGP-Lab/gma/issues (template: Assay pack
  request). Extract it into the resource root (`tar -xzf gma_assay_pack_1.0.0.tar.gz -C "$GMA_V2_RESOURCES"`) and
  do not change its files (installation guide section 4.2). WGS does not need it. Without it, `gmahyb` and
  `gmaamp` `run` and `interpret` stop before anything else with exit code 10 and the message
  `Hyb/Amp assay pack is not installed. Request it via GitHub Issues: https://github.com/IRCGP-Lab/gma/issues (template: Assay pack request).`;
  with a changed pack they stop with exit code 4.
- **GMA 1.x Hyb and Amp conda packages.** The GMA 1.x conda packages `gmahyb` and `gmaamp` have been removed from
  the conda channel; if you need them, request them via GitHub Issues. If you already have them installed, do not
  install GMA 2 into the same conda environment: the commands have the same names.

### 2.5 Pre-run check (`preflight`)

```bash
gmahyb preflight --for run --samplesheet hyb.tsv --outdir OUT
gmawgs preflight --for interpret --samplesheet v1dirs.tsv --outdir OUT2
```

- Checks tools and versions, resource hashes, the sample sheet, the output folder and the thread cap (`capacity`
  line). `--full-hash` (with `--for run`) hashes every file of the Kraken2 database.
- `v1_filtered_fastq` line (`--for interpret`, `--for run --from-bam`): whether every sample has v1 filtered reads,
  or raw reads in the sheet for re-filtering. `FAIL` means the run would stop at its start.
- `--for run` also checks the SpoTyping environment (WGS and Hyb, not with `--from-bam`; line
  `environment:spotyping`).
- Hyb and Amp: line `resource:assay_pack` (version and folder of the assay pack). Without the pack `preflight`
  prints its lines and stops with exit code 10 and the request message.
- Not checked: batch mode sheets (use `--dry-run`), the BWA index, spike-in files and gma_sdb. A run can still stop
  at its own resource check after a passed preflight (exit code 4).

### 2.6 Windows (WSL2)

GMA runs inside WSL2 (Windows Subsystem for Linux, Ubuntu, x86-64) with the same Linux steps. An offline bundle and
an installation script make this easier.

**Offline bundle** (one uncompressed tar):

| Folder | Content |
|---|---|
| `gma-src/` | the engine source of the release commit, with the installation script and the self-check |
| `pkgs/` | a copy of the whole engine package cache (for the offline conda environment) |
| `spo_pkgs/` | the 128 SpoTyping packages |
| `gma-resources/` | the resources (gma_rdb, gma_ldb, gma_sdb, `species_v1`, `taxonomy`, reference). Not included: the WGS Kraken2 standard database and the Hyb and Amp assay pack (section 2.4; extract the pack into this folder before or after the installation) |
| `SHA256SUMS`, `BUNDLE_INFO.txt` | file hashes, commit and date of the bundle |

**Installation script:**

```bash
bash gma-src/scripts/install_gma.sh --prefix <new folder> --src gma-src --resources gma-resources \
  --pkgs pkgs --spo-pkgs spo_pkgs [--threads N|auto] [--wgs]
source <new folder>/gma_env.sh
```

| Step | What it does |
|---|---|
| (before) | checks Linux x86-64, conda, the lock file, the resource folder, and that `<prefix>/envs/gma` does not exist yet (exit 2 if not) |
| S0 | records CPUs, load, the chosen number of threads, memory and free disk; if the prefix is under `/mnt/<drive>`, writes a warning to `install_log/S0_system.log` (the installation continues) |
| S1, S2 | creates the engine environment from the lock (offline with `--pkgs`) and compares its package list with the lock |
| S3 | installs the four engine packages (not editable, no index, no build isolation) and prints the versions |
| S3b, S3c | creates the SpoTyping environment offline after checking the package hashes, and checks its lock |
| S4 | writes `<prefix>/gma_env.sh` (PATH, `GMA_V2_RESOURCES`) |
| S5 | `preflight --for run` for Hyb and Amp when the assay pack is in the resource folder (and WGS with `--wgs`); with neither, `gmawgs preflight --for interpret` |
| S6 | self-check with synthetic reads: expected species *M. tuberculosis*, RIF R (`rpoB_p.Ser450Leu`), INH R (`katG_p.Ser315Thr`) and no other R except RPT (which follows RIF). Without the assay pack the Hyb and Amp rows are `NOT_INSTALLED` "Hyb/Amp assay pack not installed" (not a failure) |

- Records: `<prefix>/install_log/STEPS.tsv` (with the threads used in column `threads`) and one log per step;
  `<prefix>/selfcheck/SELFCHECK.tsv`. Exit codes:
  0 all steps passed, 1 a step failed, 2 usage or system check.
- The bundle source has no `.git` and S3 does not install with `-e`, so the installation is identified by its
  engine fingerprint (section 2.3).
- Threads: `--threads auto` (the default) takes the engine's thread cap at install time (section 7.1) on the
  logical CPUs available to the script (as `nproc`) and the 1-minute load, at least 1 and at most 16. A number
  above the logical CPUs is lowered to them. S5 and S6 run one sample at a time (jobs 1 x N) and always with
  `--set run.max_threads=N`, so the installation also passes on a single logical CPU and on a busy machine. The
  chosen N is shown on the screen. `--pin-threads` is no longer needed (it is accepted and has no effect).
- The number of threads of the installation does not carry over to later analyses: each engine command chooses
  its threads at start (`--threads auto`, section 7.1) unless `--threads` is given.
- Without the assay pack the installation sets up WGS only (with the message where to request the pack). To add
  Hyb and Amp later, extract the pack into the resource folder; no reinstallation is needed.

**Tips for WSL**

- Keep the installation and the output folders inside the Linux file system of WSL (for example `~/gma`). Folders
  under `/mnt/c` are much slower and have different permissions.
- Open reports from Windows through `\\wsl$\<distribution>\...` or copy them to a Windows folder. The HTML report
  works without network.
- A PC usually has 8-16 logical CPUs. Without `--threads` the engine takes the thread cap (at no load: 5 on 8
  logical CPUs, 8 on 12, 11 on 16; section 7.1). A number given with `--threads` must be at or below the cap
  shown by `preflight`, or set `run.max_threads`.
- WGS `run` needs the 101.5 GB Kraken2 standard database and about 101 GB of memory for it. On a typical PC use
  Hyb, Amp, or WGS `interpret` of existing v1 results.

## 3. Commands

| Command | What it does | Sheet |
|---|---|---|
| `<assay> run` | FASTQ to results: checks, trimming, FastQC, Kraken2 / Bracken, MTBC gate, alignment, duplicate removal (not for Amp), alignment QC, spike-in check (Hyb, Amp), variant calling, SpoTyping (WGS, Hyb), interpretation | `sample_id`, `fastq_r1`, `fastq_r2` |
| `<assay> run --from-bam` | from a given BAM: no trimming, FastQC, Kraken2, alignment or spike-in (their v1 files are read from `v1_output_dir`); QC and calls from the BAM | `sample_id`, `bam`, `v1_output_dir` [, `bai`, `v1_sample_name`, `fastq_r1`, `fastq_r2`] |
| `<assay> interpret` | re-interpretation of an existing v1 (GMA 1.x) result folder | `sample_id`, `v1_output_dir` [, `v1_sample_name`, `fastq_r1`, `fastq_r2`] |
| `<assay> report` | HTML and PDF report per sample from a finished run folder (section 5.5) | - |
| `gmawgs batch-evidence` | batch mode, evidence layer: one evidence archive per sample (WGS only) | `sample_id`, `v1_output_dir` [, `v1_sample_name`, `bam`, `bai`, `aliases`, `status`] |
| `gmawgs batch-interpret` | batch mode, interpretation layer: calls from the evidence archives | `evidence/EVIDENCE_SHEET.tsv` (`sample_id`, `evidence` [, `aliases`]) |
| `gmawgs batch-run` | batch mode in chunk processes: evidence then interpretation per chunk, batch tables merged in sample ID order | as `batch-evidence` |
| `<assay> preflight` | pre-run check (section 2.5) | an `interpret` or `run` sheet |
| `<assay> config show [--json]` | every parameter with its value, default, source and whether it can be changed | - |
| `<assay> version`, `--version` | engine identity (version, git commit, engine fingerprint) | - |

The command help (`<assay> <command> --help`) lists the options; they are described in this manual.

### 3.1 Common options

| Option | Meaning | Default |
|---|---|---|
| `--samplesheet` | sample sheet (section 3.2) | required |
| `--outdir` | output folder (section 3.3) | required (except `--dry-run`) |
| `--batch` | batch name (start of the batch table file names) | `GenoMycAnalyzer` |
| `--mode` | interpretation mode: `whov3` (WHO v3 only) or `whov3_tbp_lit` (plus TB-Profiler and literature evidence) | `whov3` |
| `--threads` | threads per sample: a number, or `auto` = min(16, thread cap ÷ (chunks x jobs)), at least 1 (section 7.1) | `auto` |
| `--jobs` | samples processed at the same time | 1 |
| `--ani-max-concurrent` | WGS species ANI stages at a time (0 = automatic) | 0 |
| `--resume` | continue in an existing output folder even when settings or inputs differ (section 4) | off |
| `--restart` | move an existing GMA output folder to `<outdir>.prev_<UTC time>` and start again (section 4) | off |
| `--keep-intermediates` | intermediate files of `run`: `audit`, `minimal`, `all` (section 5.3) | `audit` |
| `--config` | user configuration file (TOML) | none |
| `--set KEY=VALUE` | set one parameter (repeatable) | - |
| `--resources` | resource folder | `$GMA_V2_RESOURCES` |

### 3.2 Sample sheets

- UTF-8, tab-separated, one header line, one row per sample, LF line ends (CRLF is refused). Columns in any order;
  unknown columns and empty lines are refused. All paths absolute.
- `sample_id`: 1-64 characters (letters, digits, `.`, `_`, `-`), first a letter or digit, no `..`, unique also when
  case is ignored. Sample names come only from the sheet, never from file or folder names.

| Column | Sheets | Meaning |
|---|---|---|
| `sample_id` | all | sample name used in every output |
| `fastq_r1`, `fastq_r2` | `run` (required); `interpret`, `run --from-bam` (optional) | raw read FASTQ (gz). In `interpret` and `run --from-bam` they are read only when the v1 filtered reads are missing (re-filtering, section 1.2) |
| `v1_output_dir` | `interpret`, `run --from-bam`, batch | a v1 result folder (the folder that holds `3_fastqc/`, `5_QC/`, `8_Kraken2/` ...) |
| `v1_sample_name` | `interpret`, `run --from-bam`, batch | the name v1 used inside its folder, when it differs from `sample_id` |
| `bam`, `bai` | `run --from-bam` (required `bam`), batch (optional) | BAM to start from, or a BAM that replaces `4_Aligned_Bams/<s>_dup_removed.bam`; index (default: next to the BAM) |
| `aliases` | batch | other IDs of the sample, separated by `;` |
| `status` | batch | status column; a sheet with any row whose status is `hold`, or whose file name contains `hold`, is refused as a whole |
| `evidence` | `batch-interpret` | evidence archive made by `batch-evidence` |
| `run_id`, `ntc` | `run`, `interpret`, `run --from-bam` (optional) | sequencing run and no-template control flag (`ntc`: `yes`, `no` or empty). Read only by the Hyb run-level checks (`run_qc.*`, off by default) |

**Re-filtering in `interpret`.** If some v1 folders have no `2_Filtered_Fastq/` reads, add `fastq_r1` and
`fastq_r2` for those samples. Check with `preflight --for interpret` (line `v1_filtered_fastq`). The setting
`upstream.filtered_fastq_fallback` chooses the method: `refilter` (default; raw reads from the sheet), `bam` (reads
from the v1 BAM; samples with a v1 BAM only) or `none` (stages that need the reads stop).

### 3.3 Output folders

- The engine looks at the output folder before it starts:
  - absent or empty: a new run;
  - a GMA run folder of the same command, assay, settings and inputs: the run continues there (section 4);
  - a GMA run folder with other settings or inputs: the run does not start and lists the differences (exit code
    4); use `--resume` to continue anyway or `--restart` to start again;
  - a non-empty folder that is not a GMA run folder: neither used nor moved (exit code 4; `batch-run`: 2).
- Changed git-tracked files in the engine source tree are refused (exit code 9).

### 3.4 Examples

```bash
# Hyb from FASTQ, 4 samples at a time, 8 threads each (32 threads in total)
gmahyb preflight --for run --samplesheet hyb.tsv --outdir OUT
gmahyb run --samplesheet hyb.tsv --outdir OUT --batch HYB01 --jobs 4 --threads 8
gmahyb report --outdir OUT

# re-interpret existing v1 WGS results
gmawgs interpret --samplesheet v1dirs.tsv --outdir OUT2 --batch WGS01

# on a busy shared server whose load lowers the thread cap
gmawgs run --samplesheet wgs.tsv --outdir OUT3 --jobs 2 --threads 16 --set run.max_threads=32

# see every parameter and its value
gmawgs config show
```

### 3.5 Reports (`report`)

```bash
gmawgs report --outdir <finished run folder> [--batch <name>] [--sample <id>]... [--report-dir <folder>] \
  [--format both|html|pdf]
```

- Reads a finished run folder and writes `<sample>.report.html` and `<sample>.report.pdf` to
  `<outdir>/13_Report/` (or `--report-dir`). It changes no result file.
- `--sample` (repeatable) limits the samples; the default is every sample. `--batch` is needed only when the folder
  holds more than one batch table.
- The folder must have `provenance/run_manifest.json`. For `batch-run` give a chunk's interpretation folder
  (`chunks/cNN/interpret`); the top `batch-run` folder is refused (exit code 3).
- Contents and how to read them: section 5.5.

### 3.6 Batch reinterpretation of GMA v1 results (WGS)

- The batch mode re-interprets existing GMA v1 (1.1.6) result folders in bulk, without running trimming, Kraken2,
  alignment or variant calling again. TB-GPDB was built with this mode.
- Two layers. The evidence layer (`batch-evidence`) reads each v1 folder and BAM once and writes one evidence
  archive per sample (`evidence/<s>.evidence.tar.gz`). The interpretation layer (`batch-interpret`) makes the calls
  from the archives only (no BAM, no v1 folder), so the calls can be made again later from the archives.
  `batch-run` does both: it splits the sheet into chunk processes (`--chunks`) and merges the batch tables in
  sample ID order.

**Input**

- Assay: WGS only. `gmahyb` and `gmaamp` refuse the batch commands (exit code 2); use `interpret` for Hyb and Amp
  v1 results.
- Sheet: `sample_id`, `v1_output_dir` [, `v1_sample_name`, `bam`, `bai`, `aliases`, `status`] (section 3.2). A v1
  output folder may hold many samples; `v1_sample_name` (default `sample_id`) is the name v1 used inside it.
- Files read from each v1 folder (`<s>` = the v1 sample name):

| File | Needed for |
|---|---|
| `3_fastqc/<s>_R1_fastqc/fastqc_data.txt` and `<s>_R2_fastqc/fastqc_data.txt` (or `<s>_1_fastqc`, `<s>_2_fastqc`) | every sample |
| `3_fastqc/<s>_Filtered_R1_fastqc/fastqc_data.txt` and `<s>_Filtered_R2_fastqc/fastqc_data.txt` | every sample |
| `8_Kraken2/<s>.S.braken` (Bracken), or `8_Kraken2/<s>.kreport` when v1 Bracken failed | every sample |
| `4_Aligned_Bams/<s>_dup_removed.bam` and `.bai` (or the sheet's `bam`, `bai`) | samples that passed the MTBC gate |
| `5_QC/<s>_dup_removed.whole.stats`, `<s>.depth.average`, `<s>.MAPQ`, `<s>.depth.001X`, `<s>.depth.050X`, `<s>.depth.100X` | samples that passed the MTBC gate |
| `6_Variant_Call/<s>_filtered.vcf` | samples that passed the MTBC gate |
| `7_spoligotyping/<s>.spologityping.out` | `Spoligotype` (`-` without the file) |
| `1_fastq_validate/<s>_R1.log`, `<s>_R2.log`; `2_Filtered_Fastq/<s>_Filtered_R1.fastq.gz`, `_R2.fastq.gz`; `4_Aligned_Bams/<s>_dup_removed.out` | read and base counts and duplicates when present (otherwise `N/A`, reason in `na_reasons`) |

- Required options: `--exclusion-dir` with `--exclusion-list-version` (a folder with `SHA256SUMS` and the ID files
  it names; the version is the SHA-256 of `SHA256SUMS`), and `--hold-sheet` with `--hold-sheet-sha256`
  (repeatable). A sample whose `sample_id` or alias is on the exclusion list or on a hold sheet is refused before
  any output is made, and so is a sheet whose file name contains `hold`. Without lists of your own, give a list
  with one placeholder ID that is none of your samples (compared without case) and a hold sheet with the header
  only:

```bash
mkdir excl && printf 'id\nNO_EXCLUSIONS\n' > excl/ids.tsv
(cd excl && sha256sum ids.tsv > SHA256SUMS)
printf 'sample_id\n' > no_hold.tsv
gmawgs batch-run --samplesheet sheet.tsv --outdir OUT --chunks 4 --jobs 2 \
  --exclusion-dir excl --exclusion-list-version "$(sha256sum excl/SHA256SUMS | cut -d' ' -f1)" \
  --hold-sheet no_hold.tsv --hold-sheet-sha256 "$(sha256sum no_hold.tsv | cut -d' ' -f1)"
```

- Optional: `--upstream-sheet` / `--upstream-sheet-sha256` and `--dry-run` (`batch-evidence`, `batch-run`),
  `--chunks` (`batch-run`).

**Differences from `interpret`**

| | `interpret` | batch mode |
|---|---|---|
| Assays | WGS, Hyb, Amp (Hyb and Amp with the assay pack) | WGS only |
| gma_sdb species second round | on (when gma_sdb is installed) | off: the species detail columns are `N/A`; the `Species` column (Kraken2 / Bracken) is reported |
| `Non_default_parameters` | `yes` only when a result setting differs from its default | always `yes`, because the species module is off by design (the drug calls use the defaults; section 6.1) |
| QC columns `N/A` | `Q30_bases_rate_raw`; WGS `Classified_rate` has a value only without Bracken output | the same (section 5.6) |
| Report read view | with the v1 BAM | none (no alignment file is kept) |
| What is kept | one run folder | one evidence archive per sample, and the batch tables |
| Exclusion list and hold sheets | not used | required |
| Parallel work | `--jobs` in one process | `batch-run --chunks` (chunk processes) |

- The NTM-derived allele rule works in both (it reads the v1 Bracken output).
- **Which to use:** `interpret` for a few samples; `batch-run` for hundreds of samples or more.

**Evidence checks**

- **Evidence archives are tied to the evidence-layer version.** The interpretation layer accepts only archives
  made by an engine with the same evidence-layer version; archives of another version are refused, so re-run
  `batch-evidence`.
- **Settings check.** `batch-interpret` compares the settings recorded in each archive with its own settings
  and stops when they differ (settings of order and resources, and settings used only by the interpretation layer,
  are not compared). The result is the provenance column `Evidence_settings_check`.
- `--accept-other-engine-evidence` and `--accept-evidence-settings-differences` are for development only: do not
  use them in routine analysis. Whenever one is given, it is recorded in every row of the provenance table
  (`Evidence_engine_check`, `Evidence_settings_check`).

**Checks before a run**

- `--dry-run` checks the sheet, the exclusion list, the hold sheets, the upstream sheet, the paths and the v1 input
  files (Kraken2 / Bracken and FastQC) without processing any sample.
- A v1 sample with a Kraken2 report but no Bracken output gets the MTBC gate from the Kraken2 report (provenance
  column `MTBC_gate_source`); its species is not determined. A v1 sample without any Kraken2 output fails the input
  check, and then the run writes no batch tables. Find such samples with `--dry-run`, take them out of the sheet and
  run them with `run` from FASTQ.

## 4. Continue and start again (`--resume`, `--restart`)

- When a stopped run (signal, server restart, failed sample) is given again with the same command, the engine
  continues in the same folder without an option if all of these equal the earlier run: the command, the assay and
  `--batch`; the SHA-256 of the sample sheet; every setting except those of order and resources (`--threads`,
  `--jobs`, `run.max_threads` and the other keys listed in section 6.1); the resources (including `--from-bam` and
  `--keep-intermediates`) and the engine fingerprint.
- If anything differs the run does not start and lists the differences (exit code 4). Then:
  - `--resume`: continue anyway; the stages that use a changed setting or input run again;
  - `--restart`: the folder is renamed to `<outdir>.prev_<UTC time>` and the run starts in a new folder. Nothing is
    removed. A folder that is not a GMA run folder is never moved;
  - or give another output folder.
- Each stage has a key (stage version, input SHA-256, parameters, tool versions, engine fingerprint). A stage whose
  key and recorded output hashes are unchanged is skipped. A stage stopped in the middle runs again from its start.
  A continued run gives the same outputs as a run done in one go.
- A new engine version (new fingerprint) does not continue without an option; with `--resume` every stage runs
  again.
- `batch-run` continues chunk by chunk under the same rules.

## 5. Outputs

### 5.1 Folder layout (`run`, WGS)

| Location | Content |
|---|---|
| `<batch>.gDST_summary.tsv` | summary table: one row per sample (species, lineage, spoligotype, DR type, QC, call per drug, notes) |
| `<batch>.drug_calls.tsv` | 21 rows per MTBC sample: call, evidence variants, notes |
| `<batch>.variants.tsv` | variants considered for the calls (per sample and variant), with WHO group and whether they were used |
| `<batch>.low_depth_assessability.tsv` | low-depth reasons per drug |
| `<batch>.limitations.tsv` | species limitation rows per sample (`Sample`, `Topic`, `Limitation`) |
| `<batch>.provenance.tsv` | provenance per sample (50 columns): upstream versions, MTBC gate values, engine commit, database versions, interpretation mode, settings of the call rules, `Non_default_parameters` |
| `1_fastq_validate/` | FASTQ checks |
| `2_Filtered_Fastq/` | trimmed FASTQ (removed by `audit`) |
| `3_fastqc/` | FastQC of raw and trimmed reads |
| `4_Aligned_Bams/` | `<s>_dup_removed.bam` and index, duplicate statistics |
| `5_QC/` | depth, MAPQ, samtools stats, sample depth (`<s>.sample_depth.tsv`), read statistics (`<s>.read_stats.tsv`) |
| `6_Variant_Call/` | final VCF `<s>_filtered.vcf`, normalised VCF, re-call VCFs, annotated variants |
| `7_Lineage/`, `7_spoligotyping/` | lineage call; SpoTyping output (WGS, Hyb) |
| `8_Kraken2/` | Kraken2 / Bracken output, MTBC gate, NTM fraction (`<s>.ntm_fraction.tsv`) |
| `9_Assessability/` | assessability per drug, depth per position |
| `10_Judgement/` | drug call and variant tables per sample |
| `11_Species/` | species call details, limitations, species levels (`<s>.species_levels.tsv`) |
| `12_Coinfection/` | Hyb mixture tier records (H1 candidates only) |
| `13_Report/` | HTML and PDF reports, written by `report` (section 5.5) |
| `intermediates/` | stage work folders kept by `--keep-intermediates all` |
| `provenance/` | run records (section 5.2) |
| `logs/<s>/` | logs per stage and tool |

- `interpret`, `run --from-bam` and the batch mode read the upstream files from the v1 folder, so there are no
  `1_`-`4_` folders and no `7_spoligotyping/` (`run --from-bam` writes `5_QC/` and `6_Variant_Call/` from the BAM).
  The exception: when the v1 filtered reads are missing, `interpret` and `run --from-bam` write the replacement
  reads to `2_Filtered_Fastq/`, with their source in `<s>.filtered_fastq_source.tsv` (section 1.2).
- Batch mode folders: `evidence/` (archives, `EVIDENCE_SHEET.tsv`), `12_Evidence/` (unpacked evidence, including
  `<s>.breakpoint_reads.tsv`) and the batch tables; `batch-run` keeps archives and per-chunk folders under
  `chunks/cNN/`.
- Column meanings, formats and value lists: output map r6.15 (`schemas/output_map_r6_15.tsv` in the source tree).
  No cell is empty: `-` means no value, `N/A` means the column does not apply. Read columns by name, not by
  position.

### 5.2 Version and provenance records

| File | Content |
|---|---|
| `provenance/run_manifest.json` | command, arguments, engine (`gma_core_version` = `2.2.1`, `git_commit`, `engine_fingerprint`), `build_status` (`release`), sheet SHA-256, database versions and manifest hashes (Hyb and Amp: also the assay pack, `resources.assay_pack`), interpretation mode, `non_default_parameters`, `unimplemented_columns`, `not_applicable_columns`, stage results, times, resource plan (`capacity`, with `threads_source`) |
| `provenance/resolved_config.json` | every parameter with its value and source layer (`assay_default`, `gma_rdb`, `config_file`, `cli`) |
| `provenance/stages/<s>/<stage>.json` | per stage: version, key, input SHA-256, tool versions, commands, output SHA-256 |
| `provenance/inputs/` | input files read (name, path, SHA-256, size; for `interpret` and the batch mode the v1 files) and the BAM header `@PG` records |
| `provenance/runs/` | a copy of the manifest and configuration for every invocation (resumes included) |
| `provenance/cleanup/` | files removed by the intermediate-file policy (name, size, SHA-256) |
| `provenance/timing.tsv`, `timing_summary.tsv` | stage times and the load at stage start |

- The engine commit columns of the provenance table are `<commit>-dirty` when the source tree was not clean.

### 5.3 Intermediate files (`run`)

| Value | Removed after a successful run |
|---|---|
| `audit` (default) | trimmed FASTQ, FastQC zip, Kraken2 read output, `tmp/` |
| `minimal` | as `audit`, plus the BAM and index (`run --from-bam` keeps the given BAM) |
| `all` | `tmp/` only; stage work folders are kept in `intermediates/` |

- The work folders of single stages (variant calling, alignment QC, spike-in) are removed when the stage ends
  (kept in `intermediates/` with `all`); the files of the variant-calling work folder are recorded in
  `provenance/cleanup/<s>.call_work.tsv`.
- The cleanup in the table runs once, after all samples and the batch tables, and is recorded first. A run with a
  failed sample stage removes nothing in it. The engine removes only files it made in that run.
- The report needs the BAM for its read view. With `minimal` the report is written without the read view.

### 5.4 How to read the calls

- **R:** a WHO group 1 or 2 variant, or a loss-of-function deletion, supports resistance. A variant at VAF
  0.10-0.75 is called R only when all heteroresistance evidence criteria pass; such a call has the note
  `Heteroresistance`.
- **S:** no resistance variant was found at assessable positions. S is not proof of susceptibility.
- **U:** uncertain. Either a WHO group 3 variant (uncertain significance) at VAF 0.75 or more, or a resistance
  variant held back by a rule; the note says which rule (for example `Possible NTM-derived allele ...`,
  `Lineage-associated deletion: not used for R`, an in-frame deletion).
- **Not assessable (low depth / not targeted / sample QC failed):** the drug could not be judged. For deletions in a
  sample below the depth QC, see section 1.2.
- **N/A:** the drug or column does not apply (for example PAS in `whov3` mode).
- **DR type** follows the WHO 2025 definitions (for example DS-TB, Hr-TB, RR-TB, MDR-TB, pre-XDR-TB, XDR-TB; exact
  values in the output map). When a drug needed for DS-TB or Hr-TB is not assessable, the type is
  `Not determined (incomplete)`. A note names defining drugs that are not assessable
  (`DR type incomplete: <drugs> not assessable`).
- **Sample QC and depth:** `QC_Status` uses the GMA limits (Q30 read rate after filtering 80%, mean depth 30,
  species fraction 50%). `WHO_depth_QC` uses the WHO limits (median depth 15x, 95% of positions at 20x). WGS
  samples that pass but have a median depth below 50x get the note 'Sample depth below 50x: minority variants (VAF
  0.10) and partial deletions may be missed'.

### 5.5 Reports

- `report` writes, per sample, an HTML report (one self-contained file that works without network) and a PDF report
  (A4, the same content without the interactive read view). Repeated runs on the same folder give byte-identical
  PDFs. The reports are in English and marked RESEARCH USE ONLY.
- **Header:** sample name, assay, `Analysis completed` time (UTC, the end of the run), and summary boxes. WGS and
  Amp: organism (with the lineage), resistance profile (DR type and resistant drugs), sample QC with the median
  depth, mixed infection. Hyb: final identification, MTBC signal, sample QC. A WGS sample with the depth warning
  gets a banner under the header.
- **Sections by assay:** WGS: 1-5 as below. Hyb: 1 Identification by level and 2 MTBC signal and co-infection come
  first, so the sections below are 3-7. Amp: 5 Amplicon QC (number of amplicons, median of the amplicon median
  depths, amplicons below 20x, pass rate, dropout genes, variants near a dropout, lowest amplicons) comes before
  Method, which is 6. For a sample that is not MTBC the report has no
  summary circles and no drug table; a box says that TB drug resistance is not reported and why.
- **Genotypic drug susceptibility summary:** one circle per drug for 17 drugs (RIF, INH, EMB, PZA, LFX, MFX, BDQ,
  LZD, CFZ, DLM, PMD, AMK, KAN, CAP, STM, ETO, CYC) in four states: Resistant, Susceptible (no resistance variant
  detected), Uncertain significance, Not assessable. Heteroresistance is not shown separately in the summary.
- **1. Drug resistance (WHO catalogue v3):** one row per drug, grouped into first-line and second-line / new
  drugs, with the call, the variant with VAF and depth, the WHO group and notes. PAS is NA in the WHO v3 mode;
  rifapentine, prothionamide and terizidone are inferred from RIF, ETO and CYC (WHO catalogue v3, table 1);
  kanamycin and capreomycin are marked research use. A footnote explains the call rules (group 1-2 variants and
  LoF deletions = R; VAF 0.10-0.75 only with the heteroresistance criteria; how partial deletions are called).
- **2. Read evidence for resistance variants:** the reads around each variant or deletion that determines an R
  call (WHO group 1-2, heteroresistance included, and LoF deletions; group 3 variants are listed in the table
  only). Up to 200 read pairs per target, the same ones every time. The HTML view is interactive (igv.js 3.8.10,
  bundled); the PDF shows a static depth plot of all reads over the same window. Without an alignment file (batch
  mode, an `interpret` folder without a v1 BAM, or `--keep-intermediates minimal`) this section says why it is
  empty.
- **3. Sample QC:** WGS: genome median depth, share at 20x or more with the WHO depth QC, depth tier. Hyb and Amp:
  target median depth, share of target positions at 20x or more, on-target rate. All: Q30 bases, sample QC, MTBC
  reads and fraction, MTBC detection (the gate values).
- **4. Species and lineage:** species, lineage with score and the number of markers used, spoligotype (octal code
  only; Hyb Research Use Only; not for Amp), mixed lineage, large deletions.
- **5. Method, versions and limitations:** engine version, commit and fingerprint, database versions, the summary
  notes, and the limitations: genotypic prediction only (phenotypic confirmation recommended for U and NA), no
  detection of mechanisms outside the catalogued genes, kanamycin and capreomycin for research use. The full
  provenance stays in the run's `provenance/` folder.
- Fonts (Liberation Sans and Mono, OFL) and igv.js (MIT) are part of the engine package; no extra installation is
  needed.

### 5.6 Columns that are `N/A`

- QC columns: Amp has no duplicate removal, so `Duplicated_reads` and `Duplication_rate` are `N/A`. In
  `interpret`, `run --from-bam` and batch mode `Q30_bases_rate_raw` is `N/A` (the raw reads are not read), and for
  WGS `Classified_rate` has a value only for samples without Bracken output. The reason is in the `na_reasons` field
  of `5_QC/<s>.read_stats.tsv`.
- With the species module off (batch mode) or without gma_sdb, the species detail columns are `N/A` and listed with
  the reason in `not_applicable_columns`.
- Amp: `Spoligotype` is always `N/A`.

## 6. Parameters

- `<assay> config show` prints every parameter with its value, default, source, unit and whether it can be changed
  (`user_overridable`). The last lines list parameters that differ from their defaults.
- Change parameters with `--set KEY=VALUE` or a TOML file (`--config`). Precedence: assay default < gma_rdb <
  configuration file < command line. A key that cannot be changed is refused (exit code 2).
- **Use the release defaults for results you report.** Results with changed result-relevant settings are for
  research; the performance measures were shown with the defaults only.
- `<assay> config show --json` prints all 170 keys with the values of that assay.

### 6.1 `Non_default_parameters`

- `yes` in the provenance table when any parameter that can change results differs from its default.
  `run_manifest.json` `non_default_parameters` lists every changed key, the order and resource keys included.
- Keys that change only order or resources are not counted: `run.threads` (`--threads`), `run.jobs` (`--jobs`),
  `run.ani_max_parallel` (`--ani-max-concurrent`), `run.max_threads`, `run.kraken2_max_parallel`,
  `run.memory_limit_gb`, `run.min_free_disk_gb`, `run.spotyping_prefix`, `kraken2.memory_mapping`,
  `timing.enabled`.
- In batch mode the column is always `yes`, because the species module is switched off there by design; the drug
  calls use the defaults.

### 6.2 Keys of the call rules

| Key | WGS | Hyb | Amp |
|---|---|---|---|
| `large_deletion.breakpoint_rule` | true | true | false |
| `large_deletion.breakpoint_scope` (`non_r`: every non-R row with the partial-deletion note; `not_assessable`: only rows the deletion made not assessable) | non_r | non_r | not_assessable |
| `large_deletion.breakpoint_min_reads` / `_window` | 3 / 100 | 3 / 100 | 3 / 100 |
| `large_deletion.lineage_associated_deletions` / `_window` | 7 intervals / 50 | 7 intervals / 50 | empty / 50 |
| `large_deletion.depth_qc_rule` | true | true | false |
| `coinfection.ntm_allele_rule` (`off`, `listed`, `all`, `all_vaf`) | all | all | off |
| `coinfection.ntm_allele_min_fraction` | 0.02 | 0.02 | 0.02 |
| `species.not_in_database_rule` | true | true | false |
| `amp.junction_artefact_action` (`note`, `exclude`; Amp only) / `_max_distance` / `_min_softclip_fraction` | note (no effect) | note (no effect) | exclude / 20 / 0.8 |
| `upstream.filtered_fastq_fallback` (`refilter`, `bam`, `none`) | refilter | refilter | refilter |

- The `run_qc.*` keys (Hyb only: run blank and same-run genotype checks) are off by default. Results with them on
  are for research.

### 6.3 Other main keys

| Group | Main keys (default) | Meaning |
|---|---|---|
| `qc.*` | `min_coverage_depth` (30), `min_q30_reads_rate_filtered` (80), `min_species_fraction` (50), `who_min_median_depth` (15), `who_min_fraction_ge20x` (0.95), `wgs_depth_warning_median` (WGS 50) | sample QC limits and the WGS depth warning |
| `interpretation.*` | set by gma_rdb: `mode`, `r_vaf_threshold`, `heteroresistance_lower_bound_<assay>` (0.10), `low_depth_min_dp_<assay>` | calls; catalogue grades and rule tables cannot be changed |
| `low_depth.*` | `rule` (`B+`), `lof_gene_max_fraction_below` (0.5) | low-depth rule |
| `lineage.*` | `min_markers_used`, `min_main_score_gap`, `caprae_tie_rule` | lineage hold rules |
| `species.*` | `enabled` (true), `mtbc_gate_min_fraction` (0.1), `mtbc_gate_min_reads` (per assay), `ani_species_min` (96) | MTBC gate and species |
| `variants.*` | `nearby_merge_max_gap` (10), `nearby_merge_max_span` (30) | nearby variants of one allele judged together |
| `upstream.call_*` | the 8 variant-calling limits of `run` (v1 values per assay) | `run` only; `interpret` and the batch mode stop on a non-default value (exit code 2) |

**Values that cannot be changed:** bwa `mem -K` (fixed for determinism), mpileup depth limits,
`large_deletion.min_length` (50) and `max_depth` (10), the Kraken2 database per assay, catalogue grades and rule
tables, and every other key that `config show` lists with `user_overridable` = `no`.

## 7. Resources

### 7.1 Threads and the thread cap

- Total threads of a run = `--jobs` x `--threads` (`batch-run`: `--chunks` x `--jobs` x `--threads`).
- Cap: `run.max_threads` when it is above 0; by default (0) it is computed at start:
  min(floor(0.7 x logical CPUs), floor(logical CPUs - 1-minute load - 0.2 x logical CPUs)), at least 1.
  `preflight` shows it in its `capacity` line.
- Threads per sample (`run.threads`, `--threads`): by default (`auto`, setting value 0) the engine chooses at start
  min(16, cap ÷ (chunks x jobs)) (integer division), at least 1, and records the value and its source
  (`threads_source` `automatic`) in the run manifest. `batch-run` chooses once and gives the same number to every
  chunk. A number given by the user (`threads_source` `user`) is used as given; the engine refuses the run only
  when the total threads exceed the cap (exit code 2, no file written).

| Logical CPUs | 1-minute load | Cap | Automatic threads, 1 sample |
|---|---|---|---|
| 1 | 0 | 1 | 1 |
| 16 | 0 | 11 | 11 |
| 32 | 2 | 22 | 16 |
| 64 | 40 | 11 | 11 |
| 224 | 260 | 1 | 1 |

- On a busy shared server the automatic choice can be small. To use more threads, give the number of threads you
  mean to use: `--set run.max_threads=<total threads>` (`jobs x threads`; `batch-run`: `chunks x jobs x threads`),
  or `max_threads` under `[run]` in a `--config` file. There is no environment variable for it; give it with every
  engine command (`run`, `interpret`, `preflight`, `batch-*`).
- `run.max_threads` changes no result: it is an order and resource key, not counted in `Non_default_parameters`. The cap
  protects shared machines; a large value switches that protection off, so choose a value the machine can really
  give.
- Threads per sample do not change results (determinism checked: 1 x 16 and 4 x 4 gave byte-identical call
  files; 1 x 1 on a single CPU too, for the Hyb and Amp test samples, in about 3.5-3.8 times the time of 1 x 16).
- The engine counts the logical CPUs the process may use (its CPU affinity, as `nproc`; a CPU set given by
  `taskset` counts), and records `os.cpu_count()` as well. A container CPU quota without a CPU set is not seen; in
  such a setting choose `--threads` (or `run.max_threads`) for the CPUs really given.
- Some stages use more threads than `--threads`: FastQC always uses 4, and alignment and variant calling run as
  pipes of several programs at once. With `--threads 1` about 27 threads were seen at the peak; they share the
  CPUs given and do not change results.
- `--jobs` in one process: the Python parts share one interpreter, so many jobs can make each sample slower. Use
  `--jobs 4` or less per process; for more, split the sheet (batch mode: `batch-run --chunks`).

### 7.2 Memory, disk and long stages

- **Kraken2 (WGS `run`):** the standard index is about 101 GB. By default it is read by memory mapping and shared by
  processes through the page cache; `run.kraken2_max_parallel` (default 4) limits Kraken2 stages at a time. Without
  memory mapping the number is limited by `run.memory_limit_gb` (or the available memory) / 101 GB.
- **WGS species ANI:** the ANI stage of a non-MTBC sample can use up to about 12 GB and sometimes more than two
  hours. `--ani-max-concurrent` limits how many run at a time.
- **Disk:** `run` removes the trimmed FASTQ and Kraken2 read output once at the end, so during a run those of all
  samples stay (WGS at 135x: about 1.0 GB per sample during the run, 0.28 GB after cleanup). Below
  `run.min_free_disk_gb` (default 50) free at start the engine does not start (exit code 2).
- **Batch mode time:** with one thread per sample the evidence layer takes on average about 107 seconds per sample
  (median about 91 seconds; about 12 seconds of it for the read statistics) and the interpretation layer about 1
  second (release defaults, 547 samples measured on the development server). Plan large runs by concurrency and
  storage read speed (section 3.6).
- **Scripts:** a script that starts several runs in the background should wait for the run processes only and judge
  the end by `status` (`completed`, `failed`) in `run_manifest.json`.

## 8. Exit codes

| Code | Meaning |
|---|---|
| 0 | success |
| 1 | other engine error; a failed chunk of `batch-run` |
| 2 | configuration or sample sheet error: thread cap, free disk, a key that cannot be changed, a non-default `upstream.call_*` for `interpret` or the batch mode, hash mismatch of the exclusion list, hold sheet or upstream sheet; for `batch-run` also a non-empty folder that is not a `batch-run` folder, or `--resume` with `--restart` |
| 3 | input file error (missing, format, hash mismatch) |
| 4 | resource or pre-run check error (database bundles, environment lock, BWA index, missing reads for re-filtering ...); output folder whose settings or inputs differ from the earlier run, a non-empty folder that is not a GMA run folder, or `--resume` with `--restart` |
| 6 | external tool error (batch stages) |
| 7 | stage failure inside a sample (tool and schema errors included) |
| 8 | output schema error (batch stages) |
| 9 | engine state error (changed tracked files) or a function not in this build |
| 10 | Hyb and Amp: the assay pack is not installed (`run`, `interpret`, `preflight`; message `Hyb/Amp assay pack is not installed. Request it via GitHub Issues: https://github.com/IRCGP-Lab/gma/issues (template: Assay pack request).`; section 2.4). A changed pack is exit code 4 |

- When a stage of one sample fails, the other samples continue, but the batch tables of that run are not written.
  The failure is recorded in `run_manifest.json` and `logs/`. Give the same command again to continue (section 4).
- A sample that fails because an input is missing fails again in the same place. Remove it from the sheet and run in
  a new output folder.

## 9. Known limitations

**Calls**

- **Run-level contamination is not assessed with the release defaults (all three assays).** Contamination by
  another sample of the same run below the heteroresistance threshold (VAF 0.10) does not give R calls, and in Hyb
  the MTBC-trace tier makes no drug calls. Contamination by another MTBC strain at higher fractions can appear as
  heteroresistant R. Use negative controls and unique dual indexes, and review unexpected minority-variant R calls.
  Hyb has optional research keys for run-level checks (`run_qc.*`, section 6.2).
- **WGS and Amp have no MTBC + NTM mixture tiers.** The MTBC gate comes before the locus evidence, so an NTM sample
  with MTBC-classified reads above the gate minimum and an MTBC fraction of 0.10 or more is called MTBC and its
  drugs are judged. In such WGS samples the NTM-derived allele rule (section 1.2) holds back WHO group 1-2 R when
  the NTM fraction is 0.02 or more; Amp has no such rule. Hyb uses mixture tiers.
- **The NTM-derived allele rule is conservative.** In a sample with an NTM fraction of 0.02 or more every WHO group
  1-2 R variant becomes U, including true MTB resistance variants. It needs the Bracken species output
  (`<s>.S.braken`: made by `run`, read from the v1 folder by `interpret` and the batch mode); samples without it get
  no NTM fraction and the rule does not apply. Amp does not use the rule.
- **Deletion breakpoints:** junctions with IS6110 insertions are not resolved, and a deletion that runs past the 3'
  end of a gene gets no frame call. R from breakpoints needs a determined lineage and, for WGS, a passed WHO depth
  QC.
- **Deletion R needs the depth QC:** in samples below the depth QC a true deletion is reported as
  `Not assessable (low depth)`, not R.
- **Amp large deletions** are not judged (`Amplicon dropout` note only).
- **Non-default variant-calling limits** (`upstream.call_*`) give results that are not validated; they can be
  changed in `run` only.
- Resistance mechanisms outside the catalogued genes are not detected. TB-Profiler is not run; its literature
  variants are part of gma_rdb and are judged in the `whov3_tbp_lit` mode.

**Species (NTM)**

- MAV: *M. avium* and *M. timonense* are not separated; the result says `Mycobacterium avium`.
- Hyb: the *M. fortuitum* group is mostly reported at group level; FORT ITS is not assessable (the two rrn alleles
  are merged into one consensus).
- Amp is not recommended for NTM species calls and does not report *M. abscessus* subspecies.
- A species call by locus evidence only has no ANI confirmation.
- Some species have one reference genome in gma_sdb; the limitations file then says so
  (`Single reference genome in gma_sdb for <species>`).
- The panels cannot infer macrolide susceptibility of *M. abscessus* subsp. *massiliense* (erm(41) not covered).

**Spoligotype:** Research Use Only for Hyb; Amp runs no SpoTyping. Reports show the octal code only.

**Batch mode**

- A v1 sample without any Kraken2 output fails the input check, and then the run writes no batch tables. Find such
  samples with `--dry-run`, take them out of the sheet and run them with `run` from FASTQ.
- `Q30_bases_rate_raw` is `N/A`, and for WGS `Classified_rate` has a value only for samples without Bracken output
  (section 5.6).
- The report has no read view (no alignment file is kept).

**Reports:** the read view needs an alignment file (not available in batch mode, for `interpret` folders without a
v1 BAM or after `--keep-intermediates minimal`).

**Operation**

- Hyb and Amp need the assay pack, given on request (section 2.4).
- On a busy shared server the automatic threads per sample can be as low as 1 (section 7.1).
