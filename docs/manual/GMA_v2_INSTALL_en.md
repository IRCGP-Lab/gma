# GenoMycAnalyzer (GMA) v2 installation guide

| Item | Content |
|---|---|
| Version | 2.2.1 (tag `v2.2.1`; the engine files and their commit: release notes 2.2.1, "Engine identity"). Database bundles gma_rdb 2.0.0-rc5, gma_ldb 2.0.0-rc2 and gma_sdb 2.0.0-rc4 (section 4); Hyb and Amp also need the assay pack 1.0.0, given on request (section 4.2). Changes from earlier versions are in the release notes |
| Status | 2.2.1: checked against the 2.2.1 engine, its pins (`pins.toml`) and its lock tables |
| Units | GB in sizes is 10^9 bytes |
| Scope | Linux x86-64 (on Windows inside WSL2, manual section 2.6), CLI `gmawgs`, `gmahyb`, `gmaamp`. Usage: user manual (`docs/manual/GMA_v2_MANUAL_en.md`) |
| Korean version | `docs/manual/GMA_v2_INSTALL_ko.md` (same content) |

---

## 1. Requirements

| Item | Value | Note |
|---|---|---|
| Operating system | Linux x86-64; on Windows, WSL2 with Ubuntu (x86-64; manual section 2.6) | development check: Linux 6.8, glibc 2.39. macOS is not supported (the locks are for `linux-64` and `noarch` packages) |
| conda | conda or miniconda | the development environment was made with conda 25.11.0. Channels conda-forge and bioconda only (no defaults) |
| git | to get the engine source and to read the running commit | the engine uses the system git (git is not in the engine environment; development server git 2.43.0). The engine records the commit it runs from `.git` (section 3). When the running account is not the owner of the source tree, git needs a safe.directory setting (section 3) |
| CPU | 1 or more logical CPUs | GMA installs and runs on a machine with a single logical CPU. By default (`--threads auto`) the engine chooses the threads per sample at start: min(16, thread cap ÷ jobs), at least 1. The thread cap is in the `capacity` line of `preflight`: min(floor(0.7N), floor(N - 1-minute load - 0.2N)), at least 1 (N = logical CPUs the process may use; at load 0: 1 on 1-2, 5 on 8, 8 on 12, 11 on 16). A number given with `--threads` must keep `--jobs` x `--threads` at or below the cap. Or set `run.max_threads` (manual section 7.1) |
| Memory | WGS `run`: Kraken2 standard DB index about 101 GB (`hash.k2d` 100,957,821,836 bytes; memory mapping by default); ANI of a non-MTBC sample up to about 12 GB per sample | manual section 7, R1 and R3 |
| Disk (installation) | engine environment about 3.5 GB, SpoTyping environment 2.1 GB, resources about 104 GB (about 2.5 GB in the distribution package + the WGS Kraken2 standard folder of 101.5 GB obtained separately) | to re-create without network: for the engine environment keep the whole package cache folder (archives, extracted packages with their `info/repodata_record.json`, `urls.txt`); for the SpoTyping environment keep the 128 package files (0.43 GB) in a `conda/<subdir>/` layout (2.1, 2.2; checked by the clean installation test, 2026-11-27) |
| Disk (runs) | free space of at least `run.min_free_disk_gb` (default 50 GB) | WGS 135x: about 1.0 GB per sample during the run, about 0.28 GB after cleanup |

## 2. Two conda environments

| Environment | Used by | Lock (installation reference) | Packages | Python |
|---|---|---|---|---|
| engine environment (`gma_v2_dev`) | all commands | `env/gma_v2_dev.explicit.txt` (for installation, with md5), `env/gma_v2_dev.lock.tsv` (for checks, SHA-256) | 248 | 3.12.16 |
| SpoTyping environment (`gma_spo_v2`) | spoligotype stage of WGS and Hyb `run` | `env/gma_spo_v2.lock.tsv` (128 rows, SHA-256) | 128 | 2.7.18 |

- Tool versions are in `env/TOOL_VERSIONS.tsv` (same version and build as the v1 lock; a reason column for the others). The requirement specification is `env/environment.yml`.
- The engine environment also holds the development tools (pytest, ruff), used by the unit tests of the installation check (section 6).

### 2.1 Engine environment

```bash
# (a) with network: packages from the URLs of the explicit list (conda-forge and bioconda on conda.anaconda.org); no solving
conda create -p <ENV_PREFIX> --file env/gma_v2_dev.explicit.txt
# (b) without network: from a copy of the whole preserved package cache folder
CONDA_PKGS_DIRS=<copy of the package cache> conda create -p <ENV_PREFIX> --offline --file env/gma_v2_dev.explicit.txt
```

- The cache of (b) must be the whole cache folder used for the installation: the archives, the extracted package folders (each `info/repodata_record.json` holds the SHA-256) and `urls.txt`. Found by the clean installation test (2026-11-27):
  - with the archives only, `--offline` conda finds no package for the URLs of the explicit list (it would download them and stops);
  - with the archives and `urls.txt` it installs, but `conda-meta` has no SHA-256, so the lock check below differs;
  - with the whole cache folder the lock is equal byte for byte.

- Then check the environment against the lock (reads `conda-meta` only; no program of the environment is run).

```bash
python3 -B scripts/build_env_lock.py <ENV_PREFIX> /tmp/gma_v2_env.lock.tsv
cmp /tmp/gma_v2_env.lock.tsv env/gma_v2_dev.lock.tsv && echo "engine environment = lock"
```

### 2.2 SpoTyping environment

- Python 2.7, so it is kept apart from the engine environment. Same 128 packages as v1 `GMA_spo` (SpoTyping 2.1, blast 2.17.0).
- How it is made (as in the development installation and the installation script): check the 128 package files of the lock `file` column by SHA-256, then install them without network and without dependency solving.

- **Put the package files in a `<folder>/conda/<subdir>/` layout** (`subdir` is column 5 of the lock: 100 `linux-64`, 28 `noarch`). conda records the name of the folder before the subdir (here `conda`) as the channel, and the lock's `channel` column is that value. Installed from a flat folder the channel becomes `<unknown>`, the lock SHA-256 differs, and the engine does not start `run` (exit code 4). Checked by the clean installation test (2026-11-27).

```bash
cd <folder>    # package files under conda/linux-64/ and conda/noarch/
awk -F'\t' 'NR>1{print $6"  conda/"$5"/"$7}' <repo>/env/gma_spo_v2.lock.tsv | sha256sum -c --quiet
CONDA_OFFLINE=true CONDA_PKGS_DIRS=<empty cache> \
  conda create --yes --offline --copy --no-deps -p <SPO_PREFIX> \
  $(awk -F'\t' -v d="$PWD" 'NR>1{print d"/conda/"$5"/"$7}' <repo>/env/gma_spo_v2.lock.tsv)
python3 -B <repo>/scripts/build_env_lock.py <SPO_PREFIX> /tmp/spo.lock.tsv && sha256sum /tmp/spo.lock.tsv   # c9508e66…
```

- **Location.** The engine looks for the environment at the setting `run.spotyping_prefix` (config file or `--set run.spotyping_prefix=<SPO_PREFIX>`), else at the environment variable `GMA_V2_SPOTYPING_PREFIX`, else in the folder `gma_spo_v2` next to the engine environment (`<engine prefix>/../gma_spo_v2`; the laboratory installation is there). Easiest: create it with `-p <engine prefix>/../gma_spo_v2`; otherwise `export GMA_V2_SPOTYPING_PREFIX=<SPO_PREFIX>`. Wherever it is, the SHA-256 of the lock table made from its `conda-meta` must equal `lock_sha256`, so the location does not change results; otherwise `run` does not start (exit code 4, the message names the setting and the variable). Check with `gmawgs preflight --for run` (line `environment:spotyping`: location and source).

## 3. Engine installation

- **Installation script.** `scripts/install_gma.sh` (Linux x86-64, also inside WSL2) does sections 2 and 3 in one run from the offline bundle and then runs the pre-run check (section 5) and the self-check `scripts/gma_selfcheck.py` (synthetic reads, no sample data). Its source tree has no `.git` and it installs the packages without `-e`, so that installation is identified by `engine_fingerprint`. Options, steps and records: manual section 2.6. The rest of this section is the installation by hand from a git checkout.

```bash
git clone <gma-v2 repository> <SRC> && cd <SRC> && git checkout <release commit or tag>
export PATH=<ENV_PREFIX>/bin:$PATH
PIP_NO_INDEX=1 python -m pip install --no-deps --no-build-isolation \
  -e packages/gma_core -e packages/gmawgs -e packages/gmahyb -e packages/gmaamp
gmawgs --version; gmahyb --version; gmaamp --version
```

- Install with `-e` (editable). The engine reads the commit from `.git` above the packages and records it in `run_manifest.json` (`engine.git_commit`) and in the provenance table. Without `-e` the commit is empty (`null`) and the installation is identified by `engine_fingerprint` (hash of the engine code) only (manual section 2.3).
- If the installed source tree is changed, the engine sees tracked-file changes and does not start (exit code 9). Keep the source tree read-only.
- **Limitation:** installation and runs by an account other than the owner of the source tree were not tested (the clean installation test ran under the owner account only; PI decision 2026-11-27). What follows is guidance for such accounts.
- **Running account other than the owner of the source tree (shared installation).** One installation by an administrator account used by several accounts (shared installations on Kappa and Iota, the account of the TB-GPDB researcher). Since git 2.35.2, git refuses `git rev-parse` and `git status` for an account that does not own the tree (safe.directory check). The engine then cannot read the commit, records `git_commit` as `null`, and the tracked-file check (exit code 9) is silently off. The engine does not report this, so prevent it at installation.

```bash
# once per running account
git config --global --add safe.directory <SRC>
# or once by the administrator (all accounts)
sudo git config --system --add safe.directory <SRC>
# check: as the running account this must print the release commit
git -C <SRC> rev-parse HEAD
```

## 4. Resources (DB bundles)

- Put the folders below in one resource root. The engine finds the root with `--resources <root>` or `GMA_V2_RESOURCES`. Every file is pinned by a SHA-256 in `pins.toml` and checked by the engine before a run. DB bundles are pinned by the SHA-256 of their list file: `MANIFEST.sha256` for gma_rdb and gma_ldb, `MANIFEST.tsv` for gma_sdb. Do not change bundle contents; keep them read-only.

| Folder | Version | Size | Source (development installation) |
|---|---|---|---|
| `gma_rdb_2.0.0-rc5/` | 2.0.0-rc5, SHA-256 of `MANIFEST.sha256` `cd21bed3…`, 65 entries | 18 MB | GMA database repository, `v2db/release/` (`git archive`, commit `45249feb`) |
| `gma_ldb_2.0.0-rc2/` | 2.0.0-rc2, SHA-256 of `MANIFEST.sha256` `b443df9b…`, 12 entries | 0.09 MB | same; built in commit `55b563e` (the `source_commit` `b0c64965` in `pins.toml` is a later documentation commit with the same bundle tree) |
| `gma_sdb_2.0.0-rc4/` | 2.0.0-rc4, SHA-256 of `MANIFEST.tsv` `f2d9f8cf…`, 314 entries (git 42, outside git 272) | 2.5 GB | same (commit `3c4d0062`) and the part outside git (266 reference genomes, 6 Kraken2 files) |
| `reference/NC_000962.3/` | reference sequence and BWA index (v1 index files) | 12 MB | data files of the v1 share folders |
| `kraken2/K2_DB_standard_251015/` | Kraken2 standard DB (17 files, `hash.k2d` 101.0 GB) | 101.5 GB | copy of the same DB as v1; not in the distribution package (4.1) |
| `kraken2/species_v1/` | Kraken2 DB of Hyb and Amp (16 files) | 0.9 MB | copy of the same DB as v1; in the distribution package |
| `taxonomy/<db>/` | MTBC taxid lists | 4 MB | made from `taxo.k2d` with `scripts/build_mtbc_taxids.py` |
| `gma_assay_pack_1.0.0/` | assay pack 1.0.0 (Hyb and Amp only): design BEDs, spike-in reference, index and BEDs, Amp v1 BED; SHA-256 of `MANIFEST.sha256` `eda6598d…`, 16 entries | 0.1 MB (pack file 0.03 MB) | not in the distribution package; given on request (4.2) |

- To check a DB bundle by hand (the same content as the engine check):

```bash
# gma_rdb, gma_ldb: MANIFEST.sha256 (SHA-256 per file)
cd <resource root>/gma_rdb_2.0.0-rc5 && sha256sum -c --quiet MANIFEST.sha256
cd <resource root>/gma_ldb_2.0.0-rc2 && sha256sum -c --quiet MANIFEST.sha256
# gma_sdb: no MANIFEST.sha256; MANIFEST.tsv (columns path, size, sha256, location) and its hash MANIFEST.tsv.sha256
cd <resource root>/gma_sdb_2.0.0-rc4 && sha256sum -c MANIFEST.tsv.sha256 \
  && awk -F'\t' 'NR>1{print $3"  "$1}' MANIFEST.tsv | sha256sum -c --quiet
```

- The part of gma_sdb outside git (`location` = `external`) is not in the git of the database repository. Put it in the same folder as the git part (`git archive`) and check with the commands above.
- **No folder symlinks inside the gma_sdb folder.** Keep `genomes/` and `kraken2/` as real folders. The engine's gma_sdb MANIFEST check refuses a folder symlink as an entry not in the MANIFEST (`run` exit code 4; preflight does not check gma_sdb, so it passes). Checked by the clean installation test (2026-11-27). A symlink of a whole Kraken2 database folder (`kraken2/<db>/`) works.

### 4.1 WGS Kraken2 standard database (not in the distribution package, PI decision C revised 2026-11-27)

- The only resource not in the distribution package is the Kraken2 standard database for WGS: the Kraken2 standard index of 2025-10-15 (`K2_DB_standard_251015`, 17 files, 101.5 GB). The Hyb and Amp database `species_v1` and the other resources (gma_rdb, gma_ldb, gma_sdb, H37Rv, SnpEff database) are in the package. Sources and licences of each resource are in the package's data licence file.
- In-house servers (Kappa, Iota): use the database of the existing operational path (its 17 files were checked equal to the v2 pinned hashes). Put a read-only copy or a symlink at `kraken2/K2_DB_standard_251015/` of the resource root.
- Other servers: move the in-house copy or download the public release (Kraken2 standard index of 2025-10-15). Whether the public release is byte-identical to the pinned database has not been checked yet (distribution plan section 3.2).
- Check the folder before installing the engine (same rule as the engine: exactly the pinned file list, each file with the pinned size and SHA-256).

```bash
python3 -B scripts/check_kraken2_db.py <resource root>/kraken2/K2_DB_standard_251015   # hashes every file (minutes)
python3 -B scripts/check_kraken2_db.py <resource root>/kraken2/species_v1                # after unpacking the package (optional)
```

- Exit 0 = equal, 1 = differs (a table per file on standard output). `--size-only` checks names and sizes only. Runs without the engine environment on Python 3.11 or later.

### 4.2 Assay pack (Hyb and Amp)

- The Hyb and Amp panel files (Hyb capture targets, Amp primer and insert BEDs, spike-in reference with its BWA index and BEDs, GMA 1.x Amp QC BED) are not part of the public release. They are given on request as the assay pack. WGS does not need it.
- **Request:** GitHub Issues, https://github.com/IRCGP-Lab/gma/issues (template: Assay pack request). Do not write e-mail addresses, phone numbers or patient information in the issue. The pack is given by an invitation of your GitHub account to a private repository, never through an issue. Terms (in the pack, `TERMS.txt`): research use only, no redistribution, cite GMA.
- **Install:** extract the pack file into the resource root. This makes `<resource root>/gma_assay_pack_1.0.0/`. Do not change, add or remove files in it.

```bash
sha256sum gma_assay_pack_1.0.0.tar.gz          # compare with the SHA-256 given with the pack
tar -xzf gma_assay_pack_1.0.0.tar.gz -C "$GMA_V2_RESOURCES"
cd "$GMA_V2_RESOURCES"/gma_assay_pack_1.0.0 && sha256sum -c --quiet MANIFEST.sha256
gmahyb preflight --for run                     # line resource:assay_pack: 1.0.0 (folder)
```

- The engine accepts the pack only when the SHA-256 of its `MANIFEST.sha256` is the one pinned in the engine (`pins.toml` `[assay_pack]`) and every listed file matches. `gmahyb` and `gmaamp` `run` and `interpret` check it before anything else: missing, exit code 10 with the request message; changed, exit code 4.
- **GMA 1.x Hyb and Amp conda packages.** The GMA 1.x conda packages `gmahyb` and `gmaamp` have been removed from the conda channel; if you need them, request them via GitHub Issues. If you already have them installed, do not install GMA 2 into the same conda environment: the commands have the same names.

## 5. Pre-run check

```bash
export GMA_V2_RESOURCES=<resource root>
gmawgs preflight --for run --full-hash --samplesheet <sheet> --outdir <empty output folder>
gmahyb preflight --for run --samplesheet <sheet> --outdir <empty output folder>
gmaamp preflight --for run --samplesheet <sheet> --outdir <empty output folder>
```

- Checks tool versions (PATH), resource hashes, the sheet and the output folder. `--full-hash` hashes every file of the Kraken2 DB (`hash.k2d` included; minutes). For Hyb and Amp the line `resource:assay_pack` shows the assay pack (4.2); without it `preflight` stops with exit code 10 and the request message.
- What preflight does not check (the BWA index, spike-in files and gma_sdb; the SpoTyping environment is checked by `--for run`) is listed in manual section 2.5. `run` checks them when it starts and stops with exit code 4 when they differ.

## 6. Installation check

1. **Unit tests:** `scripts/run_tests.sh tests/unit` (ruff and pytest of the engine environment; set `GMA_V2_ENV`, `GMA_V2_RESOURCES`, `GMA_V2_TEST_TMP` to the installation). Reference counts are in section 4 of the distribution plan.
2. **Function check:** run the same samples as a reference installation and compare the call tables. The procedure and the proposed pass criteria are in section 4 of the distribution plan (clean installation test).

## 7. Common problems

| Symptom | Cause and action |
|---|---|
| exit code 4, "environment spotyping …" | the SpoTyping environment is missing where it was looked for (setting `run.spotyping_prefix`, else `GMA_V2_SPOTYPING_PREFIX`, else `gma_spo_v2` next to the engine environment) or differs from the lock (section 2.2) |
| exit code 4, bundle MANIFEST mismatch | a bundle version or file in the resource root differs; extract the bundle again and run the check commands of section 4 (`MANIFEST.sha256` for gma_rdb and gma_ldb, `MANIFEST.tsv` for gma_sdb) |
| exit code 10, "Hyb/Amp assay pack is not installed. …" | `gmahyb` or `gmaamp` without the assay pack in the resource root (`--resources` or `GMA_V2_RESOURCES`). Request it via GitHub Issues and extract it into the resource root (section 4.2). WGS does not need it |
| exit code 4, assay pack MANIFEST mismatch | a file of `gma_assay_pack_1.0.0/` was changed, added or removed, or the pack is of another version; extract the pack file again (section 4.2) |
| exit code 2, thread cap | `--jobs` x `--threads` (a number given by the user) exceeds the cap; leave `--threads` at `auto`, lower it, or set `run.max_threads` (CPU row of section 1, manual section 7) |
| exit code 9, "engine work tree … differs from commit" | tracked files of the installed source tree differ from the release commit. Look with `git -C <SRC> status` and return the source tree to the release commit (section 3). Exit code 9 is shared by this error (`EngineStateError`) and "not implemented in this build" (`NotImplementedInBuild`) (`errors.py`); the 2.2.1 engine raises `NotImplementedInBuild` nowhere. Tell them apart by the message |
| `git_commit` is `null` | installed without `-e` (section 3), or the running account is not the owner of the source tree and git refused (safe.directory, section 3); then the exit code 9 check is off as well |
| bcftools starts many threads | the engine passes `OMP_NUM_THREADS` and the Java processor count (threads per sample) to external tools; when running bcftools outside the engine, set `OMP_NUM_THREADS` |
| `bcftools norm` and similar tools refuse a v2.0.0 final or recall VCF (exit 255, INFO / FORMAT not defined) | v2.0.0 limitation L18: the header is only `##fileformat`, `##contig`, `##source`, `#CHROM` (records and calls not affected). **2.0.1 outputs have the definitions; not applicable.** Workaround for 2.0.0 outputs: `python -B <SRC>/scripts/restore_vcf_header_definitions.py --run-folder <run folder> --outdir <new folder>` writes copies with the missing definitions from `scripts/vcf_header_definitions_v2_0.txt` (records byte-identical; works on runs whose intermediate files were removed). Manual section 5.5 |
