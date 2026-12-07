#!/usr/bin/env bash
# GMA v2 installer. Linux x86_64, including WSL2 Ubuntu; any number of CPUs (one CPU works, slowly).
# Creates the locked conda environment, installs the four Python packages without an index, writes gma_env.sh,
# runs preflight and the known-answer self-check (synthetic reads; no sample data).
set -u
usage() {
  cat <<'EOF'
usage: install_gma.sh --prefix DIR --src DIR --resources DIR [options]
  --prefix DIR      install folder (new or empty): DIR/envs/gma, DIR/gma_env.sh, DIR/selfcheck/, DIR/install_log/
  --src DIR         GMA source tree (release snapshot) with env/gma_v2_dev.explicit.txt and packages/
  --resources DIR   GMA resource root (DB bundles gma_rdb, gma_ldb, gma_sdb, species_v1 Kraken2, reference, upstream;
                    the WGS Kraken2 standard DB is downloaded by the user and checked with scripts/check_kraken2_db.py).
                    Hyb and Amp also need the assay pack (gma_assay_pack_<version>/ in this folder), which is not
                    in the public release: request it via GitHub Issues, https://github.com/IRCGP-Lab/gma/issues
                    (template: Assay pack request). Without the pack Hyb and Amp are not checked and the
                    self-check writes "Hyb/Amp assay pack not installed"; it can be added later.
  --conda PATH      conda executable (default: conda on PATH; Miniforge recommended)
  --pkgs DIR        offline package cache (a copy of a full pkgs folder: archives, extracted folders, urls.txt).
                    Without it the lock URLs are downloaded from conda-forge / bioconda.
  --spo-pkgs DIR    folder holding the SpoTyping package files as conda/<subdir>/<file> (env/gma_spo_v2.lock.tsv);
                    the environment is made at DIR/envs/gma_spo_v2, where the engine looks by default. Without it
                    no SpoTyping environment is made (Hyb and WGS runs need it).
  --assays LIST     panel assays for preflight and self-check (default Hyb,Amp with --spo-pkgs, else Amp)
  --wgs             also check WGS (needs the WGS Kraken2 standard DB in the resource root)
  --threads N|auto  threads for preflight and self-check, one sample at a time (jobs 1 x N).
                    auto (default): the engine's thread cap at install time,
                      min(floor(0.7 x CPUs), floor(CPUs - 1-minute load - 0.2 x CPUs)), at least 1, at most 16
                    (CPUs = logical CPUs available to this process, as nproc). A number above the CPUs is lowered
                    to the CPUs. The engine commands always get --set run.max_threads=N, so a load change during
                    the install does not stop them. N is shown and written to install_log/STEPS.tsv.
  --selfcheck FILE  self-check script (default SRC/scripts/gma_selfcheck.py)
  --pin-threads     no effect (run.max_threads is always set); accepted so that older commands still work
Exit codes: 0 all steps passed; 1 a step failed (see DIR/install_log/); 2 usage or system check.
EOF
}
PREFIX="" SRC="" RES="" CONDA="${CONDA_EXE:-conda}" PKGS="" THREADS=auto WGS=0 SELFCHECK="" ASSAYS="" SPO=""
while [ $# -gt 0 ]; do
  case "$1" in
    --prefix) PREFIX=${2-}; shift 2 || break;;
    --src) SRC=${2-}; shift 2 || break;;
    --resources) RES=${2-}; shift 2 || break;;
    --conda) CONDA=${2-}; shift 2 || break;;
    --pkgs) PKGS=${2-}; shift 2 || break;;
    --threads) THREADS=${2-}; shift 2 || break;;
    --wgs) WGS=1; shift;;
    --selfcheck) SELFCHECK=${2-}; shift 2 || break;;
    --assays) ASSAYS=${2-}; shift 2 || break;;
    --spo-pkgs) SPO=${2-}; shift 2 || break;;
    --pin-threads) shift;;
    -h|--help) usage; exit 0;;
    *) echo "unknown option $1"; usage; exit 2;;
  esac
done
[ -n "$PREFIX" ] && [ -n "$SRC" ] && [ -n "$RES" ] || { usage; exit 2; }
# threads: the engine's thread cap formula on this process's CPUs (nproc, without the OpenMP variables that change
# its answer) and the 1-minute load
NPROC=$(env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT nproc 2> /dev/null) || NPROC=1
case "$NPROC" in ''|*[!0-9]*|0) NPROC=1;; esac
LOAD1=$(cut -d' ' -f1 /proc/loadavg 2> /dev/null) || LOAD1=0
case "$LOAD1" in ''|*[!0-9.]*) LOAD1=0;; esac
CAP=$(awk -v c="$NPROC" -v l="$LOAD1" 'function fl(x) { return (x >= 0 || x == int(x)) ? int(x) : int(x) - 1 }
  BEGIN { a = fl(0.7 * c); b = fl(c - l - 0.2 * c); m = (a < b) ? a : b; if (m < 1) m = 1; print m }')
if [ "$THREADS" = auto ]; then
  N=$(( CAP < 16 ? CAP : 16 ))
  THREADS_NOTE="auto: $NPROC logical CPUs, load $LOAD1, engine thread cap $CAP, at most 16"
else
  case "$THREADS" in ''|*[!0-9]*|0) echo "--threads needs a positive whole number or auto"; exit 2;; esac
  THREADS=$((10#$THREADS))
  if [ "$THREADS" -gt "$NPROC" ]; then
    N=$NPROC
    THREADS_NOTE="--threads $THREADS lowered to the $NPROC logical CPUs"
    echo "NOTE: --threads $THREADS is more than the $NPROC logical CPUs; using $N"
  else
    N=$THREADS
    THREADS_NOTE="--threads $THREADS given ($NPROC logical CPUs)"
  fi
fi
echo "threads $N ($THREADS_NOTE); preflight and self-check run jobs 1 x $N with --set run.max_threads=$N"
[ -n "$SELFCHECK" ] || SELFCHECK=$SRC/scripts/gma_selfcheck.py
if [ -z "$ASSAYS" ]; then if [ -n "$SPO" ]; then ASSAYS="Hyb,Amp"; else ASSAYS="Amp"; fi; fi
if [ -n "$SPO" ]; then
  [ -f "$SRC/env/gma_spo_v2.lock.tsv" ] || { echo "no env/gma_spo_v2.lock.tsv in $SRC"; exit 2; }
  [ -d "$SPO/conda" ] || { echo "no conda/<subdir>/ folder in $SPO"; exit 2; }
fi
[ "$(uname -s)-$(uname -m)" = "Linux-x86_64" ] || { echo "Linux x86_64 only (WSL2 Ubuntu is Linux)"; exit 2; }
command -v "$CONDA" > /dev/null || [ -x "$CONDA" ] || { echo "conda not found: install Miniforge first"; exit 2; }
[ -f "$SRC/env/gma_v2_dev.explicit.txt" ] || { echo "no env/gma_v2_dev.explicit.txt in $SRC"; exit 2; }
[ -d "$RES" ] || { echo "no resource root $RES"; exit 2; }
PACK=$(ls -d "$RES"/gma_assay_pack_*/ 2> /dev/null | grep -E '/gma_assay_pack_[0-9]+\.[0-9]+\.[0-9]+/$' | sort -V | tail -n 1)
if [ -n "$PACK" ]; then
  echo "assay pack: $PACK"
else
  echo "NOTE: Hyb/Amp assay pack not installed (no gma_assay_pack_* in $RES): Hyb and Amp are not checked."
  echo "      Request it via GitHub Issues: https://github.com/IRCGP-Lab/gma/issues (template: Assay pack request)."
fi
if [ -d "$PREFIX/envs/gma" ]; then echo "$PREFIX/envs/gma exists: choose a new prefix"; exit 2; fi
mkdir -p "$PREFIX/install_log"
LOG=$PREFIX/install_log
printf 'step\texit\tseconds\tthreads\n' > "$LOG/STEPS.tsv"
step() {
  local name=$1; shift
  local s; s=$(date +%s)
  echo "== $name"
  "$@" > "$LOG/$name.log" 2>&1
  local rc=$?
  printf '%s\t%s\t%s\t%s\n' "$name" "$rc" "$(( $(date +%s) - s ))" "$N" >> "$LOG/STEPS.tsv"
  [ $rc -eq 0 ] || { echo "FAILED: $name (exit $rc), see $LOG/$name.log"; tail -n 20 "$LOG/$name.log"; exit 1; }
}
sys_check() {
  echo "cpus $NPROC (nproc); load $LOAD1; threads $N ($THREADS_NOTE)"; free -g | sed -n 2p
  df -h "$PREFIX" | tail -n 1
  case "$(realpath "$PREFIX")" in /mnt/[a-z]/*) echo "WARNING: prefix on a Windows drive (/mnt/...); use the Linux file system (ext4) for speed and permissions";; esac
}
make_env() {
  if [ -n "$PKGS" ]; then
    CONDA_PKGS_DIRS=$PKGS "$CONDA" create --offline -y -p "$PREFIX/envs/gma" --file "$SRC/env/gma_v2_dev.explicit.txt"
  else
    "$CONDA" create -y -p "$PREFIX/envs/gma" --file "$SRC/env/gma_v2_dev.explicit.txt"
  fi
}
check_lock() {
  grep '^http' "$SRC/env/gma_v2_dev.explicit.txt" | sed 's/#.*//' | sort > "$LOG/want_urls.txt"
  "$CONDA" list --explicit -p "$PREFIX/envs/gma" | grep '^http' | sed 's/#.*//' | sort > "$LOG/got_urls.txt"
  cmp "$LOG/want_urls.txt" "$LOG/got_urls.txt" && echo "explicit lock: same $(wc -l < "$LOG/got_urls.txt") packages"
}
make_spo_env() {
  # SHA-256 of the package files first, then offline, no dependency solving, from the conda/<subdir>/ layout (the
  # channel recorded in conda-meta is the folder name 'conda', which the pinned lock table expects)
  (cd "$SPO" && awk -F'\t' 'NR>1{print $6"  conda/"$5"/"$7}' "$SRC/env/gma_spo_v2.lock.tsv" | sha256sum -c --quiet) \
    || return 1
  echo "SpoTyping package files: SHA-256 equal to the lock ($(($(wc -l < "$SRC/env/gma_spo_v2.lock.tsv") - 1)))"
  mkdir -p "$PREFIX/install_log/pkgs_spo"
  CONDA_OFFLINE=true CONDA_PKGS_DIRS=$PREFIX/install_log/pkgs_spo "$CONDA" create --yes --offline --copy --no-deps \
    -p "$PREFIX/envs/gma_spo_v2" $(awk -F'\t' -v d="$(cd "$SPO" && pwd)" 'NR>1{print d"/conda/"$5"/"$7}' \
    "$SRC/env/gma_spo_v2.lock.tsv")
}
check_spo_lock() {
  local want; want=$(sed -n '/^\[environments.spotyping\]/,/^\[/p' "$SRC/packages/gma_core/src/gma_core/resources/pins.toml" \
    | sed -n 's/^lock_sha256 = "\(.*\)"/\1/p')
  PYTHONDONTWRITEBYTECODE=1 "$PREFIX/envs/gma/bin/python" -B "$SRC/scripts/build_env_lock.py" \
    "$PREFIX/envs/gma_spo_v2" "$LOG/gma_spo_v2.lock.tsv" || return 1
  local got; got=$(sha256sum "$LOG/gma_spo_v2.lock.tsv" | cut -d' ' -f1)
  echo "SpoTyping lock: pinned $want, made $got"
  [ "$want" = "$got" ]
}
install_pkgs() {
  PIP_NO_INDEX=1 PYTHONDONTWRITEBYTECODE=1 "$PREFIX/envs/gma/bin/python" -m pip install --no-deps --no-build-isolation \
    "$SRC/packages/gma_core" "$SRC/packages/gmawgs" "$SRC/packages/gmahyb" "$SRC/packages/gmaamp"
  for w in gmawgs gmahyb gmaamp; do "$PREFIX/envs/gma/bin/$w" --version || return 1; done
}
write_env() {
  cat > "$PREFIX/gma_env.sh" <<EOF
# source this file before using GMA: . $PREFIX/gma_env.sh
export PATH="$PREFIX/envs/gma/bin:\$PATH"
export GMA_V2_RESOURCES="$RES"
export PYTHONDONTWRITEBYTECODE=1
EOF
  cat "$PREFIX/gma_env.sh"
}
preflight() {
  . "$PREFIX/gma_env.sh"
  local tj=(--threads "$N" --jobs 1 --set "run.max_threads=$N") ran=0
  if [ -n "$PACK" ]; then
    case ",$ASSAYS," in *,Hyb,*) gmahyb preflight --for run "${tj[@]}" || return 1; ran=1;; esac
    case ",$ASSAYS," in *,Amp,*) gmaamp preflight --for run "${tj[@]}" || return 1; ran=1;; esac
  else
    echo "Hyb/Amp assay pack not installed: Hyb and Amp preflight not run"
  fi
  if [ $WGS -eq 1 ]; then gmawgs preflight --for run "${tj[@]}" || return 1; ran=1; fi
  # nothing else checked: the WGS tools and DB bundles (interpret; no Kraken2 standard DB needed)
  if [ $ran -eq 0 ]; then gmawgs preflight --for interpret "${tj[@]}" || return 1; fi
}
selfcheck() {
  . "$PREFIX/gma_env.sh"
  local extra=""; [ $WGS -eq 1 ] && extra="--wgs"
  OMP_NUM_THREADS=$N python -B "$SELFCHECK" --resources "$RES" --out "$PREFIX/selfcheck" \
      --threads "$N" --max-threads "$N" --assays "$ASSAYS" --bin "$PREFIX/envs/gma/bin" $extra
  cat "$PREFIX/selfcheck/SELFCHECK.tsv"
}
step S0_system sys_check
step S1_env make_env
step S2_lock check_lock
step S3_install install_pkgs
if [ -n "$SPO" ]; then
  step S3b_spo_env make_spo_env
  step S3c_spo_lock check_spo_lock
fi
step S4_env_file write_env
step S5_preflight preflight
step S6_selfcheck selfcheck
echo "GMA installed (threads $N). Use: . $PREFIX/gma_env.sh"
[ -n "$PACK" ] || echo "Hyb/Amp assay pack not installed: to add Hyb and Amp, extract the pack into $RES (request it via GitHub Issues, template: Assay pack request)"
cat "$LOG/STEPS.tsv"
