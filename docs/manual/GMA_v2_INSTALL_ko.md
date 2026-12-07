# GenoMycAnalyzer(GMA) v2 설치 안내서

| 항목 | 내용 |
|---|---|
| 판본 | 2.2.1(tag `v2.2.1`; 엔진 파일과 그 commit은 release notes 2.2.1 "Engine identity"). DB 묶음은 gma_rdb 2.0.0-rc5, gma_ldb 2.0.0-rc2, gma_sdb 2.0.0-rc4다(4절). Hyb·Amp는 요청 시 제공하는 assay pack 1.0.0도 필요하다(4.2절). 이전 판과의 차이는 release notes에 있다 |
| 상태 | 2.2.1: 2.2.1 엔진, 그 고정값(`pins.toml`)과 잠금 표에 맞춰 확인함 |
| 단위 | 크기의 GB는 10^9 바이트다 |
| 범위 | Linux x86-64(Windows에서는 WSL2 안, 매뉴얼 2.6절), CLI `gmawgs`·`gmahyb`·`gmaamp`. 사용법은 사용자 매뉴얼(`docs/manual/GMA_v2_MANUAL_ko.md`) |
| 영문판 | `docs/manual/GMA_v2_INSTALL_en.md`(내용 같음) |

---

## 1. 요구 사항

| 항목 | 값 | 비고 |
|---|---|---|
| 운영체제 | Linux x86-64. Windows에서는 WSL2의 Ubuntu(x86-64; 매뉴얼 2.6절) | 개발 확인: Linux 6.8, glibc 2.39. macOS는 지원하지 않는다(잠금 표가 `linux-64`·`noarch` 패키지) |
| conda | conda 또는 miniconda | 개발 환경은 conda 25.11.0으로 만듦. 채널은 conda-forge와 bioconda만 쓴다(defaults 안 씀) |
| git | 엔진 소스 받기, 실행 commit 읽기 | 엔진은 시스템 git을 쓴다(엔진 환경에 git이 없음; 개발 서버 git 2.43.0). 엔진은 실행 commit을 `.git`에서 읽어 기록한다(3절). 실행 계정이 소스 트리 소유자와 다르면 git의 safe.directory 설정이 필요하다(3절) |
| CPU | 논리 CPU 1개 이상 | CPU 1개 기계에서도 설치와 분석이 된다. 기본값(`--threads auto`)이면 엔진이 시작할 때 검체당 thread를 min(16, thread 상한 ÷ jobs), 최소 1로 고른다. thread 상한은 `preflight`의 `capacity` 줄에 나온다: min(⌊0.7N⌋, ⌊N − 1분 부하 − 0.2N⌋), 최소 1(N = 프로세스가 쓸 수 있는 논리 CPU. 부하 0에서 1–2개 1, 8개 5, 12개 8, 16개 11). `--threads`에 숫자를 주면 `--jobs` × `--threads`가 상한 이하여야 한다. `run.max_threads`를 주어도 된다(매뉴얼 7.1절) |
| 메모리 | WGS `run`: Kraken2 standard DB index 약 101 GB(`hash.k2d` 100,957,821,836 바이트; memory mapping 기본), 비결핵 검체 ANI 검체당 최대 약 12 GB | 매뉴얼 7절 R1·R3 |
| 디스크(설치) | 엔진 환경 약 3.5 GB, SpoTyping 환경 2.1 GB, 자원 약 104 GB(배포 꾸러미의 자원 약 2.5 GB + 따로 받는 WGS Kraken2 standard 폴더 101.5 GB) | 네트워크 없이 다시 만들려면: 엔진 환경은 보존한 패키지 cache 폴더 전체(압축 파일, 풀린 패키지와 그 안의 `info/repodata_record.json`, `urls.txt`), SpoTyping 환경은 패키지 파일 128개(0.43 GB)를 `conda/<subdir>/` 배치로 둔다(2.1, 2.2; 깨끗한 설치 시험에서 확인, 2026-11-27) |
| 디스크(실행) | `run.min_free_disk_gb` 기본 50 GB 이상 여유 | WGS 135×에서 검체당 실행 중 약 1.0 GB, 정리 뒤 약 0.28 GB |

## 2. conda 환경 두 개

| 환경 | 쓰는 곳 | 잠금(설치 기준) | 패키지 | Python |
|---|---|---|---|---|
| 엔진 환경(`gma_v2_dev`) | 모든 명령 | `env/gma_v2_dev.explicit.txt`(설치용, md5 포함), `env/gma_v2_dev.lock.tsv`(대조용, SHA-256) | 248 | 3.12.16 |
| SpoTyping 환경(`gma_spo_v2`) | WGS·Hyb `run`의 spoligotype 단계 | `env/gma_spo_v2.lock.tsv`(128행, SHA-256) | 128 | 2.7.18 |

- 도구 판본은 `env/TOOL_VERSIONS.tsv`(v1 잠금과 같은 판본·build, 다른 것은 이유 열)에 있다. 요구 사항 원문은 `env/environment.yml`이다.
- 엔진 환경에는 개발 도구(pytest, ruff)도 들어 있다. 설치 시험(6절)의 단위 시험에 쓴다.

### 2.1 엔진 환경

```bash
# (가) 네트워크로 받기: explicit 목록의 URL(conda.anaconda.org의 conda-forge·bioconda)에서 받는다. 의존성 풀이 없음
conda create -p <ENV_PREFIX> --file env/gma_v2_dev.explicit.txt
# (나) 네트워크 없이: 보존한 패키지 cache 폴더 전체의 사본으로
CONDA_PKGS_DIRS=<패키지 cache 사본> conda create -p <ENV_PREFIX> --offline --file env/gma_v2_dev.explicit.txt
```

- (나)의 cache는 설치에 쓴 cache 폴더 전체여야 한다: 압축 파일, 풀린 패키지 폴더(각 `info/repodata_record.json`에 SHA-256이 있음), `urls.txt`. 깨끗한 설치 시험(2026-11-27)에서 확인한 것:
  - 압축 파일만 있으면 `--offline` conda가 explicit 목록의 URL에 맞는 패키지를 찾지 못한다(네트워크로 받으려다 멈춤).
  - 압축 파일 + `urls.txt`면 설치는 되지만, `conda-meta`에 SHA-256이 남지 않아 아래 잠금 대조가 다르다.
  - cache 폴더 전체면 잠금과 byte 단위로 같다.

- 만든 뒤 잠금과 같은지 확인한다(프로그램을 실행하지 않고 `conda-meta`만 읽는다).

```bash
python3 -B scripts/build_env_lock.py <ENV_PREFIX> /tmp/gma_v2_env.lock.tsv
cmp /tmp/gma_v2_env.lock.tsv env/gma_v2_dev.lock.tsv && echo "engine environment = lock"
```

### 2.2 SpoTyping 환경

- Python 2.7이라 엔진 환경과 따로 둔다. v1 `GMA_spo`와 같은 128개 패키지(SpoTyping 2.1, blast 2.17.0)다.
- 만드는 법(개발 설치와 설치 스크립트가 같음): 잠금 파일 `file` 열의 패키지 파일 128개를 SHA-256으로 확인한 뒤, 네트워크 없이 의존성 풀이 없이 설치한다.
- **패키지 파일은 `<폴더>/conda/<subdir>/` 배치로 둔다**(`subdir`은 잠금 파일 5열: `linux-64` 100개, `noarch` 28개). conda는 파일이 있던 폴더 이름(subdir 바로 앞, 여기서는 `conda`)을 channel로 기록하고, 잠금 표의 `channel` 열이 그 값이다. 평평한 폴더에서 설치하면 `channel`이 `<unknown>`이 되어 잠금 SHA-256이 달라지고, 엔진이 `run`을 시작하지 않는다(종료 코드 4). 깨끗한 설치 시험(2026-11-27)에서 확인했다.

```bash
cd <폴더>    # 그 아래 conda/linux-64/, conda/noarch/ 에 패키지 파일
awk -F'\t' 'NR>1{print $6"  conda/"$5"/"$7}' <repo>/env/gma_spo_v2.lock.tsv | sha256sum -c --quiet
CONDA_OFFLINE=true CONDA_PKGS_DIRS=<빈 cache> \
  conda create --yes --offline --copy --no-deps -p <SPO_PREFIX> \
  $(awk -F'\t' -v d="$PWD" 'NR>1{print d"/conda/"$5"/"$7}' <repo>/env/gma_spo_v2.lock.tsv)
python3 -B <repo>/scripts/build_env_lock.py <SPO_PREFIX> /tmp/spo.lock.tsv && sha256sum /tmp/spo.lock.tsv   # c9508e66…
```

- **위치.** 엔진은 다음 순서로 환경을 찾는다.
  1. 설정 `run.spotyping_prefix`(설정 파일이나 `--set run.spotyping_prefix=<SPO_PREFIX>`)
  2. 환경 변수 `GMA_V2_SPOTYPING_PREFIX`
  3. 엔진 환경 옆의 `gma_spo_v2` 폴더(`<엔진 prefix>/../gma_spo_v2`. 연구소 설치가 여기에 있다)
- 가장 쉬운 방법은 `-p <엔진 prefix>/../gma_spo_v2`로 만드는 것이다. 다른 곳에 두면 `export GMA_V2_SPOTYPING_PREFIX=<SPO_PREFIX>`로 알려 준다.
- 어디에 두든 `conda-meta`로 만든 잠금 표의 SHA-256이 `lock_sha256`과 같아야 한다. 그래서 위치는 결과를 바꾸지 않는다. 다르거나 없으면 `run`을 시작하지 않는다(종료 코드 4). 이때 메시지가 위 설정과 변수 이름을 알려 준다.
- 확인은 `gmawgs preflight --for run`으로 한다. `environment:spotyping` 줄에 찾은 위치와 출처가 나온다.

## 3. 엔진 설치

- **설치 스크립트.** `scripts/install_gma.sh`(Linux x86-64, WSL2 안에서도)는 오프라인 묶음에서 2절과 3절을 한 번에 하고, 이어서 시작 전 점검(5절)과 자체 점검 `scripts/gma_selfcheck.py`(합성 read, 검체 자료 없음)를 돌린다. 소스 트리에 `.git`이 없고 패키지를 `-e` 없이 설치하므로, 그 설치본은 `engine_fingerprint`로 식별된다. 옵션·단계·기록은 매뉴얼 2.6절에 있다. 이 절의 나머지는 git checkout에서 손으로 설치하는 방법이다.

```bash
git clone <gma-v2 저장소> <SRC> && cd <SRC> && git checkout <배포 commit 또는 tag>
export PATH=<ENV_PREFIX>/bin:$PATH
PIP_NO_INDEX=1 python -m pip install --no-deps --no-build-isolation \
  -e packages/gma_core -e packages/gmawgs -e packages/gmahyb -e packages/gmaamp
gmawgs --version; gmahyb --version; gmaamp --version
```

- `-e`(편집 가능 설치)로 설치한다. 엔진은 패키지 위 폴더의 `.git`에서 commit을 읽어 `run_manifest.json`(`engine.git_commit`)과 출처 표에 남긴다. `-e` 없이 설치하면 commit이 비고(`null`) 설치본은 `engine_fingerprint`(엔진 코드의 hash)로만 식별된다(매뉴얼 2.3절).
- 설치한 소스 트리를 고치면 엔진은 추적 파일 변경을 보고 시작하지 않는다(종료 코드 9). 소스 트리는 읽기 전용으로 둔다.
- **한계:** 소스 트리 소유자가 아닌 계정의 설치·실행은 시험하지 않았다(깨끗한 설치 시험은 소유자 계정에서만; PI 결정 2026-11-27). 아래는 그런 계정에서 쓸 때 필요한 단계의 안내다.
- **실행 계정이 소스 트리 소유자와 다를 때(공용 설치).** 관리자 계정으로 한 번 설치하고 여러 계정이 쓰는 경우다(Kappa·Iota 공용 설치, TB-GPDB 담당 연구원 계정). git 2.35.2 이후는 소유자가 아닌 계정의 `git rev-parse`·`git status`를 safe.directory 검사로 거부한다. 그러면 엔진은 commit을 읽지 못해 `git_commit`을 `null`로 남기고, 추적 파일 변경 검사(종료 코드 9)도 오류 없이 꺼진다. 엔진은 이를 알리지 않으므로 설치 때 막는다.

```bash
# 실행 계정마다 한 번
git config --global --add safe.directory <SRC>
# 또는 관리자가 한 번(모든 계정)
sudo git config --system --add safe.directory <SRC>
# 확인: 실행 계정으로 배포 commit이 나와야 한다
git -C <SRC> rev-parse HEAD
```

## 4. 자원(DB 묶음)

- 자원 root 하나에 아래 폴더를 둔다. 엔진은 `--resources <root>` 또는 `GMA_V2_RESOURCES`로 root를 찾는다. 모든 파일은 `pins.toml`의 SHA-256으로 고정되어 있고 엔진이 실행 전에 확인한다. DB 묶음은 목록 파일의 SHA-256으로 고정한다: gma_rdb·gma_ldb는 `MANIFEST.sha256`, gma_sdb는 `MANIFEST.tsv`. 묶음 내용은 바꾸지 않고 읽기 전용으로 둔다.

| 폴더 | 판 | 크기 | 출처(개발 설치) |
|---|---|---|---|
| `gma_rdb_2.0.0-rc5/` | 2.0.0-rc5, `MANIFEST.sha256`의 SHA-256 `cd21bed3…`, 65항목 | 18 MB | GMA DB 저장소의 `v2db/release/` (`git archive`, commit `45249feb`) |
| `gma_ldb_2.0.0-rc2/` | 2.0.0-rc2, `MANIFEST.sha256`의 SHA-256 `b443df9b…`, 12항목 | 0.09 MB | 같음. 묶음을 만든 commit `55b563e`(`pins.toml`의 `source_commit` `b0c64965`는 그 뒤의 문서 commit이고 묶음 트리는 같다) |
| `gma_sdb_2.0.0-rc4/` | 2.0.0-rc4, `MANIFEST.tsv`의 SHA-256 `f2d9f8cf…`, 314항목(git 42, git 밖 272) | 2.5 GB | 같음(commit `3c4d0062`)과 git 밖 부분(참조 유전체 266개, Kraken2 6개 파일) |
| `reference/NC_000962.3/` | 참조 서열과 BWA index(v1 index 파일) | 12 MB | v1 share 폴더의 자료 파일 |
| `kraken2/K2_DB_standard_251015/` | Kraken2 standard DB(17개 파일, `hash.k2d` 101.0 GB) | 101.5 GB | v1과 같은 DB의 사본. 배포 꾸러미에 없음(4.1) |
| `kraken2/species_v1/` | Hyb·Amp Kraken2 DB(16개 파일) | 0.9 MB | v1과 같은 DB의 사본. 배포 꾸러미에 있음 |
| `taxonomy/<db>/` | MTBC taxid 목록 | 4 MB | `scripts/build_mtbc_taxids.py`로 `taxo.k2d`에서 만듦 |
| `gma_assay_pack_1.0.0/` | assay pack 1.0.0(Hyb·Amp만): 설계 BED, spike-in 참조·index·BED, Amp v1 BED. `MANIFEST.sha256`의 SHA-256 `eda6598d…`, 16항목 | 0.1 MB(pack 파일 0.03 MB) | 배포 꾸러미에 없음. 요청 시 제공(4.2) |

- DB 묶음을 직접 확인하는 방법(엔진의 확인과 같은 내용):

```bash
# gma_rdb, gma_ldb: MANIFEST.sha256(파일마다 SHA-256)
cd <자원 root>/gma_rdb_2.0.0-rc5 && sha256sum -c --quiet MANIFEST.sha256
cd <자원 root>/gma_ldb_2.0.0-rc2 && sha256sum -c --quiet MANIFEST.sha256
# gma_sdb: MANIFEST.sha256이 없다. MANIFEST.tsv(열 path·size·sha256·location)와 그 hash MANIFEST.tsv.sha256
cd <자원 root>/gma_sdb_2.0.0-rc4 && sha256sum -c MANIFEST.tsv.sha256 \
  && awk -F'\t' 'NR>1{print $3"  "$1}' MANIFEST.tsv | sha256sum -c --quiet
```

- gma_sdb의 git 밖 부분(`location` = `external`)은 DB 저장소의 git에 없다. git 부분(`git archive`)과 함께 같은 폴더에 둔 뒤 위 명령으로 확인한다.
- **gma_sdb 폴더 안에 폴더 symlink를 두지 않는다.** `genomes/`와 `kraken2/`는 실제 폴더로 둔다. 엔진의 gma_sdb MANIFEST 검사는 폴더 symlink를 목록에 없는 항목으로 거부한다(`run` 종료 코드 4; preflight는 gma_sdb를 보지 않으므로 통과함). 깨끗한 설치 시험(2026-11-27)에서 확인했다. Kraken2 DB 폴더 전체(`kraken2/<db>/`) symlink는 된다.

### 4.1 WGS Kraken2 standard DB(배포 꾸러미에 없음, PI 결정 C 개정 2026-11-27)

- 배포 꾸러미에 없는 자원은 WGS용 Kraken2 standard DB 하나다. 판: Kraken2 standard index 2025-10-15(`K2_DB_standard_251015`, 17개 파일, 101.5 GB). Hyb·Amp용 `species_v1`과 나머지 자원(gma_rdb·ldb·sdb, H37Rv, SnpEff DB)은 꾸러미에 있다. 자원별 출처와 라이선스는 꾸러미의 데이터 라이선스 파일에 있다.
- 연구소 안 서버(Kappa·Iota): 기존 운영 경로의 DB를 그대로 쓴다(17개 파일이 v2 고정 hash와 같음을 확인함). 자원 root의 `kraken2/K2_DB_standard_251015/`에 읽기 전용 사본이나 symlink를 둔다.
- 다른 서버: 연구소 사본을 옮기거나 공개 배포처(Kraken2 standard index 2025-10-15 판)에서 받는다. 공개본이 고정 DB와 byte 단위로 같은지는 아직 확인하지 않았다(배포 계획 3.2절).
- 받은 뒤 엔진 설치 전에 확인한다(엔진의 확인 규칙과 같음: 고정 파일 목록이 정확히 같고 파일마다 크기와 SHA-256이 같음).

```bash
python3 -B scripts/check_kraken2_db.py <자원 root>/kraken2/K2_DB_standard_251015   # 모든 파일 hash(수 분)
python3 -B scripts/check_kraken2_db.py <자원 root>/kraken2/species_v1                # 꾸러미에서 푼 뒤 확인(선택)
```

- 종료 0 = 같음, 1 = 다름(파일별 표가 표준 출력에 나옴). `--size-only`는 이름·크기만 본다. Python 3.11 이상이면 엔진 환경 없이 돈다.

### 4.2 Assay pack(Hyb·Amp)

- Hyb·Amp 패널 파일(Hyb capture 대상, Amp primer·insert BED, spike-in 참조와 그 BWA index·BED, GMA 1.x Amp QC BED)은 공개 배포에 들어 있지 않다. 요청하면 assay pack으로 제공한다. WGS에는 필요 없다.
- **요청:** GitHub Issues, https://github.com/IRCGP-Lab/gma/issues (양식: Assay pack request). issue에 이메일 주소, 전화번호, 환자 정보를 쓰지 않는다. pack은 issue로 보내지 않고, 요청한 GitHub 계정을 비공개 저장소에 초대해 제공한다. 이용 조건(pack 안의 `TERMS.txt`): 연구용, 재배포 금지, GMA 인용.
- **설치:** pack 파일을 자원 root에 푼다. `<자원 root>/gma_assay_pack_1.0.0/`이 생긴다. 그 안의 파일을 고치거나 더하거나 빼지 않는다.

```bash
sha256sum gma_assay_pack_1.0.0.tar.gz          # pack과 함께 받은 SHA-256과 비교
tar -xzf gma_assay_pack_1.0.0.tar.gz -C "$GMA_V2_RESOURCES"
cd "$GMA_V2_RESOURCES"/gma_assay_pack_1.0.0 && sha256sum -c --quiet MANIFEST.sha256
gmahyb preflight --for run                     # resource:assay_pack 줄: 1.0.0(폴더)
```

- 엔진은 `MANIFEST.sha256`의 SHA-256이 엔진에 고정된 값(`pins.toml` `[assay_pack]`)과 같고 목록의 모든 파일이 맞을 때만 pack을 받는다. `gmahyb`·`gmaamp`의 `run`·`interpret`은 다른 무엇보다 먼저 이것을 확인한다: 없으면 종료 코드 10과 요청 안내 문구, 바뀌었으면 종료 코드 4.
- **GMA 1.x Hyb·Amp conda 패키지.** GMA 1.x conda 패키지 `gmahyb`·`gmaamp`는 conda 채널에서 내렸다. 필요하면 GitHub Issues로 요청한다. 이미 설치한 사용자는 GMA 2를 같은 conda 환경에 설치하지 않는다(명령 이름이 같다).

## 5. 시작 전 점검

```bash
export GMA_V2_RESOURCES=<자원 root>
gmawgs preflight --for run --full-hash --samplesheet <시트> --outdir <빈 출력 폴더>
gmahyb preflight --for run --samplesheet <시트> --outdir <빈 출력 폴더>
gmaamp preflight --for run --samplesheet <시트> --outdir <빈 출력 폴더>
```

- 도구 판본(PATH), 자원 해시, 시트, 출력 폴더를 본다. `--full-hash`는 Kraken2 DB의 모든 파일(`hash.k2d` 포함)을 해시한다(수 분). Hyb·Amp는 `resource:assay_pack` 줄에 assay pack이 나온다(4.2). pack이 없으면 `preflight`는 종료 코드 10과 요청 안내 문구로 멈춘다.
- preflight가 보지 않는 것(BWA index, spike-in 파일, gma_sdb. SpoTyping 환경은 `--for run`이 확인)은 매뉴얼 2.5절에 있다. 이것들은 `run`이 시작할 때 확인하고, 다르면 종료 코드 4로 멈춘다.

## 6. 설치 확인

1. **단위 시험:** `scripts/run_tests.sh tests/unit`(엔진 환경의 ruff와 pytest; `GMA_V2_ENV`, `GMA_V2_RESOURCES`, `GMA_V2_TEST_TMP`를 설치 위치로 준다). 기준 수는 배포 계획 4절에 있다.
2. **기능 확인:** 기준 설치와 같은 검체를 돌려 판정 표가 같은지 본다. 절차와 합격 기준(안)은 배포 계획 4절(깨끗한 설치 시험)에 있다.

## 7. 자주 만나는 문제

| 증상 | 원인과 조치 |
|---|---|
| 종료 코드 4, "environment spotyping …" | 찾은 위치(설정 `run.spotyping_prefix`, 환경 변수 `GMA_V2_SPOTYPING_PREFIX`, 엔진 환경 옆 `gma_spo_v2` 순서)에 SpoTyping 환경이 없거나 잠금과 다르다(2.2절) |
| 종료 코드 4, 묶음 MANIFEST 불일치 | 자원 root의 묶음 판이나 파일이 다르다. 묶음을 다시 풀고 4절의 확인 명령(gma_rdb·gma_ldb는 `MANIFEST.sha256`, gma_sdb는 `MANIFEST.tsv`)을 돌린다 |
| 종료 코드 10, "Hyb/Amp assay pack is not installed. …" | 자원 root(`--resources` 또는 `GMA_V2_RESOURCES`)에 assay pack 없이 `gmahyb`·`gmaamp`를 실행했다. GitHub Issues로 요청해 자원 root에 푼다(4.2절). WGS에는 필요 없다 |
| 종료 코드 4, assay pack MANIFEST 불일치 | `gma_assay_pack_1.0.0/`의 파일이 바뀌었거나 더해졌거나 빠졌다. 또는 다른 판의 pack이다. pack 파일을 다시 푼다(4.2절) |
| 종료 코드 2, thread 상한 | 사용자가 준 `--jobs` × `--threads`가 상한을 넘는다. `--threads`를 `auto`로 두거나 낮추거나 `run.max_threads`를 준다(1절 CPU 행, 매뉴얼 7절) |
| 종료 코드 9, "engine work tree … differs from commit" | 설치한 소스 트리의 추적 파일이 배포 commit과 다르다. `git -C <SRC> status`로 보고 소스 트리를 배포 commit으로 되돌린다(3절). 종료 코드 9는 이 오류(`EngineStateError`)와 "이 build에 없는 기능"(`NotImplementedInBuild`)이 함께 쓴다(`errors.py`). 다만 2.2.1 엔진에서 `NotImplementedInBuild`를 내는 곳은 없다. 메시지로 구별한다 |
| `git_commit`이 `null` | `-e` 없이 설치했다(3절). 또는 실행 계정이 소스 트리 소유자와 달라 git이 거부했다(safe.directory, 3절). 이때는 종료 코드 9 검사도 꺼져 있다 |
| bcftools가 thread를 많이 띄움 | 엔진은 외부 도구에 `OMP_NUM_THREADS`와 Java 프로세서 수를 검체당 thread로 넘긴다. 엔진 밖에서 bcftools를 직접 돌릴 때는 `OMP_NUM_THREADS`를 준다 |
| `bcftools norm` 등이 v2.0.0 최종·recall VCF를 거부(종료 255, INFO·FORMAT 정의 없음) | v2.0.0 한계 L18: 머리줄이 `##fileformat`·`##contig`·`##source`·`#CHROM`뿐이다(레코드·판정은 영향 없음). **2.0.1 출력은 정의가 있어 해당 없다.** v2.0.0 출력의 우회: `python -B <SRC>/scripts/restore_vcf_header_definitions.py --run-folder <실행 폴더> --outdir <새 폴더>`가 정의 파일 `scripts/vcf_header_definitions_v2_0.txt`의 빠진 정의를 붙인 사본을 쓴다(레코드 byte 그대로, 중간 파일이 지워진 실행에도 됨). 매뉴얼 5.5절 |
