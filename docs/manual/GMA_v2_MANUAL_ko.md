# GenoMycAnalyzer (GMA) v2 사용자 매뉴얼

| 항목 | 내용 |
|---|---|
| 판본 | 2.2.1(2026년 12월) |
| 범위 | Linux 명령줄 프로그램 `gmawgs`, `gmahyb`, `gmaamp`. Windows는 WSL2로 쓴다(2.6절) |
| 사용 목적 | 연구용. 결과는 유전형 예측이며 표현형 약제감수성검사를 대신하지 않는다 |
| 함께 볼 문서 | 출시 노트 2.2.1(`docs/release/RELEASE_NOTES_v2.2.1_en.md`), 설치 안내서(`docs/manual/GMA_v2_INSTALL_ko.md`), 출력 대응표 r6.15(`schemas/output_map_r6_15.tsv`: 모든 출력 열의 뜻과 형식) |
| 라이선스 | 엔진 코드: GNU GPL 3판 이상(`LICENSE`, SPDX `GPL-3.0-or-later`). gma_rdb와 gma_ldb는 내용물의 라이선스를 각 묶음의 `LICENSES/` 폴더에 둔다. gma_sdb에는 라이선스 파일이 없다. 자세한 것은 자료 라이선스 문서(`docs/release/DATA_LICENSES_draft_en.md`) |

영문판은 `docs/manual/GMA_v2_MANUAL_en.md`이고, 두 판의 내용은 같다.

---

## 1. GMA v2가 하는 일

- 결핵균 복합체(MTBC) 검체의 시퀀싱 read로 21개 약제의 유전형 약제감수성(gDST)을 WHO 변이 카탈로그 3판(WHO v3)
  기준으로 보고한다. DR type, lineage, spoligotype, 검체 QC도 함께 보고한다. 비결핵항산균(NTM)은 종을 보고한다.
- assay마다 명령이 하나씩 있다.

| 명령 | assay | 입력 |
|---|---|---|
| `gmawgs` | 전장 유전체(WGS) | paired-end FASTQ |
| `gmahyb` | hybrid capture 패널(Hyb, MycoChase-Hyb) | paired-end FASTQ |
| `gmaamp` | 앰플리콘 패널(Amp, MycoChase-Amp) | paired-end FASTQ |

- 세 명령은 엔진 하나(`gma-core`)를 같이 쓰고, 옵션과 출력 형식도 같다. 기존 GMA v1(1.x) 결과 폴더를 상류 단계를
  다시 돌리지 않고 재해석할 수도 있다(`interpret`). 일괄 모드(`batch-evidence`, `batch-interpret`, `batch-run`)는
  기존 GMA v1(1.1.6) WGS 결과 폴더를 한꺼번에 재해석한다(WGS만, 3.6절).
- 약제별 판정 값: `R`(내성), `S`(내성 변이를 찾지 못함), `U`(의미 불확실: WHO 3군 변이, 또는 규칙으로 R에 쓰지 않은
  내성 변이), `Not assessable (<reason>)`(표적 아님, 깊이 부족, 검체 QC 실패), `N/A`(해당 없음). 읽는 법은 5.4절에
  있다.

### 1.1 assay마다 다른 설정(출시 기본값)

assay별 출시 기본값은 assay profile과 gma_rdb에 고정되어 있다. 보고에 쓸 결과는 이 기본값으로 낸다(6절).

| 항목 | WGS | Hyb | Amp |
|---|---|---|---|
| Kraken2 DB | K2 standard 251015(따로 받음, 2.4절) | `species_v1`(포함) | `species_v1`(포함) |
| Bracken 문턱(`-t`) | 0 | 10 | 0 |
| MTBC 관문 최소 MTBC read(`species.mtbc_gate_min_reads`) | 14473 | 144.6 | 24.24 |
| 판정 깊이 하한(DP) | 30 | 20 | 50 |
| 중복 제거 | 함 | 함 | 안 함 |
| spike-in 확인 | 안 함 | 함 | 함 |
| spoligotype | 15자리 octal 코드 | octal 코드, Research Use Only | 실행 안 함(`N/A`) |
| WGS 깊이 경고(중앙 깊이 50x 미만) | 켬 | 끔 | 끔 |
| MTBC + NTM 혼합 tier(경쟁 정렬) | 끔 | 켬 | 끔 |
| NTM 종 계층 보고(group / species / subspecies) | - | 켬 | - |
| 대형 결손 판정 | 함 | 함 | 안 함(dropout 메모만) |
| 결손 절단점으로 frame 판정(1.2절) | 켬 | 켬 | 끔 |
| 깊이 QC 통과 검체에서만 결손 R | 켬 | 켬 | 끔 |
| NTM 유래 대립형질 규칙 | 켬 | 켬 | 끔 |
| DB에 없는 종 보고 | 켬 | 켬 | 끔 |
| 앰플리콘 dropout 옆 접합부 SNV | - | - | 판정에서 뺌 |
| `interpret`에서 v1 필터 read가 없을 때 | 원시 read로 다시 필터 | 같음 | 같음 |
| 런 단위 오염 확인 | 없음 | 끔(`run_qc.*`, 6.2절) | 없음 |

### 1.2 판정 규칙의 요점

출시 기본값에서 아래 규칙이 적용된다. NTM 종 group을 뺀 규칙마다 설정 키가 있다(6.2절). 판정 값을 읽는 법은
5.4절에 있다.

- **결손 절단점(WGS, Hyb).** WHO 기능 상실(LoF) 유전자의 확실한 부분 결손에서, 깊이가 낮은 구간 양 끝(100 bp 안)의
  split read와 soft clip read로 절단점을 찾는다. 같은 접합을 지지하는 read 쌍이 3개 이상이면 지운 염기를 정확히
  정한다.
  - 해결된 결손이 frameshift면 WHO LoF 규칙으로 R, in-frame이면 U다. 해결된 결손이 카탈로그 행과 정확히 같으면 그
    행을 먼저 따른다.
  - 절단점이 해결되지 않으면, 결손 때문에 판정할 수 없던 약제는 깊이 구간으로 판정한다: 결손 구간이 시작 codon과
    겹치면 R, 아니면 U다. 다른 약제는 결과를 그대로 두고 메모만 붙는다. 메모에 절단점이 붙는다:
    `Partial deletion detected: <gene> <a>-<b> (breakpoints <a'>-<b'>, <n> bp, frameshift)`(또는 `in-frame`,
    `past 3′ end`, `breakpoints unresolved`, `breakpoints unresolved (IS6110)`).
  - 절단점으로 R을 내는 것은 lineage가 결정되고, WGS는 WHO 깊이 QC를 통과한 검체에서만이다. 그 밖에는 절단점을 판정에
    쓰지 않고 메모 `Breakpoints not used for the call (<reason>)`를 붙인다.
  - lineage 연관 결손 7구간(gid, fbiB, pepQ, tlyA)은 R에 쓰지 않는다(`Lineage-associated deletion: not used for
    R`).
- **결손 R은 깊이 QC 통과 검체에서만(WGS, Hyb).** 대형 결손에서 나오는 R(유전자 전체, 시작 codon, 절단점 frameshift,
  해결된 절단점과 맞는 카탈로그 행)은 깊이 QC를 통과한 검체에서만 낸다. WGS는 `WHO_depth_QC` PASS(중앙 깊이 15x 이상, 유전체의 95%
  이상이 20x 이상), Hyb는 표적 중앙 깊이 15x 이상이고 표적 위치의 95% 이상이 20x 이상이다. 그 밖에는 그 약제가
  `Not assessable (low depth)`이고 메모 `Deletion not used for R: sample depth QC not passed (median <m>x, <r>%
  ≥20x)`가 붙는다. 변이로 R인 약제는 R 그대로다.
- **NTM 유래 대립형질(WGS, Hyb).** Bracken 종 출력에서 MTBC가 아닌 *Mycobacteriaceae* read 비율이 0.02 이상이면 WHO
  1·2군 내성 변이를 R에 쓰지 않는다. 그 약제는 U이고 메모 `Possible NTM-derived allele (NTM fraction <x>, VAF
  <v>): not used for R`가 붙는다. 다른 근거로 R인 약제는 R 그대로다. 비율은 `8_Kraken2/<s>.ntm_fraction.tsv`에
  있다(5.1절). 이유: 검체에 섞인 NTM의 read가 상동 위치에서 결핵균 내성 변이처럼 보이는 대립형질을 가질 수 있다.
- **DB에 없는 종(WGS, Hyb).** WGS는 NTM 검체의 최고 ANI가 종 보류 하한보다 낮을 때와 ANI를 돌리지 못했고 어느 주
  locus도 종 기준에 이르지 못할 때, Hyb는 어느 주 locus도 종 기준에 이르지 못할 때 종 판정을 `Mycobacterium sp.`로
  하고 `Possible species not in database (nearest ...)`와 낮은 신뢰도로
  보고한다.
- **Amp 접합부 SNV.** 앰플리콘 dropout 구간 끝에서 20 bp 안에 있고 alt read 대부분(80% 이상)이 soft clip된 SNV는
  판정에서 뺀다. 그 변이는 `variants.tsv`에 남고(`Reported` = `No`) 메모 `Excluded from the call: junction
  artefact`가 붙는다.
- **v1 필터 read가 없을 때(`interpret`, `run --from-bam`).** v1 폴더에 `2_Filtered_Fastq/` read가 없으면, 시트의
  `fastq_r1`·`fastq_r2` 원시 read를 `run`과 같은 trimming 명령으로 다시 필터해 만든다(설정 `refilter`). 그러면 종
  단계와 혼합 단계가 평소대로 돈다. Hyb·Amp: 이 read가 없고 시트에 원시 read도 없는 검체가 있으면 실행이 시작 전
  점검에서 멈춘다(exit code 4). WGS: 점검은 경고만 하고, 그 검체는 2차 종 단계가 적용될 때만 그 단계에서
  실패한다(3.2절).
- **NTM 종 group.** *M. vulneris*는 MAC, *M. toneyamaense*는 MUC에 속한다. locus로 group의 다른 종과 가를 수 없으면
  판정은 group이다.

## 2. 설치

확인 절차를 포함한 전체 단계는 설치 안내서(`docs/manual/GMA_v2_INSTALL_ko.md`)에 있다. 이 절은 요약이다.

### 2.1 요구 사항

| 항목 | 값 |
|---|---|
| 운영체제 | Linux x86-64. Windows는 WSL2 Ubuntu(2.6절) |
| conda | conda 또는 miniconda. 채널은 conda-forge와 bioconda만 |
| git | 엔진이 소스 트리에서 실행 중인 commit을 기록한다 |
| CPU | 논리 CPU 1개 기계에서도 설치와 분석이 된다. 기본값(`--threads auto`)이면 엔진이 시작할 때 검체당 thread를 min(16, thread 상한 ÷ jobs), 최소 1로 고른다. 상한은 `preflight`의 `capacity` 줄에 나오고, min(논리 CPU의 70%, 논리 CPU − load − 논리 CPU의 20%), 최소 1이다(7.1절). load가 없을 때 논리 CPU 1–2개는 1, 4개는 2, 8개는 5, 12개는 8, 16개는 11이다. `--threads`로 수를 주면 `--jobs` × `--threads`가 상한 이하여야 한다 |
| 메모리 | WGS `run`: Kraken2 standard index 약 101 GB(memory mapping으로 공유). MTBC가 아닌 WGS 검체의 ANI는 최대 약 12 GB |
| 디스크 | 엔진 환경 약 3.5 GB, SpoTyping 환경 2.1 GB, 포함된 자원 약 2.5 GB, WGS Kraken2 standard DB 101.5 GB(WGS만). 실행 시작 때 출력 파일 시스템에 여유 50 GB 이상(`run.min_free_disk_gb`) |

### 2.2 conda 환경

- **엔진 환경:** explicit lock `env/gma_v2_dev.explicit.txt`(248개 패키지, 의존성 풀이 없음)로 만든다. 네트워크가
  없으면 패키지 보관소 폴더 전체의 사본(압축 파일, 풀린 폴더, `urls.txt`)을 쓴다.

```bash
CONDA_PKGS_DIRS=<보관소 사본> conda create -p <ENV_PREFIX> --offline --file env/gma_v2_dev.explicit.txt
python3 -B scripts/build_env_lock.py <ENV_PREFIX> /tmp/gma_v2_env.lock.tsv
cmp /tmp/gma_v2_env.lock.tsv env/gma_v2_dev.lock.tsv && echo "engine environment = lock"
```

- **SpoTyping 환경**(WGS·Hyb `run`): 128개 패키지의 별도 Python 2.7 환경이다(`env/gma_spo_v2.lock.tsv`). 엔진은
  `run` 전에 이 환경을 lock과 대조하고, 다르면 시작하지 않는다(exit code 4).

### 2.3 엔진

```bash
export PATH=<ENV_PREFIX>/bin:$PATH
PIP_NO_INDEX=1 python -m pip install --no-deps --no-build-isolation \
  -e packages/gma_core -e packages/gmawgs -e packages/gmahyb -e packages/gmaamp
gmawgs --version
```

- 출시 commit의 git 사본에서 `-e`로 설치한다. 엔진은 `.git`을 읽어 실행 중인 commit을 기록한다. `-e` 없이 설치하면
  commit이 기록되지 않고 엔진 fingerprint로만 구별된다.
- `--no-build-isolation`을 빼지 않는다. 패키지 빌드에 setuptools 77 이상이 필요하고, 엔진 환경에 84.2.1이 있다. 이
  옵션이 없으면 pip가 setuptools를 내려받으려 한다.
- `gmawgs --version`은 예를 들어 `gmawgs 2.2.1 (gma-core 2.2.1; git <commit>; release; engine fingerprint <hash>);
  assay WGS`를 낸다.

### 2.4 자원(DB 묶음)

엔진은 `--resources <폴더>` 또는 환경 변수 `GMA_V2_RESOURCES`에서 고정된 묶음만 읽는다.

| 하위 폴더 | 내용 | 쓰는 곳 |
|---|---|---|
| `gma_rdb_2.0.0-rc5/` | WHO v3 내성 카탈로그, 규칙, 유전자 구간, SnpEff DB, assay BED | 모든 명령 |
| `gma_ldb_2.0.0-rc2/` | lineage marker | 모든 명령 |
| `gma_sdb_2.0.0-rc4/` | NTM 종 판정(locus 참조, ANI 참조 유전체) | 종 단계(일괄 모드는 읽지 않음) |
| `reference/NC_000962.3/` | H37Rv 참조 유전체와 BWA index | 정렬, 변이 호출 |
| `kraken2/<db>/` | Kraken2 DB: `species_v1`(Hyb·Amp, 포함), `K2_DB_standard_251015`(WGS, 따로 받음) | MTBC 관문, 종, NTM 비율 |
| `taxonomy/<db>/` | 두 Kraken2 DB의 MTBC taxid 목록(`mtbc_taxids.tsv`; 포함; 모든 `preflight`가 확인) | MTBC 관문 |
| `gma_assay_pack_1.0.0/` | assay pack(Hyb·Amp만, 요청하면 제공): Hyb capture BED, Amp primer·insert BED, spike-in 참조와 그 BWA index·BED, GMA 1.x Amp QC BED | `run`, `interpret`(Hyb, Amp) |

- 묶음마다 manifest의 SHA-256으로 고정되어 있고, 실행 전에 확인한다. 묶음 내용을 바꾸지 않는다.
- WGS Kraken2 standard DB는 크기 때문에 배포 패키지에 없다. 설치 안내서 4.1절에 따라 받고
  `scripts/check_kraken2_db.py`로 확인한다.
- **assay pack(Hyb, Amp).** Hyb·Amp 패널 파일은 공개 배포에 들어 있지 않고 요청하면 제공한다. GitHub Issues로
  요청한다: https://github.com/IRCGP-Lab/gma/issues (template: Assay pack request). 자원 폴더에 풀고(`tar -xzf
  gma_assay_pack_1.0.0.tar.gz -C "$GMA_V2_RESOURCES"`) 그 파일을 바꾸지 않는다(설치 안내서 4.2절). WGS에는 필요 없다.
  pack이 없으면 `gmahyb`·`gmaamp`의 `run`과 `interpret`가 다른 일보다 먼저 exit code 10과 메시지
  `Hyb/Amp assay pack is not installed. Request it via GitHub Issues: https://github.com/IRCGP-Lab/gma/issues (template: Assay pack request).`로
  멈춘다. pack 파일이 바뀌었으면 exit code 4로 멈춘다.
- **GMA 1.x Hyb·Amp conda 패키지.** GMA 1.x conda 패키지 `gmahyb`·`gmaamp`는 conda 채널에서 내렸다. 필요하면 GitHub
  Issues로 요청한다. 이미 설치해 쓰고 있다면 GMA 2를 같은 conda 환경에 설치하지 않는다(명령 이름이 같다).

### 2.5 실행 전 점검(`preflight`)

```bash
gmahyb preflight --for run --samplesheet hyb.tsv --outdir OUT
gmawgs preflight --for interpret --samplesheet v1dirs.tsv --outdir OUT2
```

- 도구와 판본, 자원 해시, 시트, 출력 폴더, thread 상한(`capacity` 줄)을 본다. `--full-hash`(`--for run`과 함께)는
  Kraken2 DB의 모든 파일을 해시한다.
- `v1_filtered_fastq` 줄(`--for interpret`, `--for run --from-bam`): 모든 검체에 v1 필터 read가 있는지, 없으면 다시
  필터할 원시 read가 시트에 있는지 본다. `FAIL`이면 실행이 시작 때 멈춘다.
- `--for run`은 SpoTyping 환경도 본다(WGS·Hyb, `--from-bam`이 아닐 때; `environment:spotyping` 줄).
- Hyb·Amp: `resource:assay_pack` 줄(assay pack의 판본과 폴더). pack이 없으면 `preflight`는 자기 줄을 낸 뒤 exit
  code 10과 요청 메시지로 멈춘다.
- 보지 않는 것: 일괄 모드 시트(`--dry-run`을 쓴다), BWA index, spike-in 파일, gma_sdb. 그래서 preflight를 통과해도
  실행이 자체 자원 확인에서 멈출 수 있다(exit code 4).

### 2.6 Windows(WSL2)

GMA는 WSL2(Windows Subsystem for Linux, Ubuntu, x86-64) 안에서 Linux와 같은 절차로 돈다. 오프라인 묶음과 설치
스크립트를 쓰면 쉽다.

**오프라인 묶음**(압축 없는 tar 하나):

| 폴더 | 내용 |
|---|---|
| `gma-src/` | 출시 commit의 엔진 소스, 설치 스크립트와 자체 점검 |
| `pkgs/` | 엔진 패키지 보관소 전체 사본(오프라인 conda 환경용) |
| `spo_pkgs/` | SpoTyping 패키지 128개 |
| `gma-resources/` | 자원(gma_rdb, gma_ldb, gma_sdb, `species_v1`, `taxonomy`, 참조). 들어 있지 않은 것: WGS Kraken2 standard DB와 Hyb·Amp assay pack(2.4절. pack은 설치 전이나 뒤에 이 폴더에 푼다) |
| `SHA256SUMS`, `BUNDLE_INFO.txt` | 파일 해시, 묶음의 commit과 만든 날 |

**설치 스크립트:**

```bash
bash gma-src/scripts/install_gma.sh --prefix <새 폴더> --src gma-src --resources gma-resources \
  --pkgs pkgs --spo-pkgs spo_pkgs [--threads N|auto] [--wgs]
source <새 폴더>/gma_env.sh
```

| 단계 | 하는 일 |
|---|---|
| (시작 전) | Linux x86-64인지, conda, lock 파일, 자원 폴더가 있는지, `<prefix>/envs/gma`가 아직 없는지 본다(아니면 exit 2) |
| S0 | CPU 수, load, 고른 thread 수, 메모리, 디스크 여유를 기록한다. prefix가 `/mnt/<드라이브>` 아래면 `install_log/S0_system.log`에 경고를 쓴다(설치는 계속된다) |
| S1, S2 | 엔진 환경을 lock으로 생성하고(`--pkgs`가 있으면 오프라인) 패키지 목록을 lock과 대조한다 |
| S3 | 엔진 패키지 4개를 설치하고(편집 가능 설치 아님, index 없음, 빌드 격리 없음) 판본을 출력한다 |
| S3b, S3c | 패키지 해시를 확인한 뒤 SpoTyping 환경을 오프라인 생성하고, 그 lock을 확인한다 |
| S4 | `<prefix>/gma_env.sh`(PATH, `GMA_V2_RESOURCES`)를 쓴다 |
| S5 | 자원 폴더에 assay pack이 있으면 Hyb·Amp `preflight --for run`(`--wgs`면 WGS도). 둘 다 아니면 `gmawgs preflight --for interpret` |
| S6 | 합성 read 자체 점검: 기대 판정 종 *M. tuberculosis*, RIF R(`rpoB_p.Ser450Leu`), INH R(`katG_p.Ser315Thr`), RPT(RIF를 따름) 말고는 R 없음. assay pack이 없으면 Hyb·Amp 행은 `NOT_INSTALLED` "Hyb/Amp assay pack not installed"(실패 아님) |

- 기록: `<prefix>/install_log/STEPS.tsv`(쓴 thread 수는 `threads` 열)와 단계별 로그, `<prefix>/selfcheck/SELFCHECK.tsv`.
  exit code: 0 모든 단계 통과, 1 단계 실패, 2 사용법·시스템 확인.
- 묶음의 소스에는 `.git`이 없고 S3은 `-e`로 설치하지 않으므로, 설치본은 엔진 fingerprint로 구별된다(2.3절).
- thread: `--threads auto`(기본값)는 설치할 때의 엔진 thread 상한(7.1절)을 쓴다. 논리 CPU는 스크립트가 쓸 수 있는
  수(`nproc`와 같음)이고 1분 load를 넣어 계산하며, 최소 1, 최대 16이다. 논리 CPU보다 큰 수를 주면 논리 CPU 수로
  낮춘다. S5·S6은 한 번에 1검체(jobs 1 × N)를 돌리고 늘 `--set run.max_threads=N`을 붙이므로, CPU 1개 기계와 붐비는
  기계에서도 설치가 통과한다. 고른 N은 화면에 나온다. `--pin-threads`는 이제 필요 없다(받기만 하고 하는 일이 없다).
- 설치 때의 thread 수는 뒤의 분석에 이어지지 않는다. 엔진 명령은 `--threads`를 주지 않으면 시작할 때마다 thread를
  고른다(`--threads auto`, 7.1절).
- assay pack이 없으면 설치는 WGS만 준비한다(pack을 요청할 곳을 알리는 메시지가 나온다). 뒤에 Hyb·Amp를 더하려면 자원
  폴더에 pack을 풀면 되고 다시 설치할 필요는 없다.

**WSL 사용 요령**

- 설치 폴더와 출력 폴더는 WSL의 Linux 파일 시스템 안(예: `~/gma`)에 둔다. `/mnt/c` 아래는 훨씬 느리고 권한도 다르다.
- 보고서는 Windows에서 `\\wsl$\<배포판>\...` 경로로 열거나 Windows 폴더로 복사해 연다. HTML 보고서는 네트워크 없이
  열린다.
- PC의 논리 CPU는 보통 8–16개다. `--threads`를 주지 않으면 엔진이 thread 상한을 쓴다(load가 없을 때 논리 CPU
  8개는 5, 12개는 8, 16개는 11; 7.1절). `--threads`로 수를 주면 `preflight`가 보여 주는 상한 이하여야 하고, 아니면
  `run.max_threads`를 준다.
- WGS `run`에는 101.5 GB Kraken2 standard DB와 그만큼의 메모리(약 101 GB)가 필요하다. 보통 PC에서는 Hyb, Amp,
  또는 기존 v1 결과의 WGS `interpret`를 쓴다.

## 3. 명령

| 명령 | 하는 일 | 시트 |
|---|---|---|
| `<assay> run` | FASTQ에서 결과까지: 확인, trimming, FastQC, Kraken2 / Bracken, MTBC 관문, 정렬, 중복 제거(Amp 제외), 정렬 QC, spike-in 확인(Hyb, Amp), 변이 호출, SpoTyping(WGS, Hyb), 해석 | `sample_id`, `fastq_r1`, `fastq_r2` |
| `<assay> run --from-bam` | 주어진 BAM에서 시작: trimming, FastQC, Kraken2, 정렬, spike-in을 하지 않음(그 v1 파일은 `v1_output_dir`에서 읽음). QC와 판정은 BAM에서 | `sample_id`, `bam`, `v1_output_dir` [, `bai`, `v1_sample_name`, `fastq_r1`, `fastq_r2`] |
| `<assay> interpret` | 기존 v1(GMA 1.x) 결과 폴더를 다시 해석 | `sample_id`, `v1_output_dir` [, `v1_sample_name`, `fastq_r1`, `fastq_r2`] |
| `<assay> report` | 끝난 실행 폴더에서 검체마다 HTML·PDF 보고서(5.5절) | - |
| `gmawgs batch-evidence` | 일괄 모드 근거층: 검체마다 근거 묶음 하나(WGS만) | `sample_id`, `v1_output_dir` [, `v1_sample_name`, `bam`, `bai`, `aliases`, `status`] |
| `gmawgs batch-interpret` | 일괄 모드 해석층: 근거 묶음에서 판정 | `evidence/EVIDENCE_SHEET.tsv`(`sample_id`, `evidence` [, `aliases`]) |
| `gmawgs batch-run` | chunk 프로세스로 일괄 모드: chunk마다 근거층 다음 해석층, 일괄 표를 검체 ID 순서로 합침 | `batch-evidence`와 같음 |
| `<assay> preflight` | 실행 전 점검(2.5절) | `interpret` 또는 `run` 시트 |
| `<assay> config show [--json]` | 모든 설정의 값, 기본값, 출처, 바꿀 수 있는지 | - |
| `<assay> version`, `--version` | 엔진 신원(판본, git commit, 엔진 fingerprint) | - |

명령 도움말(`<assay> <명령> --help`)은 옵션을 보여 준다. 옵션은 이 매뉴얼에 설명되어 있다.

### 3.1 공통 옵션

| 옵션 | 뜻 | 기본값 |
|---|---|---|
| `--samplesheet` | 검체 시트(3.2절) | 필수 |
| `--outdir` | 출력 폴더(3.3절) | 필수(`--dry-run` 제외) |
| `--batch` | 일괄 이름(일괄 표 파일 이름의 앞부분) | `GenoMycAnalyzer` |
| `--mode` | 해석 모드: `whov3`(WHO v3만) 또는 `whov3_tbp_lit`(TB-Profiler와 문헌 근거 추가) | `whov3` |
| `--threads` | 검체당 thread: 수, 또는 `auto` = min(16, thread 상한 ÷ (chunks × jobs)), 최소 1(7.1절) | `auto` |
| `--jobs` | 동시에 처리하는 검체 수 | 1 |
| `--ani-max-concurrent` | WGS 종 ANI 단계 동시 실행 수(0 = 자동) | 0 |
| `--resume` | 설정이나 입력이 달라도 기존 출력 폴더에서 이어 감(4절) | 끔 |
| `--restart` | 기존 GMA 출력 폴더를 `<outdir>.prev_<UTC 시각>`으로 옮기고 새로 시작(4절) | 끔 |
| `--keep-intermediates` | `run`의 중간 파일: `audit`, `minimal`, `all`(5.3절) | `audit` |
| `--config` | 사용자 설정 파일(TOML) | 없음 |
| `--set KEY=VALUE` | 설정 하나(여러 번 가능) | - |
| `--resources` | 자원 폴더 | `$GMA_V2_RESOURCES` |

### 3.2 검체 시트

- UTF-8, tab 구분, 머리줄 1개, 검체마다 한 행, 줄 끝 LF(CRLF는 거부). 열 순서는 자유. 모르는 열과 빈 줄은 거부.
  경로는 모두 절대 경로.
- `sample_id`: 1–64자(영문자, 숫자, `.`, `_`, `-`), 첫 글자는 영문자나 숫자, `..` 없음, 대소문자를 무시해도 겹치지
  않음. 검체 이름은 시트에서만 오고 파일·폴더 이름에서 가져오지 않는다.

| 열 | 시트 | 뜻 |
|---|---|---|
| `sample_id` | 모두 | 모든 출력에 쓰는 검체 이름 |
| `fastq_r1`, `fastq_r2` | `run`(필수), `interpret`·`run --from-bam`(선택) | 원시 read FASTQ(gz). `interpret`과 `run --from-bam`에서는 v1 필터 read가 없을 때만 읽는다(다시 필터, 1.2절) |
| `v1_output_dir` | `interpret`, `run --from-bam`, 일괄 | v1 결과 폴더(`3_fastqc/`, `5_QC/`, `8_Kraken2/` 등이 있는 폴더) |
| `v1_sample_name` | `interpret`, `run --from-bam`, 일괄 | v1이 폴더 안에서 쓴 이름이 `sample_id`와 다를 때 |
| `bam`, `bai` | `run --from-bam`(`bam` 필수), 일괄(선택) | 시작할 BAM, 또는 `4_Aligned_Bams/<s>_dup_removed.bam`을 대신할 BAM과 그 index(기본: BAM 옆) |
| `aliases` | 일괄 | 검체의 다른 ID, `;`로 구분 |
| `status` | 일괄 | 상태 열. 상태가 `hold`인 행이 하나라도 있거나 파일 이름에 `hold`가 든 시트는 통째로 거부 |
| `evidence` | `batch-interpret` | `batch-evidence`가 만든 근거 묶음 |
| `run_id`, `ntc` | `run`, `interpret`, `run --from-bam`(선택) | 시퀀싱 런과 무주형 대조(NTC) 표시(`ntc`: `yes`, `no`, 빈칸). Hyb 런 단위 확인(`run_qc.*`, 기본값 끔)만 읽는다 |

**`interpret`의 다시 필터.** 일부 v1 폴더에 `2_Filtered_Fastq/` read가 없으면 그 검체에 `fastq_r1`·`fastq_r2`를
넣는다. `preflight --for interpret`의 `v1_filtered_fastq` 줄로 확인한다. 설정 `upstream.filtered_fastq_fallback`으로
방법을 고른다: `refilter`(기본, 시트의 원시 read), `bam`(v1 BAM에서 read; v1 BAM이 있는 검체만), `none`(read가 필요한
단계가 멈춤).

### 3.3 출력 폴더

- 엔진은 시작 전에 출력 폴더를 본다.
  - 없거나 비어 있음: 새 실행.
  - 같은 명령, assay, 설정, 입력의 GMA 실행 폴더: 그 자리에서 이어 감(4절).
  - 설정이나 입력이 다른 GMA 실행 폴더: 시작하지 않고 다른 점을 보여 준다(exit code 4). 그래도 이어 가려면
    `--resume`, 새로 시작하려면 `--restart`.
  - 비어 있지 않은데 GMA 실행 폴더가 아님: 쓰지도 옮기지도 않는다(exit code 4, `batch-run`은 2).
- 엔진 소스 트리에서 git이 추적하는 파일이 바뀌어 있으면 거부한다(exit code 9).

### 3.4 예

```bash
# FASTQ에서 Hyb, 동시에 4검체, 검체당 8 thread(합 32 thread)
gmahyb preflight --for run --samplesheet hyb.tsv --outdir OUT
gmahyb run --samplesheet hyb.tsv --outdir OUT --batch HYB01 --jobs 4 --threads 8
gmahyb report --outdir OUT

# 기존 v1 WGS 결과를 재해석
gmawgs interpret --samplesheet v1dirs.tsv --outdir OUT2 --batch WGS01

# load 때문에 thread 상한이 낮아진 붐비는 공용 서버에서
gmawgs run --samplesheet wgs.tsv --outdir OUT3 --jobs 2 --threads 16 --set run.max_threads=32

# 모든 설정과 그 값 보기
gmawgs config show
```

### 3.5 보고서(`report`)

```bash
gmawgs report --outdir <끝난 실행 폴더> [--batch <이름>] [--sample <id>]... [--report-dir <폴더>] \
  [--format both|html|pdf]
```

- 끝난 실행 폴더를 읽어 `<sample>.report.html`과 `<sample>.report.pdf`를 `<outdir>/13_Report/`(또는
  `--report-dir`)에 쓴다. 결과 파일은 바꾸지 않는다.
- `--sample`(여러 번 가능)로 검체를 고른다. 기본은 모든 검체다. `--batch`는 폴더에 일괄 표가 둘 이상일 때만
  필요하다.
- 폴더에 `provenance/run_manifest.json`이 있어야 한다. `batch-run`은 chunk의 해석층 폴더(`chunks/cNN/interpret`)를
  준다. `batch-run` 맨 위 폴더는 거부한다(exit code 3).
- 내용과 읽는 법: 5.5절.

### 3.6 GMA v1 결과의 일괄 재해석(WGS)

- 일괄 모드는 기존 GMA v1(1.1.6) 결과 폴더를 trimming, Kraken2, 정렬, 변이 호출을 다시 돌리지 않고 한꺼번에
  재해석한다. TB-GPDB는 이 모드로 구축했다.
- 두 층으로 돈다. 근거층(`batch-evidence`)은 v1 폴더와 BAM을 한 번씩 읽어 검체마다 근거 묶음
  (`evidence/<s>.evidence.tar.gz`)을 하나 쓴다. 해석층(`batch-interpret`)은 근거 묶음만 읽어 판정하므로(BAM과 v1
  폴더를 읽지 않음) 뒤에 근거 묶음에서 판정을 다시 낼 수 있다. `batch-run`은 둘을 함께 한다: 시트를 chunk
  프로세스(`--chunks`)로 나눠 돌리고 일괄 표를 검체 ID 순서로 합친다.

**입력**

- assay: WGS만. `gmahyb`·`gmaamp`는 일괄 명령을 거부한다(exit code 2). Hyb·Amp v1 결과는 `interpret`로 재해석한다.
- 시트: `sample_id`, `v1_output_dir` [, `v1_sample_name`, `bam`, `bai`, `aliases`, `status`](3.2절). v1 출력 폴더
  하나에 검체가 여럿 있을 수 있다. `v1_sample_name`(기본 `sample_id`)은 v1이 그 폴더 안에서 쓴 이름이다.
- v1 폴더에서 읽는 파일(`<s>` = v1 검체 이름):

| 파일 | 필요한 경우 |
|---|---|
| `3_fastqc/<s>_R1_fastqc/fastqc_data.txt`와 `<s>_R2_fastqc/fastqc_data.txt`(또는 `<s>_1_fastqc`, `<s>_2_fastqc`) | 모든 검체 |
| `3_fastqc/<s>_Filtered_R1_fastqc/fastqc_data.txt`와 `<s>_Filtered_R2_fastqc/fastqc_data.txt` | 모든 검체 |
| `8_Kraken2/<s>.S.braken`(Bracken), v1 Bracken이 실패한 검체는 `8_Kraken2/<s>.kreport` | 모든 검체 |
| `4_Aligned_Bams/<s>_dup_removed.bam`과 `.bai`(또는 시트의 `bam`, `bai`) | MTBC 관문을 통과한 검체 |
| `5_QC/<s>_dup_removed.whole.stats`, `<s>.depth.average`, `<s>.MAPQ`, `<s>.depth.001X`, `<s>.depth.050X`, `<s>.depth.100X` | MTBC 관문을 통과한 검체 |
| `6_Variant_Call/<s>_filtered.vcf` | MTBC 관문을 통과한 검체 |
| `7_spoligotyping/<s>.spologityping.out` | `Spoligotype`(파일이 없으면 `-`) |
| `1_fastq_validate/<s>_R1.log`, `<s>_R2.log`; `2_Filtered_Fastq/<s>_Filtered_R1.fastq.gz`, `_R2.fastq.gz`; `4_Aligned_Bams/<s>_dup_removed.out` | 있으면 read·base 수와 중복 값(없으면 `N/A`, 사유는 `na_reasons`) |

- 필수 옵션: `--exclusion-dir`와 `--exclusion-list-version`(`SHA256SUMS`와 거기 적힌 ID 파일이 든 폴더. 판본은
  `SHA256SUMS`의 SHA-256), `--hold-sheet`와 `--hold-sheet-sha256`(여러 번 가능). `sample_id`나 alias가 제외 목록이나
  hold 시트에 있는 검체가 있으면 출력을 만들기 전에 거부하고, 파일 이름에 `hold`가 든 시트도 거부한다. 자기 목록이
  없으면, 어느 검체와도 같지 않은 자리표시 ID 하나를 넣은 목록(대소문자 무시로 비교)과 머리줄만 있는 hold 시트를 준다:

```bash
mkdir excl && printf 'id\nNO_EXCLUSIONS\n' > excl/ids.tsv
(cd excl && sha256sum ids.tsv > SHA256SUMS)
printf 'sample_id\n' > no_hold.tsv
gmawgs batch-run --samplesheet sheet.tsv --outdir OUT --chunks 4 --jobs 2 \
  --exclusion-dir excl --exclusion-list-version "$(sha256sum excl/SHA256SUMS | cut -d' ' -f1)" \
  --hold-sheet no_hold.tsv --hold-sheet-sha256 "$(sha256sum no_hold.tsv | cut -d' ' -f1)"
```

- 선택 옵션: `--upstream-sheet` / `--upstream-sheet-sha256`과 `--dry-run`(`batch-evidence`, `batch-run`),
  `--chunks`(`batch-run`).

**`interpret`와 다른 점**

| | `interpret` | 일괄 모드 |
|---|---|---|
| assay | WGS, Hyb, Amp(Hyb·Amp는 assay pack이 있을 때) | WGS만 |
| gma_sdb 종 2차 단계 | 켬(gma_sdb가 설치되어 있을 때) | 끔: 종 세부 열은 `N/A`, `Species` 열(Kraken2 / Bracken)은 보고 |
| `Non_default_parameters` | 결과 설정이 기본값과 다를 때만 `yes` | 늘 `yes`(설계상 종 모듈을 끄기 때문. 약제 판정은 기본값; 6.1절) |
| `N/A`인 QC 열 | `Q30_bases_rate_raw`. WGS `Classified_rate`는 Bracken 출력이 없을 때만 값 | 같음(5.6절) |
| 보고서 read 보기 | v1 BAM이 있으면 있음 | 없음(정렬 파일을 남기지 않음) |
| 남는 것 | 실행 폴더 하나 | 검체마다 근거 묶음 하나와 일괄 표 |
| 제외 목록과 hold 시트 | 쓰지 않음 | 필수 |
| 병렬 처리 | 한 프로세스 안의 `--jobs` | `batch-run --chunks`(chunk 프로세스) |

- NTM 유래 대립형질 규칙은 둘 다에서 돈다(v1 Bracken 출력을 읽음).
- **고르는 기준:** 검체가 적으면 `interpret`, 수백 건 이상이면 `batch-run`.

**근거 확인**

- **근거 묶음은 근거층 판본을 따른다.** 해석층은 같은 근거층 판본의 엔진이 만든 묶음만 받는다. 근거층 판본이 다른
  묶음은 거부하므로 `batch-evidence`를 다시 돌린다.
- **설정 대조.** `batch-interpret`는 근거 묶음에 기록된 설정을 자기 설정과 대조하고, 다르면 멈춘다(실행 순서·
  자원 설정과 해석층만 쓰는 설정은 대조하지 않는다). 결과는 출처 열 `Evidence_settings_check`다.
- `--accept-other-engine-evidence`와 `--accept-evidence-settings-differences`는 개발용이다. 일반 분석에는 쓰지
  않는다. 주면 출처 표의 모든 행에 기록된다(`Evidence_engine_check`, `Evidence_settings_check`).

**실행 전 확인**

- `--dry-run`은 검체를 처리하지 않고 시트, 제외 목록, hold 시트, upstream 시트, 경로, v1 입력 파일(Kraken2 / Bracken,
  FastQC)을 확인한다.
- Kraken2 report는 있고 Bracken 출력이 없는 v1 검체는 Kraken2 report로 MTBC 관문을 정한다(출처 열
  `MTBC_gate_source`). 종은 정하지 않는다. Kraken2 출력이 전혀 없는 v1 검체는 입력 확인에서 실패하고, 그러면 그
  실행은 일괄 표를 쓰지 않는다. 이런 검체는 `--dry-run`으로 찾아 시트에서 빼고, FASTQ에서 `run`으로 돌린다.

## 4. 이어 하기와 새로 시작(`--resume`, `--restart`)

- 멈춘 실행(신호, 서버 재시작, 실패한 검체)을 같은 명령으로 다시 주면, 다음이 모두 앞 실행과 같을 때 옵션 없이 같은
  폴더에서 이어 간다: 명령, assay, `--batch`; 시트 파일의 SHA-256; 실행 순서·자원 설정(`--threads`, `--jobs`,
  `run.max_threads`와 6.1절의 키)을 뺀 모든 설정; 자원(`--from-bam`과 `--keep-intermediates` 포함)과 엔진
  fingerprint.
- 하나라도 다르면 시작하지 않고 다른 점을 보여 준다(exit code 4). 그때는:
  - `--resume`: 그래도 이어 간다. 바뀐 설정이나 입력을 쓰는 단계가 다시 돈다.
  - `--restart`: 폴더 이름을 `<outdir>.prev_<UTC 시각>`으로 바꾸고 새 폴더에서 시작한다. 지우는 것은 없다. GMA 실행
    폴더가 아닌 폴더는 옮기지 않는다.
  - 또는 다른 출력 폴더를 준다.
- 단계마다 키(단계 판본, 입력 SHA-256, 설정, 도구 판본, 엔진 fingerprint)가 있다. 키와 기록된 출력 해시가 그대로인
  단계는 건너뛴다. 중간에 멈춘 단계는 처음부터 다시 돈다. 이어 간 실행의 출력은 한 번에 끝낸 실행과 같다.
- 엔진 판본이 바뀌면(새 fingerprint) 옵션 없이 이어 가지 않는다. `--resume`을 주면 모든 단계가 다시 돈다.
- `batch-run`은 같은 규칙으로 chunk마다 이어 간다.

## 5. 출력

### 5.1 폴더 구성(`run`, WGS)

| 위치 | 내용 |
|---|---|
| `<batch>.gDST_summary.tsv` | 요약표: 검체마다 한 행(종, lineage, spoligotype, DR type, QC, 약제별 판정, 메모) |
| `<batch>.drug_calls.tsv` | MTBC 검체마다 21행: 판정, 근거 변이, 메모 |
| `<batch>.variants.tsv` | 판정에 검토한 변이(검체·변이마다), WHO 군과 판정에 썼는지 |
| `<batch>.low_depth_assessability.tsv` | 약제별 깊이 부족 사유 |
| `<batch>.limitations.tsv` | 검체별 종 한계 행(`Sample`, `Topic`, `Limitation`) |
| `<batch>.provenance.tsv` | 검체별 출처(50열): 상류 판본, MTBC 관문 값, 엔진 commit, DB 판본, 해석 모드, 판정 규칙 설정, `Non_default_parameters` |
| `1_fastq_validate/` | FASTQ 확인 |
| `2_Filtered_Fastq/` | trimming한 FASTQ(`audit`이면 지움) |
| `3_fastqc/` | 원시·trimming read의 FastQC |
| `4_Aligned_Bams/` | `<s>_dup_removed.bam`과 index, 중복 통계 |
| `5_QC/` | 깊이, MAPQ, samtools stats, 검체 깊이(`<s>.sample_depth.tsv`), read 통계(`<s>.read_stats.tsv`) |
| `6_Variant_Call/` | 최종 VCF `<s>_filtered.vcf`, 정규화 VCF, 재호출 VCF, 주석 변이 |
| `7_Lineage/`, `7_spoligotyping/` | lineage 판정, SpoTyping 출력(WGS, Hyb) |
| `8_Kraken2/` | Kraken2 / Bracken 출력, MTBC 관문, NTM 비율(`<s>.ntm_fraction.tsv`) |
| `9_Assessability/` | 약제별 판정 가능 여부, 위치별 깊이 |
| `10_Judgement/` | 검체별 약제 판정·변이 표 |
| `11_Species/` | 종 판정 세부, 한계, 종 수준(`<s>.species_levels.tsv`) |
| `12_Coinfection/` | Hyb 혼합 tier 기록(H1 후보만) |
| `13_Report/` | HTML·PDF 보고서, `report`가 씀(5.5절) |
| `intermediates/` | `--keep-intermediates all`일 때 남기는 단계 작업 폴더 |
| `provenance/` | 실행 기록(5.2절) |
| `logs/<s>/` | 단계·도구별 로그 |

- `interpret`, `run --from-bam`, 일괄 모드는 상류 파일을 v1 폴더에서 읽으므로 `1_`–`4_` 폴더와 `7_spoligotyping/`이
  없다(`run --from-bam`은 BAM에서 `5_QC/`와 `6_Variant_Call/`을 쓴다). 예외로, v1 필터 read가 없으면 `interpret`와
  `run --from-bam`이 대신 만든 read를 `2_Filtered_Fastq/`에 쓰고 그 출처를 `<s>.filtered_fastq_source.tsv`에
  적는다(1.2절).
- 일괄 모드 폴더: `evidence/`(근거 묶음, `EVIDENCE_SHEET.tsv`), `12_Evidence/`(풀린 근거, `<s>.breakpoint_reads.tsv`
  포함)와 일괄 표. `batch-run`은 근거 묶음과 chunk별 폴더를 `chunks/cNN/` 아래에 둔다.
- 열의 뜻, 형식, 값 목록: 출력 대응표 r6.15(소스 트리의 `schemas/output_map_r6_15.tsv`). 빈 칸은 없다: `-`는 값
  없음, `N/A`는 해당 없음. 열은 위치가 아니라 이름으로 읽는다.

### 5.2 판본과 출처 기록

| 파일 | 내용 |
|---|---|
| `provenance/run_manifest.json` | 명령, 인자, 엔진(`gma_core_version` = `2.2.1`, `git_commit`, `engine_fingerprint`), `build_status`(`release`), 시트 SHA-256, DB 판본과 manifest 해시(Hyb·Amp는 assay pack도, `resources.assay_pack`), 해석 모드, `non_default_parameters`, `unimplemented_columns`, `not_applicable_columns`, 단계 결과, 시간, 자원 계획(`capacity`, `threads_source` 포함) |
| `provenance/resolved_config.json` | 모든 설정의 값과 출처 층(`assay_default`, `gma_rdb`, `config_file`, `cli`) |
| `provenance/stages/<s>/<stage>.json` | 단계마다: 판본, 키, 입력 SHA-256, 도구 판본, 명령, 출력 SHA-256 |
| `provenance/inputs/` | 읽은 입력 파일(이름, 경로, SHA-256, 크기; `interpret`와 일괄 모드는 v1 파일)과 BAM 머리 `@PG` 기록 |
| `provenance/runs/` | 실행할 때마다(이어 하기 포함) manifest와 설정의 사본 |
| `provenance/cleanup/` | 중간 파일 정책으로 지운 파일(이름, 크기, SHA-256) |
| `provenance/timing.tsv`, `timing_summary.tsv` | 단계 시간과 단계 시작 때 load |

- 소스 트리가 깨끗하지 않았으면 출처 표의 엔진 commit 열이 `<commit>-dirty`다.

### 5.3 중간 파일(`run`)

| 값 | 실행이 성공한 뒤 지우는 것 |
|---|---|
| `audit`(기본) | trimming한 FASTQ, FastQC zip, Kraken2 read 출력, `tmp/` |
| `minimal` | `audit`과 같고 BAM과 index도(`run --from-bam`은 주어진 BAM을 남김) |
| `all` | `tmp/`만. 단계 작업 폴더는 `intermediates/`에 남김 |

- 몇몇 단계(변이 호출, 정렬 QC, spike-in)의 작업 폴더는 그 단계가 끝날 때 지운다(`all`이면 `intermediates/`에
  남김). 변이 호출 작업 폴더의 파일은 `provenance/cleanup/<s>.call_work.tsv`에 기록한다.
- 표의 정리는 모든 검체와 일괄 표가 끝난 뒤 한 번 하고, 먼저 기록한다. 검체 단계가 실패한 실행에서는 이 정리를 하지
  않는다. 엔진은 그 실행에서 만든 파일만 지운다.
- 보고서의 read 보기에는 BAM이 필요하다. `minimal`이면 보고서가 read 보기 없이 만들어진다.

### 5.4 판정 읽는 법

- **R:** WHO 1·2군 변이 또는 기능 상실 결손이 내성을 지지한다. VAF 0.10–0.75 변이는 heteroresistance 근거 기준을
  모두 통과할 때만 R이고, 메모 `Heteroresistance`가 붙는다.
- **S:** 판정 가능한 위치에서 내성 변이를 찾지 못했다. S가 감수성의 증명은 아니다.
- **U:** 불확실. VAF 0.75 이상의 WHO 3군 변이(의미 불확실)이거나, 규칙으로 R에 쓰지 않은 내성 변이다. 메모에 어떤
  규칙인지 적힌다(예: `Possible NTM-derived allele ...`, `Lineage-associated deletion: not used for R`, in-frame
  결손).
- **Not assessable (low depth / not targeted / sample QC failed):** 그 약제를 판정할 수 없었다. 깊이 QC 밖 검체의
  결손은 1.2절을 본다.
- **N/A:** 그 약제나 열이 해당 없다(예: `whov3` 모드의 PAS).
- **DR type**은 WHO 2025 정의를 따른다(예: DS-TB, Hr-TB, RR-TB, MDR-TB, pre-XDR-TB, XDR-TB; 정확한 값은 출력
  대응표). DS-TB나 Hr-TB를 정하는 데 필요한 약제가 판정 불가이면 type은 `Not determined (incomplete)`다. 판정 불가인
  정의 약제는 메모에 적힌다(`DR type incomplete: <drugs> not assessable`).
- **검체 QC와 깊이:** `QC_Status`는 GMA 기준(필터 뒤 Q30 read 비율 80%, 평균 깊이 30, 종 비율 50%)이다.
  `WHO_depth_QC`는 WHO 기준(중앙 깊이 15x, 위치의 95%가 20x 이상)이다. 통과했지만 중앙 깊이가 50x 미만인 WGS 검체에는
  메모 'Sample depth below 50x: minority variants (VAF 0.10) and partial deletions may be missed'가 붙는다.

### 5.5 보고서

- `report`는 검체마다 HTML 보고서(파일 하나로 완결, 네트워크 없이 열림)와 PDF 보고서(A4, 같은 내용에서 대화형 read
  보기만 빠짐)를 쓴다. 같은 폴더에서 다시 만들면 PDF가 byte 단위로 같다. 보고서는 영문이고 RESEARCH USE ONLY 표시가
  있다.
- **머리:** 검체 이름, assay, `Analysis completed` 시각(UTC, 실행이 끝난 시각), 요약 상자. WGS·Amp: 균종(lineage
  포함), 내성 양상(DR type과 내성 약제), 검체 QC와 중앙 깊이, 혼합 감염. Hyb: 최종 동정, MTBC 신호, 검체 QC. 깊이
  경고가 있는 WGS 검체는 머리 아래에 띠가 붙는다.
- **assay별 절:** WGS는 아래 1–5절이다. Hyb는 1 Identification by level, 2 MTBC signal and co-infection이 먼저
  나오므로 아래 절이 3–7절이 된다. Amp는 Method 앞에 5 Amplicon QC(앰플리콘 수, 앰플리콘 중앙 깊이의 중앙값, 20x
  미만 앰플리콘, 통과율, dropout 유전자, dropout 근처 변이, 깊이가 가장 낮은 앰플리콘)가 있고 Method가 6절이다.
  MTBC가 아닌 검체의 보고서에는 요약 원과 약제 표가 없고, 결핵 약제 내성을 보고하지 않는다는 상자와 그 이유가
  나온다.
- **Genotypic drug susceptibility summary:** 약제 17개(RIF, INH, EMB, PZA, LFX, MFX, BDQ, LZD, CFZ, DLM, PMD, AMK,
  KAN, CAP, STM, ETO, CYC)를 원 하나씩 네 상태로 보인다: Resistant, Susceptible(내성 변이 미검출), Uncertain
  significance, Not assessable. heteroresistance는 요약에서 따로 표시하지 않는다.
- **1. Drug resistance (WHO catalogue v3):** 약제마다 한 행, 1차 약제와 2차·신약으로 나누고 판정, 변이와 VAF·깊이,
  WHO 군, 메모를 보인다. PAS는 WHO v3 모드에서 NA다. rifapentine, prothionamide, terizidone은 RIF, ETO, CYC에서
  추론한다(WHO 카탈로그 3판 표 1). kanamycin과 capreomycin은 연구용으로 표시한다. 각주에 판정 규칙이 있다(1·2군 변이와
  LoF 결손 = R, VAF 0.10–0.75는 heteroresistance 기준을 통과할 때만, 부분 결손의 판정 방법).
- **2. Read evidence for resistance variants:** R 판정을 정한 변이와 결손(WHO 1·2군, heteroresistance 포함, LoF 결손)
  주변의 read. 3군 변이는 표에만 나온다. 표적마다 read 쌍 최대 200개를 보이며, 매번 같은 read다. HTML은 대화형 보기
  (igv.js 3.8.10 내장)이고 PDF는 같은 구간의 전체 read 깊이 그림이다. 정렬 파일이 없으면(일괄 모드, v1 BAM이 없는
  `interpret` 폴더, `--keep-intermediates minimal`) 이 절이 비어 있는 이유를 적는다.
- **3. Sample QC:** WGS: 유전체 중앙 깊이, 20x 이상 비율과 WHO 깊이 QC, 깊이 tier. Hyb·Amp: 표적 중앙 깊이, 20x
  이상인 표적 위치 비율, on-target 비율. 공통: Q30 base, 검체 QC, MTBC read와 비율, MTBC detection(관문 값).
- **4. Species and lineage:** 종, lineage(점수와 쓴 marker 수), spoligotype(octal 코드만; Hyb는 Research Use Only;
  Amp는 없음), 혼합 lineage, 대형 결손.
- **5. Method, versions and limitations:** 엔진 판본·commit·fingerprint, DB 판본, 요약 메모, 한계(유전형 예측일 뿐이며
  U와 NA는 표현형 확인 권장, 카탈로그 밖 기전은 검출하지 않음, kanamycin·capreomycin은 연구용). 전체 출처는 실행 폴더의
  `provenance/`에 있다.
- 글꼴(Liberation Sans·Mono, OFL)과 igv.js(MIT)는 엔진 패키지에 들어 있어 따로 설치할 것이 없다.

### 5.6 `N/A`인 열

- QC 열: Amp는 중복 제거를 하지 않아 `Duplicated_reads`와 `Duplication_rate`가 `N/A`다. `interpret`,
  `run --from-bam`, 일괄 모드에서 `Q30_bases_rate_raw`는 `N/A`이고(원시 read를 읽지 않음), WGS의 `Classified_rate`는
  Bracken 출력이 없는 검체에만 값이 있다. 사유는 `5_QC/<s>.read_stats.tsv`의 `na_reasons` 필드에 있다.
- 종 모듈이 꺼졌거나(일괄 모드) gma_sdb가 없으면 종 세부 열은 `N/A`이고 사유와 함께 `not_applicable_columns`에 적힌다.
- Amp의 `Spoligotype`은 늘 `N/A`다.

## 6. 설정

- `<assay> config show`는 모든 설정의 값, 기본값, 출처, 단위, 바꿀 수 있는지(`user_overridable`)를 보인다. 마지막
  줄에 기본값과 다른 설정이 나온다.
- 설정은 `--set KEY=VALUE`나 TOML 파일(`--config`)로 바꾼다. 우선순위: assay 기본값 < gma_rdb < 설정 파일 < 명령줄.
  바꿀 수 없는 키는 거부한다(exit code 2).
- **보고할 결과는 출시 기본값으로 낸다.** 결과에 영향을 주는 설정을 바꾼 결과는 연구용이다. 성능은 기본값으로만
  보였다.
- `<assay> config show --json`은 키 170개 모두를 그 assay의 값으로 보인다.

### 6.1 `Non_default_parameters`

- 결과를 바꿀 수 있는 설정이 기본값과 다르면 출처 표에서 `yes`다. `run_manifest.json`의 `non_default_parameters`는
  실행 순서·자원 키까지 포함해 바뀐 키를 모두 적는다.
- 실행 순서와 자원만 바꾸는 키는 세지 않는다: `run.threads`(`--threads`), `run.jobs`(`--jobs`),
  `run.ani_max_parallel`(`--ani-max-concurrent`), `run.max_threads`, `run.kraken2_max_parallel`,
  `run.memory_limit_gb`, `run.min_free_disk_gb`, `run.spotyping_prefix`, `kraken2.memory_mapping`, `timing.enabled`.
- 일괄 모드에서는 설계상 종 모듈을 끄므로 이 열이 늘 `yes`다. 약제 판정은 기본값을 쓴다.

### 6.2 판정 규칙의 키

| 키 | WGS | Hyb | Amp |
|---|---|---|---|
| `large_deletion.breakpoint_rule` | true | true | false |
| `large_deletion.breakpoint_scope`(`non_r`: 부분 결손 메모가 붙은 R 아닌 모든 행, `not_assessable`: 결손이 판정 불가로 만든 행만) | non_r | non_r | not_assessable |
| `large_deletion.breakpoint_min_reads` / `_window` | 3 / 100 | 3 / 100 | 3 / 100 |
| `large_deletion.lineage_associated_deletions` / `_window` | 7구간 / 50 | 7구간 / 50 | 없음 / 50 |
| `large_deletion.depth_qc_rule` | true | true | false |
| `coinfection.ntm_allele_rule`(`off`, `listed`, `all`, `all_vaf`) | all | all | off |
| `coinfection.ntm_allele_min_fraction` | 0.02 | 0.02 | 0.02 |
| `species.not_in_database_rule` | true | true | false |
| `amp.junction_artefact_action`(`note`, `exclude`; Amp만) / `_max_distance` / `_min_softclip_fraction` | note(효과 없음) | note(효과 없음) | exclude / 20 / 0.8 |
| `upstream.filtered_fastq_fallback`(`refilter`, `bam`, `none`) | refilter | refilter | refilter |

- `run_qc.*` 키(Hyb만: 런 blank와 같은 런 genotype 확인)는 기본값이 끔이다. 켜고 낸 결과는 연구용이다.

### 6.3 그 밖의 주요 키

| group | 주요 키(기본값) | 뜻 |
|---|---|---|
| `qc.*` | `min_coverage_depth`(30), `min_q30_reads_rate_filtered`(80), `min_species_fraction`(50), `who_min_median_depth`(15), `who_min_fraction_ge20x`(0.95), `wgs_depth_warning_median`(WGS 50) | 검체 QC 기준과 WGS 깊이 경고 |
| `interpretation.*` | gma_rdb가 정함: `mode`, `r_vaf_threshold`, `heteroresistance_lower_bound_<assay>`(0.10), `low_depth_min_dp_<assay>` | 판정. 카탈로그 등급과 규칙 표는 바꿀 수 없음 |
| `low_depth.*` | `rule`(`B+`), `lof_gene_max_fraction_below`(0.5) | 깊이 부족 규칙 |
| `lineage.*` | `min_markers_used`, `min_main_score_gap`, `caprae_tie_rule` | lineage 보류 규칙 |
| `species.*` | `enabled`(true), `mtbc_gate_min_fraction`(0.1), `mtbc_gate_min_reads`(assay별), `ani_species_min`(96) | MTBC 관문과 종 |
| `variants.*` | `nearby_merge_max_gap`(10), `nearby_merge_max_span`(30) | 한 대립형질의 가까운 변이를 함께 판정 |
| `upstream.call_*` | `run`의 변이 호출 기준 8개(assay별 v1 값) | `run`만. `interpret`과 일괄 모드는 기본값이 아니면 멈춤(exit code 2) |

**바꿀 수 없는 값:** bwa `mem -K`(결정성 때문에 고정), mpileup 깊이 한도, `large_deletion.min_length`(50)와
`max_depth`(10), assay별 Kraken2 DB, 카탈로그 등급과 규칙 표, 그리고 `config show`가 `user_overridable` = `no`로
보이는 그 밖의 키 모두.

## 7. 자원

### 7.1 thread와 thread 상한

- 실행의 thread 합 = `--jobs` × `--threads`(`batch-run`은 `--chunks` × `--jobs` × `--threads`).
- 상한: `run.max_threads`가 0보다 크면 그 값. 기본값(0)이면 시작 때 계산한다:
  min(floor(0.7 × 논리 CPU), floor(논리 CPU − 1분 load − 0.2 × 논리 CPU)), 최소 1. `preflight`의 `capacity` 줄에
  나온다.
- 검체당 thread(`run.threads`, `--threads`): 기본값(`auto`, 설정 값 0)이면 엔진이 시작 때 min(16, 상한 ÷ (chunks ×
  jobs))(정수 나눗셈), 최소 1을 고르고, 그 값과 출처(`threads_source` `automatic`)를 run manifest에 적는다.
  `batch-run`은 한 번 골라 모든 chunk에 같은 수를 준다. 사용자가 준 수(`threads_source` `user`)는 그대로 쓰고, thread
  합이 상한을 넘을 때만 실행을 거부한다(exit code 2, 쓰는 파일 없음).

| 논리 CPU | 1분 load | 상한 | 자동 thread, 1검체 |
|---|---|---|---|
| 1 | 0 | 1 | 1 |
| 16 | 0 | 11 | 11 |
| 32 | 2 | 22 | 16 |
| 64 | 40 | 11 | 11 |
| 224 | 260 | 1 | 1 |

- 붐비는 공용 서버에서는 자동으로 고른 수가 작을 수 있다. 더 쓰려면 쓰려는 thread 수를 준다: `--set
  run.max_threads=<thread 합>`(`jobs x threads`; `batch-run`은 `chunks x jobs x threads`), 또는 `--config` 파일의
  `[run]` 절에 `max_threads`. 환경 변수는 없으므로 엔진 명령마다 준다(`run`, `interpret`, `preflight`, `batch-*`).
- `run.max_threads`는 결과를 바꾸지 않는다. 실행 순서·자원 키이고 `Non_default_parameters`에 세지 않는다. 상한은 공용 기계를
  지키는 장치이고 큰 값은 그 장치를 끄는 것과 같으므로, 기계가 실제로 내줄 수 있는 값을 고른다.
- 검체당 thread는 결과를 바꾸지 않는다(결정성 확인: 1 × 16과 4 × 4의 판정 파일이 byte 단위로 같음. Hyb·Amp 시험
  검체는 CPU 1개의 1 × 1도 같았고, 시간은 1 × 16의 약 3.5–3.8배였다).
- 엔진은 프로세스가 쓸 수 있는 논리 CPU 수(CPU affinity, `nproc`와 같음. `taskset`으로 준 CPU 묶음을 셈)를 세고,
  `os.cpu_count()`도 기록한다. CPU 묶음 없이 준 container의 CPU 한도는 보지 않는다. 그런 환경에서는 실제로 받은 CPU에
  맞춰 `--threads`(또는 `run.max_threads`)를 정한다.
- 어떤 단계는 `--threads`보다 많은 thread를 쓴다. FastQC는 늘 4개를 쓰고, 정렬과 변이 호출은 여러 프로그램이 pipe로
  동시에 돈다. `--threads 1`에서 가장 많을 때 약 27 thread가 보였다. 이 thread들은 받은 CPU를 나눠 쓰고 결과를 바꾸지
  않는다.
- 한 프로세스의 `--jobs`: Python 부분이 인터프리터 하나를 같이 쓰므로 jobs가 많으면 검체마다 느려질 수 있다. 프로세스
  하나에 `--jobs 4` 이하를 쓰고, 더 필요하면 시트를 나눈다(일괄 모드: `batch-run --chunks`).

### 7.2 메모리, 디스크, 오래 걸리는 단계

- **Kraken2(WGS `run`):** standard index가 약 101 GB다. 기본은 memory mapping으로 읽어 page cache로 프로세스끼리
  공유한다. `run.kraken2_max_parallel`(기본 4)로 동시에 도는 Kraken2 단계 수를 제한한다. memory mapping을 끄면
  `run.memory_limit_gb`(또는 가용 메모리) / 101 GB로 제한된다.
- **WGS 종 ANI:** MTBC가 아닌 검체의 ANI 단계는 최대 약 12 GB를 쓰고 2시간을 넘기도 한다. `--ani-max-concurrent`로
  동시 실행 수를 제한한다.
- **디스크:** `run`은 trimming한 FASTQ와 Kraken2 read 출력을 끝에 한 번 지우므로 실행 중에는 모든 검체의 그 파일이
  남는다
  (WGS 135x: 실행 중 검체당 약 1.0 GB, 정리 뒤 0.28 GB). 시작 때 여유가 `run.min_free_disk_gb`(기본 50)보다 적으면
  시작하지 않는다(exit code 2).
- **일괄 모드 시간:** 검체당 thread 하나로 근거층은 검체당 평균 약 107초(중앙값 약 91초; 그중 read 통계 약 12초),
  해석층은 약 1초 걸린다(출시 기본값, 개발 서버에서 547검체 실측). 큰 실행은 동시 실행 수와 저장소 읽기 속도를 보고 계획한다(3.6절).
- **스크립트:** 여러 실행을 뒤에서 돌리는 스크립트는 실행 프로세스만 기다리고, 끝은 `run_manifest.json`의
  `status`(`completed`, `failed`)로 판단한다.

## 8. exit code

| 코드 | 뜻 |
|---|---|
| 0 | 성공 |
| 1 | 그 밖의 엔진 오류, `batch-run`의 실패한 chunk |
| 2 | 설정이나 시트 오류: thread 상한, 디스크 여유, 바꿀 수 없는 키, `interpret`·일괄 모드의 기본값 아닌 `upstream.call_*`, 제외 목록·hold 시트·upstream 시트의 해시 불일치. `batch-run`은 `batch-run` 폴더가 아닌 비어 있지 않은 폴더, `--resume`과 `--restart`를 함께 준 경우도 |
| 3 | 입력 파일 오류(없음, 형식, 해시 불일치) |
| 4 | 자원이나 실행 전 확인 오류(DB 묶음, 환경 lock, BWA index, 다시 필터할 read 없음 등). 출력 폴더의 설정·입력이 앞 실행과 다름, GMA 실행 폴더가 아닌 비어 있지 않은 폴더, `--resume`과 `--restart`를 함께 줌 |
| 6 | 외부 도구 오류(일괄 단계) |
| 7 | 검체 단계 실패(도구·스키마 오류 포함) |
| 8 | 출력 스키마 오류(일괄 단계) |
| 9 | 엔진 상태 오류(추적 파일 변경) 또는 이 빌드에 없는 기능 |
| 10 | Hyb·Amp: assay pack이 설치되지 않음(`run`, `interpret`, `preflight`. 메시지 `Hyb/Amp assay pack is not installed. Request it via GitHub Issues: https://github.com/IRCGP-Lab/gma/issues (template: Assay pack request).`; 2.4절). pack 파일이 바뀌었으면 exit code 4 |

- 한 검체의 단계가 실패하면 다른 검체는 계속하지만, 그 실행의 일괄 표는 쓰지 않는다. 실패는 `run_manifest.json`과
  `logs/`에 기록된다. 같은 명령을 다시 주면 이어 간다(4절).
- 입력이 없어 실패한 검체는 다시 줘도 같은 자리에서 실패한다. 그 검체를 시트에서 빼고 새 출력 폴더에서 돌린다.

## 9. 알려진 한계

**판정**

- **출시 기본값에서는 런 단위 오염을 확인하지 않는다(세 assay 모두).** 같은 런의 다른 검체가 heteroresistance
  문턱(VAF 0.10) 아래로 섞이면 R이 나오지 않고, Hyb의 MTBC trace tier는 약제를 판정하지 않는다. 다른 MTBC 균주가
  그보다 많이 섞이면 heteroresistance R로 나올 수 있다. 음성 대조와 unique dual index를 쓰고, 예상 밖의 소수 변이 R은
  다시 본다. Hyb에는 런 단위 확인을 위한 연구용 키가 따로 있다(`run_qc.*`, 6.2절).
- **WGS와 Amp에는 MTBC + NTM 혼합 tier가 없다.** MTBC 관문이 locus 근거보다 앞서므로, MTBC로 분류된 read가 관문
  최소값보다 많고 MTBC 비율이 0.10 이상인 NTM 검체는 MTBC로 판정되고 약제를 판정한다. 이런 WGS 검체에서 NTM 비율이
  0.02 이상이면 NTM 유래 대립형질 규칙(1.2절)이 WHO 1·2군 R을 R에 쓰지 않는다. Amp에는 이 규칙이 없다. Hyb는 혼합
  tier로 판정한다.
- **NTM 유래 대립형질 규칙은 보수적이다.** NTM 비율 0.02 이상인 검체에서는 실제 결핵균 내성 변이를 포함해 모든 WHO
  1·2군 R 변이가 U가 된다. Bracken 종 출력(`<s>.S.braken`: `run`은 직접 만들고, `interpret`와 일괄 모드는 v1
  폴더에서 읽음)이 필요하고, 없는 검체는 NTM 비율이 없어 규칙이 적용되지 않는다. Amp는 이 규칙을 쓰지 않는다.
- **결손 절단점:** IS6110 삽입이 있는 접합은 해결하지 않고, 유전자 3′ 끝을 넘는 결손은 frame을 판정하지 않는다.
  절단점으로 R을 내려면 lineage가 결정되어야 하고, WGS는 WHO 깊이 QC를 통과해야 한다.
- **결손 R은 깊이 QC가 필요하다:** 깊이 QC 밖 검체에서는 실제 결손도 R이 아니라 `Not assessable (low depth)`로
  보고된다.
- **Amp 대형 결손**은 판정하지 않는다(`Amplicon dropout` 메모만).
- **기본값이 아닌 변이 호출 기준**(`upstream.call_*`)으로 낸 결과는 검증되지 않았다. `run`에서만 바꿀 수 있다.
- 카탈로그 유전자 밖의 내성 기전은 검출하지 않는다. TB-Profiler는 실행하지 않는다. 그 문헌 변이는 gma_rdb에 들어
  있고 `whov3_tbp_lit` 모드에서 판정한다.

**종(NTM)**

- MAV: *M. avium*과 *M. timonense*를 가르지 못한다. 결과는 `Mycobacterium avium`이다.
- Hyb: *M. fortuitum* group은 대부분 group 수준으로 보고한다. FORT ITS는 판정 불가다(두 rrn 대립형질이 하나의
  consensus로 합쳐짐).
- Amp는 NTM 종 판정에 권하지 않고, *M. abscessus* 아종을 보고하지 않는다.
- locus 근거만으로 낸 종 판정은 ANI 확인이 없다.
- 일부 종은 gma_sdb에 참조 유전체가 하나뿐이다. 그때는 한계 파일에 적힌다(`Single reference genome in gma_sdb for
  <species>`).
- 패널은 *M. abscessus* subsp. *massiliense*의 macrolide 감수성을 추론하지 못한다(erm(41) 미포함).

**spoligotype:** Hyb는 Research Use Only이고, Amp는 SpoTyping을 하지 않는다. 보고서는 octal 코드만 보인다.

**일괄 모드**

- Kraken2 출력이 전혀 없는 v1 검체는 입력 확인에서 실패하고, 그러면 그 실행은 일괄 표를 쓰지 않는다. 이런 검체는
  `--dry-run`으로 찾아 시트에서 빼고, FASTQ에서 `run`으로 돌린다.
- `Q30_bases_rate_raw`는 `N/A`이고, WGS의 `Classified_rate`는 Bracken 출력이 없는 검체에만 값이 있다(5.6절).
- 보고서에 read 보기가 없다(정렬 파일을 남기지 않음).

**보고서:** read 보기에는 정렬 파일이 필요하다(일괄 모드, v1 BAM이 없는 `interpret` 폴더, `--keep-intermediates
minimal` 뒤에는 없음).

**운영**

- Hyb·Amp에는 요청하면 제공하는 assay pack이 필요하다(2.4절).
- 붐비는 공용 서버에서는 자동으로 고른 검체당 thread가 1까지 낮아질 수 있다(7.1절).
