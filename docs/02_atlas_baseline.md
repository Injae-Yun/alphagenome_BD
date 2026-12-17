# AG1 (Atlas) 기준선: Choi & Jeong 2026 재현 (2026-12-15)

## 데이터
- **Credible set**: Open Targets Platform, SuSiE-inf (`scripts/fetch_credible_sets.py`)
  - AD: Bellenguez 2022 (GCST90027158), credible set 83개, 변이 3,317개
  - PD: Nalls 2019 (GCST009325), credible set 25개, 변이 920개
  - 변이별 consequence(코딩 여부)를 함께 받았다.
  - 중복을 제거한 SNV는 3,407개다. indel 283개는 Atlas가 지원하지 않아 제외했다.
- **AG1 점수**: Atlas에서 트랙별 quantile을 받아, 트랙 전체 중 절댓값 최대치를 썼다. 전체 트랙 기준과 뇌 트랙 기준을 따로 계산했고, AVI quantile도 함께 썼다 (`scripts/atlas_scores.py`).
- **통제 변수**:
  - 가장 가까운 단백질 코딩 TSS까지의 거리 (GENCODE v46)
  - 코딩 변이 제외 (missense·synonymous 등)
  - 무작위 점수 (sanity check)

## ⚠️ 평가 방법을 정정했다
- **처음 쓴 지표**: locus 내 백분위 순위로 고PIP(≥0.5)와 저PIP(<0.01)를 비교하는 AUROC였다. 이 지표는 **편향**되어 있다.
- **원인**:
  - 고PIP 변이와 저PIP 변이가 같은 locus에 함께 있는 경우가 거의 없다 (AD 0개, PD 1개).
  - 고PIP 변이는 변이가 2~3개뿐인 작은 credible set에 몰려 있다. 크기 2인 locus에서는 순위가 0.5 아니면 1.0만 나온다.
  - 그 결과 **무작위 점수도 AUROC가 0.65~0.68**로 나왔다.
- **정정한 방법** (`src/agbd/evaluate.py`):
  1. **top-1 (주 지표)**: 변이가 2~10개인 credible set에서, 점수 1위 변이가 최대 PIP 변이와 일치하는 비율. Sweeney & Kang 2025의 지표와 같아 비교할 수 있다 (AlphaGenome 0.715, 혈액 eQTL 기준).
  2. **AUROC (보조 지표)**: mid-rank로 바꿔 무작위 기대값이 모든 locus에서 0.5가 되게 했다.
  3. 두 지표 모두 **locus 내 순열 null(1,000회)** 로 p값을 계산한다. 무작위 점수가 null에 놓이는 것을 확인했다.

## 결과 (전체 결과는 `results/atlas_baseline_metrics.csv`, 아래는 비코딩 변이)

| 질환 | 점수 | top-1 (무작위 기대값) | p | AUROC | p |
|---|---|---|---|---|---|
| AD (set 26개) | 무작위 | 0.23 (0.27) | 0.73 | 0.43 | 0.77 |
| AD | TSS 근접도 | 0.35 | 0.25 | 0.50 | 0.49 |
| AD | AVI | 0.35 | 0.22 | 0.50 | 0.49 |
| AD | **DNase max (전체 트랙)** | **0.50** | **0.006** | 0.58 | 0.18 |
| AD | DNase max (뇌 트랙) | 0.42 | 0.048 | **0.70** | **0.008** |
| AD | RNA-seq max | 0.31 | 0.41 | 0.56 | 0.25 |
| PD (set 10개) | 모든 점수 | 0.10–0.40 (0.29) | ≥0.26 | 0.31–0.61 | ≥0.13 |

## 해석
1. **Choi & Jeong의 약한 결과가 대부분 재현된다.** (그들은 발현 점수의 PIP 추적을 ρ=0.018, p=0.003으로 보고했다. 완전한 null은 아니다.) AVI, RNA-seq 점수, TSS 거리 기준선 모두 무작위와 구분되지 않는다.
2. **예외는 AD의 크로마틴 접근성(DNase) 점수다.** top-1이 0.50으로, 무작위 기대값 0.27보다 높다(p=0.006). 다만 점수 약 10개를 검정했으므로 다중비교를 고려하면 경계선에 있다. 가설 생성 수준으로만 해석한다.
3. **PD는 credible set이 10개뿐이라 검정력이 부족하다.** 새 PD GWAS(Kim 2024 다조상 연구 등)를 추가해 set 수를 늘리는 방안을 검토한다.
4. **AG1은 Sweeney & Kang의 혈액 기준 수치(0.715)에 한참 못 미친다.** 뇌 질환 GWAS에서는 AG1의 bulk 조직 트랙이 맞는 세포 맥락을 담지 못한다는 가설과 일치한다. 이것을 AG2로 검증한다.

## 다음: AG2 파일럿
- **대상**: top-1을 계산한 credible set의 비코딩 SNV 전부. AD 26개 set·변이 125개, PD 10개 set·변이 45개 (`data/ag2_pilot_variants.csv`).
- **조건**: 뇌 세포 5종과 간세포(음성 대조), 총 6개.
- **호출 규모와 방식**: 총 1,020건. `scripts/run_ag2_queue.py`로 간격을 두고 실행한다.
  - 호출 사이 대기: 3~8초 무작위 (처음 125건은 20~40초로 돌렸다)
  - 한도: 시간당 400건, 하루 3,000건
  - 오류 발생 시 지수 백오프
  - 캐시를 써서 중단 후 재개할 수 있다
