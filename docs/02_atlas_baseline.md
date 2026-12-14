# AG1 (Atlas) 기준선: Choi & Jeong 2026 재현 (2026-12-15)

## 데이터
- **Credible set**: Open Targets Platform, SuSiE-inf (`scripts/fetch_credible_sets.py`)
  - AD: Bellenguez 2022 (GCST90027158), locus 83개, 변이 3,317개
  - PD: Nalls 2019 (GCST009325), locus 25개, 변이 920개
  - 중복을 뺀 SNV 3,407개를 사용했다. indel 283개는 Atlas가 지원하지 않아 제외했다.
- **점수**: AlphaGenome Atlas(AG1)의 트랙별 quantile에서 절댓값이 가장 큰 값을 썼다. 전체 트랙 기준과 뇌 트랙 기준을 따로 계산했고, AVI quantile도 함께 썼다 (`scripts/atlas_scores.py`).
- **평가**: 모두 locus 안에서 순위를 매겨 계산했다 (`src/agbd/evaluate.py`, `scripts/eval_atlas_baseline.py`).
  - `rank_rho`: locus 내 점수 순위와 PIP 순위의 Spearman 상관
  - `auroc_hi_vs_lo`: PIP ≥ 0.5 변이와 PIP < 0.01 변이를 구분하는 AUROC. 95% CI는 locus 단위 bootstrap으로 구했다.

## 결과 (요약: `results/atlas_baseline_metrics.csv`)

| 질환 | 점수 | rank ρ | AUROC (95% CI) | 고PIP / 저PIP 변이 수 |
|---|---|---|---|---|
| AD | DNase max | 0.026 | 0.76 (0.59–0.92) | 14 / 2,469 |
| AD | RNA-seq max | −0.098 | 0.77 (0.62–0.88) | 14 / 2,469 |
| AD | AVI | 0.059 | 0.65 (0.51–0.80) | 14 / 2,469 |
| PD | DNase max | 0.046 | 0.78 (0.64–0.93) | 6 / 725 |
| PD | RNA-seq max | 0.008 | 0.70 (0.47–0.92) | 6 / 725 |
| PD | AVI | −0.019 | 0.67 (0.50–0.86) | 6 / 725 |

- 변이가 2,537개인 MAPT 거대 locus를 빼도 결과는 거의 변하지 않았다.

## 해석
1. **순위 상관은 0에 가깝다.** Choi & Jeong(partial ρ=0.018)의 null 결과가 재현된다.
2. **양극단 대비는 무작위보다 낫다.** AUROC가 약 0.75다. 다만 고PIP 변이가 AD 14개, PD 6개뿐이라 신뢰구간이 넓다. 이 패턴은 "상위 극단만 신뢰할 수 있다"는 Drusinsky & Pollard의 관찰과 맞는다.
3. **뇌 트랙으로 제한해도 일관된 개선이 없다.** AG1의 뇌 트랙은 조직(bulk) 단위라 세포 유형을 구분하지 못한다. 이것이 AG2로 검증할 가설이다.

## 아직 통제하지 않은 교란 요인 (다음 단계)
- **TSS 거리 기준선**: 고PIP 변이가 유전자에 더 가까울 뿐일 수 있다.
- **코딩 변이**: 고PIP 변이 중 missense 변이(예: APOE 영역)를 분리해서 봐야 한다.
- **LD**: SuSiE PIP와 모델 점수가 같은 LD 구조를 공유하지는 않지만, 동률이나 근접 변이 처리 방식은 점검해야 한다.
