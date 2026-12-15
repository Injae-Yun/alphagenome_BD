# Lee et al. 2025 미세아교세포 MPRA: Choi & Jeong과 같은 데이터에서 재검증

실행일: 2026-12-15. 스크립트: `mpra_lee_prep.py`, `eval_mpra_lee.py`. 수치: `results/mpra_lee2025_auroc.csv`.
데이터: [RajLabMSSM/AD_MPRA](https://github.com/RajLabMSSM/AD_MPRA) (Lee, Ravi … Raj, Brennand, medRxiv 2025-10). HMC3와 iPSC 유래 미세아교세포(iMGL)에서 AD 미세매핑 변이 약 11,500개의 allelic activity.

## 왜 이 검증을 했나

`docs/04`에서 Bond 2024 THP-1 MPRA로 AG1 접근성 점수가 AUROC 0.77~0.81을 얻었다. 그런데 Choi & Jeong 2026은 **이미 MPRA 비교를 했고**, Lee et al. 데이터에서 발현 점수가 HMC3 0.64, iMGL 0.48이라고 보고했다. 우리 결과가 "개선"인지 확인하려면 같은 데이터에 접근성 점수와 AG2를 걸어야 한다.

## 데이터 처리
- 두 세포 테이블(rsID, hg38 좌표, effect/non-effect allele, REF_match, FDR, logFC, CRS 활성 여부). 변이 하나에 올리고가 여럿이면 FDR이 가장 작은 것을 쓴다.
- allele 방향: `REF_match == TRUE`이면 non-effect allele이 참조. 11,163개 전부 Ensembl hg38 참조 염기와 대조했고 2개만 어긋나 제외했다(`src/agbd/refbase.py`).
- emVar = CRS 활성 & FDR < 0.05. HMC3 1,177개, iMGL 2,003개, 공유 210개(7%, 논문과 일치).
- 비활성 element는 allelic skew를 보일 수 없으므로 주 분석은 **활성 element 안에서** emVar vs 비emVar.

## 결과 1: AG1 Atlas, 전체 변이

| 세포 | 비교 | n | emVar | ATAC | DNase | CAGE | RNA(발현) | AVI | TSS 거리 |
|---|---|---|---|---|---|---|---|---|---|
| HMC3 | 활성 element 안 | 3,785 | 1,177 | 0.57 | 0.56 | 0.57 | 0.56 | 0.55 | 0.53 |
| HMC3 | 전체 (비활성 포함) | 11,127 | 1,177 | 0.65 | 0.63 | | 0.65 | | |
| iMGL | 활성 element 안 | 9,154 | 2,002 | 0.51 | 0.51 | 0.51 | 0.51 | 0.52 | 0.51 |
| iMGL | 전체 | 11,161 | 2,003 | 0.51 | 0.51 | | 0.49 | | |
| iMGL | 엄격 emVar (FDR<0.01, \|skew\| 상위 10%) | 9,154 | 682 | 0.48 | 0.49 | | | | |

- Choi & Jeong의 수치(HMC3 0.64, iMGL 0.48)가 재현된다. 그들의 비교는 비활성 element를 포함한 것으로 보인다.
- **접근성 점수로 바꿔도 iMGL은 0.5다.** 어떤 점수, 어떤 emVar 정의로도 다르지 않다.
- HMC3의 0.65는 절반쯤 "element가 활성인가"를 맞히는 것이다(활성 vs 비활성 AUROC 0.64). 활성 element 안으로 들어가면 0.57로 내려간다.

## 결과 2: AG2 vs AG1, 같은 변이 (iMGL emVar 150 + iMGL 대조 150)

AG2는 DLPFC 미세아교세포·간세포 조건, 584건 호출.

| 라벨 | n (emVar) | 최고 점수 | AUROC (95% CI) | AG2 scATAC 미세아교세포 | AG2 미세아교세포 − 간세포 (scATAC / sc발현) |
|---|---|---|---|---|---|
| iMGL | 300 (150) | AG2 sc발현 미세아교세포 − 간 | 0.56 (0.49–0.62) | 0.52 | 0.52 / 0.56 |
| HMC3 (같은 변이 중 활성) | 98 (39) | AG2 scATAC 미세아교세포 − 간 | 0.61 (0.49–0.73) | 0.61 | 0.61 / 0.44 |

- iMGL: AG2 19개 점수와 AG1 7개 점수 전부 0.45~0.56. **AG2의 세포 조건도 iMGL emVar를 가려내지 못한다.**
- HMC3 소표본: AG2 scATAC 미세아교세포 0.61 vs AG1 bulk 0.50. 방향은 흥미롭지만 n=98, CI가 0.5를 포함한다.

## Bond(THP-1)와 Lee(미세아교세포)는 왜 다른가

| | Bond 2024 THP-1 | Lee 2025 iMGL |
|---|---|---|
| 테스트 변이 | 3,475 | 11,161 |
| emVar 비율 | 1.5% (53) | 18% (2,003) |
| 활성 element 비율 | — | 82% |
| ATAC 점수 중앙값, emVar vs 비emVar | 0.99 vs 0.92 | 0.941 vs 0.939 |
| 접근성 점수 AUROC | 0.77 (활성 상위 10%만 봐도 0.81) | 0.51 |

- Bond 라이브러리는 LD 이웃까지 넓게 포함해 "조절 element 밖" 변이가 많다. 모델은 그 대비를 잘 본다. 다만 활성 상위 10%로 좁혀도 0.81이므로 Bond에서는 allelic 효과 자체도 어느 정도 잡는다.
- Lee 라이브러리는 미세매핑·caQTL로 걸러진 변이라 거의 전부 조절 영역 안이다. 그 안에서 "어느 allele이 더 센가"는 AG1도 AG2도 못 맞힌다.
- iMGL emVar가 18%인데 HMC3와 공유는 7%뿐이라는 점은 iMGL 라벨 자체의 노이즈 가능성도 남긴다. 어느 쪽이든 우리가 쓸 수 있는 가장 미세아교세포에 가까운 정답에서 신호가 없다.

## 결론 (docs/04의 주장을 고쳐 쓴다)
1. "AG1이 MPRA에서 작동한다"는 **"Bond THP-1 MPRA에서는 작동하고, Lee 미세아교세포 MPRA에서는 작동하지 않는다"**가 정확하다. Choi & Jeong의 "일관된 미세아교세포 검증이 안 된다"는 결론은 접근성 점수로 바꿔도 유지된다.
2. 우리가 새로 보탠 것은 두 가지다. (a) 같은 Lee 데이터에 접근성 점수와 AG2 세포 조건을 걸어도 결과가 같다는 것. (b) MPRA 라이브러리 구성(대조군이 조절 영역 밖이냐 안이냐)이 AUROC를 0.5에서 0.8까지 바꾼다는 것.
3. AG2의 세포 해상도는 PIP 정답, THP-1 MPRA, 미세아교세포 MPRA 어디에서도 AG1 bulk 대비 추가 정보를 주지 않았다. HMC3 소표본의 0.61 vs 0.50만이 유일한 긍정 방향 신호이고, 유의하지 않다.

## 다음 단계
- 내인성 정답: SingleBrain 세포별 eQTL(Tier 3). MPRA의 에피솜 한계를 피하는 유일한 공개 데이터.
- HMC3 쪽 AG2 scATAC 0.61을 전체 HMC3 emVar(1,177)로 확장해 확인. 약 500건 추가 호출이면 CI가 좁아진다.
- 효과 방향(부호) 평가: Lee는 변이 수가 많아 방향 일치율을 볼 수 있다. 부호 있는 AG2 피처가 필요하다.
