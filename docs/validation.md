# 검증 전략: AD/PD 변이 × 뇌 세포 유형

## 연구 질문 (초안)

> 알츠하이머(AD)·파킨슨(PD) GWAS 위험 변이 중, AlphaGenome 2가 **"어느 뇌 세포 유형에서, 어떤 유전자를, 어느 방향으로"** 바꾼다고 예측하는가? 그리고 그 예측은 독립적인 실험 데이터와 얼마나 맞는가?

## 핵심 원칙

AG2는 **참조 유전체의 신호 트랙**(발현, 크로마틴 등)으로 학습했다. 개인 간 변이 효과 자체를 정답으로 학습하지 않았다. 따라서 "변이 → 효과" 측정 데이터(eQTL, MPRA, CRISPR)와 비교하면 사실상 **zero-shot 검증**이 된다.

단, 아래 사항은 확인해야 한다.
- AG2 학습 데이터에 같은 코호트의 snRNA-seq(예: ROSMAP)가 참조 트랙으로 들어갔는지 확인한다. 들어갔다면 리크(leakage) 위험을 README에 명시한다.
- 블로그·논문에서 이미 다룬 locus는 "재현"으로 분류하고, 새 발견과 구분한다.

## 3단계 검증

### Tier 1: 양성 대조군 (문헌에서 메커니즘이 실험으로 밝혀진 변이)
목적은 모델과 파이프라인이 정상 작동하는지 확인하는 것(sanity check).

| 질환 | 변이 / locus | 알려진 메커니즘 | 출처 |
|---|---|---|---|
| AD | BIN1 (rs6733839 부근) | 미세아교세포 특이 enhancer | Nott et al. 2019 *Science* |
| PD | SNCA rs356168 | 신경세포 distal enhancer → SNCA 발현↑ | Soldner et al. 2016 *Nature* |
| AD | APOE locus (Fujita 2024) | 미세아교세포에서만 APOE 발현↑ | Fujita et al. 2024 *Nat Genet* |

- 기대 결과: 해당 세포 조건에서 올바른 유전자와 방향이 나온다.
- 음성 대조: 같은 변이를 무관한 세포(예: 간세포)에서 점수화했을 때 신호가 약해야 한다.

### Tier 2: 대규모 MPRA (변이 단위의 실험 측정값)
- **Cooper et al. 2022 *Science*** (doi:10.1126/science.abi8654)
  - AD/PSP GWAS 변이 5,706개를 MPRA로 테스트해 기능 변이(frVar) 320개를 찾았다.
  - 그중 19개는 iPSC 유래 신경세포·미세아교세포·성상세포에서 CRISPR로 검증됐다.
- PD MPRA (*npj Parkinson's Disease*, 변이 5,254개). 저자와 세포주는 확인이 필요하다.
- 평가 지표:
  - frVar와 비기능 변이 판별: AUROC/AUPRC
  - 효과 방향 일치율: MPRA 활성 증감 vs AG2 예측 증감
- 한계: MPRA는 에피솜 환경이고 특정 세포주에서 측정한 값이다. 염색질 맥락이 없으므로 완벽한 정답은 아니다.

### Tier 3: 뇌 세포 유형별 eQTL (집단 수준 증거)
- **Bryois et al. 2022 *Nat Neurosci***
  - 8개 뇌 세포 유형의 cis-eQTL, 192명
  - 요약 통계: Zenodo 6104982
- **Fujita et al. 2024 *Nat Genet***
  - ROSMAP 424명, 세포 아형 수준 eQTL
  - Synapse에서 데이터 접근 신청 필요
- 평가 방법:
  - 미세매핑 PIP가 높은 eQTL 변이와, 거리·MAF를 맞춘 비인과 변이를 비교해 판별 성능을 본다.
  - 효과 방향 일치율을 계산한다. AG2 TenK10K 결과(43%)와 비교할 수 있다.
  - 세포 유형 특이성: eQTL이 미세아교세포에만 있으면 AG2도 미세아교세포 조건에서 가장 크게 나와야 한다.

## 비교 기준선 (baseline)
기준선과 비교하지 않으면 숫자의 의미가 없다.
1. TSS까지의 거리 (가장 단순한 기준선)
2. AlphaGenome 1 / Atlas AVI 점수
3. (선택) CADD, Enformer, Borzoi

## 세포 조건
- 먼저 `supported_conditions()`로 뇌 관련 카탈로그를 확인한다. 대상은 미세아교세포, 흥분성/억제성 뉴런, 성상세포, 희소돌기아교세포, OPC다.
- **도파민 뉴런(PD의 핵심 세포)이 카탈로그에 없으면** 흑질 snRNA-seq(예: Kamath et al. 2022)에서 세포를 뽑아 `cell_conditioning`으로 직접 지정한다. 이것이 AG2의 차별점을 보여주는 포인트다.

## 범위와 쿼터
- 쿼터 제약(수천 건 규모)을 고려해 범위를 정한다.
  - 질환별로 미세매핑된 credible set 변이 수백 개
  - 세포 조건 5~6개
  - 합계 수천 건
- 결과는 로컬에 캐싱해서 재호출을 피한다.

## 확인 필요 (TODO)
- [x] AG2 학습 데이터에 ROSMAP 및 Bryois 원자료가 포함됐는지 (parquet 트랙 메타데이터 `paper_doi` 직접 확인) → ROSMAP·Bryois는 미포함. 단 DLPFC 미세아교·희소돌기 실측 트랙은 SEA-AD(`10.1038/s41593-024-01774-5`), 성상·글루탐산 뉴런은 발달기 피질(`10.1126/sciadv.adg3754`), 중뇌 도파민 뉴런은 태아 1삼분기 뇌(`10.1038/s41586-024-07234-1`)에서 유래 (`docs/07_singlebrain_eqtl.md` 참조)
- [x] AG2 카탈로그의 뇌 세포 조건 목록 → DLPFC·중뇌 등 121개, 중뇌 도파민 뉴런(`UBERON:0001891_CL:0000700`) 포함
- [x] Cooper 2022 보충자료에서 변이별 MPRA 효과 크기를 받을 수 있는지 → HEK293T MPRA 효과 크기 + iPSC 세포별 CRISPRi 검증 변이들을 Tier 1 Grade C(`docs/06_positive_controls.md`)에 통합 완료
- [ ] PD MPRA(Farrow 2024 HEK293 figshare) 추가 평가 여부
- [ ] AlphaGenome 약관에서 원시 예측 결과 공개가 허용되는지 (`data/cache/`, `data/results/`는 계속 로컬 전용 유지)
