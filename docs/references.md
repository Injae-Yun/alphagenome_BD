# 레퍼런스 조사 (2026-12-15)

- **[미확인]** 표시는 1차 출처를 직접 확인하지 못한 항목이다.

## 1. 선행 연구: 우리 계획과 겹치는 정도

| 연구 | 내용 | 겹침 |
|---|---|---|
| **Choi & Jeong, medRxiv 2026-10** ([링크](https://sciety.org/articles/activity/10.64898/2026.10.07.26364928)) | AD GWAS 75개 구간, 변이 111,446개에 **AlphaGenome Atlas(AG1)** 점수를 적용하고 SuSiE PIP·GTEx QTL과 비교했다. 신호가 약했고(partial ρ=0.018), 세포 유형 라벨은 위치를 맞춘 대조군과 차이가 없었다. 효과 방향 일치는 검증하지 않았다. 관련 코드로 추정: [keras9496/ad-gwas-alphagenome-loci](https://github.com/keras9496/ad-gwas-alphagenome-loci) | **높음 (AD)**. 단, AG2의 세포 해상도는 쓰지 않았다 |
| Drusinsky & Pollard, NeurIPS 2026 워크숍 ([링크](https://neurips.cc/virtual/2026/169405)) | AlphaGenome은 미세매핑된 인과 eQTL 효과를 과소추정한다. 상위 약 0.1% 예측만 신뢰할 수 있다 | 방법론. 우리 결과 해석에 반영해야 한다 |
| [yzhu13/alphagenome-tissue-attribution](https://github.com/yzhu13/alphagenome-tissue-attribution) | 조직 귀속(tissue attribution) 결과가 조직별로 측정된 assay 구성에 따라 편향된다 | **중요한 함정**. 세포 해상도를 주장하려면 이 편향을 통제해야 한다 |
| [LavindaLab/alphagenome-cell-matched-benchmark](https://github.com/LavindaLab/alphagenome-cell-matched-benchmark) | 세포를 맞춘 예측이 전역 AVI 점수보다 Siraj MPRA를 더 잘 맞춘다 | 방법론. 우리 가설을 지지한다 |
| Lakhani…Raj, Knowles, medRxiv 2025 | Enformer·ChromBPNet·DeepSEA 점수와 미세아교세포 주석을 결합해 AD 미세매핑을 개선했다 | 개념은 같지만 AlphaGenome 이전 연구. 넘어야 할 기준선 |
| Jo et al., Cell Rep 2026 [미확인] / [taehojo/rarevariants](https://github.com/taehojo/rarevariants) | AlphaGenome으로 AD 유전자 85개의 희귀 변이를 분석했다 | 중간 (대상이 희귀 변이) |
| AG2 논문 (Gayoso et al., bioRxiv 2026-11) | 세포 상태 조건화를 다루며 뇌질환 내용은 없다 | 낮음 |

**공백 1: PD에 AlphaGenome을 적용한 연구가 없다.** 논문과 GitHub 모두에서 찾지 못했다.

**공백 2: AlphaGenome(특히 AG2)을 AD/PD MPRA나 뇌 세포 eQTL로 평가한 연구가 없다.**

## 2. 비교 모델

| 모델 | 해상도 | 가중치/라이선스 | 4070S 12GB | 용도 |
|---|---|---|---|---|
| **AlphaGenome 2** | 세포 유형·상태 | API 전용 | — | 주 모델 |
| AlphaGenome 1 / Atlas | 조직, 세포주 | 비상업 / Atlas는 조회만 | 1 Mb 입력은 어려움 | 직전 세대 기준선 (Atlas 사용) |
| [Knowles-Lab/alphagenome-brain-multiome](https://huggingface.co/Knowles-Lab/alphagenome-brain-multiome) | 뇌 멀티옴 (미세아교세포, 성상세포, L5_IT 등) | AG 약관 (비상업) | 48GB GPU에서 검증됨. 12GB는 빠듯함 | AG1 뇌 fine-tune 비교군 |
| [Decima](https://github.com/Genentech/decima) | 단일세포 pseudobulk 8,856개 | MIT | 가능할 것으로 봄 [미확인] | 세포별 발현 비교군 |
| [Flashzoi](https://huggingface.co/johahi/flashzoi-replicate-0) / Borzoi | bulk | MIT | 가능 | 표준 기준선 |
| [ChromBPNet](https://github.com/kundajelab/chrombpnet) | 세포 유형별 ATAC | MIT | 매우 가벼움 | 뇌 세포 ATAC 기준선. [Corces 포털](https://vep.corces.gladstone.org/userguide)에 흑질 모델 포함 |
| [CREsted DeepHumanBrain](https://crested.readthedocs.io/en/latest/models/Brain/deephumanbrain.html) | 뇌 세포 76종의 접근성 | [미확인] | 매우 가벼움 | 세포별 enhancer 비교군 |
| [TREDNet-DLPFC](https://zenodo.org/records/17604262) | DLPFC 세포 8종 | CC BY 4.0 | 매우 가벼움 | AD 특화 비교군 |
| Evo 2 1B | 세포 정보 없음 | Apache-2.0 | 가능 | 세포 무관 음성 대조 |

- 다중 모델 점수화 도구: [pinellolab/chorus](https://github.com/pinellolab/chorus)
  - Enformer, Borzoi, ChromBPNet, Sei, AlphaGenome을 하나의 인터페이스로 묶었고 보정된 백분위를 제공한다.
  - 직접 만들지 말고 이 도구를 재사용하는 것을 검토한다.

## 3. 검증 데이터 (정답 세트)

### MPRA
- **Cooper 2022 *Science*** (doi:10.1126/science.abi8654)
  - AD/PSP 변이 5,706개에서 frVar 320개를 찾았고, CRISPRi 후속 실험이 있다.
  - 사용한 세포주는 [미확인].
- **Bond…McAfee 2024 medRxiv**: THP-1 대식세포의 휴지 상태와 염증 상태에서 AD 변이 3,576개를 테스트했다. **GEO GSE273887** (공개).
- **Lee…Raj, Brennand 2025 medRxiv**: HMC3와 iPSC 미세아교세포에서 서열 11,550개를 테스트했다. 두 시스템 사이 emVar 공유는 7%뿐이다. accession은 [미확인].
- **Farrow 2024 *npj PD***: PD 변이 5,254개를 테스트해 allele-specific 변이 27개를 찾았다. HEK293에서만 측정했다. 데이터: [figshare](https://doi.org/10.17608/k6.auckland.24882012.v2)
- Chen…Pfenning 2025 bioRxiv: AD 변이 599개, 면역 상태 4가지, 생쥐 뇌 AAV MPRA. accession은 [미확인].

### CRISPR
- Yang 2023 *Nat Genet*: iPSC 미세아교세포 CRISPRi에서 변이 10개, cCRE 5개, 유전자 14개를 확인했다 (예: INPP5D). 규모는 작지만 인과 라벨이다.
- PD 도파민 뉴런 enhancer를 대상으로 한 CRISPRi 스크린은 찾지 못했다.

### 뇌 세포 eQTL
- **SingleBrain** ([Zenodo 14908182](https://zenodo.org/records/14908182)): Fujita·Mathys·Bryois·Gabitto 메타분석, 공여자 757명, 세포 유형 7종. **공개된 데이터 중 가장 강력하다.**
- Bryois 2022 ([Zenodo 6104982](https://zenodo.org/records/6104982)), MiGA 미세아교세포 ([Zenodo 4118605](https://zenodo.org/records/4118605)), brainSCOPE.
- **Jerber 2021 *Nat Genet***: iPSC 도파민 뉴런 eQTL ([Zenodo 4333872](https://zenodo.org/record/4333872)). **유일한 도파민 뉴런 eQTL**이다.

### 미세매핑
- **Open Targets SuSiE-inf credible set**:
  - Bellenguez 2022 AD: 83개
  - Nalls 2019 PD: 25개
  - API로 받을 수 있다.
- Kim 2024 PD 다조상 연구 (78 locus): 보충자료에 credible set이 있다.

### 비교용 기존 수치
- Sweeney & Kang (혈액·LCL eQTL)
  - 효과 크기 Spearman: AlphaGenome 0.642, Borzoi 0.558, Enformer 0.378
  - credible set 안에서 인과 변이 선택: AlphaGenome 0.715, PIP만 사용 0.561
- Manzo 2025 (MPRA): TREDNet r=0.297, ChromBPNet r=0.289
- Sasse 2023 (ROSMAP): Enformer로 개인 간 발현 차이를 거의 설명하지 못했다 [수치 미확인].
