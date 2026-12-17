# Tier 1 재구축: 기능이 확정된 조절 변이 32개를 양성 대조로

실행일: 2026-12-16. 스크립트: `build_positive_controls.py`(문헌 표 → 좌표·allele 해석), `run_ag2_queue.py --variants data/positive_controls.csv`, `atlas_scores.py`, `eval_positive_controls.py`.
입력: `data/positive_controls_literature.csv`(손으로 큐레이션), 출력: `data/positive_controls.csv`, `results/poscon_*.csv`.

## 왜 다시 세웠나

`docs/03`~`05`까지 정답은 세 번 바뀌었다(PIP → THP-1 MPRA → 미세아교세포 MPRA). 공통 문제는 **정답 자체가 불확실**하다는 것이다. PIP는 통계적 사후확률이고, MPRA는 염색질 맥락 밖의 200 bp 리포터다. 모델이 못 맞힌 건지 정답이 틀린 건지 구분이 안 된다.

목적을 다시 고정했다. **질문 A: AG1/AG2를 도구로 썼을 때 알려진 인과 변이를 골라내고, 올바른 유전자와 세포를 가리키는가.** 이 질문의 최소 조건은 기능 실험으로 확정된 변이에서 모델이 작동하는 것이다. 기존 Tier 1(`docs/tier1_results.md`)은 변이 2개에 배경 분포가 없어 "+0.19가 큰가"에 답할 수 없었다.

## 양성 대조 선정 기준

문헌 검색은 서브에이전트가 PubMed·Consensus·bioRxiv 전문을 읽어 모았고, 핵심 주장은 초록을 직접 대조해 확인했다. 기준:

- 비코딩 SNV. 코딩·스플라이싱(CD33 rs12459419), 구조변이(MAPT 역위), 3'UTR miRNA 변이(SPI1 rs1057233), 하플로타입 단위 실험(TSPAN14 rs7080009 3개)은 제외.
- **allele 수준의 직접 실험**: 대립유전자별 리포터, SNP 자체의 isogenic 편집(prime/base/Cas9), allele 특이적 TF 결합 + 발현 변화, 또는 질병 세포의 요소 수준 CRISPR 극성 + 동일 세포계열 내인성 caQTL/eQTL 수렴. GWAS 연관·eQTL colocalization 단독으로는 불가.
- 표적 유전자와 **방향**이 명시돼 있을 것.

### 방향성(부호) 판정 기준: 4단계 증거 위계와 민감도 플래그

초기 표에서는 서로 다른 변이·세포·실험법(내인성 염색질 vs 200 bp 에피솜 리포터)을 같은 층위에서 비교하면서, 내인성 근거가 있는 변이(`BIN1 rs6733839`)는 에피솜 MPRA 불일치를 이유로 비우고 반대로 비뇌세포(HEK293T) 리포터 단독 근거인 변이(`BIN1 rs13025717`)는 방향을 채택하는 이중 잣대가 있었다. 이를 해소하기 위해 세 가지 원칙과 4단계 등급(`direction_grade`)을 고정했다.

1. **판정 단위는 유전자(locus)가 아니라 `(변이 rsID × 표적 유전자/isoform × 세포 유형)`** 이다. 같은 유전자 안의 별개 조절요소(`SNCA`의 `rs356168` vs `rs356182`, `BIN1`의 `rs6733839` vs `rs4663105` vs 상류 3-bp 삽입 `rs59335482`)는 독립적으로 판정한다.
2. **내인성 염색질 맥락이 에피솜 리포터보다 우선한다.** 1 Mb 염색질 맥락을 예측하는 모델을 검증할 때, 실제 질병 관련 세포의 내인성 크로마틴 증거(등유전자 편집, 세포 특이 caQTL/allelic imbalance/eQTL + CRISPR 요소 결실 극성)가 한 방향으로 수렴하면 200 bp 플라스미드 MPRA의 무효과나 조직 간 흔들림보다 상위 근거로 둔다.
3. **비뇌세포(HEK293T·K562) 에피솜 리포터 부호는 주 검정에서 분리(층화)한다.**

| 등급 | 정의 | 방향 검정 처리 | 수 |
|---|---|---|---|
| **Grade A** | 질병 관련 세포계열에서 **단일 SNP 등유전자 편집**(prime/base/Cas9 allelic series·allele 결실)으로 내인성 발현 또는 접근성 방향 직접 측정 | **주 방향 검정** | 6 |
| **Grade B** | 단일 염기 편집은 없으나, **질병 관련 세포의 요소 수준 CRISPR(결실/CRISPRi) 극성 + 동일 세포계열 내인성 caQTL·ASE·eQTL·TF 섭동/리포터** 방향이 논리적으로 수렴 | **주 방향 검정** | 4 |
| **Grade C** | 표적·세포는 문헌/CRISPR로 확인됐으나, **allele 부호가 이종 세포주(HEK293T·K562·간암주) 에피솜 리포터에만 의존**하고 표적 계열 실험과 정면충돌하지 않음 | **보조(이종 리포터) 검정** | 19 |
| **Grade D** | 동일 층위 증거 간 충돌, 또는 이종 세포주 리포터 부호가 표적 세포계열 실험·내인성 eQTL과 충돌 | **방향 제외 (`none`)** (S1·S3만 사용) | 3 |

민감도 플래그(`direction_flag`):
- `isoform_or_bulk_disputed` (2개: `SNCA rs356168`, `CLU rs9331888`): 실험이 유전자 총발현이 아니라 특정 isoform(긴 3'UTR 또는 대체 TSS `NM_203339`)만 측정했고 사후 뇌 총발현과 충돌하거나 총발현 효과가 미약한 행. AG2 `GeneMaskLFC`는 총발현을 예측하므로 제외 민감도 분석을 병기한다.
- `weak_reporter_effect` (5개): Cooper 2022 HEK293T MPRA에서 $|\log_2\text{FC}| < 0.25$로 효과 크기가 노이즈 경계인 Grade C 행.
- `cross_assay_conflict` (3개): Grade D 보류 사유.

표는 **위험 대립유전자가 아니라 효과를 측정한 대립유전자(`effect_allele`)** 기준으로 적는다. 벤치마크는 "allele → 분자 효과"를 묻는 것이고, 어느 allele이 질병 위험인지는 출처 정보일 뿐이다(Cooper 2022는 19개 중 16개의 위험 allele을 본문에 적지 않았다). `direction_readout`은 방향을 무엇으로 쟀는지다. `gene_expression`이면 모델의 발현 출력에, `element_activity`(리포터·접근성)면 scATAC 출력에 부호를 대조한다. 효과가 뇌세포가 아닌 세포주(K562, HEK293)에서만 나온 행은 `expected_cell = non_brain`으로 두고 세포 검정에서 뺀다.

### 선정된 32개

| 질병 | rsID | 표적 | 효과 allele → 방향 | 판독 | 등급 (플래그) | 세포 | 근거 | 신뢰 |
|---|---|---|---|---|---|---|---|---|
| PD | rs356168 | SNCA | G ↑ | 발현 | A (`isoform_disputed`) | 뉴런 | Soldner 2016: 인핸서 allelic series 편집 + 긴 3'UTR allele qPCR + EMSA, hESC 뉴런 | high |
| PD | rs356182 | SNCA | G ↓ | 발현 | A (`clean`) | 도파민 뉴런 | Prahl 2023: hemizygous CRISPR 병변 + FOXO3 ChIP, LUHMES | high |
| PD | rs6581593 | LRRK2 | T ↑ | 발현 | B (`clean`) | 미세아교세포 | Langston 2022: CRISPRi 스크린 + iMicroglia 유전형별 LRRK2 발현 | medium |
| PD | rs1465922 | SCARB2 | A ↓ | 발현 | B (`clean`) | 도파민 뉴런 | Gerard 2026 preprint: mDAN 리포터 + 성숙 뉴런 allelic ATAC + NR2C2 KD + 흑질 eQTL | medium |
| PD | rs144814361 | BAG3 | T ↓ | 접근성 | A (`clean`) | 도파민 뉴런 | Gerard 2026 preprint: prime editing 내인성 ATAC 감소 + mDAN 리포터 (내인성 mRNA 불변) | medium |
| AD | rs7922621 | TSPAN14 | A ↓ | 발현 | A (`clean`) | 미세아교세포 | Yang 2023 Nat Genet: SNP prime editing | high |
| AD | rs10792832 | PICALM | G ↓ | 발현 | A (`clean`) | 미세아교세포 | Kozlova 2025 Nature: SNP isogenic 편집 | high |
| AD | rs9331888 | CLU | G ↑ | 발현 | B (`isoform_disputed`) | 뉴런 | Szymanski 2011: 1차 뉴런 allele별 루시퍼레이스 + 뇌 190+115 `NM_203339` isoform qPCR | medium |
| AD | rs636317 | MS4A4E | T ↓ | 발현 | A (`clean`) | 미세아교세포 | Hudgins 2026 preprint T allele CRISPR 결실; Cooper 2022·Chen 2025·Huang 2026 MPRA 일치 | medium |
| AD | rs6733839 | BIN1 | T ↑ | 발현 | B (`clean`) | 미세아교세포 | Nott 2019 인핸서 결실 + PLAC-seq; Young 2021·Kosoy 2022 미세아교세포 내인성 caQTL/eQTL + MEF2 | medium |
| AD | rs667897 | MS4A4E | G ↓ | 접근성 | C (`clean`) | 미세아교세포 | Cooper 2022 HEK293T MPRA (−1.01) + iPSC 미세아교세포 CRISPRi | medium |
| AD | rs3865444 | CD33 | C ↑ | 접근성 | C (`clean`) | non_brain | Amlie-Wolf 2019: K562 루시퍼레이스 | medium |
| AD | rs449647 | APOE | A ↑ | 접근성 | C (`clean`) | non_brain | Geng 2011, Artiga 1998: 프로모터 리포터 (−491) | medium |
| AD | rs11765305 | EPHA1-AS1 | G ↑ | 접근성 | C (`clean`) | non_brain | Amlie-Wolf 2019: K562 루시퍼레이스 | medium |
| AD | rs4663105 | BIN1 | — | 없음 | D (`conflict`) | non_brain | Amlie-Wolf 2019: K562 미약한 감소(p=0.033), SK-N-SH/HEK 무효과 태그 SNP | medium |
| AD | rs6701713 | CR1 | — | 없음 | D (`conflict`) | 미세아교세포 | Cooper 2022: HEK293T MPRA 부호(+1.33)와 본문 CTCF/GTEx 주장이 반대 | medium |
| AD | rs13025717 | BIN1 | — | 없음 | D (`conflict`) | 미세아교세포 | Cooper 2022 HEK293T MPRA(−1.77) vs Bond 2024 골수계 THP-1 MPRA 무효과 충돌 | medium |
| AD | rs10838726 | CELF1 | G ↑ | 접근성 | C (`weak`) | 미세아교세포 | Cooper 2022 (+0.17) | medium |
| AD | rs12223593 | FNBP4 | G ↓ | 접근성 | C (`clean`) | 뉴런 | Cooper 2022 (−0.46) | medium |
| AD | rs36026988 | RIN3 | C ↑ | 접근성 | C (`clean`) | 미세아교세포 | Cooper 2022 (+0.40) | medium |
| AD | rs9935063 | KNOP1 | G ↑ | 접근성 | C (`weak`) | 미세아교세포 | Cooper 2022 (+0.18) | medium |
| AD | rs11646891 | GPRC5B | T ↓ | 접근성 | C (`weak`) | 뉴런 | Cooper 2022 (−0.24) | medium |
| AD | rs10423208 | APOC1 | A ↓ | 접근성 | C (`weak`) | 뉴런 | Cooper 2022 (−0.24) | medium |
| AD | rs117316645 | APOC1 | A ↓ | 접근성 | C (`clean`) | 뉴런 | Cooper 2022 (−0.93) | medium |
| AD | rs9271171 | C4A | T ↓ | 접근성 | C (`clean`) | 성상세포 | Cooper 2022 (−0.35) | medium |
| AD | rs10224310 | EPHA1 | C ↓ | 접근성 | C (`clean`) | 미세아교세포 | Cooper 2022 (−0.35) | medium |
| AD | rs1532277 | CLU | C ↑ | 접근성 | C (`clean`) | 뉴런 | Cooper 2022 (+0.26) | medium |
| PSP | rs111392251 | PLEKHM1 | A ↓ | 접근성 | C (`clean`) | 뉴런 | Cooper 2022 (−0.39) | medium |
| PSP | rs76594404 | MAPT | C ↑ | 접근성 | C (`weak`) | 뉴런 | Cooper 2022 (+0.16) | medium |
| PSP | rs76324150 | MAPT | T ↑ | 접근성 | C (`clean`) | 뉴런 | Cooper 2022 (+0.55) | medium |
| PSP | rs80346216 | MAPT | T ↑ | 접근성 | C (`clean`) | 뉴런 | Cooper 2022 (+0.79) | medium |
| PSP | rs2532404 | KANSL1 | T ↑ | 접근성 | C (`clean`) | 뉴런 | Cooper 2022 (+0.49) | medium |

Cooper 2022(Science)의 방향은 HEK293T MPRA의 alt-vs-ref 부호이고, 세포·표적은 iPSC 뉴런·미세아교세포·성상세포에서의 CRISPRi/결실 검증에서 왔다. CRISPRi는 element를 통째로 끄므로 allele 방향을 주지 않는다. 그래서 자체 충돌이 없는 Cooper 행들은 모두 `Grade C (element_activity)`로 분리했다. PSP 5개는 AD/PD가 아니지만 뉴런 패널의 유일한 강한 양성이라 넣었고, `--disease AD,PD`로 뺄 수 있다.

신뢰 `high`는 **동료 심사를 거친 단일 변이 등유전자 편집 + 표적 유전자 발현**이 있는 4개다(SNCA 2, TSPAN14, PICALM).

### 선정·판정 과정에서 드러난 것

- **SNCA는 변이와 측정 isoform을 함께 특정해야 한다.** rs356168(위험 G → SNCA ↑, Soldner 2016)과 rs356182(위험 G → SNCA ↓, Prahl 2023)는 ~48 kb 떨어진 별개 스위치의 isogenic 편집(둘 다 Grade A)인데 방향이 반대다. 후속 사후 뇌 연구(Glenn 2017)는 총 SNCA mRNA가 G에서 감소해 Prahl과 같은 방향이며, Soldner의 allele 특이 TaqMan 프라이머가 긴 3'UTR isoform만 측정했음을 지적했다. 따라서 rs356168은 Grade A로 유지하되 `isoform_or_bulk_disputed` 플래그를 달았다.
- **BIN1 세 변이는 증거 위계로 정리된다.** (i) **rs6733839**: Nott 2019의 미세아교세포 인핸서 결실(활성 인핸서 확정 + 28 kb PLAC-seq 루프)과 사람 1차 미세아교세포·iPSC 대식세포의 내인성 caQTL/allelic imbalance/eQTL 및 MEF2 모티프 강화(Young 2021, Kosoy 2022 *Nat Genet*)가 모두 위험 T → 접근성·발현 증가(`T ↑`)로 수렴하므로 **Grade B**로 확정했다(200 bp 에피솜 MPRA인 Bond 2024·Chen 2025의 무효과/흔들림은 3D 루프·크로마틴 맥락 부재로 하위 위계). (ii) **rs13025717**: HEK293T(신장 세포주) MPRA(−1.77)만 방향 근거이고 골수계 THP-1 MPRA(Bond 2024)에서는 allelic 차이가 재현되지 않아 **Grade D(`none`)** 로 보류했다. (iii) **rs4663105**: K562 약한 효과(SK-N-SH/HEK 무효과)인 태그 SNP이며, Chapuis 2013의 벌크 뇌 `BIN1 ↑`는 상류 3-bp 삽입(`rs59335482`) 결과라 별개 변이다(**Grade D**).
- **Cooper 2022 본문의 "위험 allele이 발현을 올린다"는 문장 둘(rs636317, rs6701713)은 자기 MPRA 부호와 반대**이고 외부 예측·GTEx를 인용한 것이다. rs636317은 hESC 단핵구 T allele CRISPR 결실(Hudgins 2026)과 독립 MPRA 세 편이 모두 T ↓로 일치해 **Grade A(`T ↓`)** 를 부여했고, rs6701713은 내인성 편집 없이 충돌만 남아 **Grade D(`none`)** 로 비웠다.
- PD는 전 문헌을 뒤져도 5개다. 그중 2개는 preprint.

## 평가 설계

배경 = 캐시에 있는 다른 AD/PD 변이 전부(미세매핑 credible set + MPRA 변이, 337개, 6조건 완비; 전장유전체 비-AD/PD eQTL 패널 `cell_dominant_eqtl` 60개는 제외). 이들 자체가 조절 변이에 농축돼 있으므로 보수적인 기준이다.

- **S1 효과 크기**: 기대 세포에서 max |score|의 배경 백분위. 세포가 없는 행도 비교되도록 뇌 5종 max(`brainmax`)의 백분위도 같이 낸다. AG1 Atlas는 같은 변이에서 credible-set 배경 3,601개 대비 백분위.
- **S2 유전자 + 부호**: 창 안 유전자 중 표적의 |score| 순위(균일 null)와 alt-vs-ref 부호 일치(50% null). 부호는 문헌이 잰 판독에 맞춰 발현 행은 발현 출력, 접근성 행은 scATAC에 댄다. 가까운 유전자일수록 점수가 큰 교란을 보려고 TSS 거리 순위와 변이별로 비교한다. 간세포 조건에서 같은 부호 검정을 음성 대조로 반복한다.
- **S3 세포**: 발현은 표적 유전자, 접근성은 변이 자체에서 뇌 5종 중 기대 세포의 순위. null은 배경 변이에 같은 세포 구성을 무작위 배정한 순열 2,000회. 배경에서 도파민 뉴런이 scATAC 1위인 비율이 36%라 이 보정 없이는 PD 결과가 부풀려진다.

검정력(이항·순열 근사): n=20이면 방향 80% 정확도에서 0.80, 세포 50%(null 20%)에서 0.87. 15개는 부족하다.

## 결과

전체 로그: `results/poscon_eval_all.txt`(32개), `_adpd.txt`(PSP 제외 27개), `_high.txt`(high 4개). 표: `results/poscon_effect_size*.csv`, `poscon_target_gene*.csv`.

### S1. 효과 크기: 두 모델 다 상위 꼬리에 둔다

기대 세포에서 max |score|의 배경 대비 AUROC(= 평균 백분위) 및 중앙값 백분위(n=28, 비뇌세포 행 제외):

| 출력 | AUROC (간세포 대조 AUROC) | 중앙값 백분위 | 배경 90% 초과 비율 | Wilcoxon p |
|---|---|---|---|---|
| AG2 scATAC | 0.78 (**간세포 0.83**) | 0.91 | 0.54 | 9.4e-5 |
| AG2 sc 발현 | 0.72 (간세포 0.72) | 0.86 | 0.43 | 9.0e-4 |
| AG2 bulk RNA | 0.82 (간세포 0.77) | 0.89 | 0.43 | 1.9e-5 |

같은 변이의 AG1 Atlas AUROC / 백분위 중앙값(credible-set 배경 3,595개): AVI `0.76 / 0.89`, RNA `0.81 / 0.93`, CAGE `0.89 / 0.94`, DNase `0.79 / 0.89`, 뇌 DNase `0.77 / 0.83`, ATAC `0.82 / 0.91`. **AUROC와 중앙값 모두 AG1이 AG2와 같거나 높고, 심지어 AG2 `scATAC`의 AUROC는 간세포 음성 대조(0.83)가 표적 뇌세포(0.78)보다 높다.** 즉 원시 효과 크기 변별만으로는 세포 조건부가 아무 이득도 주지 못한다. 양쪽 다 밑으로 떨어지는 변이도 같다: rs356168(SNCA, Soldner)은 발현 백분위 0.08~0.12, rs10838726(CELF1, MPRA log2FC +0.17)은 scATAC 0.17, rs36026988(RIN3)은 sc 발현 0.08.

### S2. 표적 유전자와 방향: 유전자 순위는 거리의 재현, 방향은 내인성 등급(Grade A+B)과 이종 리포터(Grade C)에서 갈린다

- 표적 유전자의 창 내 |score| 순위 백분위 중앙값은 bulk RNA 0.94, sc 발현 0.80(균일 null 0.5, p<0.01). 그러나 **가장 가까운 유전자가 곧 표적인 경우가 31개 중 20개**이고, 모델이 거리 순위보다 표적을 더 잘 올린 변이는 3개(RNA)·2개(sc 발현)뿐이다. 유전자 순위는 모델의 공로가 아니다.
- **층화 방향(부호) 일치율**:

| 층위 | 판독 대조 기준 | 일치 / n (비율) | 단측 이항 p | 비고 |
|---|---|---|---|---|
| **주 검정: Grade A+B 전체** | 논문 측정 판독 (발현 9 + 접근성 1) | **7/10 (0.70)** | 0.17 | RNA·sc 발현 동일; 불일치는 `MS4A4E rs636317`, `BAG3 rs144814361`, 그리고 `SNCA rs356168`(RNA) 또는 `CLU rs9331888`(sc 발현) |
| **주 검정: Grade A+B 발현 행** | `RNA_SEQ` / `SC_GENE_EXPRESSION` | **7/9 (0.78)** | 0.090 | `BIN1 rs6733839`(T ↑: RNA +0.137, sc 발현 +0.186) 복원 포함 |
| **주 검정 민감도: Grade A+B `clean` 발현** | 총발현 기준 (isoform 플래그 2개 제외) | **6/7 (0.86)** | 0.063 | 유일한 발현 부호 불일치는 `MS4A4E rs636317` |
| **주 검정 보조: Grade A+B 국소 크로마틴** | 변이 위치 `SC_ATAC` 부호 | **9/10 (0.90)** | **0.011** | 발현 행 9개는 **9/9 (1.00, p=0.002)** 일치(`rs636317`도 scATAC −0.631로 T ↓ 일치; `BAG3`만 반대) |
| **보조 검정: Grade C (이종 세포주 리포터)** | 변이 위치 `SC_ATAC` 부호 | **12/18 (0.67)** | 0.12 | $\|\log_2\text{FC}\| < 0.25$ 5개 제외 시 **8/13 (0.62, p=0.29)** (`C4A` 창 밖 1개 제외) |

- **해석 포인트 및 사후(post-hoc) 층화 주의점**:
  1. **사후 층화 한계**: `Grade A~D`와 `isoform_or_bulk_disputed` 플래그는 초기 점수를 확인한 뒤 이종 세포주 리포터(HEK293T·K562)와 내인성 근거를 분리하기 위해 사후(post-hoc) 정의됐다(원칙 일관성을 위해 모델이 부호를 맞혔던 `BIN1 rs13025717`도 Grade D로 함께 제외). 논문 측정 판독 기준 **주 검정(7/10 = 0.70, p=0.17)** 과 발현 단독(**7/9 = 0.78, p=0.090**; `clean` **6/7 = 0.86, p=0.063**)은 표본 수가 작고 10개 중 2개가 동일 유전자(`SNCA`)에 속해 **발현 부호만으로는 $\alpha=0.05$ 유의수준에 도달하지 못한다**(보조 검정인 변이 위치 국소 `scATAC` 부호 9/10, p=0.011만 유의).
  2. 특히 `MS4A4E rs636317`은 기전적 분리를 보인다: AG2는 변이 자체의 크로마틴 접근성은 실험과 같은 방향으로 강하게 낮추지만(`scATAC = -0.631`), 유전자 발현은 오히려 증가(`+0.150 / +0.188`, CTCF 결합 소실에 의한 절연체 해제 방향)로 예측한다.
  3. **간세포 음성 대조와의 쌍체 검정(부호 비분리 vs 진폭 유의 감쇠)**: Grade A+B 발현 행(n=9)에서 원시 부호(`np.sign`)만 비교하면 뇌세포 `7/9` vs 간세포 `6/9`(**쌍체 McNemar p=0.50**)로 **부호 자체는 간세포 대조와 구분되지 않는다.** 반면 예측 진폭 중앙값(`|signed|`)은 표적 뇌세포 대비 간세포에서 **`RNA_SEQ` 0.0118 → 0.0028(4.2배 감쇠, 쌍체 Wilcoxon p=0.037)**, **`SC_GENE_EXPRESSION` 0.0234 → 0.0051(4.6배 감쇠, 쌍체 Wilcoxon p=0.027)** 로 유의하게 떨어진다. 즉 Tier 1에서 세포 특이성은 부호가 아니라 **예측 효과 진폭**에서 나타난다.
  4. 두 SNCA 변이: rs356182(Prahl, `clean`)는 부호·세포 모두 맞고 scATAC 백분위 1.00. rs356168(Soldner, `isoform_disputed`)은 발현 효과가 0에 가깝고(`+0.0002 / -0.0003`) scATAC(`-0.023`)만 맞는다. 모델은 총발현 기준 Prahl·Glenn(사람 뇌 eQTL) 쪽에 가깝다.

### S3. 세포 특이성: 발현 출력에서는 작동, 접근성에서는 작동 안 함

기대 세포가 뇌 5종 중 1위인 비율(배경에 같은 세포 구성을 무작위 배정한 null 대비):

| 출력 | n | 1위 비율 | null | 순열 p |
|---|---|---|---|---|
| scATAC(변이 자체, 전체 트랙) | 28 | 0.14 | 0.21 | 0.87 |
| scATAC(변이 자체, `observed` 실측 트랙만) | 28 | 0.18 | 0.22 | 0.76 |
| sc 발현(표적 유전자, 전체 트랙) | 27 | 0.44 | 0.21 | 0.0050 |
| sc 발현(표적 유전자, `observed` 실측 트랙만) | 27 | 0.48 | 0.21 | 0.0020 |
| bulk RNA(표적 유전자) | 27 | 0.41 | 0.21 | 0.0115 |

세포별로 갈린다(sc 발현 전체 / 실측 단독): 미세아교세포 표적 12개 중 8개(0.67, 배경 0.19) / **9개(0.75, 배경 0.22)**, 도파민 뉴런 3/3(배경 0.18~0.19), **글루탐산 뉴런 12개 중 1개(0.08, 배경 0.22~0.24)**. PSP를 빼면 뉴런은 0/7이다. 반면 `scATAC`는 조건당 1개씩 존재하는 실측(`observed`) 트랙만 남겨도 1위 비율이 0.18(null 0.21, p=0.71)에 그치고 배경의 도파민 뉴런 1위 편향(34%)도 유지돼, 접근성 출력의 세포 특이성 부재는 `imputed_supported` 트랙 때문이 아님이 확인됐다.

**S3b 같은-유전자 대조.** 발현 점수는 "세포 C에서 유전자 X의 예측 발현 변화"라서, 미세아교세포에서 주로 발현되는 유전자는 어떤 주변 변이에서든 미세아교세포에서 가장 크게 움직일 수 있다. 같은 창 안의 AD/PD 배경 변이 중 같은 표적 유전자가 점수화된 짝이 있는 **25개**(변이당 중앙값 5개)에서 검증한 결과:
- **`SC_GENE_EXPRESSION`은 기대 세포 1위 11/25(0.44) vs 같은 유전자 배경 변이 0.17(기대 4.3건, 순열 p=0.0005)** 로 강하게 살아남는다(예: `PICALM` 창의 배경 변이 11개 중 미세아교세포 1위는 1개뿐인데 `rs10792832`는 1위).
- 반면 **`RNA_SEQ`는 11/25(0.44) vs 같은 유전자 배경 0.33(순열 p=0.066)** 으로 경계선에 머문다(`RNA_SEQ` 뇌 조건 5트랙이 모두 추정 트랙이라 유전자 고유 발현 프로파일 의존도가 더 높기 때문). 즉 유전자 발현 패턴을 넘어선 엄밀한 변이 특이적 세포 호출은 **`SC_GENE_EXPRESSION`에서 성립**한다.

## 해석

1. **AG2 세포 조건부의 첫 양성 증거.** 미세아교세포·도파민 뉴런 표적에서, 문헌이 지목한 세포가 발현 출력의 1위로 나오는 비율이 배경의 3배이고 같은 유전자의 이웃 변이보다도 높다. 이전 단계들(PIP, MPRA)에서 세포 해상도가 아무것도 더하지 못했던 것과 대조적이다. 차이는 정답의 질이다: 세포가 실험으로 지목된 변이에서만 세포 조건부를 평가할 수 있었다.
2. **접근성 출력에는 세포 신호가 없다(실측 트랙 단독에서도 동일).** scATAC는 효과 크기(S1)는 가장 크지만 세포 1위 비율이 배경 이하다(전체 0.14, 실측 `observed` 단독 0.18 vs null 0.21~0.22). 실측 트랙만 써도 배경에서 도파민 뉴런이 1위인 비율이 34%로 치우친 채 유지되므로, imputation 탓이 아니라 AG2 scATAC 예측 자체가 뇌 세포 간 상대 서열을 구분하지 못한다고 봐야 한다. 반면 sc 발현은 실측 트랙만 쓰면 세포 1위 비율이 0.48(p=0.0020, 미세아교세포 9/12)로 더 또렷해진다.
3. **글루탐산 뉴런은 실패.** 원인 후보: (a) 뉴런 정답이 iPSC 유래 뉴런(Cooper CROP-seq)과 SK-N-SH에서 나왔고 DLPFC 글루탐산 뉴런이 아니다, (b) MAPT·CLU·APOC1은 뇌 전반에서 발현돼 세포 특이성이 애초에 낮다, (c) 패널의 "뉴런"이 글루탐산 뉴런 하나뿐이라 GABA 뉴런 등으로의 오분류를 잡지 못한다. 세포 불일치(iPSC 뉴런 vs 성체 DLPFC)가 가장 큰 것으로 보이며, 이는 정답 쪽 문제다.
4. **효과 크기는 AG1 ≥ AG2이고, 방향 검정은 표본 제약과 사후 층화 한계를 가진다.** 원시 효과 크기(AUROC·중앙값 백분위)는 AG1이 같거나 높다. 사후 층화한 내인성 등급(Grade A+B)에서 국소 접근성 부호(9/10, p=0.011)와 간세포 대비 발현 진폭 감쇠(4.2~4.6배, 쌍체 Wilcoxon p≤0.037)는 유의하지만, 발현 부호 자체는 주 검정(7/10, p=0.17) 및 `clean`(6/7, p=0.063) 모두 소표본이라 단독 확정이 불가하며 간세포 원시 부호(6/9)와도 분리되지 않는다. 이를 사전 설계된 대표본에서 검증하기 위해 Tier 3 성체 뇌 eQTL로 넘어간다.

## 한계

- 32개 중 high는 4개. 21개의 방향은 HEK293T MPRA의 부호라, scATAC 부호 불일치는 모델 오류일 수도 정답(세포주 리포터) 한계일 수도 있다.
- 배경은 미세매핑·MPRA 변이라 조절 기능에 농축돼 있다. 중립 변이 배경이면 S1 백분위는 더 높아질 것이고, S3 null은 거의 그대로일 것이다.
- 양성 대조의 상당수(rs6701713, rs1532277, rs9331888, rs117316645 등)는 credible set으로 이미 캐시에 있던 변이라 배경과 출처가 겹친다. 배경에서는 제외했다.
- 같은-유전자 대조는 짝이 작고(중앙값 5), MS4A4E·TSPAN14·CELF1·RIN3 등 10개는 짝이 없다.
- PSP 5개는 AD/PD 밖이다. 빼도 결론은 같다(`_adpd.txt`: sc 발현 세포 1위 0.50 vs 0.20, p=0.002).

## 다음

- 세포 정답이 성체 뇌에서 나온 변이로 뉴런 행과 방향 검정 표본 수를 동시에 보강: **SingleBrain 성체 뇌 세포별 eQTL(Tier 3)** 이 바로 그 데이터다. S3의 "세포 1위" 검정과 S2의 내인성 발현 부호 검정을 성체 뇌 세포 라벨·효과 부호에 그대로 적용할 수 있다.

문헌 검색 원본 보고서(서브에이전트 출력, 로컬 보관): `data/positive_controls_lit_reports_recovered.md`.
