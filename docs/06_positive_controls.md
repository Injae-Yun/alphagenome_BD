# Tier 1 재구축: 기능이 확정된 조절 변이 32개를 양성 대조로

실행일: 2026-12-16. 스크립트: `build_positive_controls.py`(문헌 표 → 좌표·allele 해석), `run_ag2_queue.py --variants data/positive_controls.csv`, `atlas_scores.py`, `eval_positive_controls.py`.
입력: `data/positive_controls_literature.csv`(손으로 큐레이션), 출력: `data/positive_controls.csv`, `results/poscon_*.csv`.

## 왜 다시 세웠나

`docs/03`~`05`까지 정답은 세 번 바뀌었다(PIP → THP-1 MPRA → 미세아교세포 MPRA). 공통 문제는 **정답 자체가 불확실**하다는 것이다. PIP는 통계적 사후확률이고, MPRA는 염색질 맥락 밖의 200 bp 리포터다. 모델이 못 맞힌 건지 정답이 틀린 건지 구분이 안 된다.

목적을 다시 고정했다. **질문 A: AG1/AG2를 도구로 썼을 때 알려진 인과 변이를 골라내고, 올바른 유전자와 세포를 가리키는가.** 이 질문의 최소 조건은 기능 실험으로 확정된 변이에서 모델이 작동하는 것이다. 기존 Tier 1(`docs/tier1_results.md`)은 변이 2개에 배경 분포가 없어 "+0.19가 큰가"에 답할 수 없었다.

## 양성 대조 선정 기준

문헌 검색은 서브에이전트가 PubMed·Consensus·bioRxiv 전문을 읽어 모았고, 핵심 주장은 초록을 직접 대조해 확인했다. 기준:

- 비코딩 SNV. 코딩·스플라이싱(CD33 rs12459419), 구조변이(MAPT 역위), 3'UTR miRNA 변이(SPI1 rs1057233), 하플로타입 단위 실험(TSPAN14 rs7080009 3개)은 제외.
- **allele 수준의 직접 실험**: 대립유전자별 리포터, SNP 자체의 isogenic 편집(prime/base/Cas9), allele 특이적 TF 결합 + 발현 변화. GWAS 연관·eQTL colocalization만으로는 불가.
- 표적 유전자와 **방향**이 명시돼 있을 것. 방향이 문헌 간 충돌하면 방향을 비우고(`none`) 효과 크기·세포 검정에만 쓴다.

표는 **위험 대립유전자가 아니라 효과를 측정한 대립유전자(`effect_allele`)** 기준으로 적는다. 벤치마크는 "allele → 분자 효과"를 묻는 것이고, 어느 allele이 질병 위험인지는 출처 정보일 뿐이다(Cooper 2022는 19개 중 16개의 위험 allele을 본문에 적지 않았다). `direction_readout`은 방향을 무엇으로 쟀는지다. `gene_expression`이면 모델의 발현 출력에, `element_activity`(리포터·접근성)면 scATAC 출력에 부호를 대조한다. 효과가 뇌세포가 아닌 세포주(K562, HEK293)에서만 나온 행은 `expected_cell = non_brain`으로 두고 세포 검정에서 뺀다.

### 선정된 32개

| 질병 | rsID | 표적 | 효과 allele → 방향 | 판독 | 세포 | 근거 | 신뢰 |
|---|---|---|---|---|---|---|---|
| PD | rs356168 | SNCA | G ↑ | 발현 | 뉴런 | Soldner 2016: 인핸서 리포터 + allele 특이 TF 결합, hESC 뉴런 | high |
| PD | rs356182 | SNCA | G ↓ | 발현 | 도파민 뉴런 | Prahl 2023: hemizygous CRISPR 병변, LUHMES | high |
| PD | rs6581593 | LRRK2 | T ↑ | 발현 | 미세아교세포 | Langston 2022: CRISPRi 스크린 (element 수준) | medium |
| PD | rs1465922 | SCARB2 | A ↓ | 발현 | 도파민 뉴런 | Gerard 2026 preprint: 리포터 + allelic ATAC + NR2C2 knockdown | medium |
| PD | rs144814361 | BAG3 | T ↓ | 접근성 | 도파민 뉴런 | Gerard 2026 preprint: 리포터 + prime-edited 접근성 | medium |
| AD | rs7922621 | TSPAN14 | A ↓ | 발현 | 미세아교세포 | Yang 2023 Nat Genet: SNP prime editing | high |
| AD | rs10792832 | PICALM | G ↓ | 발현 | 미세아교세포 | Kozlova 2025 Nature: SNP isogenic 편집 | high |
| AD | rs9331888 | CLU | G ↑ | 발현 | 뉴런 | Szymanski 2011: allele별 루시퍼레이스 + 뇌 190+115 isoform qPCR | medium |
| AD | rs636317 | MS4A4E | T ↓ | 발현 | 미세아교세포 | Cooper 2022 MPRA+CRISPRi; Hudgins 2026 preprint allele 결실 | medium |
| AD | rs667897 | MS4A4E | G ↓ | 접근성 | 미세아교세포 | Cooper 2022 MPRA + CRISPRi | medium |
| AD | rs3865444 | CD33 | C ↑ | 접근성 | non_brain | Amlie-Wolf 2019: K562 루시퍼레이스 | medium |
| AD | rs449647 | APOE | A ↑ | 접근성 | non_brain | Geng 2011, Artiga 1998: 프로모터 리포터 (−491) | medium |
| AD | rs11765305 | EPHA1-AS1 | G ↑ | 접근성 | non_brain | Amlie-Wolf 2019: K562 루시퍼레이스 | medium |
| AD | rs4663105 | BIN1 | — | 없음 | non_brain | Amlie-Wolf 2019; 방향은 문헌 간 충돌 | medium |
| AD | rs6733839 | BIN1 | — | 없음 | 미세아교세포 | Nott 2019: 인핸서 결실 (element 수준) | medium |
| AD | rs6701713 | CR1 | — | 없음 | 미세아교세포 | Cooper 2022: MPRA 부호와 본문 주장이 반대 | medium |
| AD | rs10838726 | CELF1 | G ↑ | 접근성 | 미세아교세포 | Cooper 2022 | medium |
| AD | rs12223593 | FNBP4 | G ↓ | 접근성 | 뉴런 | Cooper 2022 | medium |
| AD | rs36026988 | RIN3 | C ↑ | 접근성 | 미세아교세포 | Cooper 2022 | medium |
| AD | rs9935063 | KNOP1 | G ↑ | 접근성 | 미세아교세포 | Cooper 2022 | medium |
| AD | rs11646891 | GPRC5B | T ↓ | 접근성 | 뉴런 | Cooper 2022 | medium |
| AD | rs10423208 | APOC1 | A ↓ | 접근성 | 뉴런 | Cooper 2022 | medium |
| AD | rs117316645 | APOC1 | A ↓ | 접근성 | 뉴런 | Cooper 2022 | medium |
| AD | rs13025717 | BIN1 | T ↓ | 접근성 | 미세아교세포 | Cooper 2022; 다른 MPRA와 충돌 | medium |
| AD | rs9271171 | C4A | T ↓ | 접근성 | 성상세포 | Cooper 2022 | medium |
| AD | rs10224310 | EPHA1 | C ↓ | 접근성 | 미세아교세포 | Cooper 2022 | medium |
| AD | rs1532277 | CLU | C ↑ | 접근성 | 뉴런 | Cooper 2022 | medium |
| PSP | rs111392251 | PLEKHM1 | A ↓ | 접근성 | 뉴런 | Cooper 2022 | medium |
| PSP | rs76594404 | MAPT | C ↑ | 접근성 | 뉴런 | Cooper 2022 | medium |
| PSP | rs76324150 | MAPT | T ↑ | 접근성 | 뉴런 | Cooper 2022 | medium |
| PSP | rs80346216 | MAPT | T ↑ | 접근성 | 뉴런 | Cooper 2022 | medium |
| PSP | rs2532404 | KANSL1 | T ↑ | 접근성 | 뉴런 | Cooper 2022 | medium |

Cooper 2022(Science)의 방향은 HEK293T MPRA의 alt-vs-ref 부호이고, 세포·표적은 iPSC 뉴런·미세아교세포·성상세포에서의 CRISPRi/결실 검증에서 왔다. CRISPRi는 element를 통째로 끄므로 allele 방향을 주지 않는다. 그래서 이 행들은 모두 `element_activity`다. PSP 5개는 AD/PD가 아니지만 뉴런 패널의 유일한 강한 양성이라 넣었고, `--disease AD,PD`로 뺄 수 있다.

신뢰 `high`는 **동료 심사를 거친 allele 수준 편집·리포터 + 표적 유전자 발현**이 있는 4개뿐이다(SNCA 2, TSPAN14, PICALM).

### 선정 과정에서 드러난 것

- **SNCA는 변이를 특정해야 한다.** rs356168(위험 G → SNCA ↑, Soldner 2016)과 rs356182(위험 G → SNCA ↓, Prahl 2023)는 둘 다 isogenic 편집인데 방향이 반대다. Glenn 2017의 사람 뇌 eQTL은 rs356182 쪽이다. "PD 위험 allele이 SNCA를 올린다"는 문장은 변이 없이 쓰면 틀린다.
- **BIN1 locus는 방향이 미해결이다.** rs6733839는 element 수준 증거뿐이고 MPRA끼리 부호가 조직에 따라 뒤집힌다(Chen 2025, Bond 2024). rs13025717은 Cooper에서 강하지만(P=2.6e-38) 다른 MPRA 두 편이 allelic 효과를 못 봤다. Chapuis 2013과 Amlie-Wolf 2019는 locus 극성이 반대다.
- **Cooper 2022 본문의 "위험 allele이 발현을 올린다"는 문장 둘(rs636317, rs6701713)은 자기 MPRA 부호와 반대**이고 외부 예측·GTEx를 인용한 것이다. rs636317은 다른 세 실험(Hudgins 2026 allele 결실, Huang & Ovcharenko 2026, Chen 2025)이 모두 T ↓라 MPRA 쪽을 따랐다. rs6701713은 방향을 비웠다.
- PD는 전 문헌을 뒤져도 5개다. 그중 2개는 preprint.

## 평가 설계

배경 = 캐시에 있는 다른 AD/PD 변이 전부(미세매핑 credible set + MPRA 변이, 263개, 6조건 완비). 이들 자체가 조절 변이에 농축돼 있으므로 보수적인 기준이다.

- **S1 효과 크기**: 기대 세포에서 max |score|의 배경 백분위. 세포가 없는 행도 비교되도록 뇌 5종 max(`brainmax`)의 백분위도 같이 낸다. AG1 Atlas는 같은 변이에서 credible-set 배경 3,601개 대비 백분위.
- **S2 유전자 + 부호**: 창 안 유전자 중 표적의 |score| 순위(균일 null)와 alt-vs-ref 부호 일치(50% null). 부호는 문헌이 잰 판독에 맞춰 발현 행은 발현 출력, 접근성 행은 scATAC에 댄다. 가까운 유전자일수록 점수가 큰 교란을 보려고 TSS 거리 순위와 변이별로 비교한다. 간세포 조건에서 같은 부호 검정을 음성 대조로 반복한다.
- **S3 세포**: 발현은 표적 유전자, 접근성은 변이 자체에서 뇌 5종 중 기대 세포의 순위. null은 배경 변이에 같은 세포 구성을 무작위 배정한 순열 2,000회. 배경에서 도파민 뉴런이 scATAC 1위인 비율이 36%라 이 보정 없이는 PD 결과가 부풀려진다.

검정력(이항·순열 근사): n=20이면 방향 80% 정확도에서 0.80, 세포 50%(null 20%)에서 0.87. 15개는 부족하다.

## 결과

전체 로그: `results/poscon_eval_all.txt`(32개), `_adpd.txt`(PSP 제외 27개), `_high.txt`(high 4개). 표: `results/poscon_effect_size*.csv`, `poscon_target_gene*.csv`.

### S1. 효과 크기: 두 모델 다 상위 꼬리에 둔다

기대 세포에서 max |score|의 배경 백분위(n=28, 비뇌세포 행 제외):

| 출력 | 중앙값 백분위 | 배경 90% 초과 비율 | Wilcoxon p |
|---|---|---|---|
| AG2 scATAC | 0.91 | 0.54 | 1.5e-4 |
| AG2 sc 발현 | 0.86 | 0.43 | 6.6e-4 |
| AG2 bulk RNA | 0.88 | 0.43 | 1.7e-5 |

같은 변이의 AG1 Atlas 백분위 중앙값(credible-set 배경 3,595개): AVI 0.89, RNA 0.93, CAGE 0.94, DNase 0.89, 뇌 DNase 0.83, ATAC 0.91. **AG1이 AG2와 같거나 높다.** 효과 크기만으로는 AG2가 공을 주장할 수 없다는 어제의 n=2 관찰이 n=32에서 그대로다. 양쪽 다 밑으로 떨어지는 변이도 같다: rs356168(SNCA, Soldner)은 발현 백분위 0.08~0.11, rs10838726(CELF1, MPRA log2FC +0.17)은 0.15~0.25, rs36026988(RIN3)은 발현에서 0.07.

### S2. 표적 유전자: 순위는 거리의 재현, 방향은 못 맞힌다

- 표적 유전자의 창 내 |score| 순위 백분위 중앙값은 bulk RNA 0.94, sc 발현 0.80(균일 null 0.5, p<0.01). 그러나 **가장 가까운 유전자가 곧 표적인 경우가 31개 중 20개**이고, 모델이 거리 순위보다 표적을 더 잘 올린 변이는 3개(RNA)·2개(sc 발현)뿐이다. 유전자 순위는 모델의 공로가 아니다.
- 방향(부호) 일치. 발현 행 8개를 발현 출력에 대면 6/8(p=0.15). 접근성 행 20개를 scATAC에 대면 13/20(p=0.13). **간세포(음성 대조)에서 같은 검정을 하면 5/8**으로 비슷하다. high 4개는 bulk RNA 3/4, sc 발현 4/4지만 간세포도 4/4, 3/4다. 부호가 맞을 때 그것이 세포 맥락을 반영한 결과라는 증거가 없다.
- 두 SNCA 변이: rs356182(Prahl)는 부호·세포 모두 맞고 scATAC 백분위 0.99. rs356168(Soldner)은 부호가 틀리고 효과도 작다. 모델은 Prahl 쪽에 선다. 이것이 문헌 충돌의 판정은 아니지만, 사람 뇌 eQTL(Glenn 2017)과 같은 방향이다.

### S3. 세포 특이성: 발현 출력에서는 작동, 접근성에서는 작동 안 함

기대 세포가 뇌 5종 중 1위인 비율(배경에 같은 세포 구성을 무작위 배정한 null 대비):

| 출력 | n | 1위 비율 | null | 순열 p |
|---|---|---|---|---|
| scATAC(변이 자체) | 28 | 0.14 | 0.21 | 0.88 |
| sc 발현(표적 유전자) | 27 | 0.44 | 0.20 | 0.004 |
| bulk RNA(표적 유전자) | 27 | 0.41 | 0.20 | 0.016 |

세포별로 갈린다(sc 발현): 미세아교세포 표적 12개 중 8개(0.67, 배경 0.18), 도파민 뉴런 3/3(배경 0.21), **글루탐산 뉴런 12개 중 1개(0.08, 배경 0.22)**. PSP를 빼면 뉴런은 0/7이다.

**S3b 같은-유전자 대조.** 발현 점수는 "세포 C에서 유전자 X의 예측 발현 변화"라서, 미세아교세포에서만 발현되는 유전자는 어떤 변이에서든 미세아교세포에서 가장 크게 움직일 수 있다. 그래서 같은 창 안의 배경 변이 중 같은 표적 유전자가 점수화된 것들로 짝지은 null을 만들었다. 짝이 있는 17개에서 양성 대조는 기대 세포 1위 7/17(sc 발현)·8/17(RNA)인데, 같은 유전자의 배경 변이는 0.13·0.17이다(순열 p=0.0005 둘 다). 예컨대 PICALM 창의 배경 변이 11개 중 미세아교세포가 1위인 것은 1개(sc 발현)인데 rs10792832는 1위다. **세포 호출은 유전자의 발현 패턴이 아니라 변이에 달린 신호다.** 다만 짝 배경이 변이당 중앙값 5개로 작다.

## 해석

1. **AG2 세포 조건부의 첫 양성 증거.** 미세아교세포·도파민 뉴런 표적에서, 문헌이 지목한 세포가 발현 출력의 1위로 나오는 비율이 배경의 3배이고 같은 유전자의 이웃 변이보다도 높다. 이전 단계들(PIP, MPRA)에서 세포 해상도가 아무것도 더하지 못했던 것과 대조적이다. 차이는 정답의 질이다: 세포가 실험으로 지목된 변이에서만 세포 조건부를 평가할 수 있었다.
2. **접근성 출력에는 세포 신호가 없다.** scATAC는 효과 크기(S1)는 가장 크지만 세포 1위 비율이 배경 이하다. 배경에서 도파민 뉴런이 1위인 비율이 36%로 치우친 것과 합치면, AG2 scATAC 조건은 세포 간 차이를 거의 못 만든다고 봐야 한다. 미세아교세포 scATAC에 실측 트랙이 1개뿐인 것(`docs/03`)과 맞물린다.
3. **글루탐산 뉴런은 실패.** 원인 후보: (a) 뉴런 정답이 iPSC 유래 뉴런(Cooper CROP-seq)과 SK-N-SH에서 나왔고 DLPFC 글루탐산 뉴런이 아니다, (b) MAPT·CLU·APOC1은 뇌 전반에서 발현돼 세포 특이성이 애초에 낮다, (c) 패널의 "뉴런"이 글루탐산 뉴런 하나뿐이라 GABA 뉴런 등으로의 오분류를 잡지 못한다. 세포 불일치(iPSC 뉴런 vs 성체 DLPFC)가 가장 큰 것으로 보이며, 이는 정답 쪽 문제다.
4. **방향과 효과 크기는 AG2의 근거가 못 된다.** 효과 크기는 AG1이 더 잘 잡고, 부호는 간세포 대조와 구분되지 않는다.

## 한계

- 32개 중 high는 4개. 21개의 방향은 HEK293T MPRA의 부호라, scATAC 부호 불일치는 모델 오류일 수도 정답(세포주 리포터) 한계일 수도 있다.
- 배경은 미세매핑·MPRA 변이라 조절 기능에 농축돼 있다. 중립 변이 배경이면 S1 백분위는 더 높아질 것이고, S3 null은 거의 그대로일 것이다.
- 양성 대조의 상당수(rs6701713, rs1532277, rs9331888, rs117316645 등)는 credible set으로 이미 캐시에 있던 변이라 배경과 출처가 겹친다. 배경에서는 제외했다.
- 같은-유전자 대조는 짝이 작고(중앙값 5), MS4A4E·TSPAN14·CELF1·RIN3 등 10개는 짝이 없다.
- PSP 5개는 AD/PD 밖이다. 빼도 결론은 같다(`_adpd.txt`: sc 발현 세포 1위 0.50 vs 0.20, p=0.002).

## 다음

- 세포 정답이 성체 뇌에서 나온 변이로 뉴런 행을 보강: SingleBrain 세포별 eQTL(Tier 3)이 바로 그 데이터다. S3의 "세포 1위" 검정을 eQTL 세포 라벨에 그대로 적용할 수 있다.
- 미세아교세포 scATAC 조건의 `observed` 트랙만 쓴 점수(`ag2.condition_features`의 `_obs`)로 S3를 반복해 접근성의 세포 신호 부재가 imputation 때문인지 확인.
- 방향 검정은 발현 정답이 있는 행이 8개뿐이라 보류. eQTL 방향이 들어오면 n이 생긴다.

문헌 검색 원본 보고서(서브에이전트 출력, 로컬 보관): `data/positive_controls_lit_reports_recovered.md`.
