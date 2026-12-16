# alphagenome_BD

**알츠하이머(AD)·파킨슨(PD) 비코딩 위험 변이 해석에서 AlphaGenome 2의 뇌 세포 조건부는 AlphaGenome 1(Atlas) 대비 무엇을 더하는가?**

[Choi & Jeong (medRxiv, 2026-10)](https://sciety.org/articles/activity/10.64898/2026.10.07.26364928)은 AlphaGenome 1(Atlas) 점수가 AD 미세매핑 사후확률(PIP)을 거의 추적하지 못하며($\rho=0.018, p=0.003$), iPSC 미세아교세포 MPRA에서도 일관된 변별력을 보이지 못한다고 보고했습니다. 본 저장소는 이 기준선을 재현한 뒤, 단일세포 조건부를 지원하는 **AlphaGenome 2(AG2)** (뇌 세포 5종 + 간세포 음성 대조)가 **① 미세매핑 PIP, ② 대식세포·미세아교세포 MPRA, ③ 기능 확정 양성 대조 변이, ④ 성체 뇌 세포별 *cis*-eQTL(SingleBrain)** 에서 실제로 추가 정보를 주는지 검증합니다. AlphaGenome 선행 벤치마크가 없는 파킨슨병(PD)을 함께 다룹니다.

---

## 핵심 결론

1. **변이 우선순위화(효과 크기)에서는 AG2가 AG1(Atlas)을 뒤집지 못한다.**
   - 미세매핑 PIP(14개 AD/PD GWAS 통합), 에피솜 MPRA(Bond 2024 THP-1, Lee 2025 iPSC 미세아교세포), 기능 확정 양성 대조(32개), 성체 뇌 eQTL(150개) 전 구간에서 원시 효과 크기 변별력은 **AG1 bulk $\ge$ AG2 세포 조건부**이며, 창 내 유전자 순위 역시 TSS 거리 기준선을 넘지 못한다.
2. **인과/조절 변이가 주어진 뒤의 '세포 유형 귀속'과 '발현 방향(부호) 예측'에서는 AG2가 작동한다.**
   - **세포 특이성**: 기능 확정 변이 32개에서 발현 출력 기대 세포 1위 비율이 **0.44(실측 트랙 단독 0.48, $p=0.0015$) vs null 0.20~0.21** (같은 유전자 이웃 변이 대비 3배)이고, 성체 뇌 4세포 공통발현 유전자만 모은 SingleBrain 우세 eQTL(60개)에서도 **0.400 vs null 0.195 ($p=0.0005$)** 로 재현된다. **미세아교세포·성상세포·희소돌기아교세포·중뇌 도파민 뉴런** 4종에서 작동이 확인됐다.
   - **발현 방향(부호)**: 비뇌세포 리포터(Grade C: 67%)와 달리 내인성 기능 확정 변이(Grade A+B)에서 **총발현 6/7(86%, 간세포 대비 진폭 4.2~4.6배)·국소 `scATAC` 9/10(90%, $p=0.011$)** 일치하며, SingleBrain 세포 우세 eQTL에서도 **전체 41/60(68.3%, $p=0.0031$; 간세포 대조 53.3% 무작위)**, 특히 **$\text{TSS}\le 25\text{ kb}$ 근위 변이에서 20/23(87.0%, $p=2.4\times 10^{-4}$)**, **예측 진폭 상위 50%에서 23/30(76.7%, $p=0.0026$)** 일치한다.
3. **카탈로그 함정 발견 — 글루탐산 뉴런(`UBERON:0009834_CL:0000679`)의 체계적 과소평가**:
   - 성체 DLPFC 흥분성 뉴런(`Ext`) eQTL($q\approx 10^{-100}$)을 정답으로 주고 중뇌 도파민 뉴런을 제외한 DLPFC 4세포끼리만 비교해도, `glut_neuron`만 세포 1위 비율이 무작위 수준(20~27%)에 머문다(단일 조건 내부의 방향 일치율은 73.3%로 정상).
   - AG2 트랙 메타데이터(`paper_doi`) 감사 결과, 같은 `DLPFC` 온톨로지 아래에서도 미세아교·희소돌기 실측 트랙은 **노년 성체 SEA-AD**(`10.1038/s41593-024-01774-5`)인 반면 글루탐산 뉴런·성상세포는 **발달기 대뇌피질**(`10.1126/sciadv.adg3754`) 트랙이어서 원천 아틀라스 비대칭과 피질 층별 아형(`Ext1`~`Ext8`) 평균화가 세포 간 진폭 비교를 왜곡함을 확인했다.

---

## 검증 단계 및 결과 요약

| 단계 | 정답 기준 (데이터) | 평가 규모 | 핵심 결과 | 문서 |
|---|---|---|---|---|
| **설계·선행연구** | 문헌·벤치마크 설계 | — | zero-shot 검증 원칙, 교란 통제(TSS 거리·세포 편향·트랙 출처 감사), 비교군 정리 | [research.md](docs/research.md), [validation.md](docs/validation.md), [references.md](docs/references.md) |
| **기준선 (AG1)** | SuSiE-inf PIP (Bellenguez AD, Nalls PD) | 비코딩 SNV 3,407개 (2~10변이 set 36개) | Choi & Jeong의 약한 신호 재현; AD bulk DNase만 top-1 0.50 (null 0.27, $p=0.006$) | [02_atlas_baseline.md](docs/02_atlas_baseline.md) |
| **AG2 파일럿** | 동일 credible set PIP | 36개 set, 170개 변이 × 6세포 | AD에서 AG1 미초과(간세포 RNA 최고); PD top-1 0.70이나 보정 후 비유의($p_{\text{fam}}=0.082$) | [03_ag2_pilot.md](docs/03_ag2_pilot.md) |
| **PIP 보강** | 14개 AD/PD GWAS 통합 ($\max\text{PIP}\ge 0.5$) | AD 38·PD 11개 비코딩 set | 다중검정 보정 후 AG1·AG2 모두 유의한 점수 없음 ($p_{\text{fam}}\ge 0.37$) | [04_stage2_and_mpra.md](docs/04_stage2_and_mpra.md) |
| **Tier 2a MPRA** | Bond 2024 THP-1 대식세포 MPRA | 전체 3,475개 / AG2 대조 253개 | AG1 bulk ATAC AUROC 0.77~0.81 > AG2 미세아교세포 0.74 $\approx$ 간세포 0.72 | [04_stage2_and_mpra.md](docs/04_stage2_and_mpra.md) |
| **Tier 2b MPRA** | Lee 2025 미세아교세포 MPRA (iMGL·HMC3) | 전체 11,161개 / AG2 대조 300개 | iMGL에서 AG1 접근성·AG2 모두 AUROC ~0.51; Bond 결과는 라이브러리 구성(THP-1) 효과 | [05_lee_microglia_mpra.md](docs/05_lee_microglia_mpra.md) |
| **Tier 1 양성 대조** | allele 수준 기능 확정 조절 변이 (Grade A~D) | 양성 32개 (AD 22·PD 5·PSP 5) vs 배경 263개 | 발현 세포 1위 0.44~0.48 ($p\le 0.0035$); 내인성 Grade A+B 발현 6/7·접근성 9/10 ($p=0.011$) | [06_positive_controls.md](docs/06_positive_controls.md) |
| **Tier 3 뇌 eQTL** | SingleBrain 성체 뇌 sn-eQTL ($n=983$, 4코호트) | 비코딩 SNV 150개 (173개 연관) × 6세포 | 4세포 공통발현 패널 세포 1위 0.40 ($p=0.0005$, 교세포 3종 작동·`Ext` 트랙 비대칭 규명); 부호 일치 68% (근위 87%, $p=2.4\times 10^{-4}$) | [07_singlebrain_eqtl.md](docs/07_singlebrain_eqtl.md) |

---

## 저장소 구성

```text
├── docs/          # 설계 문서 및 단계별 실험·검증 보고서 (02 ~ 07)
├── src/agbd/      # AG2 API 클라이언트·캐시 로더, Ensembl hg38 참조 대조, 순열 평가 모듈
├── scripts/       # 데이터 수집, 멀티스레드 AG2 큐 실행, 단계별 벤치마크 스크립트
├── data/          # 큐레이션·변이 입력 표 (원시 데이터 data/raw, 캐시 data/cache는 로컬 전용)
└── results/       # 재현 가능한 요약 지표 표(.csv) 및 평가 로그(.txt)
```

## 실행 방법

```bash
python -m venv .venv
.venv/Scripts/pip install -r requirements.txt
cp .env.example .env   # ALPHAGENOME_API_KEY 설정 (https://alphagenome.google/api)

# 1) 미세매핑 credible set & AG1/AG2 비교
.venv/Scripts/python scripts/fetch_credible_sets.py
.venv/Scripts/python scripts/atlas_scores.py
.venv/Scripts/python scripts/eval_atlas_baseline.py
.venv/Scripts/python scripts/run_ag2_queue.py --variants data/ag2_pilot_variants.csv
.venv/Scripts/python scripts/eval_ag2.py

# 2) MPRA 벤치마크 (Bond 2024 THP-1 / Lee 2025 미세아교세포)
.venv/Scripts/python scripts/mpra_bond_skew.py
.venv/Scripts/python scripts/eval_mpra.py
.venv/Scripts/python scripts/mpra_lee_prep.py
.venv/Scripts/python scripts/eval_mpra_lee.py

# 3) Tier 1 기능 확정 양성 대조군 32개 층화 평가
.venv/Scripts/python scripts/build_positive_controls.py
.venv/Scripts/python scripts/run_ag2_queue.py --variants data/positive_controls.csv
.venv/Scripts/python scripts/eval_positive_controls.py

# 4) Tier 3 SingleBrain 성체 뇌 세포별 eQTL 벤치마크 (150 SNVs)
.venv/Scripts/python scripts/build_tier3_eqtl.py
.venv/Scripts/python scripts/atlas_scores.py data/tier3_ag2_variants.csv data/results/atlas_features_tier3.csv
.venv/Scripts/python scripts/run_ag2_queue.py --variants data/tier3_ag2_variants.csv --workers 3
.venv/Scripts/python scripts/eval_tier3_eqtl.py
```

---

> 연구 및 학습 목적의 프로젝트이며 의료 진단에 사용할 수 없습니다.  
> AlphaGenome 출력물은 [AlphaGenome Terms](https://deepmind.google.com/science/alphagenome/terms)를 따르며, 원시 예측 결과(`data/cache/`, `data/results/`)는 저장소에 포함하지 않습니다.
