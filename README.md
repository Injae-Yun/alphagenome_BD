# alphagenome_BD

**알츠하이머(AD)·파킨슨(PD) 비코딩 위험 변이 해석에서 AlphaGenome 2의 뇌 세포 조건부는 AlphaGenome 1(Atlas) 대비 무엇을 더하는가?**

[Choi & Jeong (medRxiv, 2026-10)](https://sciety.org/articles/activity/10.64898/2026.10.07.26364928)은 AlphaGenome 1(Atlas) 점수가 AD 미세매핑 사후확률(PIP)을 거의 추적하지 못하며($\rho=0.018, p=0.003$), iPSC 미세아교세포 MPRA에서도 일관된 변별력을 보이지 못한다고 보고했습니다. 본 저장소는 이 기준선을 재현한 뒤, 단일세포 조건부를 지원하는 **AlphaGenome 2(AG2)** (뇌 세포 5종 + 간세포 음성 대조)가 **① 미세매핑 PIP, ② 대식세포·미세아교세포 MPRA, ③ 기능 확정 양성 대조 변이, ④ 성체 뇌 세포별 *cis*-eQTL(SingleBrain)** 에서 실제로 추가 정보를 주는지 검증합니다. AlphaGenome 선행 벤치마크가 없는 파킨슨병(PD)을 함께 다룹니다.

---

## 핵심 결론

1. **변이 우선순위화(효과 크기)에서는 AG2가 AG1(Atlas)을 뒤집지 못한다.**
   - 미세매핑 PIP(14개 AD/PD GWAS 통합), 에피솜 MPRA(Bond 2024 THP-1, Lee 2025 iPSC 미세아교세포), 기능 확정 양성 대조(32개), 성체 뇌 eQTL(150개) 전 구간에서 통일된 AUROC 기준 원시 효과 크기 변별력은 **AG1 bulk $\ge$ AG2 뇌 세포 조건부**이며(Tier 1 `scATAC` AUROC도 간세포 대조 0.83 $\ge$ 표적 뇌세포 0.78), 창 내 유전자 순위 역시 TSS 거리 기준선을 넘지 못한다.
2. **인과/조절 변이가 주어진 뒤의 '세포 귀속'과 '근위 변이 방향 예측'은 조건부로 작동한다.**
   - **세포 특이성(`S3` & `S3b`)**: 기능 확정 인과 변이(Tier 1)의 단일세포 발현 출력에서 기대 세포 1위 비율은 **0.44(실측 트랙 단독 0.48, $p=0.0020$) vs null 0.21**이며, 동일 유전자의 주변 배경 변이 대조(`S3b`, **11/25 = 0.44 vs 0.17, $p=0.0005$**)까지 통과해 순수 변이 수준 신호임이 확인된다(미세아교세포·도파민 뉴런 작동). 성체 뇌 SingleBrain 우세 eQTL(60개)에서도 교세포 3종(미세아교·성상·희소돌기)을 중심으로 **0.400 vs null 0.195 ($p=0.0005$)** 가 재현되나, lead eQTL에서는 유전자 기저 발현 선호도와 성체 SEA-AD 참조 트랙 정합성이 일부 혼입돼 있다(`adpd_gwas` S3b: 0.31 vs 0.27, $p=0.35$).
   - **발현 방향(부호) 및 진폭(`S2`)**: SingleBrain 독립 우세 eQTL 60개에서 전체 부호 일치율은 **41/60(68.3%, $p=0.0031$)** 이나 간세포 대조(32/60 = 53.3%)와의 쌍체 McNemar 검정은 전 구간에서 경계선($p=0.061\text{–}0.081$)이며, **간세포 대조까지 쌍체 검정으로 확실히 이기는 영역은 $\text{TSS}\le 25\text{ kb}$ 근위 변이(`RNA_SEQ` 20/23 = 87.0% vs 간 47.8%, 쌍체 McNemar $p=0.011$; 근위 vs 원위 Fisher $p=0.013$)** 에 집중된다. 사후 층화한 Tier 1 내인성 변이(Grade A+B)에서는 발현 부호 단독 유의성(주 검정 7/10, $p=0.17$; `clean` 6/7, $p=0.063$)은 표본 제약으로 부족하지만 **간세포 대비 예측 진폭(4.2~4.6배, 쌍체 Wilcoxon $p\le 0.037$)과 국소 `scATAC` 부호(9/10, $p=0.011$)** 는 유의하다.
3. **피질 글루탐산 뉴런(`glut_neuron`) 실패 원인과 성체 층별 트랙 교체의 한계**:
   - 기본 `UBERON:0009834_CL:0000679` 조건은 발달기 피질(`10.1126/sciadv.adg3754`) 트랙인 반면 노년 성체 SEA-AD(`10.1038/s41593-024-01774-5`) 뉴런은 층별 하위 용어(`CL:4030059` L2/3 IT, `CL:4030064` L5 IT)에 분리돼 있음을 발견했다.
   - 그러나 단일 모달리티(`SC_GENE_EXPRESSION`) 4단계 대조 실험([eval_glut_ablation.py](scripts/eval_glut_ablation.py)) 결과, 성체 SEA-AD 층별 실측 트랙으로 교체해도 부호 일치율의 경향성(8/15 → 11/15, $p=0.059$)만 보일 뿐 **4세포 1위 귀속률(27~40%, $p\ge 0.12$)은 통계적으로 유의하게 구제되지 않는다.** 카탈로그 불일치 외에도 피질 핵의 ~55%를 차지하는 `Ext` eQTL의 작은 실제 효과 크기(`|beta|` 중앙값 `0.47` vs 희소돌기 `0.94`)와 성상세포와의 신경외배엽 계통 공유(40% 오분류)가 구조적 병목이다.

![프로젝트 벤치마크 종합 요약](figures/fig1_benchmark_overview.png)

![세포 특이성 및 글루탐산 뉴런 대조 실험](figures/fig2_cell_specificity_and_glut_ablation.png)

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
| **Tier 1 양성 대조** | allele 수준 기능 확정 조절 변이 (사후 Grade A~D) | 양성 32개 vs AD/PD 배경 337개 | `scExpr` 세포 1위 0.44~0.48 (동일유전자 S3b $p=0.0005$); 내인성 발현 진폭 4.2~4.6x ($p\le 0.037$), 부호 주 검정 7/10 ($p=0.17$, `scATAC` 9/10 $p=0.011$) | [06_positive_controls.md](docs/06_positive_controls.md) |
| **Tier 3 뇌 eQTL** | SingleBrain 성체 뇌 sn-eQTL ($n=983$, 4코호트) | 비코딩 SNV 150개 (독립 우세 60 + GWAS 90) | 우세 패널 세포 1위 0.40 ($p=0.0005$, 단 lead eQTL은 기저발현 혼입); 근위($\le 25\text{ kb}$) 부호 87% (간 대비 McNemar $p=0.011$); 성체 SEA-AD 층별 교체로도 `Ext` 1위 미구제($p\ge 0.12$) | [07_singlebrain_eqtl.md](docs/07_singlebrain_eqtl.md) |

---

## 저장소 구성

```text
├── docs/          # 설계 문서 및 단계별 실험·검증 보고서 (02 ~ 07)
├── figures/       # 전체 벤치마크 요약 및 glut_neuron 대조 실험 시각화 PNG
├── src/agbd/      # AG2 API 클라이언트·캐시 로더, Ensembl hg38 참조 대조, 순열 평가 모듈
├── scripts/       # 데이터 수집, 멀티스레드 AG2 큐 실행, 단계별 벤치마크 및 시각화 스크립트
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

# 4) Tier 3 SingleBrain 성체 뇌 세포별 eQTL 벤치마크 & glut_neuron 대조 실험 & 요약 시각화
.venv/Scripts/python scripts/build_tier3_eqtl.py
.venv/Scripts/python scripts/atlas_scores.py data/tier3_ag2_variants.csv data/results/atlas_features_tier3.csv
.venv/Scripts/python scripts/run_ag2_queue.py --variants data/tier3_ag2_variants.csv --workers 3
.venv/Scripts/python scripts/eval_tier3_eqtl.py
.venv/Scripts/python scripts/eval_glut_ablation.py
.venv/Scripts/python scripts/plot_summary_figures.py
```

---

> 연구 및 학습 목적의 프로젝트이며 의료 진단에 사용할 수 없습니다.  
> AlphaGenome 출력물은 [AlphaGenome Terms](https://deepmind.google.com/science/alphagenome/terms)를 따르며, 원시 예측 결과(`data/cache/`, `data/results/`)는 저장소에 포함하지 않습니다.
