# alphagenome_BD

**알츠하이머(AD)·파킨슨(PD) 비코딩 위험 변이 해석에서 AlphaGenome 2의 뇌 세포 조건부는 AlphaGenome 1(Atlas) 대비 무엇을 더하는가?**

[Choi & Jeong (medRxiv, 2026-10)](https://sciety.org/articles/activity/10.64898/2026.10.07.26364928)은 AlphaGenome 1(Atlas) 점수가 AD 미세매핑 사후확률(PIP)을 거의 추적하지 못하며($\rho=0.018, p=0.003$), iPSC 미세아교세포 MPRA에서도 일관된 변별력을 보이지 못한다고 보고했습니다. 본 저장소는 이 기준선을 재현한 뒤, 단일세포 조건부를 지원하는 **AlphaGenome 2(AG2)**(뇌 세포 5종 + 간세포 음성 대조)가 **미세매핑 PIP, 대식세포·미세아교세포 MPRA, 기능 확정 양성 대조 변이, 성체 뇌 세포별 eQTL**에서 실제로 추가 정보를 주는지 단계별로 검증합니다. AlphaGenome 선행 벤치마크가 없는 **파킨슨병(PD)**을 함께 다룹니다.

---

## 핵심 요약 (현재까지)

1. **통계적 미세매핑(PIP)과 에피솜 MPRA에서는 세포 조건부의 이득이 없다.**
   - 14개 AD/PD GWAS의 고신뢰 credible set($\max\text{PIP}\ge 0.5$)에서도 AG1·AG2 모두 다중검정 보정 후 유의한 신호가 없다.
   - THP-1 MPRA(Bond 2024)에서는 AG1 bulk 접근성(AUROC 0.77~0.81)이 AG2 미세아교세포 조건(0.74)보다 높고, iPSC 미세아교세포 MPRA(Lee 2025)에서는 AG1·AG2 모두 무작위 수준(~0.51)이다.
2. **기능이 실험으로 확정된 조절 변이(32개)에서는 역할이 갈린다.**
   - **효과 크기·표적 유전자 순위**: 변이 효과 크기 백분위는 AG1 $\ge$ AG2이고, 창 내 유전자 순위는 TSS 근접도 기준선(31개 중 20개가 최근접 유전자)을 넘지 못한다.
   - **세포 특이성(AG2의 첫 양성 신호)**: 발현 출력에서 문헌이 지목한 뇌 세포가 5종 중 1위로 나오는 비율이 **0.44(실측 트랙 단독 0.48, $p=0.0015$) vs null 0.20~0.21**이며, 같은 표적 유전자의 주변 배경 변이(0.13, $p=0.0005$) 대비 3배 이상 높다. 미세아교세포(8~9/12)·도파민 뉴런(3/3)에서 작동하고, 글루탐산 뉴런(1/12)과 `scATAC` 출력(실측 트랙 단독에서도 0.18)에서는 작동하지 않는다.
   - **효과 방향(부호)**: 비뇌세포 에피솜 리포터(Grade C: 12/18 = 0.67)를 분리하면, 내인성 질병 세포 근거 변이(Grade A+B)에서 **총발현 부호 6/7(0.86, 간세포 대비 진폭 4.2~4.6배)**, **국소 접근성(`scATAC`) 부호 9/10(0.90, $p=0.011$)** 일치한다.

---

## 검증 단계 및 결과

| 단계 | 정답 기준 (데이터) | 평가 규모 | 핵심 결과 | 문서 |
|---|---|---|---|---|
| **설계·선행연구** | 문헌·벤치마크 설계 | — | zero-shot 검증 원칙, 교란 통제(TSS 거리·세포 편향·트랙 추정), 비교군 정리 | [research.md](docs/research.md), [validation.md](docs/validation.md), [references.md](docs/references.md) |
| **기준선 (AG1)** | SuSiE-inf PIP (Bellenguez AD, Nalls PD) | 비코딩 SNV 3,407개 (2~10변이 set 36개) | Choi & Jeong의 약한 신호 재현; AD bulk DNase만 top-1 0.50 (null 0.27, $p=0.006$) | [02_atlas_baseline.md](docs/02_atlas_baseline.md) |
| **AG2 파일럿** | 동일 credible set PIP | 36개 set, 170개 변이 × 6세포 | AD에서 AG1 미초과(간세포 RNA가 최고); PD top-1 0.70이나 보정 후 비유의($p_{\text{fam}}=0.082$) | [03_ag2_pilot.md](docs/03_ag2_pilot.md) |
| **PIP 보강** | 14개 AD/PD GWAS 통합 ($\max\text{PIP}\ge 0.5$) | AD 38·PD 11개 비코딩 set | 다중검정 보정 후 AG1·AG2 모두 유의한 점수 없음 ($p_{\text{fam}}\ge 0.37$) | [04_stage2_and_mpra.md](docs/04_stage2_and_mpra.md) |
| **Tier 2a MPRA** | Bond 2024 THP-1 대식세포 MPRA | 전체 3,475개 / AG2 대조 253개 | AG1 bulk ATAC AUROC 0.77~0.81 > AG2 미세아교세포 0.74 $\approx$ 간세포 0.72 | [04_stage2_and_mpra.md](docs/04_stage2_and_mpra.md) |
| **Tier 2b MPRA** | Lee 2025 미세아교세포 MPRA (iMGL·HMC3) | 전체 11,161개 / AG2 대조 300개 | iMGL에서 AG1 접근성·AG2 모두 AUROC ~0.51; Bond 결과는 라이브러리 구성(THP-1) 효과 | [05_lee_microglia_mpra.md](docs/05_lee_microglia_mpra.md) |
| **Tier 1 양성 대조** | allele 수준 기능 확정 조절 변이 (Grade A~D) | 양성 32개 (AD 22·PD 5·PSP 5) vs 배경 263개 | 발현 세포 1위 0.44~0.48 ($p\le 0.004$); 내인성 Grade A+B 발현 부호 6/7·접근성 부호 9/10 ($p=0.011$) | [06_positive_controls.md](docs/06_positive_controls.md) |

### 다음 단계
- [ ] **Tier 3: 성체 뇌 세포별 eQTL 벤치마크** (SingleBrain 메타분석 / 도파민 뉴런 Jerber 2021) — 성체 뇌 세포 라벨과 내인성 발현 부호로 글루탐산 뉴런 세포 호출과 방향 일치율을 대표본에서 검증

---

## 저장소 구성

```text
├── docs/          # 설계 문서 및 단계별 실험·검증 보고서 (02 ~ 06)
├── src/agbd/      # AG2 API 클라이언트·캐시 로더, Ensembl hg38 참조 대조, 순열 평가 모듈
├── scripts/       # 데이터 수집, AG2 큐 실행, 단계별 벤치마크 스크립트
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

# 3) 기능 확정 양성 대조군 32개 층화 평가
.venv/Scripts/python scripts/build_positive_controls.py
.venv/Scripts/python scripts/run_ag2_queue.py --variants data/positive_controls.csv
.venv/Scripts/python scripts/eval_positive_controls.py
```

---

> 연구 및 학습 목적의 프로젝트이며 의료 진단에 사용할 수 없습니다.  
> AlphaGenome 출력물은 [AlphaGenome Terms](https://deepmind.google.com/science/alphagenome/terms)를 따르며, 원시 예측 결과(`data/cache/`, `data/results/`)는 저장소에 포함하지 않습니다.
