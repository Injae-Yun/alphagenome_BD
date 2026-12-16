# alphagenome_BD

**질문: AlphaGenome 2의 세포 유형 해상도는 AD/PD 위험 변이 해석에서 AG1의 약한 결과(Choi & Jeong 2026: PIP 추적 ρ=0.018)를 뒤집는가?**

[Choi & Jeong (medRxiv, 2026-10)](https://sciety.org/articles/activity/10.64898/2026.10.07.26364928)은 AG1 기반 AlphaGenome Atlas 점수가 AD 미세매핑 결과(PIP)와 거의 상관이 없다고 보고했습니다(ρ=0.018). 이 프로젝트는 같은 분석을 재현한 뒤, 뇌 세포 유형 조건을 쓰는 **AlphaGenome 2**와 뇌 특화 모델(ChromBPNet 등)을 같은 정답 세트(미세매핑, MPRA, 뇌 세포 eQTL)로 비교합니다. AlphaGenome을 적용한 선행 연구가 없는 **파킨슨(PD)**도 함께 다룹니다.

## 진행 상황

- [x] 조사: [docs/research.md](docs/research.md)
- [x] 검증 설계: [docs/validation.md](docs/validation.md)
- [x] 레퍼런스 조사: [docs/references.md](docs/references.md)
- [x] Tier 1 양성 대조군: [docs/tier1_results.md](docs/tier1_results.md)
  - BIN1 rs6733839: 미세아교세포 특이적 BIN1 증가 예측. 문헌과 일치한다.
- [x] AD/PD credible set 수집 (Open Targets, SuSiE-inf)
- [x] AG1 Atlas 기준선과 교란 요인 통제 (TSS 거리, 코딩 변이, 순열 null): [docs/02_atlas_baseline.md](docs/02_atlas_baseline.md)
  - Choi & Jeong의 약한 결과를 대체로 재현했다(그들도 완전한 null은 아니고 ρ=0.018, p=0.003의 약한 신호였다). 예외는 AD DNase 점수의 top-1 0.50 (무작위 0.27, p=0.006)이다.
- [x] AG2 파일럿: credible set 36개, 변이 170개, 세포 조건 6개 → AD에서는 AG1과 차이 없음, PD는 시사점만: [docs/03_ag2_pilot.md](docs/03_ag2_pilot.md)
- [x] 2단계 set 보강: AD 8개·PD 6개 GWAS를 합쳐 최대 PIP ≥ 0.5인 set만 (AD 38·PD 11) → 여전히 신호 없음: [docs/04_stage2_and_mpra.md](docs/04_stage2_and_mpra.md)
- [x] Tier 2: MPRA (Bond 2024, THP-1) 벤치마크 → AG1 bulk ATAC AUROC 0.81, AG2 미세아교세포 scATAC 0.74, 미세아교세포−간세포 0.60. 세포 해상도의 추가 기여는 미미 (단, 이 결과는 THP-1 데이터에 한정됨, docs/05 참조): 같은 문서
- [x] Tier 2 재검증: Lee 2025 미세아교세포 MPRA(Choi & Jeong이 쓴 데이터) → iPSC 미세아교세포에서는 AG1 접근성·AG2 모두 AUROC 0.5. Bond 결과는 THP-1 한정: [docs/05_lee_microglia_mpra.md](docs/05_lee_microglia_mpra.md)
- [x] Tier 1 재구축: 기능이 확정된 조절 변이 32개(AD 22·PD 5·PSP 5)를 4단계 방향 등급(Grade A~D)으로 층화해 배경 263개 변이에 대고 평가 → 효과 크기는 AG1≥AG2, 유전자 순위는 거리의 재현. 단 (i) **발현 출력의 세포 1위 비율 0.44(실측 트랙 단독 0.48, p=0.0015) vs null 0.20~0.21, 같은 유전자의 이웃 변이 대비도 3배**(미세아교세포·도파민 뉴런 작동, 글루탐산 뉴런 실패; scATAC는 실측 트랙만 써도 0.18로 세포 신호 없음), (ii) 방향(부호)은 이종 세포주 리포터(Grade C, 12/18=0.67)와 분리하면 **내인성 근거 변이(Grade A+B)에서 총발현 6/7(0.86, 간세포 대비 진폭 4.2~4.6배), 국소 크로마틴(scATAC) 9/10(0.90, p=0.011)** 일치: [docs/06_positive_controls.md](docs/06_positive_controls.md)
- [ ] Tier 2b: 효과 방향(부호) 일치율 (부호 있는 AG2 피처 필요)
- [ ] Tier 2c: Cooper 2022 MPRA
- [ ] Tier 3: 뇌 세포 eQTL (Bryois 2022 / Fujita 2024) 벤치마크

## 실행

```bash
python -m venv .venv && .venv/Scripts/pip install -r requirements.txt
cp .env.example .env   # ALPHAGENOME_API_KEY 입력 (https://alphagenome.google/api)
.venv/Scripts/python scripts/list_conditions.py
.venv/Scripts/python scripts/tier1_positive_controls.py
.venv/Scripts/python scripts/fetch_credible_sets.py
.venv/Scripts/python scripts/atlas_scores.py
.venv/Scripts/python scripts/eval_atlas_baseline.py
```

> 연구 및 학습 목적의 프로젝트입니다. 의료 진단에 사용할 수 없습니다.
> AlphaGenome 출력물은 [AlphaGenome Terms](https://deepmind.google.com/science/alphagenome/terms)를 따릅니다. 원시 예측 결과(`data/results/`)는 저장소에 포함하지 않습니다.
