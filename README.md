# alphagenome_BD

**AlphaGenome 2**로 알츠하이머(AD)·파킨슨(PD) 위험 변이가 **어느 뇌 세포에서, 어떤 유전자를, 어느 방향으로** 바꾸는지 예측하고, 예측 결과를 독립적인 실험 데이터(MPRA, 세포 유형별 eQTL)로 검증하는 프로젝트입니다.

## 진행 상황

- [x] 조사: [docs/research.md](docs/research.md)
- [x] 검증 설계: [docs/validation.md](docs/validation.md)
- [x] Tier 1 양성 대조군: [docs/tier1_results.md](docs/tier1_results.md)
  - BIN1 rs6733839: 미세아교세포 특이적 BIN1 증가 예측. 문헌과 일치한다.
- [ ] 배경 분포 기반 점수 정규화
- [ ] Tier 2: MPRA (Cooper 2022) 벤치마크
- [ ] Tier 3: 뇌 세포 eQTL (Bryois 2022 / Fujita 2024) 벤치마크

## 실행

```bash
python -m venv .venv && .venv/Scripts/pip install -r requirements.txt
cp .env.example .env   # ALPHAGENOME_API_KEY 입력 (https://alphagenome.google/api)
.venv/Scripts/python scripts/list_conditions.py
.venv/Scripts/python scripts/tier1_positive_controls.py
```

> 연구 및 학습 목적의 프로젝트입니다. 의료 진단에 사용할 수 없습니다.
> AlphaGenome 출력물은 [AlphaGenome Terms](https://deepmind.google.com/science/alphagenome/terms)를 따릅니다. 원시 예측 결과(`data/results/`)는 저장소에 포함하지 않습니다.
