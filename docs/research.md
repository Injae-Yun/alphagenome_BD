# AlphaGenome 2 조사 노트

조사일: 2026-12-15

## 1. 무엇인가

- **AlphaGenome 2 (AG2)**: Google DeepMind가 2026-11-11에 공개한 DNA 서열 모델로, 유전자 변이가 세포 수준에서 어떤 효과를 내는지 예측한다.
  - 블로그: https://deepmind.google/blog/alphagenome-2-deciphering-how-cells-read-dna-to-better-understand-disease/
  - 논문(bioRxiv, 동료 심사 전): https://www.biorxiv.org/content/10.64898/2026.11.11.765857
- **"질병 시뮬레이션"은 아니다.** 변이 하나가 특정 세포 유형에서 유전자 발현, 크로마틴, 스플라이싱, 메틸레이션 등을 어떻게 바꾸는지 예측하는 모델이다. 질병 위험도를 직접 출력하지 않는다. 질병과 연결하려면 GWAS, ClinVar 같은 외부 데이터를 붙여서 해석해야 한다.
- **전작 AlphaGenome (AG1)**: 2025-06 발표, Nature 게재. AG1은 조직(bulk) 단위로 예측했고, AG2는 세포 유형 단위로 예측한다.

## 2. AG2의 핵심 특징

| 항목 | 내용 |
|---|---|
| 입력 | DNA 서열(최대 1 Mb) + 종(사람/생쥐) + **조건(condition)**: 조직, 세포 유형, 세포 상태 중 하나 |
| 조건 지정 방식 | ① 카탈로그에 있는 온톨로지 ID 사용 (예: `UBERON:0000178_CL:0001054` = 혈액 CD14+ 단핵구)<br>② 사용자의 scRNA-seq 데이터로 지정 (최대 256개 세포, raw UMI count AnnData) |
| 학습 데이터 | 단일세포 프로파일 1억 700만 개 이상, 68개 조직, 사람과 생쥐 |
| 출력 (AG1에서 이어진 것) | RNA-seq, CAGE, 히스톤 변형, 크로마틴 접근성, TF ChIP-seq, 스플라이싱, contact map |
| 출력 (AG2에서 새로 추가) | `SC_GENE_EXPRESSION(_DENOISED)`, `SC_ATAC`, `METHYLATION`, `CELL_EMBEDDINGS`, 측정되지 않은 트랙의 imputation |
| 제거된 출력 | `PROCAP` (대신 CAGE 사용) |
| 점수 | `raw_score`만 제공한다. AG1에 있던 `quantile_score`는 없으므로 정규화는 직접 해야 한다. |

### 성능 (블로그 수치)

- TenK10K(면역세포 28종 단일세포 eQTL)에서 원인 변이 식별률이 **30%**로, 비교 모델의 16%보다 높다. 발현 증감 방향 예측은 **43%**로, 비교 모델의 23%보다 높다.
- IBD 사례(rs2836882)에서 장 대식세포의 ETS2 발현이 증가한다는 결과를 재현했다.

## 3. 접근 방법

- **API 키 발급**: https://alphagenome.google/api (비상업 연구 용도는 무료)
- **설치**: `pip install alphagenome`. AG1과 같은 클라이언트를 쓰고, 모듈 경로로 버전을 고른다.
- **문서와 튜토리얼**: https://www.alphagenomedocs.com/
- **모델 코드와 가중치**: https://github.com/google-deepmind/alphagenome_research (JAX 구현). Hugging Face와 Kaggle에 가중치가 게이트 접근으로 공개되어 있다(비상업 라이선스). 다만 문서는 API 사용을 권장한다.
- **쿼터**: 구체적인 수치는 공개되지 않았다. 문서에는 "수천 건 규모에 적합하고, 수백만 건은 아니다"라고만 적혀 있다.
- **상업 용도**: Google Cloud를 통한 private preview로만 제공된다.

```python
from alphagenome.data import genome
from alphagenome.models.v2 import dna_client, variant_scorers

model = dna_client.create(API_KEY)
condition = 'UBERON:0000178_CL:0001054'  # CD14+ monocytes in blood
variant = genome.Variant(chromosome='chr2', position=219243701,
                         reference_bases='C', alternate_bases='T')
interval = variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)

scores = model.score_variant(
    interval=interval, variant=variant, condition=condition,
    variant_scorers=[variant_scorers.RECOMMENDED_VARIANT_SCORERS['RNA_SEQ']],
)
df = variant_scorers.tidy_scores([scores])
```

- 여러 건을 한 번에 처리하려면 `score_variants` / `predict_variants`에 `conditions=[...]`를 넘긴다.
- 사용할 수 있는 조건 목록은 `model.supported_conditions()`, 트랙 메타데이터는 `model.observed_metadata()`로 조회한다.
- AG1을 계속 쓰는 경우: 조건 없이 모든 조직을 한 번에 점수화하고 싶을 때.

## 4. 미리 계산된 데이터

- **AlphaGenome Atlas**: 가능한 모든 단일 염기 치환(약 90억 개)에 대한 사전 계산 점수와 AVI(AlphaGenome Variant Impact) 점수를 제공한다.
  - 웹: https://alphagenome.google/atlas
  - API: https://www.alphagenomedocs.com/api/atlas.html
  - 논문: Cheng et al. 2026, medRxiv
  - Atlas 조회는 모델을 직접 호출할 때보다 쿼터 여유가 크다.
- **AG2 GWAS 사전 계산 결과**: 블로그에는 수백 개 세포/조직 조건에 대해 계산했다고 나와 있다. 하지만 다운로드 위치는 확인하지 못했다.

## 5. 약관 (포트폴리오 공개 전 반드시 확인)

- README 요약 기준:
  - 출력물과 Atlas 정보는 **비상업 용도로만** 쓸 수 있다.
  - 출력물로 **다른 ML 모델을 학습시키는 것은 금지**된다.
  - **임상 의사결정에는 사용할 수 없다.**
- **출력물을 공개해도 되는지는 확인하지 못했다.** 약관 페이지(https://deepmind.google.com/science/alphagenome/terms)는 JS 렌더링이라 자동으로 읽을 수 없었다. 브라우저로 직접 열어 확인해야 할 항목:
  - 예측 결과(CSV, 그림)를 공개 GitHub에 올려도 되는지
  - 공개 웹 데모에서 결과를 보여줘도 되는지
  - 출처 표기와 면책 문구 요구사항
- API 키는 절대 커밋하지 않는다 (`.env` 사용, `.gitignore` 처리).

## 6. 사이드 프로젝트 아이디어

1. **GWAS 변이 → 세포 유형 효과 탐색기** (추천)
   - GWAS Catalog에서 특정 질환(IBD, 제2형 당뇨, 류마티스 등)의 lead SNP을 수백 개 가져온다.
   - 면역 및 관련 세포 조건 여러 개에서 AG2로 점수를 매긴다.
   - "어떤 세포에서 어떤 유전자가 영향을 받는가"를 순위로 정리하고, 결과를 캐싱해 대시보드로 시각화한다.
   - eQTL 데이터(GTEx, eQTL Catalogue)와 방향 일치율을 비교해 검증한다. 이 검증 파트가 포트폴리오의 핵심이다.
2. **비코딩 VUS 우선순위 벤치마크**
   - ClinVar의 비코딩 pathogenic/benign 변이를 대상으로 AG1 Atlas AVI와 AG2 점수의 AUROC를 비교한다.
3. **블로그 사례 재현 + 확장**
   - ETS2(IBD) vignette를 재현한 뒤, 같은 방법을 다른 locus에 적용한다.
4. **변이 해석 에이전트**
   - rsID를 입력하면 AG2 API, Ensembl, GWAS Catalog를 조회해 근거와 함께 요약 리포트를 생성하는 LLM 에이전트.
