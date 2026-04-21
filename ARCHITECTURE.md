# Omics Copilot 프로젝트 구조 및 코딩 흐름 분석

## 📋 프로젝트 개요

**Omics Copilot**은 LLM 기반 공공 오믹스 데이터 탐색·검증·해석 지원 시스템입니다. 연구자들이 자신의 실험 데이터와 외부 공공 데이터(GEO, TCGA 등)를 비교하고 해석할 수 있도록 지원합니다.

### 핵심 기능
- 다양한 형식의 오믹스 데이터 자동 처리 (GEO, TCGA, CSV/Excel)
- 유전자 ID 자동 매핑 (Ensembl ↔ Entrez ↔ Symbol)
- 데이터 표준화 및 비교 분석
- LLM 기반 해석 및 작용기전(MoA) 분석
- 시각화 (PCA, Heatmap, Volcano Plot 등)

---

## 🏗️ 전체 아키텍처

### 디렉토리 구조
```
omics-copilot/
├── app/
│   ├── main.py                 # FastAPI 메인 서버 (엔드포인트 정의)
│   ├── core/                   # 핵심 비즈니스 로직
│   │   ├── diagnose.py         # 데이터 구조 진단
│   │   ├── compare.py          # 데이터 비교
│   │   ├── loaders.py          # 파일 로더 (CSV, Excel, GEO)
│   │   ├── mapping.py          # Probe → Symbol 매핑
│   │   ├── standardize.py      # 데이터 표준화
│   │   ├── gene_mapper.py      # 유전자 ID 매핑 (Ensembl/Entrez/Symbol)
│   │   ├── value_compare.py    # 값 기반 비교 (PCA, 상관관계, DEG)
│   │   ├── interpreter.py      # LLM 기반 해석
│   │   ├── moa_analysis.py     # 작용기전 분석
│   │   └── dataset_finder.py   # 데이터셋 탐색 전략
│   ├── schemas/                # Pydantic 스키마 (데이터 모델)
│   │   ├── diagnosis.py
│   │   ├── comparison.py
│   │   ├── interpretation.py
│   │   └── dataset_finder.py
│   ├── visualization/          # 시각화 모듈
│   │   └── plots.py            # PCA, Heatmap, Volcano Plot 생성
│   ├── utils/                  # 유틸리티
│   │   └── llm_client.py       # Ollama LLM 클라이언트
│   └── templates/              # HTML 템플릿
│       └── plots.html          # 시각화 웹 인터페이스
├── requirements.txt
├── README.md
└── PROJECT_STRUCTURE.md
```

---

## 🔄 데이터 처리 흐름 (핵심 파이프라인)

### `/interpret-plus-plots` 엔드포인트의 전체 흐름

이 엔드포인트가 프로젝트의 핵심이며, 파일 업로드부터 시각화까지 전 과정을 처리합니다.

```
1. 파일 업로드
   ↓
2. 파일 로딩 및 진단
   ↓
3. 데이터 표준화
   ↓
4. 유전자 정렬 및 공통 유전자 추출
   ↓
5. 통계 분석 (PCA, 상관관계, DEG)
   ↓
6. LLM 기반 해석
   ↓
7. MoA 분석
   ↓
8. 시각화 생성
   ↓
9. 결과 반환 (JSON + PNG 이미지)
```

---

## 📝 상세 단계별 설명

### 1단계: 파일 로딩 (`load_any_omics_df`)

**위치**: `app/main.py` (line 176-214)

**기능**:
- CSV, Excel, GEO Series Matrix 형식 자동 감지
- GEO 형식인 경우 플랫폼 파일(platform_file)로 Probe ID → Symbol 변환
- 일반 파일은 `load_df_generic`으로 직접 로딩

**주요 함수**:
- `load_geo_series_matrix()`: GEO Series Matrix 텍스트 파싱
- `load_platform_annotation()`: 플랫폼 어노테이션 파일 로딩
- `build_probe_to_symbol_map()`: Probe → Symbol 매핑 테이블 생성
- `geo_probe_table_to_symbol()`: GEO 데이터를 Symbol 기준으로 변환

**출력**:
- `df_raw`: 원본 DataFrame
- `meta`: 로딩 메타데이터 (파일명, 사용한 매핑 여부 등)

---

### 2단계: 데이터 진단 (`diagnose_dataframe`)

**위치**: `app/core/diagnose.py`

**기능**:
- 데이터 구조 자동 분석
- Orientation 감지 (genes × samples vs samples × genes)
- 스케일 감지 (log2, linear 등)
- 유전자 ID 타입 감지 (Symbol, Ensembl, Entrez 등)

**출력**: `DiagnosisResult` (Pydantic 모델)
- 데이터 형태, 스케일, ID 타입 등의 메타데이터

---

### 3단계: 데이터 표준화 (`standardize_dataframe`)

**위치**: `app/core/standardize.py`

**기능**:
- 진단 결과를 바탕으로 표준 형식으로 변환
- Orientation 자동 전치 (항상 genes × samples)
- 유전자 ID 타입 통일 (기본: Symbol, `gene_mapper.py` 사용)
- 메타데이터 컬럼 제거
- log2 변환 (필요시)

**표준화 결과**:
- Index: Gene Symbol
- Columns: Sample IDs
- Values: 숫자만 (log2 변환된 발현값)

**주요 함수**:
- `standardize_dataframe()`: 메인 표준화 함수
- `map_to_symbol()` (from `gene_mapper.py`): ID 타입 변환

---

### 4단계: 데이터 정렬 및 공통 유전자 추출

**위치**: `app/core/value_compare.py` → `align_on_common_genes()`

**기능**:
- 두 데이터셋의 공통 유전자만 추출
- 최소 공통 유전자 수 검증 (`min_common_genes` 파라미터)
- 유전자 순서 정렬

**출력**:
- `a_aligned`, `b_aligned`: 정렬된 DataFrame
- `common_genes`: 공통 유전자 리스트

---

### 5단계: 통계 분석

**위치**: `app/core/value_compare.py`

#### 5-1. 상관관계 분석 (`correlation_report`)
- 유전자별 평균값 간 상관관계 계산
- 상위 분산 유전자(`top_var_n`)만 사용

#### 5-2. PCA 분석 (`pca_report` / `pca_report_combined`)
- **separate 모드**: 각 데이터셋별로 독립적으로 PCA 수행
- **combined 모드**: 두 데이터셋을 합쳐서 PCA 수행 (배치 효과 확인에 유용)
- 주성분 좌표 및 설명 분산 비율 반환

#### 5-3. 차등 발현 유전자(DEG) 분석 (`differential_genes_with_direction`)
- 유전자별 fold change 계산 (log2)
- 통계 검정 (t-test 등)
- 상위 유전자 추출 (up/down 구분)
- 미토콘드리아, 리보솜, housekeeping 유전자 필터링 옵션

---

### 6단계: 데이터 비교 (`compare_dataframes`)

**위치**: `app/core/compare.py`

**기능**:
- 두 표준화된 데이터셋의 구조적 비교
- 컬럼/인덱스 매칭률 계산
- 호환성 평가

**출력**: `CompareResult` (Pydantic 모델)
- 매칭률, 호환성, 메타데이터

---

### 7단계: LLM 기반 해석 (`interpret_comparison`)

**위치**: `app/core/interpreter.py`

**기능**:
- 비교 결과를 바탕으로 LLM(Ollama Qwen2.5)이 해석
- 데이터 신빙성 평가
- 작용기전(MoA) 관련 인사이트 생성
- 주의사항 및 한계점 분석

**프롬프트 구조**:
```
시스템 프롬프트: 전문가 역할 정의
사용자 프롬프트: 비교 결과 데이터 (JSON 형식)
```

**출력**: `InterpretationResult`
- summary: 전체 요약
- credibility_assessment: 신빙성 평가
- mechanism_insights: 유전자별 인사이트
- limitations: 한계점
- recommendations: 제안사항

**LLM 호출**:
- `app/utils/llm_client.py`의 `call_llm()` 함수 사용
- Ollama API (`http://localhost:11434/api/generate`) 호출
- JSON 응답 파싱 및 검증

---

### 8단계: MoA (작용기전) 분석

**위치**: `app/core/moa_analysis.py`

**기능**:
- 차등 발현 유전자 기반 pathway enrichment
- 유전자 세트 점수 계산
- 작용기전 가설 생성

**주요 함수**:
- `pathway_enrichment()`: KEGG/GO pathway enrichment (mygene API 사용)
- `score_gene_sets()`: 유전자 세트별 점수 계산
- `generate_moa_hypothesis()`: LLM 기반 가설 생성

---

### 9단계: 시각화 생성

**위치**: `app/visualization/plots.py`

**생성되는 플롯**:
1. **PCA Scatter Plot**: 주성분 분석 결과
   - separate: 각 데이터셋별 플롯
   - combined: 통합 플롯
2. **Gene Mean Correlation Plot**: 유전자 평균값 상관관계
3. **Top Differential Heatmap**: 상위 차등 유전자 히트맵
4. **Volcano Plot**: log2FC vs -log10(p-value)

**이미지 형식**:
- Matplotlib로 생성 후 Base64 인코딩
- PNG 바이너리 → Base64 문자열 변환

**함수**:
- `plot_pca_scatter_from_report()` / `plot_pca_scatter_combined_from_report()`
- `plot_gene_mean_correlation()`
- `plot_top_diff_heatmap()`
- `plot_volcano_from_diff_rows()`
- `to_base64_png()`: 이미지를 Base64로 변환

---

### 10단계: 결과 반환

**위치**: `app/main.py` → `InterpretPlusPlotsResponse`

**응답 구조**:
```python
{
    "status": "ok",
    "interpretation": InterpretationResult,  # LLM 해석
    "compare_on_standardized": CompareResult,  # 비교 결과
    "standardization": dict,  # 표준화 메타데이터
    "common_genes": dict,  # 공통 유전자 정보
    "value_based": dict,  # PCA, 상관관계 등
    "plots": {
        "pca_scatter_png_b64": "base64...",
        "gene_mean_correlation_png_b64": "base64...",
        "top_diff_heatmap_png_b64": "base64...",
        "volcano_png_b64": "base64..."
    },
    "plots_meta": dict,  # 플롯 메타데이터
    "moa_analysis": dict,  # MoA 분석 결과
    "viz_data": dict,  # 시각화 원본 데이터 (Plotly용)
    "debug": dict  # 디버그 정보
}
```

**viz_data 구조** (Plotly 클라이언트 시각화용):
- `pca`: PCA 좌표 데이터
- `top_diff_table`: 상위 차등 유전자 테이블
- `correlation`: 상관관계 데이터

---

## 🎨 프론트엔드 (웹 인터페이스)

### `plots.html` 구조

**위치**: `app/templates/plots.html`

**기능**:
- 파일 업로드 UI (file_a, file_b, platform_file)
- 파라미터 설정 (pca_mode, heatmap_top_k 등)
- API 호출 (`/interpret-plus-plots`)
- 결과 시각화

**시각화 라이브러리**:
- **Plotly.js** (CDN): 인터랙티브 플롯 (PCA, Volcano)
  - `plotPcaFromViz()`: PCA 플롯 렌더링
  - `plotVolcanoFromRows()`: Volcano 플롯 렌더링
- **Base64 이미지**: 서버 생성 PNG (Heatmap, Correlation)

**주요 JavaScript 함수**:
- `run()`: API 호출 및 결과 처리
- `renderDiffTable()`: 차등 유전자 테이블 렌더링
- `plotPcaFromViz()`: Plotly PCA 플롯
- `plotVolcanoFromRows()`: Plotly Volcano 플롯
- `b64ToImg()`: Base64 이미지 표시

**결과 표시 섹션**:
1. LLM 해석 요약 (summary, credibility)
2. PCA + Volcano Plot (Plotly)
3. Top Differential Genes Table
4. Server PNG (4개 이미지)
5. MoA / LLM Raw (JSON)

---

## 🔌 주요 API 엔드포인트

### 핵심 엔드포인트

#### 1. `POST /interpret-plus-plots` ⭐ **메인 엔드포인트**
- 파일 2개 업로드 → 전체 분석 파이프라인 실행
- 반환: 해석 + 시각화 + MoA 분석

#### 2. `POST /diagnose-file`
- 파일 구조 진단
- 반환: 데이터 형태, 스케일, ID 타입

#### 3. `POST /standardize`
- 데이터 표준화
- 반환: 표준화된 CSV

#### 4. `POST /compare`
- 두 데이터셋 비교
- 반환: 비교 결과

#### 5. `POST /find-datasets`
- LLM 기반 데이터셋 탐색 전략 생성
- 반환: 검색 쿼리, 체크리스트

#### 6. `POST /analyze-mechanism`
- 작용기전 분석
- 반환: MoA 가설

#### 7. `GET /plots-view`
- 시각화 웹 인터페이스 (HTML)

#### 8. `GET /health`
- 서버 상태 확인 (Ollama 연결 상태 포함)

---

## 🧩 주요 모듈 상세

### `app/core/standardize.py`
**책임**: 데이터 형식 표준화
- Orientation 자동 전치
- 유전자 ID 타입 통일
- log2 변환

### `app/core/gene_mapper.py`
**책임**: 유전자 ID 매핑
- Ensembl ↔ Entrez ↔ Symbol 변환
- mygene 패키지 활용 (biothings.io API)
- 매핑 실패 시 부분 매핑 지원

### `app/core/value_compare.py`
**책임**: 값 기반 통계 분석
- 공통 유전자 정렬
- PCA 분석
- 상관관계 분석
- 차등 발현 유전자 분석

### `app/core/interpreter.py`
**책임**: LLM 기반 해석
- 비교 결과 해석
- 신빙성 평가
- 인사이트 생성

### `app/core/moa_analysis.py`
**책임**: 작용기전 분석
- Pathway enrichment
- 유전자 세트 점수
- MoA 가설 생성

### `app/utils/llm_client.py`
**책임**: LLM 통신
- Ollama API 호출
- 프롬프트 전송
- 응답 파싱

### `app/visualization/plots.py`
**책임**: 시각화 생성
- Matplotlib 플롯 생성
- Base64 인코딩

---

## 🔄 데이터 변환 파이프라인 요약

```
원본 파일 (다양한 형식)
    ↓
[loaders.py] 파일 로딩
    ↓
[diagnose.py] 구조 진단
    ↓
[standardize.py] 표준화
    ↓
[gene_mapper.py] ID 매핑 (필요시)
    ↓
표준 형식: genes × samples, Symbol index, log2 values
    ↓
[value_compare.py] 통계 분석
    ↓
[compare.py] 구조 비교
    ↓
[interpreter.py] LLM 해석
    ↓
[moa_analysis.py] MoA 분석
    ↓
[plots.py] 시각화 생성
    ↓
최종 결과 (JSON + PNG)
```

---

## 🛠️ 기술 스택

- **백엔드**:
  - FastAPI: 웹 프레임워크
  - pandas: 데이터 처리
  - numpy: 수치 계산
  - mygene: 유전자 ID 매핑
  - matplotlib: 시각화
  - Pydantic: 데이터 검증

- **LLM**:
  - Ollama (로컬): Qwen2.5:7b-instruct
  - API: `http://localhost:11434/api/generate`

- **프론트엔드**:
  - HTML + JavaScript (Vanilla)
  - Plotly.js (CDN): 인터랙티브 플롯
  - Jinja2 템플릿

---

## 📊 핵심 개념 정리

### 1. 표준화 (Standardization)
- 목적: 다양한 형식의 데이터를 동일한 형식으로 변환
- 결과: `genes × samples`, `Symbol index`, `numeric values only`

### 2. 정렬 (Alignment)
- 목적: 두 데이터셋의 공통 유전자만 추출하여 비교 가능하게 만듦
- 결과: `a_aligned`, `b_aligned` (동일한 인덱스)

### 3. 차등 발현 유전자 (DEG)
- 목적: 두 조건 간 발현 차이가 큰 유전자 식별
- 계산: log2 fold change, 통계 검정 (p-value, q-value)
- 결과: `up_in_a`, `down_in_a` 리스트

### 4. PCA (주성분 분석)
- 목적: 고차원 데이터의 차원 축소 및 시각화
- 모드:
  - `separate`: 각 데이터셋별 독립 분석
  - `combined`: 통합 분석 (배치 효과 확인)

### 5. MoA (작용기전, Mechanism of Action)
- 목적: 유전자 발현 패턴으로부터 약물/처리 조건의 작용 메커니즘 추론
- 방법: Pathway enrichment + LLM 기반 가설 생성

---

## 🎯 코드 실행 흐름 예시

### 사용자가 `plots.html`에서 "Run" 버튼 클릭 시:

1. **프론트엔드** (`plots.html`):
   ```javascript
   run() 함수 실행
   → FormData 생성 (file_a, file_b, platform_file)
   → fetch('/interpret-plus-plots?params...', {method: 'POST', body: FormData})
   ```

2. **백엔드** (`app/main.py`):
   ```python
   @app.post("/interpret-plus-plots")
   async def interpret_plus_plots(...)
   → load_any_omics_df()  # 파일 로딩
   → diagnose_dataframe()  # 진단
   → standardize_dataframe()  # 표준화
   → align_on_common_genes()  # 정렬
   → correlation_report(), pca_report()  # 통계
   → compare_dataframes()  # 비교
   → interpret_comparison()  # LLM 해석
   → moa_analysis  # MoA
   → plots 생성  # 시각화
   → InterpretPlusPlotsResponse 반환
   ```

3. **프론트엔드** (응답 처리):
   ```javascript
   data = await res.json()
   → plotPcaFromViz(data.viz_data.pca)  # Plotly PCA
   → plotVolcanoFromRows(diff_rows)  # Plotly Volcano
   → renderDiffTable(rows)  # 테이블
   → b64ToImg(imgPca, data.plots.pca_scatter_png_b64)  # PNG 이미지
   ```

---

## 🔍 디버깅 및 확장 포인트

### 주요 설정 파라미터 (`/interpret-plus-plots`)
- `target_gene_id`: "symbol" (기본값)
- `species`: "human" (기본값)
- `min_common_genes`: 200 (최소 공통 유전자 수)
- `top_var_n`: 500 (상관관계 분석용 상위 분산 유전자 수)
- `heatmap_top_k`: 30 (히트맵에 표시할 상위 유전자 수)
- `pca_mode`: "separate" | "combined"
- `remove_mt`, `remove_ribo`, `remove_housekeeping`: 필터링 옵션

### 확장 가능한 부분
- 새로운 파일 형식 지원: `loaders.py`에 로더 추가
- 새로운 시각화: `visualization/plots.py`에 함수 추가
- LLM 모델 변경: `utils/llm_client.py`에서 API 엔드포인트 변경
- 추가 통계 분석: `core/value_compare.py`에 함수 추가

---

## 📚 참고 문서

- `README.md`: 프로젝트 개요 및 설치 방법
- `PROJECT_STRUCTURE.md`: 구조 설계 문서
- `INSTALL.md`: 설치 가이드 (있는 경우)

---

이 문서는 프로젝트의 전체적인 구조와 데이터 흐름을 이해하는 데 도움이 됩니다. 특정 모듈에 대해 더 자세한 설명이 필요하면 해당 파일을 직접 확인하세요.