# Public Omics Finder Copilot - 프로젝트 구조 설계

## 1. 전체 아키텍처

```
omics-copilot/
├── app/
│   ├── main.py                    # FastAPI 메인 서버
│   ├── core/
│   │   ├── diagnose.py            # 데이터 구조 진단 (기존)
│   │   ├── compare.py             # 데이터 비교 (기존)
│   │   ├── loaders.py             # 파일 로더 (기존, 개선 필요)
│   │   ├── mapping.py             # 유전자 ID 매핑 (개선 필요)
│   │   ├── standardize.py         # [NEW] 데이터 표준화 엔진
│   │   ├── gene_mapper.py         # [NEW] 강화된 유전자 ID 매핑 (Ensembl↔Entrez↔Symbol)
│   │   ├── dataset_finder.py      # [NEW] LLM 기반 데이터셋 탐색 가이드
│   │   └── interpreter.py         # [NEW] LLM 기반 해석 및 작용기전 분석
│   ├── schemas/
│   │   ├── diagnosis.py           # 진단 스키마 (기존)
│   │   ├── comparison.py          # 비교 스키마 (기존)
│   │   ├── standardization.py     # [NEW] 표준화 스키마
│   │   ├── dataset_finder.py      # [NEW] 데이터셋 탐색 스키마
│   │   └── interpretation.py      # [NEW] 해석 스키마
│   └── utils/
│       ├── llm_client.py          # [NEW] LLM 클라이언트 통합 (Ollama)
│       └── gene_db.py             # [NEW] 유전자 DB 캐싱 유틸
├── requirements.txt               # 의존성 패키지
├── .env.example                   # [NEW] 환경 변수 예시
└── README.md                      # 프로젝트 설명
```

## 2. 핵심 모듈 상세

### 2.1 유전자 ID 매핑 강화 (`core/gene_mapper.py`)

**목표**: 다양한 유전자 ID 타입 간 자동 매핑
- Ensembl ID ↔ Entrez ID ↔ Gene Symbol
- mygene 패키지 활용 (biothings.io API)
- 로컬 캐싱으로 성능 최적화
- 매핑 실패 시 부분 매핑도 지원

**주요 함수**:
- `map_to_symbol(ids: List[str], id_type: str) -> Dict[str, str]`
- `map_to_entrez(ids: List[str], id_type: str) -> Dict[str, str]`
- `map_to_ensembl(ids: List[str], id_type: str) -> Dict[str, str]`
- `normalize_gene_ids(df: pd.DataFrame, target_type: str = "symbol") -> pd.DataFrame`

### 2.2 데이터 표준화 엔진 (`core/standardize.py`)

**목표**: 다양한 형식의 데이터를 표준 형식으로 변환
- Site-agnostic (GEO, TCGA, 일반 CSV/Excel 등)
- 자동 orientation 감지 및 전치
- 유전자 ID 타입 감지 및 통일
- 메타데이터 컬럼 제거
- 최종: genes × samples, Symbol index, numeric values만

**주요 함수**:
- `standardize_dataframe(df: pd.DataFrame, diagnosis: DiagnosisResult) -> pd.DataFrame`
- `auto_detect_and_fix_orientation(df: pd.DataFrame) -> pd.DataFrame`
- `remove_metadata_columns(df: pd.DataFrame) -> pd.DataFrame`

### 2.3 LLM 기반 데이터셋 탐색 (`core/dataset_finder.py`)

**목표**: 연구자의 자연어 입력으로 적합한 데이터셋 탐색 전략 생성

**입력**: 타깃 조건 (유전자, 약물, 암종, 플랫폼 등)

**출력**:
- 검색 쿼리 제안 (GEO, TCGA, 일반 검색)
- 데이터 선별 기준 체크리스트
- 다운로드 시 주의사항
- 메타데이터 확인 포인트

**주요 함수**:
- `find_datasets(target_description: str, context: Dict) -> DatasetSearchResult`
- `generate_search_strategy(query: str) -> SearchStrategy`

### 2.4 LLM 기반 해석 (`core/interpreter.py`)

**목표**: 비교 결과를 바탕으로 작용기전, 유전자 연관성 분석

**입력**:
- 내부 데이터 진단 결과
- 외부 데이터 진단 결과
- 비교 분석 결과
- 통계적 차이 (선택)

**출력**:
- 데이터 신빙성 평가
- 작용기전(MoA) 관련 인사이트
- 연관된 유전자 패턴 분석
- 주의사항 및 한계점
- 향후 분석 제안

**주요 함수**:
- `interpret_comparison(comparison_result: CompareResult, internal_diag: DiagnosisResult, external_diag: DiagnosisResult) -> InterpretationResult`
- `analyze_mechanism(genes: List[str], comparison_stats: Dict) -> MechanismAnalysis`

### 2.5 LLM 클라이언트 (`utils/llm_client.py`)

**목표**: Ollama 통합 및 향후 확장 대비

**모델 선택 권장**:
- 로컬: Ollama Qwen2.5:7b (현재 사용 중, 무료, 빠름)
- 클라우드 대안: OpenAI GPT-4o-mini, Anthropic Claude 3 Haiku (비용 고려)
- 한국어 + 생명과학: Qwen2.5가 적합

**주요 함수**:
- `call_llm(prompt: str, system_prompt: str = None, model: str = None) -> str`
- `call_llm_streaming(prompt: str, callback) -> None`

## 3. API 엔드포인트 설계

### 3.1 기존 엔드포인트 유지
- `GET /health` - 헬스 체크
- `POST /diagnose-file` - 파일 진단
- `POST /compare` - 기본 비교
- `POST /compare-smart` - 스마트 비교 (표준화 포함)

### 3.2 새로운 엔드포인트

#### `POST /standardize`
- 파일을 표준 형식으로 변환
- 입력: 파일 업로드
- 출력: 표준화된 DataFrame (CSV 또는 JSON)

#### `POST /find-datasets`
- LLM 기반 데이터셋 탐색 가이드
- 입력: 타깃 설명 (JSON)
- 출력: 검색 전략, 체크리스트

#### `POST /interpret`
- 비교 결과 해석
- 입력: 비교 결과 ID 또는 직접 결과
- 출력: 해석 리포트

#### `POST /analyze-mechanism`
- 작용기전 분석
- 입력: 유전자 리스트, 비교 통계
- 출력: 작용기전 분석 결과

## 4. 데이터 흐름

```
1. 사용자 입력 (타깃 조건)
   ↓
2. LLM Dataset Finder → 검색 전략 생성
   ↓
3. 사용자가 데이터 다운로드 및 업로드
   ↓
4. Data Diagnosis → 구조 진단
   ↓
5. Data Standardization → 표준 형식 변환
   ↓
6. Gene ID Mapping → ID 통일 (Symbol로)
   ↓
7. Internal vs External Comparator → 비교 분석
   ↓
8. LLM Interpretation → 해석 리포트 생성
   ↓
9. Mechanism Analysis → 작용기전 분석
```

## 5. 기술 스택

### 5.1 핵심 라이브러리
- **FastAPI**: 웹 서버 프레임워크
- **pandas**: 데이터 처리
- **numpy**: 수치 계산
- **mygene**: 유전자 ID 매핑 (biothings.io)
- **requests**: HTTP 클라이언트 (LLM API 호출)

### 5.2 LLM
- **Ollama** (로컬): Qwen2.5:7b-instruct
  - 장점: 무료, 빠름, 오프라인 가능
  - 단점: 성능 제한 (7B 파라미터)

### 5.3 배포 환경
- 로컬/노트북: Python 3.10.6 + Ollama
- 서버 배포: 
  - Docker 컨테이너화 권장
  - Ollama는 별도 서비스로 운영
  - 또는 클라우드 LLM API 사용

## 6. 핵심 개선 사항

### 6.1 매칭률 문제 해결
1. **강화된 ID 매핑**: mygene로 Ensembl/Entrez/Symbol 자동 변환
2. **표준화 엔진**: 모든 데이터를 동일 형식으로 변환 후 비교
3. **부분 매칭 지원**: 완벽한 매칭이 안 될 때도 가능한 유전자만 비교

### 6.2 Site-agnostic 처리
1. **일반화된 로더**: GEO 전용 로직 최소화
2. **자동 감지**: 파일 구조만 보고 처리
3. **플랫폼 annotation 자동 감지**: Probe ID → Symbol 매핑 파일 자동 인식

### 6.3 LLM 통합
1. **데이터 탐색 가이드**: 어떤 사이트든 검색 전략 생성
2. **해석 및 분석**: 비교 결과를 연구자 관점으로 해석
3. **작용기전 분석**: 유전자 패턴 → MoA 추론

## 7. 구현 우선순위

### Phase 1 (핵심 기능)
1. ✅ 유전자 ID 매핑 강화 (`gene_mapper.py`)
2. ✅ 데이터 표준화 엔진 (`standardize.py`)
3. ✅ 기존 비교 로직 개선 (표준화 통합)

### Phase 2 (LLM 기능)
4. ✅ LLM 클라이언트 (`llm_client.py`)
5. ✅ 데이터셋 탐색 가이드 (`dataset_finder.py`)
6. ✅ 해석 모듈 (`interpreter.py`)

### Phase 3 (통합 및 최적화)
7. ✅ API 엔드포인트 통합
8. ✅ 에러 처리 및 로깅
9. ✅ 성능 최적화 (캐싱 등)
