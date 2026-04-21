# Public Omics Finder Copilot

LLM 기반 공공 오믹스 데이터 탐색·검증·해석 지원 시스템

## 프로젝트 개요

연구자들이 자신의 실험 데이터와 외부 공공 오믹스 데이터를 비교하고 해석할 수 있도록 지원하는 시스템입니다.

### 주요 특징

- **Site-agnostic**: GEO, TCGA, 또는 어떤 외부 데이터든 처리 가능
- **자동 표준화**: 다양한 형식의 데이터를 자동으로 표준 형식으로 변환
- **강화된 ID 매핑**: Ensembl ↔ Entrez ↔ Symbol 자동 변환
- **LLM 기반 해석**: 비교 결과를 바탕으로 작용기전(MoA) 및 유전자 연관성 분석

## 기술 스택

- **Python**: 3.10.6+
- **FastAPI**: 웹 서버 프레임워크
- **pandas**: 데이터 처리
- **mygene**: 유전자 ID 매핑
- **Ollama**: 로컬 LLM (Qwen2.5:7b-instruct)

## 설치

### 1. 의존성 설치

```bash
pip install -r requirements.txt
```

### 2. Ollama 설치 및 모델 다운로드

```bash
# Ollama 설치 (https://ollama.ai/)
# Windows: https://ollama.ai/download/windows

# 모델 다운로드
ollama pull qwen2.5:7b-instruct

# Ollama 서버 시작 (보통 자동으로 시작됨)
# 확인: http://localhost:11434
```

### 3. 환경 변수 설정 (선택)

`.env` 파일 생성 (또는 환경 변수 설정):

```env
OLLAMA_URL=http://localhost:11434/api/generate
OLLAMA_MODEL=qwen2.5:7b-instruct
```

## 실행

### 개발 서버 실행

```bash
uvicorn app.main:app --reload --host 0.0.0.0 --port 8000
```

### 서버 확인

- API 문서: http://localhost:8000/docs
- 헬스 체크: http://localhost:8000/health

## API 엔드포인트

### 기본

- `GET /health` - 서버 상태 확인
- `POST /report` - LLM 리포트 생성

### 데이터 진단 및 표준화

- `POST /diagnose-file` - 파일 구조 진단
- `POST /standardize` - 데이터 표준화 (genes × samples, Symbol index)

### 데이터 비교

- `POST /compare` - 기본 비교 (원본 데이터)
- `POST /compare-smart` - 스마트 비교 (자동 표준화 및 ID 매핑)
- `POST /compare-batch` - 배치 비교

### LLM 기반 기능

- `POST /find-datasets` - 데이터셋 탐색 전략 생성
- `POST /interpret` - 비교 결과 해석
- `POST /analyze-mechanism` - 작용기전 분석

## 사용 예시

### 1. 데이터 진단

```python
import requests

files = {'file': open('data.csv', 'rb')}
response = requests.post('http://localhost:8000/diagnose-file', files=files)
print(response.json())
```

### 2. 데이터 표준화

```python
files = {'file': open('data.csv', 'rb')}
response = requests.post(
    'http://localhost:8000/standardize',
    files=files,
    params={'target_gene_id': 'symbol', 'species': 'human'}
)
print(response.json())
```

### 3. 스마트 비교

```python
files = {
    'file_a': open('internal_data.csv', 'rb'),
    'file_b': open('external_data.csv', 'rb'),
}
response = requests.post('http://localhost:8000/compare-smart', files=files)
print(response.json())
```

### 4. 데이터셋 탐색

```python
data = {
    'target_description': 'TP53 유전자 발현 데이터',
    'context': {'species': 'human'}
}
response = requests.post('http://localhost:8000/find-datasets', json=data)
print(response.json())
```

### 5. 비교 결과 해석

```python
files = {
    'file_a': open('internal_data.csv', 'rb'),
    'file_b': open('external_data.csv', 'rb'),
}
response = requests.post('http://localhost:8000/interpret', files=files)
print(response.json())
```

## 프로젝트 구조

```
omics-copilot/
├── app/
│   ├── main.py                    # FastAPI 메인 서버
│   ├── core/
│   │   ├── diagnose.py            # 데이터 구조 진단
│   │   ├── compare.py             # 데이터 비교
│   │   ├── loaders.py             # 파일 로더
│   │   ├── mapping.py             # Probe → Symbol 매핑
│   │   ├── standardize.py         # 데이터 표준화
│   │   ├── gene_mapper.py         # 유전자 ID 매핑
│   │   ├── dataset_finder.py      # 데이터셋 탐색
│   │   └── interpreter.py         # 해석 및 작용기전 분석
│   ├── schemas/                   # Pydantic 스키마
│   └── utils/
│       └── llm_client.py          # LLM 클라이언트
├── requirements.txt
└── README.md
```

## 주요 모듈 설명

### 1. `core/standardize.py`
- 다양한 형식의 데이터를 표준 형식으로 변환
- genes × samples 형식, Symbol index, numeric values만

### 2. `core/gene_mapper.py`
- Ensembl ↔ Entrez ↔ Symbol 자동 변환
- mygene 패키지 활용

### 3. `core/dataset_finder.py`
- LLM 기반 데이터셋 탐색 전략 생성
- GEO, TCGA, 일반 검색 쿼리 제안

### 4. `core/interpreter.py`
- 비교 결과 해석
- 작용기전(MoA) 분석

## 주의사항

- Ollama 서버가 실행 중이어야 LLM 기능 사용 가능
- mygene API는 인터넷 연결 필요 (biothings.io)
- 대용량 파일 처리 시 시간이 걸릴 수 있음

## 라이선스

MIT License

## 기여

이슈 및 풀 리퀘스트 환영합니다.
