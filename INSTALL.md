# 설치 가이드

## 1. Python 버전 확인
Python 3.10.6 이상이 필요합니다.
```bash
python --version
```

## 2. 의존성 설치

### 방법 1: 개별 설치 (권장)
Windows에서 인코딩 문제가 있을 수 있으므로, 개별 패키지를 설치하는 것을 권장합니다:

```bash
pip install fastapi
pip install uvicorn[standard]
pip install python-multipart
pip install pandas
pip install numpy
pip install openpyxl
pip install mygene
pip install requests
pip install python-dotenv
pip install pydantic
```

### 방법 2: requirements.txt 사용
```bash
pip install -r requirements.txt
```

만약 인코딩 오류가 발생하면, `requirements.txt` 파일을 UTF-8 인코딩으로 저장하고 다시 시도하세요.

## 3. Ollama 설치 및 모델 다운로드

### Ollama 설치
- Windows: https://ollama.ai/download/windows 에서 다운로드
- 또는 명령어: 
  ```bash
  # Windows PowerShell (관리자 권한)
  winget install Ollama.Ollama
  ```

### 모델 다운로드
```bash
ollama pull qwen2.5:7b-instruct
```

### Ollama 서버 확인
```bash
# 서버 실행 확인
curl http://localhost:11434/api/tags
```

## 4. 서버 실행

```bash
uvicorn app.main:app --reload --host 0.0.0.0 --port 8000
```

또는

```bash
python -m uvicorn app.main:app --reload
```

## 5. 확인

브라우저에서 다음 주소를 열어 확인:
- API 문서: http://localhost:8000/docs
- 헬스 체크: http://localhost:8000/health
