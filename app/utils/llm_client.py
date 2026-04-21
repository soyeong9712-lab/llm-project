# app/utils/llm_client.py
from __future__ import annotations

import os
import re
from typing import Optional, Callable, Dict, Any

import requests
from dotenv import load_dotenv

load_dotenv()

OLLAMA_URL = os.getenv("OLLAMA_URL", "http://localhost:11434/api/generate")
OLLAMA_MODEL = os.getenv("OLLAMA_MODEL", "qwen2.5:7b-instruct")


# --- language detection (very simple) ---
_RE_CJK = re.compile(r"[\u3040-\u30ff\u3400-\u4dbf\u4e00-\u9fff]")  # jp kana + cjk unified
_RE_KO = re.compile(r"[가-힣]")


def _looks_non_korean(text: str) -> bool:
    if not text:
        return True
    # 한글이 거의 없고, CJK(중/일) 문자가 있으면 "외국어 튐"으로 판단
    has_ko = bool(_RE_KO.search(text))
    has_cjk = bool(_RE_CJK.search(text))
    return (not has_ko) and has_cjk


def call_llm(
    prompt: str,
    system_prompt: Optional[str] = None,
    model: Optional[str] = None,
    temperature: float = 0.2,
    max_tokens: Optional[int] = 650,
    timeout: int = 240,
) -> str:
    """
    Ollama 호출 (JSON-only / 한국어 강제 안정화)
    - system 필드 사용 (중요)
    - format=json 사용 시도 (지원 모델이면 효과 큼)
    - 빈 응답/외국어 응답이면 1회 자동 재시도
    """
    model = model or OLLAMA_MODEL

    korean_rule = (
        "규칙:\n"
        "- 출력은 반드시 한국어만 사용.\n"
        "- 일본어/중국어/영어 금지.\n"
        "- 가능하면 JSON만 출력.\n"
    )
    sys = (system_prompt or "") + "\n" + korean_rule

    payload: Dict[str, Any] = {
        "model": model,
        "prompt": prompt,
        "system": sys,
        "stream": False,
        "options": {
            "temperature": temperature,
        },
    }

    if max_tokens is not None:
        payload["options"]["num_predict"] = int(max_tokens)

    # ✅ 일부 모델에서 강하게 먹힘(지원 안 하면 무시되거나 에러날 수 있어서 try)
    # Ollama는 보통 format 필드를 허용하는 편이라, 넣는 게 유리함.
    payload["format"] = "json"

    def _do_call() -> str:
        res = requests.post(OLLAMA_URL, json=payload, timeout=timeout)
        res.raise_for_status()
        data = res.json()
        if isinstance(data, dict) and data.get("error"):
            raise RuntimeError(f"Ollama error: {data.get('error')}")
        return (data.get("response") or "").strip()

    try:
        out = _do_call()

        # 1) 빈 응답 -> 재시도(포맷/언어 더 강하게)
        if not out:
            payload["prompt"] = (
                "아래 규칙을 지키지 못하면 다시 답하라.\n"
                "1) 한국어만\n2) JSON만\n\n" + prompt
            )
            payload["options"]["temperature"] = 0.0
            out = _do_call()

        # 2) 외국어 튐 -> 재시도(번역 강제)
        if _looks_non_korean(out):
            payload["prompt"] = (
                "방금 출력이 한국어가 아니다. 반드시 한국어로만 다시 출력.\n"
                "그리고 JSON만 출력.\n\n" + prompt
            )
            payload["options"]["temperature"] = 0.0
            out = _do_call()

        return out

    except requests.exceptions.ConnectionError:
        raise ConnectionError(
            f"Ollama 서버 연결 실패. 실행 여부 확인 필요\nURL: {OLLAMA_URL}\n"
            f"모델 확인: ollama pull {model}"
        )
    except requests.exceptions.Timeout:
        raise TimeoutError(f"LLM 응답 시간 초과 (>{timeout}초)")
    except requests.exceptions.RequestException as e:
        raise RuntimeError(f"LLM 호출 실패: {str(e)}")


def call_llm_streaming(
    prompt: str,
    callback: Callable[[str], None],
    system_prompt: Optional[str] = None,
    model: Optional[str] = None,
    temperature: float = 0.2,
    timeout: int = 240,
) -> None:
    model = model or OLLAMA_MODEL

    korean_rule = (
        "규칙:\n"
        "- 출력은 반드시 한국어만 사용.\n"
        "- 일본어/중국어/영어 금지.\n"
        "- 가능하면 JSON만 출력.\n"
    )
    sys = (system_prompt or "") + "\n" + korean_rule

    payload = {
        "model": model,
        "prompt": prompt,
        "system": sys,
        "stream": True,
        "options": {"temperature": temperature},
    }

    try:
        res = requests.post(OLLAMA_URL, json=payload, timeout=timeout, stream=True)
        res.raise_for_status()
        for line in res.iter_lines():
            if not line:
                continue
            import json
            data = json.loads(line)
            if "response" in data:
                callback(data["response"])
    except requests.exceptions.RequestException as e:
        raise RuntimeError(f"LLM 스트리밍 호출 실패: {str(e)}")


def check_ollama_connection() -> bool:
    try:
        res = requests.get(OLLAMA_URL.replace("/api/generate", "/api/tags"), timeout=5)
        return res.status_code == 200
    except:
        return False
