"""
LLM 기반 데이터셋 탐색 가이드 모듈
- 연구자의 자연어 입력으로 적합한 데이터셋 탐색 전략 생성
"""

from __future__ import annotations

import json
from typing import Dict, Any, Optional
from app.utils.llm_client import call_llm
from app.schemas.dataset_finder import DatasetSearchResult, SearchStrategy, SearchQuery, ChecklistItem


SYSTEM_PROMPT = """당신은 생명과학 데이터베이스 검색 전문가입니다.
연구자가 제공한 타깃 조건에 맞는 공공 오믹스 데이터셋을 찾는 전략을 제시해야 합니다.

출력 형식은 반드시 다음 JSON 형식을 따라야 합니다:
{
  "search_queries": [
    {
      "platform": "GEO",
      "query": "검색어",
      "filters": {"species": "human", "platform": "GPL570"}
    }
  ],
  "checklist": [
    {"item": "항목", "description": "설명", "important": true}
  ],
  "notes": "추가 주의사항"
}

플랫폼 옵션: GEO, TCGA, ArrayExpress, 일반 검색
중요한 체크리스트는 important: true로 표시하세요."""


def find_datasets(
    target_description: str,
    context: Optional[Dict[str, Any]] = None,
) -> DatasetSearchResult:
    """
    타깃 조건에 맞는 데이터셋 탐색 전략을 생성합니다.
    
    Args:
        target_description: 타깃 설명 (예: "TP53 유전자 발현 데이터", "항암제 반응성 데이터")
        context: 추가 컨텍스트 (종, 플랫폼 등)
    
    Returns:
        DatasetSearchResult
    """
    context_str = ""
    if context:
        context_items = [f"{k}: {v}" for k, v in context.items()]
        context_str = f"\n추가 정보: {', '.join(context_items)}"
    
    prompt = f"""다음 조건에 맞는 공공 오믹스 데이터셋을 찾는 전략을 제시해주세요.

타깃: {target_description}{context_str}

검색 쿼리, 체크리스트, 주의사항을 JSON 형식으로 제공해주세요."""

    try:
        response = call_llm(prompt, system_prompt=SYSTEM_PROMPT, temperature=0.7)
        
        # JSON 추출 (코드 블록 제거)
        response = response.strip()
        if "```json" in response:
            response = response.split("```json")[1].split("```")[0].strip()
        elif "```" in response:
            response = response.split("```")[1].split("```")[0].strip()
        
        # JSON 파싱
        try:
            data = json.loads(response)
        except json.JSONDecodeError:
            # JSON 파싱 실패 시 기본값 반환
            data = {
                "search_queries": [
                    {"platform": "GEO", "query": target_description}
                ],
                "checklist": [
                    {"item": "데이터 품질 확인", "important": True},
                    {"item": "샘플 메타데이터 확인", "important": True},
                ],
                "notes": "LLM 응답 파싱 실패. 기본 검색 전략을 사용하세요.",
            }
        
        # 스키마 변환
        search_queries = [
            SearchQuery(**q) for q in data.get("search_queries", [])
        ]
        checklist = [
            ChecklistItem(**c) for c in data.get("checklist", [])
        ]
        
        strategy = SearchStrategy(
            target_description=target_description,
            search_queries=search_queries,
            checklist=checklist,
            notes=data.get("notes"),
        )
        
        return DatasetSearchResult(
            strategy=strategy,
            raw_llm_response=response,
        )
    
    except Exception as e:
        # 에러 시 기본 전략 반환
        default_strategy = SearchStrategy(
            target_description=target_description,
            search_queries=[
                SearchQuery(platform="GEO", query=target_description),
                SearchQuery(platform="TCGA", query=target_description),
            ],
            checklist=[
                ChecklistItem(item="데이터 품질 확인", important=True),
                ChecklistItem(item="샘플 메타데이터 확인", important=True),
            ],
            notes=f"LLM 호출 실패: {str(e)}. 기본 검색 전략을 사용하세요.",
        )
        return DatasetSearchResult(strategy=default_strategy)


def generate_search_strategy(query: str) -> SearchStrategy:
    """
    검색 쿼리로 검색 전략을 생성합니다.
    (find_datasets의 간단한 래퍼)
    """
    result = find_datasets(query)
    return result.strategy
