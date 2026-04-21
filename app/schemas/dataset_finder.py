"""
데이터셋 탐색 스키마
"""

from __future__ import annotations

from typing import List, Optional, Dict, Any
from pydantic import BaseModel


class SearchQuery(BaseModel):
    """검색 쿼리"""
    platform: str  # 'GEO', 'TCGA', 'general' 등
    query: str  # 실제 검색어
    filters: Optional[Dict[str, Any]] = None  # 추가 필터 조건


class ChecklistItem(BaseModel):
    """체크리스트 항목"""
    item: str
    description: Optional[str] = None
    important: bool = False


class SearchStrategy(BaseModel):
    """검색 전략"""
    target_description: str
    search_queries: List[SearchQuery]
    checklist: List[ChecklistItem]
    notes: Optional[str] = None


class DatasetSearchResult(BaseModel):
    """데이터셋 탐색 결과"""
    strategy: SearchStrategy
    raw_llm_response: Optional[str] = None
