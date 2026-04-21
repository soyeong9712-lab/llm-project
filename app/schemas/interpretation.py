# app/schemas/interpretation.py
from __future__ import annotations

from typing import List, Optional
from pydantic import BaseModel, Field


class MechanismInsight(BaseModel):
    gene: str = Field(..., description="Gene symbol")
    description: str = Field("", description="설명(한국어)")
    confidence: str = Field("medium", description="high|medium|low")


class InterpretationResult(BaseModel):
    summary: str
    credibility_assessment: str
    mechanism_insights: List[MechanismInsight] = []
    related_genes: List[str] = []
    limitations: List[str] = []
    recommendations: List[str] = []
    raw_llm_response: Optional[str] = None


class MechanismAnalysis(BaseModel):
    mechanism_hypothesis: str
    supporting_genes: List[str] = []
    pathway_suggestions: List[str] = []
    literature_hints: List[str] = []
    raw_llm_response: Optional[str] = None


# ✅ 반드시 "맨 아래"에 하위호환 alias 추가 (클래스 정의 이후!)
MoAAnalysisResult = MechanismAnalysis
MechanismAnalysisResult = MechanismAnalysis
