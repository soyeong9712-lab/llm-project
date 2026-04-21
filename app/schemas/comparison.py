from pydantic import BaseModel
from typing import Any, Dict, List, Literal, Optional


Compatibility = Literal["yes", "partial", "no"]
IssueLevel = Literal["info", "warning", "error"]


class Issue(BaseModel):
    code: str
    level: IssueLevel
    message: str


class OverlapInfo(BaseModel):
    n_genes_a: int
    n_genes_b: int
    n_overlap: int
    overlap_ratio_a: float  # overlap / genes_a
    overlap_ratio_b: float  # overlap / genes_b


class CompareNormalized(BaseModel):
    compatibility: Compatibility
    reason: str
    overlap: OverlapInfo
    gene_id_type_a: str
    gene_id_type_b: str
    orientation_a: str
    orientation_b: str
    scale_a: str
    scale_b: str
    value_type_a: str
    value_type_b: str
    recommended_actions: List[str] = []
    issues: List[Issue] = []


class CompareResult(BaseModel):
    normalized: CompareNormalized
    raw_evidence: Dict[str, Any] = {}
