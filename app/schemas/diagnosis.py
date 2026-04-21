from pydantic import BaseModel
from typing import Any, Dict, List, Optional, Literal


Orientation = Literal["genes_x_samples", "samples_x_genes", "unknown"]
GeneIdType = Literal["symbol", "ensembl", "entrez", "mixed", "unknown"]
ValueType = Literal["counts", "tpm", "fpkm", "cpm", "unknown"]
ScaleType = Literal["raw", "log2", "log10", "unknown"]
IssueLevel = Literal["info", "warning", "error"]


class Issue(BaseModel):
    code: str
    level: IssueLevel
    message: str


class GeneIdInfo(BaseModel):
    type: GeneIdType
    confidence: float


class ShapeInfo(BaseModel):
    n_genes: int
    n_samples: int


class QualityInfo(BaseModel):
    missing_rate: float
    zero_rate: float


class DiagnosisNormalized(BaseModel):
    status: Literal["ok", "warning", "error"]
    orientation: Orientation
    value_type: ValueType
    scale: ScaleType
    gene_id: GeneIdInfo
    shape: ShapeInfo
    quality: QualityInfo
    issues: List[Issue] = []


class DiagnosisResult(BaseModel):
    normalized: DiagnosisNormalized
    raw_evidence: Dict[str, Any] = {}
