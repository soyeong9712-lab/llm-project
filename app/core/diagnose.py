from __future__ import annotations

import re
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd

from app.schemas.diagnosis import (
    DiagnosisResult, DiagnosisNormalized, Issue,
    GeneIdInfo, ShapeInfo, QualityInfo
)

# ----------------------------
# helpers: gene id inference
# ----------------------------
_ENSEMBL_RE = re.compile(r"^ens(g|t|p)\d+", re.IGNORECASE)  # ENSG..., ENST...
_ENTREZ_RE = re.compile(r"^\d+$")  # 1, 1234 ...
_SYMBOL_RE = re.compile(r"^[A-Za-z0-9\-\.]+$")  # TP53, HLA-DRA, MIR21 ...


def _looks_like_row_number_sequence(values: List[str]) -> bool:
    """
    ✅ FIX: '1,2,3...' 같은 행 번호 컬럼을 entrez로 오인식 방지
    """
    vals = [str(v).strip() for v in values if str(v).strip() != ""][:200]
    if len(vals) < 20:
        return False
    if sum(1 for v in vals if _ENTREZ_RE.match(v)) / len(vals) < 0.95:
        return False

    ints = []
    for v in vals:
        try:
            ints.append(int(v))
        except Exception:
            return False

    ints_sorted = sorted(set(ints))
    if len(ints_sorted) < 20:
        return False

    start = ints_sorted[0]
    if start not in (0, 1):
        return False

    diffs = np.diff(ints_sorted)
    cont_ratio = float(np.mean(diffs == 1)) if diffs.size else 0.0
    return cont_ratio >= 0.9


def _infer_gene_id_type(values: List[str]) -> Tuple[str, float, Dict[str, Any]]:
    vals = [str(v).strip() for v in values if str(v).strip() != ""]
    if not vals:
        return "unknown", 0.0, {"reason": "no_values"}

    # ✅ FIX: row number면 entrez가 아니라 row_number로 처리
    if _looks_like_row_number_sequence(vals):
        return "row_number", 0.99, {"reason": "looks_like_row_number_sequence", "examples": vals[:10]}

    ens = sum(1 for v in vals if _ENSEMBL_RE.match(v))
    ent = sum(1 for v in vals if _ENTREZ_RE.match(v))
    sym = sum(1 for v in vals if _SYMBOL_RE.match(v))

    total = len(vals)
    ratios = {
        "ensembl_ratio": ens / total,
        "entrez_ratio": ent / total,
        "symbol_like_ratio": sym / total,
        "sample_size": total,
        "examples": vals[:10],
    }

    if ratios["ensembl_ratio"] >= 0.6:
        return "ensembl", float(ratios["ensembl_ratio"]), ratios
    if ratios["entrez_ratio"] >= 0.6:
        return "entrez", float(ratios["entrez_ratio"]), ratios
    if ratios["symbol_like_ratio"] >= 0.7:
        return "symbol", float(ratios["symbol_like_ratio"]), ratios

    max_ratio = max(ratios["ensembl_ratio"], ratios["entrez_ratio"], ratios["symbol_like_ratio"])
    if max_ratio >= 0.4:
        return "mixed", float(max_ratio), ratios

    return "unknown", float(max_ratio), ratios


# ----------------------------
# helpers: orientation
# ----------------------------
def _guess_orientation(df: pd.DataFrame) -> Tuple[str, Dict[str, Any]]:
    n_rows, n_cols = df.shape
    ev = {"n_rows": n_rows, "n_cols": n_cols}

    if n_rows < 5 or n_cols < 5:
        return "unknown", {**ev, "reason": "too_small"}

    if n_rows >= n_cols * 5:
        return "genes_x_samples", {**ev, "rule": "rows>>cols"}
    if n_cols >= n_rows * 5:
        return "samples_x_genes", {**ev, "rule": "cols>>rows"}

    return "unknown", {**ev, "rule": "ambiguous"}


# ----------------------------
# helpers: numeric / quality
# ----------------------------
def _numeric_block(df: pd.DataFrame, ignore_cols: List[str] | None = None) -> Tuple[pd.DataFrame, List[str], Dict[str, Any]]:
    """
    ✅ FIX: 유전자 ID처럼 보이는 컬럼은 ignore_cols로 제외 가능
    """
    ignore_cols = ignore_cols or []
    non_numeric_cols = []
    numeric_cols = []

    for c in df.columns:
        if c in ignore_cols:
            continue
        if pd.api.types.is_numeric_dtype(df[c]):
            numeric_cols.append(c)
        else:
            non_numeric_cols.append(c)

    num_df = df[numeric_cols].copy() if numeric_cols else pd.DataFrame()
    ev = {
        "numeric_cols": len(numeric_cols),
        "non_numeric_cols": non_numeric_cols[:20],
        "ignored_cols": ignore_cols,
    }
    return num_df, non_numeric_cols, ev


def _infer_scale_and_value_type(num_df: pd.DataFrame) -> Tuple[str, str, Dict[str, Any]]:
    if num_df.empty:
        return "unknown", "unknown", {"reason": "no_numeric"}

    values = num_df.to_numpy().astype(float)
    finite = values[np.isfinite(values)]
    finite = finite[~np.isnan(finite)]
    if finite.size == 0:
        return "unknown", "unknown", {"reason": "no_finite"}

    vmin = float(np.min(finite))
    vmax = float(np.max(finite))
    q50 = float(np.quantile(finite, 0.5))
    q95 = float(np.quantile(finite, 0.95))
    ev = {"min": vmin, "max": vmax, "q50": q50, "q95": q95}

    if vmax <= 50 and q95 <= 30:
        scale = "log2"
    elif vmax <= 200 and q95 <= 100:
        scale = "log10"
    else:
        scale = "raw"

    int_ratio = float(np.mean(np.isclose(finite, np.round(finite))))
    ev["int_ratio"] = int_ratio

    if scale == "raw" and int_ratio >= 0.9 and vmax >= 500:
        value_type = "counts"
    elif scale == "raw" and vmax <= 1000:
        value_type = "tpm"
    else:
        value_type = "unknown"

    return scale, value_type, ev


def diagnose_dataframe(df: pd.DataFrame) -> DiagnosisResult:
    issues: List[Issue] = []
    raw: Dict[str, Any] = {"shape_raw": {"n_rows": int(df.shape[0]), "n_cols": int(df.shape[1])}}

    # 1) orientation
    orientation, orient_ev = _guess_orientation(df)
    raw["orientation_evidence"] = orient_ev

    # 2) gene id 후보 추정 (index or first column)
    gene_samples: List[str] = []
    gene_source = "unknown"

    if df.index is not None and df.index.dtype == "object":
        idx_vals = list(pd.Index(df.index).astype(str).unique())[:200]
        gene_samples = idx_vals
        gene_source = "index"

    first_col = df.columns[0] if len(df.columns) else None
    if first_col is not None:
        col_vals = list(df[first_col].astype(str).unique())[:200]
        if gene_source == "index" and all(v.isdigit() for v in gene_samples[:20]):
            gene_samples = col_vals
            gene_source = f"first_col:{first_col}"
        if gene_source == "unknown":
            gene_samples = col_vals
            gene_source = f"first_col:{first_col}"

    gene_type, gene_conf, gene_ev = _infer_gene_id_type(gene_samples)
    raw["gene_id_evidence"] = {"source": gene_source, **gene_ev}

    if gene_type == "row_number":
        issues.append(Issue(
            code="GENE_ID_LOOKS_LIKE_ROW_NUMBER",
            level="warning",
            message="유전자 ID 후보가 행번호(1,2,3...)로 보입니다. GeneSymbol/Ensembl 컬럼을 사용하세요."
        ))
        gene_type_for_normalized = "unknown"
        gene_conf_for_normalized = 0.0
    else:
        gene_type_for_normalized = gene_type
        gene_conf_for_normalized = gene_conf

    if gene_type_for_normalized in ("unknown",) or gene_conf_for_normalized < 0.5:
        issues.append(Issue(code="GENE_ID_UNCERTAIN", level="warning", message="유전자 ID 타입 추정이 불확실합니다."))
    if gene_type_for_normalized == "mixed":
        issues.append(Issue(code="GENE_ID_MIXED", level="warning", message="유전자 ID가 혼재된 것으로 보입니다."))

    # ✅ FIX: first_col이 gene_id로 매우 그럴듯하면 numeric 검사에서 제외
    ignore_cols: List[str] = []
    if first_col is not None:
        first_col_vals = list(df[first_col].astype(str).unique())[:200]
        t, conf, _ = _infer_gene_id_type(first_col_vals)
        if t in ("symbol", "ensembl", "entrez") and conf >= 0.7:
            ignore_cols = [first_col]

    # 3) numeric block + quality
    num_df, non_numeric_cols, num_ev = _numeric_block(df, ignore_cols=ignore_cols)
    raw["numeric_evidence"] = num_ev

    # ✅ FIX: gene_id 컬럼 제외 후에도 텍스트 컬럼이 남으면 그때만 경고
    if non_numeric_cols:
        issues.append(Issue(code="MIXED_METADATA", level="warning", message="텍스트/메타데이터 컬럼이 일부 섞여 있습니다."))

    scale, value_type, scale_ev = _infer_scale_and_value_type(num_df)
    raw["scale_value_evidence"] = scale_ev

    if not num_df.empty:
        missing_rate = float(num_df.isna().mean().mean())
        zero_rate = float((num_df == 0).mean().mean())
    else:
        missing_rate = 1.0
        zero_rate = 0.0
        issues.append(Issue(code="NO_NUMERIC_VALUES", level="error", message="숫자형 데이터가 없습니다."))

    # 4) shape
    n_rows, n_cols = df.shape
    if orientation == "genes_x_samples":
        n_genes = int(n_rows)
        n_samples = int(num_df.shape[1] if not num_df.empty else n_cols)
    elif orientation == "samples_x_genes":
        n_genes = int(num_df.shape[1] if not num_df.empty else n_cols)
        n_samples = int(n_rows)
    else:
        n_genes = int(n_rows)
        n_samples = int(num_df.shape[1] if not num_df.empty else n_cols)
        issues.append(Issue(code="ORIENTATION_UNKNOWN", level="warning", message="행/열 방향(genes×samples) 추정이 불확실합니다."))

    status = "ok"
    if any(i.level == "error" for i in issues):
        status = "error"
    elif any(i.level == "warning" for i in issues):
        status = "warning"

    normalized = DiagnosisNormalized(
        status=status,
        orientation=orientation,
        value_type=value_type,
        scale=scale,
        gene_id=GeneIdInfo(type=gene_type_for_normalized, confidence=float(round(gene_conf_for_normalized, 4))),
        shape=ShapeInfo(n_genes=n_genes, n_samples=n_samples),
        quality=QualityInfo(missing_rate=float(round(missing_rate, 6)), zero_rate=float(round(zero_rate, 6))),
        issues=issues,
    )

    return DiagnosisResult(normalized=normalized, raw_evidence=raw)
