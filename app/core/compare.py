from __future__ import annotations

from typing import Any, Dict, List, Set
import re
import pandas as pd

from app.core.diagnose import diagnose_dataframe
from app.schemas.comparison import CompareResult, CompareNormalized, Issue, OverlapInfo


# -----------------------------
# ✅ gene string normalization
# -----------------------------
_BAD_GENE_TOKENS = {
    "", "nan", "none", "null", "na", "n/a", "---", "--", ".", "?", "unknown"
}

_ENSEMBL_RE = re.compile(r"^ENS[GTP]\d+", re.IGNORECASE)
_ENTREZ_RE = re.compile(r"^\d+$")


def _clean_gene_token(x: Any) -> str:
    """
    ✅ 유전자 토큰을 최대한 안정적으로 정규화
    - 공백/따옴표 제거
    - 대소문자 통일(특히 symbol 비교 안정화)
    - weird token 제거
    - 예: "TP53 " -> "TP53"
    """
    s = str(x).strip()
    if not s:
        return ""

    # 따옴표/백틱 등 제거
    s = s.strip("'\"`").strip()

    # 흔한 NA 토큰 제거
    if s.lower() in _BAD_GENE_TOKENS:
        return ""

    # GEO/표준화 과정에서 "nan" 문자열이 들어오는 경우 대비
    if s.lower() == "nan":
        return ""

    # 심볼은 대문자 통일하는 편이 교집합에 유리
    # (Ensembl/Entrez는 대소문자 의미가 없거나 숫자라 영향 없음)
    return s.upper()


def _infer_gene_id_type_from_genes(genes: List[str]) -> str:
    """
    ✅ compare 단계에서라도 gene_id_type을 좀 더 현실적으로 표기하기 위한 보조 휴리스틱
    """
    if not genes:
        return "unknown"

    sample = genes[:200]
    ens = sum(1 for g in sample if _ENSEMBL_RE.match(g))
    ent = sum(1 for g in sample if _ENTREZ_RE.match(g))

    # Ensembl / Entrez가 꽤 명확하면 그걸로
    if ens / len(sample) >= 0.6:
        return "ensembl"
    if ent / len(sample) >= 0.6:
        return "entrez"

    # 그 외는 symbol로 간주(오탐 가능하지만 compare에서는 실용적)
    return "symbol"


def _guess_gene_source(df: pd.DataFrame) -> str:
    """
    ✅ raw debug에 넣기 위한 gene id source 추정
    """
    preferred_gene_columns = [
        "Gene_Symbol", "gene_symbol", "GENE_SYMBOL", "GeneSymbol",
        "Symbol", "symbol", "SYMBOL",
        "Gene_ID", "gene_id", "GENE_ID", "GeneID",
        "Gene", "gene", "GENE",
        "ID_REF",
    ]
    for col_name in preferred_gene_columns:
        if col_name in df.columns:
            return f"column:{col_name}"

    # index가 유전자처럼 보이면 index
    if df.index is not None:
        idx = pd.Index(df.index).astype(str)
        sample = list(idx[: min(20, len(idx))])
        if sample and not all(str(v).isdigit() for v in sample):
            return "index"

    # 마지막 fallback: 첫 번째 컬럼
    if len(df.columns) > 0:
        return f"first_column:{df.columns[0]}"

    return "unknown"


def _extract_gene_set(df: pd.DataFrame, diagnosis: Any = None) -> Set[str]:
    """
    ✅ gene set 추출 (명시적 컬럼명 우선, 그 다음 index -> 첫 컬럼 -> diagnosis 기반):
    - 표준화된 데이터는 보통 index에 Gene Symbol이 있거나 Gene_Symbol 컬럼을 가짐
    - 외부 GEO series_matrix는 보통 ID_REF(=probe)가 첫 컬럼/헤더일 수 있음
    """
    genes: List[str] = []

    preferred_gene_columns = [
        "Gene_Symbol", "gene_symbol", "GENE_SYMBOL", "GeneSymbol",
        "Symbol", "symbol", "SYMBOL",
        "Gene_ID", "gene_id", "GENE_ID", "GeneID",
        "Gene", "gene", "GENE",
        "ID_REF",  # GEO probe id
    ]

    # 1) 명시적 gene 컬럼
    for col_name in preferred_gene_columns:
        if col_name in df.columns:
            col_data = df[col_name].dropna().astype(str)
            genes = [_clean_gene_token(g) for g in col_data]
            genes = [g for g in genes if g]
            if genes:
                break

    # 2) index
    if not genes and df.index is not None:
        idx = pd.Index(df.index).astype(str)
        sample = list(idx[: min(20, len(idx))])
        # 숫자 인덱스(0..n) 형태가 아니면 유전자 후보로 봄
        if sample and not all(str(v).isdigit() for v in sample):
            genes = [_clean_gene_token(g) for g in idx]
            genes = [g for g in genes if g]

    # 3) 첫 번째 컬럼 (정말 마지막)
    if not genes and len(df.columns) > 0:
        first_col = df.columns[0]
        col_data = df[first_col].dropna().astype(str)
        genes = [_clean_gene_token(g) for g in col_data]
        genes = [g for g in genes if g]

    # 4) diagnosis 기반 orientation fallback
    if not genes and diagnosis is not None:
        orientation = getattr(diagnosis.normalized, "orientation", "unknown")

        if orientation == "samples_x_genes":
            genes = [_clean_gene_token(c) for c in df.columns]
            genes = [g for g in genes if g]
        elif orientation == "genes_x_samples":
            if df.index is not None:
                idx = pd.Index(df.index).astype(str)
                genes = [_clean_gene_token(g) for g in idx]
                genes = [g for g in genes if g]

    return set(genes)


def compare_dataframes(df_a: pd.DataFrame, df_b: pd.DataFrame) -> CompareResult:
    """
    두 DF를 비교해서 '비교 가능성'을 판단하는 compare_json 생성
    """
    issues: List[Issue] = []
    actions: List[str] = []
    raw: Dict[str, Any] = {}

    # 1) 각각 진단
    diag_a = diagnose_dataframe(df_a)
    diag_b = diagnose_dataframe(df_b)

    na = diag_a.normalized
    nb = diag_b.normalized

    raw["diagnosis_a"] = diag_a.model_dump()
    raw["diagnosis_b"] = diag_b.model_dump()

    # 2) gene set overlap
    genes_a = _extract_gene_set(df_a, diag_a)
    genes_b = _extract_gene_set(df_b, diag_b)

    n_overlap = len(genes_a.intersection(genes_b))
    n_genes_a = len(genes_a)
    n_genes_b = len(genes_b)

    overlap_ratio_a = (n_overlap / n_genes_a) if n_genes_a else 0.0
    overlap_ratio_b = (n_overlap / n_genes_b) if n_genes_b else 0.0

    overlap_genes = genes_a.intersection(genes_b)
    only_a_genes = genes_a - genes_b
    only_b_genes = genes_b - genes_a

    # ✅ compare 결과에 표시할 gene_id_type을 "진단값"만 믿지 말고
    #    실제로 추출된 gene token 기준으로도 한 번 보정(표기용)
    inferred_gene_id_type_a = _infer_gene_id_type_from_genes(sorted(list(genes_a))[:200])
    inferred_gene_id_type_b = _infer_gene_id_type_from_genes(sorted(list(genes_b))[:200])

    raw["gene_overlap_debug"] = {
        "dataframe_a": {
            "shape": {"rows": int(df_a.shape[0]), "cols": int(df_a.shape[1])},
            "orientation": na.orientation,
            "gene_id_type_from_diagnose": na.gene_id.type,
            "gene_id_type_from_extracted": inferred_gene_id_type_a,  # ✅ 추가
            "gene_id_source": _guess_gene_source(df_a),
            "n_genes_extracted": n_genes_a,
            "sample_genes": sorted(list(genes_a))[:20],
        },
        "dataframe_b": {
            "shape": {"rows": int(df_b.shape[0]), "cols": int(df_b.shape[1])},
            "orientation": nb.orientation,
            "gene_id_type_from_diagnose": nb.gene_id.type,
            "gene_id_type_from_extracted": inferred_gene_id_type_b,  # ✅ 추가
            "gene_id_source": _guess_gene_source(df_b),
            "n_genes_extracted": n_genes_b,
            "sample_genes": sorted(list(genes_b))[:20],
        },
        "overlap": {
            "n_overlap": n_overlap,
            "overlap_ratio_a": round(overlap_ratio_a, 4),
            "overlap_ratio_b": round(overlap_ratio_b, 4),
            "sample_overlap_genes": sorted(list(overlap_genes))[:20],
        },
        "only_in_a": {
            "n_genes": len(only_a_genes),
            "sample_genes": sorted(list(only_a_genes))[:20],
        },
        "only_in_b": {
            "n_genes": len(only_b_genes),
            "sample_genes": sorted(list(only_b_genes))[:20],
        },
    }

    overlap = OverlapInfo(
        n_genes_a=n_genes_a,
        n_genes_b=n_genes_b,
        n_overlap=n_overlap,
        overlap_ratio_a=round(overlap_ratio_a, 6),
        overlap_ratio_b=round(overlap_ratio_b, 6),
    )

    # 3) 호환성 규칙(1주 MVP용)
    compatibility = "yes"
    reason_parts: List[str] = []

    # orientation
    if na.orientation == "unknown" or nb.orientation == "unknown":
        compatibility = "partial"
        issues.append(Issue(code="ORIENTATION_UNKNOWN", level="warning", message="행/열 방향이 불확실한 데이터가 있습니다."))
        actions.append("행/열 구조(genes×samples)를 명시하거나 전치(transpose) 여부를 확인하세요.")
    elif na.orientation != nb.orientation:
        compatibility = "no"
        issues.append(Issue(code="ORIENTATION_MISMATCH", level="error", message="두 데이터의 행/열 방향이 다릅니다."))
        actions.append("두 데이터의 orientation을 맞추기 위해 transpose(전치) 후 다시 비교하세요.")
        reason_parts.append("행/열 방향이 불일치")

    # gene id type
    # ✅ 진단값이 흔들릴 수 있으니 "추출된 gene 토큰" 기준 타입도 참고해서 판단
    # - 둘 중 하나라도 symbol처럼 보이면 매핑 여지가 크므로 partial로 유지
    gene_type_a = na.gene_id.type or "unknown"
    gene_type_b = nb.gene_id.type or "unknown"

    # 표기/판단 보정: diagnose가 entez라고 해도 실제 추출 토큰이 symbol이면 symbol로 취급
    if inferred_gene_id_type_a != "unknown":
        gene_type_a = inferred_gene_id_type_a
    if inferred_gene_id_type_b != "unknown":
        gene_type_b = inferred_gene_id_type_b

    if gene_type_a != gene_type_b:
        if compatibility != "no":
            compatibility = "partial"
        issues.append(Issue(code="GENE_ID_TYPE_MISMATCH", level="warning", message="유전자 ID 타입이 다릅니다."))
        actions.append("Ensembl↔Entrez↔Symbol ID 매핑 후 교집합을 다시 계산하세요.")
        reason_parts.append("유전자 ID 타입이 다름")

    # overlap ratio
    if overlap_ratio_a < 0.1 or overlap_ratio_b < 0.1:
        compatibility = "no"
        issues.append(Issue(code="LOW_GENE_OVERLAP", level="error", message="유전자 교집합 비율이 매우 낮습니다."))
        actions.append("동일 유전자 기준으로 재가공하거나, (probe→symbol) 매핑/표준화를 적용하세요.")
        reason_parts.append("유전자 교집합이 너무 낮음")
    elif overlap_ratio_a < 0.3 or overlap_ratio_b < 0.3:
        if compatibility != "no":
            compatibility = "partial"
        issues.append(Issue(code="MEDIUM_GENE_OVERLAP", level="warning", message="유전자 교집합 비율이 낮은 편입니다."))
        actions.append("교집합 유전자만 필터링하여 다운스트림 분석을 진행하세요.")
        reason_parts.append("유전자 교집합이 낮음")
    else:
        reason_parts.append("유전자 교집합이 충분")

    # scale mismatch
    # ✅ 정책 조절:
    # - scale이 다르다고 해서 '비교 불가'는 아님
    # - 다만 상관/클러스터링 등 값 기반 비교에는 영향 크므로 warning + action만 유지
    if na.scale != "unknown" and nb.scale != "unknown" and na.scale != nb.scale:
        if compatibility != "no":
            compatibility = "partial"
        issues.append(Issue(code="SCALE_MISMATCH", level="warning", message="값 스케일(log/raw)이 다릅니다."))
        actions.append("표준화 단계에서 log2 통일(force_log2) 또는 동일 정규화로 맞춘 뒤 비교하세요.")
        reason_parts.append("스케일이 다름")

    # value type mismatch
    if na.value_type != "unknown" and nb.value_type != "unknown" and na.value_type != nb.value_type:
        if compatibility != "no":
            compatibility = "partial"
        issues.append(Issue(code="VALUE_TYPE_MISMATCH", level="warning", message="값 타입(counts/TPM 등)이 다를 수 있습니다."))
        actions.append("counts↔TPM/FPKM 등 정규화 방식 일치를 확인하세요.")
        reason_parts.append("값 타입이 다름")

    # reason 문장 만들기
    if not reason_parts:
        reason = "충분한 정보가 없어 비교 가능성 판단이 제한적입니다."
    else:
        reason = " / ".join(reason_parts)

    normalized = CompareNormalized(
        compatibility=compatibility,
        reason=reason,
        overlap=overlap,
        # ✅ gene_id_type은 '보정된' 타입으로 반환 (진단 흔들림 방지)
        gene_id_type_a=gene_type_a,
        gene_id_type_b=gene_type_b,
        orientation_a=na.orientation,
        orientation_b=nb.orientation,
        scale_a=na.scale,
        scale_b=nb.scale,
        value_type_a=na.value_type,
        value_type_b=nb.value_type,
        recommended_actions=actions,
        issues=issues,
    )

    return CompareResult(normalized=normalized, raw_evidence=raw)
