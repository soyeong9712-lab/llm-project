"""
데이터 표준화 엔진
- Site-agnostic 데이터 처리 (GEO, TCGA, 일반 파일 등)
- 자동 orientation 감지 및 전치
- 유전자 ID 타입 감지 및 통일 (Symbol로)
- 메타데이터 컬럼 제거
- (옵션) 값 스케일 통일: log2(x+eps)
- 최종 출력: genes × samples, Symbol index, numeric values만

✅ 이번 수정에서 추가/보강한 것 (핵심)
1) ✅ value_type을 "unknown"으로 두지 않기: force_log2=True면 value_type을 명시적으로 "log2_expression"으로 고정(override 가능)
2) ✅ log2 적용 여부를 메타데이터로 '확정' 기록: apply 여부 / eps / 적용된 컬럼 수 / pre/post 범위(최소/최대) 기록
3) ✅ interpret/compare에서 LLM이 혼동하지 않게: metadata["value_type"] + metadata["scale_harmonization"]["applied"] + post_diagnosis 요약 제공
4) (선택) ✅ 진단기가 value_type을 못 맞춰도, 표준화 엔진이 최종 truth를 갖도록 설계
"""

from __future__ import annotations

from typing import Dict, Any, Optional, Tuple, List
import numpy as np
import pandas as pd

from app.core.diagnose import diagnose_dataframe
from app.core.gene_mapper import normalize_gene_ids
from app.schemas.diagnosis import DiagnosisResult


# ======================================================
# Orientation
# ======================================================
def auto_detect_and_fix_orientation(df: pd.DataFrame, diagnosis: DiagnosisResult) -> pd.DataFrame:
    """데이터 방향(orientation)을 감지하고 표준 형식(genes × samples)으로 변환합니다."""
    orientation = diagnosis.normalized.orientation

    if orientation == "samples_x_genes":
        df = df.T
    elif orientation == "unknown":
        # 휴리스틱: cols가 rows보다 훨씬 크면 samples×genes로 보고 전치
        n_rows, n_cols = df.shape
        if n_cols > n_rows * 3:
            df = df.T

    return df


# ======================================================
# Numeric coercion + metadata removal
# ======================================================
def _coerce_numeric_columns(
    df: pd.DataFrame,
    preserve_columns: Optional[List[str]] = None,
    min_numeric_ratio: float = 0.7,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """
    CSV/TSV 로딩 시 숫자 컬럼이 object로 들어오는 경우가 많아
    to_numeric을 시도해서 '숫자 컬럼'을 최대한 복구합니다.

    - preserve_columns: 유전자 ID 같은 텍스트 컬럼은 변환 대상에서 제외
    - min_numeric_ratio: 변환 성공(=NaN 아님) 비율이 이 값 이상이면 numeric 컬럼로 채택
    """
    preserve_columns = preserve_columns or []
    df2 = df.copy()

    converted_cols: List[str] = []
    rejected_cols: List[Dict[str, Any]] = []

    for c in df2.columns:
        if c in preserve_columns:
            continue

        # 이미 숫자면 스킵
        if pd.api.types.is_numeric_dtype(df2[c]):
            converted_cols.append(c)
            continue

        # object/str 컬럼은 numeric 변환 시도
        s = pd.to_numeric(df2[c], errors="coerce")
        ratio = float(s.notna().mean()) if len(s) else 0.0

        if ratio >= min_numeric_ratio:
            df2[c] = s
            converted_cols.append(c)
        else:
            rejected_cols.append({"col": str(c), "numeric_ratio": round(ratio, 4)})

    meta = {
        "converted_or_kept_numeric_cols": int(len(converted_cols)),
        "rejected_cols_sample": rejected_cols[:20],
        "min_numeric_ratio": float(min_numeric_ratio),
    }
    return df2, meta


def remove_metadata_columns(df: pd.DataFrame, preserve_columns: Optional[List[str]] = None) -> pd.DataFrame:
    """숫자가 아닌 컬럼(메타데이터)을 제거합니다. preserve_columns는 예: 유전자 ID 컬럼"""
    preserve_columns = preserve_columns or []
    numeric_cols = df.select_dtypes(include=["number"]).columns.tolist()

    cols_to_keep = list(dict.fromkeys(numeric_cols + preserve_columns))  # 중복 제거 + 순서 유지
    cols_to_keep = [c for c in cols_to_keep if c in df.columns]

    if not cols_to_keep:
        raise ValueError("숫자형 데이터 컬럼을 찾을 수 없습니다. (숫자 변환/파싱을 확인하세요)")

    return df[cols_to_keep].copy()


# ======================================================
# Log2
# ======================================================
def _apply_log2(df: pd.DataFrame, eps: float = 1.0) -> pd.DataFrame:
    """
    log2(x + eps) 변환.
    - 0 포함 데이터 안전
    - 음수는 log 적용 불가 → NaN 처리
    """
    df2 = df.copy()
    num_cols = df2.select_dtypes(include=["number"]).columns

    for c in num_cols:
        s = df2[c].astype(float)
        s = s.where(s >= 0, np.nan)
        df2[c] = np.log2(s + eps)

    return df2


# ✅ (추가) 값/분포 요약 (메타데이터에 저장해서 "진짜 변환 됐는지" 확인용)
def _quick_value_stats(df: pd.DataFrame) -> Dict[str, Any]:
    """
    숫자값 분포를 아주 가볍게 요약합니다.
    - 전체 테이블 flatten으로 min/max/q50/q95만 계산(빠르게)
    - 결측 제외
    """
    try:
        arr = df.select_dtypes(include=["number"]).to_numpy().ravel()
        arr = arr[np.isfinite(arr)]
        if arr.size == 0:
            return {"ok": False, "reason": "no_numeric_values"}
        return {
            "ok": True,
            "min": float(np.min(arr)),
            "max": float(np.max(arr)),
            "q50": float(np.quantile(arr, 0.50)),
            "q95": float(np.quantile(arr, 0.95)),
        }
    except Exception as e:
        return {"ok": False, "reason": str(e)}


# ======================================================
# Gene id type inference (from values)
# ======================================================
def _infer_gene_id_type_from_values(values: List[str]) -> str:
    """
    gene_id_column 실제 값 샘플로 ID 타입 재추정
    - ENSG... => ensembl
    - 숫자만 => entrez
    - 그 외(대부분) => symbol
    """
    vals = [v.strip() for v in values if v and v.strip() and v.strip().lower() != "nan"]
    vals = vals[:50]

    if not vals:
        return "unknown"

    ensembl_like = sum(1 for v in vals if v.upper().startswith("ENSG"))
    digit_like = sum(1 for v in vals if v.isdigit())

    # ensembl이 조금이라도 보이면 ensembl 우선
    if ensembl_like / len(vals) >= 0.3:
        return "ensembl"

    # 대부분이 숫자면 entrez
    if digit_like / len(vals) >= 0.7:
        return "entrez"

    return "symbol"


# ======================================================
# Post-diagnosis helper
# ======================================================
def _safe_post_diagnosis(df_std: pd.DataFrame) -> Dict[str, Any]:
    """
    표준화 결과(df_std)를 '진단기' 입력 형태로 살짝 변환해서 재진단.
    - diagnose_dataframe는 보통 "Gene_Symbol 컬럼"을 first_col로 잡는 편이라
      reset_index 후 Gene_Symbol로 명시해주는게 안전.
    """
    try:
        tmp = df_std.reset_index().rename(columns={"index": "Gene_Symbol"})
        post = diagnose_dataframe(tmp)
        return post.model_dump()
    except Exception as e:
        return {"error": str(e)}


# ======================================================
# ✅ (추가) value_type 결정 로직
# - 진단기가 value_type을 못맞추는 경우가 많아서("unknown"),
#   표준화 엔진이 최종 truth를 명시한다.
# ======================================================
def _decide_value_type(
    *,
    force_log2: bool,
    value_type_override: Optional[str],
    diagnosis_scale: str,
) -> str:
    """
    value_type은 '데이터 의미'를 표현하는 메타 정보.
    - force_log2=True면: 기본값 "log2_expression" (override 가능)
    - force_log2=False면: 진단 스케일에 따라 힌트 제공, 모르면 unknown 유지
    """
    if value_type_override:
        return str(value_type_override)

    if force_log2:
        return "log2_expression"

    # force_log2가 아니면, 진단 스케일 기반으로 추정(보수적으로)
    s = (diagnosis_scale or "").lower()
    if s == "log2":
        return "log2_expression"
    if s == "raw":
        return "raw_expression"

    return "unknown"


# ======================================================
# Main
# ======================================================
def standardize_dataframe(
    df: pd.DataFrame,
    diagnosis: Optional[DiagnosisResult] = None,
    target_gene_id: str = "symbol",
    species: str = "human",
    force_log2: bool = False,
    log2_eps: float = 1.0,
    # ✅ (추가) value_type 강제 지정 (원하면 "log2_expression" 등으로 확정 가능)
    value_type_override: Optional[str] = None,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """
    DataFrame을 표준 형식으로 변환합니다.

    표준 형식:
    - genes × samples
    - gene id = target_gene_id (기본 symbol)
    - numeric values only
    - (옵션) force_log2=True면 log2(x+eps)

    
    - force_log2 적용 시 value_type을 명시적으로 "log2_expression"으로 세팅하여
      API 응답에서 value_type="unknown"으로 남는 혼선을 줄입니다.
    """
    metadata: Dict[str, Any] = {}
    df_work = df.copy()

    # 1) 진단
    if diagnosis is None:
        diagnosis = diagnose_dataframe(df_work)
        metadata["diagnosis_performed"] = True
    else:
        metadata["diagnosis_performed"] = False

    metadata["original_shape"] = {"rows": int(df.shape[0]), "cols": int(df.shape[1])}
    metadata["original_orientation"] = diagnosis.normalized.orientation
    metadata["diagnosis_gene_id_type"] = diagnosis.normalized.gene_id.type
    metadata["diagnosis_scale"] = diagnosis.normalized.scale

    # (추가) 표준화 엔진이 최종적으로 사용할 value_type 결정(초기 세팅)
    # - 실제 log2 적용은 10단계에서 이뤄지므로, 최종 기록은 10단계에서 다시 확정
    metadata["value_type_planned"] = _decide_value_type(
        force_log2=force_log2,
        value_type_override=value_type_override,
        diagnosis_scale=metadata["diagnosis_scale"],
    )

    # 2) orientation 수정
    df_work = auto_detect_and_fix_orientation(df_work, diagnosis)
    metadata["orientation_fixed"] = True

    # 3) 유전자 ID 위치 결정
    gene_id_column = None
    preferred_gene_id_columns = [
        "Gene_Symbol", "gene_symbol", "GENE_SYMBOL", "GeneSymbol",
        "Symbol", "symbol", "SYMBOL",
        "Gene_ID", "gene_id", "GENE_ID", "GeneID",
        "Gene", "gene", "GENE",
        "ID_REF",
    ]
    for col_name in preferred_gene_id_columns:
        if col_name in df_work.columns:
            gene_id_column = col_name
            break

    # gene_id_column이 없으면 index/첫 컬럼 휴리스틱
    if gene_id_column is None:
        if df_work.index is not None and df_work.index.dtype == "object":
            idx_sample = list(df_work.index[:10])
            # index가 0..n 숫자면 첫 컬럼을 gene id로 취급
            if idx_sample and all(str(v).isdigit() for v in idx_sample):
                if len(df_work.columns) > 0:
                    gene_id_column = df_work.columns[0]
        else:
            if len(df_work.columns) > 0:
                gene_id_column = df_work.columns[0]

    metadata["chosen_gene_id_column"] = gene_id_column

    # 3-1) 선택된 gene_id_column 값 기반으로 gene_id 타입 재추정 (오진 방지 핵심)
    inferred_from_selected = "unknown"
    if gene_id_column and gene_id_column in df_work.columns:
        sample_vals = df_work[gene_id_column].dropna().astype(str).head(50).tolist()
        inferred_from_selected = _infer_gene_id_type_from_values(sample_vals)

    metadata["inferred_id_type_from_selected_gene_id"] = inferred_from_selected

    # 4) 숫자 변환
    preserve = [gene_id_column] if gene_id_column else []
    df_work, numeric_coerce_meta = _coerce_numeric_columns(df_work, preserve_columns=preserve)
    metadata["numeric_coercion"] = numeric_coerce_meta

    # 5) 메타데이터 제거 (gene_id_column은 보존)
    if gene_id_column:
        df_work = remove_metadata_columns(df_work, preserve_columns=[gene_id_column])
    else:
        df_work = remove_metadata_columns(df_work)
    metadata["metadata_removed"] = True

    # ✅ (추가) log2 적용 전 값 분포 요약(디버깅/검증용)
    # - force_log2를 켰는데도 결과가 이상하면 여기와 post를 비교하면 됨
    metadata["value_stats_pre_log2"] = _quick_value_stats(df_work)

    # 6) 유전자 ID 매핑
    # 진단(diagnosis) 오진 가능 → selected gene column 기반 추정값을 우선 사용
    inferred_id_type_to_use = (
        inferred_from_selected
        if inferred_from_selected != "unknown"
        else diagnosis.normalized.gene_id.type
    )
    metadata["gene_id_type_used_for_mapping"] = inferred_id_type_to_use

    if inferred_id_type_to_use != target_gene_id:
        df_work, mapping_metadata = normalize_gene_ids(
            df_work,
            target_type=target_gene_id,
            gene_id_column=gene_id_column,
            inferred_id_type=inferred_id_type_to_use,
            species=species,
        )
        metadata["gene_id_mapping"] = mapping_metadata

        # 매핑이 0개면: 오진/컬럼 문제 가능성이 크므로 즉시 에러로 명확히 안내
        if int(mapping_metadata.get("n_genes_output", 0)) == 0:
            raise ValueError(
                f"gene_id 매핑 결과가 0개입니다. "
                f"(gene_id_column={gene_id_column}, inferred_id_type={inferred_id_type_to_use}, target={target_gene_id})"
            )
    else:
        metadata["gene_id_mapping"] = {
            "mapping_rate": 1.0,
            "id_type": inferred_id_type_to_use,
            "target_type": target_gene_id,
            "n_genes_input": int(df_work.shape[0]),
            "n_genes_output": int(df_work.shape[0]),
        }

    # 7) gene_id_column을 index로
    if gene_id_column and gene_id_column in df_work.columns:
        df_work = df_work.set_index(gene_id_column)

    # 8) 결측/빈 컬럼 정리
    df_work = df_work.dropna(how="all")
    df_work = df_work.dropna(axis=1, how="all")

    # 9) index 중복 제거(평균)
    if df_work.index.duplicated().any():
        df_work = df_work.groupby(df_work.index).mean()

    # 10) (옵션) log2 스케일 통일
    # ✅ applied 여부를 명확히 기록해서, 이후 compare-smart/full/interpret에서 "진짜 적용됐는지" 바로 확인 가능
    applied = False
    num_cols_count = int(df_work.select_dtypes(include=["number"]).shape[1])

    metadata["scale_harmonization"] = {
        "force_log2": bool(force_log2),
        "applied": False,          # ✅ 아래에서 True로 바뀜
        "eps": float(log2_eps),
        "numeric_cols": num_cols_count,
    }

    if force_log2:
        df_work = _apply_log2(df_work, eps=log2_eps)
        applied = True

    metadata["scale_harmonization"]["applied"] = applied

    # ✅ (추가) log2 적용 후 값 분포 요약(검증)
    metadata["value_stats_post_log2"] = _quick_value_stats(df_work)

    # ✅ (추가) 최종 value_type 확정 기록
    # - force_log2=True이면 무조건 log2_expression(override 가능)
    metadata["value_type"] = _decide_value_type(
        force_log2=force_log2,
        value_type_override=value_type_override,
        diagnosis_scale=metadata["diagnosis_scale"],  # 참고값 (force_log2가 최우선)
    )

    # ✅ 11) 표준화 후 재진단(최종 scale 확인용)
    # - 여기서 normalized.scale이 log2로 잡히면 "진짜 log2 적용"을 화면에서 증명 가능
    metadata["post_diagnosis"] = _safe_post_diagnosis(df_work)

    metadata["final_shape"] = {"rows": int(df_work.shape[0]), "cols": int(df_work.shape[1])}
    metadata["final_gene_id_type"] = target_gene_id

    return df_work, metadata
