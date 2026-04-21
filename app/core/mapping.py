from __future__ import annotations

from typing import Dict, List
from io import StringIO, BytesIO
import pandas as pd

# 개선된 범용 로더 사용
from app.core.loaders import load_df_generic


# ======================================================
# Platform (GPL) annotation loader
# ======================================================
def load_platform_annotation(filename: str, content: bytes) -> pd.DataFrame:
    """
    플랫폼(GPL) annotation 파일 로더
    - load_df_generic을 사용하여 구분자 자동 감지 및 안정성 향상
    - 주석 줄(#으로 시작) 자동 건너뛰기
    지원 포맷:
    - csv
    - tsv
    - txt
    - xlsx / xls
    
    Args:
        filename: 파일명
        content: 파일 바이너리 내용
    
    Returns:
        로드된 DataFrame
    
    Raises:
        ValueError: 지원하지 않는 파일 형식이거나 파싱 실패 시
    """
    # 개선된 범용 로더 사용 (구분자 자동 감지 포함, comment='#' 지원)
    df = load_df_generic(filename, content)
    
    # Platform annotation 파일은 보통 탭 구분이므로, 컬럼이 하나로 합쳐진 경우 재시도
    if len(df.columns) == 1 and '\t' in str(df.columns[0]):
        # 텍스트 재로드 시도 (탭 구분자 명시)
        from io import StringIO
        text = content.decode("utf-8", errors="ignore")
        try:
            df = pd.read_csv(
                StringIO(text),
                sep="\t",
                comment="#",
                header=0,
                engine="python",
                encoding_errors="ignore",
            )
            # 빈 컬럼 제거
            df = df.loc[:, ~df.columns.astype(str).str.contains("^Unnamed", na=False)]
        except Exception as e:
            # 재시도 실패하면 원본 반환
            pass
    
    return df


# ======================================================
# Build probe → gene symbol mapping
# ======================================================
def _extract_symbols_from_gene_assignment(gene_assignment_str: str) -> List[str]:
    """
    gene_assignment 컬럼에서 Gene Symbol 추출
    형식: "ID // Symbol // Description // Location // Entrez ID /// ..."
    """
    if pd.isna(gene_assignment_str) or gene_assignment_str == "---" or str(gene_assignment_str).strip() == "":
        return []
    
    symbols = set()
    text = str(gene_assignment_str)
    
    # /// 로 분리 (여러 transcript cluster)
    clusters = text.split("///")
    
    for cluster in clusters:
        cluster = cluster.strip()
        if not cluster:
            continue
        
        # // 로 분리
        parts = cluster.split("//")
        if len(parts) >= 2:
            symbol = parts[1].strip()  # 두 번째 필드가 Symbol
            if symbol and symbol != "---":
                symbols.add(symbol)
    
    return list(symbols)


def build_probe_to_symbol_map(
    platform_df: pd.DataFrame,
    probe_col_candidates=(
        "ID",
        "ID_REF",
        "Probe",
        "Probe_ID",
        "PROBE_ID",
        "probe_id",
    ),
    symbol_col_candidates=(
        "Gene Symbol",
        "Gene symbol",
        "GENE_SYMBOL",
        "Symbol",
        "SYMBOL",
        "GeneSymbol",
        "gene_symbol",
    ),
) -> Dict[str, str]:
    """
    GPL annotation DataFrame에서
    probe ID → Gene Symbol 매핑 딕셔너리 생성
    
    지원 방식:
    1. 명시적 Gene Symbol 컬럼 사용
    2. gene_assignment 컬럼에서 Symbol 추출 (GPL6244 등)
    """

    # 컬럼 소문자 매핑
    col_map = {str(c).lower(): c for c in platform_df.columns}

    probe_col = None
    symbol_col = None

    # Probe ID 컬럼 찾기
    for cand in probe_col_candidates:
        if cand.lower() in col_map:
            probe_col = col_map[cand.lower()]
            break

    if probe_col is None:
        raise ValueError(
            "Failed to find probe ID column in platform annotation.\n"
            f"Available columns: {list(platform_df.columns)}"
        )

    # Gene Symbol 컬럼 찾기
    for cand in symbol_col_candidates:
        if cand.lower() in col_map:
            symbol_col = col_map[cand.lower()]
            break

    # 명시적 Symbol 컬럼이 있는 경우
    if symbol_col is not None:
        df = platform_df[[probe_col, symbol_col]].copy()

        # 문자열 정리
        df[probe_col] = df[probe_col].astype(str).str.strip()
        df[symbol_col] = df[symbol_col].astype(str).str.strip()

        # 비어있거나 의미 없는 값 제거
        df = df[df[symbol_col].notna()]
        df = df[df[symbol_col] != ""]
        df = df[df[symbol_col] != "---"]

        # "TP53 /// P53" 같은 경우 → 첫 심볼만 사용
        df[symbol_col] = (
            df[symbol_col]
            .str.split(r"\s*///\s*")
            .str[0]
            .str.split(r"\s*;\s*")
            .str[0]
            .str.split(r"\s*,\s*")
            .str[0]
        )

        return dict(zip(df[probe_col], df[symbol_col]))
    
    # gene_assignment 컬럼에서 Symbol 추출 (GPL6244 등)
    if "gene_assignment" in platform_df.columns:
        mapping = {}
        for _, row in platform_df.iterrows():
            probe_id = str(row[probe_col]).strip()
            if probe_id and probe_id != "nan":
                symbols = _extract_symbols_from_gene_assignment(row["gene_assignment"])
                if symbols:
                    # 여러 Symbol이 있으면 첫 번째만 사용 (또는 가장 일반적인 것 선택)
                    mapping[probe_id] = symbols[0]
        
        if mapping:
            return mapping
    
    # 둘 다 실패
    raise ValueError(
        "Failed to find Gene Symbol information in platform annotation.\n"
        f"Available columns: {list(platform_df.columns)}\n"
        "Expected either a 'Gene Symbol' column or 'gene_assignment' column."
    )


# ======================================================
# GEO series_matrix → Symbol table
# ======================================================
def geo_probe_table_to_symbol(
    geo_df: pd.DataFrame,
    probe_to_symbol: Dict[str, str],
    probe_col_name: str = "ID_REF",
) -> pd.DataFrame:
    """
    GEO series_matrix 테이블을
    probe 기반 → Gene Symbol 기반 expression table로 변환

    결과:
    - index: Gene Symbol
    - columns: samples
    - 동일 Symbol 다중 probe → 평균(mean)
    """

    df = geo_df.copy()

    # probe 컬럼이 명시된 이름이 없으면 첫 컬럼 사용
    if probe_col_name not in df.columns:
        probe_col_name = str(df.columns[0])

    df[probe_col_name] = df[probe_col_name].astype(str).str.strip()

    # probe → symbol 매핑
    df["Gene_Symbol"] = df[probe_col_name].map(probe_to_symbol)

    # 매핑 실패 제거
    df = df[df["Gene_Symbol"].notna()]
    df = df[df["Gene_Symbol"] != ""]
    df = df[df["Gene_Symbol"] != "---"]

    # value 컬럼 추출
    value_cols = [
        c for c in df.columns
        if c not in [probe_col_name, "Gene_Symbol"]
    ]

    # numeric 변환
    for c in value_cols:
        df[c] = pd.to_numeric(df[c], errors="coerce")

    # Symbol 기준으로 probe collapse (mean)
    out = (
        df.groupby("Gene_Symbol", as_index=True)[value_cols]
        .mean()
    )

    return out
