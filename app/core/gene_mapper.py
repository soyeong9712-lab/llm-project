"""
강화된 유전자 ID 매핑 모듈
- Ensembl ID ↔ Entrez ID ↔ Gene Symbol 자동 변환
- mygene 패키지 활용 (biothings.io API)
- 안전한 필터링(매핑 성공한 것만 유지)
"""

from __future__ import annotations

from typing import Dict, List, Optional, Tuple, Any
import re
import pandas as pd
import mygene

mg = mygene.MyGeneInfo()


def _clean_id(x: str) -> str:
    """
    ✅ FIX: '1234.0', ' 1234 ', '1,234' 같은 케이스 정리
    """
    s = str(x).strip()
    s = s.replace(",", "")
    # 1234.0 -> 1234 (entrez로 들어오는 엑셀 값 대응)
    if re.match(r"^\d+\.0+$", s):
        s = s.split(".", 1)[0]
    return s


def map_to_symbol(ids: List[str], id_type: str, species: str = "human") -> Dict[str, str]:
    if not ids:
        return {}

    id_type_map = {
        "symbol": "symbol",
        "entrez": "entrezgene",
        "entrezgene": "entrezgene",
        "ensembl": "ensembl.gene",
        "ensembl.gene": "ensembl.gene",
        "ensembl.transcript": "ensembl.transcript",
        "ensembl.protein": "ensembl.protein",
    }
    query_id_type = id_type_map.get(id_type.lower(), id_type)

    # ✅ FIX: id 정리 + 중복 제거
    cleaned = [_clean_id(x) for x in ids if str(x).strip() != ""]
    cleaned = list(dict.fromkeys(cleaned))

    try:
        results = mg.querymany(
            cleaned,
            scopes=query_id_type,
            fields="symbol",
            species=species,
            returnall=True,
        )
    except Exception as e:
        raise RuntimeError(f"mygene API 호출 실패: {str(e)}")

    mapping: Dict[str, str] = {}
    for item in results.get("out", []):
        query_id = item.get("query")
        symbol = item.get("symbol")
        if query_id and symbol:
            if isinstance(symbol, list):
                symbol = symbol[0]
            mapping[str(query_id)] = str(symbol).strip()

    return mapping


def map_to_entrez(ids: List[str], id_type: str, species: str = "human") -> Dict[str, str]:
    if not ids:
        return {}

    id_type_map = {
        "symbol": "symbol",
        "entrez": "entrezgene",
        "entrezgene": "entrezgene",
        "ensembl": "ensembl.gene",
        "ensembl.gene": "ensembl.gene",
    }
    query_id_type = id_type_map.get(id_type.lower(), id_type)

    cleaned = [_clean_id(x) for x in ids if str(x).strip() != ""]
    cleaned = list(dict.fromkeys(cleaned))

    try:
        results = mg.querymany(
            cleaned,
            scopes=query_id_type,
            fields="entrezgene",
            species=species,
            returnall=True,
        )
    except Exception as e:
        raise RuntimeError(f"mygene API 호출 실패: {str(e)}")

    mapping: Dict[str, str] = {}
    for item in results.get("out", []):
        query_id = item.get("query")
        entrez = item.get("entrezgene")
        if query_id and entrez:
            if isinstance(entrez, list):
                entrez = entrez[0]
            mapping[str(query_id)] = str(entrez).strip()

    return mapping


def map_to_ensembl(ids: List[str], id_type: str, species: str = "human") -> Dict[str, str]:
    if not ids:
        return {}

    id_type_map = {
        "symbol": "symbol",
        "entrez": "entrezgene",
        "entrezgene": "entrezgene",
        "ensembl": "ensembl.gene",
        "ensembl.gene": "ensembl.gene",
    }
    query_id_type = id_type_map.get(id_type.lower(), id_type)

    cleaned = [_clean_id(x) for x in ids if str(x).strip() != ""]
    cleaned = list(dict.fromkeys(cleaned))

    try:
        results = mg.querymany(
            cleaned,
            scopes=query_id_type,
            fields="ensembl.gene",
            species=species,
            returnall=True,
        )
    except Exception as e:
        raise RuntimeError(f"mygene API 호출 실패: {str(e)}")

    mapping: Dict[str, str] = {}
    for item in results.get("out", []):
        query_id = item.get("query")
        ensembl = item.get("ensembl", {})
        if not query_id or not ensembl:
            continue

        if isinstance(ensembl, dict):
            gene_id = ensembl.get("gene", "")
        elif isinstance(ensembl, list):
            gene_id = ensembl[0].get("gene", "") if ensembl else ""
        else:
            gene_id = str(ensembl)

        if gene_id:
            mapping[str(query_id)] = str(gene_id).strip()

    return mapping


def _infer_id_type_simple(ids: List[str]) -> str:
    """
    ✅ FIX: standardize에서 gene_id_column 기준으로 재추정할 때 사용
    """
    import re
    sample = [_clean_id(x) for x in ids[:200] if str(x).strip() != ""]
    if not sample:
        return "unknown"
    ensembl_count = sum(1 for gid in sample if re.match(r"^ENS[GTEP]\d+", gid, re.I))
    entrez_count = sum(1 for gid in sample if re.match(r"^\d+$", gid))
    if ensembl_count / len(sample) > 0.6:
        return "ensembl"
    if entrez_count / len(sample) > 0.6:
        return "entrez"
    return "symbol"


def normalize_gene_ids(
    df: pd.DataFrame,
    target_type: str = "symbol",
    gene_id_column: Optional[str] = None,
    inferred_id_type: Optional[str] = None,
    species: str = "human",
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """
    ✅ FIX 핵심:
    - 매핑 성공한 행만 남김(실패한 건 버림)
    - 기존 코드는 df.index != pd.Index(gene_ids) 같은 비교로 정상 필터링이 안 됨
    """
    df = df.copy()

    # 유전자 ID 추출
    if gene_id_column and gene_id_column in df.columns:
        raw_ids = df[gene_id_column].astype(str).tolist()
        use_index = False
    else:
        raw_ids = df.index.astype(str).tolist()
        use_index = True

    if not raw_ids:
        raise ValueError("유전자 ID를 찾을 수 없습니다.")

    cleaned_ids = [_clean_id(x) for x in raw_ids]

    # ID 타입 결정
    if inferred_id_type and inferred_id_type != "unknown":
        id_type = inferred_id_type
    else:
        id_type = _infer_id_type_simple(cleaned_ids)

    # 이미 타겟 타입이면 그대로 반환
    if id_type == target_type:
        metadata = {
            "id_type": id_type,
            "target_type": target_type,
            "mapping_rate": 1.0,
            "n_genes_input": len(cleaned_ids),
            "n_genes_output": len(cleaned_ids),
            "n_mapped": len(cleaned_ids),
        }
        # index/col을 cleaned로만 정리
        if use_index:
            df.index = cleaned_ids
        else:
            df[gene_id_column] = cleaned_ids
        return df, metadata

    # 매핑 수행
    if target_type == "symbol":
        mapping = map_to_symbol(cleaned_ids, id_type, species)
    elif target_type == "entrez":
        mapping = map_to_entrez(cleaned_ids, id_type, species)
    elif target_type == "ensembl":
        mapping = map_to_ensembl(cleaned_ids, id_type, species)
    else:
        raise ValueError(f"지원하지 않는 타겟 타입: {target_type}")

    # ✅ FIX: 매핑 성공한 것만 남기기
    # mapped_id가 존재하고, 빈 문자열이 아니어야 함
    mapped = [mapping.get(gid, "") for gid in cleaned_ids]
    keep_mask = [bool(mid) for mid in mapped]

    if use_index:
        df = df.loc[keep_mask].copy()
        df.index = [mid for mid, keep in zip(mapped, keep_mask) if keep]
    else:
        df = df.loc[keep_mask].copy()
        df[gene_id_column] = [mid for mid, keep in zip(mapped, keep_mask) if keep]

    # 중복 처리(동일 gene로 여러 행이 합쳐질 수 있음)
    if use_index:
        if df.index.duplicated().any():
            numeric_cols = df.select_dtypes(include=["number"]).columns
            df = df.groupby(df.index)[numeric_cols].mean()
    else:
        if df[gene_id_column].duplicated().any():
            numeric_cols = df.select_dtypes(include=["number"]).columns
            df = df.groupby(df[gene_id_column])[numeric_cols].mean()

    mapping_rate = (sum(keep_mask) / len(cleaned_ids)) if cleaned_ids else 0.0

    metadata = {
        "id_type": id_type,
        "target_type": target_type,
        "mapping_rate": float(mapping_rate),
        "n_genes_input": len(cleaned_ids),
        "n_genes_output": int(df.shape[0]),
        "n_mapped": int(sum(keep_mask)),
    }
    return df, metadata
