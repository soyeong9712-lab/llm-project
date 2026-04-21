# app/core/value_compare.py
from __future__ import annotations

from typing import Dict, Any, Tuple, List, Optional
import numpy as np
import pandas as pd

# scipy는 있으면 사용, 없으면 p-value는 None 처리
try:
    from scipy.stats import ttest_ind
except Exception:  # pragma: no cover
    ttest_ind = None


# ======================================================
# utils
# ======================================================
def _to_numeric_df(df: pd.DataFrame) -> pd.DataFrame:
    """숫자화 + inf -> nan + all-nan gene 제거"""
    out = df.copy()
    out = out.apply(pd.to_numeric, errors="coerce")
    out = out.replace([np.inf, -np.inf], np.nan)
    out = out.dropna(axis=0, how="all")
    return out


def _safe_corr(x: np.ndarray, y: np.ndarray) -> float | None:
    """pearson 상관 안전 계산"""
    if x is None or y is None:
        return None
    if len(x) < 2 or len(y) < 2:
        return None
    if np.all(np.isnan(x)) or np.all(np.isnan(y)):
        return None
    if np.nanstd(x) == 0 or np.nanstd(y) == 0:
        return None
    c = np.corrcoef(x, y)[0, 1]
    if np.isnan(c):
        return None
    return float(c)


def _zscore_rows(df: pd.DataFrame) -> pd.DataFrame:
    """gene(행) 기준 z-score (heatmap/pca 안정화용)"""
    x = df.values.astype(float)
    mu = np.nanmean(x, axis=1, keepdims=True)
    sd = np.nanstd(x, axis=1, keepdims=True)
    sd = np.where(sd == 0, 1.0, sd)
    z = (x - mu) / sd
    return pd.DataFrame(z, index=df.index, columns=df.columns)


def _cohens_d(x: np.ndarray, y: np.ndarray) -> Optional[float]:
    """
    Cohen's d (effect size)
    - 샘플 수가 너무 적거나 분산이 0이면 None
    """
    x = x[~np.isnan(x)]
    y = y[~np.isnan(y)]
    if x.size < 2 or y.size < 2:
        return None
    vx = np.var(x, ddof=1)
    vy = np.var(y, ddof=1)
    nx, ny = x.size, y.size
    pooled = ((nx - 1) * vx + (ny - 1) * vy) / max(nx + ny - 2, 1)
    if pooled <= 0:
        return None
    d = (np.mean(x) - np.mean(y)) / np.sqrt(pooled)
    if np.isnan(d) or np.isinf(d):
        return None
    return float(d)


def _welch_pvalue(x: np.ndarray, y: np.ndarray) -> Optional[float]:
    """
    Welch t-test p-value
    - scipy 없거나 샘플 수 부족이면 None
    """
    if ttest_ind is None:
        return None
    x = x[~np.isnan(x)]
    y = y[~np.isnan(y)]
    if x.size < 2 or y.size < 2:
        return None
    try:
        p = ttest_ind(x, y, equal_var=False).pvalue
        if p is None or np.isnan(p):
            return None
        return float(p)
    except Exception:
        return None


def _bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """
    Benjamini-Hochberg FDR
    - pvals에 NaN이 섞여 있으면 NaN은 그대로 유지
    """
    p = np.array(pvals, dtype=float)
    out = np.full_like(p, np.nan, dtype=float)
    mask = ~np.isnan(p)
    pv = p[mask]
    if pv.size == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order]
    n = ranked.size
    q = ranked * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0, 1)
    out_idx = np.where(mask)[0][order]
    out[out_idx] = q
    return out


# ======================================================
# 1) align on common genes
# ======================================================
def align_on_common_genes(
    df_a: pd.DataFrame,
    df_b: pd.DataFrame,
    *,
    min_common: int = 200,
) -> Tuple[pd.DataFrame, pd.DataFrame, List[str]]:
    """
    표준화된 표현행렬(genes x samples) 두 개를 공통 gene로 정렬.
    - index: gene symbol
    - columns: samples
    """
    if df_a is None or df_b is None:
        return pd.DataFrame(), pd.DataFrame(), []

    a = _to_numeric_df(df_a)
    b = _to_numeric_df(df_b)

    common = a.index.intersection(b.index)
    common_genes = [str(g) for g in common.tolist()]

    if len(common_genes) < int(min_common):
        # 최소 공통 유전자 미달이어도 "최대한" 결과는 반환
        pass

    a_aligned = a.loc[common].copy()
    b_aligned = b.loc[common].copy()

    if a_aligned.shape[1] == 0 or b_aligned.shape[1] == 0:
        return pd.DataFrame(), pd.DataFrame(), common_genes

    return a_aligned, b_aligned, common_genes


# ======================================================
# 2) summarize
# ======================================================
def summarize_values(df: pd.DataFrame) -> Dict[str, Any]:
    """값 분포 요약(표현값 스케일 감 잡기)"""
    if df is None or df.empty:
        return {"n_genes": 0, "n_samples": 0}

    x = _to_numeric_df(df).values.astype(float)
    flat = x[~np.isnan(x)]
    if flat.size == 0:
        return {"n_genes": int(df.shape[0]), "n_samples": int(df.shape[1]), "valid_values": 0}

    q = np.quantile(flat, [0.0, 0.01, 0.05, 0.5, 0.95, 0.99, 1.0])
    return {
        "n_genes": int(df.shape[0]),
        "n_samples": int(df.shape[1]),
        "valid_values": int(flat.size),
        "min": float(q[0]),
        "p01": float(q[1]),
        "p05": float(q[2]),
        "median": float(q[3]),
        "p95": float(q[4]),
        "p99": float(q[5]),
        "max": float(q[6]),
        "mean": float(np.mean(flat)),
        "std": float(np.std(flat)),
    }


# ======================================================
# 3) correlation report
# ======================================================
def correlation_report(
    a_aligned: pd.DataFrame,
    b_aligned: pd.DataFrame,
    *,
    top_var_n: int = 500,
) -> Dict[str, Any]:
    """
    - gene mean correlation (A vs B)
    - top variable genes 기준 mean correlation도 같이 제공
    """
    if a_aligned is None or b_aligned is None or a_aligned.empty or b_aligned.empty:
        return {"status": "empty"}

    a = _to_numeric_df(a_aligned)
    b = _to_numeric_df(b_aligned)

    common = a.index.intersection(b.index)
    a = a.loc[common]
    b = b.loc[common]

    a_mean = a.mean(axis=1, skipna=True)
    b_mean = b.mean(axis=1, skipna=True)

    mask = ~(a_mean.isna() | b_mean.isna())
    a_vals = a_mean[mask].values.astype(float)
    b_vals = b_mean[mask].values.astype(float)

    pearson_all = _safe_corr(a_vals, b_vals)

    # top variable genes (A+B 평균 분산 기준)
    a_var = a.var(axis=1, skipna=True)
    b_var = b.var(axis=1, skipna=True)
    var_score = (a_var.fillna(0) + b_var.fillna(0)) / 2.0
    top_genes = var_score.sort_values(ascending=False).head(int(top_var_n)).index

    a_mean_top = a_mean.loc[top_genes]
    b_mean_top = b_mean.loc[top_genes]
    mask2 = ~(a_mean_top.isna() | b_mean_top.isna())

    pearson_top = _safe_corr(
        a_mean_top[mask2].values.astype(float),
        b_mean_top[mask2].values.astype(float),
    )

    return {
        "n_common_genes": int(len(common)),
        "pearson_gene_mean_all": pearson_all,
        "pearson_gene_mean_top_var": pearson_top,
        "top_var_n": int(top_var_n),
    }


# ======================================================
# 4) PCA report (separate)
# ======================================================
def pca_report(df: pd.DataFrame, *, max_points: int = 200) -> Dict[str, Any]:
    """
    genes x samples -> samples x 2D points
    - sklearn 없이 numpy SVD로 구현(의존성 최소화)
    """
    if df is None or df.empty or df.shape[1] < 2:
        return {"points": [], "explained_variance_ratio": []}

    x = _to_numeric_df(df)

    # samples x genes
    M = x.T.values.astype(float)
    col_mean = np.nanmean(M, axis=0, keepdims=True)
    inds = np.where(np.isnan(M))
    M[inds] = np.take(col_mean, inds[1])

    M = M - M.mean(axis=0, keepdims=True)

    U, S, Vt = np.linalg.svd(M, full_matrices=False)
    scores = U[:, :2] * S[:2]

    var = (S ** 2)
    evr = (var / var.sum())[:2].tolist()

    samples = list(map(str, x.columns.tolist()))
    pts = []
    for i, sname in enumerate(samples[:max_points]):
        pts.append({"sample": sname, "pc1": float(scores[i, 0]), "pc2": float(scores[i, 1])})

    return {"points": pts, "explained_variance_ratio": evr}


# ======================================================
# 5) PCA report (combined A+B)
# ======================================================
def pca_report_combined(
    a_aligned: pd.DataFrame,
    b_aligned: pd.DataFrame,
    *,
    max_points: int = 300,
) -> Dict[str, Any]:
    """
    A/B를 sample 단위로 합쳐서 같은 PCA 공간에 투영
    """
    if a_aligned is None or b_aligned is None or a_aligned.empty or b_aligned.empty:
        return {"points": [], "explained_variance_ratio": []}

    a = _to_numeric_df(a_aligned)
    b = _to_numeric_df(b_aligned)

    common = a.index.intersection(b.index)
    a = a.loc[common]
    b = b.loc[common]

    Ma = a.T.values.astype(float)
    Mb = b.T.values.astype(float)

    for M in (Ma, Mb):
        col_mean = np.nanmean(M, axis=0, keepdims=True)
        inds = np.where(np.isnan(M))
        M[inds] = np.take(col_mean, inds[1])

    M = np.vstack([Ma, Mb])
    M = M - M.mean(axis=0, keepdims=True)

    U, S, Vt = np.linalg.svd(M, full_matrices=False)
    scores = U[:, :2] * S[:2]

    var = (S ** 2)
    evr = (var / var.sum())[:2].tolist()

    a_samples = list(map(str, a.columns.tolist()))
    b_samples = list(map(str, b.columns.tolist()))

    pts = []
    idx = 0
    for s in a_samples:
        pts.append({"sample": s, "group": "A", "pc1": float(scores[idx, 0]), "pc2": float(scores[idx, 1])})
        idx += 1
        if len(pts) >= max_points:
            break

    for s in b_samples:
        if len(pts) >= max_points:
            break
        pts.append({"sample": s, "group": "B", "pc1": float(scores[idx, 0]), "pc2": float(scores[idx, 1])})
        idx += 1

    return {"points": pts, "explained_variance_ratio": evr}


# ======================================================
# 6) heatmap/top-diff용 필터 (mt/ribo/housekeeping 제거)
# ======================================================
_MT_PREFIX = ("MT-", "mt-")
_RIBO_PREFIX = ("RPL", "RPS")
_HK_EXACT = {"GAPDH", "ACTB", "B2M", "EEF1A1", "HPRT1", "RPLP0", "TUBB", "TUBA1B"}


def filter_housekeeping_mt_ribo(
    df: pd.DataFrame,
    *,
    remove_mt: bool = True,
    remove_ribo: bool = True,
    remove_housekeeping: bool = True,
) -> pd.DataFrame:
    """heatmap/top-diff가 mt/ribo/housekeeping로만 도배되는 현상 완화용."""
    if df is None or df.empty:
        return df

    idx = df.index.astype(str)
    drop = pd.Series(False, index=idx)

    if remove_mt:
        drop |= idx.str.startswith(_MT_PREFIX)

    if remove_ribo:
        drop |= idx.str.startswith(_RIBO_PREFIX)

    if remove_housekeeping:
        drop |= idx.str.upper().isin(_HK_EXACT)

    keep_genes = idx[~drop.values]
    return df.loc[keep_genes].copy()


# ======================================================
# 7) Differential genes: stats (log2FC + effect size + (optional) p/q)
# ======================================================
def differential_gene_stats(
    a_aligned: pd.DataFrame,
    b_aligned: pd.DataFrame,
    *,
    remove_mt: bool = True,
    remove_ribo: bool = True,
    remove_housekeeping: bool = True,
) -> pd.DataFrame:
    """
    gene별 통계 테이블 생성.
    - log2FC = mean(A) - mean(B) (A/B가 log2 스케일이라는 전제)
    - effect_size = Cohen's d
    - p_value = Welch t-test (replicate >=2 & scipy 있을 때)
    - q_value = BH-FDR (p_value 있을 때만)
    """
    if a_aligned is None or b_aligned is None or a_aligned.empty or b_aligned.empty:
        return pd.DataFrame()

    a = _to_numeric_df(a_aligned)
    b = _to_numeric_df(b_aligned)

    common = a.index.intersection(b.index)
    a = a.loc[common]
    b = b.loc[common]

    # 필터(heatmap용이지만, MoA 논리에서도 mt/ribo dominance 완화 목적)
    if remove_mt or remove_ribo or remove_housekeeping:
        a = filter_housekeeping_mt_ribo(a, remove_mt=remove_mt, remove_ribo=remove_ribo, remove_housekeeping=remove_housekeeping)
        b = b.loc[a.index.intersection(b.index)]

    genes = a.index.intersection(b.index)
    a = a.loc[genes]
    b = b.loc[genes]

    rows = []
    pvals = []

    for g in genes:
        xa = a.loc[g].values.astype(float)
        xb = b.loc[g].values.astype(float)

        mean_a = float(np.nanmean(xa)) if np.any(~np.isnan(xa)) else np.nan
        mean_b = float(np.nanmean(xb)) if np.any(~np.isnan(xb)) else np.nan
        log2fc = mean_a - mean_b

        d = _cohens_d(xa, xb)
        p = _welch_pvalue(xa, xb)

        rows.append(
            {
                "gene": str(g),
                "mean_a": mean_a,
                "mean_b": mean_b,
                "log2fc": float(log2fc) if not np.isnan(log2fc) else np.nan,
                "effect_size_d": d,
                "p_value": p,
                "n_a": int(np.sum(~np.isnan(xa))),
                "n_b": int(np.sum(~np.isnan(xb))),
            }
        )
        pvals.append(p if p is not None else np.nan)

    df = pd.DataFrame(rows).set_index("gene", drop=True)

    # q-value
    q = _bh_fdr(np.array(pvals, dtype=float))
    df["q_value"] = q

    # direction
    df["direction"] = np.where(df["log2fc"] > 0, "up_in_a", np.where(df["log2fc"] < 0, "down_in_a", "flat"))

    # ranking: 우선 |log2fc|, 그다음 |d| (p-value는 있으면 참고)
    df["abs_log2fc"] = np.abs(df["log2fc"])
    df["abs_d"] = df["effect_size_d"].abs()

    return df.sort_values(["abs_log2fc", "abs_d"], ascending=False)


def differential_genes_with_direction(
    a_aligned: pd.DataFrame,
    b_aligned: pd.DataFrame,
    *,
    top_k: int = 100,
    remove_mt: bool = True,
    remove_ribo: bool = True,
    remove_housekeeping: bool = True,
) -> Dict[str, Any]:
    """
    기존 함수 유지 + 내부를 stats 기반으로 교체
    Returns:
        up_in_a/down_in_a: top_k gene list with stats
        fold_changes: {gene: log2fc}  (MoA/LLM에 넘기기 좋게)
    """
    stats = differential_gene_stats(
        a_aligned, b_aligned,
        remove_mt=remove_mt,
        remove_ribo=remove_ribo,
        remove_housekeeping=remove_housekeeping,
    )

    if stats is None or stats.empty:
        return {
            "up_in_a": [],
            "down_in_a": [],
            "top_k": int(top_k),
            "n_filtered_out": 0,
            "n_total_genes": 0,
            "fold_changes": {},
            "has_p_values": False,
        }

    up = stats[stats["direction"] == "up_in_a"].head(int(top_k))
    down = stats[stats["direction"] == "down_in_a"].head(int(top_k))

    def _to_list(df: pd.DataFrame) -> List[Dict[str, Any]]:
        out = []
        for gene, row in df.iterrows():
            out.append(
                {
                    "gene": str(gene),
                    "mean_a": None if pd.isna(row.get("mean_a")) else float(row["mean_a"]),
                    "mean_b": None if pd.isna(row.get("mean_b")) else float(row["mean_b"]),
                    "log2_fold_change": None if pd.isna(row.get("log2fc")) else float(row["log2fc"]),
                    "effect_size_d": None if pd.isna(row.get("effect_size_d")) else float(row["effect_size_d"]),
                    "p_value": None if pd.isna(row.get("p_value")) else float(row["p_value"]),
                    "q_value": None if pd.isna(row.get("q_value")) else float(row["q_value"]),
                    "n_a": int(row.get("n_a", 0)),
                    "n_b": int(row.get("n_b", 0)),
                }
            )
        return out

    fold_changes = {
        str(g): (None if pd.isna(stats.loc[g, "log2fc"]) else float(stats.loc[g, "log2fc"]))
        for g in stats.index[: min(len(stats), 2000)]
    }

    has_p = stats["p_value"].notna().any()

    return {
        "up_in_a": _to_list(up),
        "down_in_a": _to_list(down),
        "top_k": int(top_k),
        "n_filtered_out": 0,
        "n_total_genes": int(stats.shape[0]),
        "fold_changes": {k: v for k, v in fold_changes.items() if v is not None},
        "has_p_values": bool(has_p),
    }
