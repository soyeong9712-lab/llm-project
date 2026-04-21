# app/visualization/plots.py
from __future__ import annotations

import base64
from io import BytesIO
from typing import Dict, Any, List, Tuple, Optional

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def _fig_to_png_bytes(fig) -> bytes:
    buf = BytesIO()
    fig.savefig(buf, format="png", dpi=160, bbox_inches="tight")
    plt.close(fig)
    buf.seek(0)
    return buf.getvalue()


def _png_bytes_to_b64(png_bytes: bytes) -> str:
    return base64.b64encode(png_bytes).decode("utf-8")


def to_base64_png(png_bytes: bytes) -> str:
    return _png_bytes_to_b64(png_bytes)


def to_data_uri_png(png_bytes: bytes) -> str:
    return f"data:image/png;base64,{to_base64_png(png_bytes)}"


def _to_numeric_df(df: pd.DataFrame) -> pd.DataFrame:
    out = df.apply(pd.to_numeric, errors="coerce")
    out = out.replace([np.inf, -np.inf], np.nan)
    out = out.dropna(axis=0, how="all")
    return out


def _safe_corrcoef(x: np.ndarray, y: np.ndarray) -> Optional[float]:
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


def _pick_label_indices(x: np.ndarray, y: np.ndarray, max_labels: int) -> List[int]:
    if x is None or y is None:
        return []
    if len(x) == 0 or len(y) == 0:
        return []
    if max_labels <= 0:
        return []

    cx = float(np.nanmean(x))
    cy = float(np.nanmean(y))
    d = (x - cx) ** 2 + (y - cy) ** 2
    d = np.where(np.isnan(d), -np.inf, d)
    order = np.argsort(-d)
    return order[: min(max_labels, len(order))].tolist()


def _neglog10(p: float, eps: float = 1e-300) -> float:
    """
    -log10(p)
    p가 0 또는 NaN이면 안전 처리
    """
    if p is None:
        return float("nan")
    try:
        pv = float(p)
    except Exception:
        return float("nan")
    if np.isnan(pv):
        return float("nan")
    pv = max(pv, eps)
    return float(-np.log10(pv))


# ======================================================
# 1) PCA scatter (A vs B) - separate report 2개
# ======================================================
def plot_pca_scatter_from_report(
    pca_a: Dict[str, Any] | None,
    pca_b: Dict[str, Any] | None,
    title: str = "PCA (A vs B)",
    max_labels: int = 8,
) -> Tuple[bytes, Dict[str, Any]]:
    # ✅ None 방어
    pca_a = pca_a or {}
    pca_b = pca_b or {}

    def _to_xy(points: List[Dict[str, Any]]):
        xs, ys, labels = [], [], []
        for p in points or []:
            xs.append(float(p.get("pc1", 0.0) or 0.0))
            ys.append(float(p.get("pc2", 0.0) or 0.0))
            labels.append(str(p.get("sample", "") or ""))
        return np.array(xs), np.array(ys), labels

    xa, ya, la = _to_xy(pca_a.get("points", []))
    xb, yb, lb = _to_xy(pca_b.get("points", []))

    eva = pca_a.get("explained_variance_ratio", [])
    evb = pca_b.get("explained_variance_ratio", [])

    fig = plt.figure()
    ax = fig.add_subplot(111)

    ax.scatter(xa, ya, label="A", alpha=0.8)
    ax.scatter(xb, yb, label="B", alpha=0.8)

    total_pts = int(len(xa) + len(xb))
    label_cap = max(3, max_labels // 2) if total_pts > 60 else max_labels

    idx_a = _pick_label_indices(xa, ya, label_cap)
    idx_b = _pick_label_indices(xb, yb, label_cap)

    bbox = dict(boxstyle="round,pad=0.2", alpha=0.35)
    for i in idx_a:
        t = la[i]
        if t:
            ax.text(xa[i], ya[i], t, fontsize=8, bbox=bbox)
    for i in idx_b:
        t = lb[i]
        if t:
            ax.text(xb[i], yb[i], t, fontsize=8, bbox=bbox)

    pc1_pct = round(float(eva[0]) * 100, 2) if len(eva) > 0 else None
    pc2_pct = round(float(eva[1]) * 100, 2) if len(eva) > 1 else None
    ax.set_xlabel(f"PC1 ({pc1_pct}%)" if pc1_pct is not None else "PC1")
    ax.set_ylabel(f"PC2 ({pc2_pct}%)" if pc2_pct is not None else "PC2")
    ax.set_title(title)
    ax.legend()
    ax.grid(True, alpha=0.2)

    png = _fig_to_png_bytes(fig)
    meta = {
        "a_explained_variance_ratio": eva,
        "b_explained_variance_ratio": evb,
        "n_points_a": int(len(xa)),
        "n_points_b": int(len(xb)),
        "label_cap_used": int(label_cap),
        "labeled_points_a": int(len(idx_a)),
        "labeled_points_b": int(len(idx_b)),
    }
    return png, meta


# ======================================================
# ✅ PCA scatter (A+B combined)
# ======================================================
def plot_pca_scatter_combined_from_report(
    pca_combined: Dict[str, Any] | None,
    title: str = "PCA (A+B combined)",
    max_labels: int = 8,
) -> Tuple[bytes, Dict[str, Any]]:
    pca_combined = pca_combined or {}
    pts = pca_combined.get("points", []) or []

    xa, ya, la = [], [], []
    xb, yb, lb = [], [], []
    for p in pts:
        g = str(p.get("group", "") or "")
        x = float(p.get("pc1", 0.0) or 0.0)
        y = float(p.get("pc2", 0.0) or 0.0)
        t = str(p.get("sample", "") or "")
        if g.upper() == "B":
            xb.append(x); yb.append(y); lb.append(t)
        else:
            xa.append(x); ya.append(y); la.append(t)

    xa = np.array(xa); ya = np.array(ya)
    xb = np.array(xb); yb = np.array(yb)

    ev = pca_combined.get("explained_variance_ratio", [])

    fig = plt.figure()
    ax = fig.add_subplot(111)

    ax.scatter(xa, ya, label="A", alpha=0.8)
    ax.scatter(xb, yb, label="B", alpha=0.8)

    total_pts = int(len(xa) + len(xb))
    label_cap = max(3, max_labels // 2) if total_pts > 60 else max_labels

    idx_a = _pick_label_indices(xa, ya, label_cap)
    idx_b = _pick_label_indices(xb, yb, label_cap)

    bbox = dict(boxstyle="round,pad=0.2", alpha=0.35)
    for i in idx_a:
        t = la[i]
        if t:
            ax.text(xa[i], ya[i], t, fontsize=8, bbox=bbox)
    for i in idx_b:
        t = lb[i]
        if t:
            ax.text(xb[i], yb[i], t, fontsize=8, bbox=bbox)

    pc1_pct = round(float(ev[0]) * 100, 2) if len(ev) > 0 else None
    pc2_pct = round(float(ev[1]) * 100, 2) if len(ev) > 1 else None
    ax.set_xlabel(f"PC1 ({pc1_pct}%)" if pc1_pct is not None else "PC1")
    ax.set_ylabel(f"PC2 ({pc2_pct}%)" if pc2_pct is not None else "PC2")
    ax.set_title(title)
    ax.legend()
    ax.grid(True, alpha=0.2)

    png = _fig_to_png_bytes(fig)
    meta = {
        "explained_variance_ratio": ev,
        "n_points_a": int(len(xa)),
        "n_points_b": int(len(xb)),
        "label_cap_used": int(label_cap),
        "labeled_points_a": int(len(idx_a)),
        "labeled_points_b": int(len(idx_b)),
    }
    return png, meta


def plot_gene_mean_correlation(
    a_aligned: pd.DataFrame,
    b_aligned: pd.DataFrame,
    title: str = "Gene mean correlation (A vs B)",
) -> Tuple[bytes, Dict[str, Any]]:
    a_aligned = _to_numeric_df(a_aligned)
    b_aligned = _to_numeric_df(b_aligned)

    a_mean = a_aligned.mean(axis=1, skipna=True)
    b_mean = b_aligned.mean(axis=1, skipna=True)

    common = a_mean.index.intersection(b_mean.index)
    a_mean = a_mean.loc[common].astype(float)
    b_mean = b_mean.loc[common].astype(float)

    mask = ~(a_mean.isna() | b_mean.isna())
    a_vals = a_mean[mask].values
    b_vals = b_mean[mask].values

    pearson = _safe_corrcoef(a_vals, b_vals)

    fig = plt.figure()
    ax = fig.add_subplot(111)
    ax.scatter(a_vals, b_vals, alpha=0.5)
    ax.set_xlabel("A gene mean")
    ax.set_ylabel("B gene mean")
    ax.set_title(title + (f" | pearson={pearson:.3f}" if pearson is not None else ""))
    ax.grid(True, alpha=0.2)

    png = _fig_to_png_bytes(fig)
    meta = {"n_genes": int(len(a_vals)), "pearson": pearson}
    return png, meta


def plot_top_diff_heatmap(
    a_aligned: pd.DataFrame,
    b_aligned: pd.DataFrame,
    top_k: int = 30,
    title: str = "Top differential genes (mean A vs mean B)",
) -> Tuple[bytes, Dict[str, Any]]:
    a_aligned = _to_numeric_df(a_aligned)
    b_aligned = _to_numeric_df(b_aligned)

    a_mean = a_aligned.mean(axis=1, skipna=True)
    b_mean = b_aligned.mean(axis=1, skipna=True)

    common = a_mean.index.intersection(b_mean.index)
    a_mean = a_mean.loc[common].astype(float)
    b_mean = b_mean.loc[common].astype(float)

    mask = ~(a_mean.isna() | b_mean.isna())
    a_mean = a_mean[mask]
    b_mean = b_mean[mask]

    if len(a_mean) == 0:
        fig = plt.figure()
        ax = fig.add_subplot(111)
        ax.text(0.5, 0.5, "No valid genes for heatmap", ha="center", va="center")
        ax.set_axis_off()
        png = _fig_to_png_bytes(fig)
        return png, {"top_k": int(top_k), "top_genes": []}

    diff = (a_mean - b_mean).abs()
    top_genes = diff.sort_values(ascending=False).head(int(top_k)).index.tolist()

    mat = np.vstack([a_mean.loc[top_genes].values, b_mean.loc[top_genes].values]).T

    fig = plt.figure(figsize=(6, max(4, int(len(top_genes) * 0.22))))
    ax = fig.add_subplot(111)
    im = ax.imshow(mat, aspect="auto")

    ax.set_yticks(np.arange(len(top_genes)))
    ax.set_yticklabels(top_genes, fontsize=8)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["A_mean", "B_mean"])
    ax.set_title(title)

    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

    png = _fig_to_png_bytes(fig)
    meta = {"top_k": int(len(top_genes)), "requested_top_k": int(top_k), "top_genes": top_genes}
    return png, meta


# ======================================================
# ✅ 2) Volcano plot (from differential gene rows)
#   - rows: [{gene, log2_fold_change, p_value, q_value, direction...}, ...]
# ======================================================
def plot_volcano_from_diff_rows(
    rows: List[Dict[str, Any]] | None,
    title: str = "Volcano plot (log2FC vs -log10(q))",
    use_q: bool = True,
    sig_thr: float = 0.05,
    fc_thr: float = 1.0,
    max_labels: int = 12,
) -> Tuple[bytes, Dict[str, Any]]:
    rows = rows or []

    # 안전 파싱
    genes: List[str] = []
    log2fc: List[float] = []
    p_or_q: List[float] = []

    for r in rows:
        g = str(r.get("gene", "") or "")
        fc = r.get("log2_fold_change", None)
        pv = r.get("q_value", None) if use_q else r.get("p_value", None)

        try:
            fc = float(fc)
        except Exception:
            continue

        try:
            pv = float(pv)
        except Exception:
            pv = np.nan

        genes.append(g)
        log2fc.append(fc)
        p_or_q.append(pv)

    if len(log2fc) == 0:
        fig = plt.figure()
        ax = fig.add_subplot(111)
        ax.text(0.5, 0.5, "No valid rows for volcano", ha="center", va="center")
        ax.set_axis_off()
        return _fig_to_png_bytes(fig), {"n_points": 0}

    x = np.array(log2fc, dtype=float)
    y = np.array([_neglog10(v) for v in p_or_q], dtype=float)

    # 유의점(라벨 후보)
    # 기준: q(or p) < sig_thr AND |log2FC| >= fc_thr
    pv_arr = np.array(p_or_q, dtype=float)
    sig_mask = (pv_arr < float(sig_thr)) & (np.abs(x) >= float(fc_thr)) & ~np.isnan(y)

    # 라벨용: y가 큰 것 우선
    sig_idx = np.where(sig_mask)[0]
    if len(sig_idx) > 0:
        order = sig_idx[np.argsort(-y[sig_idx])]
        label_idx = order[: min(max_labels, len(order))].tolist()
    else:
        # 유의점이 없으면 y 상위 몇 개 라벨
        order = np.argsort(-np.nan_to_num(y, nan=-np.inf))
        label_idx = order[: min(max_labels, len(order))].tolist()

    fig = plt.figure(figsize=(7, 5))
    ax = fig.add_subplot(111)

    ax.scatter(x, y, alpha=0.6)

    # 기준선(색 지정 없이 선만)
    ax.axhline(_neglog10(sig_thr), linestyle="--", linewidth=1)
    ax.axvline(+fc_thr, linestyle="--", linewidth=1)
    ax.axvline(-fc_thr, linestyle="--", linewidth=1)

    # 라벨
    bbox = dict(boxstyle="round,pad=0.2", alpha=0.35)
    for i in label_idx:
        g = genes[i]
        if g:
            ax.text(x[i], y[i], g, fontsize=8, bbox=bbox)

    ax.set_xlabel("log2 fold change (A vs B)")
    ax.set_ylabel("-log10(q)" if use_q else "-log10(p)")
    ax.set_title(title)
    ax.grid(True, alpha=0.2)

    meta = {
        "n_points": int(len(x)),
        "use_q": bool(use_q),
        "sig_thr": float(sig_thr),
        "fc_thr": float(fc_thr),
        "n_sig_points": int(np.sum(sig_mask)),
        "labeled_points": int(len(label_idx)),
        "top_labeled_genes": [genes[i] for i in label_idx if genes[i]],
    }
    return _fig_to_png_bytes(fig), meta
