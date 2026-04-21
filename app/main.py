# app/main.py
from __future__ import annotations

from typing import List, Optional, Any, Dict
from io import StringIO

import pandas as pd
from fastapi.responses import HTMLResponse
from fastapi.templating import Jinja2Templates
from fastapi import Request

from fastapi import FastAPI, UploadFile, File, HTTPException
from pydantic import BaseModel, Field  # ✅ Field 추가

# 🔹 진단/비교 엔진
from app.core.diagnose import diagnose_dataframe
from app.core.compare import compare_dataframes

# ✅ 로더/매핑 유틸
from app.core.loaders import load_df_generic, load_geo_series_matrix, is_geo_series_matrix_text
from app.core.mapping import (
    load_platform_annotation,
    build_probe_to_symbol_map,
    geo_probe_table_to_symbol,
)

# 🆕 표준화/LLM 모듈
from app.core.standardize import standardize_dataframe
from app.core.dataset_finder import find_datasets
from app.core.interpreter import interpret_comparison, analyze_mechanism
from app.utils.llm_client import call_llm, check_ollama_connection
from app.schemas.dataset_finder import DatasetSearchResult
from app.schemas.interpretation import (
    InterpretationResult,
    MechanismAnalysis,
)  # ✅ MoAAnalysisResult 제거(없는 모델이면 import 에러 원인)

# ✅ 값 기반 비교 모듈
from app.core.value_compare import (
    align_on_common_genes,
    summarize_values,
    correlation_report,
    pca_report,
    pca_report_combined,   # ✅ combined PCA
    filter_housekeeping_mt_ribo,  # ✅ heatmap 필터
    differential_genes_with_direction,  # ✅ MoA/DEG 힌트용
    differential_gene_stats,  # ✅✅ [추가] 시각화용 표 데이터 추출에 사용
)

# ✅ MoA 분석 모듈
from app.core.moa_analysis import (
    pathway_enrichment,
    score_gene_sets,
    generate_moa_hypothesis,
)

# ======================================================
# ✅✅ 시각화 모듈 import (안전)
# ======================================================
PLOTS_AVAILABLE = True
PLOTS_IMPORT_ERROR: Optional[str] = None

try:
    from app.visualization.plots import (
        plot_pca_scatter_from_report,
        plot_pca_scatter_combined_from_report,
        plot_gene_mean_correlation,
        plot_top_diff_heatmap,
        plot_volcano_from_diff_rows,   # ✅✅ [추가] volcano
        to_base64_png,
    )
except Exception as e:
    PLOTS_AVAILABLE = False
    PLOTS_IMPORT_ERROR = str(e)

app = FastAPI(title="Public Omics Finder Copilot API", version="1.0.0")
templates = Jinja2Templates(directory="app/templates")


# ======================================================
# viz 전용 sanitize (비교/해석 결과 영향 X)
# ======================================================
def _sanitize_expression_for_viz(df: pd.DataFrame) -> pd.DataFrame:
    if df is None or df.empty:
        return df

    out = df.copy()

    meta_name_blacklist = {
        "gene_id", "geneid", "entrez", "entrez_id", "entrezgene",
        "hgnc", "hgnc_id", "hgnc_symbol",
        "symbol", "gene_symbol", "genesymbol",
        "description", "desc", "name",
        "id", "id_ref", "probe", "probe_id",
    }

    drop_cols = []
    for c in out.columns:
        cl = str(c).strip().lower()
        if cl in meta_name_blacklist:
            drop_cols.append(c)
            continue
        if "gene" in cl and "id" in cl:
            drop_cols.append(c)
            continue
        if "hgnc" in cl:
            drop_cols.append(c)
            continue

    if drop_cols:
        out = out.drop(columns=list(set(drop_cols)), errors="ignore")

    numeric = out.apply(pd.to_numeric, errors="coerce")
    valid_ratio = numeric.notna().mean(axis=0)
    keep_cols = valid_ratio[valid_ratio >= 0.05].index.tolist()
    numeric = numeric[keep_cols]
    numeric = numeric.dropna(axis=0, how="all")
    return numeric


# ======================================================
# Request Schemas
# ======================================================
class ReportRequest(BaseModel):
    prompt: str


class DiagnoseRequest(BaseModel):
    csv_text: str


class DatasetFinderRequest(BaseModel):
    target_description: str
    context: Optional[dict] = None


class MechanismAnalysisRequest(BaseModel):
    # ✅ Swagger에서 "string" 기본값으로 테스트하는 실수 방지용 예시
    genes: List[str] = Field(
        default_factory=list,
        examples=[["STAT1", "IRF7", "CXCL10", "ISG15", "OAS1", "MX1"]],
        description="유전자 심볼 리스트"
    )
    comparison_stats: Optional[dict] = Field(
        default=None,
        examples=[{"compatibility": "yes", "n_overlap": 18947}],
        description="선택: 비교 요약 통계"
    )


class InterpretPlusResponse(BaseModel):
    status: str
    interpretation: InterpretationResult
    compare_on_standardized: dict
    standardization: dict
    common_genes: dict
    value_based: dict
    debug: Optional[dict] = None


class InterpretPlusPlotsResponse(InterpretPlusResponse):
    plots: Dict[str, str]
    plots_meta: Dict[str, Any]
    moa_analysis: Optional[Dict[str, Any]] = None  # ✅ MoA 분석 결과
    viz_data: Optional[Dict[str, Any]] = None      # ✅✅ [추가] 시각화 원본 데이터(좌표/표/유전자 리스트 등)


def infer_value_type_hint(*, applied_force_log2: bool, diag_scale: str) -> str:
    if applied_force_log2:
        return "log2_expression"
    if str(diag_scale).lower() == "log2":
        return "log2_expression"
    return "unknown"


async def load_any_omics_df(
    file: UploadFile,
    platform_file: Optional[UploadFile] = None,
    *,
    platform_bytes: Optional[bytes] = None,
    platform_filename: Optional[str] = None,
) -> tuple[pd.DataFrame, dict]:
    content = await file.read()
    text = content.decode("utf-8", errors="ignore")

    is_geo = (file.filename or "").lower().endswith(".txt") and is_geo_series_matrix_text(text)

    meta = {
        "filename": file.filename,
        "is_geo_series_matrix": bool(is_geo),
        "used_platform_mapping": False,
    }

    if is_geo:
        geo_table = load_geo_series_matrix(file.filename, content)

        p_content: Optional[bytes] = platform_bytes
        p_name: Optional[str] = platform_filename

        if p_content is None and platform_file is not None:
            p_content = await platform_file.read()
            p_name = platform_file.filename

        if p_content:
            platform_df = load_platform_annotation(p_name or "platform.txt", p_content)
            probe_to_symbol = build_probe_to_symbol_map(platform_df)
            df = geo_probe_table_to_symbol(geo_table, probe_to_symbol, probe_col_name="ID_REF")
            meta["used_platform_mapping"] = True
        else:
            df = geo_table
    else:
        df = load_df_generic(file.filename, content)

    return df, meta


def decide_auto_force_log2(*, force_log2: bool, diag_scale_a: str, diag_scale_b: str) -> bool:
    if bool(force_log2):
        return True
    sa = str(diag_scale_a)
    sb = str(diag_scale_b)
    if sa != "unknown" and sb != "unknown" and sa != sb:
        return True
    return False


# ======================================================
# Health / view
# ======================================================
@app.get("/health")
def health():
    ollama_status = check_ollama_connection()
    return {
        "status": "ok",
        "ollama_connected": ollama_status,
        "plots_available": PLOTS_AVAILABLE,
        "plots_import_error": PLOTS_IMPORT_ERROR,
    }


@app.get("/plots-view", response_class=HTMLResponse)
def plots_view(request: Request):
    return templates.TemplateResponse(
        "plots.html",
        {
            "request": request,
            "plots_available": PLOTS_AVAILABLE,
            "plots_import_error": PLOTS_IMPORT_ERROR,
        },
    )


@app.post("/report")
def report(req: ReportRequest):
    try:
        response = call_llm(req.prompt, temperature=0.7)
        return {"response": response}
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"LLM 호출 실패: {str(e)}")


@app.post("/diagnose")
def diagnose(req: DiagnoseRequest):
    df = pd.read_csv(StringIO(req.csv_text))
    result = diagnose_dataframe(df)
    return result.model_dump()


@app.post("/diagnose-file")
async def diagnose_file(file: UploadFile = File(...)):
    try:
        content = await file.read()
        text = content.decode("utf-8", errors="ignore")
        if (file.filename or "").lower().endswith(".txt") and is_geo_series_matrix_text(text):
            df = load_geo_series_matrix(file.filename, content)
        else:
            df = load_df_generic(file.filename, content)

        result = diagnose_dataframe(df)
        return result.model_dump()
    except Exception as e:
        raise HTTPException(status_code=400, detail=f"파일 파싱 실패: {str(e)}")


@app.post("/standardize")
async def standardize(
    file: UploadFile = File(...),
    target_gene_id: str = "symbol",
    species: str = "human",
    force_log2: bool = False,
    log2_eps: float = 1.0,
):
    try:
        content = await file.read()
        text = content.decode("utf-8", errors="ignore")
        if (file.filename or "").lower().endswith(".txt") and is_geo_series_matrix_text(text):
            df = load_geo_series_matrix(file.filename, content)
        else:
            df = load_df_generic(file.filename, content)

        df_standardized, metadata = standardize_dataframe(
            df,
            target_gene_id=target_gene_id,
            species=species,
            force_log2=force_log2,
            log2_eps=log2_eps,
        )

        return {
            "standardized_csv": df_standardized.to_csv(),
            "metadata": metadata,
            "shape": {"rows": df_standardized.shape[0], "cols": df_standardized.shape[1]},
        }
    except Exception as e:
        raise HTTPException(status_code=400, detail=f"표준화 실패: {str(e)}")


@app.post("/compare")
async def compare(file_a: UploadFile = File(...), file_b: UploadFile = File(...)):
    try:
        content_a = await file_a.read()
        content_b = await file_b.read()
        df_a = load_df_generic(file_a.filename, content_a)
        df_b = load_df_generic(file_b.filename, content_b)
        result = compare_dataframes(df_a, df_b)
        return result.model_dump()
    except Exception as e:
        raise HTTPException(status_code=400, detail=f"비교 실패: {str(e)}")


# ======================================================
# ✅✅ Interpret Plus + Plots (핵심)
# ======================================================
@app.post("/interpret-plus-plots", response_model=InterpretPlusPlotsResponse)
async def interpret_plus_plots(
    file_a: UploadFile = File(...),
    file_b: UploadFile = File(...),
    platform_file: Optional[UploadFile] = File(None),
    target_gene_id: str = "symbol",
    species: str = "human",
    force_log2: bool = False,
    log2_eps: float = 1.0,
    min_common_genes: int = 200,
    top_var_n: int = 500,
    heatmap_top_k: int = 30,
    pca_mode: str = "separate",   # ✅ separate/combined
    remove_mt: bool = True,
    remove_ribo: bool = True,
    remove_housekeeping: bool = True,
):
    try:
        platform_bytes = None
        platform_name = None
        if platform_file is not None:
            platform_bytes = await platform_file.read()
            platform_name = platform_file.filename

        df_a_raw, meta_a_load = await load_any_omics_df(
            file_a, platform_file=None, platform_bytes=platform_bytes, platform_filename=platform_name
        )
        df_b_raw, meta_b_load = await load_any_omics_df(
            file_b, platform_file=None, platform_bytes=platform_bytes, platform_filename=platform_name
        )

        diag_a_raw = diagnose_dataframe(df_a_raw)
        diag_b_raw = diagnose_dataframe(df_b_raw)

        auto_force_log2 = decide_auto_force_log2(
            force_log2=force_log2,
            diag_scale_a=diag_a_raw.normalized.scale,
            diag_scale_b=diag_b_raw.normalized.scale,
        )

        df_a_std, metadata_a = standardize_dataframe(
            df_a_raw,
            diagnosis=diag_a_raw,
            target_gene_id=target_gene_id,
            species=species,
            force_log2=auto_force_log2,
            log2_eps=log2_eps,
        )
        df_b_std, metadata_b = standardize_dataframe(
            df_b_raw,
            diagnosis=diag_b_raw,
            target_gene_id=target_gene_id,
            species=species,
            force_log2=auto_force_log2,
            log2_eps=log2_eps,
        )

        if df_a_std.empty:
            raise ValueError(f"표준화 후 file_a가 비어있습니다. meta={metadata_a}")
        if df_b_std.empty:
            raise ValueError(f"표준화 후 file_b가 비어있습니다. meta={metadata_b}")

        vt_a = infer_value_type_hint(applied_force_log2=auto_force_log2, diag_scale=diag_a_raw.normalized.scale)
        vt_b = infer_value_type_hint(applied_force_log2=auto_force_log2, diag_scale=diag_b_raw.normalized.scale)

        # ✅ compare/interpret용
        df_a_for_compare = df_a_std.reset_index().rename(columns={"index": "Gene_Symbol"})
        df_b_for_compare = df_b_std.reset_index().rename(columns={"index": "Gene_Symbol"})
        comparison = compare_dataframes(df_a_for_compare, df_b_for_compare)

        compare_dump = comparison.model_dump()
        compare_dump.setdefault("normalized", {})
        compare_dump["normalized"]["value_type_a"] = vt_a
        compare_dump["normalized"]["value_type_b"] = vt_b

        # ✅ viz 전용
        df_a_std_viz = _sanitize_expression_for_viz(df_a_std)
        df_b_std_viz = _sanitize_expression_for_viz(df_b_std)

        a_aligned, b_aligned, common_genes = align_on_common_genes(
            df_a_std_viz, df_b_std_viz, min_common=min_common_genes
        )

        corr = correlation_report(a_aligned, b_aligned, top_var_n=top_var_n)

        pca_mode_norm = str(pca_mode or "separate").strip().lower()
        if pca_mode_norm not in {"separate", "combined"}:
            pca_mode_norm = "separate"

        # ======================================================
        # ✅✅ 핵심: DEG(diff_genes)를 "먼저" 계산해서
        #        (1) MoA 분석에 쓰고
        #        (2) interpretation 프롬프트 힌트로도 쓰도록 raw_evidence에 주입
        # ======================================================
        diff_genes = differential_genes_with_direction(
            a_aligned,
            b_aligned,
            top_k=100,
            remove_mt=remove_mt,
            remove_ribo=remove_ribo,
            remove_housekeeping=remove_housekeeping,
        )

        # ✅ raw_evidence에 DEG 힌트 주입
        try:
            existing_raw = getattr(comparison, "raw_evidence", None)
            if not isinstance(existing_raw, dict):
                existing_raw = {}
            new_raw = dict(existing_raw)
            new_raw["differential_genes"] = diff_genes

            # pydantic v2: model_copy
            if hasattr(comparison, "model_copy"):
                comparison_for_llm = comparison.model_copy(update={"raw_evidence": new_raw})
            else:
                comparison.raw_evidence = new_raw  # type: ignore
                comparison_for_llm = comparison
        except Exception:
            comparison_for_llm = comparison

        # ✅ PCA/value-based
        value_based: Dict[str, Any]
        pca_a = None
        pca_b = None
        pca_combined = None

        if pca_mode_norm == "combined":
            pca_combined = pca_report_combined(a_aligned, b_aligned)
            value_based = {
                "a_value_summary": summarize_values(a_aligned),
                "b_value_summary": summarize_values(b_aligned),
                "correlations": corr,
                "pca_mode": "combined",
                "pca_combined": pca_combined,
            }
        else:
            pca_a = pca_report(a_aligned)
            pca_b = pca_report(b_aligned)
            value_based = {
                "a_value_summary": summarize_values(a_aligned),
                "b_value_summary": summarize_values(b_aligned),
                "correlations": corr,
                "pca_mode": "separate",
                "pca_a": pca_a,
                "pca_b": pca_b,
            }

        # ✅ interpret (comparison_for_llm 사용!)
        diag_a_std = diagnose_dataframe(df_a_for_compare)
        diag_b_std = diagnose_dataframe(df_b_for_compare)
        interpretation = interpret_comparison(comparison_for_llm, diag_a_std, diag_b_std)

        standardization = {
            "file_a": {
                **metadata_a,
                "std_shape": {"rows": int(df_a_std.shape[0]), "cols": int(df_a_std.shape[1])},
                "value_type_hint": vt_a,
            },
            "file_b": {
                **metadata_b,
                "std_shape": {"rows": int(df_b_std.shape[0]), "cols": int(df_b_std.shape[1])},
                "value_type_hint": vt_b,
            },
            "target_gene_id": target_gene_id,
            "diagnosis_scale": {"a": diag_a_raw.normalized.scale, "b": diag_b_raw.normalized.scale},
            "scale_harmonization": {"applied_force_log2": bool(auto_force_log2), "eps": float(log2_eps)},
        }

        common_genes_meta = {
            "n_common": int(len(common_genes)),
            "sample_common_genes": common_genes[:30],
            "min_common_threshold": int(min_common_genes),
        }

        # ✅ plots
        if PLOTS_AVAILABLE:
            if pca_mode_norm == "combined":
                pca_png, pca_meta = plot_pca_scatter_combined_from_report(
                    pca_combined, title="PCA (A+B combined)"
                )
            else:
                pca_png, pca_meta = plot_pca_scatter_from_report(
                    pca_a, pca_b, title="PCA (A vs B)"
                )

            mean_corr_png, mean_corr_meta = plot_gene_mean_correlation(
                a_aligned, b_aligned, title="Gene mean correlation (A vs B)"
            )

            a_for_heat = filter_housekeeping_mt_ribo(
                a_aligned,
                remove_mt=remove_mt,
                remove_ribo=remove_ribo,
                remove_housekeeping=remove_housekeeping,
            )
            b_for_heat = b_aligned.loc[a_for_heat.index] if not a_for_heat.empty else b_aligned

            heatmap_png, heatmap_meta = plot_top_diff_heatmap(
                a_for_heat, b_for_heat, top_k=heatmap_top_k,
                title="Top differential genes (filtered)"
            )

            # ======================================================
            # ✅✅ [추가] Volcano PNG 생성 (diff_genes 기반)
            # - HTML에서 data.plots.volcano_png_b64를 표시
            # ======================================================
            volcano_png = None
            volcano_meta = None
            try:
                volcano_rows = []
                for r in diff_genes.get("up_in_a", []) or []:
                    rr = dict(r)
                    rr["direction"] = "up_in_a"
                    volcano_rows.append(rr)
                for r in diff_genes.get("down_in_a", []) or []:
                    rr = dict(r)
                    rr["direction"] = "down_in_a"
                    volcano_rows.append(rr)

                volcano_png, volcano_meta = plot_volcano_from_diff_rows(
                    volcano_rows,
                    title="Volcano (log2FC vs -log10(q))",
                    use_q=True,
                    sig_thr=0.05,
                    fc_thr=1.0,
                    max_labels=12,
                )
            except Exception as e:
                volcano_png = None
                volcano_meta = {"error": f"volcano failed: {str(e)}"}

            plots = {
                "pca_scatter_png_b64": to_base64_png(pca_png),
                "gene_mean_correlation_png_b64": to_base64_png(mean_corr_png),
                "top_diff_heatmap_png_b64": to_base64_png(heatmap_png),
            }
            plots_meta = {
                "pca": pca_meta,
                "gene_mean_correlation": mean_corr_meta,
                "top_diff_heatmap": heatmap_meta,
            }

            # ✅✅ [추가] volcano 키 추가
            if volcano_png is not None:
                plots["volcano_png_b64"] = to_base64_png(volcano_png)
            plots_meta["volcano"] = volcano_meta

        else:
            plots = {}
            plots_meta = {
                "warning": "plots module not available (install matplotlib).",
                "import_error": PLOTS_IMPORT_ERROR,
            }

        # ✅✅ MoA 분석 (diff_genes 재사용)
        moa_analysis_result = None
        try:
            up_genes = [g["gene"] for g in diff_genes.get("up_in_a", [])]
            down_genes = [g["gene"] for g in diff_genes.get("down_in_a", [])]
            all_diff_genes = up_genes + down_genes

            fold_changes = {}
            for g in diff_genes.get("up_in_a", []):
                fold_changes[g["gene"]] = g["log2_fold_change"]
            for g in diff_genes.get("down_in_a", []):
                fold_changes[g["gene"]] = g["log2_fold_change"]

            pathway_enrich = None
            if len(all_diff_genes) > 0:
                try:
                    pathway_enrich = pathway_enrichment(all_diff_genes[:200], top_n=20)
                except Exception as e:
                    pathway_enrich = {
                        "status": "error",
                        "results": {},
                        "n_genes_input": len(all_diff_genes),
                        "error": str(e),
                    }

            gene_set_scores = score_gene_sets(all_diff_genes, fold_changes)

            moa_hypothesis = generate_moa_hypothesis(
                up_genes,
                down_genes,
                pathway_enrich,
                gene_set_scores,
            )

            moa_analysis_result = {
                "differential_genes": diff_genes,
                "pathway_enrichment": pathway_enrich or {},
                "gene_set_scores": gene_set_scores,
                "moa_hypothesis": moa_hypothesis,
            }
        except Exception as e:
            moa_analysis_result = {"error": f"MoA 분석 중 오류: {str(e)}"}

        # ======================================================
        # ✅✅ [추가] 시각화 “원본 데이터” 반환(viz_data)
        # ======================================================
        viz_data: Dict[str, Any] = {}
        try:
            # 1) PCA points
            if pca_mode_norm == "combined":
                viz_data["pca"] = {
                    "mode": "combined",
                    "points": (pca_combined or {}).get("points", []),
                    "explained_variance_ratio": (pca_combined or {}).get("explained_variance_ratio", []),
                }
            else:
                viz_data["pca"] = {
                    "mode": "separate",
                    "a": {
                        "points": (pca_a or {}).get("points", []),
                        "explained_variance_ratio": (pca_a or {}).get("explained_variance_ratio", []),
                    },
                    "b": {
                        "points": (pca_b or {}).get("points", []),
                        "explained_variance_ratio": (pca_b or {}).get("explained_variance_ratio", []),
                    },
                }

            # 2) top diff table
            stats_table = differential_gene_stats(
                a_aligned,
                b_aligned,
                remove_mt=remove_mt,
                remove_ribo=remove_ribo,
                remove_housekeeping=remove_housekeeping,
            )

            if stats_table is not None and not stats_table.empty:
                top_tbl = stats_table.head(int(heatmap_top_k)).reset_index().to_dict(orient="records")
                viz_data["top_diff_table"] = {
                    "top_k": int(heatmap_top_k),
                    "rows": top_tbl,
                }
                viz_data["top_diff_genes"] = [r.get("gene") for r in top_tbl if r.get("gene")]
                viz_data["has_p_values"] = bool(stats_table["p_value"].notna().any())
            else:
                viz_data["top_diff_table"] = {"top_k": int(heatmap_top_k), "rows": []}
                viz_data["top_diff_genes"] = []
                viz_data["has_p_values"] = False

            # 3) correlation
            viz_data["correlation"] = corr

        except Exception as e:
            viz_data = {"error": f"viz_data build failed: {str(e)}"}

        debug = {
            "load_info": {"a": meta_a_load, "b": meta_b_load},
            "auto_force_log2": bool(auto_force_log2),
            "value_type_hint": {"a": vt_a, "b": vt_b},
            "top_var_n": int(top_var_n),
            "heatmap_top_k": int(heatmap_top_k),
            "pca_mode": pca_mode_norm,
            "plots_available": PLOTS_AVAILABLE,
            "plots_import_error": PLOTS_IMPORT_ERROR,
            "heatmap_filter": {
                "remove_mt": bool(remove_mt),
                "remove_ribo": bool(remove_ribo),
                "remove_housekeeping": bool(remove_housekeeping),
            },
            "viz_shapes": {
                "a_std_shape": [int(df_a_std.shape[0]), int(df_a_std.shape[1])],
                "b_std_shape": [int(df_b_std.shape[0]), int(df_b_std.shape[1])],
                "a_viz_shape": [int(df_a_std_viz.shape[0]), int(df_a_std_viz.shape[1])],
                "b_viz_shape": [int(df_b_std_viz.shape[0]), int(df_b_std_viz.shape[1])],
            },
        }

        return InterpretPlusPlotsResponse(
            status="ok",
            interpretation=interpretation,
            compare_on_standardized=compare_dump,
            standardization=standardization,
            common_genes=common_genes_meta,
            value_based=value_based,
            plots=plots,
            plots_meta=plots_meta,
            moa_analysis=moa_analysis_result,
            viz_data=viz_data,
            debug=debug,
        )

    except Exception as e:
        raise HTTPException(status_code=400, detail=f"interpret-plus-plots 실패: {str(e)}")


@app.post("/find-datasets", response_model=DatasetSearchResult)
def find_datasets_endpoint(req: DatasetFinderRequest):
    try:
        result = find_datasets(req.target_description, req.context)
        return result
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"데이터셋 탐색 실패: {str(e)}")


@app.post("/analyze-mechanism", response_model=MechanismAnalysis)
def analyze_mechanism_endpoint(req: MechanismAnalysisRequest):
    try:
        result = analyze_mechanism(req.genes, req.comparison_stats)
        return result
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"작용기전 분석 실패: {str(e)}")
