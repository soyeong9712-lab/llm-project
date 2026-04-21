"""
MoA (Mechanism of Action) 분석 모듈
- Pathway enrichment
- Gene set scoring
- MoA 후보 가설 생성
"""

from __future__ import annotations

from typing import Dict, Any, List, Optional
import requests
import time

import numpy as np


ENRICHR_URL = "https://maayanlab.cloud/Enrichr"


def _enrichr_add_list(gene_list: List[str], description: str = "differential_genes") -> Optional[str]:
    if not gene_list:
        return None
    genes_str = "\n".join(gene_list[:500])
    try:
        response = requests.post(
            f"{ENRICHR_URL}/addList",
            files={"list": (None, genes_str), "description": (None, description)},
            timeout=30,
        )
        if response.status_code == 200:
            return response.json().get("userListId")
    except Exception:
        pass
    return None


def _enrichr_get_results(list_id: str, gene_set_library: str = "KEGG_2021_Human") -> Optional[Dict[str, Any]]:
    if not list_id:
        return None
    try:
        time.sleep(1)
        response = requests.get(
            f"{ENRICHR_URL}/enrich",
            params={"userListId": list_id, "backgroundType": gene_set_library},
            timeout=30,
        )
        if response.status_code == 200:
            return response.json()
    except Exception:
        pass
    return None


def pathway_enrichment(
    genes: List[str],
    *,
    gene_set_libraries: Optional[List[str]] = None,
    top_n: int = 20,
) -> Dict[str, Any]:
    if not genes:
        return {"status": "error", "results": {}, "n_genes_input": 0, "error": "Empty gene list"}

    if gene_set_libraries is None:
        gene_set_libraries = ["KEGG_2021_Human", "Reactome_2022", "MSigDB_Hallmark_2020"]

    list_id = _enrichr_add_list(genes)
    if not list_id:
        return {"status": "error", "results": {}, "n_genes_input": len(genes), "error": "Failed to add gene list to Enrichr"}

    results = {}
    errors = []

    for library in gene_set_libraries:
        try:
            enrich_data = _enrichr_get_results(list_id, library)
            if enrich_data and library in enrich_data:
                pathways = enrich_data[library]
                enriched = []

                for rank, item in enumerate(pathways[:top_n], 1):
                    # Enrichr format: [rank, term, pvalue, zscore, combined_score, genes, adj_pvalue, ...]
                    term = str(item[1]) if len(item) > 1 else ""
                    pval = float(item[2]) if len(item) > 2 and item[2] is not None else 1.0
                    adj = float(item[6]) if len(item) > 6 and item[6] is not None else None
                    gene_str = item[5] if len(item) > 5 else ""
                    genes_hit = gene_str.split(";") if isinstance(gene_str, str) and gene_str else []
                    combined = float(item[4]) if len(item) > 4 and item[4] is not None else None

                    enriched.append(
                        {
                            "pathway": term,
                            "p_value": pval,
                            "adjusted_p_value": adj,
                            "combined_score": combined,
                            "genes": genes_hit,
                            "rank": int(rank),
                        }
                    )

                # adjusted_p_value 우선 정렬(없으면 p-value)
                def _key(x):
                    ap = x.get("adjusted_p_value")
                    return ap if ap is not None else x.get("p_value", 1.0)

                results[library] = sorted(enriched, key=_key)[:top_n]
            else:
                errors.append(f"No results for {library}")
        except Exception as e:
            errors.append(f"Error processing {library}: {str(e)}")

    return {
        "status": "success" if results else "error",
        "results": results,
        "n_genes_input": len(genes),
        "error": "; ".join(errors) if errors else None,
    }


def score_gene_sets(
    genes: List[str],
    fold_changes: Optional[Dict[str, float]] = None,
) -> Dict[str, Any]:
    if not genes:
        return {}

    # fold_changes 키가 대문자/소문자 섞일 수 있어 보정
    fc = None
    if fold_changes:
        fc = {str(k).upper(): float(v) for k, v in fold_changes.items() if v is not None}

    def _mean_fc(glist: List[str]) -> Optional[float]:
        if not fc:
            return None
        vals = [fc.get(g.upper()) for g in glist if fc.get(g.upper()) is not None]
        return float(np.mean(vals)) if vals else None

    mt_genes = [g for g in genes if g.upper().startswith("MT-")]
    ribo_genes = [g for g in genes if g.upper().startswith(("RPL", "RPS"))]

    stress_markers = {
        "HSP90AB1","HSP90AA1","HSPA1A","HSPA1B","HSPA5","DNAJB1","DNAJA1","HSPB1","HSPD1"
    }
    stress_genes = [g for g in genes if g.upper() in stress_markers]

    inflammation_markers = {
        "IL1B","IL6","TNF","NFKB1","NFKBIA","S100A6","S100A8","S100A9","ANXA1","ANXA2"
    }
    inflammation_genes = [g for g in genes if g.upper() in inflammation_markers]

    glycolysis_markers = {"PKM","ALDOA","ENO1","GAPDH","PGK1","LDHA","HK2","PFKP","TPI1"}
    glycolysis_genes = [g for g in genes if g.upper() in glycolysis_markers]

    def _pack(glist: List[str]) -> Dict[str, Any]:
        return {
            "genes": glist,
            "n_genes": int(len(glist)),
            "mean_fold_change": _mean_fc(glist),
        }

    return {
        "mitochondrial_genes": _pack(mt_genes),
        "ribosomal_genes": _pack(ribo_genes),
        "stress_response_genes": _pack(stress_genes),
        "inflammation_genes": _pack(inflammation_genes),
        "glycolysis_genes": _pack(glycolysis_genes),
    }


def generate_moa_hypothesis(
    up_genes: List[str],
    down_genes: List[str],
    pathway_enrichment_results: Optional[Dict[str, Any]] = None,
    gene_set_scores: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """
    ✅ confidence를 '근거 기반'으로 계산:
    - 유의한 pathway 수 (q<0.05 우선, 없으면 p<0.01)
    - 유의 pathway에 hit된 gene 수
    - gene set score에서 의미 있는 set 개수
    """
    key_pathways: List[str] = []
    evidence: Dict[str, Any] = {}

    sig_pathway_count = 0
    sig_hit_genes = set()

    if pathway_enrichment_results and pathway_enrichment_results.get("results"):
        for library, pathways in pathway_enrichment_results["results"].items():
            for pw in pathways[:10]:
                q = pw.get("adjusted_p_value", None)
                p = pw.get("p_value", 1.0)

                is_sig = False
                if q is not None and q < 0.05:
                    is_sig = True
                elif q is None and p < 0.01:
                    is_sig = True

                if is_sig:
                    sig_pathway_count += 1
                    key_pathways.append(pw["pathway"])
                    hits = pw.get("genes", []) or []
                    for g in hits:
                        sig_hit_genes.add(str(g))

                    evidence.setdefault(library, []).append(
                        {
                            "pathway": pw["pathway"],
                            "p_value": p,
                            "adjusted_p_value": q,
                            "n_hits": len(hits),
                        }
                    )

    key_gene_sets: List[str] = []
    if gene_set_scores:
        for set_name, stats in gene_set_scores.items():
            if stats.get("n_genes", 0) > 0:
                key_gene_sets.append(set_name)
                evidence[set_name] = stats

    # hypothesis 문장(너무 과장되지 않게)
    hypothesis_parts = []
    if "mitochondrial_genes" in key_gene_sets:
        hypothesis_parts.append("미토콘드리아/에너지 대사 변화 가능성")
    if "glycolysis_genes" in key_gene_sets:
        hypothesis_parts.append("해당과정(에너지 대사) 조절 가능성")
    if "stress_response_genes" in key_gene_sets:
        hypothesis_parts.append("세포 스트레스 반응 변화 가능성")
    if "inflammation_genes" in key_gene_sets:
        hypothesis_parts.append("염증/면역 반응 관련 변화 가능성")
    if "ribosomal_genes" in key_gene_sets:
        hypothesis_parts.append("단백질 합성/번역 관련 변화 가능성")

    if not hypothesis_parts:
        hypothesis_parts.append("발현 패턴 차이가 관찰되나, 기전은 추가 검증 필요")

    # ✅ confidence 계산(보수적으로)
    # - pathway 유의 2개 이상 + hit gene도 의미(>=10)면 high
    # - pathway 유의 1개 이상 또는 gene set 다수면 medium
    # - 그 외 low
    if sig_pathway_count >= 2 and len(sig_hit_genes) >= 10:
        confidence = "high"
    elif sig_pathway_count >= 1 or len(key_gene_sets) >= 2:
        confidence = "medium"
    else:
        confidence = "low"

    return {
        "hypothesis": " / ".join(hypothesis_parts),
        "key_pathways": key_pathways[:10],
        "key_gene_sets": key_gene_sets,
        "confidence": confidence,
        "supporting_evidence": evidence,
        "n_up_genes": int(len(up_genes)),
        "n_down_genes": int(len(down_genes)),
        "n_sig_pathways": int(sig_pathway_count),
        "n_sig_hit_genes": int(len(sig_hit_genes)),
    }
