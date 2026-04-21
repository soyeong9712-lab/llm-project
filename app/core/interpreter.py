"""
LLM 기반 해석 및 작용기전 분석 모듈
- 비교 결과를 바탕으로 작용기전, 유전자 연관성 분석

✅ 안정화 포인트
1) 한국어 only / JSON only 시스템프롬프트 강화
2) LLM 응답이 비거나(JSON 파싱 실패 포함) 외국어로 튀면 1회 추가 재시도
3) scale_ok 판정 로직을 프로젝트 필드 차이에 강건하게 개선
4) raw_evidence에서 DEG(up/down) 힌트를 최대한 찾아 프롬프트에 넣어 논리 강화
5) limitations에서 SCALE_MISMATCH 자동 치환 + 중복 제거
6) (중요) mechanism_insights의 gene 필드가 "A, B, C"처럼 묶여오면 자동 분해하여 인사이트를 개별 gene로 확장
"""

from __future__ import annotations

import json
import re
import time
from typing import List, Dict, Any, Optional, Tuple

from app.utils.llm_client import call_llm
from app.schemas.interpretation import InterpretationResult, MechanismAnalysis, MechanismInsight
from app.schemas.comparison import CompareResult
from app.schemas.diagnosis import DiagnosisResult


# ======================================================
# ✅ System Prompts (강력 버전)
# ======================================================
INTERPRETATION_SYSTEM_PROMPT = """당신은 생명과학 데이터 분석 전문가입니다.
두 데이터셋의 비교 결과를 분석하여 다음을 제공해야 합니다:

1. 데이터 신빙성 평가(근거 포함)
2. 작용기전(MoA) 관련 인사이트(반드시 '가설/가능성/추정'으로만 표현)
3. 연관된 유전자 패턴 분석(상위 유전자 일부 언급)
4. 주의사항 및 한계점(배치효과/플랫폼/표본수 등)
5. 향후 분석 제안(DEG 통계, GSEA, 배치보정, 재현성 검증 등)

⚠️ 최우선 규칙(절대 위반 금지):
- 반드시 JSON만 출력하세요. (설명 문장/머리말/코드블록 금지)
- 반드시 한국어만 사용하세요. (일본어/중국어/영어 금지)
- MoA는 확정이 아니라 '가설'로만 작성하세요.

출력 JSON 형식(키 이름 변경 금지):
{
  "summary": "전체 요약",
  "credibility_assessment": "신빙성 평가",
  "mechanism_insights": [
    {"gene": "GENE1", "description": "설명(한국어)", "confidence": "high"}
  ],
  "related_genes": ["GENE1", "GENE2"],
  "limitations": ["한계점1"],
  "recommendations": ["제안1"]
}
"""

MECHANISM_ANALYSIS_SYSTEM_PROMPT = """당신은 약물 작용기전(MoA) 분석 전문가입니다.
유전자 발현 패턴을 분석하여 작용기전을 추론해야 합니다.

⚠️ 최우선 규칙:
- 반드시 JSON만 출력하세요. (설명 문장/코드블록 금지)
- 반드시 한국어만 사용하세요. (일본어/중국어/영어 금지)
- '확정' 대신 '가능성/가설/추정'으로만 표현하세요.

출력 JSON 형식(키 이름 변경 금지):
{
  "mechanism_hypothesis": "작용기전 가설(가능성)",
  "supporting_genes": ["GENE1", "GENE2"],
  "pathway_suggestions": ["경로1", "경로2"],
  "literature_hints": ["검색 키워드"]
}
"""


# ======================================================
# helper: truncate
# ======================================================
def _truncate_text(text: str, max_chars: int) -> str:
    if not text:
        return ""
    t = text.strip()
    if len(t) <= max_chars:
        return t
    return t[: max_chars - 20] + "\n...[TRUNCATED]..."


# ======================================================
# helper: json extract
# ======================================================
def _extract_json(text: str) -> Optional[dict]:
    if not text:
        return None
    t = text.strip()

    if "```json" in t:
        try:
            block = t.split("```json", 1)[1].split("```", 1)[0].strip()
            return json.loads(block)
        except Exception:
            pass

    if "```" in t:
        try:
            block = t.split("```", 1)[1].split("```", 1)[0].strip()
            return json.loads(block)
        except Exception:
            pass

    m = re.search(r"\{.*\}", t, flags=re.DOTALL)
    if m:
        candidate = m.group(0).strip()
        try:
            return json.loads(candidate)
        except Exception:
            pass

    return None


# ======================================================
# helper: retry + 빈응답/외국어 튐 방지
# ======================================================
_RE_KO = re.compile(r"[가-힣]")
_RE_CJK = re.compile(r"[\u3040-\u30ff\u3400-\u4dbf\u4e00-\u9fff]")
_RE_EN = re.compile(r"[A-Za-z]")


def _looks_non_korean(text: str) -> bool:
    """
    ✅ 목적: 중국어/일본어로 튀는 케이스를 재시도 트리거로 잡기.
    - 한글이 아예 없고 CJK가 있으면 non-korean으로 판단.
    - 한글이 있어도 CJK가 "강하게" 섞이면(간헐적) 통과시키는 편(과도한 재시도 방지)
    """
    if not text:
        return True
    has_ko = bool(_RE_KO.search(text))
    has_cjk = bool(_RE_CJK.search(text))
    if (not has_ko) and has_cjk:
        return True
    return False


def _call_llm_with_retry(
    prompt: str,
    system_prompt: str,
    *,
    temperature: float,
    max_tokens: int,
    timeout: int,
    retries: int = 1,
    backoff_sec: float = 1.0,
) -> str:
    last_err: Optional[Exception] = None

    for attempt in range(retries + 1):
        try:
            out = call_llm(
                prompt,
                system_prompt=system_prompt,
                temperature=temperature,
                max_tokens=max_tokens,
                timeout=timeout,
            )

            if not out or not out.strip():
                raise RuntimeError("LLM returned empty response")

            if _looks_non_korean(out):
                raise RuntimeError("LLM returned non-korean response")

            return out

        except Exception as e:
            last_err = e
            if attempt < retries:
                time.sleep(backoff_sec * (attempt + 1))
                continue
            raise last_err


# ======================================================
# helper: normalize confidence
# ======================================================
def _normalize_confidence(x: Any) -> str:
    s = str(x or "").strip().lower()
    if s in ("high", "높음", "상", "상급"):
        return "high"
    if s in ("low", "낮음", "하", "하급"):
        return "low"
    return "medium"


# ======================================================
# helper: ensure list
# ======================================================
def _ensure_list(x: Any) -> List[Any]:
    if x is None:
        return []
    if isinstance(x, list):
        return x
    if isinstance(x, str):
        s = x.strip()
        if not s:
            return []
        parts = re.split(r"[\n,]+", s)
        return [p.strip() for p in parts if p.strip()]
    return [x]


# ======================================================
# ✅ helper: mechanism_insights gene 필드 분해
# - "ND4, COX2, ND2, ND5" 같은 케이스를 ["ND4","COX2","ND2","ND5"]로 확장
# ======================================================
def _split_genes_field(gene_field: Any) -> List[str]:
    if gene_field is None:
        return []
    if isinstance(gene_field, list):
        out: List[str] = []
        for x in gene_field:
            out.extend(_split_genes_field(x))
        return [g for g in (s.strip() for s in out) if g]

    s = str(gene_field).strip()
    if not s:
        return []

    # gene에 설명이 섞여들어오는 경우 방어(너무 긴 토큰 제거)
    # 예: "ND4 (mitochondrial)" -> "ND4"
    s = re.sub(r"\(.*?\)", "", s).strip()

    # 구분자: 콤마/세미콜론/슬래시/파이프/개행/탭
    parts = re.split(r"[,;/|\n\t]+", s)
    genes = []
    for p in parts:
        g = p.strip()
        if not g:
            continue
        # 간단 필터: gene symbol로 보기 어려운 길이/문장 제거
        if len(g) > 30:
            continue
        genes.append(g)
    return genes


# ======================================================
# helper: scale aligned
# ======================================================
def _scale_aligned(
    comp_norm: Any,
    internal_diag: DiagnosisResult,
    external_diag: DiagnosisResult,
    *,
    require_no_issues: bool = False
) -> bool:
    try:
        scale_a = getattr(comp_norm, "scale_a", None)
        scale_b = getattr(comp_norm, "scale_b", None)
        if scale_a == "log2" and scale_b == "log2":
            if not require_no_issues:
                return True
            issues = getattr(comp_norm, "issues", None) or []
            return len(issues) == 0
    except Exception:
        pass

    try:
        s1 = getattr(internal_diag.normalized, "scale", None)
        s2 = getattr(external_diag.normalized, "scale", None)
        if s1 == "log2" and s2 == "log2":
            return True
    except Exception:
        pass

    return False


# ======================================================
# helper: limitations scale mismatch fix + dedup
# ======================================================
def _fix_limitations_for_scale(limitations: List[str], *, scale_aligned: bool) -> List[str]:
    if not limitations:
        return []

    out: List[str] = []
    for item in limitations:
        s = str(item)

        has_scale_mismatch = "SCALE_MISMATCH" in s
        has_kor_scale_mismatch = ("스케일" in s and ("다릅니다" in s or "차이" in s or "log/raw" in s))

        if scale_aligned and (has_scale_mismatch or has_kor_scale_mismatch):
            out.append("스케일은 log2로 통일되어 비교 가능. 다만 배치효과/플랫폼 차이는 추가 점검 권장.")
        else:
            out.append(s)

    dedup: List[str] = []
    seen = set()
    for x in out:
        if x not in seen:
            seen.add(x)
            dedup.append(x)
    return dedup


# ======================================================
# ✅ helper: raw_evidence에서 DEG(up/down) 요약 최대한 끌어오기
# ======================================================
def _pull_deg_hint(comparison_result: CompareResult, *, max_each: int = 12) -> str:
    raw = getattr(comparison_result, "raw_evidence", None)
    if not isinstance(raw, dict):
        return ""

    # ✅✅ 1순위: main.py가 주입한 differential_genes
    dg = raw.get("differential_genes")
    if isinstance(dg, dict):
        up = dg.get("up_in_a") if isinstance(dg.get("up_in_a"), list) else []
        down = dg.get("down_in_a") if isinstance(dg.get("down_in_a"), list) else []
        if up or down:
            up_genes = [str(x.get("gene")) for x in up[:max_each] if isinstance(x, dict) and x.get("gene")]
            down_genes = [str(x.get("gene")) for x in down[:max_each] if isinstance(x, dict) and x.get("gene")]
            return f"""[차등 발현 힌트(상위 일부)]
- A에서 증가(up): {", ".join(up_genes) if up_genes else "(없음)"}
- A에서 감소(down): {", ".join(down_genes) if down_genes else "(없음)"}"""

    # 2순위: 기타 후보 키들
    candidates: List[Any] = []
    for k in ["differential", "differential_genes", "top_diff", "deg", "diff_genes"]:
        v = raw.get(k)
        if isinstance(v, dict):
            candidates.append(v)

    for v in raw.values():
        if isinstance(v, dict):
            for k in ["differential", "differential_genes", "top_diff", "deg"]:
                vv = v.get(k)
                if isinstance(vv, dict):
                    candidates.append(vv)

    for d in candidates:
        up = d.get("up_in_a") if isinstance(d.get("up_in_a"), list) else []
        down = d.get("down_in_a") if isinstance(d.get("down_in_a"), list) else []
        if up or down:
            up_genes = [str(x.get("gene")) for x in up[:max_each] if isinstance(x, dict) and x.get("gene")]
            down_genes = [str(x.get("gene")) for x in down[:max_each] if isinstance(x, dict) and x.get("gene")]
            return f"""[차등 발현 힌트(상위 일부)]
- A에서 증가(up): {", ".join(up_genes) if up_genes else "(없음)"}
- A에서 감소(down): {", ".join(down_genes) if down_genes else "(없음)"}"""

    return ""


# ======================================================
# helper: compact prompt
# ======================================================
def _build_compact_prompt(
    comparison_result: CompareResult,
    internal_diag: DiagnosisResult,
    external_diag: DiagnosisResult,
    *,
    max_issues: int = 10,
    max_actions: int = 10,
    max_prompt_chars: int = 3600,
    require_no_issues_for_scale_ok: bool = False,
) -> Tuple[str, bool]:
    comp_norm = comparison_result.normalized
    overlap = comp_norm.overlap

    scale_ok = _scale_aligned(
        comp_norm,
        internal_diag,
        external_diag,
        require_no_issues=require_no_issues_for_scale_ok
    )

    issues_lines: List[str] = []
    for issue in (getattr(comp_norm, "issues", None) or [])[:max_issues]:
        issues_lines.append(f"- {getattr(issue, 'code', 'ISSUE')}: {getattr(issue, 'message', '')}".strip())

    actions_lines: List[str] = []
    for action in (getattr(comp_norm, "recommended_actions", None) or [])[:max_actions]:
        actions_lines.append(f"- {action}")

    deg_hint = _pull_deg_hint(comparison_result)

    scale_clause = ""
    if scale_ok:
        scale_clause = (
            "\n[중요: 스케일 확정]\n"
            "- 표준화 단계에서 두 데이터는 log2로 통일 처리 완료.\n"
            "- 따라서 '스케일 mismatch'를 한계로 언급하면 안 됨.\n"
        )

    prompt = f"""
너는 아래 요약 정보만 보고 해석을 작성한다. (과장 금지 / 근거 없으면 반드시 '추정'이라고 표기){scale_clause}

[비교 가능성]
- 호환성: {comp_norm.compatibility}
- 이유: {comp_norm.reason}

[유전자 교집합]
- 내부 유전자 수: {overlap.n_genes_a}
- 외부 유전자 수: {overlap.n_genes_b}
- 교집합 수: {overlap.n_overlap}
- 교집합 비율(내부 기준): {overlap.overlap_ratio_a:.2%}
- 교집합 비율(외부 기준): {overlap.overlap_ratio_b:.2%}

[데이터 특성]
- 내부: gene_id={internal_diag.normalized.gene_id.type}, orientation={internal_diag.normalized.orientation}, scale={internal_diag.normalized.scale},
        n_genes={internal_diag.normalized.shape.n_genes}, n_samples={internal_diag.normalized.shape.n_samples},
        missing_rate={internal_diag.normalized.quality.missing_rate:.4f}, zero_rate={internal_diag.normalized.quality.zero_rate:.4f}
- 외부: gene_id={external_diag.normalized.gene_id.type}, orientation={external_diag.normalized.orientation}, scale={external_diag.normalized.scale},
        n_genes={external_diag.normalized.shape.n_genes}, n_samples={external_diag.normalized.shape.n_samples},
        missing_rate={external_diag.normalized.quality.missing_rate:.4f}, zero_rate={external_diag.normalized.quality.zero_rate:.4f}

[이슈(최대 {max_issues}개)]
{chr(10).join(issues_lines) if issues_lines else "- 없음"}

[권장 사항(최대 {max_actions}개)]
{chr(10).join(actions_lines) if actions_lines else "- 없음"}

{deg_hint if deg_hint else ""}

요청:
1) 데이터 신빙성 평가(근거 포함)
2) MoA 관점 인사이트(반드시 '가설/가능성/추정'으로만)
3) 연관 유전자 패턴(상위 유전자 일부 언급)
4) 한계점(배치효과/플랫폼/표본수 등)
5) 다음 분석 제안(DEG 통계, GSEA, 배치보정, 재현성 검증 등)

⚠️ 반드시 JSON만 출력. 반드시 한국어만.
""".strip()

    return _truncate_text(prompt, max_prompt_chars), scale_ok


# ======================================================
# ✅ interpret
# ======================================================
def interpret_comparison(
    comparison_result: CompareResult,
    internal_diag: DiagnosisResult,
    external_diag: DiagnosisResult,
) -> InterpretationResult:
    comp_norm = comparison_result.normalized

    prompt, scale_ok = _build_compact_prompt(
        comparison_result=comparison_result,
        internal_diag=internal_diag,
        external_diag=external_diag,
        max_issues=10,
        max_actions=10,
        max_prompt_chars=3600,
        require_no_issues_for_scale_ok=False,
    )

    try:
        response_text = _call_llm_with_retry(
            prompt,
            INTERPRETATION_SYSTEM_PROMPT,
            temperature=0.2,
            max_tokens=650,
            timeout=240,
            retries=1,
            backoff_sec=1.0,
        )

        data = _extract_json(response_text)

        if not isinstance(data, dict):
            data = {
                "summary": "해석을 시도했으나 JSON 출력 파싱에 실패했습니다.",
                "credibility_assessment": f"호환성: {comp_norm.compatibility} / 이유: {comp_norm.reason}",
                "mechanism_insights": [],
                "related_genes": [],
                "limitations": [
                    "LLM 출력이 JSON 형식이 아니어서 구조화에 실패했습니다.",
                    "prompt 길이/토큰을 더 줄여보세요.",
                ],
                "recommendations": getattr(comp_norm, "recommended_actions", None) or [],
            }

        summary = str(data.get("summary", "분석 완료"))
        credibility = str(data.get("credibility_assessment", "평가 불가"))

        related_genes = _ensure_list(data.get("related_genes"))
        limitations = [str(x) for x in _ensure_list(data.get("limitations"))]
        recommendations = [str(x) for x in _ensure_list(data.get("recommendations"))]

        if len(related_genes) > 200:
            related_genes = related_genes[:200]

        limitations = _fix_limitations_for_scale(limitations, scale_aligned=scale_ok)

        # ✅✅ mechanism_insights 변환 (gene 묶음 분해 + 안전 처리)
        mechanism_insights: List[MechanismInsight] = []
        mi_list = data.get("mechanism_insights", [])
        if isinstance(mi_list, dict):
            mi_list = [mi_list]
        elif isinstance(mi_list, str):
            mi_list = []

        for mi in mi_list or []:
            if not (isinstance(mi, dict) and mi.get("gene")):
                continue

            conf = _normalize_confidence(mi.get("confidence"))
            desc = str(mi.get("description", "") or "")

            genes = _split_genes_field(mi.get("gene"))
            if not genes:
                continue

            for g in genes:
                mechanism_insights.append(
                    MechanismInsight(gene=g, description=desc, confidence=conf)
                )

        return InterpretationResult(
            summary=summary,
            credibility_assessment=credibility,
            mechanism_insights=mechanism_insights,
            related_genes=[str(x) for x in related_genes],
            limitations=limitations,
            recommendations=recommendations,
            raw_llm_response=response_text,
        )

    except Exception as e:
        return InterpretationResult(
            summary=f"해석 실패: {str(e)}",
            credibility_assessment=f"호환성: {comp_norm.compatibility} / 이유: {comp_norm.reason}",
            mechanism_insights=[],
            related_genes=[],
            limitations=[
                f"LLM 호출 실패: {str(e)}",
                "원인 후보: prompt 과대 / 모델 컨텍스트 부족 / timeout / Ollama 내부 오류",
                "대응: max_prompt_chars 2000으로 낮추기, max_tokens 400으로 낮추기",
            ],
            recommendations=getattr(comp_norm, "recommended_actions", None) or [],
            raw_llm_response=None,
        )


# ======================================================
# ✅ analyze mechanism
# ======================================================
def analyze_mechanism(
    genes: List[str],
    comparison_stats: Optional[Dict[str, Any]] = None,
) -> MechanismAnalysis:
    genes_small = [g for g in genes if g and str(g).strip()][:50]

    stats_str = ""
    if comparison_stats:
        items = []
        for i, (k, v) in enumerate(comparison_stats.items()):
            if i >= 20:
                break
            items.append(f"{k}: {v}")
        stats_str = f"\n비교 통계(요약): {', '.join(items)}"

    prompt = f"""
너는 아래 정보만 보고 MoA를 '가설/가능성'으로만 추론한다. (확정 금지, 근거 없으면 '추정')

유전자 리스트(최대 50개): {', '.join(genes_small) if genes_small else "(비어있음)"}{stats_str}

요청:
- mechanism_hypothesis (가능성/가설로 표현)
- supporting_genes
- pathway_suggestions
- literature_hints (검색 키워드)
⚠️ 반드시 JSON만 출력. 반드시 한국어만.
""".strip()

    prompt = _truncate_text(prompt, 2500)

    try:
        response_text = _call_llm_with_retry(
            prompt,
            MECHANISM_ANALYSIS_SYSTEM_PROMPT,
            temperature=0.2,
            max_tokens=650,
            timeout=240,
            retries=1,
            backoff_sec=1.0,
        )

        data = _extract_json(response_text)
        if not isinstance(data, dict):
            data = {
                "mechanism_hypothesis": "작용기전 분석을 시도했으나 JSON 파싱에 실패했습니다.",
                "supporting_genes": genes_small[:10],
                "pathway_suggestions": [],
                "literature_hints": [],
            }

        hypothesis = str(data.get("mechanism_hypothesis", "분석 완료"))

        supporting = _ensure_list(data.get("supporting_genes", genes_small[:10]))
        supporting = [str(x) for x in supporting][:50]

        pathways = [str(x) for x in _ensure_list(data.get("pathway_suggestions"))]
        hints = [str(x) for x in _ensure_list(data.get("literature_hints"))]

        return MechanismAnalysis(
            mechanism_hypothesis=hypothesis,
            supporting_genes=supporting or genes_small[:10],
            pathway_suggestions=pathways,
            literature_hints=hints,
            raw_llm_response=response_text,
        )

    except Exception as e:
        return MechanismAnalysis(
            mechanism_hypothesis=f"분석 실패: {str(e)}",
            supporting_genes=genes_small[:10],
            pathway_suggestions=[],
            literature_hints=[],
            raw_llm_response=None,
        )
