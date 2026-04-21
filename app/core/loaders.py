from __future__ import annotations

from io import StringIO, BytesIO
import pandas as pd
import csv
import tarfile
import tempfile
import os


def _detect_delimiter(text: str, sample_lines: int = 5) -> str:
    """
    텍스트 파일의 구분자(separator)를 자동 감지
    - 일반적인 구분자 후보: 쉼표(,), 탭(\t), 세미콜론(;), 파이프(|)
    - 처음 몇 줄을 샘플링하여 가장 일관된 구분자 선택
    - 성능 최적화: 샘플링 줄 수를 5로 제한
    
    Args:
        text: 파일 내용 텍스트
        sample_lines: 샘플링할 줄 수 (기본값: 5, 성능 최적화)
    
    Returns:
        감지된 구분자 문자열
    """
    # 성능 최적화: 전체 파일을 split하지 않고 필요한 만큼만 처리
    lines = []
    line_count = 0
    for line in text.splitlines():
        if line_count >= sample_lines:
            break
        lines.append(line)
        line_count += 1
    if not lines:
        return ","  # 기본값: 쉼표
    
    # 각 구분자 후보별로 필드 개수 일관성 확인
    delimiters = [",", "\t", ";", "|"]
    delimiter_scores = {}
    
    for delim in delimiters:
        field_counts = []
        for line in lines:
            if line.strip():  # 빈 줄 제외
                # CSV 스니퍼 사용하여 정확한 필드 개수 계산
                try:
                    reader = csv.reader([line], delimiter=delim)
                    fields = next(reader)
                    field_counts.append(len(fields))
                except:
                    field_counts.append(0)
        
        if field_counts:
            # 필드 개수가 일관적일수록 높은 점수
            # (모든 줄이 같은 필드 개수를 가지면 점수 높음)
            from collections import Counter
            counts = Counter(field_counts)
            most_common_count = counts.most_common(1)[0][1] if counts else 0
            consistency = most_common_count / len(field_counts) if field_counts else 0
            avg_fields = sum(field_counts) / len(field_counts) if field_counts else 0
            
            # 일관성과 필드 개수를 고려한 점수 (필드가 2개 이상이어야 함)
            if avg_fields >= 2:
                delimiter_scores[delim] = consistency * avg_fields
            else:
                delimiter_scores[delim] = 0
    
    # 가장 높은 점수의 구분자 반환
    if delimiter_scores and max(delimiter_scores.values()) > 0:
        return max(delimiter_scores, key=delimiter_scores.get)
    
    return ","  # 기본값


def _try_load_with_delimiters(text: str, filename: str, delimiters: list[str]) -> pd.DataFrame:
    """
    여러 구분자를 시도하여 파일 로드 (fallback 방식)
    
    Args:
        text: 디코딩된 파일 내용
        filename: 파일명 (에러 메시지용)
        delimiters: 시도할 구분자 리스트
    
    Returns:
        로드된 DataFrame
    
    Raises:
        ValueError: 모든 구분자 시도 실패 시
    """
    errors = []
    
    # 주석 줄 수 계산 (comment='#' 사용 시 헤더 인식 문제 해결을 위해)
    lines = text.split('\n')
    comment_line_count = sum(1 for line in lines if line.strip().startswith('#'))
    
    for sep in delimiters:
        try:
            # pandas의 자동 타입 추론 비활성화하여 더 관대하게 파싱
            # pandas 2.0+ 호환성을 위해 on_bad_lines 대신 error_bad_lines=False 사용
            try:
                # pandas 1.3+ 방식 시도
                df = pd.read_csv(
                    StringIO(text),
                    sep=sep,
                    engine="python",  # C 엔진보다 관대함
                    on_bad_lines="skip",  # 문제 있는 줄 건너뛰기 (pandas 1.3+)
                    encoding_errors="ignore",
                    comment="#",  # 주석 줄 건너뛰기 (GEO platform 파일 등)
                    header=0,  # 첫 번째 비주석 줄을 헤더로 사용
                )
            except TypeError:
                # pandas 2.0+에서는 on_bad_lines가 제거되었을 수 있음
                # 대신 sep=None으로 자동 감지 시도
                try:
                    df = pd.read_csv(
                        StringIO(text),
                        sep=sep,
                        engine="python",
                        encoding_errors="ignore",
                        comment="#",  # 주석 줄 건너뛰기
                        header=0,  # 첫 번째 비주석 줄을 헤더로 사용
                    )
                except Exception:
                    # 최후의 수단: 구분자 자동 감지
                    df = pd.read_csv(
                        StringIO(text),
                        sep=None,
                        engine="python",
                        encoding_errors="ignore",
                        comment="#",  # 주석 줄 건너뛰기
                        header=0,  # 첫 번째 비주석 줄을 헤더로 사용
                    )
            
            # 최소한의 데이터가 있어야 함
            if df.shape[0] > 0 and df.shape[1] > 0:
                return df
        except Exception as e:
            errors.append(f"구분자 '{sep}': {str(e)}")
            continue
    
    # 모든 시도 실패
    error_msg = f"파일 '{filename}' 파싱 실패. 시도한 구분자: {delimiters}\n에러들:\n" + "\n".join(errors)
    raise ValueError(error_msg)


def _extract_from_tar(content: bytes, filename: str) -> tuple[bytes, str]:
    """
    tar 아카이브에서 적절한 파일을 찾아 추출합니다.
    
    우선순위:
    1. *_series_matrix.txt (GEO 파일)
    2. 가장 큰 .txt 파일
    3. 첫 번째 .txt 파일
    
    Args:
        content: tar 파일 바이너리 내용
        filename: 원본 파일명
    
    Returns:
        (추출된 파일 내용, 파일명)
    
    Raises:
        ValueError: tar 파일이 아니거나 적절한 파일을 찾을 수 없을 때
    """
    try:
        with BytesIO(content) as tar_buffer:
            with tarfile.open(fileobj=tar_buffer, mode="r:*") as tar:
                members = tar.getmembers()
                txt_files = [m for m in members if m.name.lower().endswith(".txt") and m.isfile()]
                
                if not txt_files:
                    # tar 파일 내부 파일 목록 확인
                    all_files = [m.name for m in members[:20] if m.isfile()]
                    file_extensions = set()
                    for m in members[:20]:
                        if m.isfile() and '.' in m.name:
                            ext = m.name.rsplit('.', 1)[1].lower()
                            file_extensions.add(ext)
                    
                    error_msg = (
                        f"tar 파일 '{filename}'에 .txt 파일이 없습니다.\n"
                        f"참고: 이 파일은 GEO RAW 데이터일 수 있으며, .CEL 파일이나 다른 바이너리 형식을 포함할 수 있습니다.\n"
                        f"권장: GSE 시리즈의 'series_matrix.txt' 파일을 직접 사용하거나, "
                        f"전처리된 데이터 파일을 사용해주세요.\n"
                        f"파일 내부 확장자: {', '.join(sorted(file_extensions)[:10])}"
                    )
                    raise ValueError(error_msg)
                
                # 1순위: series_matrix.txt 파일 찾기
                series_matrix_files = [f for f in txt_files if "series_matrix" in f.name.lower()]
                if series_matrix_files:
                    target_member = series_matrix_files[0]
                else:
                    # 2순위: 가장 큰 .txt 파일
                    target_member = max(txt_files, key=lambda m: m.size)
                
                extracted_file = tar.extractfile(target_member)
                if extracted_file is None:
                    raise ValueError(f"tar 파일에서 '{target_member.name}' 추출 실패")
                
                file_content = extracted_file.read()
                return file_content, target_member.name
                
    except tarfile.TarError as e:
        raise ValueError(f"tar 파일 '{filename}' 읽기 실패: {str(e)}")
    except Exception as e:
        raise ValueError(f"tar 파일 '{filename}' 처리 실패: {str(e)}")


def load_df_generic(filename: str, content: bytes) -> pd.DataFrame:
    """
    범용 로더: csv/tsv/txt/xlsx/xls/tar
    - 구분자 자동 감지 및 다중 시도 방식으로 안정성 향상
    - GEO series_matrix는 자동 감지하여 전용 파서 사용
    - tar 파일은 자동으로 압축 해제하여 내부 파일 처리
    
    Args:
        filename: 파일명 (확장자로 형식 판단)
        content: 파일 바이너리 내용
    
    Returns:
        로드된 DataFrame
    
    Raises:
        ValueError: 지원하지 않는 파일 형식이거나 파싱 실패 시
    """
    fn = (filename or "").lower()
    
    # tar 파일 처리 (가장 먼저 처리)
    if fn.endswith(".tar"):
        try:
            extracted_content, extracted_filename = _extract_from_tar(content, filename)
            # 추출된 파일을 재귀적으로 처리
            return load_df_generic(extracted_filename, extracted_content)
        except Exception as e:
            raise ValueError(f"tar 파일 '{filename}' 처리 실패: {str(e)}")
    
    text = content.decode("utf-8", errors="ignore")
    
    # Excel 파일 처리
    if fn.endswith(".xlsx") or fn.endswith(".xls"):
        try:
            return pd.read_excel(BytesIO(content), engine="openpyxl" if fn.endswith(".xlsx") else None)
        except Exception as e:
            raise ValueError(f"Excel 파일 '{filename}' 로드 실패: {str(e)}")
    
    # 텍스트 기반 파일 처리 (CSV, TSV, TXT)
    # GEO series_matrix 파일 자동 감지 (txt 파일만)
    if fn.endswith(".txt") and is_geo_series_matrix_text(text):
        # GEO series_matrix는 전용 파서 사용
        return load_geo_series_matrix(filename, content)
    
    # 1단계: 파일 확장자에 따른 우선 구분자 설정
    if fn.endswith(".tsv"):
        # TSV는 명확히 탭 구분
        preferred_delimiters = ["\t"]
    elif fn.endswith(".csv"):
        # CSV는 쉼표 우선, 하지만 다른 구분자도 시도
        preferred_delimiters = [",", ";", "\t"]
    elif fn.endswith(".txt"):
        # TXT는 다양한 구분자 가능 (탭, 쉼표, 세미콜론 등)
        # 자동 감지 시도 (GEO가 아닌 경우)
        detected = _detect_delimiter(text)
        preferred_delimiters = [detected, "\t", ",", ";"]
    else:
        # 확장자가 없거나 알 수 없는 경우 자동 감지
        detected = _detect_delimiter(text)
        preferred_delimiters = [detected, ",", "\t", ";"]
    
    # 2단계: 구분자 시도 (fallback 방식)
    try:
        return _try_load_with_delimiters(text, filename, preferred_delimiters)
    except Exception as e:
        # 최종 실패 시 더 자세한 에러 메시지
        raise ValueError(
            f"파일 '{filename}' 파싱 실패.\n"
            f"원인: {str(e)}\n"
            f"파일 형식이 올바른지 확인하세요 (CSV/TSV/TXT/XLSX/TAR).\n"
            f"구분자가 일관되지 않거나 특수 문자가 포함되어 있을 수 있습니다."
        )


def is_geo_series_matrix_text(text: str) -> bool:
    return ("!series_matrix_table_begin" in text) and ("!series_matrix_table_end" in text)


def load_geo_series_matrix(filename: str, content: bytes) -> pd.DataFrame:
    """
    GEO series_matrix.txt 전용 파서
    - !series_matrix_table_begin ~ end 사이만 잘라서 DataFrame으로 로드
    - 첫 컬럼은 보통 ID_REF (probe id)
    - 구분자 자동 감지 및 에러 처리 강화
    
    Args:
        filename: 파일명
        content: 파일 바이너리 내용
    
    Returns:
        로드된 DataFrame
    
    Raises:
        ValueError: GEO 형식이 아니거나 파싱 실패 시
    """
    text = content.decode("utf-8", errors="ignore")
    if not is_geo_series_matrix_text(text):
        raise ValueError("Not a GEO series_matrix format (missing table_begin/end)")

    lines = text.splitlines()
    begin_idx = None
    end_idx = None

    # 테이블 시작/끝 인덱스 찾기
    for i, line in enumerate(lines):
        if line.strip() == "!series_matrix_table_begin":
            begin_idx = i
        if line.strip() == "!series_matrix_table_end":
            end_idx = i
            break

    if begin_idx is None or end_idx is None or end_idx <= begin_idx + 1:
        raise ValueError("Invalid GEO series_matrix table boundaries")

    # 테이블 부분만 추출
    table_lines = lines[begin_idx + 1 : end_idx]  # header 포함
    table_text = "\n".join(table_lines)

    # GEO table은 보통 tab-separated이지만, 구분자 자동 감지 시도
    try:
        # 먼저 탭으로 시도 (일반적인 경우)
        try:
            df = pd.read_csv(
                StringIO(table_text),
                sep="\t",
                engine="python",  # C 엔진보다 관대함
                on_bad_lines="skip",  # 문제 있는 줄 건너뛰기 (pandas 1.3+)
                encoding_errors="ignore",
            )
        except TypeError:
            # pandas 2.0+ 호환성
            df = pd.read_csv(
                StringIO(table_text),
                sep="\t",
                engine="python",
                encoding_errors="ignore",
            )
    except Exception as e:
        # 탭으로 실패하면 자동 감지 시도
        detected_sep = _detect_delimiter(table_text)
        try:
            try:
                df = pd.read_csv(
                    StringIO(table_text),
                    sep=detected_sep,
                    engine="python",
                    on_bad_lines="skip",
                    encoding_errors="ignore",
                )
            except TypeError:
                df = pd.read_csv(
                    StringIO(table_text),
                    sep=detected_sep,
                    engine="python",
                    encoding_errors="ignore",
                )
        except Exception as e2:
            raise ValueError(
                f"GEO series_matrix 테이블 파싱 실패.\n"
                f"탭 구분자 시도: {str(e)}\n"
                f"자동 감지 구분자 '{detected_sep}' 시도: {str(e2)}"
            )

    # 빈 컬럼 제거(간혹 마지막에 unnamed가 생김)
    df = df.loc[:, ~df.columns.astype(str).str.contains("^Unnamed", na=False)]

    # 최소한의 데이터가 있어야 함
    if df.shape[0] == 0 or df.shape[1] == 0:
        raise ValueError("GEO series_matrix 테이블이 비어있습니다.")

    return df
