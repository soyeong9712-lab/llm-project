import streamlit as st
import requests

API = "http://127.0.0.1:8000"

st.set_page_config(page_title="Omics Copilot", layout="wide")
st.title("Omics Copilot (Streamlit UI)")

if st.button("Backend /health"):
    st.json(requests.get(f"{API}/health", timeout=10).json())

st.info("FastAPI UI가 이미 있습니다: http://127.0.0.1:8000/plots-view")

st.markdown("### 파일 업로드 후 /interpret-plus-plots 호출")
file_a = st.file_uploader("file_a", type=["csv", "txt"])
file_b = st.file_uploader("file_b", type=["csv", "txt"])
platform_file = st.file_uploader("platform_file (optional)", type=["txt", "csv"])

min_common_genes = st.number_input("min_common_genes", 1, 50000, 200)
pca_mode = st.selectbox("pca_mode", ["separate", "combined"], index=0)

if st.button("Run"):
    if not file_a or not file_b:
        st.error("file_a, file_b 둘 다 넣어야 합니다.")
        st.stop()

    files = {
        "file_a": (file_a.name, file_a.getvalue()),
        "file_b": (file_b.name, file_b.getvalue()),
    }
    if platform_file:
        files["platform_file"] = (platform_file.name, platform_file.getvalue())

    params = {"min_common_genes": int(min_common_genes), "pca_mode": pca_mode}

    r = requests.post(f"{API}/interpret-plus-plots", files=files, params=params, timeout=600)
    st.write("status:", r.status_code)

    if r.status_code != 200:
        st.error(r.text)
    else:
        data = r.json()
        st.success("OK")
        plots = data.get("plots", {})
        for k, b64 in plots.items():
            if k.endswith("_b64"):
                st.image(f"data:image/png;base64,{b64}", caption=k)
