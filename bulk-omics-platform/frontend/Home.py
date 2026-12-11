import os, io, requests, pandas as pd, streamlit as st
API=os.getenv("API_URL","http://localhost:8000")
st.set_page_config(page_title="BulkOmics",page_icon="🧬",layout="wide")
st.title("🧬 BulkOmics")
st.caption("Bulk RNA-seq and microarray analysis workspace")
with st.sidebar:
    name=st.text_input("Project name","My transcriptomics project")
    if st.button("Create project"):
        r=requests.post(API+"/api/projects",data={"name":name},timeout=30); r.raise_for_status()
        st.session_state.pid=r.json()["project_id"]
    pid=st.text_input("Project ID",st.session_state.get("pid",""))
if not pid: st.info("Create a project to begin."); st.stop()
t1,t2,t3,t4=st.tabs(["Import","Metadata","QC","Differential expression"])
with t1:
    acc=st.text_input("GEO accession",placeholder="GSE12345")
    if st.button("Import GEO Series Matrix"):
        r=requests.post(API+"/api/geo/import",data={"accession":acc},timeout=180)
        if r.ok:
            d=r.json(); st.session_state.pid=d["project_id"]; st.success(f"Imported {d['accession']} ({d['rows']} rows)")
            st.warning("Series Matrix is processed expression. Review sample annotations and create metadata before analysis.")
        else: st.error(r.text)
    f=st.file_uploader("Expression matrix CSV/TSV",type=["csv","tsv","txt"])
    if f and st.button("Upload matrix"):
        r=requests.post(f"{API}/api/projects/{pid}/upload",files={"file":(f.name,f.getvalue())},timeout=180)
        if r.ok: st.success("Uploaded"); st.dataframe(pd.DataFrame(r.json()["preview"]),use_container_width=True)
        else: st.error(r.text)
with t2:
    st.write("Metadata requires sample and group columns; sample IDs must exactly match matrix columns.")
    f=st.file_uploader("Sample metadata CSV/TSV",type=["csv","tsv","txt"],key="md")
    if f and st.button("Save metadata"):
        r=requests.post(f"{API}/api/projects/{pid}/metadata",files={"file":(f.name,f.getvalue())},timeout=120)
        if r.ok: st.json(r.json())
        else: st.error(r.text)
with t3:
    if st.button("Run QC",type="primary"):
        r=requests.post(API+"/api/analyze/qc",json={"project_id":pid,"control":"Control","case":"Case"},timeout=1000)
        if r.ok: st.success(r.json()["log"])
        else: st.error(r.text)
with t4:
    a,b,c=st.columns(3)
    ctrl=a.text_input("Control group","Control"); case=b.text_input("Case group","Case"); method=c.selectbox("Method",["auto","deseq2","limma"])
    q=st.number_input("Adjusted P threshold",0.0001,0.2,0.05); fc=st.number_input("Absolute log2FC threshold",0.0,10.0,1.0)
    if st.button("Run DEG",type="primary"):
        payload={"project_id":pid,"method":method,"control":ctrl,"case":case,"padj":q,"log2fc":fc}
        r=requests.post(API+"/api/analyze/deg",json=payload,timeout=1900)
        if r.ok: st.success(r.json()["log"])
        else: st.error(r.text)
    r=requests.get(f"{API}/api/projects/{pid}/files",timeout=30)
    if r.ok:
        for x in r.json()["files"]:
            st.write(x["name"],f"({x['size']} bytes)")
            if x["name"]=="deg_results.csv":
                st.info("Download results through the backend project file endpoint.")
