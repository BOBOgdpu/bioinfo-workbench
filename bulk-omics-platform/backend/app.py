import gzip, os, re, shutil, subprocess, uuid
from pathlib import Path
import pandas as pd
import requests
from fastapi import FastAPI, File, Form, HTTPException, UploadFile
from pydantic import BaseModel
from typing import Literal

ROOT=Path(__file__).resolve().parents[1]
DATA=Path(os.getenv("DATA_DIR","/data")); DATA.mkdir(parents=True,exist_ok=True)
MAX_MB=int(os.getenv("MAX_UPLOAD_MB","500"))
app=FastAPI(title="BulkOmics API",version="0.1.0")

class DegRequest(BaseModel):
    project_id:str
    method:Literal["auto","deseq2","limma"]="auto"
    control:str
    case:str
    padj:float=0.05
    log2fc:float=1.0

def project(pid):
    if not re.fullmatch(r"[a-f0-9]{8}",pid): raise HTTPException(400,"Invalid project ID")
    p=DATA/pid
    if not p.exists(): raise HTTPException(404,"Project not found")
    return p

@app.get("/api/health")
def health(): return {"status":"ok","rscript":shutil.which("Rscript") is not None}

@app.post("/api/projects")
def create_project(name:str=Form("Untitled project")):
    pid=uuid.uuid4().hex[:8]; p=DATA/pid; p.mkdir()
    (p/"project.txt").write_text(name[:200],encoding="utf-8")
    return {"project_id":pid,"name":name}

@app.post("/api/projects/{pid}/upload")
async def upload(pid:str,file:UploadFile=File(...)):
    p=project(pid); raw=await file.read()
    if len(raw)>MAX_MB*1024*1024: raise HTTPException(413,"Upload exceeds configured limit")
    ext=".tsv" if (file.filename or "").lower().endswith((".tsv",".txt")) else ".csv"
    dest=p/("expression"+ext); dest.write_bytes(raw)
    df=pd.read_csv(dest,sep="\t" if ext==".tsv" else ",",nrows=8)
    if df.shape[1]<3: raise HTTPException(400,"Need gene column plus at least two samples")
    return {"columns":list(df.columns),"preview":df.fillna("").to_dict("records")}

@app.post("/api/projects/{pid}/metadata")
async def metadata(pid:str,file:UploadFile=File(...)):
    p=project(pid); raw=await file.read()
    if len(raw)>MAX_MB*1024*1024: raise HTTPException(413,"Metadata too large")
    ext=".tsv" if (file.filename or "").lower().endswith((".tsv",".txt")) else ".csv"
    dest=p/("metadata"+ext); dest.write_bytes(raw)
    md=pd.read_csv(dest,sep="\t" if ext==".tsv" else ",")
    if not {"sample","group"}.issubset(md.columns): raise HTTPException(400,"Metadata requires sample and group columns")
    if md.sample.duplicated().any(): raise HTTPException(400,"Duplicate sample IDs")
    return {"n_samples":len(md),"groups":md.group.astype(str).value_counts().to_dict()}

@app.post("/api/geo/import")
def geo_import(accession:str=Form(...)):
    acc=accession.strip().upper()
    if not re.fullmatch(r"GSE\d+",acc): raise HTTPException(400,"Use a GEO accession such as GSE12345")
    n=acc[3:]; folder=f"GSE{n[:-3]}nnn" if len(n)>3 else "GSEnnn"
    url=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{folder}/{acc}/matrix/{acc}_series_matrix.txt.gz"
    try: resp=requests.get(url,timeout=120); resp.raise_for_status()
    except Exception as e: raise HTTPException(502,f"GEO download failed: {e}")
    pid=uuid.uuid4().hex[:8]; p=DATA/pid; p.mkdir()
    (p/"project.txt").write_text(acc)
    gz=p/"series_matrix.txt.gz"; gz.write_bytes(resp.content)
    try:
        with gzip.open(gz,"rt",encoding="utf-8",errors="replace") as f: lines=f.readlines()
        a=next(i for i,x in enumerate(lines) if x.startswith("!series_matrix_table_begin"))
        b=next(i for i,x in enumerate(lines) if x.startswith("!series_matrix_table_end"))
        table=pd.read_csv(pd.io.common.StringIO("".join(lines[a+1:b])),sep="\t")
        table.to_csv(p/"expression.tsv",sep="\t",index=False)
        (p/"geo_sample_annotations.txt").write_text("".join(x for x in lines if x.startswith("!Sample_")))
    except Exception as e:
        shutil.rmtree(p,ignore_errors=True); raise HTTPException(422,f"Series Matrix parse failed: {e}")
    return {"project_id":pid,"accession":acc,"rows":len(table),"columns":len(table.columns),"data_type":"processed_expression_review_required"}

@app.post("/api/analyze/qc")
def qc(req:DegRequest):
    p=project(req.project_id); matrix=next(iter(p.glob("expression.*")),None); md=next(iter(p.glob("metadata.*")),None)
    if not matrix or not md: raise HTTPException(400,"Upload expression matrix and metadata first")
    r=subprocess.run(["Rscript",str(ROOT/"R/qc.R"),str(matrix),str(md),str(p)],capture_output=True,text=True,timeout=900)
    if r.returncode: raise HTTPException(500,r.stderr[-4000:])
    return {"status":"completed","log":r.stdout}

@app.post("/api/analyze/deg")
def deg(req:DegRequest):
    p=project(req.project_id); matrix=next(iter(p.glob("expression.*")),None); md=next(iter(p.glob("metadata.*")),None)
    if not matrix or not md: raise HTTPException(400,"Upload expression matrix and metadata first")
    args=["Rscript",str(ROOT/"R/deg.R"),str(matrix),str(md),str(p),req.method,req.control,req.case,str(req.padj),str(req.log2fc)]
    r=subprocess.run(args,capture_output=True,text=True,timeout=1800)
    if r.returncode: raise HTTPException(500,r.stderr[-5000:])
    return {"status":"completed","log":r.stdout}

@app.get("/api/projects/{pid}/files")
def files(pid:str):
    p=project(pid); return {"files":[{"name":x.name,"size":x.stat().st_size} for x in p.iterdir() if x.is_file()]}


@app.get("/api/projects/{pid}/files/{filename}")
def download_file(pid:str,filename:str):
    from fastapi.responses import FileResponse
    p=project(pid)
    target=(p/filename).resolve()
    if target.parent!=p.resolve() or not target.is_file():
        raise HTTPException(404,"File not found")
    return FileResponse(target,filename=target.name)
