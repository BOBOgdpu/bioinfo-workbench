# BulkOmics

Deployable bulk transcriptomics analysis starter. Scope: bulk RNA-seq and microarray only; no single-cell or spatial workflows.

## Included
- Streamlit interface + FastAPI backend
- Upload expression matrix and sample metadata
- GEO Series Matrix download (processed expression; group assignment must be reviewed)
- QC: PCA and sample-correlation heatmap
- Differential expression: DESeq2 for raw integer counts; limma for normalized/log-scale expression
- CSV and PDF/PNG outputs, project persistence

## Run
Requires Docker and Docker Compose.

    cp .env.example .env
    docker compose up --build

UI: http://localhost:8501 ; API docs: http://localhost:8000/docs

Expression matrix: first column gene ID/symbol, remaining columns sample IDs. Metadata requires columns sample and group. Sample IDs must match exactly.

Scientific safeguards: GEO Series Matrix is not presumed to be raw counts. DESeq2 is blocked unless values are non-negative integers. limma is used for processed expression. Review data scale and sample groups before analysis.

This initial release implements the QC and DEG core. GO/KEGG/GSEA, WGCNA, GSVA, MR, multi-omics, external validation and drug prediction are not yet included. The Docker build and runtime should be tested on the deployment host before production use.

GitHub Pages cannot execute R/Python jobs; deploy this Docker service to a VM or container host with persistent storage.
