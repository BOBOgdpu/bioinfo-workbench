FROM rocker/r-ver:4.4.2
RUN apt-get update && apt-get install -y --no-install-recommends python3 python3-pip libcurl4-openssl-dev libssl-dev libxml2-dev libfontconfig1-dev libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev && rm -rf /var/lib/apt/lists/*
RUN R -e "install.packages('BiocManager', repos='https://cloud.r-project.org')" && R -e "BiocManager::install(c('DESeq2','limma'), ask=FALSE, update=FALSE)" && R -e "install.packages('pheatmap', repos='https://cloud.r-project.org')"
WORKDIR /app
COPY requirements.txt .
RUN pip3 install --break-system-packages --no-cache-dir -r requirements.txt
COPY . .
RUN mkdir -p /data
ENV DATA_DIR=/data
EXPOSE 8000 8501
CMD ["sh","-c","uvicorn backend.app:app --host 0.0.0.0 --port 8000 & streamlit run frontend/Home.py --server.address 0.0.0.0 --server.port 8501"]
