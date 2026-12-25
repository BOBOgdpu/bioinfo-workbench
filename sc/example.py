"""Fetch the original GSE96583 batch 2 counts, demultiplexing calls and author labels."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import tarfile
import tempfile
import urllib.request

import anndata as ad
import numpy as np
import pandas as pd
from scipy import io, sparse

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96583/suppl/"
CHECKSUMS = {
    "GSE96583_RAW.tar": "e5d41a3248a813f99d68fd5c9eb9773de7f46a83680a67f4a02d683b8955fe80",
    "GSE96583_batch2.genes.tsv.gz": "93aa4e9b530ef9d6411ca129b416324c5cc1cc5a01a1fa6ed4f4a845480ed3ca",
    "GSE96583_batch2.total.tsne.df.tsv.gz": "1d57e72e92ca8695250e88cc0f1c3fa8c0be1175d974f8b427c58f1274dc6c09",
}


def fetch(cache, name):
    path = cache / name
    if path.exists():
        with path.open("rb") as source:
            if hashlib.file_digest(source, "sha256").hexdigest() == CHECKSUMS[name]:
                return path
    print(f"Downloading {name}", flush=True)
    with tempfile.TemporaryDirectory(dir=cache) as folder:
        tmp = Path(folder) / name
        with urllib.request.urlopen(BASE + name, timeout=180) as source, tmp.open("wb") as target:
            shutil.copyfileobj(source, target)
        with tmp.open("rb") as source:
            if hashlib.file_digest(source, "sha256").hexdigest() != CHECKSUMS[name]:
                raise ValueError(f"{name} checksum failed. Inspect the GEO source before continuing.")
        tmp.replace(path)
    return path


def prepare(out, cache):
    out.mkdir(exist_ok=True, parents=True)
    cache.mkdir(exist_ok=True, parents=True)
    archive, genes, labels = [fetch(cache, name) for name in CHECKSUMS]
    info = pd.read_csv(labels, sep="\t", index_col=0, dtype=str)
    features = pd.read_csv(genes, sep="\t", names=["id", "gene"], keep_default_na=False)
    # Keep all counts. Where two Ensembl loci share a label use the distinct
    # stable IDs for both features rather than combining unrelated loci.
    ambiguous = features.gene.duplicated(keep=False) | features.gene.eq("")
    features["feature"] = features.gene.mask(ambiguous, features.id)
    blocks = []
    metadata = []
    with tarfile.open(archive, "r") as source:
        for accession, library, condition in [
            ("GSM2560248", "2.1", "ctrl"),
            ("GSM2560249", "2.2", "stim"),
        ]:
            with gzip.GzipFile(fileobj=source.extractfile(f"{accession}_barcodes.tsv.gz")) as barcodes:
                barcodes = [line.decode().strip() for line in barcodes]
            with gzip.GzipFile(fileobj=source.extractfile(f"{accession}_{library}.mtx.gz")) as counts:
                matrix = io.mmread(counts).T.tocsr()
            block = info.loc[info.stim.eq(condition)].copy()
            # GEO disambiguated barcodes shared across libraries by appending
            # a second '1' to the stimulated barcode after the "-1" suffix.
            if condition == "stim":
                block.index = block.index.str.replace("-11$", "-1", regex=True)
            block = block.loc[barcodes]
            if matrix.shape != (len(block), len(features)) or not block.index.is_unique:
                raise ValueError(f"{accession}: matrix and original annotation identifiers disagree.")
            if np.any(matrix.data != np.floor(matrix.data)) or np.any(matrix.data < 0):
                raise ValueError(f"{accession}: expected nonnegative integer UMI counts.")
            keep = block.multiplets.eq("singlet")
            blocks.append(matrix[keep.to_numpy()].astype(np.int32))
            block = block.loc[keep]
            donor = "D" + block.ind
            group = condition.upper()
            metadata.append(pd.DataFrame({
                "cell": group + "-" + block.index,
                "sample": donor + "-" + group,
                "donor": donor,
                "group": group,
                "cell_type": block.cell.fillna("Unassigned"),
                "library": accession,
                "author_cluster": block.cluster,
                "multiplets": block.multiplets,
            }))
    cells = pd.concat(metadata, ignore_index=True)
    counts = sparse.vstack(blocks, format="csr")
    cells.to_csv(out / "meta.tsv", sep="\t", index=False)
    features[["feature"]].to_csv(out / "genes.tsv", sep="\t", index=False, header=False)
    cells[["cell"]].to_csv(out / "barcodes.tsv", sep="\t", index=False, header=False)
    provenance = {
        "source": "GSE96583, batch 2", "doi": "10.1038/nbt.4042", "files": CHECKSUMS,
        "annotations": labels.name, "demultiplexing": info.multiplets.value_counts().to_dict(),
        "selection": "Author singlets only. Original cell labels retained. Each group is one pooled library.",
        "ambiguous_gene_symbols_kept_as_ensembl": int(ambiguous.sum()),
        "cells": len(cells), "genes": len(features),
        "unassigned": int(cells.cell_type.eq("Unassigned").sum()),
    }
    (out / "source.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")
    print(provenance, flush=True)
    io.mmwrite(out / "counts.mtx", counts.T)
    obj = ad.AnnData(counts, obs=cells.set_index("cell"), var=features.set_index("feature"))
    obj.write_h5ad(out / "counts.h5ad", compression="gzip")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("GSE96583"))
    parser.add_argument("--cache", type=Path, default=Path("geo-cache"))
    args = parser.parse_args()
    prepare(args.out, args.cache)
