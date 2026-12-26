"""Tissue-matched, local CellMarker 2024 scoring of positive cluster markers."""
import base64
import gzip
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent


def reference(species, tissue):
    files = [HERE / f"cm{i}.txt" for i in range(4)]
    if not all(p.is_file() for p in files):
        return {}
    encoded = b"".join(p.read_bytes().strip() for p in files)
    data = gzip.decompress(base64.b64decode(encoded)).decode()
    names = {tissue.lower().strip()}
    if any(x in tissue.lower() for x in ("pbmc", "blood")):
        names.update(["blood", "peripheral blood", "peripheral blood mononuclear cell"])
    if any(x in tissue.lower() for x in ("pancrea", "islet")):
        names.update(["pancreas", "pancreatic islet"])
    signatures = {}
    for line in data.splitlines():
        label, _, *genes = line.split("\t")
        for name in sorted(names, key=len, reverse=True):
            suffix = f" {name} {species}".lower()
            if name and label.lower().endswith(suffix):
                signatures.setdefault(label[:-len(suffix)], set()).update(genes)
                break
    return signatures


def match(top, signatures):
    candidates = []
    for label, panel in signatures.items():
        hits = panel & top
        if len(hits) >= 2:
            score = len(hits) / (len(panel) * len(top)) ** .5
            candidates.append((score, label, ",".join(sorted(hits))))
    candidates.sort(reverse=True)
    score, label, genes = candidates[0] if candidates else (0, "", "")
    runner_up = candidates[1][0] if len(candidates) > 1 else 0
    return label if score >= .05 and score > 1.1 * runner_up else "", score, genes


def prepare_scores(out, resources, config):
    tissue = config.get("tissue", "")
    species = config.get("species", "human")
    library = reference(species, tissue)
    markers = pd.read_table(out / "markers.tsv", dtype={"cluster": str})
    markers = markers.loc[markers.padj.lt(.05) & markers.pct.gt(markers.pct_rest)].copy()
    markers["rank"] = (markers.pct - markers.pct_rest) * markers.log2FC
    author = {}
    path = resources / "author_markers.tsv"
    if path.exists():
        supplied = pd.read_table(path, dtype=str).dropna()
        author = {t: set(rows.gene.str.upper()) for t, rows in supplied.groupby("cell_type")}
    records = []
    for key in pd.read_table(out / "cells.tsv", usecols=["cluster"], dtype=str).cluster.unique():
        rows = markers.loc[markers.cluster.eq(key)].nlargest(100, "rank")
        genes = set(rows.gene.str.upper())
        first, a, ag = match(genes, author)
        predicted, score, overlap = match(genes, library)
        records.append(dict(cluster=key, species=species, tissue=tissue, cell_type=first or predicted,
                            score=a if first else score, author_type=first, author_genes=ag,
                            database_type=predicted, database_score=score, genes=overlap,
                            library="Enrichr CellMarker_2024", signatures=len(library), query=len(genes)))
    evidence = pd.DataFrame(records)
    evidence.to_csv(out / "marker_evidence.tsv", sep="\t", index=False)
    if not (resources / "cellmarker.tsv").exists():
        evidence.to_csv(resources / "cellmarker.tsv", sep="\t", index=False)
