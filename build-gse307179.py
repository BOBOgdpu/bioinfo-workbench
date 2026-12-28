#!/usr/bin/env python3
"""Regenerate the GSE307179 exposure index from GEO only.

Requires Python >=3.9, openpyxl and Rscript with Bioconductor edgeR and limma.
Run python rebuild.py [--output DIRECTORY] [--rscript /path/to/Rscript].
"""
import argparse
import csv
import gzip
import hashlib
import math
import os
from pathlib import Path
import subprocess
import tempfile
from urllib.request import urlopen

from openpyxl import load_workbook

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE307nnn/GSE307179/"
MATRIX = "matrix/GSE307179_series_matrix.txt.gz"
COUNTS = "suppl/GSE307179_PROCESSED_DATA_FILES.xlsx"
CHECKSUMS = {
    MATRIX: "f540b30b808b2527394ccb720d1ee2a4b17505ea5ec0af1126e819d218ed262d",
    COUNTS: "b4ad6aeac72f200f4730ae265fc54b00339927ff5abc42740785746ee5aad154",
}
CONTROLS = ["ctr_1", "ctr_2", "ctr_3"]
EXPOSED = ["MPS_1", "MPS_2", "MPS_3"]
ORDER = CONTROLS + EXPOSED
ACCESSIONS = dict(zip(ORDER, [f"GSM{i}" for i in range(9217717, 9217723)]))
TABLE = ["gene", "log2fc", "p", "q", "ensembl", "logCPM", "t", "source"]


def fetch(remote, destination):
    path = destination / Path(remote).name
    if not path.exists():
        with urlopen(GEO + remote, timeout=120) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != CHECKSUMS[remote]:
            raise ValueError(f"GEO source changed. Review {remote} before regenerating.")
        path.write_bytes(data)
    if hashlib.sha256(path.read_bytes()).hexdigest() != CHECKSUMS[remote]:
        raise ValueError(f"Local checksum mismatch for {path}")
    return path


def verify_design(path):
    metadata = {}
    with gzip.open(path, "rt", encoding="utf-8") as src:
        for record in csv.reader(src, delimiter="\t"):
            if not record:
                continue
            key, *values = record
            if key == "!Sample_characteristics_ch1":
                key = values[0].partition(":")[0]
            metadata[key] = values
    if metadata["!Series_geo_accession"] != ["GSE307179"]:
        raise ValueError("Unexpected GEO series")
    titles = metadata["!Sample_title"]
    if len(titles) != 6 or set(titles) != set(ORDER):
        raise ValueError("Unexpected sample names in GEO")
    for pos, title in enumerate(titles):
        treatment = "none; control" if title in CONTROLS else "PS MPs (20 mg/mL)"
        expected = {
            "!Sample_geo_accession": ACCESSIONS[title],
            "!Sample_organism_ch1": "Homo sapiens",
            "cell line": "cell line: A549",
            "treatment": "treatment: " + treatment,
        }
        for field, value in expected.items():
            if metadata[field][pos] != value:
                raise ValueError(f"Unexpected {field} for {title}")


def prepare_counts(path, out):
    book = load_workbook(path, read_only=True, data_only=True)
    rows = book["featureCounts_merged_count.anno"].iter_rows(values_only=True)
    header = list(next(rows))
    indices = [header.index(col) for col in ORDER]
    if any(header.count(col) != 1 for col in ORDER):
        raise ValueError("Ambiguous count columns")
    best = {}
    total = coding = 0
    for row in rows:
        total += 1
        if row[header.index("gene_biotype")] != "protein_coding":
            continue
        symbol = row[header.index("gene_name")]
        gene_id = row[header.index("Gene")]
        if not symbol or symbol == "-":
            continue
        coding += 1
        counts = [row[idx] for idx in indices]
        if not all(isinstance(v, int) and v >= 0 for v in counts):
            raise ValueError(f"Expected nonnegative integer counts for {gene_id}")
        rank = (-sum(counts), gene_id)
        key = symbol.upper()
        if key not in best or rank < best[key][0]:
            best[key] = rank, [symbol, gene_id] + counts
    book.close()
    with out.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene", "ensembl"] + ORDER)
        for rank, row in sorted(best.values()):
            writer.writerow(row)
    print(f"{total} input rows, {coding} named protein-coding genes, {len(best)} unique symbols")


ANALYSIS = r"""
suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(trailingOnly = TRUE)
inputs <- read.delim(args[1], quote = "", check.names = FALSE, na.strings = character())
samples <- c("ctr_1", "ctr_2", "ctr_3", "MPS_1", "MPS_2", "MPS_3")
counts <- as.matrix(inputs[, samples])
stopifnot(!anyDuplicated(toupper(inputs$gene)), !anyDuplicated(inputs$ensembl))
stopifnot(all(is.finite(counts)), all(counts >= 0), all(colSums(counts) > 0))
exposure <- rep(0:1, each = 3)
design <- model.matrix(~ exposure)
y <- DGEList(counts)
keep <- filterByExpr(y, design = design)
y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
weights <- voom(y, design = design, plot = FALSE)
fit <- eBayes(lmFit(weights, design))
p <- fit$p.value[, "exposure"]
results <- data.frame(
    gene = inputs$gene[keep],
    log2fc = fit$coefficients[, "exposure"],
    p = p,
    q = p.adjust(p, method = "BH"),
    ensembl = inputs$ensembl[keep],
    logCPM = fit$Amean,
    t = fit$t[, "exposure"],
    source = "GSE307179"
)
results <- results[order(results$p, results$ensembl), ]
stopifnot(all(is.finite(results$log2fc)), all(is.finite(results$q)))
write.table(results, args[2], sep = "\t", quote = FALSE, row.names = FALSE)
cat(R.version.string, "edgeR", as.character(packageVersion("edgeR")),
    "limma", as.character(packageVersion("limma")), "\n")
print(y$samples)
"""


def check_and_export(path, destination):
    with path.open(encoding="utf-8", newline="") as src:
        reader = csv.DictReader(src, delimiter="\t")
        if reader.fieldnames != TABLE:
            raise ValueError("Unexpected results table")
        results = list(reader)
    # Verify the reported BH values independently on the full tested family.
    minimum = 1.0
    for rank in range(len(results), 0, -1):
        row = results[rank - 1]
        minimum = min(minimum, float(row["p"]) * len(results) / rank)
        if not math.isclose(minimum, float(row["q"]), rel_tol=1e-10):
            raise ValueError("BH verification failed")
    significant = [row for row in results if float(row["q"]) < 0.05]
    increased = sum(float(r["log2fc"]) > 0 for r in significant)
    print(f"Tested {len(results)}. BH < 0.05: {len(significant)} "
          f"({increased} up, {len(significant) - increased} down).")
    for filename, rows, fields in [
        ("independent.tsv", significant, TABLE),
        ("independent-tested.tsv", results, TABLE),
        ("independent-background.tsv", results, ["gene"]),
    ]:
        out = destination / filename
        with out.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore",
                                    delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(out.name, hashlib.sha256(out.read_bytes()).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    verify_design(fetch(MATRIX, args.output))
    with tempfile.TemporaryDirectory(dir=args.output) as scratch:
        temp = Path(scratch)
        prepare_counts(fetch(COUNTS, args.output), temp / "input.tsv")
        script = temp / "fit.R"
        script.write_text(ANALYSIS, encoding="utf-8")
        results = temp / "results.tsv"
        subprocess.run(
            [args.rscript, "--vanilla", script, temp / "input.tsv", results],
            check=True,
            env={**os.environ, "LC_ALL": "C", "TMPDIR": str(temp.resolve())},
        )
        check_and_export(results, args.output)


if __name__ == "__main__":
    main()
