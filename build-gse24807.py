"""Rebuild the CodeLink GSE24807 example with Python 3 (standard library).

Run python build-gse24807.py --output . to download the public GEO inputs.
Use --source DIR to read the two original GEO gzip files from disk instead.
The five controls are from a different source than the 12 NASH biopsies.
See https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE24807 for design.
"""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
from urllib.request import urlopen


GEO = "https://ftp.ncbi.nlm.nih.gov/geo/"
MATRIX = "series/GSE24nnn/GSE24807/matrix/GSE24807_series_matrix.txt.gz"
PLATFORM = "platforms/GPL2nnn/GPL2895/annot/GPL2895.annot.gz"


def fetch(path, source):
    if source:
        raw = (source / Path(path).name).read_bytes()
    else:
        with urlopen(GEO + path, timeout=90) as response:
            raw = response.read()
    print(Path(path).name, "sha256", hashlib.sha256(raw).hexdigest())
    return io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(raw)), encoding="utf-8")


def load_matrix(source):
    groups = {
        "normal (control)": "Normal liver",
        "non-alcoholic steatohepatitis (NASH)": "NASH",
    }
    probes, rows = [], []
    missing = 0
    with fetch(MATRIX, source) as stream:
        fields = csv.reader(stream, delimiter="\t")
        labels, titles, accessions = [], [], []
        for field in fields:
            if not field:
                continue
            if field[0] == "!Sample_geo_accession":
                accessions = field[1:]
            elif field[0] == "!Sample_title":
                titles = field[1:]
            elif field[0] == "!Sample_characteristics_ch1" and field[1].startswith("disease state: "):
                labels = [groups[s.split(": ", 1)[1]] for s in field[1:]]
            elif field[0] == "!series_matrix_table_begin":
                break
        ids = next(fields)[1:]
        if ids != accessions or not ids or len(labels) != len(ids) or len(titles) != len(ids):
            raise ValueError("GEO sample metadata do not align with matrix columns")
        if len(set(ids)) != len(ids) or set(labels) != set(groups.values()):
            raise ValueError("Unexpected sample identifiers or groups")
        order = sorted(range(len(ids)), key=lambda i: labels[i] != "Normal liver")
        samples = [dict(id=ids[i], group=labels[i], title=titles[i]) for i in order]
        for field in fields:
            if field[0] == "!series_matrix_table_end":
                break
            if len(field) != len(ids) + 1:
                raise ValueError(f"Incorrect number of values for probe {field[0]}")
            if any(value in ("", "NA", "null") for value in field[1:]):
                missing += 1
                continue
            values = [float(field[i + 1]) for i in order]
            if any(value <= -1 or not math.isfinite(value) for value in values):
                raise ValueError("Unexpected intensity outside the log2(x + 1) domain")
            probes.append(field[0])
            rows.append([math.log2(1 + value) for value in values])
    if not probes or len(set(probes)) != len(probes):
        raise ValueError("Missing or repeated probe identifiers")
    print(len(samples), "samples,", len(probes), "complete probes,", missing, "incomplete probes excluded")
    return probes, rows, samples


def quantile_normalize(rows):
    """Match sample distributions, assigning tied values the mean of their target ranks."""
    columns = list(zip(*rows))
    orders = [sorted(range(len(column)), key=column.__getitem__) for column in columns]
    target = [
        math.fsum(column[order[i]] for column, order in zip(columns, orders)) / len(columns)
        for i in range(len(rows))
    ]
    for j, (column, order) in enumerate(zip(columns, orders)):
        start = 0
        while start < len(rows):
            end = start + 1
            while end < len(rows) and column[order[start]] == column[order[end]]:
                end += 1
            value = math.fsum(target[start:end]) / (end - start)
            for i in range(start, end):
                rows[order[i]][j] = value
            start = end


def load_symbols(source, probes):
    # Keep multi-symbol mappings intact for the application's ambiguity filter.
    symbols = {}
    with fetch(PLATFORM, source) as stream:
        for line in stream:
            if line.startswith("!platform_table_begin"):
                break
        header = next(stream).rstrip("\r\n").split("\t")
        index = header.index("Gene symbol")
        for line in stream:
            if line.startswith("!platform_table_end"):
                break
            fields = line.rstrip("\r\n").split("\t")
            if fields[0] in probes and fields[index]:
                symbols[fields[0]] = fields[index]
    if not symbols:
        raise ValueError("No matching GPL2895 gene symbols")
    print(len(symbols), "probes with GPL2895 annotations")
    return symbols


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path)
    parser.add_argument("--output", type=Path, default=Path("."))
    args = parser.parse_args()
    probes, rows, samples = load_matrix(args.source)
    symbols = load_symbols(args.source, set(probes))
    quantile_normalize(rows)
    args.output.mkdir(parents=True, exist_ok=True)
    data = io.StringIO()
    data.write("ID_REF\t" + "\t".join(sample["id"] for sample in samples) + "\n")
    for probe, values in zip(probes, rows):
        data.write(probe + "\t" + "\t".join(f"{value:.5f}" for value in values) + "\n")
    matrix = gzip.compress(data.getvalue().encode(), compresslevel=9, mtime=0)
    annotations = json.dumps(symbols, separators=(",", ":")).encode()
    (args.output / "GSE24807-log.tsv.gz").write_bytes(matrix)
    (args.output / "GPL2895.json.gz").write_bytes(gzip.compress(annotations, mtime=0))
    (args.output / "GSE24807-samples.json").write_text(json.dumps(samples, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
