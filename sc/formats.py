"""Read the count layer from complete 10x, HDF5, and RDS GEO submissions."""

from collections.abc import Iterable, Iterator
import gzip
from pathlib import Path, PurePosixPath
import re
import tarfile
import tempfile
import warnings
import zipfile

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import io, sparse

ARCHIVE = re.compile(r"\.(?:tar(?:\.gz|\.bz2|\.xz)?|tgz|zip)$", re.I)
MATRIX = re.compile(r"\.(?:mtx|h5|hdf5|h5ad|rds)(?:\.gz)?$", re.I)
SIDECAR = re.compile(r"(barcodes?|features?|genes?)\.(?:tsv|txt)(?:\.gz)?$", re.I)


def supported(path: str | Path) -> bool:
    name = str(path)
    return bool(ARCHIVE.search(name) or MATRIX.search(name) or SIDECAR.search(name))


def _copy(source, dest, remaining):
    """Bound expanded file size, including nested archives."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    with dest.open("xb") as target:
        while chunk := source.read(1024 * 1024):
            remaining[0] -= len(chunk)
            if remaining[0] < 0:
                raise ValueError("GEO archive exceeds the 12 GiB expanded import limit.")
            target.write(chunk)


def _unpack(path, folder, remaining, depth=0):
    if depth > 2:
        raise ValueError("Nested archive depth exceeds three levels.")

    def store(name, stream):
        rel = PurePosixPath(name.replace("\\", "/"))
        if rel.is_absolute() or ".." in rel.parts or not rel.parts or ":" in rel.parts[0]:
            raise ValueError("Invalid archive member path.")
        if not supported(rel) or any(p.startswith((".", "__MACOSX")) for p in rel.parts):
            return
        dest = folder.joinpath(*rel.parts)
        _copy(stream, dest, remaining)
        if ARCHIVE.search(name):
            yield from _unpack(dest, dest.with_name(dest.name + ".files"), remaining, depth + 1)
            dest.unlink()
        else:
            yield dest

    if path.suffix.lower() == ".zip":
        with zipfile.ZipFile(path) as source:
            for entry in source.infolist():
                if not entry.is_dir():
                    with source.open(entry) as stream:
                        yield from store(entry.filename, stream)
    else:
        with tarfile.open(path, "r|*") as source:
            for entry in source:
                if entry.isfile():
                    with source.extractfile(entry) as stream:
                        yield from store(entry.name, stream)


def _counts(matrix, cells, genes, metadata=None):
    if cells is None or genes is None:
        raise ValueError("Count matrix requires gene names and cell barcodes.")
    cells = pd.Index(np.asarray(cells, dtype=str))
    genes = pd.Index(np.asarray(genes, dtype=str))
    for labels in (cells, genes):
        if not len(labels) or not labels.is_unique or labels.str.contains(r"^\s*$|[\t\n\r]").any():
            raise ValueError("Gene and barcode identifiers must be unique and nonempty.")
    if matrix.shape != (len(cells), len(genes)):
        raise ValueError("Count dimensions do not match the barcodes and features.")
    counts = sparse.csr_matrix(matrix)
    counts.check_format(full_check=True)
    if not np.isfinite(counts.data).all() or np.any(counts.data < 0):
        raise ValueError("Non-finite or negative counts.")
    if metadata is None:
        metadata = pd.DataFrame(index=cells)
    else:
        metadata = metadata.copy()
        metadata.index = metadata.index.astype(str)
        if not metadata.index.is_unique or not cells.isin(metadata.index).all():
            raise ValueError("Cell metadata cannot be matched to the count matrix.")
        metadata = metadata.loc[cells].copy()
        # R factors and nullable strings can reject missing-value replacement
        # and fail H5AD serialization. Materialize their original text labels.
        metadata.columns = list(map(str, metadata.columns))
        for key in metadata.select_dtypes(include=["category", "string"]).columns:
            metadata[key] = metadata[key].astype(object).fillna("").astype(str)
    return ad.AnnData(counts, obs=metadata, var=pd.DataFrame(index=genes))


def _tenx(matrix, barcodes, ids, symbols, types=None):
    features = pd.DataFrame({"id": ids, "symbol": symbols})
    if types is not None:
        keep = np.asarray(types) == "Gene Expression"
        if not keep.any():
            raise ValueError("No Gene Expression features in this library.")
        features = features.loc[keep]
        matrix = matrix[:, keep]
    genes = features.symbol.mask(features.symbol.duplicated(keep=False) | features.symbol.eq(""), features.id)
    data = _counts(matrix, barcodes, genes)
    data.var["gene_ids"] = features.id.to_numpy()
    return data


def _mtx(path):
    # Match each matrix to its own prefix before considering a shared gene file.
    stem = re.sub(r"(?:matrix|counts)?\.mtx(?:\.gz)?$", "", path.name, flags=re.I)
    prefix = stem.casefold().rstrip("_-.")
    adjacent = [f for f in path.parent.iterdir() if f.is_file()]

    def sidecar(kind):
        options = {}
        for file in adjacent:
            match = SIDECAR.search(file.name)
            if match and match[1].lower().rstrip("s") in kind:
                key = file.name[:match.start()].casefold().rstrip("_-.")
                options.setdefault(key, []).append(file)
        matches = options.get(prefix, [])
        if not matches and prefix:
            shared = options.get("", [])
            if kind == {"feature", "gene"} or sum(bool(MATRIX.search(f.name)) for f in adjacent) == 1:
                matches = shared
        if len(matches) != 1:
            raise ValueError(f"{path.name}: missing or ambiguous {'/'.join(sorted(kind))} table.")
        return pd.read_csv(matches[0], sep="\t", header=None, dtype=str, keep_default_na=False)

    features = sidecar({"feature", "gene"})
    cells = sidecar({"barcode"})
    matrix = sparse.csr_matrix(io.mmread(path).T)
    return _tenx(matrix, cells[0], features[0], features.get(1, features[0]), features.get(2))


def _h5(path):
    with h5py.File(path, "r") as file:
        # Only read embedded datasets. Reject references to files on the worker.
        def check(name, link):
            if not isinstance(link, h5py.HardLink):
                raise ValueError(f"External or symbolic HDF5 link: {name}")
            entry = file[name]
            if isinstance(entry, h5py.Dataset) and (entry.is_virtual or entry.external):
                raise ValueError("External HDF5 data are unsupported.")

        file.visititems_links(check)
        if {"obs", "var"}.issubset(file):
            counts = file.get("layers/counts", file.get("X"))
            if counts is None:
                raise ValueError("H5AD has neither layers/counts nor X.")
            obs = ad.io.read_elem(file["obs"])
            var = ad.io.read_elem(file["var"])
            return _counts(ad.io.read_elem(counts), obs.index, var.index, obs)

        # Cell Ranger 3+ stores /matrix; older files have one group per genome.
        groups = [v for v in file.values() if isinstance(v, h5py.Group)
                  and {"data", "indices", "indptr", "shape", "barcodes"}.issubset(v)]
        if len(groups) != 1:
            raise ValueError("Expected one 10x genome or an AnnData HDF5 count file.")
        group = groups[0]
        matrix = sparse.csr_matrix((group["data"][:], group["indices"][:], group["indptr"][:]),
                                   shape=tuple(map(int, group["shape"][:][::-1])))
        matrix.check_format(full_check=True)
        barcodes = group["barcodes"].asstr()[:]
        if "features" in group:
            features = group["features"]
            types = features["feature_type"].asstr()[:] if "feature_type" in features else None
            return _tenx(matrix, barcodes, features["id"].asstr()[:], features["name"].asstr()[:], types)
        return _tenx(matrix, barcodes, group["genes"].asstr()[:], group["gene_names"].asstr()[:])


def _r_matrix(obj, metadata=None, genes=None, cells=None):
    """R matrices have genes on rows. Keep original identifiers when available."""
    if hasattr(obj, "Dim") and hasattr(obj, "p") and hasattr(obj, "i"):
        matrix = sparse.csr_matrix((obj.x, obj.i, obj.p), shape=tuple(map(int, obj.Dim[::-1])))
        matrix.check_format(full_check=True)
        rows, cols = obj.Dimnames
        genes = rows if rows is not None else genes
        cells = cols if cols is not None else cells
    elif isinstance(obj, pd.DataFrame):
        matrix = obj.to_numpy(dtype=float).T
        genes, cells = obj.index, obj.columns
    elif getattr(obj, "ndim", None) == 2:
        matrix = np.asarray(obj).T
        if hasattr(obj, "coords"):
            rows, cols = obj.dims
            if rows in obj.coords:
                genes = obj.coords[rows].values
            if cols in obj.coords:
                cells = obj.coords[cols].values
    else:
        raise ValueError("Expected an R count matrix or a dgCMatrix with dimnames.")
    return _counts(matrix, cells, genes, metadata)


def _rds(path):
    # Parse serialized values in Python. Never start R, load packages named in
    # a submission or dispatch code associated with serialized classes.
    import rdata

    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Missing constructor for R class.*")
        obj = rdata.read_rds(path)
    if isinstance(obj, dict):
        return _r_matrix(obj.get("counts"), obj.get("meta.data", obj.get("metadata")))
    if hasattr(obj, "colData"):
        meta = pd.DataFrame(obj.colData.listData, index=obj.colData.rownames)
        parts = getattr(getattr(obj, "rowRanges", None), "partitioning", None)
        genes = getattr(parts, "NAMES", None)
        return _r_matrix(obj.assays.data.listData.get("counts"), meta, genes, meta.index)
    if not hasattr(obj, "assays"):
        return _r_matrix(obj)
    if "RNA" not in obj.assays:
        raise ValueError("Seurat object lacks the raw RNA assay.")
    assay = obj.assays["RNA"]
    meta = getattr(obj, "meta.data", None)
    if hasattr(assay, "counts"):
        return _r_matrix(assay.counts, meta)

    # Seurat v5 stores dimnames separately in per-layer membership maps.
    def members(names, layer):
        rows, cols = names.dims
        mask = names.sel({cols: layer}).values.astype(bool)
        return names.coords[rows].values[mask]

    layers = []
    for key, matrix in assay.layers.items():
        if key == "counts" or key.startswith("counts."):
            layers.append(_r_matrix(matrix, meta, members(assay.features, key), members(assay.cells, key)))
    if not layers:
        raise ValueError("Seurat RNA assay has no counts layer.")
    data = ad.concat(layers, join="inner")
    if not data.obs_names.is_unique or not data.n_vars:
        raise ValueError("RNA count layers have overlapping cells or no common features.")
    return data


def read_matrix(path: Path) -> ad.AnnData:
    path = Path(path)
    name = path.name.lower()
    if name.endswith((".mtx", ".mtx.gz")):
        return _mtx(path)
    if name.endswith((".rds", ".rds.gz")):
        return _rds(path)
    if name.endswith((".h5", ".hdf5", ".h5ad")):
        return _h5(path)
    if name.endswith((".h5.gz", ".hdf5.gz", ".h5ad.gz")):
        with tempfile.TemporaryDirectory() as folder, gzip.open(path) as source:
            plain = Path(folder) / path.stem
            _copy(source, plain, [12 * 1024 ** 3])
            return _h5(plain)
    raise ValueError(f"Unsupported matrix: {path.name}")


def read_bundle(paths: Iterable[Path]) -> Iterator[tuple[str, ad.AnnData]]:
    """Yield each library with the original path for GEO accession matching."""
    seen = set()
    for item in paths:
        path = Path(item)
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp) if ARCHIVE.search(path.name) else path.parent
            if path.is_dir():
                base, entries = path, path.rglob("*")
            elif ARCHIVE.search(path.name):
                entries = list(_unpack(path, base, [12 * 1024 ** 3]))
            else:
                entries = [path]
            for entry in entries:
                if not entry.is_file() or not MATRIX.search(entry.name):
                    continue
                origin = entry.relative_to(base).as_posix()
                if ARCHIVE.search(path.name):
                    origin = path.name + "/" + origin
                if origin in seen:
                    raise ValueError(f"Duplicate library name: {origin}.")
                seen.add(origin)
                yield origin, read_matrix(entry)
    if not seen:
        raise ValueError("No 10x, HDF5, or RDS count matrix in the submission.")
