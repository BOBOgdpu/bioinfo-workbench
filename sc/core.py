"""Two-group scRNA-seq preprocessing and donor-level inference.

Examples:
  python core.py --counts GSE96583/counts.h5ad --reference CTRL --test STIM --out results
  python core.py --counts counts.tsv.gz --meta meta.tsv --reference A --test B --out results
"""
import argparse
import csv
import gzip
from importlib.metadata import version
import json
import os
from pathlib import Path
import subprocess
import tempfile
import warnings

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(key, "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")

import anndata as ad
import numpy as np
import pandas as pd
from scipy import io, sparse, stats


def save(frame, path):
    frame.to_csv(path, sep="\t", index=False, float_format="%.8g", encoding="utf-8")


def from_tsv(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig") as src:
        cells = next(csv.reader(src, delimiter="\t"))[1:]
    if not cells or len(set(cells)) != len(cells):
        raise ValueError("Cell IDs must be unique.")
    blocks, features = [], []
    chunksize = max(1, 2000000 // len(cells))
    for block in pd.read_csv(path, sep="\t", index_col=0, chunksize=chunksize, keep_default_na=False):
        blocks.append(sparse.csr_matrix(block.to_numpy(dtype=np.float64)))
        features.extend(block.index.astype(str))
    return ad.AnnData(sparse.vstack(blocks).T.tocsr(), obs=pd.DataFrame(index=cells),
                      var=pd.DataFrame(index=features))


def resolve(dirpath, *names):
    for name in names:
        for ext in ["", ".gz"]:
            if (dirpath / (name + ext)).is_file():
                return dirpath / (name + ext)
    raise FileNotFoundError(f"Missing {names} under {dirpath}")


def from_mtx(path):
    folder = path if path.is_dir() else path.parent
    matrix = resolve(folder, "matrix.mtx", "counts.mtx") if path.is_dir() else path
    features = pd.read_csv(resolve(folder, "features.tsv", "genes.tsv"), header=None, sep="\t",
                           dtype=str, keep_default_na=False)
    barcodes = pd.read_csv(resolve(folder, "barcodes.tsv"), header=None, sep="\t",
                           dtype=str, keep_default_na=False)
    counts = io.mmread(matrix).T.tocsr()
    if features.shape[1] >= 3:
        use = features[2].eq("Gene Expression").to_numpy()
        features = features.loc[use]
        counts = counts[:, use]
    names = features[0] if features.shape[1] == 1 else features[1]
    names = names.mask(names.duplicated(keep=False) | names.eq(""), features[0])
    return ad.AnnData(counts, obs=pd.DataFrame(index=barcodes[0].tolist()),
                      var=pd.DataFrame(index=names.tolist()))


def read_data(path, meta):
    if path.suffix.lower() == ".h5ad":
        data = ad.read_h5ad(path)
        # Discard embeddings and graph state from an earlier analysis.
        obj = ad.AnnData(data.layers.get("counts", data.X), obs=data.obs.copy(),
                         var=pd.DataFrame(index=data.var_names))
    elif path.is_dir() or path.name.endswith((".mtx", ".mtx.gz")):
        obj = from_mtx(path)
    else:
        obj = from_tsv(path)
    for ids in [obj.obs_names, obj.var_names]:
        if not ids.is_unique or ids.str.contains(r"^\s*$|[\t\n\r]").any():
            raise ValueError("Cell and gene names must be nonempty and unique.")
    if meta:
        frame = pd.read_csv(meta, sep="\t", dtype=str, keep_default_na=False).set_index("cell")
        if not frame.index.is_unique or set(obj.obs_names) != set(frame.index):
            raise ValueError("Metadata must contain one entry per matrix barcode.")
        obj.obs = frame.loc[obj.obs_names.tolist()].copy()
    if "cell" in obj.obs:
        if not obj.obs_names.equals(pd.Index(obj.obs["cell"].astype(str))):
            raise ValueError("H5AD obs_names and the cell column differ. Supply matching --meta cell IDs.")
        del obj.obs["cell"]
    obj.obs.index.name = "cell"
    for column in ["sample", "donor", "group"]:
        if column not in obj.obs or obj.obs[column].isna().any():
            raise ValueError(f"Missing {column} in metadata.")
        obj.obs[column] = obj.obs[column].astype(str).str.strip()
        if obj.obs[column].str.contains(r"^$|[\t\n\r]").any():
            raise ValueError(f"Invalid {column} in metadata.")
    if (obj.obs.groupby("sample")[["donor", "group"]].nunique() > 1).any().any():
        raise ValueError("Sample IDs must map to a single group and donor.")
    if "cell_type" in obj.obs:
        labels = obj.obs["cell_type"].astype("string").fillna("").str.strip()
        if labels.str.contains(r"[\t\n\r]").any():
            raise ValueError("Invalid cell_type in metadata.")
        if labels.eq("").all():
            del obj.obs["cell_type"]
        else:
            obj.obs["cell_type"] = labels.replace("", "Unassigned").astype(str)
    if obj.X is None:
        raise ValueError("Missing raw counts. Provide X or a counts layer in the H5AD file.")
    matrix = sparse.csr_matrix(obj.X)
    matrix.eliminate_zeros()
    values = matrix.data
    expected = "count_kind" in obj.obs and obj.obs.count_kind.eq("rsem_expected").all()
    if not np.isfinite(values).all() or np.any(values < 0) or (not expected and np.any(values != np.floor(values))):
        raise ValueError("Nonnegative integer counts required. Supply a counts layer or a raw matrix.")
    if np.any(values > np.iinfo(np.int32).max):
        raise ValueError("Counts exceed the supported range.")
    obj.X = matrix.astype(np.float64 if expected else np.int32)
    return obj


def quality_control(obj, params):
    obs = obj.obs
    if params.reference == params.test or set(obs.group) != {params.reference, params.test}:
        raise ValueError("Select exactly two distinct groups matching the metadata.")
    obs["counts"] = obj.X.sum(axis=1).A1
    obs["genes"] = obj.X.getnnz(axis=1)
    mt = obj.var_names.str.upper().str.startswith(("MT-", "MT."))
    obs["mito"] = np.nan
    accept = obs.genes.gt(params.min_genes) & obs.counts.between(params.min_counts, params.max_counts)
    if mt.any() and obj.X[:, mt].nnz > 0:
        obs["mito"] = 100 * obj.X[:, mt].sum(axis=1).A1 / obs.counts.clip(lower=1)
        accept &= obs.mito.lt(params.max_mito)
    else:
        warnings.warn("No measured MT- or MT. counts. Mitochondrial filter skipped.")
    obs["passed"] = accept
    qc = obs.groupby(["sample", "donor", "group"], observed=True).agg(
        input=("genes", "size"), retained=("passed", "sum"), median_genes=("genes", "median"),
        median_counts=("counts", "median"), median_mito=("mito", "median")).reset_index()
    del obs["passed"]
    if qc.retained.eq(0).any():
        raise ValueError("At least one sample lost all its cells. Review quality thresholds.")
    if accept.sum() < 30:
        raise ValueError("Fewer than 30 cells after QC. Clustering and inference stopped.")
    return obj[accept, :].copy(), qc


def write_extra_droplets(raw_dir, obj, positions, work):
    """Verify that the raw library is the same capture before estimating its ambient profile."""
    data = from_mtx(raw_dir)
    if not data.obs_names.is_unique or not data.var_names.is_unique:
        raise ValueError(f"{raw_dir}: raw droplet or feature IDs are not unique.")
    if set(data.var_names) != set(obj.var_names):
        raise ValueError(f"{raw_dir}: raw and filtered matrices must contain the same genes.")
    sample = obj.obs.iloc[positions]
    ids = pd.Index(sample["raw_barcode"]) if "raw_barcode" in sample else sample.index
    if not ids.is_unique or not ids.isin(data.obs_names).all():
        raise ValueError(f"{raw_dir}: map cell IDs to unique raw barcodes using raw_barcode.")
    if not data.var_names.equals(obj.var_names):
        data = data[:, obj.var_names].copy()
    values = data.X.data
    if not np.isfinite(values).all() or np.any(values < 0) or np.any(values != np.floor(values)):
        raise ValueError(f"{raw_dir}: raw droplet counts must be nonnegative integers.")
    if (data.X[data.obs_names.get_indexer(ids)] != obj.X[positions]).nnz:
        raise ValueError(f"{raw_dir}: barcode-matched counts differ from the filtered input.")
    extra = data.X[~data.obs_names.isin(ids)]
    totals = extra.sum(axis=1).A1
    if not ((totals > 0) & (totals < 100)).any():
        raise ValueError(f"{raw_dir}: SoupX needs extra low-UMI droplets in an unfiltered matrix.")
    io.mmwrite(work / "extra.mtx", extra.T)


def cleanup(obj, qc, params, out):
    """Process captures separately; a pooled library may contain multiple donors."""
    library_col = "library" if "library" in obj.obs else "sample"
    libraries = obj.obs[library_col]
    if libraries.isna().any() or libraries.astype(str).str.strip().eq("").any():
        raise ValueError(f"Every cell needs a nonempty {library_col} for cleanup.")
    corrected = []
    calls = []
    for lib, positions in obj.obs.groupby(library_col, observed=True).indices.items():
        print(f"Capture cleanup: {lib} ({len(positions)} cells)", flush=True)
        if params.doublets == "scrublet":
            if params.soup:
                raise ValueError("Choose an R doublet method when using SoupX.")
            import scanpy as sc
            part = obj[positions].copy()
            if len(positions) < 50:
                raise ValueError(f"{lib} has too few cells for reliable automatic doublet detection")
            # Keep the decomposition sparse even for high-depth libraries.
            sc.pp.scrublet(part, mean_center=False, use_approx_neighbors=False, expected_doublet_rate=params.doublet_rate,
                           random_state=params.seed, n_prin_comps=min(30, len(positions)//5))
            calls.append(pd.DataFrame({"doublet_score": part.obs.doublet_score.to_numpy(),
                                       "doublet_call": np.where(part.obs.predicted_doublet, "doublet", "singlet")},
                                      index=positions))
            del part
            import gc
            gc.collect()
            continue
        with tempfile.TemporaryDirectory(dir=out) as folder:
            work = Path(folder)
            io.mmwrite(work / "filtered.mtx", obj.X[positions].T)
            if params.soup:
                root = params.soup.resolve()
                raw = root
                if libraries.nunique() > 1:
                    raw = (root / str(lib)).resolve()
                    if raw.parent != root:
                        raise ValueError("Invalid library directory for SoupX.")
                write_extra_droplets(raw, obj, positions, work)
            subprocess.run(["Rscript", str(Path(__file__).with_name("cleanup.R")), str(work),
                            params.doublets, str(params.doublet_rate), str(params.pk), str(params.seed)],
                           check=True)
            info = pd.read_csv(work / "calls.tsv", sep="\t")
            if not np.array_equal(info.pop("position"), np.arange(1, len(positions) + 1)):
                raise ValueError(f"{lib}: cleanup output does not match the input cell order.")
            info.index = positions
            calls.append(info)
            if params.soup:
                corrected.append(io.mmread(work / "adjusted.mtx").T.tocsr().astype(np.int32))
    ordered = pd.concat(calls)
    if params.soup:
        obj.X = sparse.vstack(corrected, format="csr")[np.argsort(ordered.index)]
        obj.X.eliminate_zeros()
        obj.obs["corrected_counts"] = obj.X.sum(axis=1).A1
    ordered = ordered.loc[np.arange(obj.n_obs)]
    report = obj.obs[["sample", "donor", "group"]].copy()
    report["library"] = libraries
    for key in ordered:
        report[key] = ordered[key].to_numpy()
    save(report.reset_index(), out / "cleanup.tsv")
    retained = report.doublet_call.ne("doublet")
    qc["pass_qc"] = qc.retained
    qc["retained"] = qc["sample"].map(retained.groupby(obj.obs["sample"], observed=True).sum())
    qc["doublets_removed"] = qc.pass_qc - qc.retained
    if qc.retained.eq(0).any() or retained.sum() < 30:
        raise ValueError("A sample lost all its cells or <30 cells remain after doublet removal.")
    return obj[retained, :].copy()


def composition(obs, ref, test):
    matrix = obs.groupby(["sample", "donor", "group", "cell_type"], observed=True).size().unstack(fill_value=0)
    out = matrix.stack().rename("n").reset_index()
    out["fraction"] = out.n / out.groupby("sample", observed=True).n.transform("sum")
    pooled = matrix.groupby(level=["donor", "group"], observed=True).sum()
    fractions = pooled.div(pooled.sum(axis=1), axis=0)
    left, right = fractions.xs(ref, level="group"), fractions.xs(test, level="group")
    paired = left.index.intersection(right.index)
    if len(paired):
        left, right = left.loc[paired], right.loc[paired]
    tests = []
    for label in matrix.columns:
        a, b = left[label].to_numpy(), right[label].to_numpy()
        p = np.nan
        method = "insufficient donors"
        if min(len(a), len(b)) >= 3:
            if len(paired):
                method = "paired Wilcoxon"
                p = 1.0 if np.array_equal(a, b) else stats.wilcoxon(b, a, alternative="two-sided").pvalue
            else:
                method = "Mann-Whitney"
                p = stats.mannwhitneyu(b, a, alternative="two-sided").pvalue
        tests.append(dict(cell_type=label, delta=b.mean()-a.mean(), p=p, method=method,
                          reference_n=len(a), test_n=len(b), reference_mean=a.mean(), test_mean=b.mean()))
    result = pd.DataFrame(tests)
    valid = result.p.notna()
    result["padj"] = np.nan
    if valid.any():
        result.loc[valid, "padj"] = stats.false_discovery_control(result.loc[valid, "p"])
    return out, result.sort_values("p")


def differential(raw, obs, genes, params):
    """Sum raw UMIs per sample and type, then pool technical replicates per donor-condition."""
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    sample_codes, ids = pd.factorize(pd.MultiIndex.from_frame(obs[["sample", "donor", "group", "cell_type"]]))
    design = pd.DataFrame(ids.tolist(), columns=["sample", "donor", "group", "cell_type"])
    sample_sum = sparse.csr_matrix((np.ones(len(obs), dtype=np.int64),
                                    (sample_codes, np.arange(len(obs)))))
    design["cells"] = sample_sum.sum(axis=1).A1
    counts = sample_sum @ raw
    paired_cohort = obs.groupby("donor", observed=True).group.nunique().gt(1).any()
    columns = ["cell_type", "gene", "log2FC", "p", "padj", "lfcSE", "baseMean"]
    results, logs = [], []
    for label, rows in design.groupby("cell_type"):
        if label == "Unassigned":
            continue
        print(f"PyDESeq2: {label}", flush=True)
        agg = []
        values = []
        for (person, group), portion in rows.groupby(["donor", "group"]):
            if portion.cells.sum() < params.min_cells:
                continue
            agg.append({"subject": person, "condition": "ref" if group == params.reference else "test"})
            values.append(counts[portion.index].sum(axis=0).A1)
        frame = pd.DataFrame(agg, columns=["subject", "condition"])
        frame.index = ["P" + str(i) for i in range(len(frame))]
        use = pd.Series(True, index=frame.index)
        if paired_cohort:
            use = frame.subject.duplicated(keep=False)
        frame = frame.loc[use]
        test_n = int(frame.condition.eq("test").sum())
        ref_n = len(frame) - test_n
        formula = "~ subject + condition" if paired_cohort else "~ condition"
        log = dict(cell_type=label, formula=formula, reference_n=ref_n, test_n=test_n,
                   min_cells=params.min_cells, eligible=0, tested=0, significant=0)
        logs.append(log)
        if min(test_n, ref_n) < 3:
            log["status"] = "insufficient biological replicates"
            continue
        y = pd.DataFrame(np.stack(values)[use], index=frame.index, columns=genes)
        if "count_kind" in obs and obs.count_kind.eq("rsem_expected").all():
            y = y.round().astype(np.int64)
            log["rounding"] = "RSEM expected counts rounded once after donor-level aggregation"
        y = y.loc[:, (y >= 10).sum(axis=0) >= 3]
        log["eligible"] = y.shape[1]
        if y.shape[1] < 10 or y.sum(axis=1).eq(0).any():
            log["status"] = "insufficient expressed genes"
            continue
        try:
            dds = DeseqDataSet(counts=y, metadata=frame, design=formula,
                               size_factors_fit_type="poscounts", n_cpus=params.cpus, quiet=True)
            dds.deseq2()
            fit = DeseqStats(dds, contrast=["condition", "test", "ref"], alpha=0.05,
                             independent_filter=False, n_cpus=params.cpus, quiet=True)
            fit.summary()
            table = fit.results_df.rename(columns={"log2FoldChange": "log2FC", "pvalue": "p"})
            table["cell_type"] = label
            table["gene"] = table.index
            table = table[columns].sort_values(["padj", "p"])
            log.update(status="completed", tested=int(table.p.notna().sum()),
                       significant=int(table.padj.lt(.05).sum()))
            results.append(table)
        except (ValueError, FloatingPointError, RuntimeError, np.linalg.LinAlgError) as error:
            log["status"] = f"{type(error).__name__}: {error}"
            warnings.warn(f"{label} DE failed: {error}")
        print(log, flush=True)
    table = pd.concat(results, ignore_index=True) if results else pd.DataFrame(columns=columns)
    return table, pd.DataFrame(logs)


def cluster_and_embed(obj, params):
    import scanpy as sc

    obj.layers["counts"] = obj.X
    obj.X = obj.X.astype(np.float32)
    sc.pp.normalize_total(obj, target_sum=10000)
    sc.pp.log1p(obj)
    keep = obj.layers["counts"].getnnz(axis=0) >= 3
    if keep.sum() < 5:
        raise ValueError("Too few expressed genes for clustering.")
    variable = ad.AnnData(obj.X[:, keep], var=pd.DataFrame(index=obj.var_names[keep]))
    print("Selecting variable genes", flush=True)
    sc.pp.highly_variable_genes(variable, n_top_genes=min(params.hvg, int(keep.sum())), flavor="seurat")
    # Resolve tied dispersions consistently, keeping the requested maximum.
    ranked = variable.var.dispersions_norm.dropna().sort_values(ascending=False, kind="stable")
    selected = ranked.index[:params.hvg]
    if len(selected) < 3:
        raise ValueError("Fewer than three eligible high-variance genes.")
    obj.var["highly_variable"] = obj.var_names.isin(selected)
    del variable
    n_pc = min(params.pcs, obj.n_obs - 1, len(selected) - 1)
    print("PCA", flush=True)
    sc.pp.pca(obj, n_comps=n_pc, mask_var="highly_variable", zero_center=True,
              svd_solver="arpack", random_state=params.seed)
    representation = "X_pca"
    key = params.harmonize
    info = {"hvg": len(selected), "pcs": n_pc, "harmonized": "none"}
    if key == "auto":
        key = "batch" if "batch" in obj.obs else "donor"
    if key != "none":
        if key not in obj.obs or obj.obs[key].isna().any():
            raise ValueError(f"{key} must have nonmissing labels to use Harmony.")
        tab = pd.crosstab(obj.obs[key], obj.obs.group)
        if len(tab) > 1 and (tab.gt(0).all(axis=1)).sum() >= 2:
            import harmonypy as hm
            obj.obs[key] = obj.obs[key].astype(str)
            fit = hm.run_harmony(obj.obsm["X_pca"], obj.obs, key, random_state=params.seed,
                                 nclust=min(100, max(2, round(obj.n_obs / 30))))
            representation = "X_pca_harmony"
            obj.obsm[representation] = fit.Z_corr.T
            info["harmonized"] = key
        elif len(tab) > 1:
            info["harmony_skipped"] = f"{key} does not cross both groups in at least two blocks."
            warnings.warn(info["harmony_skipped"])
    print("Embedding", info, flush=True)
    sc.pp.neighbors(obj, n_neighbors=15, use_rep=representation, random_state=params.seed,
                    transformer="sklearn")
    print("UMAP", flush=True)
    sc.tl.umap(obj, random_state=params.seed)
    print("Leiden", flush=True)
    sc.tl.leiden(obj, resolution=params.resolution, random_state=params.seed, key_added="cluster",
                 flavor="igraph", n_iterations=2, directed=False)
    obs = obj.obs
    obs["UMAP1"], obs["UMAP2"] = obj.obsm["X_umap"].T
    if "cell_type" not in obs:
        obs["cell_type"] = "Cluster " + obs.cluster.astype(str)
        info["cell_type"] = "cluster only"
    else:
        info["cell_type"] = "metadata"
    info["clusters"] = obs.cluster.nunique()
    return info


def cluster_markers(obj):
    import scanpy as sc

    columns = ["cluster", "gene", "log2FC", "p", "padj", "pct", "pct_rest"]
    counts = obj.obs.cluster.value_counts()
    eligible = counts[counts >= 3].index
    if len(counts) < 2 or not len(eligible):
        return pd.DataFrame(columns=columns)
    # Restrict the test to genes detected in at least a quarter of one
    # eligible cluster. Marker P values describe clusters, not donor effects.
    seen = np.zeros(obj.n_vars, dtype=bool)
    for cluster in eligible:
        subset = obj.X[obj.obs.cluster.eq(cluster).to_numpy()]
        seen |= subset.getnnz(axis=0) >= subset.shape[0] * .25
    if not seen.any():
        return pd.DataFrame(columns=columns)
    expr = ad.AnnData(obj.X[:, seen], obs=obj.obs[["cluster"]].copy(),
                      var=pd.DataFrame(index=obj.var_names[seen]))
    sc.tl.rank_genes_groups(expr, groupby="cluster", groups=list(eligible), reference="rest",
                            method="wilcoxon", use_raw=False, pts=True, tie_correct=True)
    markers = sc.get.rank_genes_groups_df(expr, group=None)
    markers = markers.rename(columns={"group": "cluster", "names": "gene",
                                      "logfoldchanges": "log2FC", "pvals": "p",
                                      "pvals_adj": "padj", "pct_nz_group": "pct",
                                      "pct_nz_reference": "pct_rest"})
    keep = markers.log2FC.ge(.25) & markers.pct.ge(.25)
    return markers.loc[keep, columns].sort_values(["cluster", "padj", "log2FC"],
                                                   ascending=[True, True, False])


def lineage_panel(expression, cells, features):
    """Check selected PBMC markers against the deposited batch-2 labels."""
    genes_by_type = {
        "CD4 T cells": ["TRAT1", "LEF1"],
        "CD8 T cells": ["CD8A", "CD8B"],
        "NK cells": ["GNLY", "KLRD1"],
        "B cells": ["MS4A1", "CD79B"],
        "CD14+ Monocytes": ["S100A8", "S100A9"],
        "FCGR3A+ Monocytes": ["FCGR3A", "MS4A7"],
        "Dendritic cells": ["FCER1A", "CLEC10A"],
        "Megakaryocytes": ["PPBP", "PF4"],
    }
    genes = [g for panel in genes_by_type.values() for g in panel if g in features]
    selected = expression[:, features.get_indexer(genes)]
    rows = []
    for condition in ["All", "CTRL", "STIM"]:
        use = (cells.group == condition) | (condition == "All")
        subsets = {t: selected[(use & (cells.cell_type == t)).to_numpy()] for t in genes_by_type}
        means = {t: np.asarray(x.mean(axis=0)).ravel() for t, x in subsets.items() if x.shape[0]}
        for t, x in subsets.items():
            if not x.shape[0]:
                continue
            for j, gene in enumerate(genes):
                lineage = next(k for k, panel in genes_by_type.items() if gene in panel)
                other = max((v[j] for k, v in means.items() if k != lineage), default=np.nan)
                ratio = means[lineage][j] / other if lineage in means and other > 0 else np.nan
                rows.append([condition, lineage, t, gene, x.shape[0], means[t][j],
                             x[:, j].count_nonzero() / x.shape[0], ratio])
    return pd.DataFrame(rows, columns=["condition", "lineage", "cell_type", "gene", "n",
                                      "mean", "pct", "target_vs_next"])


def marker_expression(obj, markers, extra_path=None):
    """Cluster dot-plot data from the same log1p(CP10K) matrix used for markers."""
    clusters = obj.obs.cluster.astype(str)
    labels = sorted(clusters.unique(), key=int)
    chosen = []
    nuisance = markers.gene.str.match(r"^(?:ENS[A-Z]*G\d+|MT-|RP[SL]\d|RPLP\d)", case=False)
    significant = markers.loc[markers.padj.lt(.05) & ~nuisance].copy()
    significant["specificity"] = significant.pct - significant.pct_rest
    for label in labels:
        rows = significant.loc[significant.cluster.astype(str).eq(label) & significant.specificity.ge(.15)]
        ranked = rows.sort_values(["specificity", "log2FC", "padj", "gene"],
                                  ascending=[False, False, True, True])
        chosen.extend(ranked.gene.head(3))
    if extra_path:
        lines = Path(extra_path).read_text(encoding="utf-8-sig").splitlines()
        extra = [s.strip() for s in lines if s.strip() and not s.lstrip().startswith("#")]
        missing = [g for g in extra if g not in obj.var_names]
        if missing:
            warnings.warn(f"Marker IDs absent from the matrix: {', '.join(missing)}")
        chosen = [g for g in extra if g in obj.var_names] + chosen
    genes = list(dict.fromkeys(chosen))
    if not genes:
        return pd.DataFrame(columns=["cluster", "gene", "mean", "pct"])
    expr = obj.X[:, obj.var_names.get_indexer(genes)]
    blocks = []
    for label in labels:
        subset = expr[clusters.eq(label).to_numpy()]
        blocks.append(pd.DataFrame({"cluster": label, "gene": genes,
                                    "mean": np.asarray(subset.mean(axis=0)).ravel(),
                                    "pct": subset.getnnz(axis=0) / subset.shape[0]}))
    return pd.concat(blocks, ignore_index=True)


def feature_map(obj, expression, out, extra_path=None):
    """Sparse log-normalized values indexed by row of cells.tsv for the marker overlay."""
    extra = Path(extra_path).read_text(encoding="utf-8-sig").splitlines() if extra_path else []
    genes = list(dict.fromkeys([x.strip() for x in extra if x.strip() in obj.var_names]
                              + expression.gene.tolist()))[:60]
    values = {}
    for gene in genes:
        column = obj.X[:, obj.var_names.get_loc(gene)].tocoo()
        values[gene] = [column.row.tolist(), np.round(column.data.astype(float), 4).tolist()]
    (out / "marker_map.json").write_text(json.dumps(values, separators=(",", ":")), encoding="utf-8")


def write_pca(out, obj):
    coordinates = obj.obsm["X_pca"][:, :2]
    frame = pd.DataFrame(coordinates, columns=["PC1", "PC2"])
    frame.insert(0, "cell", obj.obs_names)
    save(frame, out / "pca.tsv")


def write_embedding(out, obj):
    write_pca(out, obj)
    columns = ["sample", "donor", "group", "cell_type", "cluster", "UMAP1", "UMAP2", "counts", "genes", "mito"]
    extra = [c for c in obj.obs if c not in columns]
    save(obj.obs[columns + extra].reset_index(), out / "cells.tsv")
    obj.write_h5ad(out / "cells.h5ad", compression="gzip")


def analyze(params, out):
    obj = read_data(params.counts, params.meta)
    source = params.counts.parent / "source.json"
    if source.is_file():
        (out / "source.json").write_bytes(source.read_bytes())
    print(f"Input: {obj.n_obs} cells × {obj.n_vars} features", flush=True)
    obj, qc = quality_control(obj, params)
    print(f"After QC: {obj.n_obs} cells", flush=True)
    if params.soup or params.doublets != "none":
        obj = cleanup(obj, qc, params, out)
        print(f"After library cleanup: {obj.n_obs} cells", flush=True)
    save(qc, out / "qc.tsv")
    info = cluster_and_embed(obj, params)
    info.update(doublets=params.doublets, ambient_correction="SoupX" if params.soup else "none")
    if params.doublets == "DoubletFinder":
        info.update(doublet_rate=params.doublet_rate, pK=params.pk, pN=0.25)
    write_embedding(out, obj)
    io.mmwrite(out / "counts.mtx", obj.layers["counts"].T)
    pd.Series(obj.var_names).to_csv(out / "genes.tsv", sep="\t", header=False, index=False)
    pd.Series(obj.obs_names).to_csv(out / "barcodes.tsv", sep="\t", header=False, index=False)
    print("Finding positive cluster markers", flush=True)
    markers = cluster_markers(obj)
    save(markers, out / "markers.tsv")
    expression = marker_expression(obj, markers, params.marker_genes)
    save(expression, out / "marker_expression.tsv")
    if (out / "source.json").exists() and json.loads((out / "source.json").read_text()).get("annotations") == "GSE96583_batch2.total.tsne.df.tsv.gz":
        save(lineage_panel(obj.X, obj.obs, obj.var_names), out / "lineage_panel.tsv")
    feature_map(obj, expression, out, params.marker_genes)
    info["marker_genes"] = expression.gene.nunique()
    numbers, tests = composition(obj.obs, params.reference, params.test)
    save(numbers, out / "composition.tsv")
    save(tests, out / "composition_tests.tsv")
    raw, obs, genes = obj.layers["counts"], obj.obs, obj.var_names
    del obj
    if params.defer_clusters and info["cell_type"] == "cluster only":
        results = pd.DataFrame(columns=["cell_type", "gene", "log2FC", "p", "padj", "lfcSE", "baseMean"])
        logs = pd.DataFrame(columns=["cell_type", "status"])
    else:
        results, logs = differential(raw, obs, genes, params)
    save(results, out / "de.tsv")
    save(logs, out / "de_audit.tsv")
    write_audit(out, info, obs, genes, params)


def write_audit(out, info, obs, genes, params):
    count_type = "SoupX-adjusted integer" if info.get("ambient_correction") == "SoupX" else "Raw"
    if "count_kind" in obs and obs.count_kind.eq("rsem_expected").all():
        info["count_kind"] = "rsem_expected"
        count_type = "RSEM expected (rounded once after pseudobulk aggregation)"
    info.update(
        cells=len(obs), features=len(genes), mito_available=bool(obs.mito.notna().any()),
        donors=int(obs.donor.nunique()), samples=int(obs["sample"].nunique()),
        paired_donors=int(obs.groupby("donor", observed=True).group.nunique().gt(1).sum()),
        reference=params.reference, comparison=params.test, seed=params.seed,
        min_genes_exclusive=params.min_genes, max_mito_exclusive=params.max_mito,
        min_counts=params.min_counts, max_counts=params.max_counts,
        min_cells=params.min_cells, resolution=params.resolution,
        software={pkg: version(pkg) for pkg in ["scanpy", "anndata", "harmonypy", "pydeseq2",
                                                "scipy", "numpy", "pandas", "scikit-learn", "igraph",
                                                "umap-learn", "pynndescent", "numba"]},
        normalization=f"10,000 counts per cell followed by log1p. {count_type} counts retained for pseudobulk.",
        embedding="Seurat-flavor HVGs among genes detected in ≥3 cells. Exact 15-neighbor graph, "
                  "UMAP and Leiden (igraph, 2 iterations). Harmony affects only the embedding and graph.",
        marker_test="Cluster vs rest, Wilcoxon with tie correction, BH within cluster, log2FC ≥ 0.25, pct ≥ 0.25.",
        marker_expression="Up to three positive markers per cluster (BH < 0.05, detection gap ≥ 0.15, exclude mitochondrial, common ribosomal and unresolved Ensembl IDs, rank by "
                          "detection-rate difference and log2FC) plus available supplied markers. "
                          "Mean log1p(CP10K) and fraction detected across all cells in each cluster.",
        de_model=f"{count_type} counts summed by donor × group × type. Complete pairs only if paired. "
                 "At least 3 donors per group. ≥10 counts in ≥3 pseudobulks. PyDESeq2 poscounts, "
                 "two-sided Wald test, BH within cell type, independent filtering off.",
        composition_test="Two-sided donor-level Wilcoxon signed-rank test on complete pairs or "
                         "Mann–Whitney test on independent groups. BH across cell types.",
        annotation="Cell types supplied in metadata take priority. Cluster IDs are provisional.",
    )
    (out / "core.json").write_text(json.dumps(info, indent=2, ensure_ascii=False), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--counts", type=Path, required=True,
                        help="Gene × cell raw counts TSV, 10x MTX directory, or .h5ad with counts layer or raw-count X.")
    parser.add_argument("--meta", type=Path, help="TSV with cell, sample, donor, group, optional cell_type, batch or clinical.")
    parser.add_argument("--marker-genes", type=Path, help="Additional reference markers, one exact feature ID per line.")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--reference", required=True, help="Exact name of the reference group.")
    parser.add_argument("--test", required=True, help="Exact name of the comparison group.")
    parser.add_argument("--min-genes", type=int, default=200, help="Exclusive lower bound.")
    parser.add_argument("--max-mito", type=float, default=15, help="Exclusive upper bound, percentage.")
    parser.add_argument("--min-counts", type=int, default=500)
    parser.add_argument("--max-counts", type=int, default=50000)
    parser.add_argument("--doublets", choices=["none", "scDblFinder", "DoubletFinder", "scrublet"], default="none",
                        help="After QC, process each library (or sample when library is absent) separately via R.")
    parser.add_argument("--doublet-rate", type=float, default=.05, help="Expected fraction for DoubletFinder.")
    parser.add_argument("--pk", type=float, default=.01, help="Neighborhood proportion for DoubletFinder.")
    parser.add_argument("--soup", type=Path,
                        help="SoupX raw 10x directory or parent of one folder per library. Map IDs with raw_barcode.")
    parser.add_argument("--hvg", type=int, default=2000)
    parser.add_argument("--pcs", type=int, default=30)
    parser.add_argument("--resolution", type=float, default=.6)
    parser.add_argument("--harmonize", choices=["auto", "batch", "donor", "none"], default="auto")
    parser.add_argument("--defer-clusters", action="store_true", help="Run pseudobulk DE after reference annotation.")
    parser.add_argument("--min-cells", type=int, default=20, help="Minimum cells per donor × group × type for DE.")
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--cpus", type=int, default=1, help="Number of PyDESeq2 workers.")
    args = parser.parse_args()
    if not args.meta and args.counts.suffix.lower() != ".h5ad":
        parser.error("--meta is required for TSV or MTX inputs.")
    if not (0 < args.min_counts <= args.max_counts and 0 < args.max_mito <= 100 and args.min_genes >= 0):
        parser.error("Invalid QC thresholds.")
    if not (0 < args.doublet_rate < 1 and 0 < args.pk < 1):
        parser.error("--doublet-rate and --pk must be fractions between 0 and 1.")
    if not (args.pcs >= 2 and args.hvg >= 3 and 0 < args.resolution < 10 and args.min_cells > 0 and args.cpus >= 1):
        parser.error("Invalid analysis settings.")
    args.out.mkdir(exist_ok=True, parents=True)
    # Do not expose a partially written set of results if a step fails.
    with tempfile.TemporaryDirectory(dir=args.out, prefix=".core-") as workdir:
        staging = Path(workdir)
        analyze(args, staging)
        for file in staging.iterdir():
            file.replace(args.out / file.name)
    print(f"Core results written to {args.out}")


if __name__ == "__main__":
    main()
