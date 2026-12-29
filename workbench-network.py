"""Signed coexpression and resampling-based subtype discovery for the Python worker."""
import math
import sys

import numpy as np
import scipy
from scipy.cluster import hierarchy as _net_hc
from scipy.linalg.blas import dsyrk as _net_syrk
from scipy.spatial.distance import cdist as _net_cdist, pdist as _net_pdist, squareform as _net_square
from scipy.special import stdtr as _net_stdtr


def _net_matrix(tsv, min_genes):
    lines = tsv.strip("\r\n").splitlines()
    samples = lines[0].split("\t")[1:] if lines else []
    if len(samples) < 15 or len(lines) <= min_genes:
        raise ValueError(f"At least 15 samples and {min_genes} variable genes are required.")
    genes = []
    matrix = np.empty((len(lines) - 1, len(samples)))
    for i, line in enumerate(lines[1:]):
        gene, *values = line.split("\t")
        if not gene or len(values) != len(samples):
            raise ValueError(f"Invalid expression row {i+2}.")
        genes.append(gene)
        matrix[i] = values
    if len(set(genes)) != len(genes) or len(set(samples)) != len(samples):
        raise ValueError("Duplicate gene or sample identifiers in analysis matrix.")
    if not np.isfinite(matrix).all() or np.any(np.ptp(matrix, axis=1) == 0):
        raise ValueError("Expected finite, variable gene expression profiles.")
    matrix -= matrix.mean(axis=1, keepdims=True)
    matrix /= matrix.std(axis=1, ddof=1, keepdims=True)
    return genes, samples, matrix


def _net_fmt(x):
    return format(x, ".15g") if math.isfinite(x) else "NA"


def _net_table(header, rows):
    return header + "\n" + "\n".join("\t".join(map(str, row)) for row in rows)


def _net_fit(connectivity, automatic):
    if np.unique(connectivity).size < 3:
        return np.nan
    breaks = np.linspace(connectivity.min(), connectivity.max(), 11)
    ids = np.searchsorted(breaks[1:-1], connectivity, side="left")
    counts = np.bincount(ids, minlength=10)
    totals = np.bincount(ids, weights=connectivity, minlength=10)
    means = totals / np.maximum(counts, 1)
    frequency = counts / connectivity.size
    if automatic:
        means = np.where(means > 0, means, (breaks[:-1] + breaks[1:]) / 2)
        frequency += 1e-9
    keep = (means > 0) & (frequency > 0)
    if keep.sum() < 3 or np.ptp(frequency[keep]) == 0:
        return np.nan
    r = np.corrcoef(np.log10(means[keep]), np.log10(frequency[keep]))[0, 1]
    return -r * abs(r)


def _net_powers(similarity, power, fit):
    powers = sorted(set(range(1, 11)) | set(range(12, 31, 2)) | ({power} if power else set()))
    connectivity = np.empty((len(powers), len(similarity)))
    # Incrementally accumulate powers in small blocks to limit WASM memory.
    for start in range(0, len(similarity), 128):
        span = slice(start, start + 128)
        block = similarity[span]
        squared = block * block
        current = block.copy()
        for i, beta in enumerate(powers):
            if i:
                current *= block if beta - powers[i-1] == 1 else squared
            connectivity[i, span] = current.sum(axis=1)
    rows = []
    chosen = power
    for beta, degree in zip(powers, connectivity):
        value = _net_fit(degree, not power)
        rows.append((beta, _net_fmt(value), _net_fmt(degree.mean())))
        if not chosen and value >= fit:
            chosen = beta
    return chosen, _net_table("power\tsigned_r2\tmean_connectivity", rows)


def _net_dissimilarity(adjacency, beta):
    np.power(adjacency, beta, out=adjacency)
    degree = adjacency.sum(axis=1)
    # Symmetric rank-k update computes the upper triangle of A Aᵀ only.
    distance = _net_syrk(1.0, adjacency.T, trans=1)
    for start in range(0, len(degree), 128):
        span = slice(start, start + 128)
        den = np.minimum(degree[:, None], degree[span]) + 1 - adjacency[:, span]
        distance[:, span] += adjacency[:, span]
        distance[:, span] /= den
    np.clip(distance, 0, 1, out=distance)
    np.subtract(1, distance, out=distance)
    for i in range(len(distance)):
        distance[i, :i] = distance[:i, i]
    np.fill_diagonal(distance, 0)
    return distance


def _net_modules(tree, dist, min_size, automatic):
    """Hybrid split based on branch core scatter and attachment gap (Langfelder et al.)."""
    n = len(dist)
    low = tree[max(0, round(0.05 * (n - 1)) - 1), 2]
    limit = low + 0.99 * (tree[-1, 2] - low)
    fraction = 0.91 if automatic else 0.82  # deepSplit 3 and 2, respectively.
    max_scatter = low + fraction * (limit - low)
    gap = 0.75 * (1 - fraction) * (limit - low)
    branches = {}
    pending = []
    finished = {}

    def compact(members, height):
        floor = min_size / 2 + 1
        size = len(members)
        if size > floor:
            size = int(floor + math.sqrt(size - floor))
        core = members[:size]
        scatter = dist[np.ix_(core, core)].sum() / (size * (size - 1))
        return scatter < max_scatter and height - scatter > gap

    # A branch is either a list of leaves (core first) or a tuple of
    # already separated module roots that remain accessible to later leaves.
    def finalize(node, members):
        if isinstance(members, tuple):
            return members
        finished[node] = members
        return (node,)

    for i, (left, right, height, _) in enumerate(tree):
        if height > limit:
            break
        a, b = sorted((int(left), int(right)))
        if b < n:
            branches[n+i] = [a, b]
            continue
        main = branches.pop(b)
        if a < n:
            if isinstance(main, tuple):
                pending.append(([a], main))
            else:
                main.append(a)
            branches[n+i] = main
            continue
        side = branches.pop(a)
        if tree[a-n, 3] > tree[b-n, 3]:
            side, main, a, b = main, side, b, a
        for small, large in ((side, main), (main, side)):
            if isinstance(small, tuple):
                continue
            cohesive = compact(small, height)
            if len(small) >= min_size and cohesive:
                continue
            if isinstance(large, tuple):
                if cohesive:
                    pending.append((small, large))
                else:
                    pending.extend(([gene], large) for gene in small)
            else:
                large.extend(small)
            branches[n+i] = large
            break
        else:
            branches[n+i] = finalize(a, side) + finalize(b, main)
    for node, branch in branches.items():
        if isinstance(branch, list) and len(branch) >= min_size and compact(branch, limit):
            finished[node] = branch

    labels = np.zeros(n, dtype=int)
    if not finished:
        return labels
    module_ids = sorted(finished)
    index = {node: i for i, node in enumerate(module_ids)}
    radii = np.empty(len(module_ids))
    means = np.empty((len(module_ids), n))
    for node, i in index.items():
        members = finished[node]
        labels[members] = i + 1
        means[i] = dist[:, members].mean(axis=1)
        radii[i] = means[i, members].max() * len(members) / (len(members) - 1)
    # Assign loose leaves by mean dissimilarity to *original* clusters.
    # For automatic fits, constrain assignments to the observed subtree.
    if not automatic:
        grouped = {gene for group, _ in pending for gene in group}
        pending.extend(([gene], ()) for gene in np.flatnonzero(labels == 0) if gene not in grouped)
    for leaves, candidates in pending:
        available = [index[node] for node in candidates] if automatic else range(len(module_ids))
        distances = means[:, leaves].mean(axis=1)
        closest = min(available, key=distances.__getitem__)
        if distances[closest] < max(limit, radii[closest]):
            labels[leaves] = closest + 1
    # Match the convention that M1 is the largest initial module.
    counts = np.bincount(labels, minlength=len(module_ids)+1)
    rank = np.zeros_like(counts)
    rank[1 + np.argsort(-counts[1:], kind="stable")] = np.arange(1, len(counts))
    return rank[labels]


def _net_eigengenes(z, labels):
    scores = []
    for label in range(1, labels.max()+1):
        block = z[labels == label]
        # Leading right singular vector times its singular value.
        if len(block) <= block.shape[1]:
            _, vectors = np.linalg.eigh(block @ block.T)
            pc = vectors[:, -1] @ block
        else:
            values, vectors = np.linalg.eigh(block.T @ block)
            pc = vectors[:, -1] * np.sqrt(values[-1])
        if pc @ block.mean(axis=0) < 0:
            pc *= -1
        scores.append(pc)
    return np.array(scores).reshape((-1, z.shape[1]))


def _net_renumber(values):
    _, first, inverse = np.unique(values, return_index=True, return_inverse=True)
    return np.argsort(np.argsort(first))[inverse] + 1


def _net_traits(genes, names, z, labels, scores, groups):
    phenotype = np.asarray(groups, dtype=float)
    n = z.shape[1]
    if phenotype.shape != (n,) or not np.isfinite(phenotype).all() or len(np.unique(phenotype)) != 2:
        raise ValueError("Two phenotype groups must be aligned with the expression samples.")
    phenotype -= phenotype.mean()
    phenotype /= np.linalg.norm(phenotype)
    eig = scores - scores.mean(axis=1, keepdims=True)
    eig /= np.linalg.norm(eig, axis=1, keepdims=True)
    r = np.clip(eig @ phenotype, -1, 1)
    t = r * np.sqrt((n-2) / np.maximum(1-r*r, 1e-14))
    p = 2 * _net_stdtr(n-2, -np.abs(t))
    order = np.argsort(p)
    adj = np.empty_like(p)
    adj[order] = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p)+1))[::-1])[::-1]
    selected = r.argmax() if r.max() > 0 else -1
    gs = (z @ phenotype) / math.sqrt(n-1)
    mm = np.einsum("ij,ij->i", z, eig[labels-1]) / math.sqrt(n-1)
    mm[labels == 0] = np.nan
    membership = _net_table("gene\tmodule\tMM\tGS",
        ((gene, name, _net_fmt(m), _net_fmt(s)) for gene, name, m, s in zip(genes, names, mm, gs)))
    traits = _net_table("module\tr\tn\tselected\tp\tpadj",
        ((f"ME{i+1}", _net_fmt(val), n, str(i == selected).upper(), _net_fmt(p[i]), _net_fmt(adj[i]))
         for i, val in enumerate(r)))
    return {"membership": membership, "traits": traits}


def run_network(tsv, power, minSize, labels=None, fit=0.85):
    if not 0 <= power <= 30 or int(power) != power or minSize < 2 or not 0 <= fit <= 1:
        raise ValueError("Invalid network power, minimum module size, or minimum fit.")
    automatic = power == 0
    genes, samples, z = _net_matrix(tsv, 30 if automatic else 100)
    similarity = z @ z.T
    similarity /= len(samples) - 1
    np.clip(similarity, -1, 1, out=similarity)
    similarity += 1
    similarity *= 0.5
    np.fill_diagonal(similarity, 0)
    beta, diagnostics = _net_powers(similarity, int(power), fit)
    result = {"power": diagnostics, "version": f"Python {sys.version.split()[0]}, SciPy {scipy.__version__}, adaptive tree cut"}
    if not beta:
        return result

    distance = _net_dissimilarity(similarity, beta)
    del similarity
    tree = _net_hc.linkage(_net_square(distance, checks=False), method="average")
    assignments = _net_modules(tree, distance, int(minSize), automatic)
    del distance
    scores = _net_eigengenes(z, assignments)
    while automatic and len(scores) >= 2:
        matrix = np.maximum(0, 1 - np.corrcoef(scores))
        linkage = _net_hc.linkage(_net_square(matrix, checks=False), method="average")
        merged = _net_renumber(_net_hc.fcluster(linkage, 0.25, criterion="distance"))
        if len(np.unique(merged)) == len(scores):
            break
        keep = assignments > 0
        assignments[keep] = merged[assignments[keep]-1]
        scores = _net_eigengenes(z, assignments)

    n = len(genes)
    def tree_index(node):
        return -int(node)-1 if node < n else int(node)-n+1

    names = [f"M{i}" if i else "grey" for i in assignments]
    result["modules"] = _net_table("feature\tmodule", zip(genes, names))
    result["tree"] = _net_table("left\tright\theight",
        ((tree_index(a), tree_index(b), _net_fmt(h)) for a, b, h, _ in tree))
    result["order"] = "index\n" + "\n".join(map(str, _net_hc.leaves_list(tree) + 1))
    header = "\t".join(["sample", *[f"ME{i+1}" for i in range(len(scores))]])
    result["eigengenes"] = _net_table(header,
        ((sample, *map(_net_fmt, profile)) for sample, profile in zip(samples, scores.T)))
    if automatic and len(scores) and labels is not None:
        result.update(_net_traits(genes, names, z, assignments, scores, labels))
    return result


def _net_ward(distances, sizes):
    """Ward clustering, cutting by merge number so tied heights still give K classes."""
    tree = _net_hc.linkage(distances, method="ward")
    n = len(tree) + 1
    leaves = np.arange(n)
    roots = np.empty(2*n-1, dtype=int)
    roots[:n] = leaves
    clusters = {}
    for i, (a, b, _, _) in enumerate(tree):
        left, right = roots[int(a)], roots[int(b)]
        leaves[leaves == left] = right
        roots[n+i] = right
        k = n - i - 1
        if k in sizes:
            clusters[k] = _net_renumber(leaves)
        if k <= min(sizes):
            break
    return tree, clusters


def _net_kmeans(data, k, rng):
    """Euclidean Lloyd iterations with one random initialization per subsample."""
    centers = data[rng.choice(len(data), k, replace=False)]
    previous = None
    for _ in range(100):
        distances = _net_cdist(data, centers, metric="sqeuclidean")
        groups = distances.argmin(axis=1)
        counts = np.bincount(groups, minlength=k)
        if not counts.all():
            # Relocate empty centers onto the worst matched non-singleton observations.
            residuals = distances[np.arange(len(data)), groups]
            for missing in np.flatnonzero(counts == 0):
                farthest = np.argmax(np.where(counts[groups] > 1, residuals, -1))
                if residuals[farthest] == 0:
                    raise ValueError(f"Too few distinct profiles in a subsample for K={k}.")
                counts[groups[farthest]] -= 1
                groups[farthest] = missing
                counts[missing] += 1
        if previous is not None and np.array_equal(groups, previous):
            return groups
        previous = groups
        centers = np.array([data[groups == j].mean(axis=0) for j in range(k)])
    raise ValueError(f"K-means failed to converge in 100 iterations at K={k}.")


def _net_silhouette(distance, labels):
    groups = labels - 1
    counts = np.bincount(groups)
    means = np.column_stack([distance[:, groups == i].mean(axis=1) for i in range(len(counts))])
    own = (np.arange(len(groups)), groups)
    within = means[own] * counts[groups] / (counts[groups] - 1)
    means[own] = np.inf
    nearest = means.min(axis=1)
    scale = np.maximum(nearest, within)
    return np.divide(nearest-within, scale, out=np.zeros_like(scale), where=scale > 0).mean()


def plan_consensus(tsv, repeats=100, maxGroups=6, algorithm="hc", checkExpression=False):
    """Pairwise co-clustering frequencies conditional on joint resampling."""
    if algorithm not in ("hc", "km"):
        raise ValueError("Invalid consensus clustering algorithm.")
    if not (50 <= repeats <= 1000 and 2 <= maxGroups <= 9 and
            int(repeats) == repeats and int(maxGroups) == maxGroups):
        raise ValueError("Invalid consensus parameters.")
    genes, samples, z = _net_matrix(tsv, 5)
    n = len(samples)
    sizes = range(2, min(int(maxGroups), n // 5) + 1)
    rng = np.random.default_rng(2026)
    expression_dist = _net_square(_net_pdist(z.T)) if checkExpression or algorithm == "hc" else None
    observed = np.zeros((n, n), dtype=np.uint16)
    together = {k: np.zeros_like(observed) for k in sizes}
    for _ in range(int(repeats)):
        draw = np.sort(rng.choice(n, int(0.8*n), replace=False))
        pairs = np.ix_(draw, draw)
        observed[pairs] += 1
        if algorithm == "hc":
            _, partitions = _net_ward(_net_square(expression_dist[pairs], checks=False), sizes)
        else:
            data = z.T[draw]
            partitions = {k: _net_kmeans(data, k, rng) for k in sizes}
        for k, groups in partitions.items():
            together[k][pairs] += groups[:, None] == groups[None, :]
    if not observed.all():
        raise ValueError("At least one sample pair was never jointly sampled. Increase repetitions.")

    best_rank = None
    metrics = []
    for k in sizes:
        agreement = together[k] / observed
        distance = 1 - agreement
        condensed = _net_square(distance, checks=False)
        tree, groups = _net_ward(condensed, [k])
        assignments = groups[k]
        values = _net_square(agreement, checks=False)
        pac = np.mean((values > 0.1) & (values < 0.9))
        eligible = np.min(np.bincount(assignments)[1:]) >= 3
        silhouette = _net_silhouette(distance, assignments) if eligible else np.nan
        row = [k, _net_fmt(silhouette), _net_fmt(pac)]
        if checkExpression:
            expr = _net_silhouette(expression_dist, assignments) if eligible else np.nan
            row.append(_net_fmt(expr))
        metrics.append(row)
        rank = (-silhouette, pac, k)
        if eligible and (best_rank is None or rank < best_rank):
            best_rank = rank
            selected = assignments
            order = _net_hc.leaves_list(tree) + 1
            consensus = agreement
    if best_rank is None:
        raise ValueError("No candidate clustering had at least three members per subtype.")
    best_k = best_rank[2]
    for row in metrics:
        row.append(str(row[0] == best_k).upper())
    ranges = np.ptp([z[:, selected == j].mean(axis=1) for j in range(1, best_k+1)], axis=0)
    header = "k\tsilhouette\tPAC" + ("\texpression_silhouette" if checkExpression else "") + "\tselected"
    return [
        _net_table("sample\tsubtype", zip(samples, selected)),
        _net_table(header, metrics),
        _net_table("gene\tsubtype_range", zip(genes, map(_net_fmt, ranges))),
        "\n".join("\t".join(map(str, row)) for row in np.round(consensus, 6)),
        "\n".join(map(str, order))
    ]
