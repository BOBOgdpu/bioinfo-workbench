"""Numerical routines used by the browser's Python bulk-analysis engine."""

import numpy as np
import scipy
from scipy import special, stats


def _stats_nullable(values):
    array = np.asarray(values, dtype=float)
    return np.where(np.isfinite(array), array, None).tolist()


def _stats_matrix(rows):
    x = np.asarray(rows, dtype=float)
    if x.ndim != 2 or min(x.shape) == 0:
        raise ValueError("Expected a nonempty rectangular score matrix.")
    return x


def compare_scores(scores, nReference):
    """Two-sided Wilcoxon rank sum with ties and continuity correction."""
    if len(scores) == 0:
        return []
    x = _stats_matrix(scores)
    n = int(nReference)
    if n != nReference or not 0 < n < x.shape[1]:
        raise ValueError("The reference and comparison groups must both be present.")
    # Use the vectorized path for complete rows, omitting missing values per group.
    x = np.where(np.isfinite(x), x, np.nan)
    testable = np.isfinite(x[:, :n]).any(axis=1) & np.isfinite(x[:, n:]).any(axis=1)
    p = np.full(x.shape[0], np.nan)
    if testable.any():
        p[testable] = stats.mannwhitneyu(
            x[testable, :n], x[testable, n:], axis=1, alternative="two-sided",
            use_continuity=True, method="asymptotic", nan_policy="omit"
        ).pvalue
    return _stats_nullable(p)


def _stats_group_means(scores, blocks):
    """Collapse repeat measurements within participant and group."""
    x = _stats_matrix(scores)
    if not np.isfinite(x).all():
        raise ValueError("Scores must be finite for participant-level contrasts.")
    if any(len(block) != 2 for block in blocks):
        raise ValueError("Expected two groups per participant.")
    positions = [i for block in blocks for ids in block for i in ids]
    if sorted(positions) != list(range(x.shape[1])):
        raise ValueError("Participant blocks must cover each sample exactly once.")

    n_scores = x.shape[0]
    means = np.full((2, len(blocks), n_scores), np.nan)
    for participant, block in enumerate(blocks):
        for group, indices in enumerate(block):
            if len(indices):
                means[group, participant] = x[:, indices].mean(axis=1)
    available = np.isfinite(means[:, :, 0])
    a, b = map(int, available.sum(axis=1))
    if min(a, b) < 2 or not available.any(axis=0).all():
        raise ValueError("Each group needs two participants and each block needs data.")

    return means


def participant_contrasts(scores, blocks):
    """Matched-pair t or participant-clustered CR2 contrast of group means.

    Each block contains two lists of zero-based specimen positions. First
    average technical or tissue repeats within each participant and group.
    """
    if len(scores) == 0:
        return []
    means = _stats_group_means(scores, blocks)
    n_scores = means.shape[2]
    available = np.isfinite(means[:, :, 0])
    a, b = map(int, available.sum(axis=1))
    paired = available.all(axis=0)
    n_pairs = int(paired.sum())
    complete = n_pairs == len(blocks)
    reference, comparison = np.nanmean(means, axis=1)
    delta = comparison - reference
    within = np.full(n_scores, np.nan)
    within_r = np.full(n_scores, np.nan)
    pair_se = np.full(n_scores, np.nan)
    if n_pairs:
        diffs = means[1, paired] - means[0, paired]
        within = diffs.mean(axis=0)
        if n_pairs > 1:
            rms = np.sqrt(np.mean(diffs ** 2, axis=0))
            np.divide(within, rms, out=within_r, where=rms > 0)
            pair_se = diffs.std(axis=0, ddof=1) / np.sqrt(n_pairs)

    if complete:
        se, df, r = pair_se, n_pairs - 1, within_r
    else:
        # The two group indicators are disjoint. CR2 leverage factors and the
        # Satterthwaite trace ratio then depend only on a, b and the overlap.
        u = np.nan_to_num(means[0] - reference)
        v = np.nan_to_num(means[1] - comparison)
        sa = 1 / np.sqrt(a * (a - 1))
        sb = 1 / np.sqrt(b * (b - 1))
        se = np.sqrt(np.sum((v * sb - u * sa) ** 2, axis=0))
        cross = n_pairs * (1 - 1 / a - 1 / b + n_pairs / (a * b))
        trace_sq = (a - 1) * sa**4 + (b - 1) * sb**4 + 2 * cross * sa**2 * sb**2
        df = (1 / a + 1 / b) ** 2 / trace_sq
        between = delta**2 * a * b / (a + b)
        total = between + np.sum(u**2 + v**2, axis=0)
        share = np.divide(between, total, out=np.full(n_scores, np.nan), where=total > 0)
        r = np.sign(delta) * np.sqrt(share)
    keys = ("reference", "comparison", "delta", "r", "df", "se", "within", "withinR", "pairSE")
    values = np.column_stack((reference, comparison, delta, r, np.full(n_scores, df),
                              se, within, within_r, pair_se))
    return [dict(zip(keys, row)) for row in _stats_nullable(values)]


def immune_svr(rows, nTypes):
    """LM22 relative fractions and RMSE from three linear nu-SVR fits."""
    from sklearn.svm import NuSVR

    x = _stats_matrix(rows)
    n_types = int(nTypes)
    if n_types != nTypes or not 0 < n_types < x.shape[1] or x.shape[0] < 2:
        raise ValueError("LM22 input needs signatures followed by sample columns.")
    if not np.isfinite(x).all():
        raise ValueError("LM22 input contains non-finite values.")
    signature = x[:, :n_types]
    spread = signature.std(ddof=1)
    if spread == 0:
        raise ValueError("LM22 signature matrix has no variation.")
    signature = np.ascontiguousarray((signature - signature.mean()) / spread)
    output = []
    for sample in x[:, n_types:].T:
        sd = sample.std(ddof=1)
        if sd == 0 or not np.isfinite(sd):
            raise ValueError("Sample has no variation across matched LM22 genes.")
        y = (sample - sample.mean()) / sd
        best_rmse = np.inf
        best_weights = None
        for nu in (0.25, 0.5, 0.75):
            model = NuSVR(kernel="linear", nu=nu, C=1, tol=1e-3).fit(signature, y)
            weights = np.maximum(0, model.coef_[0])
            total = weights.sum()
            if total <= 0:
                continue
            weights /= total
            rmse = np.sqrt(np.mean((y - signature @ weights) ** 2))
            if rmse < best_rmse:
                best_weights, best_rmse = weights, rmse
        if best_weights is None:
            raise ValueError("No positive LM22 mixture could be estimated for a sample.")
        output.append([*best_weights.tolist(), float(best_rmse)])
    return output


def contrast_tails(pairs):
    """Two-sided Student tails including fractional Satterthwaite df."""
    if len(pairs) == 0:
        return []
    t, df = _stats_matrix(pairs).T
    valid = np.isfinite(t) & np.isfinite(df) & (df > 0)
    # The protocol assigns a conservative screening P=1 for zero-SE tests.
    result = np.ones(t.shape)
    result[valid] = 2 * special.stdtr(df[valid], -np.abs(t[valid]))
    return result.tolist()


def partial_p(rho, n, covariates=1):
    values = np.asarray(rho, dtype=float)
    if (covariates not in (0, 1) or int(n) != n or n < 4 or
            values.ndim != 1 or not np.isfinite(values).all() or
            np.any(np.abs(values) > 1 + 1e-12)):
        raise ValueError("Invalid partial correlations.")
    df = n - 2 - covariates
    t = np.abs(values) * np.sqrt(df / np.maximum(1 - values**2, 1e-14))
    return (2 * special.stdtr(df, -t)).tolist()


def model3_spearman(pairs):
    """Spearman rho and two-sided asymptotic P with pairwise deletion."""
    estimates = []
    for a, b in pairs:
        x, y = _stats_matrix((a, b))
        keep = np.isfinite(x) & np.isfinite(y)
        if keep.sum() < 2 or np.ptp(x[keep]) == 0 or np.ptp(y[keep]) == 0:
            estimates.append([None, None])
            continue
        rho, p = stats.spearmanr(x[keep], y[keep])
        estimates.append(_stats_nullable([rho, p]))
    return estimates


def _stats_rank_effects(x):
    """Signed-rank effect for complete pairs or marginal rank-biserial effect."""
    ids, groups = x[:2]
    if not np.isin(groups, [0, 1]).all():
        raise ValueError("Invalid group indicator.")
    blocks = {}
    for i, subject in enumerate(ids):
        blocks.setdefault(subject, [[], []])[int(groups[i])].append(i)
    reference, comparison = _stats_group_means(x[2:], list(blocks.values()))
    if np.isfinite(reference).all() and np.isfinite(comparison).all():
        delta = comparison - reference
        ranks = stats.rankdata(np.abs(delta), axis=0)
        ranks -= np.sum(delta == 0, axis=0)
        ranks[delta == 0] = 0
        total = ranks.sum(axis=0)
        signed = (ranks * np.sign(delta)).sum(axis=0)
        return np.divide(signed, total, out=np.zeros_like(total), where=total > 0)

    a = reference[np.isfinite(reference[:, 0])]
    b = comparison[np.isfinite(comparison[:, 0])]
    ranks = stats.rankdata(np.vstack([a, b]), axis=0)
    u = ranks[len(a):].sum(axis=0) - len(b) * (len(b) + 1) / 2
    return 2 * u / (len(a) * len(b)) - 1


def _stats_correlation(centered):
    norm = np.linalg.norm(centered, axis=1, keepdims=True)
    scaled = centered / np.where(norm > 1e-12, norm, np.nan)
    return np.clip(scaled @ scaled.T, -1, 1)


def rank_diagnostics(matrix, mode):
    """Rank correlations, single-covariate adjustment, panel VIF or effects."""
    x = _stats_matrix(matrix)
    if not np.isfinite(x).all():
        raise ValueError("Rank diagnostics require finite observations.")
    if mode == "effects":
        return _stats_rank_effects(x)[:, None].tolist()

    ranks = stats.rankdata(x, axis=1)
    ranks -= ranks.mean(axis=1, keepdims=True)
    if mode == "partial":
        covariate, ranks = ranks[0], ranks[1:]
        ss = covariate @ covariate
        if ss == 0:
            raise ValueError("The adjustment variable has zero variance.")
        residual = ranks - np.outer((ranks @ covariate) / ss, covariate)
        raw = _stats_correlation(ranks)
        return _stats_nullable(np.column_stack([raw, _stats_correlation(residual)]))

    rho = _stats_correlation(ranks)
    if mode == "spearman":
        return _stats_nullable(rho)
    if mode != "panel":
        raise ValueError("Unknown rank diagnostic.")
    # VIF uses Pearson correlations of expression, not correlations of ranks.
    pearson = _stats_correlation(x - x.mean(axis=1, keepdims=True))
    vif = np.full(len(x), np.nan)
    if np.isfinite(pearson).all() and np.linalg.eigvalsh(pearson).min() > 1e-10:
        vif = np.diag(np.linalg.inv(pearson))
    return _stats_nullable(np.column_stack([rho, vif]))


def _stats_gsva(x, sets):
    """Empirical-CDF GSVA, tau=1, maxDiff=True, absRanking=False."""
    n, samples = x.shape
    if not np.isfinite(x).all():
        raise ValueError("GSVA requires finite expression values.")
    # The upper rank gives the empirical CDF up to a common factor. Rank in
    # blocks to bound temporary allocations on memory-constrained browsers.
    positions = np.empty(x.shape, dtype=np.int32)
    for start in range(0, n, 1024):
        part = slice(start, start + 1024)
        positions[part] = stats.rankdata(x[part], method="max", axis=1)
    for j in range(samples):
        order = np.argsort(-positions[:, j], kind="stable")
        positions[order, j] = np.arange(n)

    scores = np.full((len(sets), samples), np.nan)
    for i, members in enumerate(sets):
        k = len(members)
        if k == 0 or k >= n:
            continue
        hits = np.sort(positions[members, :], axis=0)
        weights = np.abs(hits - n / 2)
        misses = (hits - np.arange(k)[:, None]) / (n - k)
        cumsum = np.cumsum(weights, axis=0)
        with np.errstate(invalid="ignore"):
            after_hit = cumsum / cumsum[-1] - misses
            before_hit = (cumsum - weights) / cumsum[-1] - misses
        scores[i] = after_hit.max(axis=0) + before_hit.min(axis=0)
    return scores


def empirical_gsva(matrix, sets):
    """Score zero-based gene index sets against a gene-by-sample matrix."""
    return _stats_nullable(_stats_gsva(_stats_matrix(matrix), sets))


def _stats_ssgsea(x, sets, normalize=True):
    """Integrated rank walk with exponent 0.25 and global range scaling."""
    n, samples = x.shape
    positions = np.empty(x.shape, dtype=np.int32)
    weights = np.empty_like(x)
    for j in range(samples):
        order = np.argsort(-x[:, j], kind="stable")
        positions[order, j] = np.arange(n, 0, -1)
        weights[:, j] = stats.rankdata(x[:, j], method="average") ** 0.25
    scores = np.empty((len(sets), samples))
    total = n * (n + 1) / 2
    for i, members in enumerate(sets):
        w = weights[members, :]
        area = positions[members, :]
        inside = (w * area).sum(axis=0) / w.sum(axis=0)
        outside = (total - area.sum(axis=0)) / (n - len(members))
        scores[i] = inside - outside
    if not normalize:
        return scores
    spread = np.ptp(scores)
    if not np.isfinite(spread) or spread == 0:
        raise ValueError("All ssGSEA scores are constant or non-finite.")
    return scores / spread


def signature_scores(matrix, sets, method):
    """Score immune and regulatory signatures on a gene-by-sample matrix."""
    x = _stats_matrix(matrix)
    if not np.isfinite(x).all():
        raise ValueError("Non-finite expression values in signature analysis.")
    if method in ("ssgsea", "raw"):
        return _stats_ssgsea(x, sets, normalize=method == "ssgsea").tolist()
    if method == "mean":
        return [x[members, :].mean(axis=0).tolist() for members in sets]
    if method != "signed":
        raise ValueError("Unknown signature estimator.")

    # Signed one-based indices encode each edge's target and direction.
    centered = x - x.mean(axis=1, keepdims=True)
    sd = np.sqrt((centered**2).mean(axis=1, keepdims=True))
    if np.any(sd <= 0):
        raise ValueError("Regulatory targets must have variable expression.")
    z = centered / sd
    scores = []
    for edges in sets:
        ids = np.asarray(edges, dtype=int)
        if not len(ids) or np.any(ids == 0):
            raise ValueError("A signed target index must be nonzero.")
        values = z[np.abs(ids) - 1] * np.sign(ids)[:, None]
        scores.append(values.mean(axis=0).tolist())
    return scores


def xcell_adjust(matrix, sets, calibration):
    """Calibrate raw ssGSEA signatures and adjust for cell-type spillover."""
    raw = _stats_matrix(matrix)
    params = _stats_matrix(calibration)
    if (params.shape != (len(sets), len(sets) + 2) or not np.isfinite(params).all()
            or np.any(params[:, :2] <= 0) or not np.isfinite(raw).all()):
        raise ValueError("Invalid xCell inputs or assay calibration.")
    raw = raw - raw.min(axis=1, keepdims=True)
    aggregate = np.stack([raw[m, :].mean(axis=0) for m in sets])
    aggregate -= aggregate.min(axis=1, keepdims=True)
    target = (aggregate / 5000) ** params[:, :1] / (2 * params[:, 1:2])
    spill = 0.5 * params[:, 2:]
    np.fill_diagonal(spill, 1)

    # Nonnegative least squares by cyclic coordinate descent. Solve samples
    # together, freezing each one as soon as its maximum step is below 1e-9.
    gram = spill.T @ spill
    gradient = spill.T @ target
    result = np.zeros_like(target)
    active = np.ones(target.shape[1], dtype=bool)
    for _ in range(2000):
        largest = np.zeros(target.shape[1])
        for j in range(len(sets)):
            step = np.maximum(-result[j], gradient[j] / gram[j, j])
            step[~active] = 0
            result[j] += step
            gradient -= gram[:, j, None] * step
            largest = np.maximum(largest, np.abs(step))
        active &= largest >= 1e-9
        if not active.any():
            return result.tolist()
    raise ValueError("xCell spillover compensation failed to converge.")


def _stats_contrast(scores, groups):
    """Use the same Python empirical-Bayes machinery as gene-level fits."""
    group = np.asarray(groups, dtype=float)
    if group.shape != (scores.shape[1],) or not np.isfinite(scores).all():
        raise ValueError("A finite score and group label are required for every sample.")
    design = _de_design(group, None)
    effect, variance, scale, _ = _de_fit(scores, group, design)
    if len(scores) == 1:
        # A single pathway has no between-pathway variance to estimate.
        se = np.sqrt(scale * variance)
        t = np.divide(effect, se, out=np.zeros_like(effect), where=se > 0)
        p = 2 * special.stdtr(design[2], -np.abs(t))
        q = p
    else:
        p, q, _ = _de_moderated(effect, variance, scale, design[2])
    return np.column_stack((effect, p, q))


def hub_contrasts(scores, groups):
    """Group-major rows of difference, two-sided P, and within-group BH P."""
    x = _stats_matrix(scores)
    results = []
    for group in groups:
        results.extend(_stats_contrast(x, group).tolist())
    return {"results": results, "version": "Python empirical Bayes / SciPy " + scipy.__version__}


def fit_model2_pathways(rows, groups, pathways, algorithm="gsva"):
    """Read expression and membership TSVs, return score, contrast and version TSVs."""
    if algorithm not in ("gsva", "ssgsea"):
        raise ValueError("Pathway algorithm must be gsva or ssgsea.")
    samples, ids, x = _de_input(rows, len(groups))
    if algorithm == "gsva":
        variable = np.ptp(x, axis=1) > 0
        ids = [gene for gene, keep in zip(ids, variable) if keep]
        x = x[variable]
    index = {name: i for i, name in enumerate(ids)}
    members = {}
    for line in pathways.splitlines():
        if not line.strip():
            continue
        pathway, gene = line.split("\t")
        if gene in index:
            members.setdefault(pathway, set()).add(index[gene])
    minimum = 5 if algorithm == "ssgsea" else 10
    labels = sorted(k for k, s in members.items() if minimum <= len(s) <= 500 and len(s) < len(x))
    if len(labels) < 2:
        raise ValueError("Fewer than two pathways passed the gene coverage criteria.")
    sets = [sorted(members[k]) for k in labels]
    scores = _stats_gsva(x, sets) if algorithm == "gsva" else _stats_ssgsea(x, sets)
    valid = np.isfinite(scores).all(axis=1) & (np.ptp(scores, axis=1) > 0)
    labels = [k for k, keep in zip(labels, valid) if keep]
    if len(labels) < 2:
        raise ValueError("Fewer than two variable pathways remain.")
    scores = scores[valid]
    fit = _stats_contrast(scores, groups)

    def table(header, values):
        body = ["\t".join(["pathway", *header])]
        for name, row in zip(labels, values):
            body.append("\t".join([name, *map(str, row)]))
        return "\n".join(body)

    version = f"Python {algorithm} / NumPy {np.__version__}\nPython empirical Bayes / SciPy {scipy.__version__}"
    return [table(samples, scores), table(["delta", "p", "q"], fit), version]


def cv_metrics(prob, labels, decision=0.5):
    """Summarize pooled out-of-fold predictions without changing the model."""
    p, y = _stats_matrix([prob, labels])
    if (not np.all((0 <= p) & (p <= 1)) or not 0 <= decision <= 1
            or not np.array_equal(np.unique(y), [0, 1])):
        raise ValueError("Expected finite probabilities and both classes (0 and 1).")
    positive = y.sum()
    negative = len(y) - positive
    prevalence = positive / len(y)
    order = np.argsort(-p, kind="stable")
    scores = p[order]
    # Process tied predictions as a unit for both ROC and precision–recall.
    ends = np.flatnonzero(np.r_[scores[:-1] != scores[1:], True])
    true_pos = np.cumsum(y[order])[ends]
    false_pos = ends + 1 - true_pos
    tpr = np.r_[0, true_pos / positive]
    fpr = np.r_[0, false_pos / negative]
    precision = np.r_[1, true_pos / (ends + 1)]
    auc = np.sum(np.diff(fpr) * (tpr[:-1] + tpr[1:]) / 2)
    ap = np.sum(np.diff(tpr) * precision[1:])
    brier = np.mean((p - y) ** 2)
    curves = np.column_stack([fpr, tpr, tpr, precision])

    # The first maximum in descending order is the highest Youden cutoff.
    best = np.argmax(true_pos * negative - false_pos * positive)
    thresholds = [0.5, scores[ends[best]]]
    if decision != 0.5:
        thresholds.append(decision)
    summaries = []
    for threshold in thresholds:
        assigned = p >= threshold
        tp = y[assigned].sum()
        fp = assigned.sum() - tp
        tn, fn = negative - fp, positive - tp
        sensitivity, specificity = tp / positive, tn / negative
        ppv = tp / (tp + fp) if tp + fp else np.nan
        f1 = 2 * tp / (2 * tp + fp + fn)
        scale = np.sqrt((tp + fp) * positive * negative * (tn + fn))
        mcc = (tp * tn - fp * fn) / scale if scale else 0
        summaries.extend([
            [threshold, (tp + tn) / len(y), sensitivity, specificity],
            [ppv, f1, mcc, (sensitivity + specificity) / 2],
            [tp, fp, tn, fn],
        ])

    # Include probability 1 in the fifth bin and report only populated bins.
    groups = np.minimum(4, np.floor(p * 5))
    bins = []
    for group in np.unique(groups):
        keep = groups == group
        bins.append([p[keep].mean(), y[keep].mean(), keep.sum(), 0])
    dca = []
    for threshold in np.arange(1, 20) / 20:
        odds = threshold / (1 - threshold)
        assigned = p >= threshold
        tp = y[assigned].sum()
        fp = assigned.sum() - tp
        net = (tp - odds * fp) / len(y)
        dca.append([threshold, net, prevalence - (1 - prevalence) * odds, 0])

    # Both engines use the same four-column transport for the browser.
    header = [[auc, brier, ap, prevalence],
              [len(thresholds), len(curves), len(bins), len(dca)]]
    return _stats_nullable(np.vstack([header, summaries, curves, bins, dca]))
