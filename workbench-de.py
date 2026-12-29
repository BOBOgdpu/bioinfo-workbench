"""Two-group expression contrasts in Python, including resampled training sets."""

import io
import sys

import numpy as np
import scipy
from scipy import special
from scipy.optimize import brentq


def _de_input(source, n):
    """Read the portal's feature-by-sample TSV or column-major training buffer."""
    if isinstance(source, str):
        stream = io.StringIO(source)
        samples = stream.readline().rstrip("\r\n").split("\t")[1:]
        ids = []
        values = np.empty((source.count("\n"), n))
        for line in stream:
            if not line.strip():
                continue
            gene, _, row = line.partition("\t")
            if row.count("\t") != n - 1:
                raise ValueError(f"Unexpected number of columns for feature {gene}")
            try:
                cells = np.fromstring(row, sep="\t")
            except ValueError:
                cells = []
            if len(cells) != n:
                cells = [np.nan if x in ("", "NA", "NaN", "null") else float(x)
                         for x in row.rstrip("\r\n").split("\t")]
            values[len(ids)] = cells
            ids.append(gene)
        values = values[:len(ids)]
    else:
        labels = source["names"].splitlines()
        samples, ids = labels[:n], labels[n:]
        raw = source["values"]
        if isinstance(raw, list):
            raw = bytes(raw)
        values = np.frombuffer(raw, dtype="<f8").reshape(n, len(ids)).T
    if len(samples) != n or len(set(ids)) != len(ids) or any(not gene for gene in ids):
        raise ValueError("Check sample count and unique, nonempty feature identifiers.")
    valid = np.isfinite(values).all(axis=1)
    if not valid.all():
        ids = [gene for gene, keep in zip(ids, valid) if keep]
        values = values[valid]
    if len(ids) < 2:
        raise ValueError("At least two complete features are required.")
    return samples, ids, values


def _de_design(group, participants):
    if min(np.sum(group == 0), np.sum(group == 1)) < 2 or not np.isin(group, [0, 1]).all():
        raise ValueError("Two groups with at least two samples each are required.")
    if participants is None:
        return "independent", None, len(group) - 2
    if len(participants) != len(group):
        raise ValueError("Participant and sample counts do not match.")
    _, patient = np.unique(participants, return_inverse=True)
    num = int(patient.max()) + 1
    if num == len(group):
        return "independent", None, len(group) - 2
    counts = np.stack([np.bincount(patient[group == i], minlength=num) for i in (0, 1)])
    if ((counts > 0).sum(axis=1) < 2).any():
        raise ValueError("At least two independent participants per group are required.")
    order = np.argsort(patient, kind="stable")
    sizes = counts.sum(axis=0)
    starts = np.r_[0, np.cumsum(sizes)[:-1]]
    blocks = order, starts, sizes
    if (counts > 0).all():
        return "fixed", blocks, len(group) - num - 1
    return "blocked", blocks, len(group) - 2


def _de_fixed(y, group, w, blocks, df, predict):
    """Absorb participant intercepts by weighted within-patient centering."""
    order, starts, sizes = blocks
    weights = w[:, order]
    total = np.add.reduceat(weights, starts, axis=1)

    def center(v):
        means = np.add.reduceat(weights * v[:, order], starts, axis=1) / total
        return v[:, order] - np.repeat(means, sizes, axis=1)

    x = center(group[None, :])
    response = center(y)
    scale = 1 / np.sum(weights * x * x, axis=1)
    effect = np.sum(weights * x * response, axis=1) * scale
    residual = response - effect[:, None] * x
    variance = np.sum(weights * residual**2, axis=1) / df
    fitted = y - residual[:, np.argsort(order)] if predict else None
    return effect, variance, scale, fitted


def _de_crossproducts(y, group, w, blocks):
    """Sufficient statistics for GLS under exchangeable within-participant errors.

    For a block of size k the correlation inverse is proportional to
    I - r/(1 + (k-1)r) * 11'. Store the two terms separately so all REML
    iterations can reuse the same data without constructing dense inverses.
    """
    a = np.sqrt(w)
    columns = (a * (1 - group), a * group, a * y)

    def products(v):
        return np.stack([np.einsum("ij,ij->i", v[i], v[j])
                         for i, j in ((0, 0), (1, 1), (0, 1), (0, 2), (1, 2), (2, 2))])

    base = products(columns)
    order, starts, sizes = blocks
    sums = [np.add.reduceat(x[:, order], starts, axis=1) for x in columns]
    terms = []
    for k in np.unique(sizes):
        mask = sizes == k
        terms.append((k, mask.sum(), products([x[:, mask] for x in sums])))
    return base, terms


def _de_gls_stats(crossproducts, rho):
    base, terms = crossproducts
    gram = base.copy()
    logdet = 0.
    for size, count, products in terms:
        factor = 1 + (size - 1) * rho
        gram -= products * (rho / factor)
        logdet += count * np.log(factor / (1 - rho))
    aa, bb, ab, ay, by, yy = gram
    det = aa * bb - ab**2
    ref = (bb * ay - ab * by) / det
    test = (aa * by - ab * ay) / det
    rss = np.maximum(yy - ref * ay - test * by, 0)
    return ref, test, rss, (aa + bb + 2 * ab) / det, logdet + np.log(det)


def _de_consensus(y, group, weights, blocks, df):
    """Estimate a trimmed consensus of gene-wise profile REML correlations."""
    variable = np.flatnonzero(np.var(y, axis=1) > 0)
    if not len(variable):
        raise ValueError("No variable features to estimate participant correlation.")
    grid = variable[np.rint(np.linspace(1, len(variable), min(1000, len(variable)))).astype(int) - 1]
    panel = y[grid].copy()
    for arm in (0, 1):
        panel[:, group == arm] -= panel[:, group == arm].mean(axis=1, keepdims=True)
    keep = (panel**2).sum(axis=1) > 1e-20
    if not keep.any():
        raise ValueError("No residual variation for participant correlation.")
    panel = panel[keep]
    w = np.ones_like(panel) if weights is None else weights[grid[keep]]
    stats = _de_crossproducts(panel, group, w, blocks)

    def objective(r):
        _, _, rss, _, logdet = _de_gls_stats(stats, r)
        return logdet + df * np.log(np.maximum(rss, 1e-300))

    # Bounded parallel minimization per feature, with a margin from singularity.
    low = np.full(len(panel), -1 / (max(blocks[2]) - 1) + 0.01)
    high = np.full(len(panel), 0.99)
    low = np.minimum(low, 0.)
    for _ in range(42):
        third = (high - low) / 3
        left, right = low + third, high - third
        down = objective(left) < objective(right)
        high = np.where(down, right, high)
        low = np.where(down, low, left)
    fisher = np.sort(np.arctanh((low + high) / 2))
    trim = int(0.15 * len(panel))
    rho = np.tanh(fisher[trim:len(panel) - trim].mean())
    return float(rho), len(panel)


def _de_fit(y, group, design, weights=None, rho=None, predict=False):
    mode, blocks, df = design
    effect, variance, scale = np.empty((3, len(y)))
    fitted = np.empty_like(y) if predict else None
    # Keep temporary arrays small in the browser, including large paired cohorts.
    width = max(1, 250000 // len(group))
    for start in range(0, len(y), width):
        pos = slice(start, start + width)
        x = y[pos]
        w = np.ones_like(x) if weights is None else weights[pos]
        if mode == "fixed":
            effect[pos], variance[pos], scale[pos], pred = _de_fixed(x, group, w, blocks, df, predict)
        elif mode == "blocked" and rho is not None:
            center = x.mean(axis=1, keepdims=True)
            stats = _de_crossproducts(x - center, group, w, blocks)
            ref, test, rss, unscaled, _ = _de_gls_stats(stats, rho)
            effect[pos] = test - ref
            variance[pos] = rss / ((1 - rho) * df)
            scale[pos] = unscaled * (1 - rho)
            if predict:
                pred = center + np.where(group, test[:, None], ref[:, None])
        else:
            ref_w = w[:, group == 0].sum(axis=1)
            test_w = w[:, group == 1].sum(axis=1)
            weighted = x * w
            ref = weighted[:, group == 0].sum(axis=1) / ref_w
            test = weighted[:, group == 1].sum(axis=1) / test_w
            pred = np.where(group, test[:, None], ref[:, None])
            effect[pos] = test - ref
            scale[pos] = 1 / ref_w + 1 / test_w
            variance[pos] = (w * (x - pred)**2).sum(axis=1) / df
        if predict:
            fitted[pos] = pred
    return effect, variance, scale, fitted


def _de_lowess(x, y):
    """Robust local linear regression with tricube weights and adaptive span."""
    order = np.argsort(x, kind="stable")
    x, y = x[order], y[order]
    n = len(x)
    span = min(1., 0.3 + 0.7 * (50 / n)**(1 / 3))
    k = min(n, max(2, int(span * n + 1e-7)))
    extent = np.ptp(x)
    if extent == 0:
        return x, np.full(n, np.median(y))
    # As in classic LOWESS, interpolate between fits spaced up to 1% apart.
    points = [0]
    while points[-1] < n - 1:
        j = points[-1]
        limit = np.searchsorted(x, x[j] + 0.01 * extent, side="right") - 1
        points.append(max(j + 1, limit))
    robust = np.ones(n)
    for iteration in range(4):
        left = 0
        local = []
        for j in points:
            while left + k < n and x[j] - x[left] > x[left + k] - x[j]:
                left += 1
            end = left + k
            radius = max(x[j] - x[left], x[end - 1] - x[j])
            if radius == 0:
                end = np.searchsorted(x, x[j], side="right")
            dx = x[left:end] - x[j]
            fraction = np.abs(dx) / radius if radius > 0 else np.zeros_like(dx)
            kernel = np.where(fraction <= .001, 1., np.where(fraction <= .999, (1 - fraction**3)**3, 0.))
            w = kernel * robust[left:end]
            total = w.sum()
            if total == 0:
                local.append(y[j])
                continue
            w /= total
            center = (w * dx).sum()
            var = (w * (dx - center)**2).sum()
            if var > (0.001 * extent)**2:
                w *= 1 - center * (dx - center) / var
            local.append((w * y[left:end]).sum())
        fitted = np.interp(x, x[points], local)
        residual = np.abs(y - fitted)
        cutoff = 6 * np.median(residual)
        if iteration == 3 or cutoff <= 1e-7 * residual.mean():
            break
        t = residual / cutoff
        robust = np.where(t <= .001, 1., np.where(t <= .999, (1 - t**2)**2, 0.))
    return x, fitted


def _de_precision(y, group, design, lib, rho=None):
    _, variance, _, fitted = _de_fit(y, group, design, rho=rho, predict=True)
    offsets = np.log2(lib + 1) - np.log2(1e6)
    levels, trend = _de_lowess(y.mean(axis=1) + offsets.mean(), variance**.25)
    if not np.any(trend > 0):
        raise ValueError("No residual variation for count precision weights.")
    fitted += offsets
    return np.maximum(np.interp(fitted, levels, trend), 1e-6)**-4


def _de_moderated(effect, variance, scale, df):
    """Scaled inverse-chi-square prior estimated by log-variance moments."""
    median = np.median(variance)
    if not (median > 0):
        median = 1.
    bounded = np.maximum(variance, 1e-5 * median)
    logvar = np.log(bounded)
    excess = logvar.var(ddof=1) - special.polygamma(1, df / 2)
    total = df * len(variance)
    if excess > 1e-12:
        shape = brentq(lambda a: special.polygamma(1, a) - excess, 1e-12, 1e14)
        prior_df = 2 * shape
        prior = np.exp(logvar.mean() - special.digamma(df / 2) + np.log(df / 2)
                       + special.digamma(shape) - np.log(shape))
        posterior = (prior_df * prior + df * variance) / (df + prior_df)
        total = min(total, df + prior_df)
    else:
        posterior = bounded.mean()
    statistic = np.abs(effect) / np.sqrt(scale * posterior)
    p = 2 * special.stdtr(total, -statistic)
    if not np.isfinite(p).all():
        raise ValueError("Non-finite moderated test. Check expression and group design.")
    order = np.argsort(p, kind="stable")
    q = np.empty_like(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    q[order] = np.minimum(1, np.minimum.accumulate(ranked[::-1])[::-1])
    return p, q, order


def _de_figures(samples, ids, y, keys, alpha, threshold, strict, effect, p, q):
    var = np.var(y, axis=1, ddof=1)
    subset = y[np.argsort(-var, kind="stable")[:500]]
    subset -= subset.mean(axis=1, keepdims=True)
    # The sample Gram eigensystem yields PC scores without forming gene loadings.
    eigen, axes = np.linalg.eigh(subset.T @ subset)
    scores = axes[:, -2:][:, ::-1] * np.sqrt(np.maximum(0, eigen[-2:][::-1]))
    pct = 100 * np.maximum(0, eigen[-2:][::-1]) / max(eigen.sum(), 1e-300)
    pca = ["PC1\tPC2", *(f"{a:.15g}\t{b:.15g}" for a, b in scores)]
    mapping = dict(line.split("\t", 1) for line in keys.splitlines()[1:] if line)
    eligible = (q < alpha if strict else q <= alpha) & (np.abs(effect) >= threshold) & (effect != 0)
    candidates = sorted(np.flatnonzero(eligible), key=lambda k: (q[k], p[k], ids[k]))
    seen, higher, lower = set(), [], []
    for k in candidates:
        key = mapping.get(ids[k], ids[k])
        if key in seen:
            continue
        seen.add(key)
        (higher if effect[k] > 0 else lower).append(k)
    heat = ["\t".join(["id", *samples])]
    for k in higher[:20] + lower[:20]:
        z = (y[k] - y[k].mean()) / np.sqrt(var[k]) if var[k] > 0 else np.zeros(len(samples))
        heat.append(ids[k] + "\t" + "\t".join(f"{v:.15g}" for v in z))
    return "\n".join(pca), "\n".join(f"{v:.15g}" for v in pct), "\n".join(heat)


def run_de(input, group, method, alpha, effect, keys, strict=False, participants=None,
           cacheFit=True, includeVisual=True):
    """Fit one contrast. All priors, weights and blocking terms are draw-specific."""
    if method not in ("limma", "voom"):
        raise ValueError("Python supports normalized log expression or count precision weights.")
    group = np.asarray(group, dtype=float)
    design = _de_design(group, participants)
    mode, blocks, df = design
    samples, ids, y = _de_input(input, len(group))
    weights = rho = None
    if method == "voom":
        if np.any(y < 0) or not np.array_equal(y, np.floor(y)):
            raise ValueError("Count precision weighting requires nonnegative integers.")
        lib = y.sum(axis=0)
        if not (lib > 0).all():
            raise ValueError("Each sample must have a positive library size.")
        keep = y.sum(axis=1) >= 10
        ids = [gene for gene, retained in zip(ids, keep) if retained]
        if len(ids) < 3:
            raise ValueError("Insufficient features after count filtering.")
        y = np.log2((y[keep] + .5) / (lib + 1) * 1e6)
        weights = _de_precision(y, group, design, lib)

    info = "Independent-sample design (~ group)."
    if mode == "fixed":
        info = "Fixed participant effects (~ patient + group), estimated within participants."
    elif mode == "blocked":
        rho, size = _de_consensus(y, group, weights, blocks, df)
        if weights is not None:
            weights = _de_precision(y, group, design, lib, rho)
        info = ("Participant-blocked GLS (~ group, block = patient) retained repeated and "
                f"singleton tissues. REML estimated consensus r = {rho:.9f} on {size} "
                "variable features spaced uniformly in matrix order.")
    fc, variance, scale, _ = _de_fit(y, group, design, weights, rho)
    p, q, order = _de_moderated(fc, variance, scale, df)
    results = ["id\tfc\tp\tq"]
    results.extend(f"{ids[i]}\t{fc[i]:.15g}\t{p[i]:.15g}\t{q[i]:.15g}" for i in order)
    pca = pct = heat = ""
    if includeVisual:
        pca, pct, heat = _de_figures(samples, ids, y, keys, alpha, effect, strict, fc, p, q)
    return dict(results="\n".join(results), fitInfo=info, runtime=f"Python {sys.version.split()[0]}",
                version=f"NumPy {np.__version__}, SciPy {scipy.__version__}", deseqLocal=None,
                pca=pca, pct=pct, heat=heat)
