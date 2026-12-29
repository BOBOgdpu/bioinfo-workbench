"""Nonlinear survival learners. Targets and split statistics use training rows only."""
import json
import math
import numpy as np


def _surv_tree_rng(seed):
    """Match the original forest's deterministic xorshift32 stream."""
    state = int(seed) & 0xFFFFFFFF or 0x9E3779B9
    while True:
        state ^= (state << 13) & 0xFFFFFFFF
        state ^= state >> 17
        state ^= (state << 5) & 0xFFFFFFFF
        yield state / 4294967296


def _surv_tree_rank_svm(x, time, events, prediction, save):
    # Earlier failures can be paired with same-day censored observations.
    eligible = (time[:, None] < time) | ((time[:, None] == time) & (events == 0))
    early, late = np.nonzero((events[:, None] == 1) & eligible)
    count = len(early)
    if not count:
        raise ValueError("Survival SVM: no comparable pairs")

    def objective(w):
        scores = x @ w
        margin = np.maximum(0, 1 - scores[early] + scores[late])
        residual = np.bincount(late, margin, len(x)) - np.bincount(early, margin, len(x))
        loss = 0.5 * (w @ w) + (margin @ margin) / count
        return loss, w + x.T @ residual * (2/count)

    # Inverse BFGS with Armijo step selection in the screened feature space.
    weights = np.zeros(x.shape[1])
    inverse = np.eye(len(weights))
    loss, grad = objective(weights)
    for _ in range(80):
        if grad @ grad <= 1e-12:
            break
        direction = -(inverse @ grad)
        slope = direction @ grad
        step = 1.0
        while step > 1e-12:
            trial = weights + step * direction
            new_loss, new_grad = objective(trial)
            if new_loss <= loss + 1e-4 * step * slope:
                break
            step *= 0.5
        else:
            break
        s, y = trial - weights, new_grad - grad
        sy = s @ y
        if sy > 1e-15:
            hy = inverse @ y
            inverse += ((1 + y @ hy / sy) * np.outer(s, s) - np.outer(hy, s) - np.outer(s, hy)) / sy
        weights, loss, grad = trial, new_loss, new_grad
    state = {"kind": "survival-SVM", "coefficients": weights.tolist()}
    return {
        "importance": np.abs(weights), "scores": prediction @ weights,
        "parameter": f"Linear survival-SVM, L2, mean squared hinge, C=1, pairs={count}",
        "converged": bool(grad @ grad <= 1e-12),
        "state": json.dumps(state, separators=(",", ":")) if save else None,
    }


def _surv_tree_risk_sets(t, events):
    first = np.r_[0, np.flatnonzero(np.diff(t)) + 1]
    return first, np.add.reduceat(events, first), len(t) - first


def _surv_tree_cut(lower, upper):
    """Keep exact out-of-bag midpoints on the left despite scaling roundoff."""
    midpoint = (lower + upper) / 2
    cut = midpoint + np.minimum((upper-lower)/4, 1e-14 * np.maximum(1, np.abs(midpoint)))
    return np.where(cut < upper, cut, lower)


def _surv_tree_rank_split(block, events, groups, features, leaf):
    """Evaluate the log-rank gain for all proposed cuts, accounting for tied events."""
    candidates, thresholds = [], []
    for j in features:
        values = np.sort(block[:, j])
        cuts = np.flatnonzero(np.diff(values) > 0) + 1
        cuts = cuts[(cuts >= leaf) & (cuts <= len(block) - leaf)]
        if len(cuts) > 16:
            cuts = cuts[((np.arange(16) + 0.5) * len(cuts) / 16).astype(int)]
        thresholds.extend(_surv_tree_cut(values[cuts-1], values[cuts]))
        candidates.extend([j] * len(cuts))
    if not candidates:
        return None
    first, deaths, risk = groups
    left = block[:, candidates] <= thresholds
    left_risk = np.cumsum(left[::-1], axis=0)[::-1][first]
    observed = (events[:, None] * left).sum(axis=0)
    expected = (deaths[:, None] * left_risk / risk[:, None]).sum(axis=0)
    factor = deaths * (risk - deaths) / (risk.astype(float)**2 * np.maximum(1, risk-1))
    variance = (factor[:, None] * left_risk * (risk[:, None] - left_risk)).sum(axis=0)
    valid = (observed > 0) & (observed < deaths.sum()) & (variance > 0)
    gain = np.divide((observed - expected)**2, variance, out=np.zeros_like(expected), where=valid)
    # Keep seeded feature order for ties, including floating point near-ties.
    best = np.argmax(gain >= gain.max() * (1 - 1e-12))
    if gain[best] > 1e-14:
        return candidates[best], float(thresholds[best]), gain[best]


def _surv_tree_regression_split(block, residual, leaf):
    """Maximize squared-error reduction over distinct adjacent values."""
    order = np.argsort(block.T, axis=1, kind="stable")
    values = np.take_along_axis(block.T, order, axis=1)
    n = len(block)
    positions = np.arange(leaf, n-leaf+1)
    cumulative = np.cumsum(residual[order], axis=1)
    gain = (cumulative[:, positions-1] - cumulative[0, -1] * positions / n)**2 * n
    gain /= positions * (n - positions)
    gain[values[:, positions-1] == values[:, positions]] = 0
    best = np.argmax(gain >= gain.max() * (1 - 1e-12))
    j, column = np.unravel_index(best, gain.shape)
    if gain[j, column] > 1e-14:
        idx = positions[column]
        cut = _surv_tree_cut(values[j, idx-1], values[j, idx])
        return int(j), float(cut), gain[j, column]


def _surv_nonlinear(kind, X, time, event, seed, all_x):
    x = np.asarray(X, dtype=float)
    t = np.asarray(time, dtype=float)
    events = np.asarray(event, dtype=float)
    prediction = np.asarray(all_x, dtype=float)
    n, p = x.shape
    if not p or t.shape != (n,) or events.shape != (n,) or prediction.shape[1] != p:
        raise ValueError("Invalid survival matrix dimensions")
    if (not np.isfinite(x).all() or not np.isfinite(prediction).all() or
            not np.isfinite(t).all() or np.any(t < 0) or not np.isin(events, [0, 1]).all()):
        raise ValueError("Invalid survival observation")
    if not events.any():
        raise ValueError("No observed deaths")
    save = n == len(prediction)
    if kind == "survival-SVM":
        return _surv_tree_rank_svm(x, t, events, prediction, save)
    if kind not in ("RSF", "GBM"):
        raise ValueError(f"Unknown survival learner: {kind}")

    forest = kind == "RSF"
    importance = np.zeros(p)
    train = np.arange(n)
    if forest:
        count, scale, depth_limit = 64, 1 / 64, 8
        mtry = math.ceil(math.sqrt(p))
        leaf = max(3, math.ceil(n * 0.03))
        parameter = f"RSF 64 bootstrap trees, log-rank, mtry={mtry}, leaf≥{leaf}, depth≤8, ≤16 cuts, Nelson–Aalen mortality"
        random = _surv_tree_rng(seed)
        chrono = np.lexsort((-events, t))
        failures = np.unique(t[events == 1])
        remaining = len(failures) - np.searchsorted(failures, t)
    else:
        count, scale, depth_limit = 60, 0.05, 2
        leaf = max(3, math.ceil(n * 0.05))
        parameter = f"Cox GBM 60 trees, depth≤2, rate=0.05, leaf≥{leaf}, Breslow"
        chrono = np.lexsort((-events, t))
        first, deaths, _ = _surv_tree_risk_sets(t[chrono], events[chrono])
        repeat = np.diff(np.r_[first, n])
        fitted = np.zeros(n)
        gradient = np.zeros(n)

    scores = np.zeros(len(prediction))
    trees = []

    def grow(rows, targets, depth):
        split = None
        if forest:
            groups = _surv_tree_risk_sets(t[rows], events[rows])
        if len(rows) >= 2*leaf and depth < depth_limit:
            if forest:
                pool = list(range(p))
                features = [pool.pop(int(next(random) * len(pool))) for _ in range(mtry)]
                split = _surv_tree_rank_split(x[rows], events[rows], groups, features, leaf)
            else:
                split = _surv_tree_regression_split(x[rows], gradient[rows], leaf)
        if split is None:
            if forest:
                # Integrate the terminal Nelson–Aalen curve over training failure times.
                start, d, risk = groups
                value = np.sum(d / risk * remaining[rows[start]])
            else:
                value = gradient[rows].mean()
                fitted[rows] += scale * value
            scores[targets] += scale * value
            return {"value": float(value)} if save else None
        j, cut, gain = split
        importance[j] += gain / count if forest else gain
        left = x[rows, j] <= cut
        go_left = prediction[targets, j] <= cut
        a = grow(rows[left], targets[go_left], depth+1)
        b = grow(rows[~left], targets[~go_left], depth+1)
        return {"feature": j, "cut": cut, "left": a, "right": b} if save else None

    for _ in range(count):
        if forest:
            bag = np.fromiter((int(next(random)*n) for _ in range(n)), dtype=int, count=n)
            train = np.repeat(chrono, np.bincount(bag, minlength=n)[chrono])
        else:
            # Negative gradient of the Breslow negative partial log likelihood.
            risk = np.exp(fitted[chrono] - fitted.max())
            denominator = np.cumsum(risk[::-1])[::-1][first]
            hazard = np.cumsum(deaths/denominator)
            gradient[chrono] = events[chrono] - risk * np.repeat(hazard, repeat)
        tree = grow(train, np.arange(len(prediction)), 0)
        if save:
            trees.append(tree)
    if not np.any(importance > 0):
        raise ValueError(f"{kind}: no informative splits")
    state = {"kind": kind, "trees": trees, "scale": scale}
    return {
        "importance": importance, "scores": scores, "parameter": parameter,
        "converged": True, "state": json.dumps(state, separators=(",", ":")) if save else None,
    }
