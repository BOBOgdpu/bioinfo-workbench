"""Statistical calculations for optional bulk analyses."""
import numpy as np
from scipy.stats import false_discovery_control, fisher_exact, hypergeom


def response_fisher(table):
    """Conditional two-sided test of observed binary response counts."""
    return float(fisher_exact(table, alternative="two-sided").pvalue)


def cmap_scores(matrix):
    """Signed cosine and joint evidence for reversing both query directions."""
    data = np.asarray(matrix, dtype=float)
    if data.ndim != 2 or data.shape[1] != 8 or not len(data):
        raise ValueError("Invalid LINCS overlap matrix")
    if np.any(~np.isfinite(data)) or np.any(data < 0) or np.any(data != np.floor(data)):
        raise ValueError("Invalid LINCS overlap counts")
    n, up, down, induced, repressed, rev_up, rev_down, same = data.astype(np.int64).T
    if (np.any(up + down > n) or np.any(data[:, 1:5] == 0) or
            np.any(induced > n) or np.any(repressed > n) or
            np.any(rev_up > np.minimum(up, repressed)) or
            np.any(rev_down > np.minimum(down, induced))):
        raise ValueError("Inconsistent LINCS signature sizes")
    value = (same - rev_up - rev_down) / np.sqrt((up + down) * (induced + repressed))
    p_up = hypergeom.sf(rev_up - 1, n, repressed, up)
    p_down = hypergeom.sf(rev_down - 1, n, induced, down)
    joint = np.maximum(p_up, p_down)
    adjusted = false_discovery_control(joint, method="bh")
    return np.column_stack((value, p_up, p_down, joint, adjusted)).tolist()


def tide_scores(matrix):
    """One row per mapped gene. Missing reference weights have an explicit mask."""
    data = np.asarray(matrix, dtype=float)
    if data.ndim != 2 or data.shape[1] < 9 or not np.isfinite(data).all():
        raise ValueError("Invalid TIDE matrix")
    ctl = data[:, 0] == 1
    if ctl.sum() != 5:
        raise ValueError("TIDE requires five cytotoxic lymphocyte markers")
    # Subtract a baseline first to center constant measurements at exactly zero.
    centered = data[:, 7:] - data[:, 7:8]
    centered -= centered.mean(axis=1, keepdims=True)

    def correlate(mask, weights, scale):
        matched = mask == 1
        if matched.sum() < 1000 or scale <= 0:
            raise ValueError("Insufficient TIDE coverage or invalid reference scale")
        expr = centered[matched]
        expr -= expr.mean(axis=0)
        reference = weights[matched] - weights[matched].mean()
        denominator = np.linalg.norm(reference) * np.linalg.norm(expr, axis=0)
        if np.any(denominator == 0):
            raise ValueError("Undefined TIDE correlation for a constant profile")
        return (reference @ expr) / denominator / scale

    dysfunction = correlate(data[:, 1], data[:, 2], data[0, 5])
    exclusion = correlate(data[:, 3], data[:, 4], data[0, 6])
    high = (centered[ctl] > 0).all(axis=0)
    score = np.where(high, dysfunction, exclusion)
    return np.column_stack((high, dysfunction, exclusion, score)).tolist()
