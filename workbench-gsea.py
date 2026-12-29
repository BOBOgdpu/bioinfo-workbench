"""Weighted preranked enrichment with size-matched, direction-specific nulls."""
import numpy as np


def _gsea_stream(count, seed):
    """Expand the site's 32-bit LCG in blocks by composing affine updates."""
    stream = np.empty(count, dtype=np.uint32)
    scale = 2 ** 32
    factor, shift = 1664525, 1013904223
    stream[0] = (factor * seed + shift) % scale
    filled = 1
    while filled < count:
        size = min(filled, count - filled)
        block = stream[filled:filled + size]
        np.multiply(stream[:size], np.uint32(factor), out=block)
        block += np.uint32(shift)
        shift = ((factor + 1) * shift) % scale
        factor = (factor * factor) % scale
        filled += size
    return stream


def _gsea_random_sets(n, k, seed):
    # Floyd sampling, with each replicate using its own stretch of the stream.
    stream = _gsea_stream(999 * k, seed)
    ceiling = np.arange(n - k, n)
    draws = np.floor(stream.reshape(999, k) * ((ceiling+1) / 2**32)).astype(np.int32)
    # A repeated pick is replaced by the current ceiling. Such replacements
    # can collide only with a *later* pick, so resolve until every row is unique.
    while True:
        order = np.argsort(draws, axis=1, kind="stable")
        sorted_draws = np.take_along_axis(draws, order, axis=1)
        row, hit = np.nonzero(np.diff(sorted_draws, axis=1) == 0)
        if not len(row):
            return sorted_draws, int(stream[-1])
        positions = order[row, hit+1]
        draws[row, positions] = ceiling[positions]


def _gsea_walk(weights, indices):
    """Evaluate the extrema immediately before and after each ranked hit."""
    k = indices.shape[1]
    mass = weights[indices]
    total = mass.sum(axis=1, keepdims=True)
    mass[total[:, 0] == 0] = 1 / k
    np.divide(mass, total, out=mass, where=total > 0)
    cumulative = np.cumsum(mass, axis=1)
    missed = (indices - np.arange(k)) / (len(weights)-k)
    high = np.max(cumulative - missed, axis=1)
    low = np.min(cumulative - mass - missed, axis=1)
    return np.where(high >= -low, high, low)


def run_gsea(weights, sets):
    """Return one [ES, NES, nominal P] row per zero-based hit list."""
    weights = np.asarray(weights, dtype=float)
    if weights.ndim != 1 or not np.isfinite(weights).all() or np.any(weights < 0):
        raise ValueError("GSEA requires finite nonnegative rank weights.")
    by_size = {}
    for i, hits in enumerate(sets):
        if not (0 < len(hits) < len(weights)) or len(hits) > 500:
            raise ValueError("Invalid GSEA set size.")
        by_size.setdefault(len(hits), []).append(i)
    output = [None] * len(sets)
    seed = 2026
    for k, ids in by_size.items():
        indices = np.asarray([sets[i] for i in ids])
        if (indices.dtype.kind not in "iu" or np.any(indices < 0) or
                np.any(indices >= len(weights)) or np.any(np.diff(indices, axis=1) <= 0)):
            raise ValueError("GSEA hit indices must be sorted, unique and in range.")
        observed = _gsea_walk(weights, indices)
        draws, seed = _gsea_random_sets(len(weights), k, seed)
        null = _gsea_walk(weights, draws)
        for i, score in zip(ids, observed):
            tail = np.abs(null[(null >= 0) == (score >= 0)])
            normalizer = tail.mean() if len(tail) else 0
            nes = float(score/normalizer) if normalizer else None
            p = (1 + np.count_nonzero(tail >= abs(score))) / (1 + len(tail))
            output[i] = [float(score), nes, float(p)]
    return output
