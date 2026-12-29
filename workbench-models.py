"""Model and set-level statistics for single-cohort analyses."""
import sys
import numpy as np
import scipy
from scipy.special import expit
from scipy.stats import hypergeom
import sklearn


def package_versions():
    return dict(Python=sys.version.split()[0], NumPy=np.__version__, SciPy=scipy.__version__,
                **{"scikit-learn": sklearn.__version__})


def fit_ridge(train, labels, test):
    """Match the prespecified 180-step penalized logistic estimator in both engines."""
    x = np.asarray(train, dtype=float)
    y = np.asarray(labels, dtype=float)
    if x.ndim != 2 or x.shape[0] != len(y) or len(np.unique(y)) != 2:
        raise ValueError("Invalid training fold")
    center = x.mean(axis=0)
    scale = x.std(axis=0)
    divisor = np.where(scale > 1e-9, scale, np.inf)
    x = (x - center) / divisor
    held = (np.asarray(test, dtype=float) - center) / divisor
    beta = np.zeros(x.shape[1])
    bias = 0.
    rate = 2. / (len(beta) + 1.)
    for _ in range(180):
        residuals = expit(x @ beta + bias) - y
        bias -= rate * residuals.mean()
        beta -= rate * (x.T @ residuals / len(y) + .1 * beta)
    return dict(mean=center.tolist(), sd=scale.tolist(), w=beta.tolist(), bias=float(bias),
                probabilities=expit(held @ beta + bias).tolist())


def overlap_tests(tests):
    n, size, draws, overlap = np.asarray(tests, dtype=np.int64).T
    return hypergeom.sf(overlap - 1, n, size, draws).tolist()


def bootstrap_effects(expression, draws):
    x = np.asarray(expression, dtype=float)
    # Rows of draws are signed sample weights preserving whole participant blocks.
    return (x @ np.asarray(draws, dtype=float).T).tolist()


def permutation_test(scores, weights):
    """First weight row is observed. Remaining rows permute whole subject blocks."""
    x = np.asarray(scores, dtype=float)
    w = np.asarray(weights, dtype=float)
    observed = x @ w[0]
    extreme = np.zeros(len(x), dtype=int)
    for start in range(1, len(w), 256):
        sampled = x @ w[start:start + 256].T
        extreme += (np.abs(sampled) >= np.abs(observed[:, None]) - 1e-12).sum(axis=1)
    return np.column_stack((observed, (1 + extreme) / len(w))).tolist()
