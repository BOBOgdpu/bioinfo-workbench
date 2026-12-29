"""One training split of the single-cohort senescence survival grid."""

from functools import lru_cache
import numpy as np


def survival_split(tsv, grid, p, seed):
    # Held-out outcomes are masked by the caller. Their predictors are only
    # transformed with training parameters, then scored with fitted models.
    n = tsv.strip().count("\n") + 1
    data = np.fromstring(tsv, dtype=float, sep=" ").reshape(n, -1)
    rows = np.flatnonzero(data[:, 0] == 1)
    rows = rows[np.argsort(-data[rows, 1], kind="stable")]
    time, event = data[rows, 1], data[rows, 2]
    deaths = int(event.sum())
    if not deaths:
        raise ValueError("No training deaths.")
    raw = data[:, 3:]
    means = raw[rows].mean(axis=0)
    sd = raw[rows].std(axis=0, ddof=1)
    sd[sd <= np.finfo(float).eps * np.maximum(1, abs(means)) * len(rows)] = 0
    all_x = (raw - means) / np.where(sd > 0, sd, 1)
    X = all_x[rows]

    # Breslow ties: a jump at the last row of each tied time includes the
    # entire risk set. Reverse cumulative jumps avoid a quadratic risk matrix.
    last = np.r_[time[:-1] != time[1:], True]
    d = np.zeros(len(rows))
    d[last] = np.diff(np.r_[0, np.cumsum(event)[last]])

    def moments(x, beta, diagonal=False):
        eta = x @ beta
        if not (abs(eta).max() <= 300):
            return None
        risk = np.exp(eta)
        denom = np.cumsum(risk)
        weight = risk * np.cumsum((d / denom)[::-1])[::-1]
        mu = np.cumsum(x * risk[:, None], axis=0) / denom[:, None]
        if diagonal:
            info = weight @ (x*x) - d @ (mu*mu)
        else:
            info = x.T @ (x * weight[:, None]) - mu.T @ (mu * d[:, None])
        return event @ eta - d @ np.log(denom), x.T @ (event - weight), info

    _, score, info = moments(X, np.zeros(X.shape[1]), True)
    z = np.divide(score, np.sqrt(np.maximum(info, 0)), out=np.zeros_like(score), where=info > 1e-12)
    z[sd == 0] = 0
    limit = min(30, max(3, deaths // 4))
    genes = np.flatnonzero(sd[:p] > 0)
    selected = tuple(genes[np.argsort(-abs(z[genes]), kind="stable")[:limit]])
    clinical = tuple(p + np.flatnonzero(sd[p:] > 0))

    def penalized(x, alpha, parameter):
        """Accelerated proximal gradient on negative log likelihood per death."""
        def loss(beta, gradient=False):
            eta = x @ beta
            if not (abs(eta).max() <= 300):
                if gradient:
                    raise ValueError("Cox predictors diverged")
                return np.inf
            risk = np.exp(eta)
            denom = np.cumsum(risk)
            value = (d @ np.log(denom) - event @ eta) / deaths
            if not gradient:
                return value
            weight = risk * np.cumsum((d / denom)[::-1])[::-1]
            return value, x.T @ (weight - event) / deaths

        beta = current = np.zeros(x.shape[1])
        lam = parameter * abs(loss(beta, True)[1]).max() / alpha if alpha else parameter
        step, momentum = 1., 0
        for _ in range(200):
            value, grad = loss(current, True)
            while step >= 1e-12:
                u = current - step * grad
                nxt = np.sign(u) * np.maximum(0, abs(u) - step*lam*alpha) / (1 + step*lam*(1-alpha))
                change = nxt - current
                norm = change @ change
                if loss(nxt) <= value + grad @ change + norm / (2*step) + 1e-12:
                    break
                step /= 2
            else:
                raise ValueError("Cox line search failed")
            if norm < 1e-10 * step**2:
                return nxt, lam
            momentum = 0 if change @ (nxt-beta) < 0 else momentum + 1
            current = nxt + momentum / (momentum + 3) * (nxt-beta)
            beta = nxt
            step = min(2, 1.2*step)
        raise ValueError("Penalized Cox did not converge")

    def cox(x):
        beta = np.zeros(x.shape[1])
        current = moments(x, beta)
        for _ in range(30):
            if current is None:
                return None
            ll, score, info = current
            if not beta.size:
                return beta, -2*ll
            try:
                chol = np.linalg.cholesky(info)
                if np.min(np.diag(chol)) <= 1e-5:
                    return None
                delta = np.linalg.solve(chol.T, np.linalg.solve(chol, score))
            except np.linalg.LinAlgError:
                return None
            if abs(delta).max() < 1e-7:
                return beta, 2 * (len(beta) - ll)
            for i in range(11):
                trial = beta + delta * (0.5**i)
                current = moments(x, trial)
                if current is not None and current[0] >= ll - 1e-10:
                    beta = trial
                    break
            else:
                return None
        return None

    @lru_cache(maxsize=None)
    def subset_cox(cols):
        return cox(X[:, cols])

    def stepwise(cols, direction):
        active = () if direction == "forward" else cols
        model = subset_cox(active)
        if model is None:
            raise ValueError("StepCox starting model is singular or did not converge")
        while True:
            best, chosen = model, active
            for j in cols:
                if (direction == "forward" and j in active) or (direction == "backward" and j not in active):
                    continue
                subset = tuple(k for k in cols if (k in active) != (k == j))
                candidate = subset_cox(subset)
                if candidate is not None and candidate[1] < best[1] - 1e-8:
                    best, chosen = candidate, subset
            if best is model:
                break
            active, model = chosen, best
        if not active:
            raise ValueError("StepCox AIC selected the null model")
        beta = np.zeros(len(cols))
        beta[[cols.index(j) for j in active]] = model[0]
        return beta, "AIC " + direction

    def cox_boost(x):
        beta = np.zeros(x.shape[1])
        penalty = 9 * deaths
        steps = 0
        for _ in range(100):
            stats = moments(x, beta, True)
            if stats is None:
                raise ValueError("CoxBoost diverged")
            _, score, info = stats
            gain = score**2 / (info + penalty)
            j = gain.argmax()
            if gain[j] < 1e-14:
                break
            beta[j] += score[j] / (info[j] + penalty)
            steps += 1
        return beta, f"{steps} steps, penalty={penalty}"

    def pls_cox(x):
        residual = x.copy()
        scores = np.empty((len(x), 0))
        directions, loadings = [], []
        for _ in range(min(2, x.shape[1])):
            weights = np.zeros(x.shape[1])
            for j in range(len(weights)):
                fit = cox(np.column_stack((scores, residual[:, j])))
                if fit is not None:
                    weights[j] = fit[0][-1]
            norm = np.linalg.norm(weights)
            if norm < 1e-10:
                break
            w = weights / norm
            component = residual @ w
            ss = component @ component
            if ss < 1e-10:
                break
            direction = w.copy()
            for loading, vector in zip(loadings, directions):
                direction -= (loading @ w) * vector
            loading = residual.T @ component / ss
            scores = np.column_stack((scores, component))
            residual -= np.outer(component, loading)
            directions.append(direction)
            loadings.append(loading)
        model = cox(scores)
        if not directions or model is None:
            raise ValueError("Cox-PLS components are not estimable")
        return np.array(directions).T @ model[0], f"{len(directions)} Cox-PLS components"

    def super_pc(x, cols):
        chosen = np.argsort(-abs(z[list(cols)]), kind="stable")[:(len(cols)+1)//2]
        loading = np.zeros(len(cols))
        xp = x[:, chosen]
        loading[chosen] = np.linalg.eigh(xp.T @ xp)[1][:, -1]
        model = cox((x @ loading)[:, None])
        if model is None:
            raise ValueError("SuperPC component is not estimable")
        return loading * model[0][0], f"top {len(chosen)} by |Cox z|, PC1"

    @lru_cache(maxsize=None)
    def train(kind, cols, alpha=None, parameter=None):
        if not cols:
            raise ValueError("Empty training subset")
        x = X[:, cols]
        penalty, tuning = "-", "-"
        if alpha is not None:
            beta, penalty = penalized(x, alpha, parameter)
        elif kind.startswith("StepCox["):
            beta, tuning = stepwise(cols, kind[8:-1])
        elif kind == "CoxBoost":
            beta, tuning = cox_boost(x)
        elif kind == "plsRcox":
            beta, tuning = pls_cox(x)
        elif kind == "SuperPC":
            beta, tuning = super_pc(x, cols)
        elif kind in ("RSF", "GBM", "survival-SVM"):
            fit = _surv_nonlinear(kind, x, time, event, seed, all_x[:, cols])
            if not fit["converged"]:
                raise ValueError(kind + " did not converge")
            return fit
        else:
            raise ValueError("Unknown survival learner " + kind)
        return dict(beta=beta, parameter=tuning, penalty=penalty)

    @lru_cache(maxsize=None)
    def choose(inputs, selector):
        if inputs == "clinical":
            return clinical
        if inputs == "combined":
            return selected + clinical
        if selector == "-":
            return selected
        fit = train(selector, selected, 1, .45) if selector == "Lasso" else train(selector, selected)
        weights = abs(fit["beta"] if "beta" in fit else fit["importance"])
        idx = np.flatnonzero(weights > 1e-12)
        if selector == "RSF":
            idx = idx[np.argsort(-weights[idx], kind="stable")[:(len(selected)+1)//2]]
        return tuple(selected[i] for i in idx)

    def csv(values):
        return ",".join(map(str, values))

    @lru_cache(maxsize=None)
    def output(kind, cols, alpha, parameter):
        fit = train(kind, cols, alpha, parameter)
        center = slope = "-"
        if "beta" in fit:
            mode, weights = "beta", fit["beta"]
            scores = all_x[:, cols] @ weights
        else:
            mode, weights = "importance", fit["importance"]
            scores = fit["scores"]
            if kind != "GBM":
                center = scores[rows].mean()
                scale = scores[rows].std(ddof=1)
                if not scale > 1e-12:
                    raise ValueError("Constant or invalid training scores")
                beta, _ = penalized(((scores[rows]-center)/scale)[:, None], 0, .1)
                slope = beta[0] / scale
                if not slope > 0:
                    raise ValueError("Unstable Cox calibration of training scores")
                scores = (scores-center) * slope
        if not np.all(np.isfinite(weights)) or not np.any(abs(weights) > 1e-12):
            raise ValueError(kind + " retained no informative predictors")
        fields = ["ok", csv(cols), fit["parameter"], fit.get("penalty", "-"), mode,
                  csv(weights), csv(scores), center, slope, fit.get("state") or "-"]
        return "\t".join(map(str, fields))

    lines = ["\t".join(map(csv, [means, sd, z]))]
    for request in grid.splitlines():
        inputs, selector, kind, alpha, parameter = request.split("\t")
        try:
            cols = choose(inputs, selector)
            lines.append(output(kind, cols, None if alpha == "-" else float(alpha),
                                None if parameter == "-" else float(parameter)))
        except (ValueError, FloatingPointError, RuntimeError, np.linalg.LinAlgError) as exc:
            lines.append("error\t" + " ".join(str(exc).split())[:200])
    return "\n".join(lines)


def survival_metrics(mode, matrix, targets):
    """Validation is separate from fitting. Rows are endpoints followed by predictions."""
    from math import erfc

    x = np.asarray(matrix, dtype=float)
    if mode == "screen":
        p = np.array([erfc(abs(z)/np.sqrt(2)) for z in x[0]])
        q = np.minimum.accumulate((p*len(p)/np.arange(1, len(p)+1))[::-1])[::-1]
        return np.column_stack((p, np.minimum(1, q))).tolist()

    t, e = x[:2]
    n = len(t)
    scores = x[2:]
    if mode == "concordance":
        # At a tied time an event precedes censoring. Tied deaths are incomparable.
        credit = np.zeros(len(scores))
        pairs = 0
        for i in np.flatnonzero(e):
            mask = (t > t[i]) | ((t == t[i]) & (e == 0))
            pairs += mask.sum()
            other = scores[:, mask]
            own = scores[:, i, None]
            credit += (own > other).sum(axis=1) + .5*(own == other).sum(axis=1)
        return [[int(pairs), float(c), float(c/pairs) if pairs else -1] for c in credit]

    if mode == "baseline":
        # Validation times and event indicators arrive masked as zero.
        train = np.flatnonzero(t > 0)
        train = train[np.argsort(-t[train], kind="stable")]
        times, count = np.unique(t[train], return_counts=True)
        end = np.cumsum(count[::-1])-1
        deaths = np.diff(np.r_[0, np.cumsum(e[train])[end]])[::-1]
        out = []
        for eta in scores:
            z = eta[train]
            mu, cutoff, sd = np.mean(z), np.median(z), np.std(z, ddof=1)
            denom = np.cumsum(np.exp(z))[end][::-1]
            hazard = np.cumsum(deaths/denom)
            h = np.r_[0, hazard][np.searchsorted(times, targets, side="right")]
            prob = np.zeros((len(h), n))
            with np.errstate(over="ignore"):
                keep = h > 0
                prob[keep] = -np.expm1(-h[keep, None]*np.exp(eta))
            relative = (eta-mu)/sd if sd else eta*0
            out.append(np.r_[cutoff, mu, sd, (cutoff-mu)/sd if sd else 0,
                             hazard[deaths > 0], relative, prob.ravel()].tolist())
        return out

    def risk_table(mask):
        times, index, count = np.unique(t[mask], return_inverse=True, return_counts=True)
        deaths = np.bincount(index, weights=e[mask], minlength=len(count))
        risk = np.cumsum(count[::-1])[::-1]
        survival = np.cumprod(1-deaths/risk)
        return times, count, deaths, risk, survival

    times, count, deaths, risk, _ = risk_table(np.ones(n, dtype=bool))
    surv = np.cumprod(np.divide(risk-count, risk-deaths,
                               out=np.ones_like(deaths), where=risk > deaths))
    if mode == "horizons":
        def horizon(a):
            cases, controls = np.sum((t <= a) & (e > 0)), np.sum(t > a)
            g = np.r_[1, surv][np.searchsorted(times, a, side="right")]
            if a < targets[0] and cases >= 5 and controls >= 5 and g >= .05:
                return [float(a), int(cases), int(controls), float(g)]
        valid = [h for h in map(horizon, (12, 36, 60)) if h]
        if valid:
            return valid
        center = np.median(t[e > 0])
        for a in sorted(times[deaths > 0], key=lambda v: abs(v-center)):
            candidate = horizon(a)
            if candidate:
                return [candidate]
        return [[0, 0, 0, 0]]

    if mode != "summary":
        raise ValueError("Invalid validation mode")
    # Numeric row tags encode KM curves, log-rank, horizon metrics, ROC, DCA
    # and calibration respectively. Each horizon has a one-based index.
    high = scores[0] > 0
    out = []
    for tag, subset in ((1, high), (2, ~high)):
        out.append([tag, 0, 1, int(subset.sum()), 0, 0])
        tt, total, d, r, s = risk_table(subset)
        out.extend(np.column_stack((np.full(len(tt), tag), tt, s, r, d, total-d)).tolist())
    high_n = np.bincount(np.searchsorted(times, t[high]), minlength=len(times))
    f = np.cumsum(high_n[::-1])[::-1]/risk
    delta = e[high].sum()-deaths @ f
    variance = np.sum(deaths*f*(1-f)*(risk-deaths)/np.maximum(1, risk-1))
    chi = delta**2/variance if variance > 0 else -1
    out.append([3, float(chi), erfc(np.sqrt(chi/2)) if chi >= 0 else -1, 0, 0, 0])

    g = np.r_[1, surv]
    before = g[np.searchsorted(times, t)]
    for j, a in enumerate(targets, 1):
        pred = scores[j]
        positive = ((t <= a) & (e > 0))/before
        negative = (t > a)/g[np.searchsorted(times, a, side="right")]
        cases, controls = positive.sum(), negative.sum()
        use = np.flatnonzero((positive+negative) > 0)
        order = use[np.argsort(-pred[use], kind="stable")]
        end = np.r_[np.diff(pred[order]) != 0, True]
        fp = np.r_[0, np.minimum(1, np.cumsum(negative[order])[end]/controls)]
        tp = np.r_[0, np.minimum(1, np.cumsum(positive[order])[end]/cases)]
        auc = np.sum(np.diff(fp)*(tp[1:]+tp[:-1])/2)
        brier = np.mean(positive*(1-pred)**2 + negative*pred**2)
        out.append([4, j, float(auc), float(brier), 0, 0])
        out.extend([5, j, float(u), float(v), 0, 0] for u, v in zip(fp, tp))
        for k in range(1, 81):
            threshold = k/100
            cost = threshold/(1-threshold)
            benefit = np.sum((positive-negative*cost)[pred >= threshold])/n
            out.append([6, j, threshold, float(benefit), float((cases-controls*cost)/n), 0])

        order = np.argsort(pred, kind="stable")
        bins = min(5, max(2, n//15))
        start = 0
        for k in range(1, bins+1):
            stop = int(k*n/bins + .5)
            if stop <= start:
                continue
            while stop < n and pred[order[stop-1]] == pred[order[stop]]:
                stop += 1
            members = order[start:stop]
            tt, _, _, _, s = risk_table(members)
            observed = 1-np.r_[1, s][np.searchsorted(tt, a, side="right")]
            if tt[-1] >= a or observed == 1:
                out.append([7, j, float(pred[members].mean()), float(observed), len(members), 0])
            start = stop
    return out
