'use strict';

// Training-only solvers. X contains rows of already standardized expression.
// All coefficients are returned in that original standardized feature space.
function senSpecial(kind, X, time, event) {
  const n = X.length;
  const p = X[0]?.length;
  if (!p || time.length !== n || event.length !== n) throw Error('Invalid Cox design.');
  const indices = Array.from({length: p}, (_, j) => j);
  const order = Array.from({length: n}, (_, i) => i).sort((a, b) => time[b] - time[a]);
  const rows = order.map(i => X[i]);
  const died = order.map(i => event[i]);
  const deaths = died.reduce((sum, d) => sum + d, 0);
  if (!deaths) throw Error('No training deaths.');

  // The risk set includes everyone observed through the tied event time.
  const ties = new Int32Array(n);
  for (let i = 0; i < n;) {
    const t = time[order[i]];
    let count = 0;
    while (i < n && time[order[i]] === t) count += died[i++];
    ties[i - 1] = count;
  }

  function dot(a, b) {
    let sum = 0;
    for (let j = 0; j < a.length; j++) sum += a[j] * b[j];
    return sum;
  }

  // Breslow partial log likelihood, score and observed information.
  // Componentwise boosting only requires the diagonal of the information.
  function moments(x, beta, diagonal = false) {
    const k = beta.length;
    const score = new Float64Array(k);
    const first = new Float64Array(k);
    const second = new Float64Array(diagonal ? k : k * k);
    const info = new Float64Array(second.length);
    let loglik = 0, risk = 0;
    for (let i = 0; i < n; i++) {
      const values = x[i];
      const eta = dot(beta, values);
      if (!Number.isFinite(eta) || Math.abs(eta) > 300) return null;
      const weight = Math.exp(eta);
      risk += weight;
      loglik += died[i] * eta;
      for (let j = 0; j < k; j++) {
        const weighted = weight * values[j];
        first[j] += weighted;
        score[j] += died[i] * values[j];
        if (diagonal) second[j] += weighted * values[j];
        else for (let l = 0; l <= j; l++) second[j*k+l] += weighted * values[l];
      }
      const d = ties[i];
      if (!d) continue;
      loglik -= d * Math.log(risk);
      for (let j = 0; j < k; j++) {
        const mean = first[j] / risk;
        score[j] -= d * mean;
        if (diagonal) info[j] += d * (second[j]/risk - mean*mean);
        else for (let l = 0; l <= j; l++) {
          info[j*k+l] += d * (second[j*k+l] - mean*first[l]) / risk;
        }
      }
    }
    return {loglik, score, info};
  }

  // Cholesky solve in place. Non-estimable models must not win on their AIC.
  function solve(info, score) {
    const k = score.length;
    for (let i = 0; i < k; i++) {
      for (let j = 0; j <= i; j++) {
        let value = info[i*k+j];
        for (let l = 0; l < j; l++) value -= info[i*k+l] * info[j*k+l];
        if (i === j) {
          if (!(value > 1e-10)) return null;
          info[i*k+i] = Math.sqrt(value);
        } else info[i*k+j] = value / info[j*k+j];
      }
      for (let j = 0; j < i; j++) score[i] -= info[i*k+j] * score[j];
      score[i] /= info[i*k+i];
    }
    for (let i = k - 1; i >= 0; i--) {
      for (let j = i + 1; j < k; j++) score[i] -= info[j*k+i] * score[j];
      score[i] /= info[i*k+i];
    }
    return score;
  }

  function fit(x) {
    let beta = Array(x[0].length).fill(0);
    let current = moments(x, beta);
    for (let iter = 0; iter < 30 && current; iter++) {
      const delta = solve(current.info, current.score);
      if (!delta) return null;
      if (Math.max(0, ...delta.map(Math.abs)) < 1e-7) {
        return {beta, aic: 2 * (beta.length - current.loglik)};
      }
      let next = null;
      for (let step = 1; step >= 1/1024; step /= 2) {
        const trial = beta.map((b, j) => b + step * delta[j]);
        const stats = moments(x, trial);
        if (stats && stats.loglik >= current.loglik - 1e-10) {
          beta = trial;
          next = stats;
          break;
        }
      }
      current = next;
    }
    return null;
  }

  function stepwise(direction) {
    const fits = new Map();
    function evaluate(active) {
      const key = active.join(',');
      if (!fits.has(key)) fits.set(key, fit(rows.map(row => active.map(j => row[j]))));
      return fits.get(key);
    }
    let active = direction === 'forward' ? [] : indices;
    let model = evaluate(active);
    if (!model) throw Error('StepCox starting model is singular or did not converge.');
    while (true) {
      let best = model, next = active;
      for (const j of indices) {
        const drop = active.includes(j);
        if (direction === 'forward' && drop) continue;
        if (direction === 'backward' && !drop) continue;
        const subset = drop ? active.filter(k => k !== j) : [...active, j].sort((a, b) => a - b);
        const candidate = evaluate(subset);
        if (candidate && candidate.aic < best.aic - 1e-8) {
          best = candidate;
          next = subset;
        }
      }
      if (best === model) break;
      model = best;
      active = next;
    }
    if (!active.length) throw Error('StepCox AIC selected the null model.');
    const beta = Array(p).fill(0);
    active.forEach((j, k) => { beta[j] = model.beta[k]; });
    return {beta, parameter: 'AIC ' + direction, converged: true};
  }

  function boost() {
    const beta = Array(p).fill(0);
    const penalty = 9 * deaths;
    let steps = 0;
    for (; steps < 100; steps++) {
      const stats = moments(rows, beta, true);
      if (!stats) throw Error('CoxBoost produced non-finite risk.');
      let best = -1, gain = 0;
      for (const j of indices) {
        const improvement = stats.score[j] ** 2 / (stats.info[j] + penalty);
        if (improvement > gain) {
          best = j;
          gain = improvement;
        }
      }
      if (gain < 1e-14) break;
      beta[best] += stats.score[best] / (stats.info[best] + penalty);
    }
    if (!steps) throw Error('No informative CoxBoost component.');
    return {beta, parameter: steps + ' steps, penalty=' + penalty, converged: true};
  }

  // Cox-PLS: estimate each weight conditional on existing components, then
  // deflate X. Track the corresponding directions in the original design.
  function pls() {
    const residual = rows.map(row => Array.from(row));
    const scores = rows.map(() => []);
    const directions = [], loadings = [];
    for (let k = 0; k < Math.min(p, 2); k++) {
      const weights = indices.map(j => {
        const model = fit(scores.map((s, i) => [...s, residual[i][j]]));
        return model ? model.beta[k] : 0;
      });
      const norm = Math.hypot(...weights);
      if (norm < 1e-10) break;
      const w = weights.map(v => v / norm);
      const component = residual.map(row => dot(row, w));
      const ss = dot(component, component);
      if (ss < 1e-10) break;
      const direction = w.slice();
      for (let h = 0; h < k; h++) {
        const projection = dot(loadings[h], w);
        for (const j of indices) direction[j] -= projection * directions[h][j];
      }
      const loading = indices.map(j =>
        residual.reduce((sum, row, i) => sum + row[j] * component[i], 0) / ss);
      for (let i = 0; i < n; i++) {
        scores[i].push(component[i]);
        for (const j of indices) residual[i][j] -= component[i] * loading[j];
      }
      directions.push(direction);
      loadings.push(loading);
    }
    const model = directions.length && fit(scores);
    if (!model) throw Error('Cox-PLS component model is not estimable.');
    const beta = indices.map(j => model.beta.reduce((sum, b, k) => sum + b * directions[k][j], 0));
    return {beta, parameter: directions.length + ' Cox-PLS components', converged: true};
  }

  function supervisedPC() {
    const stats = moments(rows, Array(p).fill(0), true);
    const z = indices.map(j => stats.info[j] > 1e-10 ? Math.abs(stats.score[j]) / Math.sqrt(stats.info[j]) : 0);
    const selected = indices.slice().sort((a, b) => z[b] - z[a]).slice(0, Math.ceil(p / 2));
    const gram = selected.map(j => selected.map(k =>
      rows.reduce((sum, row) => sum + row[j] * row[k], 0)));
    const vectors = selected.map(j => selected.map(k => Number(j === k)));
    // Symmetric Jacobi eigensolver on the small screened Gram matrix.
    for (let sweep = 0; sweep < 50; sweep++) {
      let changed = false;
      for (let a = 0; a < gram.length; a++) {
        for (let b = a + 1; b < gram.length; b++) {
          const cross = gram[a][b];
          if (Math.abs(cross) < 1e-11 * n) continue;
          changed = true;
          const tau = (gram[b][b] - gram[a][a]) / (2 * cross);
          const t = (tau < 0 ? -1 : 1) / (Math.abs(tau) + Math.hypot(1, tau));
          const c = 1 / Math.hypot(1, t), s = t * c;
          gram[a][a] -= t * cross;
          gram[b][b] += t * cross;
          gram[a][b] = gram[b][a] = 0;
          for (let j = 0; j < gram.length; j++) {
            if (j !== a && j !== b) {
              const x = gram[j][a], y = gram[j][b];
              gram[a][j] = gram[j][a] = c*x - s*y;
              gram[b][j] = gram[j][b] = s*x + c*y;
            }
            const x = vectors[j][a], y = vectors[j][b];
            vectors[j][a] = c*x - s*y;
            vectors[j][b] = s*x + c*y;
          }
        }
      }
      if (!changed) break;
    }
    const eigenvalues = gram.map((row, i) => row[i]);
    const leading = eigenvalues.indexOf(Math.max(...eigenvalues));
    const loading = Array(p).fill(0);
    selected.forEach((j, k) => { loading[j] = vectors[k][leading]; });
    const model = fit(rows.map(row => [dot(row, loading)]));
    if (!model) throw Error('SuperPC Cox component is not estimable.');
    const beta = loading.map(v => v * model.beta[0]);
    return {beta, parameter: 'top ' + selected.length + ' by |Cox z|, PC1', converged: true};
  }

  if (kind === 'CoxBoost') return boost();
  if (kind === 'plsRcox') return pls();
  if (kind === 'SuperPC') return supervisedPC();
  const direction = /^StepCox\[(forward|backward|both)\]$/.exec(kind);
  if (direction) return stepwise(direction[1]);
  throw Error('Unknown survival method: ' + kind);
}
