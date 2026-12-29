// Worker-side survival learners. X has training-standardized rows. All scores
// increase with risk. Only the training partition supplies times and events.
function senNonlinear(kind, X, time, event, seed) {
  const n = X.length;
  const p = X[0]?.length;
  if (!p || time.length !== n || event.length !== n) {
    throw new Error('Invalid survival matrix dimensions');
  }
  const ids = Array.from({length: n}, (_, i) => i);
  const features = Array.from({length: p}, (_, j) => j);
  for (const i of ids) {
    if (X[i].length !== p || !X[i].every(Number.isFinite) ||
        !Number.isFinite(time[i]) || time[i] < 0 || ![0, 1].includes(+event[i])) {
      throw new Error('Invalid survival observation');
    }
  }
  const status = Array.from(event, Number);
  const byTime = ids.slice().sort((i, j) => time[i] - time[j] || status[j] - status[i]);
  const failureTimes = [...new Set(byTime.filter(i => status[i]).map(i => time[i]))];
  if (!failureTimes.length) throw new Error('No observed deaths');
  const importance = Array(p).fill(0);

  // Rows stay in time order even after bootstrap replication and tree splits.
  function timeGroups(rows) {
    const groups = [];
    for (let first = 0; first < rows.length;) {
      let end = first;
      let deaths = 0;
      while (end < rows.length && time[rows[end]] === time[rows[first]]) {
        deaths += status[rows[end++]];
      }
      const atRisk = rows.length - first;
      const variance = atRisk > 1 ?
        deaths * (atRisk - deaths) / (atRisk * atRisk * (atRisk - 1)) : 0;
      groups.push({first, end, deaths, atRisk, variance});
      first = end;
    }
    return groups;
  }

  function treeValue(node, row) {
    while (node.feature !== undefined) {
      node = row[node.feature] <= node.cut ? node.left : node.right;
    }
    return node.value;
  }

  function ensemble(trees, scale, parameter) {
    if (!importance.some(v => v > 0)) throw new Error(kind + ': no informative splits');
    // Saving only these scalar leaves suffices to reproduce the risk ranking.
    const state = {kind, trees, scale};
    function predict(row) {
      let total = 0;
      for (const tree of trees) total += treeValue(tree, row);
      return total * scale;
    }
    return {predict, importance, parameter, converged: true, state};
  }

  function forest() {
    const treeCount = 64;
    const mtry = Math.ceil(Math.sqrt(p));
    const minLeaf = Math.max(3, Math.ceil(n * 0.03));
    const maxDepth = 8;
    const maxCuts = 16;
    let randomState = (seed >>> 0) || 0x9e3779b9;
    function random() {
      randomState ^= randomState << 13;
      randomState ^= randomState >>> 17;
      randomState ^= randomState << 5;
      return (randomState >>> 0) / 4294967296;
    }
    const remaining = new Map(failureTimes.map((t, i) => [t, failureTimes.length - i]));

    // Hypergeometric log-rank variance includes tied deaths. Censoring at
    // a failure time is removed only after the risk set has been counted.
    function logRank(rows, groups, j, cut, leftSize) {
      let leftRisk = leftSize;
      let leftDeaths = 0, rightDeaths = 0;
      let expected = 0, variance = 0;
      for (const g of groups) {
        expected += g.deaths * leftRisk / g.atRisk;
        variance += g.variance * leftRisk * (g.atRisk - leftRisk);
        for (let k = g.first; k < g.end; k++) {
          const i = rows[k];
          if (X[i][j] <= cut) {
            leftRisk--;
            leftDeaths += status[i];
          } else {
            rightDeaths += status[i];
          }
        }
      }
      if (!leftDeaths || !rightDeaths || variance <= 0) return 0;
      return (leftDeaths - expected) ** 2 / variance;
    }

    function grow(rows, depth) {
      const groups = timeGroups(rows);
      let best = null;
      if (rows.length >= 2 * minLeaf && depth < maxDepth) {
        const pool = features.slice();
        for (let draw = 0; draw < mtry; draw++) {
          const index = Math.floor(random() * pool.length);
          const j = pool.splice(index, 1)[0];
          const values = rows.map(i => X[i][j]).sort((a, b) => a - b);
          const cuts = [];
          for (let k = minLeaf; k <= values.length - minLeaf; k++) {
            if (values[k - 1] < values[k]) cuts.push(k);
          }
          const count = Math.min(maxCuts, cuts.length);
          for (let c = 0; c < count; c++) {
            const k = cuts[Math.floor((c + 0.5) * cuts.length / count)];
            const cut = (values[k - 1] + values[k]) / 2;
            const gain = logRank(rows, groups, j, cut, k);
            if (gain > (best?.gain ?? 0)) best = {feature: j, cut, gain};
          }
        }
      }
      if (!best) {
        // Mortality = sum of Nelson–Aalen CHF at all training failure times.
        let value = 0;
        for (const g of groups) {
          if (g.deaths) value += g.deaths / g.atRisk * remaining.get(time[rows[g.first]]);
        }
        return {value};
      }
      const {feature, cut, gain} = best;
      importance[feature] += gain / treeCount;
      const left = rows.filter(i => X[i][feature] <= cut);
      const right = rows.filter(i => X[i][feature] > cut);
      return {feature, cut, left: grow(left, depth + 1), right: grow(right, depth + 1)};
    }

    const trees = [];
    for (let b = 0; b < treeCount; b++) {
      const frequency = new Int32Array(n);
      for (let i = 0; i < n; i++) frequency[Math.floor(random() * n)]++;
      const sampled = [];
      for (const i of byTime) {
        for (let k = 0; k < frequency[i]; k++) sampled.push(i);
      }
      trees.push(grow(sampled, 0));
    }
    return ensemble(trees, 1 / treeCount,
      'RSF 64 bootstrap trees, log-rank, mtry=' + mtry + ', leaf≥' + minLeaf +
      ', depth≤8, ≤16 cuts, Nelson–Aalen mortality');
  }

  function gbm() {
    const rounds = 60;
    const shrinkage = 0.05;
    const minLeaf = Math.max(3, Math.ceil(n * 0.05));
    const groups = timeGroups(byTime);
    const orders = features.map(j => ids.slice().sort((a, b) => X[a][j] - X[b][j]));
    const score = new Float64Array(n);
    const gradient = new Float64Array(n);
    const risk = new Float64Array(n);
    const denominator = new Float64Array(n);

    // Negative gradient of the negative Cox partial log likelihood (Breslow).
    function updateGradient() {
      let max = -Infinity;
      for (const i of ids) max = Math.max(max, score[i]);
      let sum = 0;
      for (let k = n - 1; k >= 0; k--) {
        const i = byTime[k];
        risk[i] = Math.exp(score[i] - max);
        sum += risk[i];
        denominator[k] = sum;
      }
      let cumulative = 0;
      for (const g of groups) {
        cumulative += g.deaths / denominator[g.first];
        for (let k = g.first; k < g.end; k++) {
          const i = byTime[k];
          gradient[i] = status[i] - risk[i] * cumulative;
        }
      }
    }

    function regressionTree(sorted, depth) {
      const size = sorted[0].length;
      let total = 0;
      for (const i of sorted[0]) total += gradient[i];
      let best = null;
      if (size >= 2 * minLeaf) {
        for (const j of features) {
          const rows = sorted[j];
          let sum = 0;
          for (let k = 1; k <= size - minLeaf; k++) {
            sum += gradient[rows[k - 1]];
            if (k < minLeaf || X[rows[k - 1]][j] === X[rows[k]][j]) continue;
            const gain = (sum - total * k / size) ** 2 * size / (k * (size - k));
            if (gain > (best?.gain ?? 1e-14)) {
              const cut = (X[rows[k - 1]][j] + X[rows[k]][j]) / 2;
              best = {feature: j, cut, gain, k, sum};
            }
          }
        }
      }
      if (!best) return {value: total / size};
      const {feature, cut, gain, k, sum} = best;
      importance[feature] += gain;
      if (depth === 1) {
        return {feature, cut, left: {value: sum / k}, right: {value: (total - sum) / (size - k)}};
      }
      const left = sorted.map(rows => rows.filter(i => X[i][feature] <= cut));
      const right = sorted.map(rows => rows.filter(i => X[i][feature] > cut));
      return {feature, cut, left: regressionTree(left, depth + 1), right: regressionTree(right, depth + 1)};
    }
    const trees = [];
    for (let b = 0; b < rounds; b++) {
      updateGradient();
      const tree = regressionTree(orders, 0);
      trees.push(tree);
      for (const i of ids) score[i] += shrinkage * treeValue(tree, X[i]);
    }
    return ensemble(trees, shrinkage, 'Cox GBM 60 trees, depth≤2, rate=0.05, leaf≥' + minLeaf + ', Breslow');
  }

  function rankSVM() {
    // Pair each death with later observations, including censors on the same
    // date. Equal event times are excluded. Store only the first at-risk index.
    const pairs = [];
    let count = 0;
    for (const g of timeGroups(byTime)) {
      const start = g.first + g.deaths;
      for (let k = g.first; k < start; k++) {
        pairs.push({i: byTime[k], start});
        count += n - start;
      }
    }
    if (!count) throw new Error('Survival SVM: no comparable pairs');
    const dot = (a, b) => {
      let value = 0;
      for (let j = 0; j < p; j++) value += a[j] * b[j];
      return value;
    };
    // 0.5 ||w||² + mean[max(0, 1 - s_early + s_late)²].
    function objective(w) {
      const scores = X.map(row => dot(row, w));
      const residual = new Float64Array(n);
      let loss = 0;
      for (const {i, start} of pairs) {
        for (let k = start; k < n; k++) {
          const j = byTime[k];
          const margin = 1 - scores[i] + scores[j];
          if (margin <= 0) continue;
          loss += margin * margin;
          residual[i] -= margin;
          residual[j] += margin;
        }
      }
      const gradient = w.slice();
      for (const i of ids) {
        const scale = 2 * residual[i] / count;
        for (let j = 0; j < p; j++) gradient[j] += scale * X[i][j];
      }
      return {loss: 0.5 * dot(w, w) + loss / count, gradient};
    }
    // BFGS with Armijo backtracking in the small feature space.
    const inverse = features.map(j => features.map(k => Number(j === k)));
    let w = Array(p).fill(0);
    let fit = objective(w);
    const tolerance = 1e-6;
    for (let iter = 0; iter < 80 && dot(fit.gradient, fit.gradient) > tolerance ** 2; iter++) {
      const direction = inverse.map(row => -dot(row, fit.gradient));
      const slope = dot(direction, fit.gradient);
      let step = 1, next, trial;
      do {
        trial = w.map((value, j) => value + step * direction[j]);
        next = objective(trial);
        if (next.loss <= fit.loss + 1e-4 * step * slope) break;
        step *= 0.5;
      } while (step > 1e-12);
      if (step <= 1e-12) break;
      const s = trial.map((value, j) => value - w[j]);
      const y = next.gradient.map((value, j) => value - fit.gradient[j]);
      const sy = dot(s, y);
      if (sy > 1e-15) {
        const hy = inverse.map(row => dot(row, y));
        const factor = (1 + dot(y, hy) / sy) / sy;
        for (const j of features) {
          for (const k of features) {
            inverse[j][k] += factor * s[j] * s[k] - (hy[j] * s[k] + s[j] * hy[k]) / sy;
          }
        }
      }
      w = trial;
      fit = next;
    }
    return {
      predict: row => dot(row, w), importance: w.map(Math.abs),
      parameter: 'Linear survival-SVM, L2, mean squared hinge, C=1, pairs=' + count,
      state: {kind, coefficients: w}, converged: dot(fit.gradient, fit.gradient) <= tolerance ** 2
    };
  }

  if (kind === 'RSF') return forest();
  if (kind === 'GBM') return gbm();
  if (kind === 'survival-SVM') return rankSVM();
  throw new Error('Unknown survival learner: ' + kind);
}
