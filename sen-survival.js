'use strict';

// Keep this function self-contained so a browser worker can run the same analysis.
// Rows are subjects, times are positive months and 1 denotes an observed death.
function senSurvival(X, time, event, names, clinical = null) {
  const n = X.length;
  const p = names.length;
  const ids = Array.from({length: n}, (_, i) => i);
  const events = ids.reduce((count, i) => count + (event[i] === 1 ? 1 : 0), 0);
  if (time.length !== n || event.length !== n || ids.some(i =>
    !Number.isFinite(time[i]) || time[i] <= 0 || (event[i] !== 0 && event[i] !== 1))) {
    throw Error('Each subject needs positive follow-up in months and a 0/1 event indicator.');
  }
  if (n < 20 || events < 8) throw Error('Survival modeling requires at least 20 subjects and 8 deaths.');
  if (!p || new Set(names).size !== p || names.some(g => typeof g !== 'string' || !g.trim())) {
    throw Error('Supply unique, nonempty gene identifiers.');
  }
  if (ids.some(i => X[i]?.length !== p)) throw Error('Expression rows must align with the gene list.');
  const genes = names.map((gene, j) => {
    const values = Float64Array.from(ids, i => {
      if (!Number.isFinite(X[i][j])) throw Error('Gene expression values must be finite.');
      return X[i][j];
    });
    return {gene, values, source: 'expression'};
  });
  const covariates = Object.entries(clinical || {}).map(([gene, values]) => {
    if (!gene.trim() || values?.length !== n || ids.some(i => !Number.isFinite(values[i]))) {
      throw Error('Each clinical predictor must contain one numeric value per subject.');
    }
    return {gene, values, source: 'clinical'};
  });
  const warnings = [];
  const outer = events >= 20 && n >= 50 ? 5 : 3;
  const inner = 3;
  const seed = 20251107;
  const sum = values => values.reduce((total, x) => total + x, 0);
  const squared = x => x * x;
  function median(values) {
    const sorted = Array.from(values).sort((a, b) => a - b);
    return (sorted[(sorted.length - 1) >> 1] + sorted[sorted.length >> 1]) / 2;
  }

  // Two-sided normal tail, also used for a one-degree-of-freedom chi-square.
  function normalTail(z) {
    const x = Math.abs(z) / Math.SQRT2;
    const t = 1 / (1 + 0.5 * x);
    const poly = [-1.26551223, 1.00002368, 0.37409196, 0.09678418, -0.18628806,
      0.27886807, -1.13520398, 1.48851587, -0.82215223, 0.17087277];
    return Math.min(1, t * Math.exp(-x * x + poly.reduceRight((value, c) => value * t + c)));
  }

  function partitions(subjects, count, state) {
    const sets = Array.from({length: count}, () => []);
    let offset = 0;
    for (const status of [1, 0]) {
      const pool = subjects.filter(i => event[i] === status);
      for (let k = pool.length - 1; k > 0; k--) {
        state = (Math.imul(1664525, state) + 1013904223) >>> 0;
        const j = Math.floor((k + 1) * state / 4294967296);
        [pool[k], pool[j]] = [pool[j], pool[k]];
      }
      for (const i of pool) {
        sets[offset % count].push(i);
        offset++;
      }
    }
    return sets.map(test => {
      const heldOut = new Set(test);
      return {test, train: subjects.filter(i => !heldOut.has(i))};
    });
  }

  // A death is observable before a censoring at the same time. Simultaneous
  // deaths do not establish an ordering. Equal predictions earn half credit.
  function concordance(subjects, scores) {
    let pairs = 0, credit = 0;
    for (let a = 0; a < subjects.length; a++) {
      const i = subjects[a];
      if (!event[i]) continue;
      for (let b = 0; b < subjects.length; b++) {
        const j = subjects[b];
        if (time[i] > time[j] || (time[i] === time[j] && event[j])) continue;
        pairs++;
        if (scores[a] > scores[b]) credit++;
        else if (scores[a] === scores[b]) credit += 0.5;
      }
    }
    return {pairs, credit, cIndex: pairs ? credit / pairs : null};
  }

  // In decreasing time order the prefix ending at each tied group is its
  // complete Cox risk set. Use the same tie convention at every stage.
  function riskSets(subjects) {
    const order = subjects.slice().sort((i, j) => time[j] - time[i]);
    const groups = [];
    let deaths = 0;
    for (let start = 0; start < order.length;) {
      const t = time[order[start]];
      let end = start, d = 0;
      while (end < order.length && time[order[end]] === t) d += event[order[end++]];
      groups.push({start, end, time: t, d});
      deaths += d;
      start = end;
    }
    return {order, groups, deaths};
  }

  function standardize(feature, order) {
    const values = feature.values;
    let total = 0, ss = 0;
    for (const i of order) total += values[i];
    const mean = total / order.length;
    for (const i of order) ss += squared(values[i] - mean);
    const sd = Math.sqrt(ss / (order.length - 1));
    if (sd <= Number.EPSILON * Math.max(1, Math.abs(mean)) * order.length) return null;
    return {...feature, mean, sd};
  }

  // Signed univariate score statistic at beta = 0, with Breslow information.
  function screenGene(feature, data) {
    const column = standardize(feature, data.order);
    if (!column) return null;
    let total = 0, ss = 0, score = 0, info = 0;
    for (const group of data.groups) {
      for (let r = group.start; r < group.end; r++) {
        const i = data.order[r];
        const x = (column.values[i] - column.mean) / column.sd;
        total += x;
        ss += x * x;
        score += event[i] * x;
      }
      const mean = total / group.end;
      score -= group.d * mean;
      info += group.d * Math.max(0, ss / group.end - mean * mean);
    }
    column.z = info > 1e-12 ? score / Math.sqrt(info) : 0;
    return column;
  }

  function design(subjects) {
    const data = riskSets(subjects);
    const ranked = genes.map(g => screenGene(g, data)).filter(Boolean)
      .sort((a, b) => Math.abs(b.z) - Math.abs(a.z));
    const limit = Math.max(3, Math.min(30, Math.floor(data.deaths / 4)));
    const selected = ranked.slice(0, limit);
    const clinicalColumns = covariates.map(g => standardize(g, data.order)).filter(Boolean);
    const all = [...selected, ...clinicalColumns];
    for (const col of all) {
      col.x = Float64Array.from(data.order, i => (col.values[i] - col.mean) / col.sd);
    }
    return {...data, ranked, selected, clinical: clinicalColumns, combined: all};
  }

  function dot(x, y) {
    let total = 0;
    for (let j = 0; j < x.length; j++) total += x[j] * y[j];
    return total;
  }

  function linear(columns, beta, result) {
    result.fill(0);
    for (let j = 0; j < columns.length; j++) {
      if (!beta[j]) continue;
      const x = columns[j].x;
      for (let i = 0; i < result.length; i++) result[i] += x[i] * beta[j];
    }
    return result;
  }

  // Negative partial log likelihood per death and its gradient. Accumulating
  // baseline jumps in reverse avoids forming an n-by-n risk indicator matrix.
  function coxLoss(data, columns) {
    const eta = new Float64Array(data.order.length);
    const residual = new Float64Array(eta.length);
    const jumps = new Float64Array(data.groups.length);
    return function evaluate(beta, gradient) {
      linear(columns, beta, eta);
      let risk = 0, loss = 0;
      for (let k = 0; k < data.groups.length; k++) {
        const {start, end, d} = data.groups[k];
        for (let r = start; r < end; r++) {
          if (Math.abs(eta[r]) > 300) return Infinity;
          residual[r] = Math.exp(eta[r]);
          risk += residual[r];
          loss -= eta[r] * event[data.order[r]];
        }
        loss += d * Math.log(risk);
        jumps[k] = d / risk;
      }
      if (gradient) {
        let hazard = 0;
        for (let k = data.groups.length - 1; k >= 0; k--) {
          hazard += jumps[k];
          const {start, end} = data.groups[k];
          for (let r = start; r < end; r++) {
            residual[r] = residual[r] * hazard - event[data.order[r]];
          }
        }
        for (let j = 0; j < columns.length; j++) {
          gradient[j] = dot(columns[j].x, residual) / data.deaths;
        }
      }
      return loss / data.deaths;
    };
  }

  // Accelerated proximal gradient, with backtracking on the smooth loss and
  // an adaptive restart. The penalty is lambda*(alpha*L1 + (1-alpha)*L2²/2).
  function penalized(data, columns, alpha, parameter) {
    const loss = coxLoss(data, columns);
    const beta = new Float64Array(columns.length);
    const current = beta.slice(), next = beta.slice(), gradient = beta.slice();
    loss(beta, gradient);
    const lambda = alpha ? parameter * Math.max(0, ...gradient.map(Math.abs)) / alpha : parameter;
    let step = 1, momentum = 0;
    for (let iter = 0; iter < 200; iter++) {
      const value = loss(current, gradient);
      let norm = 0, restart = 0;
      if (!Number.isFinite(value)) throw Error('Cox fit encountered nonfinite predictors.');
      for (;;) {
        let slope = 0;
        norm = 0;
        for (let j = 0; j < columns.length; j++) {
          const u = current[j] - step * gradient[j];
          next[j] = Math.sign(u) * Math.max(0, Math.abs(u) - step * lambda * alpha)
            / (1 + step * lambda * (1 - alpha));
          const delta = next[j] - current[j];
          slope += delta * gradient[j];
          norm += delta * delta;
        }
        if (loss(next) <= value + slope + norm / (2 * step) + 1e-12) break;
        step *= 0.5;
        if (step < 1e-12) throw Error('Cox optimization could not find a stable step.');
      }
      if (norm < 1e-10 * step * step) return {beta: next, lambda, converged: true};
      for (let j = 0; j < columns.length; j++) {
        restart += (current[j] - next[j]) * (next[j] - beta[j]);
      }
      momentum = restart > 0 ? 0 : momentum + 1;
      for (let j = 0; j < columns.length; j++) {
        current[j] = next[j] + momentum / (momentum + 3) * (next[j] - beta[j]);
      }
      beta.set(next);
      step = Math.min(2, 1.2 * step);
    }
    return {beta, lambda, converged: false};
  }

  // Component-wise linear gradient boosting on the Cox partial likelihood.
  function boosted(data, columns, steps) {
    const loss = coxLoss(data, columns);
    const beta = new Float64Array(columns.length), gradient = beta.slice();
    for (let k = 0; k < steps; k++) {
      const value = loss(beta, gradient);
      let best = 0;
      for (let j = 1; j < columns.length; j++) {
        if (Math.abs(gradient[j]) > Math.abs(gradient[best])) best = j;
      }
      if (!columns.length || Math.abs(gradient[best]) < 1e-8) break;
      const previous = beta[best];
      let step = 0.1;
      do {
        beta[best] = previous - step * gradient[best];
        step *= 0.5;
      } while (loss(beta) > value && step > 1e-12);
    }
    return {beta, lambda: null, converged: true};
  }

  // Estimate the first PC on the screened training columns, then map its
  // fitted Cox coefficient back to the original standardized features.
  function supervisedPC(data, columns, size) {
    const subset = columns.slice(0, size);
    const loadings = Float64Array.from(subset, (_, j) => Math.cos(j + 1));
    const pc = new Float64Array(data.order.length);
    for (let iter = 0; iter < 80; iter++) {
      linear(subset, loadings, pc);
      const next = Float64Array.from(subset, col => dot(pc, col.x));
      const norm = Math.sqrt(dot(next, next));
      if (!norm) break;
      let change = 0;
      for (let j = 0; j < loadings.length; j++) {
        change += squared(loadings[j] - next[j] / norm);
        loadings[j] = next[j] / norm;
      }
      if (change < 1e-12) break;
    }
    linear(subset, loadings, pc);
    const sd = Math.sqrt(dot(pc, pc) / (pc.length - 1)) || 1;
    const fit = penalized(data, [{x: pc.map(x => x / sd)}], 0, 0.1);
    const beta = new Float64Array(columns.length);
    for (let j = 0; j < subset.length; j++) beta[j] = fit.beta[0] * loadings[j] / sd;
    return {...fit, beta};
  }

  const ridgeGrid = [4, 1, 0.25];
  const sparseGrid = [0.75, 0.45, 0.2];
  const models = [
    {name: 'Ridge Cox', grid: ridgeGrid, alpha: 0},
    {name: 'Lasso Cox', grid: sparseGrid, alpha: 1},
    {name: 'Elastic net Cox', grid: sparseGrid, alpha: 0.5},
    {name: 'Cox boosting', grid: [10, 30, 80], fit: boosted},
    {name: 'Supervised PC Cox', grid: [3, 10, 30], fit: supervisedPC}
  ];
  const analyses = models.slice();
  if (covariates.length) {
    analyses.push({name: 'Clinical Cox', grid: ridgeGrid, alpha: 0, inputs: 'clinical'},
      {name: 'Combined Cox', grid: ridgeGrid, alpha: 0, inputs: 'combined'});
  }

  function fitModel(data, model, parameter) {
    const columns = data[model.inputs || 'selected'];
    const result = model.fit ? model.fit(data, columns, parameter)
      : penalized(data, columns, model.alpha, parameter);
    const weights = [];
    columns.forEach(({gene, source, mean, sd, values}, j) => {
      const beta = result.beta[j];
      if (beta) weights.push({gene, source, beta, mean, sd, coefficient: beta / sd, values});
    });
    weights.sort((a, b) => Math.abs(b.beta) - Math.abs(a.beta));
    const predict = i => weights.reduce((lp, col) => lp + (col.values[i] - col.mean) * col.coefficient, 0);
    return {model: model.name, parameter, lambda: result.lambda, converged: result.converged,
      predict, weights: weights.map(({values, ...weight}) => weight)};
  }

  // Select all hyperparameters using only validation pairs within inner folds.
  // The gene-only procedures compete separately from the clinical comparators.
  function tune(subjects, state) {
    const options = analyses.map(model => model.grid.map(parameter =>
      ({model, parameter, pairs: 0, credit: 0})));
    for (const {train, test} of partitions(subjects, inner, state)) {
      const data = design(train);
      for (const family of options) {
        for (const option of family) {
          const fit = fitModel(data, option.model, option.parameter);
          const {pairs, credit} = concordance(test, test.map(fit.predict));
          option.pairs += pairs;
          option.credit += credit;
        }
      }
    }
    const choices = options.map(family => family.reduce((a, b) => b.credit > a.credit ? b : a));
    const chosen = choices.slice(0, models.length).reduce((a, b) => b.credit > a.credit ? b : a);
    if (!chosen.pairs) throw Error('Too few comparable event times for nested survival validation.');
    return {choices, chosen};
  }

  function fitted(data, option) {
    const fit = fitModel(data, option.model, option.parameter);
    const eta = data.order.map(fit.predict);
    const cutoff = median(eta);
    const mean = sum(eta) / eta.length;
    const sd = Math.sqrt(sum(eta.map(x => squared(x - mean))) / (eta.length - 1));
    const baseline = [];
    let risk = 0, hazard = 0;
    for (const group of data.groups) {
      for (let r = group.start; r < group.end; r++) risk += Math.exp(eta[r]);
      if (group.d) baseline.push({time: group.time, hazard: group.d / risk});
    }
    baseline.reverse();
    for (const point of baseline) {
      hazard += point.hazard;
      point.hazard = hazard;
    }
    const scoreCutoff = sd ? (cutoff - mean) / sd : 0;
    return {...fit, cutoff, mean, sd, scoreCutoff, baseline, innerC: option.credit / option.pairs};
  }

  const splits = partitions(ids, outer, seed);
  const fold = Array(n), high = Array(n), folds = [];
  const evaluation = riskSets(ids);
  const ascending = evaluation.groups.slice().reverse();
  // Estimate marginal censoring survival G(t) with deaths preceding censorings
  // at ties. These evaluation weights never enter training or model selection.
  let g = 1;
  const caseWeight = Array(n);
  for (const group of ascending) {
    const survivors = group.end - group.d;
    for (let j = group.start; j < group.end; j++) caseWeight[evaluation.order[j]] = 1 / g;
    if (survivors) g *= group.start / survivors;
    group.g = g;
  }
  const followup = Math.min(...splits.map(({train}) => Math.max(...train.map(i => time[i]))));
  function horizonAt(t) {
    const cases = ids.filter(i => event[i] && time[i] <= t).length;
    const controls = ids.filter(i => time[i] > t).length;
    let censorSurvival = 1;
    for (const group of ascending) {
      if (group.time > t) break;
      censorSurvival = group.g;
    }
    if (t >= followup || cases < 5 || controls < 5 || censorSurvival < 0.05) return null;
    return {time: t, cases, controls, censorSurvival};
  }
  let targets = [12, 36, 60].map(horizonAt).filter(Boolean);
  if (!targets.length) {
    const middle = median(ids.filter(i => event[i]).map(i => time[i]));
    const alternatives = ascending.filter(group => group.d)
      .sort((a, b) => Math.abs(a.time - middle) - Math.abs(b.time - middle));
    for (const group of alternatives) {
      const target = horizonAt(group.time);
      if (target) {
        targets = [target];
        break;
      }
    }
    warnings.push(targets.length
      ? 'Standard horizons lacked support. The exploratory horizon is the supported event time nearest the median death time.'
      : 'Insufficient follow-up for time-specific evaluation with at least five cases and five controls.');
  }

  function ledger() {
    return {scores: Array(n), rawScores: Array(n), predictions: targets.map(() => Array(n)),
      foldC: [], selected: 0};
  }
  const oof = ledger();
  const records = new Map(analyses.map(model => [model, ledger()]));
  function predictFold(fit, test, record) {
    const eta = test.map(fit.predict);
    test.forEach((i, j) => {
      record.rawScores[i] = eta[j];
      record.scores[i] = fit.sd ? (eta[j] - fit.mean) / fit.sd : 0;
    });
    record.foldC.push(concordance(test, eta).cIndex);
    targets.forEach((target, k) => {
      let hazard = 0;
      for (const point of fit.baseline) {
        if (point.time > target.time) break;
        hazard = point.hazard;
      }
      test.forEach((i, j) => {
        record.predictions[k][i] = hazard ? -Math.expm1(-hazard * Math.exp(eta[j])) : 0;
      });
    });
  }

  for (const [k, {train, test}] of splits.entries()) {
    const {choices, chosen} = tune(train, seed + k + 1);
    const data = design(train);
    for (const option of choices) {
      const fit = fitted(data, option);
      const record = records.get(option.model);
      predictFold(fit, test, record);
      if (option !== chosen) continue;
      record.selected++;
      oof.foldC.push(record.foldC[k]);
      for (const i of test) {
        fold[i] = k + 1;
        high[i] = record.rawScores[i] > fit.cutoff;
        oof.rawScores[i] = record.rawScores[i];
        oof.scores[i] = record.scores[i];
        targets.forEach((_, h) => {
          oof.predictions[h][i] = record.predictions[h][i];
        });
      }
      folds.push({fold: k + 1, train: train.length, test: test.length, events: data.deaths,
        model: fit.model, lambda: fit.lambda, parameter: fit.parameter, innerC: fit.innerC,
        cIndex: oof.foldC[k], cutoff: fit.cutoff, mean: fit.mean, sd: fit.sd,
        scoreCutoff: fit.scoreCutoff, converged: fit.converged, genes: fit.weights.map(w => w.gene)});
    }
  }

  function kmCurve(subjects) {
    const data = riskSets(subjects);
    const curve = [{time: 0, survival: 1, atRisk: subjects.length, events: 0, censored: 0}];
    let survival = 1;
    for (const {time, start, end, d} of data.groups.reverse()) {
      survival *= 1 - d / end;
      curve.push({time, survival, atRisk: end, events: d, censored: end - start - d});
    }
    return curve;
  }

  function logRank() {
    let atRisk = 0, difference = 0, variance = 0;
    for (const {start, end, d} of evaluation.groups) {
      let observed = 0;
      for (let j = start; j < end; j++) {
        const i = evaluation.order[j];
        if (high[i]) {
          atRisk++;
          observed += event[i];
        }
      }
      const fraction = atRisk / end;
      difference += observed - d * fraction;
      if (end > 1) variance += d * fraction * (1 - fraction) * (end - d) / (end - 1);
    }
    if (variance <= 0) return {chi2: null, p: null};
    const chi2 = squared(difference) / variance;
    return {chi2, p: normalTail(Math.sqrt(chi2))};
  }

  function calibrationBins(t, probabilities) {
    const order = ids.slice().sort((i, j) => probabilities[i] - probabilities[j]);
    const bins = Math.min(5, Math.max(2, Math.floor(n / 15)));
    const points = [];
    let start = 0;
    for (let k = 1; k <= bins; k++) {
      let end = Math.round(k * n / bins);
      if (end <= start) continue;
      while (end < n && probabilities[order[end - 1]] === probabilities[order[end]]) end++;
      const members = order.slice(start, end);
      const curve = kmCurve(members);
      const predicted = sum(members.map(i => probabilities[i])) / members.length;
      let survival = 1;
      for (const point of curve) {
        if (point.time > t) break;
        survival = point.survival;
      }
      if (curve[curve.length - 1].time >= t || survival === 0) {
        points.push({predicted, observed: 1 - survival, n: members.length});
      }
      start = end;
    }
    return points;
  }

  function timeMetrics(target, predictions, detailed) {
    const {time: t, censorSurvival} = target;
    const positive = ids.map(i => event[i] && time[i] <= t ? caseWeight[i] : 0);
    const negative = ids.map(i => time[i] > t ? 1 / censorSurvival : 0);
    const cases = sum(positive), controls = sum(negative);
    const order = ids.filter(i => positive[i] || negative[i]).sort((a, b) => predictions[b] - predictions[a]);
    const roc = [{fpr: 0, tpr: 0}];
    let tp = 0, fp = 0, auc = 0, brier = 0;
    for (let start = 0; start < order.length;) {
      const score = predictions[order[start]];
      let end = start;
      while (end < order.length && predictions[order[end]] === score) {
        const i = order[end++];
        tp += positive[i];
        fp += negative[i];
        brier += positive[i] * squared(1 - score) + negative[i] * squared(score);
      }
      const fpr = Math.min(1, fp / controls), tpr = Math.min(1, tp / cases);
      const last = roc[roc.length - 1];
      auc += (fpr - last.fpr) * (tpr + last.tpr) / 2;
      roc.push({fpr, tpr});
      start = end;
    }
    if (!detailed) return {auc};
    const dca = Array.from({length: 80}, (_, k) => {
      const threshold = (k + 1) / 100;
      const cost = threshold / (1 - threshold);
      let benefit = 0;
      for (const i of order) {
        if (predictions[i] >= threshold) benefit += positive[i] - negative[i] * cost;
      }
      return {threshold, model: benefit / n, all: (cases - controls * cost) / n, none: 0};
    });
    return {...target, auc, roc, predictions, brier: brier / n, dca,
      calibration: calibrationBins(t, predictions)};
  }

  function metrics(record) {
    const {cIndex, pairs} = concordance(ids, record.scores);
    const horizons = targets.map((target, k) => timeMetrics(target, record.predictions[k], true));
    return {cIndex, pairs, horizons, scores: record.scores, rawScores: record.rawScores,
      foldC: record.foldC};
  }
  const candidates = models.map(model => {
    const record = records.get(model);
    const {cIndex} = concordance(ids, record.scores);
    const auc = targets.map((target, k) => timeMetrics(target, record.predictions[k], false).auc);
    return {name: model.name, cIndex, auc, foldC: record.foldC, selected: record.selected};
  });
  const km = {high: kmCurve(ids.filter(i => high[i])), low: kmCurve(ids.filter(i => !high[i]))};
  const logrank = logRank();

  // Refit only after collecting every out-of-fold prediction. Full-cohort
  // weights, screening results and cutoffs are for subsequent application.
  const finalTune = tune(ids, seed + outer + 1);
  const full = design(ids);
  if (!full.ranked.length) throw Error('No variable gene was found among the supplied predictors.');
  function deployment(option) {
    const {predict, ...model} = fitted(full, option);
    return model;
  }
  const final = deployment(finalTune.chosen);
  const screen = full.ranked.map(({gene, z}) => ({gene, z, p: normalTail(z),
    selected: folds.filter(f => f.genes.includes(gene)).length}));
  let q = 1;
  for (let j = screen.length - 1; j >= 0; j--) {
    q = Math.min(q, screen[j].p * screen.length / (j + 1));
    screen[j].q = q;
  }
  let comparisons = null;
  if (covariates.length && full.clinical.length) {
    comparisons = {};
    for (const option of finalTune.choices.filter(o => o.model.inputs)) {
      comparisons[option.model.inputs] = {...deployment(option), ...metrics(records.get(option.model))};
    }
  }
  if (full.clinical.length < covariates.length) warnings.push('Constant clinical predictors were omitted.');
  if (events < 30) warnings.push('Few observed deaths make model selection and validation unstable.');
  if (!final.converged || folds.some(f => !f.converged)) {
    warnings.push('At least one selected penalized model reached the iteration limit.');
  }
  if (!final.sd || folds.some(f => !f.sd)) warnings.push('At least one selected model had constant training risk.');
  if (logrank.p === null) warnings.push('The risk groups did not support a log-rank test.');
  const methods = [
    'Nested event-stratified cross-validation used ' + outer + ' outer and ' + inner + ' inner folds (seed ' + seed + ').',
    'Within each training split, variable genes were ranked by absolute univariate Cox score statistics with Breslow ties. The top min(30, max(3, floor(deaths/4))) available genes were standardized using training means and sample SDs.',
    'Inner validation maximized comparable-pair-weighted Harrell C across ridge Cox (lambda 4, 1, 0.25), lasso and elastic net Cox (alpha 1 and 0.5, 75%, 45% and 20% of lambda-max), component-wise Cox gradient boosting (step 0.1, 10, 30 or 80 steps) and first-PC Cox (top 3, 10 or 30 available screened genes, ridge lambda 0.1). Partial likelihood loss was averaged per death.',
    comparisons ? 'Clinical-only and joint clinical plus screened-gene ridge Cox models were tuned separately on identical splits.' : '',
    'Pooled outer-fold Harrell C used predictors standardized to their training distribution. High risk meant a predictor above the corresponding training median. Kaplan–Meier curves and the log-rank test on cross-fitted groups are exploratory.',
    'Held-out event probabilities used training Breslow baseline hazards. Cumulative/dynamic ROC, Brier scores and decision curves used inverse censoring weights from marginal reverse Kaplan–Meier estimates. Calibration compares mean predicted risk with 1 minus Kaplan–Meier survival by risk quantile.',
    'The final specification was retuned and fitted to the full cohort. Its score is the sum of beta × (value − mean)/SD. Full-data screening P values use Benjamini–Hochberg adjustment. Performance estimates describe internal validation of the selection procedure.'
  ].filter(Boolean).join(' ');
  return {n, events, outer, inner, seed, method: 'Nested survival cross-validation',
    ...final, ...metrics(oof), high, fold, km, logrank, candidates, screen, folds,
    clinical: comparisons, warnings, methods};
}
