'use strict';

// Executed in the survival worker with the grid and learner implementations.
// Rows are subjects, times are positive months and 1 denotes an observed death.
function senSurvival(X, time, event, names, clinical = null, progress = () => {}) {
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

  const models = senCombinations();
  const analyses = models.slice();
  if (covariates.length) {
    for (const inputs of ['clinical', 'combined']) {
      analyses.push({name: inputs === 'clinical' ? 'Clinical Cox' : 'Combined Cox',
        inputs, kind: 'Ridge', alpha: 0, grid: [4, 1, 0.25]});
    }
  }

  // A cache lives for just one training split. Identical subsets recur when
  // several selectors retain the same genes, especially in small cohorts.
  function trainingSplit(subjects, splitSeed) {
    const data = design(subjects);
    const times = data.order.map(i => time[i]);
    const statuses = data.order.map(i => event[i]);
    const cache = new Map();
    const subsets = new Map();
    const toRows = columns => data.order.map((_, i) => columns.map(c => c.x[i]));

    function train(kind, columns, alpha, parameter) {
      const key = JSON.stringify([kind, parameter, columns.map(c => [c.source, c.gene])]);
      if (!cache.has(key)) {
        let fit;
        try {
          if (!columns.length) throw Error('Empty training subset');
          if (alpha != null) {
            fit = penalized(data, columns, alpha, parameter);
          } else if (['RSF', 'GBM', 'survival-SVM'].includes(kind)) {
            fit = senNonlinear(kind, toRows(columns), times, statuses, splitSeed);
          } else {
            fit = senSpecial(kind, toRows(columns), times, statuses);
          }
          if (!fit.converged) throw Error(kind + ' did not converge');
          const coefficients = fit.beta || fit.importance;
          if (coefficients.length !== columns.length || !coefficients.every(Number.isFinite)) {
            throw Error(kind + ' returned invalid feature weights');
          }
          if (!coefficients.some(v => Math.abs(v) > 1e-12)) throw Error(kind + ' retained no informative predictors');
        } catch (error) {
          fit = {error: error.message};
        }
        cache.set(key, fit);
      }
      const result = cache.get(key);
      if (result.error) throw Error(result.error);
      return result;
    }

    function chooseColumns(model) {
      if (model.inputs) return data[model.inputs];
      const selector = model.selector;
      if (!selector) return data.selected;
      if (!subsets.has(selector)) {
        const lasso = selector === 'Lasso';
        const sel = train(selector, data.selected, lasso ? 1 : null, lasso ? 0.45 : null);
        const scores = sel.beta || sel.importance;
        const ranked = data.selected.map((c, i) => ({c, score: Math.abs(scores[i])}))
          .filter(row => row.score > 1e-12);
        if (selector === 'RSF') {
          ranked.sort((a, b) => b.score - a.score);
          ranked.splice(Math.ceil(data.selected.length / 2));
        }
        subsets.set(selector, ranked.map(row => row.c));
      }
      return subsets.get(selector);
    }

    function fitModel(model, parameter) {
      const columns = chooseColumns(model);
      const fit = train(model.kind, columns, model.alpha, parameter);
      const metadata = columns.map(({gene, source, mean, sd}) => ({gene, source, mean, sd}));
      const features = columns.map(c => c.gene);
      const common = {model: model.name, parameter: fit.parameter ?? parameter,
        lambda: fit.lambda ?? null, converged: fit.converged, features};
      if (fit.beta) {
        const weights = metadata.map((c, j) => ({...c, beta: fit.beta[j], coefficient: fit.beta[j] / c.sd}))
          .filter(w => w.beta !== 0).sort((a, b) => Math.abs(b.beta) - Math.abs(a.beta));
        const predict = i => columns.reduce((lp, c, j) => lp + fit.beta[j] * (c.values[i] - c.mean) / c.sd, 0);
        return {...common, predict, weights};
      }

      // Tree mortality and SVM margins are not log hazards. Estimate the
      // risk-score link and baseline hazard on training subjects alone.
      const raw = i => fit.predict(columns.map(c => (c.values[i] - c.mean) / c.sd));
      let predict = raw, link = null;
      if (model.kind !== 'GBM') {
        const scores = data.order.map(raw);
        const center = sum(scores) / scores.length;
        const scale = Math.sqrt(sum(scores.map(v => squared(v - center))) / (scores.length - 1));
        if (!(scale > 1e-12)) throw Error('Constant or invalid training scores');
        const x = scores.map(v => (v - center) / scale);
        const cal = penalized(data, [{x}], 0, 0.1);
        if (!cal.converged || !(cal.beta[0] > 0)) throw Error('Unstable Cox calibration of training scores');
        const slope = cal.beta[0] / scale;
        link = {center, slope};
        predict = i => slope * (raw(i) - center);
      }
      const total = sum(fit.importance.map(Math.abs));
      const weights = metadata.map((c, j) => ({
        ...c, importance: Math.abs(fit.importance[j]) / total, beta: null, coefficient: null
      })).filter(w => w.importance > 0).sort((a, b) => b.importance - a.importance);
      return {...common, predict, weights, featureImportance: true, state: fit.state, transform: metadata, link};
    }
    return {data, fitModel};
  }

  // Every selector, screen, transformation and tuning choice is trained again
  // inside the inner folds. A failed fold cannot improve a candidate's rank.
  function tune(subjects, state) {
    const options = analyses.map(model => model.grid.map(parameter =>
      ({model, parameter, pairs: 0, credit: 0, errors: []})));
    for (const [k, {train, test}] of partitions(subjects, inner, state).entries()) {
      const split = trainingSplit(train, state * 10 + k);
      for (const family of options) {
        for (const option of family) {
          try {
            const fit = split.fitModel(option.model, option.parameter);
            const scores = test.map(fit.predict);
            if (!scores.every(Number.isFinite)) throw Error('Nonfinite validation scores');
            const {pairs, credit} = concordance(test, scores);
            option.pairs += pairs;
            option.credit += credit;
          } catch (error) {
            option.errors.push('inner ' + (k + 1) + ': ' + error.message);
          }
        }
      }
    }
    return options.map(family => {
      const valid = family.filter(o => !o.errors.length && o.pairs);
      if (valid.length) return valid.reduce((a, b) => b.credit > a.credit ? b : a);
      return {...family[0], invalid: [...new Set(family.flatMap(o => o.errors))].join('; ') || 'No comparable validation pairs'};
    });
  }

  function fitted(split, option) {
    if (option.invalid) throw Error(option.invalid);
    const fit = split.fitModel(option.model, option.parameter);
    const data = split.data;
    const eta = data.order.map(fit.predict);
    if (!eta.every(v => Number.isFinite(v) && Math.abs(v) < 300)) throw Error('Unstable training predictors');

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
    return {scores: Array(n).fill(null), rawScores: Array(n).fill(null), predictions: targets.map(() => Array(n)),
      foldC: Array(outer).fill(null), selected: 0};
  }
  const oof = ledger();
  const records = new Map(analyses.map(model => [model, ledger()]));
  function predictFold(fit, test, record, k) {
    const eta = test.map(fit.predict);
    test.forEach((i, j) => {
      record.rawScores[i] = eta[j];
      record.scores[i] = fit.sd ? (eta[j] - fit.mean) / fit.sd : 0;
    });
    record.foldC[k] = concordance(test, eta).cIndex;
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

  const attempts = [];
  // Order candidates before evaluation. The held-out fold never breaks ties.
  function trainCandidates(subjects, state, foldNumber) {
    const choices = tune(subjects, state);
    const split = trainingSplit(subjects, state);
    const valid = [];
    for (const option of choices) {
      const row = {fold: foldNumber, algorithm: option.model.name, parameter: option.parameter,
        innerC: option.invalid ? null : option.credit / option.pairs};
      attempts.push(row);
      try {
        const fit = fitted(split, option);
        if (!fit.sd) throw Error('Constant training predictor');
        Object.assign(row, {parameter: fit.parameter, lambda: fit.lambda, features: fit.features,
          genes: fit.weights.map(w => w.gene), status: 'fitted'});
        valid.push({model:option.model, fit, row});
      } catch (error) {
        row.status = 'unavailable';
        row.reason = error.message;
      }
    }
    const ranking = valid.filter(v => !v.model.inputs).sort((a, b) => b.fit.innerC - a.fit.innerC);
    if (!ranking.length) throw Error('No eligible survival combination in split ' + foldNumber + '. Check follow-up and variable genes.');
    ranking[0].row.chosen = true;
    return {valid, chosen: ranking[0].fit, data: split.data};
  }

  for (const [k, {train, test}] of splits.entries()) {
    progress({step:k+1,total:outer+1});
    const {valid, chosen, data} = trainCandidates(train, seed + k + 1, k + 1);
    for (const {model, fit, row} of valid) {
      const record = records.get(model);
      if (test.some(i => !Number.isFinite(fit.predict(i)))) {
        if (fit === chosen) throw Error('Nonfinite score from the selected survival model.');
        row.status = 'unavailable';
        row.reason = 'Nonfinite held-out score';
        continue;
      }
      predictFold(fit, test, record, k);
      row.testC = record.foldC[k];
      if (fit !== chosen) continue;
      record.selected++;
      oof.foldC[k] = record.foldC[k];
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
  const km = {high: kmCurve(ids.filter(i => high[i])), low: kmCurve(ids.filter(i => !high[i]))};
  const logrank = logRank();

  // Retune on all patients using new inner folds, without using outer test performance.
  progress({step:outer+1,total:outer+1});
  const refit = trainCandidates(ids, seed + outer + 1, 'refit');
  const full = refit.data;
  const {predict: unused, ...final} = refit.chosen;
  const candidates = models.map(model => {
    const record = records.get(model);
    const complete = record.scores.every(Number.isFinite);
    const cIndex = complete ? concordance(ids, record.scores).cIndex : null;
    const history = attempts.filter(item => item.algorithm === model.name);
    const failures = history.filter(item => item.reason).map(item => item.fold + ': ' + item.reason);
    return {name:model.name, selector:model.selector, kind:model.kind,
      cIndex, foldC:record.foldC, selected:record.selected, scores:record.scores,
      innerC:history.at(-1).innerC, finalFit:history.at(-1).status,
      status:complete ? 'complete OOF' : 'incomplete OOF', failures};
  });
  const completed = candidates.filter(c => Number.isFinite(c.cIndex)).length;
  const screen = full.ranked.map(({gene, z}) => ({gene, z, p: normalTail(z),
    selected: folds.filter(f => f.genes.includes(gene)).length}));
  let q = 1;
  for (let j = screen.length - 1; j >= 0; j--) {
    q = Math.min(q, screen[j].p * screen.length / (j + 1));
    screen[j].q = q;
  }
  let comparisons = null;
  if (covariates.length) {
    const clinicalFits = refit.valid.filter(v => v.model.inputs);
    if (clinicalFits.length === 2 && clinicalFits.every(v => records.get(v.model).scores.every(Number.isFinite))) {
      comparisons = {};
      for (const {model, fit} of clinicalFits) {
        const {predict, ...params} = fit;
        comparisons[model.inputs] = {...params, ...metrics(records.get(model))};
      }
    } else warnings.push('Clinical comparison unavailable in at least one split.');
  }
  if (full.clinical.length < covariates.length) warnings.push('Constant clinical predictors were omitted.');
  if (events < 30) warnings.push('Few observed deaths make model selection and validation unstable.');
  if (completed < models.length) warnings.push('Incomplete candidates were excluded from pooled comparison. See the fit audit.');
  if (logrank.p === null) warnings.push('The risk groups did not support a log-rank test.');
  const methods = [
    'Nested event-stratified cross-validation used ' + outer + ' outer and ' + inner + ' inner folds (seed ' + seed + ').',
    'Within each training split, genes were ranked by absolute univariate Cox score statistics with Breslow ties. Up to min(30, max(3, floor(deaths/4))) genes were standardized using training means and sample SDs.',
    'We implemented the 117 specifications in Supplementary Data 6 of Xu et al. [1] in JavaScript for a single cohort. The grid contained 20 direct learners and 97 two-stage procedures. AIC stepwise Cox used forward, backward and bidirectional searches. Ridge penalties were 4, 1 and 0.25. Elastic net (alpha 0.1 to 0.9 in steps of 0.1) and lasso used 75%, 45% and 20% of lambda-max. The partial likelihood loss was averaged over deaths.',
    'Componentwise CoxBoost used up to 100 updates with a penalty of nine times the death count. SuperPC used PC1 of the upper half by absolute Cox score. Cox-PLS used up to two components. Random survival forests (RSF) used 64 bootstrap trees and log-rank splitting. Cox gradient boosting used 60 depth-two trees at learning rate 0.05. Linear survival-SVM used pairwise squared hinge loss and L2 regularization (C = 1).',
    'First-stage filters retained nonzero stepwise, lasso (45% of lambda-max) or CoxBoost coefficients, or up to half of genes by positive RSF split importance. Inner validation maximized comparable-pair-weighted Harrell C. Failed fits were logged and excluded, and pooled estimates required predictions for every patient.',
    comparisons ? 'Clinical-only and joint clinical plus screened-gene ridge Cox models were tuned separately on identical splits.' : '',
    'Pooled outer-fold concordance used scores standardized to the training distribution. High risk meant a score above the training median. Kaplan–Meier curves and log-rank comparisons are exploratory.',
    'RSF and SVM scores used a training-only ridge Cox link (lambda 0.1 on standardized scores). Held-out event probabilities used training Breslow baseline hazards. Cumulative/dynamic AUC, Brier scores and decision curves used inverse censoring weights. Calibration compared predicted risk with one minus Kaplan–Meier survival by risk quantile.',
    'We retuned and refitted the final specification on the full cohort. Full-data screening P values used Benjamini–Hochberg adjustment. Internal performance estimates describe the selection procedure.'
  ].filter(Boolean).join(' ');
  return {n, events, outer, inner, seed, method: 'Nested survival cross-validation',
    ...final, ...metrics(oof), high, fold, km, logrank, candidates, screen, folds, attempts, completed,
    clinical: comparisons, warnings, methods};
}

