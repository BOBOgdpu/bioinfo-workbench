'use strict';

// Shared fold allocation and audit. All validation statistics run in the selected engine.
// Rows are subjects, times are positive months and 1 denotes an observed death.
async function senNativeSurvival(X, time, event, names, clinical, progress, engine, language) {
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

  // Keep held-out outcomes outside the fit. Evaluate all options for a split
  // together, after prediction, to avoid one interpreter call per model.
  async function concordances(subjects, predictions) {
    if (!predictions.length) return [];
    return engine.survivalMetrics('concordance', [
      subjects.map(i => time[i]), subjects.map(i => event[i]), ...predictions
    ]);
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

  const models = senCombinations();
  const analyses = models.slice();
  if (covariates.length) {
    for (const inputs of ['clinical', 'combined']) {
      analyses.push({name: inputs === 'clinical' ? 'Clinical Cox' : 'Combined Cox',
        inputs, kind: 'Ridge', alpha: 0, grid: [4, 1, 0.25]});
    }
  }

  // Send all grid options in one request. The worker sees held-out predictors
  // solely for scoring, with their outcome and follow-up columns zeroed.
  const columns = [...genes, ...covariates];
  const designRows = ids.map(i => columns.map(c => c.values[i]).join('\t'));
  const numbers = field => field.split(',').map(Number);
  async function trainingSplit(subjects, splitSeed, options) {
    const training = new Set(subjects);
    const tsv = designRows.map((row,i) =>
      (training.has(i) ? '1\t'+time[i]+'\t'+event[i] : '0\t0\t0')+'\t'+row
    ).join('\n');
    const grid = options.map(({model, parameter}) =>
      [model.inputs || '-', model.selector || '-', model.kind, model.alpha ?? '-', parameter ?? '-'].join('\t')
    ).join('\n');
    const result = await engine.survivalSplit(tsv, grid, p, splitSeed);
    const [header, ...rows] = result.trimEnd().split('\n');
    if (rows.length !== options.length) throw Error('Incomplete survival split response.');
    const [means, deviations, z] = header.split('\t').map(numbers);
    if ([means, deviations, z].some(v => v.length !== columns.length || !v.every(Number.isFinite))) {
      throw Error('Invalid survival screen response.');
    }
    const ranked = genes.map(({gene},i) => ({gene,z:z[i],sd:deviations[i]}))
      .filter(x=>x.sd>0).sort((a,b)=>Math.abs(b.z)-Math.abs(a.z));
    const clinical = covariates.filter((c,i)=>deviations[p+i]>0);
    const predictions = new Map(options.map((option,i)=>[option,rows[i]]));
    function fitModel(option) {
      const row = predictions.get(option);
      if (!row) throw Error('Missing survival fit.');
      const [status, subset, tuning, penalty, mode, values, eta, center, slope, state] = row.split('\t');
      if (status !== 'ok') throw Error(subset || 'Survival learner unavailable.');
      const indices = numbers(subset);
      const scores = numbers(eta);
      const weights = numbers(values);
      if (weights.length !== indices.length || scores.length !== n || !weights.every(Number.isFinite)) {
        throw Error('Invalid fitted survival model dimensions.');
      }
      const metadata = indices.map(j => ({gene:columns[j].gene,source:columns[j].source,mean:means[j],sd:deviations[j]}));
      const fit = {model:option.model.name, features:metadata.map(c=>c.gene), converged:true,
        parameter:tuning==='-' ? option.parameter : tuning, lambda:penalty==='-' ? null : Number(penalty),
        predict:i=>scores[i]};
      if (mode === 'beta') {
        fit.weights = metadata.map((c,j)=>({...c,beta:weights[j],coefficient:weights[j]/c.sd}))
          .filter(c=>c.beta!==0).sort((a,b)=>Math.abs(b.beta)-Math.abs(a.beta));
      } else {
        const total = sum(weights.map(Math.abs));
        fit.featureImportance = true;
        fit.transform = metadata;
        fit.link = center==='-' ? null : {center:+center,slope:+slope};
        if (state && state!=='-') fit.state = JSON.parse(state);
        fit.weights = metadata.map((c,j)=>({...c,importance:Math.abs(weights[j])/total,beta:null,coefficient:null}))
          .filter(c=>c.importance>0).sort((a,b)=>b.importance-a.importance);
      }
      return fit;
    }
    return {data:{...riskSets(subjects),ranked,clinical},fitModel};
  }

  // Every selector, screen, transformation and tuning choice is trained again
  // inside the inner folds. A failed fold cannot improve a candidate's rank.
  async function tune(subjects, state) {
    const options = analyses.map(model => model.grid.map(parameter =>
      ({model, parameter, pairs: 0, credit: 0, errors: []})));
    for (const [k, {train, test}] of partitions(subjects, inner, state).entries()) {
      const split = await trainingSplit(train, state * 10 + k, options.flat());
      const available = [];
      for (const option of options.flat()) {
        try {
          const fit = split.fitModel(option);
          const scores = test.map(fit.predict);
          if (!scores.every(Number.isFinite)) throw Error('Nonfinite validation scores');
          available.push({option, scores});
        } catch (error) {
          option.errors.push('inner ' + (k + 1) + ': ' + error.message);
        }
      }
      const values = await concordances(test, available.map(v => v.scores));
      available.forEach(({option}, i) => {
        option.pairs += values[i][0];
        option.credit += values[i][1];
      });
    }
    return options.map(family => {
      const valid = family.filter(o => !o.errors.length && o.pairs);
      if (valid.length) return valid.reduce((a, b) => b.credit > a.credit ? b : a);
      return {...family[0], invalid: [...new Set(family.flatMap(o => o.errors))].join('; ') || 'No comparable validation pairs'};
    });
  }

  function fitted(split, option) {
    if (option.invalid) throw Error(option.invalid);
    const fit = split.fitModel(option);
    const data = split.data;
    const eta = data.order.map(fit.predict);
    if (!eta.every(v => Number.isFinite(v) && Math.abs(v) < 300)) throw Error('Unstable training predictors');

    return {...fit, innerC: option.credit / option.pairs};
  }

  const splits = partitions(ids, outer, seed);
  const fold = Array(n), high = Array(n), folds = [];
  const followup = Math.min(...splits.map(({train}) => Math.max(...train.map(i => time[i]))));
  const horizons = await engine.survivalMetrics('horizons', [time, event], [followup]);
  const targets = horizons.filter(row => row[0] > 0).map(([time, cases, controls, censorSurvival]) =>
    ({time, cases, controls, censorSurvival}));
  const targetTimes = targets.map(t => t.time);
  if (!targets.length || ![12,36,60].includes(targetTimes[0])) {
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
  async function estimateBaselines(subjects, data, fits) {
    if (!fits.length) return;
    const train = new Set(subjects);
    const times = data.groups.filter(g => g.d).map(g => g.time).reverse();
    const estimates = await engine.survivalMetrics('baseline', [
      ids.map(i => train.has(i) ? time[i] : 0), ids.map(i => train.has(i) ? event[i] : 0),
      ...fits.map(({fit}) => ids.map(fit.predict))
    ], targetTimes);
    fits.forEach((v, j) => {
      const row = estimates[j];
      const [cutoff, mean, sd, scoreCutoff] = row;
      const baseline = times.map((time,i) => ({time, hazard:row[i+4]}));
      Object.assign(v.fit, {cutoff, mean, sd, scoreCutoff, baseline});
      const offset = 4 + times.length;
      v.scores = row.slice(offset,offset+n);
      v.predictions = targets.map((_,k) => row.slice(offset+(k+1)*n,offset+(k+2)*n));
    });
  }

  const attempts = [];
  // Order candidates before evaluation. The held-out fold never breaks ties.
  async function trainCandidates(subjects, state, foldNumber) {
    const choices = await tune(subjects, state);
    const split = await trainingSplit(subjects, state, choices);
    const fittedModels = [];
    for (const option of choices) {
      const row = {fold: foldNumber, algorithm: option.model.name, parameter: option.parameter,
        innerC: option.invalid ? null : option.credit / option.pairs};
      attempts.push(row);
      try {
        const fit = fitted(split, option);

        Object.assign(row, {parameter: fit.parameter, lambda: fit.lambda, features: fit.features,
          genes: fit.weights.map(w => w.gene), status: 'fitted'});
        fittedModels.push({model:option.model, fit, row});
      } catch (error) {
        row.status = 'unavailable';
        row.reason = error.message;
      }
    }
    await estimateBaselines(subjects, split.data, fittedModels);
    const valid = fittedModels.filter(({fit, row}) => {
      if (fit.sd > 0) return true;
      row.status = 'unavailable';
      row.reason = 'Constant training predictor';
      return false;
    });
    const ranking = valid.filter(v => !v.model.inputs).sort((a, b) => b.fit.innerC - a.fit.innerC);
    if (!ranking.length) throw Error('No eligible survival combination in split ' + foldNumber + '. Check follow-up and variable genes.');
    ranking[0].row.chosen = true;
    return {valid, chosen: ranking[0].fit, data: split.data};
  }

  for (const [k, {train, test}] of splits.entries()) {
    progress({step:k+1,total:outer+1});
    const {valid, chosen, data} = await trainCandidates(train, seed + k + 1, k + 1);
    const evaluable = valid.filter(({fit, row}) => {
      if (test.every(i => Number.isFinite(fit.predict(i)))) return true;
      if (fit === chosen) throw Error('Nonfinite score from the selected survival model.');
      row.status = 'unavailable';
      row.reason = 'Nonfinite held-out score';
      return false;
    });
    const estimates = await concordances(test, evaluable.map(v => test.map(v.fit.predict)));
    for (const [j, {model, fit, row, scores, predictions}] of evaluable.entries()) {
      const record = records.get(model);
      for (const i of test) {
        record.rawScores[i] = fit.predict(i);
        record.scores[i] = scores[i];
        targets.forEach((_, h) => { record.predictions[h][i] = predictions[h][i]; });
      }
      record.foldC[k] = estimates[j][0] ? estimates[j][2] : null;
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

  // Numeric row tags are shared by the R and Python validation interfaces.
  // This layer only restores the named plot and manuscript data structures.
  const km = {high:[],low:[]};
  const logrank = {};
  async function metrics(record) {
    const horizons = targets.map((target,k) => ({
      ...target, predictions:record.predictions[k], roc:[], dca:[], calibration:[]
    }));
    const rows = await engine.survivalMetrics('summary',
      [time,event,high.map(Number),...record.predictions], targetTimes);
    for (const [tag, id, a, b, c, d] of rows) {
      if (tag <= 2 && record === oof) {
        (tag === 1 ? km.high : km.low).push({time:id,survival:a,atRisk:b,events:c,censored:d});
      } else if (tag === 3 && record === oof) {
        logrank.chi2 = id < 0 ? null : id;
        logrank.p = a < 0 ? null : a;
      } else if (tag === 4) {
        Object.assign(horizons[id-1], {auc:a,brier:b});
      } else if (tag === 5) {
        horizons[id-1].roc.push({fpr:a,tpr:b});
      } else if (tag === 6) {
        horizons[id-1].dca.push({threshold:a,model:b,all:c,none:d});
      } else if (tag === 7) {
        horizons[id-1].calibration.push({predicted:a,observed:b,n:c});
      }
    }
    const [pairs,,value] = pooled.get(record);
    return {cIndex:pairs ? value : null,pairs,horizons,scores:record.scores,
      rawScores:record.rawScores,foldC:record.foldC};
  }

  // Retune on all patients using new inner folds, without using outer test performance.
  progress({step:outer+1,total:outer+1});
  const refit = await trainCandidates(ids, seed + outer + 1, 'refit');
  const full = refit.data;
  const {predict: unused, ...final} = refit.chosen;
  const completeRecords = [oof,...records.values()].filter(r => r.scores.every(Number.isFinite));
  const summary = await concordances(ids, completeRecords.map(r => r.scores));
  const pooled = new Map(completeRecords.map((record,i) => [record,summary[i]]));
  const primary = await metrics(oof);
  const candidates = models.map(model => {
    const record = records.get(model);
    const complete = record.scores.every(Number.isFinite);
    const cIndex = complete && pooled.get(record)[0] ? pooled.get(record)[2] : null;
    const history = attempts.filter(item => item.algorithm === model.name);
    const failures = history.filter(item => item.reason).map(item => item.fold + ': ' + item.reason);
    return {name:model.name, selector:model.selector, kind:model.kind,
      cIndex, foldC:record.foldC, selected:record.selected, scores:record.scores,
      innerC:history.at(-1).innerC, finalFit:history.at(-1).status,
      status:complete ? 'complete OOF' : 'incomplete OOF', failures};
  });
  const completed = candidates.filter(c => Number.isFinite(c.cIndex)).length;
  const tests = await engine.survivalMetrics('screen', [full.ranked.map(r => r.z)]);
  const screen = full.ranked.map(({gene,z}, i) => ({gene,z,p:tests[i][0],q:tests[i][1],
    selected:folds.filter(f => f.genes.includes(gene)).length}));
  let comparisons = null;
  if (covariates.length) {
    const clinicalFits = refit.valid.filter(v => v.model.inputs);
    if (clinicalFits.length === 2 && clinicalFits.every(v => records.get(v.model).scores.every(Number.isFinite))) {
      comparisons = {};
      for (const {model, fit} of clinicalFits) {
        const {predict, ...params} = fit;
        comparisons[model.inputs] = {...params, ...await metrics(records.get(model))};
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
    'We implemented the 117 specifications in Supplementary Data 6 of Xu et al. [1] in ' + language + ' for a single cohort. The grid contained 20 direct learners and 97 two-stage procedures. AIC stepwise Cox used forward, backward and bidirectional searches. Ridge penalties were 4, 1 and 0.25. Elastic net (alpha 0.1 to 0.9 in steps of 0.1) and lasso used 75%, 45% and 20% of lambda-max. The partial likelihood loss was averaged over deaths.',
    'Componentwise CoxBoost used up to 100 updates with a penalty of nine times the death count. SuperPC used PC1 of the upper half by absolute Cox score. Cox-PLS used up to two components. Random survival forests (RSF) used 64 bootstrap trees and log-rank splitting. Cox gradient boosting used 60 depth-two trees at learning rate 0.05. Linear survival-SVM used pairwise squared hinge loss and L2 regularization (C = 1).',
    'First-stage filters retained nonzero stepwise, lasso (45% of lambda-max) or CoxBoost coefficients, or up to half of genes by positive RSF split importance. Inner validation maximized comparable-pair-weighted Harrell C. Failed fits were logged and excluded, and pooled estimates required predictions for every patient.',
    comparisons ? 'Clinical-only and joint clinical plus screened-gene ridge Cox models were tuned separately on identical splits.' : '',
    'Pooled outer-fold concordance used scores standardized to the training distribution. High risk meant a score above the training median. Kaplan–Meier curves and log-rank comparisons are exploratory.',
    'RSF and SVM scores used a training-only ridge Cox link (lambda 0.1 on standardized scores). Held-out event probabilities used training Breslow baseline hazards. Cumulative/dynamic AUC, Brier scores and decision curves used inverse censoring weights. Calibration compared predicted risk with one minus Kaplan–Meier survival by risk quantile.',
    'We retuned and refitted the final specification on the full cohort. Full-data screening P values used Benjamini–Hochberg adjustment. Internal performance estimates describe the selection procedure.'
  ].filter(Boolean).join(' ');
  return {n, events, outer, inner, seed, method: 'Nested survival cross-validation',
    ...final, ...primary, high, fold, km, logrank, candidates, screen, folds, attempts, completed,
    clinical: comparisons, warnings, methods};
}

