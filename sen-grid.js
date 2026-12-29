'use strict';

// Xu et al., Supplementary Data 6 (MOESM7). Names normalized for α and case.
// These are model specifications only. No published rankings or scores are inputs.
function senCombinations() {
  const elastic = Array.from({length: 9}, (_, j) => 'Enet[α=' + ((j + 1) / 10).toFixed(1) + ']');
  const step = ['StepCox[forward]', 'StepCox[backward]', 'StepCox[both]'];
  const others = ['SuperPC', 'plsRcox', 'CoxBoost', 'RSF', 'GBM', 'survival-SVM'];
  const penalized = ['Ridge', 'Lasso', ...elastic];
  const specs = [];
  function add(selector, kinds) {
    for (const kind of kinds) {
      const alpha = kind === 'Ridge' ? 0 : kind === 'Lasso' ? 1 :
        kind.startsWith('Enet') ? Number(kind.slice(7, -1)) : null;
      const name = selector ? selector + ' + ' + kind : kind;
      const grid = alpha === null ? [null] : alpha === 0 ? [4, 1, 0.25] : [0.75, 0.45, 0.2];
      specs.push({name, kind, selector, alpha, grid});
    }
  }
  add('', [...penalized, ...others, ...step]);
  for (const selector of step) add(selector, [...penalized, ...others]);
  add('Lasso', [...others, ...step]);
  add('CoxBoost', [...penalized, ...others.filter(k => !['RSF', 'CoxBoost'].includes(k)), ...step]);
  add('RSF', [...penalized, ...others.filter(k => k !== 'RSF'), ...step]);
  if (new Set(specs.map(m => m.name)).size !== 117 || specs.some(m => Number.isNaN(m.alpha))) {
    throw Error('Invalid survival search grid.');
  }
  return specs;
}
