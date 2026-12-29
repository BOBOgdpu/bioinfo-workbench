export const sources = ['workbench-de.py', 'workbench-network.py', 'workbench-stats.py', 'workbench-models.py', 'workbench-gsea.py', 'workbench-topology.py', 'workbench-survival-trees.py', 'workbench-survival.py', 'workbench-extra.py'];
const pending = new Map();
let worker;
let serial = 0;

export function shutdown() {
  worker?.terminate();
  worker = undefined;
  for (const promise of pending.values()) promise.reject(Error('Python worker stopped'));
  pending.clear();
}

function call(name, ...args) {
  if (!worker) {
    const url = new URL('./python-worker.js' + new URL(import.meta.url).search, import.meta.url);
    worker = new Worker(url);
    worker.onmessage = ({data}) => {
      const job = pending.get(data.id);
      if (!job) return;
      pending.delete(data.id);
      if (data.error) {
        const message = data.error.trim().split('\n').at(-1);
        job.reject(Error('Python · ' + job.name + ' · ' + message));
        if (job.name === 'package_versions') shutdown();
      } else {
        job.resolve(data.value);
      }
    };
    worker.onerror = event => {
      for (const job of pending.values()) job.reject(Error(event.message || 'Python worker failed'));
      shutdown();
    };
  }
  return new Promise((resolve, reject) => {
    const id = ++serial;
    pending.set(id, {resolve, reject, name});
    try {
      worker.postMessage({id, name, args, files: sources});
    } catch (error) {
      pending.delete(id);
      reject(error);
    }
  });
}

export async function checkAnalysisPackages() {
  const packages = await call('package_versions');
  return Object.entries(packages).map(([name, version]) => ({name, ready: true, version}));
}

export async function analysisVersions() {
  const packages = await call('package_versions');
  return Object.entries(packages).filter(([name]) => name !== 'Python')
    .map(([name, version]) => name + ' ' + version).join(', ');
}

export const differential = (...args) => call('run_de', ...args);
export const runNetwork = (...args) => call('run_network', ...args);
export const planConsensus = (...args) => call('plan_consensus', ...args);
export const compareScores = (...args) => call('compare_scores', ...args);
export const immuneSvr = (...args) => call('immune_svr', ...args);
export const partialP = (...args) => call('partial_p', ...args);
export const contrastTails = (...args) => call('contrast_tails', ...args);
export const participantContrasts = (...args) => call('participant_contrasts', ...args);
export const pathwayActivity = (...args) => call('empirical_gsva', ...args);
export const fitRidge = (...args) => call('fit_ridge', ...args);
export const overlapTests = (...args) => call('overlap_tests', ...args);
export const fisherExact = table => call('response_fisher', table);
export const bootstrapEffects = (...args) => call('bootstrap_effects', ...args);
export const rankHubs = (...args) => call('rank_hubs', ...args);
export const geneSetTest = (...args) => call('run_gsea', ...args);
export const signatureScores = (...args) => call('signature_scores', ...args);
export const xcellAdjust = (...args) => call('xcell_adjust', ...args);
export const permutationTest = (...args) => call('permutation_test', ...args);
export const rankDiagnostics = (...args) => call('rank_diagnostics', ...args);
export const survivalSplit = (...args) => call('survival_split', ...args);
export const tideScores = (...args) => call('tide_scores', ...args);
export const cmapScores = (...args) => call('cmap_scores', ...args);
export const fitModel2Pathways = (...args) => call('fit_model2_pathways', ...args);
export const model3Spearman = (...args) => call('model3_spearman', ...args);
export const hubContrasts = (...args) => call('hub_contrasts', ...args);
export const cvMetrics = (...args) => call('cv_metrics', ...args);
export const survivalMetrics = (mode, matrix, targets=[]) => call('survival_metrics', mode, matrix, targets);
