'use strict';

// Freeze the interpreter at run start. A gallery re-export uses the original call log.
let bulkSession = null;
let archivedEngine = null;

function pythonPlan() {
  if (personalWorkspace) return false;
  return bulkSession ? bulkSession.language === 'Python' : $('rpEngine')?.value === 'python';
}

function bulkLanguage() {
  return pythonPlan() ? 'Python' : 'R';
}

function bulkEngine() {
  if (bulkSession) return bulkSession.engine;
  return import((pythonPlan() ? './python-engine.mjs' : './webr-engine.mjs') + releaseQuery);
}

function engineMethod(method) {
  if (!pythonPlan()) return method === 'voom' ? 'limma–voom' : method;
  return method === 'voom' ? 'Python · weighted empirical Bayes' : 'Python · empirical Bayes';
}

function engineText(label) {
  if (!pythonPlan() || typeof label !== 'string') return label;
  return label.replace(/limma[–\/-]voom/gi, 'Python voom-style weighted model')
    .replace(/\blimma\b/gi,'Python empirical Bayes')
    .replace(/\be1071\b/g,'scikit-learn')
    .replace(/R \/ dynamicTreeCut|dynamicTreeCut/g, 'SciPy adaptive tree split')
    .replace(/ConsensusClusterPlus/g,'Python consensus clustering')
    .replace(/WebR/g,'Pyodide');
}

function configureBulkMethod(survival) {
  const menu=$('method');
  const hideDESeq=pythonPlan()||survival;
  if (hideDESeq && menu.value==='DESeq2') menu.value='voom';
  for (const option of menu.options) {
    option.dataset.rText ??= option.textContent;
    if (option.value==='DESeq2') option.disabled=option.hidden=hideDESeq;
    else option.textContent=pythonPlan() ? (option.value==='limma'?'Python · EB · log₂':'Python · weighted EB · counts') : option.dataset.rText;
  }
}

function renderBulkEngine(survival=false) {
  configureBulkMethod(survival);
  $('rpEngineTitle').textContent=lng('分析语言','Analysis language');
  $('rpEngineHelp').textContent=pythonPlan()
    ?lng('SciPy · scikit-learn。首次运行需加载 Python，聚类与 R 可能有差异。','SciPy · scikit-learn. Python loads on first use. Clusters can differ from R.')
    :lng('limma · e1071。五套方案共用此选择，计算在浏览器内完成。','limma · e1071. Applies to all five protocols in this browser.');
  if(survival && $('method').value==='voom'){
    const model=engineMethod('voom');
    $('rpEngineHelp').textContent=lng('本方案对 counts 使用 '+model+'。','This protocol analyzes counts with '+model+'.');
  }
  $('rpEngineInfo').textContent=lng('计算说明与源码','Implementation and source');
  $('rpEngineScope').textContent=lng(
    '所选语言运行统计模型。Python 对 log₂ 表达量使用经验贝叶斯线性模型，对 counts 使用精度加权模型。DESeq2 仅供 R 选择。数据读取、分折、汇总、绘图及文档生成共用网页代码，对接使用独立的 Vina 引擎。',
    'The selected runtime fits the statistical models. Python uses empirical Bayes linear models and precision weighting for counts. DESeq2 requires R. Both engines share data handling, fold allocation, summaries, figures and export. Docking uses Vina.');
  const link=$('rpEngineSource');
  link.href='https://github.com/BOBOgdpu/bioinfo-workbench/blob/pages-v63/'+(pythonPlan()?'python':'webr')+'-engine.mjs';
  link.textContent=lng('查看 '+bulkLanguage()+' 计算入口 ↗',bulkLanguage()+' implementation ↗');
}

function changeBulkEngine() {
  resetResults();
  archivedEngine=null;
  renderBulkEngine();
  try { localStorage.setItem('bulk-language',$('rpEngine').value); } catch {}
}

async function withBulkEngine(protocol, run) {
  if (bulkSession) throw Error(lng('已有分析正在运行','Analysis already running'));
  const language=bulkLanguage();
  message('researchRunStatus',lng('正在加载 '+language+' 计算环境，首次运行需要下载依赖…','Loading '+language+' and dependencies…'));
  const module=await bulkEngine();
  const audit={language,protocol,source:state.source,release:releaseQuery,calls:{},cached:{},failures:[],
    shared:'JavaScript coordinates data input, matching, resampling, post-processing, visualization and export. External resources and optional tools have their own implementations.'};
  const engine={};
  for (const [name,fn] of Object.entries(module)) {
    if (typeof fn !== 'function') continue;
    engine[name]=async (...args)=>{
      try {
        const value=await fn(...args);
        audit.calls[name]=(audit.calls[name]||0)+1;
        if(name==='analysisVersions')audit.loadedVersions=value;
        if(name==='differential')audit.runtime=value.runtime;
        return value;
      } catch (error) {
        audit.failures.push({name,error:error.message});
        throw error;
      }
    };
  }
  bulkSession={language,engine,releasePython:language==='Python'?module.shutdown:null};
  archivedEngine=audit;
  try {
    if (language==='Python') audit.packages=await engine.checkAnalysisPackages();
    message('researchRunStatus',lng('正在运行 '+language+' 分析…','Running analysis in '+language+'…'));
    await run();
  } finally {
    bulkSession=null;
    if (language==='Python') module.shutdown();
  }
}

function saveEngineAudit(folder,path) {
  if (!archivedEngine) return;
  archivedEngine.source=state.source;
  folder.file(path+'/engine-audit.json',JSON.stringify(archivedEngine,null,2));
}

function recordBulkCache(method) {
  if (!bulkSession) return;
  const cached=archivedEngine.cached;
  cached[method]=(cached[method]||0)+1;
}

async function largeGraphCliques(edges) {
  const worker = new Worker('./clique-worker.js' + releaseQuery);
  try {
    const result = await new Promise((resolve, reject) => {
      worker.onmessage = ({data}) => data.error ? reject(Error(data.error)) : resolve(data);
      worker.onerror = event => reject(Error(event.message || 'Could not load clique worker.'));
      worker.postMessage({edges, limit: 50000000});
    });
    const {rows, ...summary} = result;
    if (bulkSession) {
      archivedEngine.cliqueSearches ??= [];
      archivedEngine.cliqueSearches.push({method:'Pivoted Bron–Kerbosch (shared worker)', ...summary});
    }
    return rows;
  } finally {
    worker.terminate();
  }
}

async function planRankHubs(edges, top, count, maxVisits=200000) {
  const pairs = edges.map(([a,b]) => [a,b]);
  const args = [pairs,top,count,maxVisits];
  if (pairs.length >= 3000) args.push(await largeGraphCliques(pairs));
  const raw=await (await analysisEngine()).rankHubs(...args);
  const [header,...data]=cells(raw);
  const rows=data.map(row=>row.map((v,i)=>i===0||i===3?v:+v));
  rows.sort((a,b)=>b[1]-a[1]||a[0].localeCompare(b[0]));
  return {table:[header,...rows],hubs:rows.filter(row=>row[1]===count).map(row=>row[0])};
}

async function bulkOra(rows,gmt,direction) {
  const result=overrepresentation(rows,gmt,direction,true);
  if (result.terms.length) {
    const tests=result.terms.map(term=>[result.size,term.size,result.count,term.overlap.length]);
    const p=await (await analysisEngine()).overlapTests(tests);
    result.terms.forEach((term,i)=>term.p=p[i]);
    adjust(result.terms);
  }
  return result;
}

function modelLabel(method,zh=false) {
  if (!pythonPlan()) return method==='voom'?'limma-voom':method;
  if (method==='voom') return zh?'Python 加权线性模型及经验贝叶斯估计':'weighted linear models with empirical Bayes moderation in Python';
  return zh?'Python 经验贝叶斯线性模型':'linear models with empirical Bayes moderation in Python';
}

function enginePlotLabel(r,version=true) {
  if (pythonPlan()) return r.method==='voom'?'Python · weighted EB':'Python · linear EB';
  return engineMethod(r.method)+(version?' '+r.version:'');
}
