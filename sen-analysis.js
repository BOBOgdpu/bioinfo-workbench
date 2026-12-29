'use strict';

// Collapse identifiers without consulting follow-up, subgroup or differential expression.
async function senExpression(d,outputs){
  const panel=await response('sen-genes.json'+releaseQuery).then(r=>r.json());
  const renames=await response('hgnc-previous-symbols.json').then(r=>r.json());
  const ensembl=!state.annotation&&state.matrix.rows.some(r=>/^ENSG\d{11}/.test(r.id))?await tcgaSymbols():null;
  const counts=state.geoCounts||(!state.tcga&&$('method').value!=='limma');
  const records=new Map(),probes=[];
  for(const {id,values} of state.matrix.rows){
    const symbols=geneSymbols(state.annotation?.[id]??ensembl?.[id.split('.')[0]]??id,'Homo sapiens',renames);
    if(symbols.length!==1||!d.indices.every(i=>Number.isFinite(values[i])))continue;
    if(counts&&d.indices.some(i=>values[i]<0||!Number.isInteger(values[i])))throw Error(lng('请核对表达尺度，counts 必须为非负整数。','Check the input scale. Counts must be nonnegative integers.'));
    const name=symbols[0];
    if(!records.has(name))records.set(name,{name,features:0,sum:Array(d.n).fill(0)});
    const row=records.get(name);
    row.features++;
    d.indices.forEach((i,j)=>row.sum[j]+=values[i]);
    probes.push({id,gene:name});
  }
  const totals=counts?sampleTotals(d.indices):null;
  if(totals?.some(x=>x<=0))throw Error(lng('存在空的测序文库。','Empty count library.'));
  const genes=[];
  for(const row of records.values()){
    const values=row.sum.map((x,j)=>counts?Math.log2(1+x*1e6/totals[j]):x/row.features);
    const mean=avg(values);
    const variance=values.reduce((sum,v)=>sum+(v-mean)**2,0)/(d.n-1);
    if(variance>1e-12)genes.push({name:row.name,values,variance,raw:counts?row.sum:values,features:row.features});
  }
  genes.sort((a,b)=>a.name.localeCompare(b.name,'en'));
  const lookup=new Map(genes.map(g=>[g.name,g]));
  const keys=panel.genes.map(x=>renames[x]||x);
  const distinct=[...new Set(keys)];
  const related=distinct.filter(x=>lookup.has(x)).map(x=>lookup.get(x));
  d.coverage={reference:distinct.length,measured:distinct.filter(x=>records.has(x)).length};
  d.matched=related.length;
  d.total=genes.length;
  d.panel=panel;
  d.assay=counts?'voom':'limma';
  d.converted=!!state.geoImport?.converted;
  d.scale=counts?'linear':state.tcga||state.geoImport?.converted?'log1':d.inputScale||'log';
  outputs.tsv('CellAge-coverage',[['CellAge_symbol','mapped_symbol','complete_features','variable'],...keys.map((x,j)=>[panel.genes[j],x,records.get(x)?.features||0,lookup.has(x)])]);
  return {genes,related,probes};
}

// Small cohorts can establish coverage and observed dispersion, without
// assigning subtypes or converting original tissue labels into risk groups.
function senDescribeCoverage(d,related,outputs){
  d.descriptive=true;
  d.dispersion=related.map(g=>{
    const values=g.values.slice().sort((a,b)=>a-b);
    const quantile=q=>{
      const position=(values.length-1)*q;
      const i=Math.floor(position);
      return values[i]+(values[Math.ceil(position)]-values[i])*(position-i);
    };
    const q1=quantile(.25),q3=quantile(.75);
    return {gene:g.name,min:values[0],q1,median:quantile(.5),q3,max:values.at(-1),iqr:q3-q1};
  }).sort((a,b)=>b.iqr-a.iqr||a.gene.localeCompare(b.gene,'en'));
  if(d.dispersion.length)outputs.tsv('CellAge-expression',[
    ['gene','min','Q1','median','Q3','max','IQR'],
    ...d.dispersion.map(x=>[x.gene,x.min,x.q1,x.median,x.q3,x.max,x.iqr])
  ]);
}

function senMatrix(d,genes){
  return asTsv([['gene',...d.samples],...genes.map(g=>[g.name,...g.values])]);
}

async function senCluster(d,genes,outputs){
  const {planConsensus}=await analysisEngine();
  const result=await planConsensus(senMatrix(d,genes),100,9,'km',true);
  const [clusters,metrics,ranges,similarity,order]=result;
  const assigned=new Map(cells(clusters).slice(1).map(([id,k])=>[id,+k]));
  d.cluster=d.samples.map(id=>assigned.get(id));
  if(!d.cluster.every(Number.isInteger))throw Error('Consensus assignments did not match samples.');
  d.k=Math.max(...d.cluster);
  const [header,...diagnostics]=cells(metrics);
  const expressionColumn=header.indexOf('expression_silhouette');
  d.pac=diagnostics.map(row=>({k:+row[0],pac:+row[2],silhouette:+row[1],expression:+row[expressionColumn]}));
  d.consensus=cells(similarity).map(row=>row.map(Number));
  d.order=order.split('\n').map(x=>+x-1);
  outputs.tsv('consensus-diagnostics',[header.map(h=>h==='silhouette'?'consensus_silhouette':h),...diagnostics]);
  outputs.tsv('subtype-gene-range',cells(ranges));
  outputs.tsv('consensus-matrix',[['sample',...d.samples],...d.consensus.map((row,i)=>[d.samples[i],...row])]);
  const selected=d.pac.find(x=>x.k===d.k);
  return {summary:d.k+' clusters · consensus silhouette '+fmt(selected.silhouette)+' · expression silhouette '+fmt(selected.expression)+' · PAC '+fmt(selected.pac)};
}

function senContrast(d,groups,ref,test){
  const order=groups.map((_,i)=>i).sort((a,b)=>groups[a]-groups[b]);
  const nA=groups.filter(v=>!v).length;
  const indices=order.map(i=>d.indices[i]);
  return {ref,test,nA,nB:d.n-nA,order,indices,design:participantDesign(indices.map(i=>state.samples[i]))};
}

async function senNetwork(d,genes,related,outputs){
  const {runNetwork}=await analysisEngine();
  const selected=genes.slice().sort((a,b)=>b.variance-a.variance).slice(0,1200);
  d.networkN=selected.length;
  const input=senMatrix(d,selected);
  const contrast=senContrast(d,d.cluster.map(k=>Number(k!==1)),'C1',d.k===2?'C2':'C2+');
  let fit=await runNetwork(input,0,30,d.cluster.map(k=>Number(k!==1)),.85);
  const diagnostics=cells(fit.power);
  outputs.tsv('network-power',diagnostics);
  const beta=diagnostics.slice(1).find(x=>+x[1]>=.85);
  d.fallback=!beta;
  d.beta=beta?+beta[0]:6;
  if(!fit.modules)fit=await runNetwork(input,d.beta,30);
  const assignment=cells(fit.modules).slice(1);
  const [header,...data]=cells(fit.eigengenes);
  const eigengenes=new Map(data.map(([id,...values])=>[id,values.map(Number)]));
  const stats=header.slice(1).map((id,j)=>({
    name:id.replace(/^ME/,'M'),values:contrast.order.map(i=>eigengenes.get(d.samples[i])[j])
  }));
  outputs.tsv('network-genes',cells(fit.modules));
  outputs.tsv('network-eigengenes',cells(fit.eigengenes));
  drawSoftPower(fit,d.beta,.85);
  drawModuleTree(fit,assignment);
  d.networkReady=true;
  if(!stats.length)return {status:'empty',summary:'No non-grey module'};
  await testParticipantScores(stats,contrast);
  d.modules=stats.map(({name,r,p,q})=>({name,r,p,q,size:assignment.filter(x=>x[1]===name).length}))
    .filter(x=>Number.isFinite(x.r)).sort((a,b)=>Math.abs(b.r)-Math.abs(a.r));
  d.selected=d.modules[0]?.name;
  const senescence=new Set(related.map(g=>g.name));
  d.shared=assignment.filter(([name,module])=>module===d.selected&&senescence.has(name)).map(row=>row[0]);
  outputs.tsv('module-subtype',[['module','genes','r','P','BH_adjusted_P','selected'],...d.modules.map(x=>[x.name,x.size,x.r,x.p,x.q,x.name===d.selected])]);
  outputs.tsv('module-CellAge-overlap',[['gene','module'],...d.shared.map(name=>[name,d.selected])]);
  return {summary:d.modules.length+' modules · β = '+d.beta+(d.fallback?' (fallback)':'')+' · '+d.shared.length+' shared genes',version:fit.version};
}

async function senFit(d,related,outputs){
  const progress=({step,total})=>{
    const phase=step===total?lng('全队列重拟合','Full-cohort refit'):
      lng('外层交叉验证','Outer fold')+' '+step+' / '+(total-1);
    outputs.progress(bulkLanguage()+' · '+lng('正在比较 117 种生存模型组合','Comparing 117 survival specifications')+' · '+phase);
  };
  d.model=await senNativeSurvival(d.indices.map((_,i)=>related.map(row=>row.values[i])),
    d.time,d.event,related.map(row=>row.name),d.clinical,progress,await analysisEngine(),bulkLanguage());
  const m=d.model;
  const gridNames=new Set(m.candidates.map(c=>c.name));
  outputs.tsv('candidate-models',[
    ['algorithm','pooled_OOF_C','outer_folds_chosen',...m.foldC.map((_,i)=>'C_fold_'+(i+1)),
      'selector','learner','OOF_status','full_data_inner_C','refit_status','selected_for_refit','failures'],
    ...m.candidates.map(c=>[c.name,c.cIndex??'NA',c.selected,...c.foldC.map(x=>x??'NA'),
      c.selector||'direct',c.kind,c.status,c.innerC??'NA',c.finalFit,c.name===m.model,c.failures.join(' | ')])]);
  outputs.tsv('combination-fit-audit',[
    ['split','family','algorithm','tuning','lambda','inner_C','input_features','retained_features','fit_status','chosen','test_C','reason'],
    ...m.attempts.map(a=>[a.fold,gridNames.has(a.algorithm)?'expression':'clinical comparator',a.algorithm,
      a.parameter??'NA',a.lambda??'NA',a.innerC??'NA',a.features?.join(';')||'',a.genes?.join(';')||'',
      a.status,!!a.chosen,a.testC??'NA',a.reason||''])]);
  outputs.tsv('candidate-OOF',[
    ['sample','outer_fold',...m.candidates.map(c=>c.name)],
    ...d.samples.map((id,i)=>[id,m.fold[i],...m.candidates.map(c=>c.scores[i]??'NA')])]);
  outputs.tsv('nested-validation',[['fold','train','test','training_deaths','algorithm','parameter','lambda','inner_C','test_C','median','converged','features'],
    ...m.folds.map(f=>[f.fold,f.train,f.test,f.events,f.model,f.parameter,f.lambda,f.innerC,f.cIndex,f.cutoff,f.converged,f.genes.join(';')])]);
  outputs.tsv('Cox-screen',[['gene','score_z','P','BH_adjusted_P','outer_folds_retained'],...m.screen.map(r=>[r.gene,r.z,r.p,r.q,r.selected])]);
  const models=[['Expression',m],...Object.entries(m.clinical||{})];
  outputs.tsv('final-coefficients',[['model','variable','source','mean','SD','beta_per_SD','raw_coefficient','LP_median','in_leading_module','relative_importance'],
    ...models.flatMap(([label,fit])=>fit.weights.map(w=>[label,w.gene,w.source,w.mean,w.sd,w.beta??'NA',w.coefficient??'NA',fit.cutoff,d.shared.includes(w.gene),w.importance??'NA']))]);
  outputs.tsv('baseline-hazards',[['model','months','cumulative_hazard'],...models.flatMap(([label,fit])=>fit.baseline.map(h=>[label,h.time,h.hazard]))]);
  outputs.tsv('OS-validation',[['model','OOF_C','comparable_pairs','months','cases','controls','IPCW_AUC','IPCW_Brier'],
    ...models.flatMap(([label,f])=>f.horizons.length?f.horizons.map(h=>[label,f.cIndex,f.pairs,h.time,h.cases,h.controls,h.auc,h.brier]):[[label,f.cIndex,f.pairs,'NA','NA','NA','NA','NA']])]);
  outputs.tsv('risk-KM',[['group','months','survival','at_risk','deaths','censored'],...Object.entries(m.km).flatMap(([g,curve])=>curve.map(h=>[g,h.time,h.survival,h.atRisk,h.events,h.censored]))]);
  if(m.horizons.length){
    outputs.tsv('risk-calibration',[['months','N','predicted','observed'],...m.horizons.flatMap(h=>h.calibration.map(r=>[h.time,r.n,r.predicted,r.observed]))]);
    outputs.tsv('risk-DCA',[['months','threshold','model','all','none'],...m.horizons.flatMap(h=>h.dca.map(r=>[h.time,r.threshold,r.model,r.all,r.none]))]);
    outputs.tsv('risk-ROC',[['months','FPR','TPR'],...m.horizons.flatMap(h=>h.roc.map(r=>[h.time,r.fpr,r.tpr]))]);
  }
  return {summary:m.completed+'/'+m.candidates.length+' complete OOF · '+m.outer+' × '+m.inner+' CV · C = '+fmt(m.cIndex)+' · '+m.model+' · '+m.weights.length+' genes'};
}

async function senExpressionFit(d,genes,order,includeVisual){
  const {differential}=await analysisEngine();
  const tsv=asTsv([['feature',...order.map(i=>d.samples[i])],...genes.map(g=>[g.name,...order.map(i=>g.raw[i])])]);
  const keys=asTsv([['feature','key'],...genes.map(g=>[g.name,'gene:'+g.name])]);
  const fit=await differential(tsv,order.map(i=>d.groups[i]),d.assay,.05,1,keys,true,null,false,includeVisual);
  const rows=cells(fit.results).slice(1).map(([gene,f,p,q])=>{
    const fc=+f,call=+q<.05&&Math.abs(fc)>=1?(fc>0?'up':'down'):'';
    return {gene,id:gene,symbols:[gene],fc,p:+p,q:+q,call};
  }).filter(x=>[x.p,x.q,x.fc].every(Number.isFinite)).sort((a,b)=>a.p-b.p);
  return {fit,rows};
}

async function senDifferential(d,genes,contrast,outputs){
  const {fit,rows}=await senExpressionFit(d,genes,contrast.order,true);
  const up=rows.filter(x=>x.call==='up').length,down=rows.filter(x=>x.call==='down').length;
  d.de={rows,up,down,version:fit.version,runtime:fit.runtime,fit:fit.fitInfo};
  d.de.overlap=rows.filter(x=>x.call&&d.clusterGenes.has(x.gene)).length;
  outputs.tsv('risk-or-subtype-expression',[['gene','log2FC','P','BH_adjusted_P','direction','in_clustering_panel'],...rows.map(x=>[x.gene,x.fc,x.p,x.q,x.call,d.clusterGenes.has(x.gene)])]);
  const r={...contrast,rows,up,down,method:d.assay,version:fit.version,alpha:.05,effect:1,
    pca:cells(fit.pca).slice(1).map(row=>row.map(Number)),pct:fit.pct.split('\n').map(Number),heat:cells(fit.heat).slice(1)};
  const subtitle=contrast.test+' vs '+contrast.ref+'   ·   '+enginePlotLabel({method:d.assay},false);
  drawPca(r,subtitle);
  drawVolcano(r,subtitle);
  if(r.heat.length)drawHeat(r);
  d.de.heat=!!r.heat.length;
  outputs.tsv('PCA',[['sample','PC1','PC2','group'],...r.pca.map((row,j)=>[d.samples[contrast.order[j]],...row.slice(0,2),j<r.nA?r.ref:r.test])]);
  return {value:r,summary:up+' higher, '+down+' lower · '+rows.length+' genes',version:fit.runtime+' · '+fit.version};
}

async function senFunctional(d,r,outputs,step){
  if(r.rows.length>=MIN_ORA_BACKGROUND&&r.up+r.down){
    for(const key of ['bp','kegg']){
      const library=key==='bp'?'GO BP':'KEGG';
      await step(library,r.rows.length+' genes','BH < 0.05',libraries[key][0],'Descriptive functional context',async()=>{
        const gmt=await response(libraries[key][1]).then(x=>x.text());
        const {terms}=await bulkOra(r.rows,gmt,'all');
        const direction=new Map(r.rows.map(x=>[x.gene.toUpperCase(),x.call]));
        for(const term of terms){
          const calls=term.overlap.map(g=>direction.get(g.toUpperCase()));
          term.up=calls.filter(x=>x==='up').length;
          term.down=calls.filter(x=>x==='down').length;
        }
        outputs.tsv('ORA-'+key,[['term','measured','overlap','P','BH_adjusted_P','genes','higher','lower'],...terms.map(t=>[t.name,t.size,t.overlap.length,t.p,t.q,t.overlap.join(';'),t.up,t.down])]);
        d.terms.push(...terms.map(t=>({name:t.name,count:t.overlap.length,q:t.q,library,up:t.up,down:t.down})));
        return {summary:terms.filter(t=>t.q<.05).length+'/'+terms.length+' terms'};
      });
    }
  }else{
    d.oraSkipped=r.rows.length<MIN_ORA_BACKGROUND?'background':'empty';
  }
  await step('Hallmark GSEA',r.rows.length+' genes','999 random sets per size · BH < 0.05','Hallmark 2020','Functional context',async()=>{
    const report=await runPreranked(r,r.rows,{library:'hallmark',strict:true});
    outputs.tsv('Hallmark-GSEA',report.rows);
    outputs.tsv('GSEA-rank',report.extra);
    d.gsea=report.rows.slice(1).map(([name,,,nes,,q])=>({name,nes,q}));
    return {summary:d.gsea.filter(x=>x.q<.05).length+'/'+d.gsea.length+' pathways'};
  });
  await step('Hallmark GSVA',r.rows.length+' genes','10–500 genes · Wilcoxon · BH < 0.05','Empirical CDF','Functional context',async()=>{
    const defs=advancedGmt(await response(libraries.hallmark[1]).then(x=>x.text()));
    const genes=r.rows.map(x=>x.gene).sort();
    const positions=new Map(genes.map((x,j)=>[x,j]));
    const sets=defs.map(([name,members])=>[name,[...members].filter(x=>positions.has(x)).map(x=>positions.get(x))])
      .filter(([,v])=>v.length>=10&&v.length<=500&&v.length<genes.length);
    const scores=await (await analysisEngine()).pathwayActivity(genes.map(x=>r.expressionByGene.get(x)),sets.map(x=>x[1]));
    const rows=sets.map(([name],j)=>({name,values:scores[j]})).filter(x=>x.values.every(Number.isFinite));
    if(!rows.length)return {status:'empty',summary:'No eligible gene sets'};
    d.gsva=await senScores(rows,r,'Hallmark-GSVA',outputs);
    d.gsvaPlot=senHeat('Hallmark pathway activity',rows.slice(0,12),r);
    return {summary:rows.filter(x=>x.q<.05).length+'/'+rows.length+' pathways'};
  });
}

function senHeat(title,rows,r){
  const {canvas}=planCanvas(title,'');
  drawScoreHeatmap(canvas,title,'Group comparison   ·   within-row standardization',rows,r.nA,r.ref,r.test);
  return canvas;
}

async function senScores(rows,r,key,outputs){
  await testScoreGroups(rows,r.nA);
  rows.forEach(x=>x.effect=avg(x.values.slice(r.nA))-avg(x.values.slice(0,r.nA)));
  rows.sort((a,b)=>a.q-b.q||a.p-b.p);
  outputs.tsv(key,[['feature','mean_difference','P','BH_adjusted_P',...r.indices.map(i=>state.samples[i].id)],
    ...rows.map(x=>[x.name,x.effect,x.p,x.q,...x.values])]);
  return rows;
}

async function senImmunity(d,contrast,probes,r,outputs,step){
  await step('LM22',d.n+' samples','Wilcoxon · BH < 0.05','e1071','Relative composition',async()=>{
    const fit=await runImmuneSvr({...contrast,rows:probes},d.scale);
    d.immune=fit.figureData.rows.map(x=>({...x,name:x.name.replaceAll('.',' '),method:'LM22',effect:x.delta}));
    d.lmGenes=parseInt(fit.flow,10);
    d.lmEstimator=fit.estimator;
    outputs.tsv('LM22-groups',senScoreTable(d,fit.rows));
    outputs.tsv('LM22-fractions',fit.extra);
    return {summary:d.immune.filter(x=>x.q<.05).length+'/22 cell types · '+fit.flow};
  });
  const targets=['PDCD1','CD274','CTLA4','HAVCR2','IDO1','LAG3','TIGIT','PDCD1LG2'];
  await step('Immune checkpoints',targets.join(', '),'Wilcoxon · BH < 0.05','Expression','Transcriptional correlates',async()=>{
    const rows=targets.filter(name=>r.expressionByGene.has(name)).map(name=>({name,values:r.expressionByGene.get(name),method:'RNA'}));
    if(!rows.length)return {status:'empty',summary:'No measured checkpoints'};
    d.markers=await senScores(rows,r,'checkpoint-expression',outputs);
    return {summary:rows.filter(x=>x.q<.05).length+'/'+rows.length+' markers'};
  });
  if(!r.rows.length)return;
  // Share the established scoring implementations, but assemble these panels
  // with the senescence legends and regenerate exports as a single report.
  const sink={
    notes:[],cuts:{immQ:.05},
    tsv(key,rows){
      if(key==='ESTIMATE-groups'){
        const [,low,high,,q]=rows.find(x=>x[0]==='ESTIMATE');
        d.combined={low,high,q};
      }
      if(key==='xCell-groups'){
        const composites=new Set(['ImmuneScore','StromaScore','MicroenvironmentScore']);
        const scores=rows.slice(1);
        d.xcell={tested:scores.length,passed:scores.filter(x=>x[3]<.05).length,composite:scores.filter(x=>composites.has(x[0])).length};
      }
      outputs.tsv(key,senScoreTable(d,rows));
    },
    figure:async(canvas,name)=>{d.plots[name]=canvas;}
  };
  const profile={tumor:false,type:d.technology};
  await step('ESTIMATE',d.total+' genes','≥5,000 common genes · ≥70 per set','ESTIMATE','Microenvironment',()=>cohortEstimate(r,profile,sink));
  await step('MCP-counter',d.total+' genes','≥5 markers · ≥20% coverage','Marker means','Microenvironment',async()=>{
    const result=await toxMcp(r,r.rows,sink);
    const rows=result.value;
    rows.sort((a,b)=>a.q-b.q||a.p-b.p);
    outputs.tsv('MCP-groups',[['signature','mean_difference','P','BH_adjusted_P'],...rows.map(x=>[x.name,avg(x.values.slice(r.nA))-avg(x.values.slice(0,r.nA)),x.p,x.q])]);
    d.mcpStats={tested:rows.length,passed:rows.filter(x=>x.q<.05).length};
    d.mcp=senHeat('MCP-counter marker scores',rows,r);
    return result;
  });
  await step('xCell',d.total+' genes','Wilcoxon · BH < 0.05','xCell 2017 · '+profile.type,'Microenvironment',()=>cohortXcell(r,profile,sink));
}

function senScoreTable(d,rows){
  if(d.retainedWithId===d.n || !rows[0].includes('participants'))return rows;
  const header=rows[0].map(x=>x.replace(/participants$/,'sample_units'));
  return [header,...rows.slice(1)];
}

// Retained sample indices may be a subset or in a different order than GEO.
function senPlatformAudit(d,outputs){
  if(!d.k||!state.geoImport?.platforms?.length)return;
  const field=state.metadata?.find(x=>x.label==='platform');
  if(!field)return;
  const platforms=d.indices.map(i=>String(field.values[i]||'').trim().toUpperCase());
  const known=new Set(platforms.filter(x=>/^GPL\d+$/.test(x)));
  if(known.size<2)return;
  const groups=new Map();
  platforms.forEach((value,i)=>{
    const name=known.has(value)?value:'Unknown';
    if(!groups.has(name))groups.set(name,Array(d.k).fill(0));
    groups.get(name)[d.cluster[i]-1]++;
  });
  const rows=Array.from(groups,([label,counts])=>({label,counts}));
  const nested=!groups.has('Unknown')&&d.cluster.every(k=>rows.filter(row=>row.counts[k-1]>0).length===1);
  d.platformAudit={rows,nested};
  outputs.tsv('platform-by-cluster',[
    ['platform',...Array.from({length:d.k},(_,i)=>'C'+(i+1)),'total'],
    ...rows.map(x=>[x.label,...x.counts,x.counts.reduce((a,b)=>a+b,0)])
  ]);
  outputs.tsv('sample-platform',[
    ['sample','platform','subtype'],
    ...d.samples.map((id,i)=>[id,known.has(platforms[i])?platforms[i]:'Unknown',d.cluster[i]])
  ]);
}

// Inspect the partition after clustering. Source labels never enter K selection.
function senSpecimens(d,outputs){
  const labels=d.indices.map(i=>String(state.samples[i].group||'').trim());
  const missing=x=>/^(?:|na|n\/a|unknown|unassigned|未分组|未知|-)$/i.test(x);
  const known=new Set(labels.filter(x=>!missing(x)));
  const recorded=labels.map(x=>missing(x)?'Unassigned':x);
  if(!d.k || known.size<2 || new Set(recorded).size>6)return;
  d.specimenLabels=recorded;
  const groups=[...new Set(d.specimenLabels)].map(label=>{
    const counts=Array(d.k).fill(0);
    d.specimenLabels.forEach((value,i)=>{
      if(label===value)counts[d.cluster[i]-1]++;
    });
    const total=counts.reduce((sum,n)=>sum+n,0);
    return {label,counts,total,arms:[counts[0],total-counts[0]]};
  });
  d.specimenGroups=groups;
  outputs.tsv('source-by-cluster',[
    ['input_label',...Array.from({length:d.k},(_,i)=>'C'+(i+1)),'total'],
    ...groups.map(x=>[x.label,...x.counts,x.total])
  ]);
  if(d.model)return;
  // Choose by sample support only, in input order for ties. Never select by effect or P.
  d.stratum=groups.filter(x=>known.has(x.label)&&Math.min(...x.arms)>=5)
    .sort((a,b)=>b.total-a.total)[0];
}

async function senWithinLabel(d,genes,contrast,outputs){
  const {label,arms}=d.stratum;
  const positions=[];
  contrast.order.forEach((i,j)=>{
    if(d.specimenLabels[i]===label)positions.push(j);
  });
  const order=positions.map(j=>contrast.order[j]);
  const result={label,arms,scores:[]};
  if(d.de){
    const {rows}=await senExpressionFit(d,genes,order,false);
    const original=new Map(d.de.rows.map(x=>[x.gene,x.call]));
    const consistent=row=>!!row.call&&row.call===original.get(row.gene);
    result.de={
      tested:rows.length, hits:rows.filter(x=>x.call).length,
      comparable:rows.filter(x=>original.get(x.gene)).length,consistent:rows.filter(consistent).length
    };
    outputs.tsv('within-label-expression',[
      ['input_label','gene','log2FC','P','BH_adjusted_P','direction','full_direction','retained_same_direction'],
      ...rows.map(x=>[label,x.gene,x.fc,x.p,x.q,x.call,original.get(x.gene)??'NA',consistent(x)])
    ]);
  }
  // Values in every score matrix are already ordered reference first.
  for(const [family,full] of [['LM22',d.immune],['GSVA',d.gsva],['Checkpoint',d.markers]]){
    if(!full?.length)continue;
    const rows=full.map(x=>({name:x.name,values:positions.map(j=>x.values[j])}));
    await testScoreGroups(rows,arms[0]);
    rows.forEach(x=>{
      x.reference=avg(x.values.slice(0,arms[0]));
      x.comparison=avg(x.values.slice(arms[0]));
      x.delta=x.comparison-x.reference;
    });
    result.scores.push({family,rows});
  }
  if(result.scores.length)outputs.tsv('within-label-scores',[
    ['input_label','family','feature','mean_reference','mean_comparison','difference','P','BH_adjusted_P'],
    ...result.scores.flatMap(({family,rows})=>rows.map(x=>[label,family,x.name,x.reference,x.comparison,x.delta,x.p,x.q]))
  ]);
  if(!result.scores.length&&!result.de)return {status:'empty',summary:'No contrasts available'};
  d.sensitivity=result;
  return {summary:[label+' ('+arms.join(' / ')+')',result.de&&result.de.consistent+'/'+result.de.comparable+' same-direction DE',
    ...result.scores.map(x=>x.family+' '+x.rows.filter(r=>r.q<.05).length+'/'+x.rows.length)].filter(Boolean).join(' · ')};
}

async function senResponse(d,outputs){
  const rows=[0,1].map(group=>{
    const values=d.ici.filter((x,i)=>d.groups[i]===group&&x!==null);
    return {n:values.length,hits:values.reduce((a,b)=>a+b,0)};
  });
  if(rows.some(x=>x.n<2))return;
  const [a,b]=rows;
  const table=rows.map(({hits,n})=>[hits,n-hits]);
  const p=await (await analysisEngine()).fisherExact(table);
  d.response={a,b,p};
  outputs.tsv('ICI-response',[['group','known_response','responders','fraction','Fisher_two_sided_P'],
    ...rows.map((x,i)=>[d.labels[i],x.n,x.hits,x.hits/x.n,d.response.p])]);
}

async function runSenescence({outputs,audit,mark,step,previews,savePlot,tables,profile}){
  if(!state.matrix||state.organism&&!/Homo sapiens/i.test(state.organism)||['mouse','other'].includes(profile?.species))
    throw Error(lng('本方案需要人类 bulk 表达矩阵。','This protocol requires human bulk expression.'));
  const file=$('senUpload').files[0];
  const cohort={tcga:!!state.tcga,custom:!state.tcga&&!state.geoImport&&!/^GSE\d+$/i.test(state.source)};
  let metadata=state.metadata;
  if(cohort.tcga&&!file){
    outputs.progress(lng('正在匹配 TCGA 原发肿瘤与总生存随访…','Matching primary tumors to TCGA follow-up…'));
    try {
      const follow=await tcgaFollowUp(state.samples);
      metadata=follow.metadata||[];
      cohort.source=follow.source;
      cohort.reason=follow.reason;
    }catch(error){
      cohort.reason='TCGA follow-up unavailable. '+error.message;
    }
  }
  const os=await senClinical(state.samples,metadata,file,cohort.tcga&&!file?'auto':$('senUnit').value,cohort);
  const d={...os,endpoint:os.source,source:state.source,input:state.samples.length,samples:os.indices.map(i=>state.samples[i].id),
    tcga:cohort.tcga,custom:cohort.custom,groupCap:state.gdcCap||undefined,provider:cohort.tcga?state.tcgaProvider:null,inputScale:profile?.scale,
    study:state.bundledStudy,features:state.matrix.rows.length,geoTitle:state.geoTitle,
    n:os.indices.length,k:0,cluster:[],pac:[],modules:[],shared:[],terms:[],immune:[],markers:[],plots:{},model:null,
    specimenLabels:[],specimenGroups:[]};
  if(!d.n)throw Error(lng('未匹配到可用标本。请核对样本编号和组织类型。','No eligible specimens. Check the sample identifiers and tissue type.'));
  const {genes,related,probes}=await senExpression(d,outputs);
  d.technology=d.tcga||d.assay==='voom'||profile?.type==='rna'||state.geoTechnology==='rna'?'rna':'array';
  outputs.tsv('participant-selection',[['sample','participant','input_label','included','reason'],...os.selection]);
  d.clusterGenes=new Set(related.map(g=>g.name));
  resetResults();
  mark('CellAge','completed',d.input+' samples',engineMethod(d.assay),d.panel.version,d.n+' samples · '+d.matched+'/'+d.panel.genes.length+' genes','Variable unambiguous human symbols');
  if(d.tcga)mark('TCGA specimen type','completed',d.input+' profiles','Primary tumor · barcode 01',d.provider,
    (d.input-d.tissueExcluded)+' primary tumors · '+d.tissueExcluded+' other specimens excluded','Patient-level prognosis');
  mark('Specimen identity','completed',(d.input-d.tissueExcluded)+' profiles','Explicit participant ID only','Metadata',
    d.identified+' with ID · '+d.duplicates+' repeated records removed · '+(d.n-d.retainedWithId)+' analyzed without ID','Unit of analysis');
  mark('Overall survival',d.time.length?'completed':'dependency',d.endpoint,'n ≥ 20 · deaths ≥ 8','OS',d.reason||d.n+' records · '+d.event.filter(Boolean).length+' deaths','First usable record per known participant');
  if(d.n>=15&&d.matched>=5){
    await step('ConsensusClusterPlus',d.matched+' genes','80% × 100 · k-means · K ≤ 9',bulkLanguage(),'Expression subtypes',()=>senCluster(d,related,outputs));
  }else mark('ConsensusClusterPlus','dependency',d.n+' specimens · '+d.matched+' genes','n ≥ 15 · ≥5 CellAge genes',bulkLanguage(),'Insufficient sample or gene support','Expression subtypes');
  if(!d.k&&(!d.time.length||d.matched<5)){
    mark('Nested survival CV','dependency',d.usableEndpoints+' records · '+d.observedDeaths+' deaths · '+d.matched+' genes',
      'n ≥ 20 · ≥8 deaths · ≥5 CellAge genes','OS','Descriptive gene coverage only','Model prerequisites');
    senDescribeCoverage(d,related,outputs);
    return senFinish(d,outputs,audit,previews,savePlot,tables);
  }
  if(d.k&&d.n>=20&&genes.length>=100){
    await step('WGCNA',Math.min(1200,d.total)+' genes','R² ≥ 0.85 · |r| rank','Signed TOM','Secondary module analysis',()=>senNetwork(d,genes,related,outputs));
  }else mark('WGCNA','dependency',d.n+' samples','n ≥ 20 · ≥100 genes','Signed TOM','Requires eligible subtypes and sample size','Co-expression');
  if(d.time.length){
    await step('Nested survival CV',d.n+' samples','117 combinations · fold-specific screening · Harrell C','Nested CV','Internal validation',()=>senFit(d,related,outputs));
    if(!d.model)throw Error(lng('预后建模失败。请在运行审计查看错误。','Survival modeling failed. See the run audit.'));
  }
  const m=d.model;
  d.riskLabel=m?'Risk':'Subtype';
  d.groups=m?m.high.map(Number):d.cluster.map(k=>Number(k!==1));
  d.labels=m?['Low risk','High risk']:['C1',d.k===2?'C2':'C2+'];
  const r=senContrast(d,d.groups,...d.labels);
  d.counts=[r.nA,r.nB];
  senSpecimens(d,outputs);
  senPlatformAudit(d,outputs);
  if(d.platformAudit)mark('Platform by cluster','completed',d.n+' samples','Descriptive cross-tabulation','GEO',
    d.platformAudit.rows.map(x=>x.label+' '+x.counts.join('/')).join(' · '),
    d.platformAudit.nested?'Every cluster is confined to a single platform':'Multiple platforms in the analyzed cohort');
  if(d.specimenGroups.length)mark('Source by cluster','completed',d.n+' samples','Descriptive cross-tabulation','Input labels',
    d.specimenGroups.map(x=>x.label+' '+x.counts.join('/')).join(' · '),'Composition of C1 through C'+d.k);
  if(m)outputs.tsv('cohort-characteristics',senCohortTable(d,false));
  outputs.tsv('samples-and-OOF',[['sample','subtype','contrast_group','input_label',...Object.keys(d.clinical),'ICI_response',
    ...(m?['months','event','outer_fold','raw_OOF_LP','training_cutoff','OOF_z',...m.horizons.map(h=>'risk_'+h.time+'mo')]:[])],
    ...d.samples.map((id,i)=>[id,d.cluster[i]??'NA',d.labels[d.groups[i]],state.samples[d.indices[i]].group||'NA',...Object.values(d.clinical).map(v=>v[i]),d.ici[i]??'NA',
      ...(m?[d.time[i],d.event[i],m.fold[i],m.rawScores[i],m.folds[m.fold[i]-1].cutoff,m.scores[i],...m.horizons.map(h=>h.predictions[i])]:[])])]);
  if(Math.min(...d.counts)>=2){
    const fit=await step('Differential expression',d.counts.join(' / '),'BH < 0.05 · |log₂FC| ≥ 1',d.assay,'Secondary comparison',()=>senDifferential(d,genes,r,outputs));
    const expressionByGene=new Map(genes.map(row=>[row.name,r.order.map(i=>row.values[i])]));
    if(fit)await senFunctional(d,{...fit,expressionByGene},outputs,step);
    await senImmunity(d,r,probes,{...r,rows:fit?.rows||[],expressionByGene},outputs,step);
    if(d.stratum){
      await step('Within-label sensitivity',d.stratum.label,'Largest input group with ≥5 per arm · fixed cluster labels',d.assay,
        'Same-cohort sensitivity',()=>senWithinLabel(d,genes,r,outputs));
    }else if(!m&&d.specimenGroups.length){
      mark('Within-label sensitivity','dependency','Input groups','≥5 per arm','Fixed clusters','No eligible stratum','Same-cohort sensitivity');
    }
    await senResponse(d,outputs);
  }else mark('Group comparison','dependency',d.counts.join(' / '),'n ≥ 2 per group','OOF','Insufficient risk group support','Descriptive analysis');
  mark('ICI response',d.response?'completed':'dependency',d.ici.filter(x=>x!==null).length+' known','≥2 per group','Fisher',
    d.response?'P = '+reportP(d.response.p):'Observed ICI outcomes required','Association');
  const {analysisVersions}=await analysisEngine();
  d.versions=await analysisVersions(d.assay,[d.k?'ConsensusClusterPlus':'',d.networkReady?'WGCNA module ∩ DEG':'',d.immune.length?'Immune composition':'']);
  d.expressionByGene=new Map(related.map(g=>[g.name,g.values]));
  return senFinish(d,outputs,audit,previews,savePlot,tables);
}

async function senFinish(d,outputs,audit,previews,savePlot,tables){
  d.unavailable=audit.filter(row=>row[1]==='unavailable').map(row=>row[0]);
  senSummary(d);
  const groups=senFigureGroups(d);
  for(const [i,g] of groups.entries()){
    for(const [j,p] of g.panels.entries()){
      const label=String(i+1)+(g.panels.length>1?figurePanelLetter(j):'');
      figureNames[p.name]=['图 '+label+'　'+p.titleZh,'Figure '+label+'  '+p.titleEn];
      outputs.progress(lng('正在生成图件 · ','Rendering · ')+lng(p.titleZh,p.titleEn));
      await outputs.figure(p.canvas,p.name,p.en,false);
      p.canvas=previews.at(-1).canvas;
      previews.at(-1).caption=lng(p.zh,p.en);
    }
  }
  const session=installPlanGallery(previews,async(changes,revision)=>{
    for(const {canvas,name} of changes)await savePlot(canvas,name);
    outputs.progress(lng('正在组合图件并核对双语手稿…','Assembling figures and checking both drafts…'));
    await senExport(d,groups,outputs,audit,tables,session,revision);
  },'senescence',outputs.cuts);
  await session.save();
}
