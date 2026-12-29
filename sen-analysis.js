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
  const related=[...new Set(keys)].filter(x=>lookup.has(x)).map(x=>lookup.get(x));
  d.matched=related.length;
  d.total=genes.length;
  d.panel=panel;
  d.assay=counts?'voom':'limma';
  d.converted=!!state.geoImport?.converted;
  d.scale=counts?'linear':state.tcga||state.geoImport?.converted?'log1':'log';
  outputs.tsv('CellAge-coverage',[['CellAge_symbol','mapped_symbol','complete_features','variable'],...keys.map((x,j)=>[panel.genes[j],x,records.get(x)?.features||0,lookup.has(x)])]);
  if(related.length<5)throw Error(lng('仅匹配 '+related.length+' 个可变衰老基因。请检查人类基因符号或平台注释。','Fewer than five variable CellAge genes. Check human gene symbols or platform annotation.'));
  return {genes,related,probes};
}

function senMatrix(d,genes){
  return asTsv([['gene',...d.samples],...genes.map(g=>[g.name,...g.values])]);
}

async function senCluster(d,genes,outputs){
  const {planConsensus}=await analysisEngine();
  const result=await planConsensus(senMatrix(d,genes),100,9,'km');
  const [clusters,metrics,ranges,similarity,order]=result;
  const assigned=new Map(cells(clusters).slice(1).map(([id,k])=>[id,+k]));
  d.cluster=d.samples.map(id=>assigned.get(id));
  if(!d.cluster.every(Number.isInteger))throw Error('Consensus assignments did not match samples.');
  d.k=Math.max(...d.cluster);
  d.pac=cells(metrics).slice(1).map(([k,s,pac])=>({k:+k,pac:+pac,silhouette:+s}));
  d.consensus=cells(similarity).map(row=>row.map(Number));
  d.order=order.split('\n').map(x=>+x-1);
  outputs.tsv('consensus-diagnostics',cells(metrics));
  outputs.tsv('subtype-gene-range',cells(ranges));
  outputs.tsv('consensus-matrix',[['sample',...d.samples],...d.consensus.map((row,i)=>[d.samples[i],...row])]);
  return {summary:d.k+' clusters · '+d.pac.map(x=>'K'+x.k+' PAC '+x.pac.toFixed(2)).join(', ')};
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
  const worker=new Worker('sen-worker.js'+releaseQuery);
  try{
    d.model=await new Promise((resolve,reject)=>{
      worker.onerror=e=>reject(Error(e.message));
      worker.onmessage=({data})=>{
        if(data.progress){
          const {step,total}=data.progress;
          const phase=step===total?lng('全队列重拟合','Full-cohort refit'):
            lng('外层交叉验证','Outer fold')+' '+step+' / '+(total-1);
          outputs.progress(lng('正在比较 117 种生存模型组合','Comparing 117 survival specifications')+' · '+phase);
          return;
        }
        if(data.error)reject(Error(data.error));
        else resolve(data.model);
      };
      worker.postMessage({matrix:d.indices.map((_,i)=>related.map(row=>row.values[i])),names:related.map(r=>r.name),time:d.time,event:d.event,clinical:d.clinical});
    });
  }finally{worker.terminate();}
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

async function senDifferential(d,genes,contrast,outputs){
  const {runR}=await analysisEngine();
  const tsv=asTsv([['feature',...contrast.order.map(i=>d.samples[i])],...genes.map(g=>[g.name,...contrast.order.map(i=>g.raw[i])])]);
  const keys=asTsv([['feature','key'],...genes.map(g=>[g.name,'gene:'+g.name])]);
  const fit=await runR(tsv,contrast.order.map(i=>d.groups[i]),d.assay,.05,1,keys,true,null,false);
  const rows=cells(fit.results).slice(1).map(([gene,f,p,q])=>{
    const fc=+f,call=+q<.05&&Math.abs(fc)>=1?(fc>0?'up':'down'):'';
    return {gene,id:gene,symbols:[gene],fc,p:+p,q:+q,call};
  }).filter(x=>[x.p,x.q,x.fc].every(Number.isFinite)).sort((a,b)=>a.p-b.p);
  const up=rows.filter(x=>x.call==='up').length,down=rows.filter(x=>x.call==='down').length;
  d.de={rows,up,down,version:fit.version,runtime:fit.runtime,fit:fit.fitInfo};
  outputs.tsv('risk-or-subtype-expression',[['gene','log2FC','P','BH_adjusted_P','direction'],...rows.map(x=>[x.gene,x.fc,x.p,x.q,x.call])]);
  const r={...contrast,rows,up,down,method:d.assay,version:fit.version,alpha:.05,effect:1,
    pca:cells(fit.pca).slice(1).map(row=>row.map(Number)),pct:fit.pct.split('\n').map(Number),heat:cells(fit.heat).slice(1)};
  const subtitle=contrast.test+' vs '+contrast.ref+'   ·   '+(d.assay==='voom'?'limma–voom':'limma');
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
        const {terms}=overrepresentation(r.rows,gmt,'all');
        outputs.tsv('ORA-'+key,[['term','measured','overlap','P','BH_adjusted_P','genes'],...terms.map(t=>[t.name,t.size,t.overlap.length,t.p,t.q,t.overlap.join(';')])]);
        d.terms.push(...terms.map(t=>({name:t.name,count:t.overlap.length,q:t.q,library})));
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
    const scores=empiricalGsva(genes.map(x=>r.expressionByGene.get(x)),sets.map(x=>x[1]));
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
    outputs.tsv('LM22-groups',fit.rows);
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
      if(key==='xCell-groups')d.xcell={tested:rows.length-1,passed:rows.slice(1).filter(x=>x[3]<.05).length};
      outputs.tsv(key,rows);
    },
    figure:async(canvas,name)=>{d.plots[name]=canvas;}
  };
  const profile={tumor:false,type:state.geoTechnology==='rna'||state.tcga||d.assay==='voom'?'rna':'array'};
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

function senResponse(d,outputs){
  const rows=[0,1].map(group=>{
    const values=d.ici.filter((x,i)=>d.groups[i]===group&&x!==null);
    return {n:values.length,hits:values.reduce((a,b)=>a+b,0)};
  });
  if(rows.some(x=>x.n<2))return;
  const [a,b]=rows;
  const k=a.hits+b.hits,n=a.n+b.n;
  // Two-sided Fisher test conditional on the observed margins.
  const logFact=[0];
  for(let i=1;i<=n;i++)logFact.push(logFact.at(-1)+Math.log(i));
  const choose=(x,y)=>logFact[x]-logFact[y]-logFact[x-y];
  const logProb=x=>choose(a.n,x)+choose(b.n,k-x)-choose(n,k);
  let p=0;
  for(let x=Math.max(0,k-b.n);x<=Math.min(a.n,k);x++){
    if(logProb(x)<=logProb(a.hits)+1e-10)p+=Math.exp(logProb(x));
  }
  d.response={a,b,p:Math.min(1,p)};
  outputs.tsv('ICI-response',[['group','known_response','responders','fraction','Fisher_two_sided_P'],
    ...rows.map((x,i)=>[d.labels[i],x.n,x.hits,x.hits/x.n,d.response.p])]);
}

async function runSenescence({outputs,audit,mark,step,previews,savePlot,tables}){
  if(!state.matrix||state.organism&&!/Homo sapiens/i.test(state.organism))
    throw Error(lng('本方案需要人类 bulk 表达矩阵。','This protocol requires human bulk expression.'));
  const os=await senClinical(state.samples,state.metadata,$('senUpload').files[0],$('senUnit').value);
  const d={...os,endpoint:os.source,source:state.source,input:state.samples.length,samples:os.indices.map(i=>state.samples[i].id),
    n:os.indices.length,k:0,cluster:[],pac:[],modules:[],shared:[],terms:[],immune:[],markers:[],plots:{},model:null};
  if(d.n<15)throw Error(lng('去重后仅 '+d.n+' 个样本。共识分型至少需要 15 个独立样本。','At least 15 independent specimens are required for subtyping.'));
  const {genes,related,probes}=await senExpression(d,outputs);
  resetResults();
  mark('CellAge','completed',d.input+' samples',d.assay,d.panel.version,d.n+' samples · '+d.matched+'/'+d.panel.genes.length+' genes','Variable unambiguous human symbols');
  mark('Overall survival',d.time.length?'completed':'dependency',d.endpoint,'n ≥ 20 · deaths ≥ 8','OS',d.reason||d.n+' patients · '+d.event.filter(Boolean).length+' deaths','One sample per participant');
  await step('ConsensusClusterPlus',d.matched+' genes','80% × 100 · k-means · K ≤ 9','WebR','Expression subtypes',()=>senCluster(d,related,outputs));
  if(!d.k&&!d.time.length)throw Error(lng('未获得可用随访或稳定分型。请展开审计记录查看原因。','Neither usable follow-up nor eligible clusters. See the run audit.'));
  if(d.k&&d.n>=20&&genes.length>=100){
    await step('WGCNA',Math.min(1200,d.total)+' genes','R² ≥ 0.85 · |r| rank','Signed TOM','Secondary module analysis',()=>senNetwork(d,genes,related,outputs));
  }else mark('WGCNA','dependency',d.n+' samples','n ≥ 20 · ≥100 genes','Signed TOM','Requires eligible subtypes and sample size','Co-expression');
  if(d.time.length){
    await step('Nested survival CV',d.n+' patients','117 combinations · fold-specific screening · Harrell C','Nested CV','Internal validation',()=>senFit(d,related,outputs));
    if(!d.model)throw Error(lng('预后建模失败。请在运行审计查看错误。','Survival modeling failed. See the run audit.'));
  }
  const m=d.model;
  d.riskLabel=m?'Risk':'Subtype';
  d.groups=m?m.high.map(Number):d.cluster.map(k=>Number(k!==1));
  d.labels=m?['Low risk','High risk']:['C1',d.k===2?'C2':'C2+'];
  const r=senContrast(d,d.groups,...d.labels);
  d.counts=[r.nA,r.nB];
  if(m)outputs.tsv('cohort-characteristics',senCohortTable(d,false));
  outputs.tsv('samples-and-OOF',[['sample','subtype','contrast_group',...Object.keys(d.clinical),'ICI_response',
    ...(m?['months','event','outer_fold','raw_OOF_LP','training_cutoff','OOF_z',...m.horizons.map(h=>'risk_'+h.time+'mo')]:[])],
    ...d.samples.map((id,i)=>[id,d.cluster[i]??'NA',d.labels[d.groups[i]],...Object.values(d.clinical).map(v=>v[i]),d.ici[i]??'NA',
      ...(m?[d.time[i],d.event[i],m.fold[i],m.rawScores[i],m.folds[m.fold[i]-1].cutoff,m.scores[i],...m.horizons.map(h=>h.predictions[i])]:[])])]);
  if(Math.min(...d.counts)>=2){
    const fit=await step('Differential expression',d.counts.join(' / '),'BH < 0.05 · |log₂FC| ≥ 1',d.assay,'Secondary comparison',()=>senDifferential(d,genes,r,outputs));
    const expressionByGene=new Map(genes.map(row=>[row.name,r.order.map(i=>row.values[i])]));
    if(fit)await senFunctional(d,{...fit,expressionByGene},outputs,step);
    await senImmunity(d,r,probes,{...r,rows:fit?.rows||[],expressionByGene},outputs,step);
    senResponse(d,outputs);
  }else mark('Group comparison','dependency',d.counts.join(' / '),'n ≥ 2 per group','OOF','Insufficient risk group support','Descriptive analysis');
  mark('ICI response',d.response?'completed':'dependency',d.ici.filter(x=>x!==null).length+' known','≥2 per group','Fisher',
    d.response?'P = '+reportP(d.response.p):'Observed ICI outcomes required','Association');
  const {analysisVersions}=await analysisEngine();
  d.versions=await analysisVersions(d.assay,[d.k?'ConsensusClusterPlus':'',d.networkReady?'WGCNA module ∩ DEG':'',d.immune.length?'Immune composition':'']);
  d.unavailable=audit.filter(row=>row[1]==='unavailable').map(row=>row[0]);
  d.expressionByGene=new Map(related.map(g=>[g.name,g.values]));
  senSummary(d);
  const groups=senFigureGroups(d);
  for(const g of groups){
    for(const p of g.panels){
      figureNames[p.name]=[p.titleZh,p.titleEn];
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
