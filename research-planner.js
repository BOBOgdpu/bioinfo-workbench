'use strict';

const cohortCommonSteps=[
  ['差异表达与质控','Differential expression and QC','padj < {alpha}, |log₂FC| ≥ {effect}'],
  ['GO BP 与 KEGG 功能富集','GO BP and KEGG enrichment','DEG · BH < {oraQ}'],
  ['全基因 GSEA','Preranked GSEA','Hallmark + KEGG · BH < {gseaQ}'],
  ['免疫细胞相对组成','Immune composition','LM22 · CIBERSORT-style ν-SVR · BH < {immQ}'],
  ['ESTIMATE 微环境评分','ESTIMATE microenvironment','Stromal / Immune / combined · BH < {immQ}'],
  ['正相关模块与差异基因交集','Positive module ∩ DEGs','WGCNA · r > 0, P < {moduleP}, R² ≥ {fit}, |MM| > {mm}, |GS| > {gs}']
];
const deeperSteps=[['Reactome GSEA 与全样本 GSVA','Reactome GSEA and phenotype GSVA','Hallmark / KEGG / Reactome · BH < {gsvaQ}'],['多方法免疫评分','Orthogonal immune signatures','ssGSEA / MCP-counter / xCell · BH < {immQ}']];
const hubAuditStep=['Hub 共线性与截断敏感性','Hub collinearity and truncation','Spearman / VIF · all vs Top 10 vs retained'];
const activityStep=['全局 TF 活性差异推断','Global inferred TF activity differences (DoRothEA)','DoRothEA A/B · n ≥ {minTargets} · BH < {tfQ}'];
const researchProtocols={
  network:{stars:1,name:['基础版','Basic'],network:400,algorithms:2,top:10,max:5,
    steps:[...cohortCommonSteps,
      ['双算法筛选','Two-rank intersection','STRING {score} · Degree ∩ MCC · Top {top}'],
      ['Hub 表达与调控药物互作','Hub expression, regulation and drugs','TRRUST · Top {tf} · DGIdb']]},
  stability:{stars:2,name:['进阶版','Advanced'],network:700,algorithms:3,top:10,max:5,
    steps:[...cohortCommonSteps,...deeperSteps,
      ['三算法筛选','Three-rank intersection','STRING {score} · Degree ∩ MCC ∩ MNC · Top {top}'],
      ['内部表达稳健性','Internal effect stability','Expression Bootstrap × {boot}; full pipeline × {fullBoot}'],hubAuditStep,
      ['Hub–免疫关联','Hub–immune associations','Partial Spearman |ρ| > {rho} · BH < {immP}'],
      ['Hub 中位数分组与通路置换检验','Median-split pathways','Hallmark + KEGG GSVA · {permutations} permutations · BH < {gsvaQ}'],activityStep,['TF–Hub 定向注释','Directed TF–Hub annotations','TRRUST / DoRothEA / CollecTRI'],['药物互作','Drug interactions','DGIdb']]},
  validation:{stars:3,name:['高阶版','Higher'],network:700,algorithms:6,top:20,max:5,
    steps:[...cohortCommonSteps,...deeperSteps,
      ['网络交集与 Hub 表达','Topology and hub expression','STRING {score} · {ranks} · Top {top}'],
      hubAuditStep,
      ['Hub 分组 GSVA','Hub-stratified GSVA','Hallmark + KEGG · {permutations} permutations · BH < {gsvaQ}'],
      ['分层五折内部交叉验证（样本充足时）','Five-fold internal CV (when eligible)','Ridge logistic · ROC, PR, calibration, DCA, MCC, balanced accuracy · cutoff 0.5 · supplementary {decision}'],
      ['校正后的免疫关联','Adjusted immune associations','Partial Spearman |ρ| > {rho} · BH < {immP}'],activityStep,['TF–Hub 定向注释','Directed TF–Hub annotations','TRRUST / DoRothEA / CollecTRI'],['药物互作','Drug interactions','DGIdb']]},
  toxicology:toxProtocol,
  senescence:senProtocol
};

function cohortAlgorithms(plan,profile){
  if(plan.stars===3&&(profile.referenceN+profile.comparisonN<40||Math.min(profile.referenceN,profile.comparisonN)<10))return 3;
  return plan.algorithms;
}

function bulkGroupSupport(samples,ref,test){
  const distinct=Boolean(ref&&test&&ref!==test);
  const reference=distinct?samples.filter(s=>s.group===ref):[];
  const comparison=distinct?samples.filter(s=>s.group===test):[];
  const total=reference.length+comparison.length;
  const referenceParticipants=participantDesign(reference).blocks.size;
  const comparisonParticipants=participantDesign(comparison).blocks.size;
  const smaller=Math.min(referenceParticipants,comparisonParticipants);
  return {total,referenceParticipants,comparisonParticipants,canCompare:smaller>=2,canValidate:total>=26&&smaller>=5};
}

function cohortValidationLimit(r){
  const support=bulkGroupSupport(r.indices.map(i=>state.samples[i]),r.ref,r.test);
  if(!support.canValidate){
    return 'Classifier omitted. The contrast includes '+support.total+' samples and '+
      support.referenceParticipants+' / '+support.comparisonParticipants+' independent participants per group.';
  }
  // Use the actual primary partition. Large participant blocks can leave too few training samples.
  const folds=cohortFolds(r,2026);
  for(let fold=0;fold<5;fold++){
    const heldRef=folds.slice(0,r.nA).filter(n=>n===fold).length;
    const heldTest=folds.slice(r.nA).filter(n=>n===fold).length;
    const training=support.total-heldRef-heldTest;
    if(training<20||!heldRef||!heldTest||heldRef===r.nA||heldTest===r.nB){
      return 'Classifier omitted. Fold '+(fold+1)+' has '+training+' training samples and '+heldRef+' / '+heldTest+' held-out samples per group.';
    }
  }
  return '';
}

function plannerSpecies(value){
  const species=String(value||'').trim();
  if(!species)return 'unknown';
  if(/^Homo sapiens$/i.test(species))return 'human';
  if(/^Mus musculus$/i.test(species))return 'mouse';
  return 'other';
}

// The table sequence follows the execution order, even after re-exporting edited plots.
function indexResearchFiles(archive,destination,tableStages,previews,panelLabels){
  const mainTables=new Set(['selection-summary','gene-level-DEG','LM22-groups','ESTIMATE-groups','WGCNA-module-traits',
    'topology-intersection','final-hub','Hub-expression','bootstrap-stability','GSVA-permutation',
    'CV-metrics','immune-associations','TF-activity','TRRUST-hub-enrichment','DGIdb-hub-drug-interactions']);
  const logs=new Set(['participant-selection','group-labels','runtime','research-step-audit','data-provenance','figure-layout','docking-audit']);
  const stages={de:'Differential expression and QC',immune:'Immune composition',network:'Co-expression and network selection',
    functional:'Stability and pathways',model:'Internal validation',exploration:'Associations and annotation',optional:'Additional analyses'};
  const index=[['order','section','id','analysis','source_name','path']];
  const panelIds=new Map(previews.map(({canvas,name})=>[name,panelLabels.get(canvas)]));
  const folder=label=>label.startsWith('S')?'02_Supplementary':'01_Main';
  const pad=value=>String(value).padStart(2,'0');
  let main=0,supplement=0,order=0;
  const composites=[];
  archive.forEach((path,entry)=>{
    if(entry.dir)return;
    const table=path.match(/^([^/]+)\.tsv$/);
    const figure=path.match(/^manuscript-panels\/Figure-(S?\d+(?:-part\d+)?)\./);
    const plot=path.match(/^figures\/(.+)\.(png|svg|tiff|pdf)$/);
    let target='03_Audit/'+path;
    if(table&&!logs.has(table[1])){
      const name=table[1];
      const id=mainTables.has(name)?pad(++main):'S'+pad(++supplement);
      target=folder(id)+'/Tables/Table-'+id+'_'+path;
      index.push([++order,folder(id),'Table '+id,stages[tableStages.get(name)],name,target]);
    }else if(figure){
      target=folder(figure[1])+'/Figures/'+path.split('/').pop();
      if(path.endsWith('.png'))composites.push(['',folder(figure[1]),'Figure '+figure[1],'Composite','',target]);
    }else if(plot){
      const id=panelIds.get(plot[1]);
      if(!id)throw Error('No manuscript panel for '+plot[1]);
      target=folder(id)+'/Panels/Figure-'+id+'_'+plot[1]+'.'+plot[2];
    }else if(path.includes('/')){
      target='02_Supplementary/'+path;
    }
    destination.file(target,entry.async('uint8array'));
  });
  index.push(...composites);
  const panels=[...panelIds.entries()].sort((a,b)=>a[1].localeCompare(b[1],'en',{numeric:true}));
  for(const [name,id] of panels){
    index.push(['',folder(id),'Figure '+id,'Panel',name,folder(id)+'/Panels/Figure-'+id+'_'+name+'.png']);
  }
  destination.file('00_Index.tsv','\uFEFF'+asTsv(index));
}

async function runResearchProtocol(id,profile,files){
  const cuts=Object.freeze({...planCuts(id)});
  const protocol={...researchProtocols[id],network:Math.round(cuts.score*1000),top:cuts.top};
  protocol.algorithms=cohortAlgorithms(protocol,profile);
  const archive=new JSZip(),notes=[],audit=[],tableStages=new Map(),tables=new Map();
  const startedAt=new Date().toISOString();
  const sources=[];
  const resources=(name,origin,date)=>{
    const row=[name,origin,sourceDate(date),new Date().toISOString()];
    if(!sources.some(item=>item[0]===name&&item[1]===origin&&item[2]===row[2]))sources.push(row);
  };
  let section='de';
  const previews=[];
  async function savePlot(canvas,name){
    for(const format of ['png','pdf','tiff','svg']){
      const file=await figureFile(canvas,format);
      archive.file('figures/'+name+'.'+format,await file.arrayBuffer());
    }
  }
  const highlights=new Map();
  const outputs={archive,notes,cuts,resources,planStars:protocol.stars,progress:text=>message('researchRunStatus',text),
    tsv(name,rows){
      tableStages.set(name,section);
      if(rows[0]?.at(-1)==='DE_model'&&rows.some(row=>String(row.at(-1)).includes('Shared-design REML')))this.sharedFit=true;
      const text=resultTable(rows);
      tables.set(name,text);
      archive.file(name+'.tsv',text);
    },
    async figure(canvas,name,caption,include=true){
      // Isolate protocol figures from subsequent interactive module runs.
      let figure=canvas;
      if(!corePlots.includes(name)){
        figure=document.createElement('canvas');
        figure.width=canvas.width;
        figure.height=canvas.height;
        figure.dataset.figureKey='protocol-'+name;
        if(canvas.dataset.gseaTitle)figure.dataset.gseaTitle=canvas.dataset.gseaTitle;
        figure.getContext('2d').drawImage(rawPlots.get(canvas)||canvas,0,0);
        copyScene(figure,canvas);
        paintPalette(figure,figure.dataset.figureKey);
      }
      await savePlot(figure,name);
      previews.push({name,canvas:figure,caption:include||name==='Study-workflow'?caption:canvas.getAttribute('aria-label')||name});
      if(include)notes.push({figure,caption,group:protocolGroup(name),plotName:name});
    }
  };
  const mark=(step,status,input,threshold,version,output,evidence)=>{
    if (pythonPlan() && step==='ConsensusClusterPlus') step='Python consensus clustering';
    version=engineText(version);
    audit.push([step,status,input,threshold,version,output,evidence]);
    if(status==='empty'&&!highlights.has(step))highlights.set(step,'No eligible input');
    if(!['completed','empty'].includes(status))highlights.set(step,({dependency:'Prerequisite unmet',partial:'Partial result',unavailable:'Unavailable'})[status]||status);
    const li=document.createElement('li');
    const title=document.createElement('strong'),detail=document.createElement('small');
    title.textContent=step+' · '+lng(({completed:'完成',unavailable:'不可用',dependency:'依赖未满足',partial:'部分完成',empty:'无符合条件的结果'})[status]||status,status);
    detail.textContent=lng('输入：','Input: ')+input+' · '+lng('输出：','Output: ')+output+' · '+threshold;
    li.append(title,detail);
    li.dataset.status=status;
    $('researchLog').prepend(li);
    $('auditCount').textContent=audit.length;
    addProtocolFlow({step,status,input,threshold,output});
  };
  const step=async(name,input,threshold,version,evidence,work)=>{
    const firstNote=notes.length;
    message('researchRunStatus',lng('正在运行 ','Running ')+engineText(name));
    await new Promise(resolve=>setTimeout(resolve,20));
    try{
      const result=await work();
      highlights.set(name,result.brief||result.summary);
      mark(name,result.status||'completed',input,threshold,result.version||version,result.summary,evidence);
      return result.value;
    }catch(error){
      mark(name,'unavailable',input,threshold,version,error.message,evidence);
      return null;
    }finally{
      for(const entry of notes.slice(firstNote))entry.section=section;
    }
  };
  if(id==='senescence')return runSenescence({outputs,audit,mark,step,previews,savePlot,tables,profile});
  const {alpha,effect}=protocolThresholds();
  $('alpha').value=alpha;
  $('effect').value=effect;
  const autoContrast=id==='toxicology'?profile.autoContrast:'';
  await runDifferential({alpha,effect,strict:true,planner:true,autoContrast});
  if(!state.result)return;
  const r=state.result,genes=advancedGenes(r),degs=genes.filter(row=>row.call);
  r.autoContrast=autoContrast;
  const mapping=symbolAudit(r,outputs);
  r.mapping=mapping;
  await recordCohort(r,outputs,mark);
  mark('Differential expression','completed',r.rows.length,'padj < '+alpha+'; |log2FC| ≥ '+effect,engineMethod(r.method)+' '+r.version,degs.length+' mapped DEGs ('+degs.filter(row=>row.call==='up').length+' up / '+degs.filter(row=>row.call==='down').length+' down); '+r.up+' up / '+r.down+' down features','Differential expression');
  mark('Feature → symbol','completed',mapping.features+' significant features','Unique mappings, minimum nominal P per symbol','Annotation and representative selection',
    mapping.n+' DEGs ('+mapping.up+' up / '+mapping.down+' down). Excluded: '+mapping.counts.unmapped+' unmapped, '+mapping.counts.ambiguous+' ambiguous and '+mapping.counts.redundant+' nonrepresentative features.','Gene-level counts');
  outputs.tsv('DEG',[['gene','feature','log2fc','p','padj','direction'],...r.rows.map(x=>[x.gene,x.id,x.fc,x.p,x.q,x.call])]);
  outputs.tsv('gene-level-DEG',[['gene','feature','log2fc','p','padj','direction'],...degs.map(x=>[x.gene,x.id,x.fc,x.p,x.q,x.call])]);
  notes.push({methods:'The single cohort was profiled by '+(profile.type==='rna'?'bulk RNA sequencing':'expression microarray')+'.'+
    (r.method==='limma'?'':' Gene-level expression summaries used log2[10⁶ × (count + 0.5) / (library size + 1)].')});
  const enoughSamples=r.indices.length>=20;
  if(enoughSamples&&protocol.algorithms!==researchProtocols[id].algorithms)notes.push({methods:'The predefined small-cohort rule (total n < 40 or either group n < 10) reduced six topology ranks to Degree, MCC and MNC. This heuristic limits ranking complexity in small datasets.'});
  notes.push({methods:'We used differential expression and phenotype-associated co-expression to define the candidate set for network analysis. Pathway and cell-composition analyses provided biological context and did not determine eligibility. Multiplicity adjustments were applied within the reported test families. All follow-up analyses used the same cohort and were exploratory.'});
  const flagged=inspectPca(r,outputs);
  r.pcaFlags=outputs.flags;
  drawPca(r);
  for(const id of ['volcano','pca','heat']){
    if(id==='heat'&&!r.heat.length)continue;
    await step('Figure '+id,r.indices.length,autoContrast||'Confirmed two-group contrast',engineMethod(r.method)+' '+r.version,'Visualization',async()=>{
      await outputs.figure($(id),id,id,false);
      return {summary:'PNG/PDF/TIFF/SVG generated'};
    });
  }
  mark('PCA sample check','completed',r.indices.length,'PC1 / PC2 · within-group |robust z| > 3.5','MAD × 1.4826',flagged+' flagged for review, all samples retained','QC');
  if(id==='toxicology')return runToxicology({r,genes,degs,profile,outputs,audit,mark,step,previews,savePlot,tables});
  if(genes.length<MIN_ORA_BACKGROUND){
    const reason='Measured background too small for ORA ('+genes.length+' unique tested symbols, minimum '+MIN_ORA_BACKGROUND+').';
    notes.push({results:reason+' GO and KEGG enrichment were omitted.'});
    mark('GO / KEGG','empty',genes.length,'≥ '+MIN_ORA_BACKGROUND+' unique symbols','Background screen',reason,'Pathway context');
    highlights.set('GO / KEGG','Skipped · '+genes.length+' measured symbols');
  }else for(const library of ['bp','kegg']){
    if(degs.length)await step(libraries[library][0],degs.length+' DEGs','Hypergeometric · BH < '+cuts.oraQ,'Enrichr GMT','Pathway context',()=>differentialPathways(genes,library,outputs));
    else mark(libraries[library][0],'empty',0,'BH < '+cuts.oraQ,'Enrichr GMT','No annotated DEGs','Pathway context');
  }
  for(const library of protocol.stars>=2?['hallmark','kegg','reactome']:['hallmark','kegg']){
    await step('GSEA '+library,genes.length+' ranked genes','999 random sets per size · BH < '+cuts.gseaQ,'Preranked GSEA','Pathway context',()=>cohortGsea(r,genes,library,outputs));
  }
  section='immune';
  const immune=await step('Immune composition',r.indices.length+' samples','LM22 · '+(r.design.repeated?scoreDesign(r).label:'Wilcoxon rank sum')+' · ν = 0.25, 0.5, 0.75 · BH < '+cuts.immQ,'CIBERSORT-style / e1071','Relative composition',()=>cohortImmune(r,profile,outputs));
  let estimate;
  {
    estimate=await step('ESTIMATE',genes.length,'≥ 5000 common genes · ≥ 70 per set · τ = 0.25 · '+scoreDesign(r).label+' · BH across 3 scores','tidyestimate 1.1.1 signatures','Microenvironment context',()=>cohortEstimate(r,profile,outputs));
  }
  if(protocol.stars>=2)await step('Orthogonal immune signatures',genes.length+' symbols','MCP-counter marker mean and ssGSEA · BH < '+cuts.immQ,'MCP-counter / weighted rank integral','Immune context',()=>cohortOrthogonalImmune(r,immune,outputs));
  if(protocol.stars>=2)await step('xCell enrichment',genes.length+' symbols','xCell 2017 · calibration and spillover · BH < '+cuts.immQ,'xCell reference / browser reimplementation','Immune context',()=>cohortXcell(r,profile,outputs));
  // Keep the overview of all 22 cell types after ESTIMATE in the composite.
  const allBoxes=notes.findIndex(entry=>entry.plotName==='immune-all-boxes');
  const estimatePanel=notes.find(entry=>entry.plotName==='estimate');
  if(allBoxes>=0&&estimatePanel){
    const boxNote=notes.splice(allBoxes,1)[0];
    notes.splice(notes.indexOf(estimatePanel)+1,0,boxNote);
  }
  section='network';
  if(!enoughSamples)mark('WGCNA module ∩ DEG','dependency',r.indices.length,'≥ 20 samples','R / dynamicTreeCut','Insufficient samples for network construction','Co-expression');
  const module=enoughSamples&&await step('WGCNA module ∩ DEG',genes.length+' mapped genes; '+degs.length+' DEGs',(r.design.repeated?scoreDesign(r).label:'Pearson')+' · r > 0, P < '+cuts.moduleP+'; R² ≥ '+cuts.fit+', deepSplit=3, minModule=30, mergeCutHeight=0.25; |MM| > '+cuts.mm+'; |GS| > '+cuts.gs,'Workbench signed TOM / dynamicTreeCut','Co-expression plus differential expression',async()=>{
    const report=await planWgcnaScreen(r,genes,outputs);
    return {value:report.hubs,version:report.version,brief:report.brief,summary:report.summary,status:report.hubs.length?'completed':'empty'};
  });
  let hubs=[],fullRanking;
  if(profile.species!=='human'){
    mark('STRING / topology','dependency',module?.length||0,'Human STRING mapping','—','The human annotation step cannot be applied to this species.','Topology');
  }else if(module?.length>=3){
    hubs=(await step('STRING and topology intersection',module.length,'STRING '+protocol.network/1000+'; '+topologyName(protocol.algorithms)+' each Top '+protocol.top,'STRING API / workbench topology; EPC estimated for six ranks','Network topology',async()=>{
      const set=new Set(module),candidates=degs.filter(row=>set.has(row.gene));
      if(candidates.length>2000)throw Error('Full input exceeds the online STRING bound; full network is required.');
      const {edges,source,releaseDate}=await planNetworkEdges(candidates,protocol.network);
      resources('STRING',source,releaseDate);
      if(!edges.some(row=>row[2]>=protocol.network/1000)){
        outputs.tsv('STRING-edges',[['protein_a','protein_b','STRING_score']]);
        notes.push({references:['ppi'],methods:source+' was queried at score ≥ '+protocol.network/1000+'.',results:'No edges met the specified confidence threshold.'});
        return {value:[],brief:'No qualifying edges',summary:'No edges met the score cutoff.',version:source};
      }
      const report=await runPpi(candidates,{limit:candidates.length,score:protocol.network,type:'functional',edges});
      outputs.tsv('STRING-edges',report.extra);
      const ranking=await cohortTopology(report.extra.slice(1),protocol);
      outputs.tsv('topology-rankings',ranking.table);
      const {intersection,selected}=ranking;
      const selectionText=reportIntersection(ranking,protocol,outputs);
      outputs.tsv('candidate-hubs',[['gene'],...selected.map(g=>[g])]);
      await outputs.figure($('ppiAdvancedPlot'),'STRING-PPI',report.caption);
      await selectionFigures(r,genes,ranking,protocol,outputs);
      fullRanking=ranking;
      const trivial=ranking.table.length-1<=protocol.top?' All connected genes fit in each Top list, so this step had no additional selectivity.':'';
      notes.push({references:['ppi','hub'],methods:'We filtered human STRING functional associations at score ≥ '+protocol.network/1000+' and intersected the Top '+protocol.top+' genes from '+topologyName(protocol.algorithms)+'.'+(protocol.algorithms===6?' EPC used 256 edge-percolation replicates (retention probability 0.5, seed 2026).':'')+' We ranked shared genes by rank sum with alphabetical tie-breaking and retained up to '+protocol.max+' per selection.',
        results:candidates.length+' genes entered STRING and '+(report.rows.length-1)+' had qualifying links. '+selectionText+trivial});
      return {value:selected,version:source,brief:(report.rows.length-1)+' connected genes   ·   '+intersection.length+' shared   ·   '+selected.length+' retained',summary:selectionText+trivial};
    }))||[];
  }else mark('STRING / topology','dependency',module?.length||0,'Requires upstream WGCNA/DEG overlap','—','Fewer than three upstream genes or module analysis unavailable','Topology');
  if(protocol.stars>=2&&fullRanking?.selected.length)await step('Hub collinearity and truncation',fullRanking.intersection.length+' strict intersection genes','Spearman / VIF · all vs Top 10 vs retained','Correlation matrix','Descriptive sensitivity',()=>cohortCollinearity(r,fullRanking,outputs));
  const final=hubs;
  outputs.tsv('final-hub',[['gene'],...final.map(g=>[g])]);
  if(hubs.length&&profile.species==='human'){
    try{await markerAudit(hubs,outputs);}
    catch(error){mark('Lineage marker check','unavailable',hubs.length,'MCP-counter','Human markers',error.message,'Context');}
  }
  section='exploration';
  const needsHub=name=>mark(name,'dependency',0,'Requires a nonempty topology intersection','—','No eligible hubs. The prespecified thresholds were retained.','Interpretation only');
  if(final.length||protocol.stars===1){
    if(final.length){
      await step('TRRUST hypotheses',final.length,'BH-adjusted enrichment; predicted; display Top '+cuts.tf,'TRRUST bundled sets','Hypothesis generation only',async()=>{
        const count=await planTf(r,final,outputs);
        return {summary:count+' predicted TF–Hub links'};
      });
    }else needsHub('TRRUST / DGIdb');
  }
  section='functional';
  if(protocol.stars===2){
    if(final.length){
      await step('Internal bootstrap stability',final.length,cuts.boot+' resamples · |Δ| ≥ '+effect,'Stratified bootstrap 2.0','Conditional expression robustness',()=>cohortBootstrap(r,hubs,outputs));
    }else needsHub('Bootstrap');
    const unit=r.design.repeated?'Stratified participant-block resampling':'Stratified sample resampling';
    if(enoughSamples){
      await step('Full-pipeline bootstrap feature selection',r.indices.length,cuts.fullBoot+' resamples · DEG → WGCNA → STRING → topology',unit,'Internal selection stability',()=>cohortFullBootstrap(r,protocol,outputs,final));
    }else{
      mark('Full-pipeline bootstrap feature selection','dependency',r.indices.length,'WGCNA ≥ 20 samples','—','Insufficient samples for network reconstruction','Internal selection stability');
    }
  }
  if(protocol.stars>=2||profile.groupGsva)await step('GSVA by original phenotype',r.indices.length+' samples',(r.design.repeated?scoreDesign(r).label:'Wilcoxon')+' · BH < '+cuts.gsvaQ,'Empirical GSVA','Phenotype-level function',()=>planGroupPathways(r,outputs));
  if(protocol.stars>=2||profile.pathways){
    if(final.length)await step('Hub-stratified GSVA',final.length,'Median split · '+cuts.permutations+' permutations · BH < '+cuts.gsvaQ,'Empirical GSVA','Functional interpretation',()=>planHubPathways(r,hubs,outputs));
    else if(protocol.stars===1&&!profile.groupGsva)await step('GSVA by original phenotype',r.indices.length,'No Hub split · Wilcoxon BH < '+cuts.gsvaQ,'Empirical GSVA','Group-level function',()=>planGroupPathways(r,outputs));
  }
  section='model';
  if(protocol.stars===3){
    const limit=cohortValidationLimit(r);
    if(limit){
      mark('Internal cross-validation','dependency',r.indices.length,'≥ 26 samples · ≥ 5 participants per group · ≥ 20 training samples per fold · both groups in each split','—',limit,'Internal validation');
    }else{
      await step('Internal cross-validation',r.indices.length,'Stratified 5-fold · ridge 0.1 · primary cutoff 0.5 · supplemental '+cuts.decision,'Fold-specific screening / ridge 2.0','Internal validation',()=>cohortCrossValidate(r,protocol,outputs));
    }
  }
  section='exploration';
  if(protocol.stars>=2||profile.association){
    if(!hubs.length)needsHub('Hub–immune association');
    else if(!immune)mark('Hub–immune association','dependency',hubs.length,'LM22 required','—','Immune data unavailable','Interpretation');
    else await step('Hub–immune association',hubs.length+' × '+immune.length,'|ρ| > '+cuts.rho+' · BH < '+cuts.immP,'Partial Spearman / '+bulkLanguage(),'Adjusted correlations',()=>cohortAssociation(r,hubs,immune,estimate,profile,outputs));
  }
  if(protocol.stars>=2)await step('Global inferred TF activity differences (DoRothEA)',genes.length,'Targets ≥ '+cuts.minTargets+' · BH < '+cuts.tfQ,'DoRothEA 1.7.4 A/B','Computational prediction',()=>cohortActivity(r,outputs,hubs));
  if(protocol.stars>=2)await step('CollecTRI TF activity and Hub annotation',genes.length,'Signed target mean · BH < '+cuts.tfQ,'OmniPath CollecTRI','Computational prediction',()=>cohortCollectri(r,outputs,hubs));
  if(final.length){
      await step('DGIdb associations',final.length,'Curated interaction records','DGIdb download, snapshot or uploaded evidence','Hypothesis generation only',async()=>{
        const count=await planDgidb(final,files.dgidb,outputs);
        return {summary:count+' interaction records',version:outputs.drugSource};
      });
  }else if(protocol.stars>1)needsHub('DGIdb associations');
  section='optional';
  await runOptionalStudies({r,genes,hubs,profile,files,outputs,step,mark});
  if(outputs.sharedFit){
    const fitScope=protocol.stars===3?'training fold':'full-pipeline bootstrap replicate';
    notes.push({section:protocol.stars===3?'model':'functional',methods:
      'The within-participant correlation was re-estimated in each '+fitScope+'. For complete unweighted expression rows with at most two tissues per participant, the REML fits could share the residualized block-design decomposition within that draw. The implementation checked eight gene-wise Fisher transforms against limma (tolerance 0.00001) and reverted to standard duplicateCorrelation on failure. The resampling tables record the estimator used for each fit.'});
  }
  if(protocol.stars===3)notes.push({supplement:true,label:'Alternative splicing availability',results:'Transcript-level splicing analysis was omitted because this workflow takes a gene-level expression matrix. Junction counts or adequately annotated aligned reads and a dedicated splicing pipeline would be needed.'});
  message('researchRunStatus',lng('正在绘制研究流程图…','Drawing study workflow…'));
  protocol.layout=profile.layout;
  const overview=studyWorkflow(r,protocol,highlights,hubs,flagged,outputs);
  await outputs.figure(overview,'Study-workflow','Study design and evidence used to prioritize candidate genes. Gene counts refer to unique mapped symbols.'+(outputs.validation?' Internal validation repeated feature selection within each training fold.':''),false);
  const first=previews.pop();
  previews.unshift(first);
  notes.unshift({overview:first.canvas,caption:first.caption});
  const {analysisVersions}=await analysisEngine();
  const software=await analysisVersions(r.method,audit.filter(row=>row[1]==='completed').map(row=>row[0]));
  if(profile.tumor&&outputs.compositionSignal){
    notes.push({discussion:'Differences in immune or stromal markers suggest that hub expression'+(outputs.validation?' and classification performance':'')+' may partly reflect cell-type composition or lineage abundance.'+(outputs.adjustment?' Within-tumor analyses adjusted for '+outputs.adjustment+', but residual confounding remains possible.':'')});
  }
  const loggedPackages=new Map(software.split(', ').map(line=>line.split(' ')));
  for(const record of audit){
    if(record[0]==='ConsensusClusterPlus'&&loggedPackages.has('ConsensusClusterPlus'))record[4]='ConsensusClusterPlus '+loggedPackages.get('ConsensusClusterPlus');
    if(record[0]==='Immune composition'&&record[4].endsWith('e1071')&&loggedPackages.has('e1071'))record[4]+=' '+loggedPackages.get('e1071');
  }
  outputs.tsv('data-provenance',[['database','source','documented_source_date','used_at_UTC'],...sources]);
  outputs.tsv('runtime',[['dataset','started_UTC',bulkLanguage(),'loaded_packages'],[state.source,startedAt,r.runtime,software]]);
  if(sources.length){
    const details=sources.map(([name,origin,date,used])=>name+' ('+(/^(PDB|PubChem)$/.test(name)?origin+', ':'')+
      (date==='unreported'?'original acquisition date unavailable':/GraphQL|saved response/.test(origin)?'response saved '+date:'retrieved '+date)+', analyzed '+used.slice(0,10)+')');
    notes.push({supplement:true,label:'Database provenance',methods:details.join('. ')+'.'});
  }
  r.software=software;
  const conclusion=final.length?'The retained network hubs were '+final.join(', ')+'.':'No final network hubs could be established.';
  const keyStage=['DGIdb associations','Full-pipeline bootstrap feature selection','Internal cross-validation'][protocol.stars-1];
  const primary=audit.find(row=>row[0]===keyStage&&['completed','partial'].includes(row[1]));
  const keyResult=protocol.stars===1?[outputs.trrustSummary,outputs.drugSummary].filter(Boolean).join(' '):
    protocol.stars===2?[primary?.[5],outputs.gsvaSummary].filter(Boolean).join(' '):primary?.[5]||'';
  const summary=[outputs.immuneSummary,module?'The positive module screen yielded '+module.length+' overlapping genes.':'',conclusion,keyResult].filter(Boolean).join(' ');
  const completed=name=>audit.some(row=>row[0]===name&&row[1]==='completed');
  const abstractMethods=protocolAbstractMethods({
    completed,hasModule:!!module,repeated:r.design.repeated,fullyPaired:r.design.repeated&&r.design.paired===r.design.blocks.size,
    stars:protocol.stars,primary,trrust:outputs.trrustSummary,drugs:outputs.drugSummary
  });
  notes.push({abstractMethods,abstract:summary,discussion:final.length?
    'The overlap of differential expression with positive co-expression and network connectivity prioritized '+final.join(', ')+'. Hub prioritization is exploratory and sensitive to the STRING confidence cutoff, the centrality measures and the rank threshold. Shared expression patterns may also reflect cell mixture. All analyses use a single cohort, and causal relationships require independent testing.':
    'Additional evidence would be required to prioritize individual hubs in this contrast.'});
  outputs.tsv('research-step-audit',[['step','status','input','threshold','tool_version','output','evidence'],...audit]);
  state.planName=['Network prioritization of candidate genes','Internal effect stability and pathway associations',
    outputs.validation?'Cross-validated classification and immune associations':'Expression profiles and immune associations'][protocol.stars-1];
  state.planNotes=notes;
  const missing=audit.filter(row=>!['completed','empty'].includes(row[1])).map(row=>row[0]);
  if(missing.length)notes.push({discussion:'Unavailable or incomplete stages: '+missing.join('; ')+'. No conclusion is made for these stages.'});
  const session=installPlanGallery(previews,async(changes,revision)=>{
    for(const {canvas,name} of changes)await savePlot(canvas,name);
    const layout=[['page','figure','pixel_width','pixel_height','width_EMU','height_EMU','max_width_EMU','max_height_EMU','fits','labels_auto_fitted','panels','minimum_gutter_px','edge_check','embedded_width_px','embedded_height_px']];
    const panels=[],panelLabels=new Map();
    message('researchRunStatus',lng('正在编排组合图与中英文手稿…','Composing figures and both drafts…'));
    await new Promise(resolve=>setTimeout(resolve,20));
    const settings={
      workflow:'bulk-2.8',engine:bulkLanguage(),release:new URLSearchParams(releaseQuery).get('v'),startedAt,cohort:r.cohort,software,runtime:r.runtime,sources,protocol:id,algorithms:protocol.algorithms,hubLimit:protocol.max,profile,cuts,source:state.source,reference:r.ref,comparison:r.test,
      method:r.method,estimator:engineMethod(r.method),version:r.version,alpha:r.alpha,effect:r.effect,adjustedP:r.operator,
      ellipse:$('ellipseMode').value,cleanFigures:!!state.cleanFigures,
      volcanoLabels:state.volcanoLabels.filter(label=>state.renderedVolcanoLabels.includes(label.id)),
      plots:Object.fromEntries(previews.map(({canvas,name})=>[name,plotOptions(canvas.id||canvas.dataset.figureKey)])),
      stages:audit.map(([step,status,input,threshold,version])=>({step,status,input,threshold,version}))
    };
    const drafts=await buildManuscript({download:false,plan:{settings,tables},pageExport:(canvas,label,i,box)=>{
      // Retain full-resolution composites separately from the compact Word images.
      const figureId=label.split(' ')[1];
      box.members.forEach((member,j)=>{
        const letter=box.members.length>1||box.offset>0?figurePanelLetter(box.offset+j):'';
        panelLabels.set(member,figureId+letter);
      });
      panels.push({svg:vectorFile(canvas),png:canvas.toDataURL('image/png').split(',')[1]});
      layout.push([i+1,label,canvas.width,canvas.height,box.cx,box.cy,box.pageWidth,box.pageHeight,'yes',vectorScenes.get(canvas).adjustedLabels,box.tiles,box.gutter,box.edges,box.embeddedWidth,box.embeddedHeight]);
      // The PNG and SVG above own this page now. Release the temporary bitmap.
      canvas.width=0;
    }});
    const folder=$('exportFolderLabel').hidden?'':state.exportPrefix;
    const wordName=datasetFilename(bulkLanguage()+'-Research-'+id+'-draft.docx');
    const zipName=datasetFilename(bulkLanguage()+'-Research-'+id+'-results.zip');
    const zhName=chineseWordName(wordName);
    const [content,zhContent]=await Promise.all([drafts.en.arrayBuffer(),drafts.zh.arrayBuffer()]);
    if(state.planExport!==session||revision!==session.revision)return;
    message('researchRunStatus',lng('正在校验中英文手稿和打包图表…','Validating Word drafts and packaging figures…'));
    const documentZip=await JSZip.loadAsync(content,{checkCRC32:true});
    const xml=await documentZip.file('word/document.xml').async('string');
    if(!documentZip.file(/^word\/media\/.+\.png$/).length||!['Abstract','Methods','Results','Discussion','Figure Legends','References'].every(name=>xml.includes(name))||
       new DOMParser().parseFromString(xml,'application/xml').querySelector('parsererror'))throw Error('Word document validation failed.');
    const zhDoc=await JSZip.loadAsync(zhContent,{checkCRC32:true});
    const zhXml=await zhDoc.file('word/document.xml').async('string');
    const zhPages=[...zhXml.matchAll(/<w:t[^>]*>图 (S?\d+)(?:（续）)?<\/w:t>/g)].map(m=>m[1]);
    if(new DOMParser().parseFromString(zhXml,'application/xml').querySelector('parsererror')||
       !['摘要','研究方法','结果','讨论','图注','参考文献'].every(name=>zhXml.includes(name))||
       zhDoc.file(/^word\/media\/.+\.png$/).length!==panels.length)
      throw Error(lng('中文手稿校验未通过。','Chinese manuscript validation failed.'));
    outputs.tsv('figure-layout',layout);
    archive.remove('manuscript-panels');
    const pageNames=[...xml.matchAll(/<w:t[^>]*>Figure (S?\d+)(?: \(continued\))?<\/w:t>/g)].map(m=>m[1]);
    if(pageNames.join(',')!==zhPages.join(',')||pageNames.length!==panels.length||panels.length!==documentZip.file(/^word\/media\/.+\.png$/).length)throw Error('Figure and page counts differ.');
    if(pageNames.filter(n=>n==='1').length!==1||panelLabels.size!==previews.length)
      throw Error('Workflow or panel inventory is inconsistent with the manuscript.');
    for(const [i,panel] of panels.entries()){
      const number=pageNames[i];
      const continuation=pageNames.slice(0,i).filter(n=>n===number).length;
      const suffix=continuation?'-part'+(continuation+1):'';
      const prefix='manuscript-panels/Figure-'+number+suffix;
      archive.file(prefix+'.png',panel.png,{base64:true});
      archive.file(prefix+'.svg',panel.svg);
    }
    archive.file('run-settings.json',JSON.stringify(settings,null,2));
    const bundle=new JSZip();
    const destination=folder?bundle.folder(folder):bundle;
    indexResearchFiles(archive,destination,tableStages,previews,panelLabels);
    saveEngineAudit(destination,"03_Audit");
    destination.file(wordName,content);
    destination.file(zhName,zhContent);
    const zip=await bundle.generateAsync({type:'blob',compression:'DEFLATE'});
    const checked=await JSZip.loadAsync(await zip.arrayBuffer());
    const filesInZip=folder?checked.folder(folder):checked;
    const figures=filesInZip.file(/^(01_Main|02_Supplementary)\/Panels\/.+\.png$/);
    if(figures.length!==previews.length)throw Error('Missing individual figure files.');
    for(const entry of figures)for(const ext of ['pdf','tiff','svg']){
      if(!checked.file(entry.name.replace(/png$/,ext)))throw Error('Missing '+ext+' export.');
    }
    if(!filesInZip.file(wordName)||!filesInZip.file(zhName)||!filesInZip.file('03_Audit/research-step-audit.tsv')||!filesInZip.file('00_Index.tsv'))throw Error('Incomplete archive.');
    if(state.planExport!==session||revision!==session.revision)return;
    showDownload($('researchDownload'),new File([zip],zipName,{type:'application/zip'}),lng,{manual:true,label:lng('下载全部图表与手稿','Download complete results')});
    showManuscriptDownloads('researchWord',drafts,wordName);
    const warning=missing.length?lng('部分步骤未完成，请查看记录。','Check the log for incomplete steps. '):'';
    const nTables=filesInZip.file(/\/Tables\/Table-.*\.tsv$/).length;
    message('researchRunStatus',warning+lng('已生成 '+figures.length+' 张图、'+nTables+' 张结果表和中英文手稿。压缩包内的 00_Index.tsv 可按分析顺序查找主图表和补充材料。','Generated '+figures.length+' figures, '+nTables+' result tables and both Word drafts. See 00_Index.tsv for the main and supplementary files in analysis order.')+
      lng(' 最终 Hub 基因数 ',' Final hub count ')+final.length+(final.length?' · '+final.join(', '):''));
  },id,cuts);
  await session.save();

}

function protocolThresholds(){
  return {alpha:$('rpAlpha').valueAsNumber,effect:$('rpEffect').valueAsNumber};
}
function protocolDetail(text,id){
  const c={...protocolThresholds(),...planCuts(id)};
  const expanded=researchProtocols[id].stars===3&&$('confirmGroups').checked;
  const small=expanded&&cohortAlgorithms(researchProtocols[id],{
    referenceN:state.samples.filter(s=>s.group===$('reference').value).length,
    comparisonN:state.samples.filter(s=>s.group===$('case').value).length})===3;
  c.ranks='Degree ∩ MCC ∩ MNC'+(small?'':' ∩ EPC ∩ Betweenness ∩ Closeness');
  return engineText(text).replace(/\{(\w+)\}/g,(_,name)=>c[name]);
}

// Both article protocols use the same mounted matrix as the three core plans.
// A new public accession is a request to replace it only when the user runs the plan.
function bulkSourceField(id){
  return $(id==='senescence'?'senGSE':'toxAccession');
}
function bulkAccession(id){
  const raw=bulkSourceField(id).value.trim().toUpperCase();
  const code=tcgaProjectCode(raw);
  return code?'TCGA-'+code:raw;
}
function bulkNeedsImport(id){
  if(id!=='senescence'&&id!=='toxicology')return false;
  const requested=bulkAccession(id);
  return !state.matrix||!!requested&&requested!==state.source;
}
function drawBulkSource(id){
  const label=$(id==='senescence'?'senLabel':'toxGSELabel');
  label.textContent=lng('Bulk 队列 · GEO / TCGA','Bulk cohort · GEO / TCGA');
  const field=bulkSourceField(id);
  field.placeholder=state.matrix?state.source:lng('输入 GSE 编号或 TCGA-LIHC','GSE accession or TCGA-LIHC');
}
function bulkSourceDescription(id){
  if(!bulkNeedsImport(id))return lng('当前矩阵 · ','Current matrix · ')+state.source+
    lng(' · '+state.samples.length+' 个样本',' · '+state.samples.length+' samples');
  return lng('输入 GSE 或 TCGA 编号，也可直接使用「数据导入」载入的矩阵。','Enter a GEO or TCGA ID, or use a matrix from Data import.');
}
async function importBulkAccession(id){
  const previous=state.matrix;
  const code=tcgaProjectCode(id);
  if(code)await importTcgaProject(code);
  else{
    $('accession').value=id;
    if(id==='GSE15605')await $('demo').onclick();
    else await $('geo').onclick();
  }
  if(!state.matrix||state.matrix===previous||state.source!==id){
    throw Error($(code?'tcgaStatus':'geoStatus').textContent||lng('未成功载入所选队列。','Could not load the requested cohort.'));
  }
}

function installResearchPlanner(){
  const section=document.createElement('section');
  section.id='researchPlanner';
  section.className='plan-panel research-planner';
  section.innerHTML=`
    <h2 id="researchTitle"></h2>
    <div class="bulkEngineChoice">
      <label for="rpEngine" id="rpEngineTitle"></label>
      <select id="rpEngine" aria-describedby="rpEngineHelp"><option value="r">R · WebR</option><option value="python">Python · Pyodide</option></select>
      <small id="rpEngineHelp"></small>
      <details>
        <summary id="rpEngineInfo"></summary>
        <small id="rpEngineScope"></small>
        <a id="rpEngineSource" target="_blank" rel="noopener"></a>
      </details>
    </div>
    <div id="rpCatalog" role="group" aria-labelledby="researchTitle"></div>
    <div id="toxOptions" hidden></div>
    <div id="senOptions" hidden></div>
    <p id="rpRecommendation" role="status"></p><a id="rpReview" href="#design" hidden></a>
    <div id="optionalDemo">
      <button type="button" class="secondary" id="runLihcExample"></button>
      <small id="exampleDesign"></small>
    </div>
    <div id="rpContrast" hidden>
      <p id="researchSummary"></p>
      <label><input id="rpConfirmGroups" type="checkbox" aria-describedby="researchSummary"><span id="rpConfirmLabel"></span></label>
    </div>
    <div class="settings" id="rpDataSettings" hidden>
      <label><span id="rpSpeciesLabel"></span><select id="rpSpecies"></select></label>
      <label><span id="rpDiseaseLabel"></span><input id="rpDisease" type="text" maxlength="120"></label>
      <label><span id="rpTechLabel"></span><select id="rpTech"></select></label>
    </div>

    <details id="rpEvidence" hidden><summary id="rpEvidenceTitle"></summary>
      <label><span id="rpScaleLabel"></span><select id="rpScale"></select></label>
      <label><input id="rpTumor" type="checkbox"> <span id="rpTumorLabel"></span></label>
      <label><input id="rpAffy" type="checkbox"> <span id="rpAffyLabel"></span></label>
      <label><input id="rpEstimate" type="checkbox"> <span id="rpEstimateLabel"></span></label>
      <label><input id="rpGroupGsva" type="checkbox"> <span id="rpGroupGsvaLabel"></span></label>
      <label><input id="rpPathways" type="checkbox"> <span id="rpPathwaysLabel"></span></label>
      <label><input id="rpAssociation" type="checkbox"> <span id="rpAssociationLabel"></span></label>
      <label><span id="rpDrugLabel"></span><input type="file" id="rpDrug" accept=".tsv,.txt"></label>
      <p id="rpInventory"></p>
    </details>
    <p id="splicingNote" class="muted" hidden>可变剪切需要 BAM/FASTQ 或剪接位点计数及专用流程；基因表达矩阵不计算。</p>
    <details id="rpOptional" hidden></details>
    <div class="settings" id="rpCutoffs" hidden>
      <label><span id="rpEffectLabel"></span><input id="rpEffect" type="number" min="0" step="any" value="1" required></label>
      <label><span id="rpAlphaLabel"></span><input id="rpAlpha" type="number" min="0.0001" max="1" step="any" value="0.05" required></label>
    </div>
    <label class="layout-picker"><span id="layoutLabel"></span>
      <select id="rpLayout">
        <option value="timeline">时间轴 / Timeline</option>
        <option value="branches">双轨分支 / Parallel tracks</option>
        <option value="journal">期刊分栏 / Editorial columns</option>
      </select>
    </label>
    <details id="rpProtocolDetails">
      <summary id="rpProtocolTitle"></summary>
      <div id="rpProtocol"></div><div class="stage-fields" id="stageCutoffs"></div>
      <label><span id="rpReuseLabel"></span><input id="rpReuse" type="file" accept=".json,application/json"></label>
      <p id="rpReuseStatus" role="status"></p>
    </details>
    <p id="rpScope" hidden></p>
    <div class="actions" id="rpActions" hidden><button type="button" id="rpRun"></button><button class="secondary" type="button" id="rpSave"></button></div>
    <div id="toxResult" aria-live="polite"></div>
    <div id="senResult" aria-live="polite"></div>
    <div id="rpProgress">
      <div id="rpRunning" hidden>
        <span class="rp-spinner" aria-hidden="true"></span>
        <strong id="rpBusyLabel"></strong>
        <time id="rpElapsed" aria-live="off"></time>
      </div>
      <p id="researchRunStatus" role="status" aria-atomic="true"></p>
      <small id="rpProgressHint" hidden></small>
    </div>
    <details id="rpRuntime" hidden><summary id="rpRuntimeTitle"></summary>
      <p id="rpRuntimeHelp"></p>
      <button type="button" class="secondary" id="rpCheckPackages"></button>
      <div id="rpPackageStatus" role="status"></div>
    </details>
    <div id="researchWordZh" class="file-ready"></div>
    <div id="researchWord" class="file-ready"></div>
    <div id="researchDownload" class="file-ready"></div>
    <button id="rpFigureTitle" type="button" class="secondary" hidden></button>
    <details class="run-audit"><summary><span id="auditLabel"></span> <b id="auditCount">0</b></summary><ol id="researchLog"></ol></details>
  `;
  $('data').after(section);
  optionalPanel();
  $('rpFigureTitle').onclick=()=>goToView('gallery');
  const texts={
    researchTitle:['研究方案推荐','Research plans'],
    rpSpeciesLabel:['物种','Species'],
    rpDiseaseLabel:['疾病 / 研究问题','Disease / research question'],
    rpTechLabel:['数据类型','Expression technology'],
    rpEvidenceTitle:['表达尺度与可选补充','Scale and optional analyses'],
    rpScaleLabel:['LM22 输入尺度（请核对）','Check LM22 input scale'],
    rpTumorLabel:['比较组为肿瘤组织，组内免疫关联校正 ESTIMATE','Use ESTIMATE adjustment within comparison tumors'],
    rpAffyLabel:['已确认 Affymetrix 芯片，估算肿瘤纯度','Confirmed Affymetrix array for tumor purity'],
    rpEstimateLabel:['ESTIMATE 基质与免疫评分','ESTIMATE stromal and immune scores'],
    rpGroupGsvaLabel:['全样本 GSVA · 按原始两组比较','All-sample GSVA by original phenotype'],
    rpPathwaysLabel:['Hub 分组 GSVA 置换检验','Median-split GSVA permutation test'],
    rpAssociationLabel:['Hub 与免疫细胞相关性','Hub–immune associations'],
    rpInventory:['非肿瘤样本按组别校正。RNA 测序采用 ESTIMATE 混合评分作为协变量。可变剪接需原始读段或剪接计数。','Non-tumor analyses adjust for group. RNA-seq uses the ESTIMATE admixture score as a covariate. Splicing requires raw reads or junction counts.'],
    rpRuntimeTitle:['运行环境与依赖检查','Runtime and dependency check'],
    rpRuntimeHelp:['检查所选计算环境的实际软件包加载状态。检查可能需要下载依赖；失败会显示具体报错。','Check whether required packages actually load in the browser. This can download dependencies; failures are displayed.'],
    rpCheckPackages:['检查当前方案所需依赖','Check required packages'],
    rpDrugLabel:['DGIdb 官方互作表（可选）','DGIdb curated interaction TSV (optional)'],
    auditLabel:['运行记录与参数','Run log and parameters'],
    layoutLabel:['Figure 1 · 流程图样式','Figure 1 · Workflow layout'],
    rpProtocolTitle:['分析步骤与阈值 · 复用设置','Steps, thresholds and saved settings'],
    rpReuseLabel:['复用上一份结果包里的 run-settings.json','Reuse run-settings.json from a previous archive'],
    rpAlphaLabel:['方案 FDR 上限','Plan FDR cutoff'],
    rpEffectLabel:['方案最小 |log₂FC|','Plan minimum |log₂FC|'],
    rpFigureTitle:['查看全部图表','View all figures'],
    runLihcExample:['运行 TCGA-LIHC 基础版示例','Run TCGA-LIHC basic example'],
    exampleDesign:['基础版 · 保留配对组织，以正常肝组织为参照，比较原发肝癌。','Basic plan · All eligible normal liver and primary tumor samples, retaining pairs.'],
    rpSave:['下载研究方案','Download research protocol'],
    rpReview:['查看或修改样本分组','Review or edit sample groups'],
    rpConfirmLabel:['我已核对样本分组和比较方向','I checked the sample groups and contrast direction'],
    rpBusyLabel:['分析进行中','Analysis in progress'],
    rpProgressHint:['请保持此页面打开，分析结束后将自动显示图表和下载入口。','Keep this page open. Figures and downloads will appear when analysis finishes.'],
    rpRun:['一键分析并生成中英文手稿','Run analysis and generate both drafts']
  };
  const choiceSets={
    rpSpecies:[['unknown','未确定','Unknown'],['human','人类','Human'],['mouse','小鼠','Mouse'],['other','其他或混合','Other or mixed']],
    rpTech:[['unknown','未确定（请核对）','Unknown (confirm)'],['rna','Bulk RNA-seq','Bulk RNA-seq'],['array','表达芯片','Microarray']],
    rpScale:[['log','log₂(x)','log₂(x)'],['log1','log₂(x + 1)','log₂(x + 1)'],['linear','线性表达 / counts','Linear / counts']]
  };
  let currentMatrix,selection='network',latest=null,running=false,checking=false,contrastKey='';
  const requested=new URLSearchParams(location.search).get('protocol');
  let manualSelection=['toxicology','senescence'].includes(requested);
  if(manualSelection)selection=requested;
  installSenOptions();
  let clinicalSource='',pendingImport='';
  function resetFollowUp(){
    $('senUpload').value='';
    $('senUnit').value='auto';
    clinicalSource='';
  }
  for(const field of ['senUpload','senUnit']){
    $(field).addEventListener('change',()=>{
      clinicalSource=bulkAccession('senescence')||state.source||'';
    });
  }
  installToxOptions();
  for(const id of ['toxicology','senescence']){
    const field=bulkSourceField(id);
    field.addEventListener('input',()=>{
      if(checking||running)return;
      const source=bulkAccession(id)||state.source||'';
      if(id==='senescence'&&clinicalSource&&clinicalSource!==source)resetFollowUp();
      if(id==='toxicology')for(const extra of [$('toxQuality'),$('toxDock')]){
        if(extra.dataset.cohort!==source)extra.value='';
      }
      clearPlanOutput();
      refresh();
    });
    field.addEventListener('keydown',event=>{
      if(event.key==='Enter'){event.preventDefault();$('rpRun').click();}
    });
  }
  const choices = new Map();
  for (const [key, plan] of Object.entries(researchProtocols)) {
    const button = document.createElement('button');
    button.type = 'button';
    button.className = 'rp-catalog-choice';
    button.dataset.plan = key;
    button.setAttribute('aria-controls', 'rpProtocol rpRecommendation');
    const stars = document.createElement('span');
    stars.className = 'stars';
    stars.setAttribute('aria-hidden', 'true');
    stars.textContent = key==='toxicology'?'': '★'.repeat(plan.stars);
    const title = document.createElement('strong');
    const badge = document.createElement('small');
    const preview=document.createElement('span');
    preview.className='rp-preview';
    preview.id='steps-'+key;
    preview.setAttribute('role','tooltip');
    button.setAttribute('aria-describedby',preview.id);
    button.append(stars,title,badge,preview);
    button.addEventListener('keydown',event=>{
      if(event.key==='Escape')preview.hidden=true;
    });
    const describe=()=>{
      preview.hidden=false;
      preview.replaceChildren();
      preview.classList.remove('preview-above');
      const optional=latest&&plan.stars?extraSteps(latest.profile):[];
      for(const [zh,en,details] of plan.steps.concat(optional)){
        const line=document.createElement('span');
        line.textContent=lng(zh,en)+' · '+protocolDetail(details,key);
        preview.append(line);
      }
      const bounds=button.parentElement.getBoundingClientRect();
      const below=window.innerHeight-bounds.bottom-16;
      const above=bounds.top-16;
      const flip=below<preview.scrollHeight&&above>below;
      preview.classList.toggle('preview-above',flip);
      preview.style.maxHeight=Math.max(140,flip?above:below)+'px';
    };
    button.addEventListener('mouseenter',describe);
    button.addEventListener('mouseleave',()=>{preview.hidden=true;});
    button.addEventListener('focus',describe);
    button.addEventListener('blur',()=>{preview.hidden=true;});
    button.onclick = () => {
      preview.hidden=true;
      if (running || checking || !latest) return;
      manualSelection = true;
      selectPlan(key);
      refresh();
    };
    choices.set(key, {button, title, badge});
    $('rpCatalog').append(button);
  }

  function clearPlanOutput(){
    clearDownload($('researchDownload'));
    clearDownload($('researchWord'));
    clearDownload($('researchWordZh'));
    $('rpFigureTitle').hidden=true;
    $('toxResult').replaceChildren();
    $('senResult').replaceChildren();
    if(state.planExport){
      state.planNotes=null;
      state.planName=null;
      invalidateWord();
      state.planExport.close();
    }
    state.planExport=null;
    document.dispatchEvent(new Event('figureschanged'));
    $('researchLog').replaceChildren();
    $('auditCount').textContent='0';
    message('researchRunStatus','');
  }
  function selectPlan(key) {
    if (selection === key) return;
    selection = key;
    clearPlanOutput();
    $('rpPackageStatus').replaceChildren();
  }

  function drawCatalog(finding) {
    for (const [key, {button, title, badge}] of choices) {
      const plan = researchProtocols[key];
      const recommended = key === finding.recommended;
      title.textContent = lng(...plan.name);
      if(key==='toxicology'){
        button.querySelector('.stars').textContent=lng('网络毒理学','Toxicology');
        title.textContent=lng('+ CTD 污染物','+ CTD');
      }
      if(key==='senescence'){
        button.querySelector('.stars').textContent=lng('细胞衰老','Senescence');
        title.textContent=lng('+ ML 预后','+ ML survival');
      }
      badge.hidden = !recommended;
      badge.textContent = lng('推荐', 'Recommended');
      button.disabled = running || checking;
      button.setAttribute('aria-pressed', String(key === selection));
      button.setAttribute('aria-label', [
        !plan.stars?lng('文献方案','Article protocol'):lng(['一星', '二星', '三星'][plan.stars - 1], plan.stars + '-star'),
        lng(...plan.name), recommended ? badge.textContent : ''
      ].join(' ').trim());
    }
  }

  function translate(){
    renderBulkEngine();
    for(const [id,pair] of Object.entries(texts))$(id).textContent=lng(...pair);
    for(const [id,values] of Object.entries(choiceSets)){
      const selected=$(id).value;
      options(id,values.map(([value,zh,en])=>[value,lng(zh,en)]),selected||values[0][0]);
    }
  }
  function refreshData(){
    if(state.matrix!==currentMatrix){
      // Retain a manually selected protocol across data changes. Recheck all new inputs.
      currentMatrix=state.matrix;
      const loadedId=state.tcga||/^GSE\d+$/.test(state.source)?state.source:'';
      const pending=!!pendingImport&&pendingImport===loadedId;
      if(!pending||selection!=='senescence'||clinicalSource!==loadedId)resetFollowUp();
      for(const field of [$('toxQuality'),$('toxDock')]){
        if(!pending||selection!=='toxicology'||field.dataset.cohort!==loadedId)field.value='';
      }
      $('senGSE').value=$('toxAccession').value=loadedId;
      $('rpPackageStatus').replaceChildren();
      contrastKey='';
      message('rpReuseStatus','');
      clearPlanOutput();
      $('rpDrug').value='';
      resetOptions();
      $('rpScale').value=state.tcga||state.geoImport?.converted?'log1':state.geoCounts||$('method').value!=='limma'?'linear':'log';
      $('rpAffy').checked=state.source==='GSE15605';
      for(const field of ['rpEstimate','rpPathways','rpAssociation','rpGroupGsva'])$(field).checked=false;
      $('rpSpecies').value=plannerSpecies(state.organism);
      $('rpTech').value=state.tcga||state.geoCounts?'rna':state.source==='GSE15605'?'array':'unknown';
      const demoTopics={'GSE15605':lng('原发性黑色素瘤与正常皮肤','Primary melanoma and normal skin'),'TCGA-LIHC':lng('肝细胞癌（TCGA-LIHC）','Hepatocellular carcinoma (TCGA-LIHC)')};
      $('rpDisease').value=state.geoTitle||demoTopics[state.source]||(state.tcga?state.source:'');
    }
    if(state.organism&&plannerSpecies(state.organism)!=='unknown'){
      $('rpSpecies').value=plannerSpecies(state.organism);
      $('rpSpecies').disabled=true;
    }else $('rpSpecies').disabled=false;
    if(state.tcga||state.geoCounts)$('rpTech').value='rna';
    else if(['rna','array'].includes(state.geoTechnology))$('rpTech').value=state.geoTechnology;
    if(!$('rpDisease').value&&state.geoTitle)$('rpDisease').value=state.geoTitle;
    const nextContrast=[$('reference').value,$('case').value,$('confirmGroups').checked].join('|');
    if(contrastKey!==nextContrast){
      if(!running)clearPlanOutput();
      if(contrastKey.split('|')[1]!==$('case').value)$('rpTumor').checked=/tumou?r|cancer|carcinoma|melanoma|肿瘤|癌/i.test($('case').value);
      contrastKey=nextContrast;
    }
    refresh();
  }
  function refresh(){
    renderBulkEngine(selection==='senescence');
    const files={dgidb:$('rpDrug').files[0]};
    const ref=$('reference').value,test=$('case').value;
    const selected=(state.samples||[]).filter(s=>s.group&&(s.group===ref||s.group===test));
    if($('method').value!=='limma'||state.tcga||state.geoCounts)$('rpTech').value='rna';
    const profile={layout:$('rpLayout').value,extras:getOptions(),hasMatrix:!!state.matrix,species:$('rpSpecies').value,type:$('rpTech').value,
      confirmed:$('confirmGroups').checked,referenceN:selected.filter(s=>s.group===ref).length,
      comparisonN:selected.filter(s=>s.group===test).length,
      disease:$('rpDisease').value.trim(),scale:$('method').value==='limma'?$('rpScale').value:'linear',
      tumor:$('rpTumor').checked,affy:$('rpAffy').checked&&$('rpTech').value==='array'&&$('method').value==='limma'&&!state.tcga&&!state.geoCounts,
      groupGsva:$('rpGroupGsva').checked,association:$('rpAssociation').checked,estimate:$('rpEstimate').checked,pathways:$('rpPathways').checked};
    for (const id of ['rpContrast','rpDataSettings','rpEvidence','rpActions','rpRuntime','rpCutoffs']) $(id).hidden=!profile.hasMatrix;
    $('researchSummary').textContent=profile.hasMatrix?state.source+'  ·  '+engineMethod($('method').value)+'\n'+
      lng('参照组  ','Reference  ')+(ref||'—')+' (n='+profile.referenceN+')\n'+
      lng('比较组  ','Comparison  ')+(test||'—')+' (n='+profile.comparisonN+')':'';
    $('rpConfirmGroups').checked=profile.confirmed;
    if(manualSelection&&selection==='toxicology')profile.autoContrast=toxAutoContrast();
    const min=Math.min(profile.referenceN,profile.comparisonN),total=selected.length;
    if(total){
      const design=participantDesign(selected);
      const parts=[design.repeated?lng('保留全部组织，按患者建模 · 配对 '+design.paired+' 人，重复取样 '+design.repeated+' 人','Participant model · '+design.paired+' paired, '+design.repeated+' repeated, all tissues retained'):
        design.known?lng('未发现重复患者','No repeated participants identified'):lng('无患者编号，按独立样本分析','Independent samples assumed without participant IDs')];
      if(min/total<.1)parts.push(lng('较小组占 '+percent(min,total)+'，统计功效受限','Smaller group '+percent(min,total)+' · low power'));
      if($('method').value!=='limma'&&(total<20||min<5))parts.push(lng('小样本 counts，请谨慎解释。','Small count cohort. Interpret with caution.'));
      if(state.matrix.rows.length<MIN_ORA_BACKGROUND)parts.push(lng('背景不足 '+MIN_ORA_BACKGROUND+' 个基因，跳过 GO / KEGG 富集。','Small background. GO / KEGG skipped.'));
      if(design.repeated)parts.push(design.paired===design.blocks.size?
        lng('LM22 与模块相关采用患者内配对检验','LM22 and module tests use paired contrasts'):
        lng('LM22 与模块相关按患者聚类校正，另报配对结果','LM22 and module tests use patient-clustered inference and a paired subset check'));
      $('researchSummary').textContent+='\n'+parts.join('\n');
    }
    const eligible=[];
    const support=bulkGroupSupport(selected,ref,test);
    const knownSpecies=profile.species==='human';
    if(profile.hasMatrix&&knownSpecies&&(profile.type!=='unknown'||!!state.geoImport))eligible.push('senescence');
    let reason='';
    if(!profile.hasMatrix)reason=lng('先导入一份人类 bulk 表达矩阵，再选定两组。','Import one human bulk matrix and select two groups.');
    else if(!support.canCompare)reason=lng('请设置两个不同的组，每组至少两位独立受试者。','Choose two groups with at least two participants per group.');
    else if(!profile.confirmed&&!profile.autoContrast)reason=lng('请核对下方参照组与比较组，勾选确认后即可运行。','Check the groups below and confirm the comparison.');
    else if(profile.species!=='human'||profile.type==='unknown')reason=lng('请核对人类物种与数据类型。LM22 和网络注释需要人类基因。','Confirm human species and assay for LM22 and network annotations.');
    else{
      eligible.push('network','stability','validation','toxicology');
      if(total<20&&selection!=='toxicology')reason=lng('共 '+total+' 例，未达到 WGCNA 所需的 20 例。运行差异分析等可用步骤，跳过依赖模块的分析。','WGCNA requires 20 samples. Available analyses will run without module-dependent steps.');
      if(selection==='validation'&&!support.canValidate)reason+=lng(' 五折验证至少需 26 份样本，且每组至少 5 位受试者。本次跳过模型验证。',' Five-fold validation omitted. At least 26 samples and five participants per group are required.');
    }
    const recommended=support.canValidate&&total>=60&&min>=15?'validation':total>=30&&min>=5?'stability':'network';
    if(!manualSelection)selection=recommended;
    latest={profile,files,finding:{recommended:support.canCompare?recommended:'',eligible,reason,support}};
    drawProtocol();
  }
  function drawProtocol() {
    if (!latest) return;
    const {profile, finding} = latest;
    $('optionalDemo').hidden=profile.hasMatrix;
    $('rpOptional').hidden=!profile.hasMatrix;
    $('rpOptional').inert=running||checking;
    $('splicingNote').hidden=selection!=='validation';
    const plan = researchProtocols[selection];
    const tox=selection==='toxicology';
    showOptions(profile);
    drawToxOptions(tox,profile,running||checking);
    drawCatalog(finding);
    const available = finding.eligible.includes(selection);
    const importing=bulkNeedsImport(selection);
    $('rpActions').hidden=!profile.hasMatrix&&!tox&&selection!=='senescence';
    $('rpSave').hidden=importing;
    $('rpReview').hidden=$('rpContrast').hidden=!profile.hasMatrix||importing;
    $('rpConfirmGroups').closest('label').hidden=!!profile.autoContrast;
    if(importing){
      for(const field of ['rpDataSettings','rpEvidence','rpRuntime','rpCutoffs'])$(field).hidden=true;
    }
    $('rpConfirmGroups').disabled=running||checking||$('confirmGroups').disabled;
    const pane = $('rpRecommendation');
    const reduced=cohortAlgorithms(plan,profile)<plan.algorithms;
    pane.textContent=finding.reason||(!available?lng('五折训练需要每组至少 5 例，总计至少 26 例。','Five-fold training needs ≥5 per group and ≥26 overall.'):
      reduced?lng('总数少于 40 或任一组少于 10 例，按小样本规则改用三算法。','Small-cohort rule: three ranks for n < 40 or < 10 in either group.'):
      lng('已确认两组，按单队列方案执行。','Two groups confirmed for single-cohort analysis.'));
    if(importing)pane.textContent=lng('分组明确时直接生成图表与双语手稿。若有多个比较方向，将暂停供你核对。','A clear contrast runs automatically. Ambiguous groups require review.');
    else if(tox&&available)pane.textContent=profile.autoContrast?
      lng('已自动识别比较方向，可在运行前修改。','Contrast detected automatically. You can edit it before running.'):
      lng('已确认两组，按受检基因背景检验交集。','Confirmed groups. The overlap test uses measured genes.');
    pane.classList.toggle('needs-data',!available&&profile.hasMatrix&&!importing);
    const panel=$('rpProtocol');
    const list = document.createElement('ol');
    for (const [zh,en,detail] of plan.steps.concat(plan.stars?extraSteps(profile):[])) {
      const item = document.createElement('li');
      const name = document.createElement('strong');
      const text = document.createElement('small');
      name.textContent = lng(zh, en);
      text.textContent = protocolDetail(detail,selection);
      item.append(name, text);
      list.append(item);
    }
    panel.replaceChildren(list);
    const fields=$('stageCutoffs');
    fields.inert=running||checking;
    const cuts=planCuts(selection);
    if(fields.dataset.plan!==selection){
      fields.dataset.plan=selection;
      renderCutFields(fields,Object.keys(cuts),cuts);
    }
    for(const input of fields.querySelectorAll('input')){
      const key=input.dataset.cut;
      input.closest('label').hidden=(extraCutGroup[key]&&!profile.extras[extraCutGroup[key]])||((key==='permutations'||key==='gsvaQ'&&!profile.groupGsva)&&plan.stars<2&&!profile.pathways)||
        (['rho','immP'].includes(key)&&plan.stars<2&&!profile.association);
    }
    const scope=$('rpScope');
    scope.hidden=!profile.hasMatrix||tox||selection==='senescence';
    scope.textContent=[
      lng('筛选网络 Hub，查询 TF 靶向证据和药物互作。','Network hubs, TF evidence and drug interactions.'),
      lng('以分层重采样检查 Hub 表达效应，按中位数分组检验通路，再推断 TF 活性。','Resample expression effects, compare median-split pathways and infer TF activity.'),
      lng('每折重新筛选基因，汇总折外预测。免疫关联使用'+(profile.tumor?profile.affy?'估算肿瘤纯度':'ESTIMATE 混合评分':'样本分组')+'校正。','Repeat selection within each training fold. Evaluate held-out predictions and adjusted immune associations.')
    ][plan.stars-1]||'';
    if(plan.stars===3&&!finding.support.canValidate)scope.textContent=lng('保留表达、通路、免疫和网络分析中满足条件的步骤。','Eligible expression, pathway, immune and network analyses are retained.');
    if(plan.stars===3&&finding.support.canValidate&&Math.min(profile.comparisonN,profile.referenceN)<.2*(profile.referenceN+profile.comparisonN)){
      scope.textContent+=lng(' 两组数量悬殊，请同时查看灵敏度、特异度和校准曲线。',' Class sizes are imbalanced. Review sensitivity, specificity and calibration together.');
    }
    $('rpPathways').closest('label').hidden=plan.stars>=2;
    $('rpAssociation').closest('label').hidden=plan.stars>=2;
    $('rpDrug').closest('label').hidden=tox;
    $('rpEstimate').closest('label').hidden=true;
    $('rpGroupGsva').closest('label').hidden=plan.stars>=2;
    $('rpAffy').closest('label').hidden=profile.type!=='array'||!profile.tumor;
    $('rpScale').disabled=$('method').value!=='limma';
    if($('rpScale').disabled)$('rpScale').value='linear';
    $('rpTumor').closest('label').hidden=tox||selection==='senescence';
    $('rpInventory').hidden=tox||selection==='senescence';
    if(tox||selection==='senescence')for(const key of ['rpPathways','rpGroupGsva','rpAssociation','rpAffy','rpDrug'])$(key).closest('label').hidden=true;
    $('rpCheckPackages').disabled = running || checking;
    $('rpEngine').disabled=running||checking;
    $('rpRun').disabled = running || checking || !available&&!importing;
    $('rpSave').disabled = running || checking || !available;
    $('rpReuse').disabled=running||checking||!profile.hasMatrix;
    $('rpCutoffs').inert = $('rpEvidence').inert = $('rpDataSettings').inert = running || checking;
    drawSenOptions(selection==='senescence',running||checking,importing,available);
  }

  for(const [designId,planId] of [['effect','rpEffect'],['alpha','rpAlpha']]){
    if(!personalWorkspace)$(designId).value=$(planId).value;
    $(designId).addEventListener('change',()=>{
      $(planId).value=$(designId).value;
      drawProtocol();
    });
    $(planId).addEventListener('change',()=>{
      if(running||checking)return;
      $(designId).value=$(planId).value;
      if(state.result)resetResults();
    });
  }
  function commitStageCuts(){
    const cuts=collectCutFields($('stageCutoffs'));
    if(!cuts)return false;
    savedStageCuts.set(selection,cuts);
    return true;
  }
  $('rpConfirmGroups').addEventListener('change',()=>{
    $('confirmGroups').checked=$('rpConfirmGroups').checked;
    $('confirmGroups').dispatchEvent(new Event('change',{bubbles:true}));
  });
  try{$('rpEngine').value=localStorage.getItem('bulk-language')==='python'?'python':'r';}catch{}
  $('rpEngine').addEventListener('change',()=>{
    changeBulkEngine();
    message('rpPackageStatus','');
  });
  section.addEventListener('change',event=>{
    if(running||checking||event.target===$('rpReuse'))return;
    if(event.target.closest('#stageCutoffs')&&!commitStageCuts())return;
    clearPlanOutput();
    refresh();
  });
  $('method').addEventListener('change',()=>{
    $('rpScale').value=$('method').value==='limma'?(state.tcga||state.geoImport?.converted?'log1':'log'):'linear';
    refresh();
  });
  $('language').addEventListener('click',()=>{translate();refreshData();});
  document.addEventListener('workbenchresultsreset',()=>{if(!running)clearPlanOutput();});
  document.addEventListener('workbenchdatachange',()=>queueMicrotask(refreshData));
  document.addEventListener('workbenchcontrastchange',()=>queueMicrotask(refreshData));

  $('rpCheckPackages').onclick=async()=>{
    if(running||checking||$('demo').disabled||!latest)return;
    const id=selection,plan=researchProtocols[id];
    if(!plan)return;
    const panel=$('rpPackageStatus');
    checking=true;drawProtocol();panel.textContent=lng('正在检查计算环境…','Checking dependencies…');
    try{
      const {checkAnalysisPackages}=await analysisEngine();
      const packages=id==='toxicology'?['limma','e1071']:['limma','dynamicTreeCut','e1071'];
      if(id==='senescence'||(id!=='toxicology'&&latest.profile.extras.consensus))packages.push('ConsensusClusterPlus','cluster');
      if($('method').value==='DESeq2')packages.push('DESeq2');
      let reports;
      await action('research','rpPackageStatus',async()=>{reports=await checkAnalysisPackages(packages);});
      if(!reports)return;
      panel.replaceChildren(...reports.map(record=>{
        const row=document.createElement('p');
        row.textContent=record.name+' · '+(record.ready?lng('可加载','Ready')+' · '+record.version:(record.name==='DESeq2'?lng('环境限制','Environment limitation'):lng('加载失败','Load failed'))+' · '+record.error);
        return row;
      }));
    }catch(error){panel.textContent=error.message;}
    finally{checking=false;drawProtocol();}
  };
  $('rpReuse').onchange=async()=>{
    const file=$('rpReuse').files[0];
    if(!file||running||checking)return;
    $('rpReuse').value='';
    const matrix=currentMatrix;
    try{
      if(file.size>500000)throw Error();
      const saved=JSON.parse(await file.text());
      if(matrix!==currentMatrix||running||checking)return;
      const toxExport=saved.protocol==='toxicology'&&/^bulk-2\.\d+\.\d+$/.test(saved.workflow);
      if((!toxExport&&!['bulk-2.0','bulk-2.1','bulk-2.2','bulk-2.3','bulk-2.4','bulk-2.5','bulk-2.6','bulk-2.7','bulk-2.8'].includes(saved.workflow))||typeof saved.protocol!=='string'||!Object.hasOwn(researchProtocols,saved.protocol)||
        !Number.isFinite(saved.alpha)||saved.alpha<.0001||saved.alpha>1||
        !Number.isFinite(saved.effect)||saved.effect<0||!saved.plots||!['samples','mean','off'].includes(saved.ellipse))throw Error();
      const styles=readProtocolStyles(saved.plots);
      const cuts=checkStageCuts(researchProtocols[saved.protocol],saved.cuts);
      if(saved.protocol==='toxicology')await restoreToxSettings(saved.profile);
      $('rpEngine').value=saved.engine==='Python'?'python':'r';
      changeBulkEngine();
      savedStageCuts.set(saved.protocol,cuts);
      delete $('stageCutoffs').dataset.plan;
      // Data, cohort evidence, annotations and credentials must belong to this run.
      resetResults();
      manualSelection=true;
      $('rpLayout').value=['branches','journal'].includes(saved.profile?.layout)?saved.profile.layout:'timeline';
      selectPlan(saved.protocol);
      if(saved.profile?.extras){
        const extras=saved.profile.extras;
        for(const key of Object.keys(optionalStudies))$('use-'+key).checked=extras[key]===true;
        if([...$('focusedPhenotype').options].some(o=>o.value===extras.signature))$('focusedPhenotype').value=extras.signature;
        if(['case','all'].includes(extras.clusterScope))$('clusterScope').value=extras.clusterScope;
        if(['NSCLC','Melanoma','Other'].includes(extras.cancer))$('extraCancer').value=extras.cancer;
      }
      $('rpAlpha').value=$('alpha').value=saved.alpha;
      $('rpEffect').value=$('effect').value=saved.effect;
      $('ellipseMode').value=saved.ellipse;
      $('figureStylePicker').value=saved.cleanFigures===true?'clean':'default';
      state.cleanFigures=saved.cleanFigures===true;
      for(const [key,style] of styles){
        plotSettings.set(key,style);
        syncEditors(key);
      }
      const note=lng('已复用星级、阈值和图表样式。请核对本批数据的分析方法及分组。','Plan, cutoffs and styles restored. Check the method and contrast for this matrix.');
      message('rpReuseStatus',note);
      await refresh();
    }catch{
      message('rpReuseStatus',lng('请使用结果包中有效的 run-settings.json。','Choose a valid run-settings.json from a result archive.'),true);
    }
  };
  $('rpSave').onclick=()=>{
    if(selection==='toxicology'&&!validateToxOptions())return;
    if(!latest?.finding.eligible.includes(selection)||!$('rpAlpha').reportValidity()||!$('rpEffect').reportValidity()||!commitStageCuts())return;
    const {profile}=latest,plan=researchProtocols[selection];
    const tox=selection==='toxicology';
    const data={engine:bulkLanguage(),protocol:plan.name[1],stars:plan.stars,profile:tox?toxSettings(profile):profile,cuts:planCuts(selection),...protocolThresholds(),steps:plan.steps.concat(plan.stars?extraSteps(profile):[]).map(([zh,en,threshold])=>({zh,en,threshold:protocolDetail(threshold,selection)})),
      scope:'Single human bulk cohort. Immune, pathway and regulatory scores are exploratory.',
      status:'Check the execution audit for completed stages.'};
    const link=downloadLink(new File([JSON.stringify(data,null,2)],datasetFilename(bulkLanguage()+'-Research-'+selection+'-protocol.json'),{type:'application/json'}));
    document.body.append(link);link.click();link.remove();setTimeout(()=>URL.revokeObjectURL(link.href),60000);
  };
  $('runLihcExample').onclick=async()=>{
    if(state.matrix||running||checking||$('demo').disabled)return;
    $('runLihcExample').disabled=true;
    message('rpRecommendation',lng('正在载入 TCGA-LIHC 样本…','Loading TCGA-LIHC…'));
    let loaded=false;
    await action('tcgaDemo','rpRecommendation',async()=>{
      await loadBundledTcga('LIHC');
      loaded=true;
    });
    $('runLihcExample').disabled=false;
    if(!loaded||!state.bundledTcga||state.source!=='TCGA-LIHC')return;
    refreshData();
    const profile=latest.profile;
    // The example button explicitly specifies this bundled contrast only.
    if(!profile.tumor||Math.min(profile.referenceN,profile.comparisonN)<2){
      message('researchRunStatus',lng('请核对示例的肿瘤组和参照组。','Check tumor and reference groups.'),true);
      return;
    }
    choices.get('network').button.click();
    $('rpAlpha').value='0.05';
    $('rpEffect').value='1';
    $('confirmGroups').checked=true;
    $('confirmGroups').dispatchEvent(new Event('change',{bubbles:true}));
    $('extraAll').click();
    $('researchRunStatus').scrollIntoView?.({block:'center'});
    await $('rpRun').onclick();
  };
  function trackRun(){
    const started=performance.now();
    const updateTime=()=>{
      const seconds=Math.floor((performance.now()-started)/1000);
      $('rpElapsed').textContent=String(Math.floor(seconds/60)).padStart(2,'0')+':'+String(seconds%60).padStart(2,'0');
    };
    updateTime();
    const timer=setInterval(updateTime,1000);
    $('rpRunning').hidden=$('rpProgressHint').hidden=false;
    $('rpProgress').classList.add('active');
    $('rpRun').setAttribute('aria-busy','true');
    $('rpProgress').scrollIntoView?.({block:'nearest'});
    return ()=>{
      clearInterval(timer);
      $('rpRunning').hidden=$('rpProgressHint').hidden=true;
      $('rpProgress').classList.remove('active');
      $('rpRun').removeAttribute('aria-busy');
    };
  }
  $('rpRun').onclick=async()=>{
    if(running||checking||$('demo').disabled||!latest||!researchProtocols[selection])return;
    refresh();
    const id=selection;
    const sen=id==='senescence';
    if(id==='toxicology'||sen){
      if(!sen&&!validateToxOptions())return;
      const accession=bulkAccession(id);
      if(bulkNeedsImport(id)){
        if(!/^GSE[1-9]\d{0,8}$/.test(accession)&&!tcgaProjectCode(accession)){
          message('researchRunStatus',lng('请输入有效的 GSE 或 TCGA 项目编号，或先导入自己的矩阵。','Enter a valid GSE or TCGA ID, or import a matrix first.'),true);
          bulkSourceField(id).focus();
          return;
        }
        checking=true;
        pendingImport=accession;
        clearPlanOutput();
        drawProtocol();
        const stop=trackRun();
        message('researchRunStatus',lng('正在下载并检查 ','Loading and checking ')+accession+'…');
        try{
          await importBulkAccession(accession);
        }catch(error){
          message('researchRunStatus',accession+' · '+error.message,true);
          return;
        }finally{
          stop();
          checking=false;
          refreshData();
          pendingImport='';
        }
        if(!latest.finding.eligible.includes(id)){
          message('researchRunStatus',$('rpRecommendation').textContent,true);
          $('rpRecommendation').scrollIntoView({block:'center'});
          return;
        }
      }
    }
    const {profile,files}=latest;
    if(!latest.finding.eligible.includes(id))return;
    if(!sen&&id!=='toxicology'&&profile.tumor&&/\b(normal|healthy|control)\b|正常|健康|对照/i.test($('case').value)){
      message('researchRunStatus',lng('比较组名称提示正常或对照。请核对方向与肿瘤组织选项。','The comparison group appears to be a control. Check direction and tumor status.'),true);
      return;
    }
    if(!sen&&(!$('rpAlpha').reportValidity()||!$('rpEffect').reportValidity()||!commitStageCuts()))return;
    manualSelection=true;
    running=true;drawProtocol();
    if(!$('galleryView').hidden)selectView('charts');
    clearPlanOutput();
    message('researchRunStatus',sen?lng('正在核对随访与基因覆盖…','Checking follow-up and gene coverage…'):lng('正在运行差异分析…','Running differential expression…'));
    const finishProgress=trackRun();
    const controls=['data','design','language','outputNav','results','figureStylePicker'].map($).filter(Boolean);
    const previous=controls.map(element=>element.inert);
    controls.forEach(element=>element.inert=true);
    try{await new Promise(resolve=>setTimeout(resolve,30));await action('research','researchRunStatus',()=>withBulkEngine(id,()=>runResearchProtocol(id,profile,files)));}
    finally{
      finishProgress();
      controls.forEach((element,i)=>element.inert=previous[i]);
      running=false;
      refreshData();
      if(state.planExport?.previews.length)goToView('gallery');
    }
  };
  translate();
  refreshData();
}

installResearchPlanner();
