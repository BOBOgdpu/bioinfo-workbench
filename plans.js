'use strict';

const planDefinitions={
  '2A':{title:['组合诊断与药物互作','Diagnostic model and drug interactions'],network:400,split:true,degree:20,diagnostic:true,drugs:true,
    pending:['pRRophetic drug sensitivity (requires a trained drug-response reference)']},
  '2B':{title:['WGCNA 与生存风险','WGCNA and survival risk'],split:true,wgcna:true,survival:true},
  '2C':{title:['热点基因与分型','Gene set and subtype discovery'],network:400,degree:10,hot:true,cluster:true,
    pending:['Subtype ssGSEA and survival','Subtype-specific hub ROC']},
  '5A':{title:['预后、免疫与药物','Prognosis, immune and drug evidence'],network:700,sensitivity:true,split:true,top:10,algorithms:3,drugs:true,survival:true,immune:true,validateCox:true,therapy:true,
    pending:['TIDE score computation and GDSC IC50 prediction require external scores']},
  '5B':{title:['网络与多组学验证','Network and multi-omics evidence'],network:700,sensitivity:true,top:10,algorithms:3,omics:true},
  '5C':{title:['通路、免疫与调控','Pathway, immune and regulation'],network:400,degree:10,hot:true,pathways:true,tf:true,immune:true,
    pending:['ceRNA multi-database consensus']},
  '8A':{title:['多算法与治疗响应','Feature consensus and treatment response'],network:700,split:true,top:20,algorithms:6,drugs:true,five:true,therapy:true,cmap:true,
    pending:['CMap query, de novo docking, TIDE and GDSC IC50 prediction require external results']},
  '8B':{title:['外部队列、多组学与遗传证据','External, multi-omics and genetic evidence'],network:700,split:true,top:20,algorithms:3,omics:true,external:true,tf:true,
    pending:['ceRNA database consensus','eQTL MR and final multievidence hub selection']},
  '8C':{title:['网络、药物与免疫','Network, drugs and immune context'],network:700,top:10,algorithms:3,hot:true,external:true,wgcna:true,
    pending:['External ROC/KM, CMap/L1000FWD and docking','Immune deconvolution and hub–immune correlations']}
};

function planGeneList(text){
  return [...new Set(text.toUpperCase().split(/[\s,，、;；]+/).filter(Boolean))];
}

function planSplit(samples,reference,comparison,eligible){
  let seed=2026;
  const train=new Set(),test=[];
  for(const name of [reference,comparison]){
    const indices=samples.flatMap((sample,i)=>sample.group===name&&(!eligible||eligible(i))?[i]:[]);
    if(indices.length<10)throw Error('Each group needs at least 10 samples for a stratified holdout and 5-fold LASSO.');
    for(let i=indices.length-1;i>0;i--){
      seed=(Math.imul(seed,1664525)+1013904223)>>>0;
      const j=Math.floor(seed/2**32*(i+1));
      [indices[i],indices[j]]=[indices[j],indices[i]];
    }
    const n=Math.max(3,Math.round(indices.length*.3));
    indices.slice(n).forEach(i=>train.add(i));
    test.push(...indices.slice(0,n));
  }
  return {train,test};
}

function planCanvas(title,subtitle){
  const canvas=document.createElement('canvas');
  canvas.width=1440;canvas.height=1440;
  canvas.setAttribute('aria-label',title);
  return {canvas,ctx:frame(canvas,title,subtitle)};
}

function planChart(title,subtitle,series,xLabel,yLabel,yMin=0,yMax=1){
  const {canvas,ctx}=planCanvas(title,subtitle);
  const x=v=>170+1050*v,y=v=>1170-960*(v-yMin)/(yMax-yMin);
  ctx.font='27px Arial';
  for(let i=0;i<=5;i++){
    const a=i/5,v=yMin+(yMax-yMin)*a;
    ctx.strokeStyle='#e3ebf0';ctx.lineWidth=1.6;ctx.beginPath();
    ctx.moveTo(x(a),1170);ctx.lineTo(x(a),1179);
    ctx.moveTo(170,y(v));ctx.lineTo(1220,y(v));ctx.stroke();
    ctx.fillStyle='#324a61';ctx.textAlign='center';ctx.fillText(a.toFixed(1),x(a),1205);
    ctx.textAlign='right';ctx.fillText(scatterTick(v,yMax-yMin),151,y(v)+8,88);
  }
  ctx.strokeStyle='#243546';ctx.lineWidth=2.3;ctx.beginPath();
  ctx.moveTo(170,210);ctx.lineTo(170,1170);ctx.lineTo(1220,1170);ctx.stroke();
  ctx.textAlign='left';
  ctx.save();
  ctx.beginPath();
  ctx.rect(164,204,1062,972);
  ctx.clip();
  const palette=['#276b9a','#c95743','#11776e','#70569d','#986514','#45747b','#627b8c'];
  series.forEach(({label,points},i)=>{
    ctx.strokeStyle=ctx.fillStyle=palette[i%palette.length];ctx.lineWidth=i===0?7:4;
    ctx.setLineDash(i===1?[14,9]:i===2?[5,7]:[]);
    ctx.beginPath();points.forEach(([a,b],j)=>j?ctx.lineTo(x(a),y(b)):ctx.moveTo(x(a),y(b)));ctx.stroke();
    ctx.setLineDash([]);
    for(const [a,b] of points.length<=6&&i===0?points:[]){
      ctx.beginPath();ctx.arc(x(a),y(b),8,0,Math.PI*2);ctx.fill();
    }
  });
  ctx.restore();
  const columns=Math.min(3,series.length);
  const slot=1230/columns;
  series.forEach(({label},i)=>{
    const left=122+(i%columns)*slot,base=1292+Math.floor(i/columns)*39;
    ctx.strokeStyle=palette[i%palette.length];ctx.lineWidth=5;
    ctx.setLineDash(i===1?[14,9]:i===2?[5,7]:[]);
    ctx.beginPath();ctx.moveTo(left,base);ctx.lineTo(left+49,base);ctx.stroke();
    ctx.setLineDash([]);ctx.fillStyle='#243546';
    ctx.fillText(label,left+64,base+8,slot-82);
  });
  ctx.fillStyle='#153653';ctx.font='31px Arial';ctx.textAlign='center';ctx.fillText(xLabel,695,1250);
  ctx.save();ctx.translate(45,690);ctx.rotate(-Math.PI/2);ctx.fillText(yLabel,0,0);ctx.restore();
  return canvas;
}

async function planFitDiagnosis(r,split,hubs,outputs){
  const indices=[...r.indices,...split.test];
  const genes=planExpression(r,indices,hubs);
  const complete=indices.map((id,i)=>[state.samples[id].id,Number(state.samples[id].group===r.test),split.train.has(id)?'train':'validation',...genes.map(g=>g.values[i])])
    .filter(row=>row.slice(3).every(Number.isFinite));
  if([0,1].some(label=>!complete.some(row=>row[1]===label&&row[2]==='validation')))throw Error('Both holdout groups need complete measurements.');
  const rows=[['sample','label','split',...genes.map(g=>g.name)],...complete];
  const {planDiagnostic}=await analysisEngine();
  const [scoresText,coefText,meta]=await planDiagnostic(asTsv(rows));
  const scores=cells(scoresText),header=scores.shift(),coef=cells(coefText);
  const names=header.slice(3);
  const groups=['train','validation'];
  const metrics=[['model','train_apparent_auc','heldout_auc']];
  const curves=groups.map(group=>{
    const subset=scores.filter(row=>row[2]===group),y=subset.map(row=>Number(row[1]));
    return names.map((name,j)=>{
      const result=rocStats(subset.map(row=>Number(row[j+3])),y);
      return {auc:result.values[0],label:name+' AUC '+result.values[0].toFixed(3),points:result.points};
    });
  });
  names.forEach((name,j)=>metrics.push([name,curves[0][j].auc,curves[1][j].auc]));
  outputs.tsv('diagnostic-coefficients',coef);
  outputs.tsv('diagnostic-predictions',[header,...scores]);
  outputs.tsv('diagnostic-AUC',metrics);
  const validation=scores.filter(row=>row[2]==='validation').map(row=>[Number(row[3]),Number(row[1])]).sort((a,b)=>a[0]-b[0]);
  const bins=Math.min(5,Math.floor(validation.length/3));
  const calibration=Array.from({length:bins},(_,i)=>{
    const rows=validation.slice(Math.floor(i*validation.length/bins),Math.floor((i+1)*validation.length/bins));
    return [avg(rows.map(row=>row[0])),avg(rows.map(row=>row[1])),rows.length];
  });
  const dca=Array.from({length:19},(_,i)=>{
    const p=(i+1)/20,w=p/(1-p),n=validation.length;
    return [p,validation.filter(([v,y])=>v>=p&&y===1).length/n-w*validation.filter(([v,y])=>v>=p&&y===0).length/n,
      validation.filter(([,y])=>y===1).length/n-w*validation.filter(([,y])=>y===0).length/n,0];
  });
  const brier=avg(validation.map(([p,y])=>(p-y)**2));
  outputs.tsv('diagnostic-calibration',[['mean_prediction','observed_fraction','n'],...calibration]);
  outputs.tsv('diagnostic-DCA',[['probability_threshold','model_net_benefit','treat_all','treat_none'],...dca]);
  for(const [i,name] of groups.entries())await outputs.figure(planChart('ROC · '+name,i?'Internal holdout':'Apparent performance',curves[i],'False positive rate','True positive rate'),'ROC-'+name,'ROC for combined and individual gene scores, '+name+'.');
  await outputs.figure(planChart('Calibration','Internal holdout · grouped probabilities',[{label:'Grouped observations',points:calibration},{label:'Ideal',points:[[0,0],[1,1]]}],'Mean predicted probability','Observed fraction'),'calibration','Grouped calibration on the internal holdout.');
  const labels=['Model','Treat all','Treat none'];
  await outputs.figure(planChart('Decision curve','Internal holdout · cohort prevalence',labels.map((label,j)=>({label,points:dca.map(row=>[row[0],row[j+1]])})),'Threshold probability','Net benefit',Math.min(-.05,...dca.map(r=>Math.min(...r.slice(1)))),Math.max(.05,...dca.map(r=>Math.max(...r.slice(1))))),'DCA','Decision curve for the internal holdout.');
  const [lambda,value,version]=meta.split('\n'),selected=coef.slice(1).map(row=>row[0]).filter(gene=>gene!=='Intercept');
  outputs.notes.push({references:['glmnet','dca'],
    methods:`Plan 2A used a 70:30 outcome-stratified split (seed 2026) before expression testing and STRING screening. Expression was normalized sample-wise where applicable and scaled using the training partition. Five-fold stratified binomial cv.glmnet ${version} used ${lambda} (${value}); up to five nonzero coefficients were retained by absolute standardized coefficient, then refit with multivariable logistic regression on training samples. The test set was used only for evaluation. Single-gene directions were set using training means. Calibration and decision curves used the internal holdout.`,
    results:`The combined model used ${selected.join(', ')}. Apparent training AUC was ${curves[0][0].auc.toFixed(3)} and internal holdout AUC was ${curves[1][0].auc.toFixed(3)} (n=${validation.length}, Brier score ${brier.toFixed(3)}). These exploratory estimates require independent validation; the internal cohort prevalence was used for decision curves.`});
  return selected;
}

async function planDgidb(hubs,file,outputs){
  if(!hubs.length)throw Error('No hub genes are available for DGIdb.');
  const rows=[];
  let source,sourceDay;
  if(file){
    const table=cells(await file.text()),headers=table.shift().map(x=>x.toLowerCase());
    const ix=key=>headers.indexOf(key);
    if(ix('gene_name')<0||ix('drug_name')<0)throw Error('Expected the DGIdb interactions TSV with gene_name and drug_name.');
    for(const row of table){
      const gene=row[ix('gene_name')]?.toUpperCase(),drug=row[ix('drug_name')];
      if(hubs.includes(gene)&&drug)rows.push([gene,drug,row[ix('interaction_type')]||'',row[ix('interaction_source_db_name')]||'',row[ix('pmids')]||'',row[ix('interaction_score')]||'']);
    }
    source='User-supplied DGIdb interaction export: '+file.name;
  }else{
    const snapshot=await response('plan-dgidb.json').then(res=>res.json()).catch(()=>null);
    let nodes;
    if(snapshot&&hubs.every(gene=>snapshot.genes.includes(gene))){
      source='DGIdb GraphQL records';
      const responseDays=new Set(hubs.map(gene=>sourceDate(snapshot.responseSaved?.[gene])));
      sourceDay=responseDays.size===1?[...responseDays][0]:null;
      nodes=snapshot.records.filter(row=>hubs.includes(row.name));
    }else{
      source='DGIdb human interaction export';
      sourceDay=snapshot?.exportRetrieved;
      const catalog=cells(await response('dgidb-human.tsv.gz').then(unzip));
      for(const row of catalog)if(hubs.includes(row[0]))rows.push(row);
      nodes=[];
    }
    for(const node of nodes)for(const item of node.interactions||[]){
      if(item.drug?.name)rows.push([node.name,item.drug.name,(item.interactionTypes||[]).map(v=>v.type).join(';'),(item.sources||[]).map(v=>v.sourceDbName).join(';'),(item.publications||[]).map(v=>v.pmid).join(';'),item.interactionScore??'']);
    }
  }
  if(rows.length){
    const unique=hubs.map(gene=>({label:gene,value:new Set(rows.filter(row=>row[0]===gene).map(row=>row[1])).size}));
    const plot=effectPlot('Reported drug interactions','DGIdb   ·   unique drug names by hub gene',unique,'Number of drugs',true);
    await outputs.figure(plot,'DGIdb','Distinct drugs linked to each hub in DGIdb. Database links do not establish therapeutic efficacy.');
  }
  outputs.drugSummary='DGIdb returned '+rows.length+' interaction records for '+new Set(rows.map(row=>row[0])).size+' of '+hubs.length+' hubs.';
  outputs.drugs=rows;
  outputs.drugSource=source;
  outputs.resources?.('DGIdb',source,sourceDay);
  outputs.tsv('DGIdb-hub-drug-interactions',[['gene','drug','interaction_type','evidence_source','PMID','interaction_score'],...rows]);
  outputs.notes.push({references:['dgidb'],methods:`${file?'The supplied DGIdb interaction table':'DGIdb'} was queried for nominated hub genes. Drug names, reported interaction types, sources and available PMIDs were retained.`,results:`DGIdb returned ${rows.length} interaction records for ${new Set(rows.map(row=>row[0])).size} of ${hubs.length} genes. These associations provide hypotheses for experimental review.`});
  return rows.length;
}

async function planOmics(r,hubs,files,outputs,publicCnv=false){
  const {omicsQ,cnv,meth}=outputs.cuts||{omicsQ:.05,cnv:.2,meth:.3};
  if(!hubs.length)throw Error('No network candidates are available for multi-omics.');
  const report=[['modality','gene','n','spearman_rho','p','padj','altered_n','altered_fraction','directional_support']];
  const expression=planExpression(r,r.indices,hubs);
  const expr=new Map(expression.map(row=>[row.name,new Map(r.indices.map((id,j)=>[state.samples[id].id,row.values[j]]))]));
  const {model3Spearman}=await analysisEngine();
  const support=new Map();
  for(const [modality,file] of Object.entries(files)){
    if(!file)continue;
    const rows=cells(await file.text());
    if(rows.shift()?.map(v=>v.trim().toLowerCase()).join('\t')!=='sample\tgene\tvalue')throw Error(modality+': expected header sample, gene, value.');
    const seen=new Set(),matched=new Map(hubs.map(gene=>[gene,[]]));
    for(const [id,symbol,value] of rows){
      const gene=symbol?.toUpperCase(),measurement=Number(value);
      if(!matched.has(gene)||!id||id.includes('\r')||!value?.trim()||!Number.isFinite(measurement))continue;
      if(modality==='mutation'&&![0,1].includes(measurement))throw Error('Mutation value must be 0 (assayed, no mutation) or 1.');
      const key=id+'\t'+gene;
      if(seen.has(key))throw Error(modality+': repeated sample–gene pair '+key);
      seen.add(key);
      const x=expr.get(gene)?.get(id);
      if(Number.isFinite(x))matched.get(gene).push([x,measurement]);
    }
    const items=[...matched].map(([gene,pairs])=>({gene,pairs}));
    const test=modality==='mutation'?[]:items.filter(({pairs})=>pairs.length>=5&&[0,1].every(i=>new Set(pairs.map(p=>p[i])).size>1));
    const stats=await model3Spearman(test.map(({pairs})=>[pairs.map(p=>p[0]),pairs.map(p=>p[1])]));
    const scored=adjust(test.map((item,i)=>({...item,rho:stats[i][0],p:stats[i][1]})).filter(x=>Number.isFinite(x.rho)&&Number.isFinite(x.p)));
    const byName=new Map(scored.map(v=>[v.gene,v]));
    for(const {gene,pairs} of items){
      const n=pairs.length,s=byName.get(gene);
      const altered=modality==='mutation'?pairs.filter(p=>p[1]===1).length:modality==='cnv'?pairs.filter(p=>p[1]>=.25).length:'';
      const pass=Boolean(s&&s.q<omicsQ&&(modality==='cnv'?s.rho>cnv:s.rho< -meth));
      const kinds=support.get(gene)||[];
      if(pass)support.set(gene,[...kinds,modality]);
      report.push([modality,gene,n,s?.rho??'',s?.p??'',s?.q??'',altered,n&&altered!==''?altered/n:'',pass?'yes':'']);
    }
    const source=publicCnv&&modality==='cnv'?'Paired SNP6 log2 copy-number ratios were obtained from the '+state.source+' PanCancer Atlas via cBioPortal. Primary tumor barcodes were linked on TCGA participant and sample type.':'The '+modality+' data were provided by the user ('+file.name+').';
    outputs.notes.push({methods:source+` Samples were matched by exact identifier among the expression cohort used for analysis, with a separate complete-pair count for each gene. ${modality==='mutation'?'Mutation frequency was the fraction of assayed matched samples explicitly coded as mutated.':'Two-sided Spearman tests (minimum five complete pairs) used BH adjustment within modality. CNV gains used log2 ratio ≥ 0.25 as a descriptive reference.'}`,
      results:`The ${modality} input matched ${items.filter(v=>v.pairs.length).length} genes, with ${scored.length} estimable correlations.`});
  }
  if(report.length===1)throw Error('Supply at least one paired CNV, methylation or mutation TSV.');
  outputs.tsv('hub-multi-omics',report);
  const associations=report.slice(1).filter(row=>Number.isFinite(row[3])).sort((a,b)=>a[4]-b[4]);
  if(associations.length){
    const plot=effectPlot('Paired molecular evidence','Expression association   /   * expected direction and magnitude, BH-adjusted P < '+omicsQ,
      associations.map(([type,gene,n,value,,,,,support])=>({label:type.toUpperCase()+'   ·   '+gene+'   (n = '+n+')',value,pass:support==='yes'})),'Spearman correlation');
    await outputs.figure(plot,'matched-omics','Spearman correlations in complete sample pairs. Asterisks indicate directional support after BH adjustment.');
    const [type,gene,n,rho,,q]=associations[0];
    outputs.notes.push({results:'The strongest nominal association involved '+gene+' and '+type.toUpperCase()+' (n = '+n+', Spearman rho = '+rho.toFixed(3)+', adjusted P = '+q.toPrecision(3)+').'});
  }else throw Error('No CNV or methylation comparison had five complete pairs with nonconstant measurements.');
  outputs.notes.push({methods:'Directional support required BH-adjusted P < '+omicsQ+' and either CNV rho > '+cnv+' or methylation rho < −'+meth+'.'});
  const shortlist=[...support].sort((a,b)=>b[1].length-a[1].length||hubs.indexOf(a[0])-hubs.indexOf(b[0])).slice(0,3);
  outputs.tsv('multi-omics-supported-hubs',[['gene','support'],...shortlist.map(([gene,kinds])=>[gene,kinds.join(';')])]);
  outputs.notes.push({results:`Directional multi-omics support (BH adjusted P < ${omicsQ}, CNV rho > ${cnv} or methylation rho < −${meth}) was found for ${support.size} candidates. Priority genes were ${shortlist.map(([gene])=>gene).join(', ')||'none'}; mutation frequencies were reported descriptively.`});
  return shortlist.map(([gene])=>gene);
}

async function planTf(r,hubs,outputs){
  const genes=advancedGenes(r),byGene=new Map(genes.map(row=>[row.gene,row]));
  const selected=new Map(hubs.filter(g=>byGene.has(g)).map((g,rank)=>[g,{...byGene.get(g),rank}]));
  if(!selected.size)throw Error('No expression-mapped hub genes are available for TF–Hub analysis.');
  const gmt=await response('trrust-enrichr.gmt').then(res=>res.text());
  const sourceRows=new Map();
  gmt.split(/\r?\n/).forEach((line,i)=>{
    const [set,,...targets]=line.split('\t');
    if(set.endsWith(' human'))for(const gene of targets)sourceRows.set(set.slice(0,-6)+'|'+gene,i+1);
  });
  const defs=advancedGmt(gmt).filter(([name])=>name.endsWith(' human')).map(([name,set])=>[name.slice(0,-6),set]);
  const text=defs.map(([name,set])=>[name,'TRRUST',...set].join('\t')).join('\n');
  const input=genes.map(row=>({gene:row.gene,call:selected.has(row.gene)?'up':''}));
  const ora=await bulkOra(input,text,'up');
  const tables=[['TF','hub_overlap','p','padj','targets'],...ora.terms.map(x=>[x.name,x.overlap.length,x.p,x.q,x.overlap.join(';')])];
  outputs.tsv('TRRUST-hub-enrichment',tables);
  const ranked=ora.terms.filter(row=>row.overlap.length).map(row=>[row.name,new Set(row.overlap)]);
  // The gene sets define enrichment. The original TRRUST table supplies evidence per edge.
  const source='https://www.grnpedia.org/trrust/data/trrust_rawdata.human.tsv';
  const links=await regulatoryEvidence(selected);
  const edges=[],evidence=[];
  for(const [tf,targets] of ranked)for(const gene of targets){
    const key=tf+'|'+gene,refs=links.get(key);
    const mode=regulatoryMode(refs);
    edges.push([tf,gene,mode,selected.get(gene).call,sourceRows.get(key)]);
    for(const ref of refs||[{}]){
      evidence.push([tf,gene,ref.mode||'No exact symbol match',ref.pmids||'',mode,source,
        'Computational prediction. Literature annotation alone cannot establish direct regulation in the analyzed samples.']);
    }
  }
  outputs.tsv('TRRUST-directed-links',[['TF','Hub','display_mode','hub_expression','Enrichr_source_line'],...edges]);
  outputs.tsv('TRRUST-evidence',[['TF','Hub','original_mode','PMID','display_mode','original_database','evidence_boundary'],...evidence]);
  const unknown=edges.filter(row=>row[2]==='direction unannotated').length;
  const unknownNote=' Direction was unannotated or unresolved for '+unknown+' of '+edges.length+' matched pairs. The supplementary evidence table preserves individual modes and PMIDs.';
  const enriched=ora.terms.filter(term=>term.q<.05).length;
  outputs.trrustSummary='TRRUST annotated '+edges.length+' TF–hub links and '+enriched+' TF target sets met BH-adjusted P < 0.05.';
  if(edges.length){
    const {canvas}=planCanvas('TF–Hub network','Computational prediction');
    drawTfNetwork(ranked,selected,edges.length,links,canvas,true,outputs.cuts?.tf);
    await outputs.figure(canvas,'TRRUST-network',regulatoryCaption+' Higher and lower target expression compare '+r.test+' with '+r.ref+'.'+unknownNote);
  }
  outputs.notes.push({references:['tf'],methods:'Human TRRUST transcription-factor target sets were evaluated for enrichment in the expression-mapped hub list against tested gene symbols. One-sided hypergeometric tests were BH-adjusted across TF sets. TF→Hub assignments were treated as computational predictions. We matched exact TF and target symbols to the human TRRUST v2 table for reported modes and literature identifiers.',
    results:`TRRUST returned ${edges.length} TF–hub annotations, with ${ora.terms.filter(term=>term.q<.05).length} TF target sets below adjusted P 0.05.`+(edges.length?'':' No link was detected under the prespecified criteria. Limited coverage and power constrain interpretation.')});
  return edges.length;
}

async function planPathways(r,outputs){
  const entries=advancedGenes(r);
  const index=new Map(state.matrix.rows.map(row=>[row.id,row.values]));
  const totals=r.method==='limma'?null:sampleTotals(r.indices);
  const expression=entries.map(row=>[row.gene,...normalizedValues(index.get(row.id),r.indices,totals)])
    .filter(row=>row.slice(1).every(Number.isFinite)&&new Set(row.slice(1)).size>1);
  const background=new Set(expression.map(row=>row[0]));
  const pathways=[];
  for(const [name,file] of [['Hallmark','hallmark.gmt'],['KEGG','KEGG_2021_Human.gmt']]){
    const source=await response(file).then(res=>res.text());
    for(const [title,genes] of advancedGmt(source)){
      const members=[...genes].filter(g=>background.has(g));
      if(members.length>=10&&members.length<=500)pathways.push(...members.map(gene=>[name+'::'+title,gene]));
    }
  }
  if(!pathways.length)throw Error('No Hallmark or KEGG pathways passed gene coverage.');
  const {fitModel2Pathways}=await analysisEngine();
  const [scores,stats,meta]=await fitModel2Pathways(asTsv([['gene',...r.indices.map(i=>state.samples[i].id)],...expression]),r.indices.map((_,i)=>Number(i>=r.nA)),asTsv(pathways));
  const result=cells(stats).slice(1).map(([name,delta,p,q])=>[name,+delta,+p,+q]).sort((a,b)=>a[3]-b[3]);
  outputs.tsv('GSVA-scores',cells(scores));
  outputs.tsv('GSVA-limma', [['pathway','difference','p','padj'],...result]);
  const {canvas,ctx}=planCanvas('Hallmark + KEGG GSVA','Leading pathways by adjusted P · limma');
  const leading=result.slice(0,13),max=Math.max(.001,...leading.map(row=>Math.abs(row[1])));
  for(const [i,[name,delta]] of leading.entries()){
    const y=225+i*80,w=310*delta/max;
    ctx.fillStyle='#153653';ctx.fillText(name,55,y+25,510);
    ctx.fillStyle=delta>=0?'#ab597e':'#4379a8';ctx.fillRect(945+Math.min(0,w),y,Math.max(3,Math.abs(w)),34);
  }
  await outputs.figure(canvas,'GSVA-limma','GSVA activity contrast by limma for the leading pathways.');
  const [gsva,limma]=meta.split('\n');
  outputs.notes.push({references:['gsva','limma'],methods:`GSVA ${gsva} used direct empirical CDFs and gene sets with 10–500 matched genes from Hallmark and KEGG. Contrasts were fit by limma ${limma} with BH adjustment across both libraries.`,
    results:`Of ${result.length} pathways, ${result.filter(row=>row[3]<.05).length} met adjusted P < 0.05.`});
}

async function planDirections(r,hubs,file,outputs){
  if(!file)throw Error('Provide an independent external cohort direction TSV.');
  if(!hubs.length)throw Error('No hub genes are available for external direction checks.');
  const rows=cells(await file.text());
  if(rows.shift()?.map(x=>x.toLowerCase()).join('\t')!=='gene\tlog2fc\tpadj')throw Error('External data require gene, log2fc and padj columns with the same contrast direction.');
  const train=new Map(advancedGenes(r).map(row=>[row.gene,row.fc]));
  const seen=new Set(),out=[];
  for(const [symbol,fc,q] of rows){
    const gene=symbol?.toUpperCase();
    if(!hubs.includes(gene))continue;
    if(seen.has(gene))throw Error('Duplicate external result for '+gene);
    seen.add(gene);
    if(!fc?.trim()||!q?.trim()||!Number.isFinite(+fc)||!(+q>=0&&+q<=1)||!Number.isFinite(train.get(gene)))continue;
    out.push([gene,train.get(gene),Number(fc),Number(q),Number(fc)!==0&&Math.sign(train.get(gene))===Math.sign(Number(fc))?'yes':'no']);
  }
  outputs.tsv('external-hub-direction',[['gene','discovery_log2fc','external_log2fc','external_padj','direction_concordant'],...out]);
  outputs.notes.push({methods:`External direction was checked against user-supplied differential estimates (${file.name}), for a user-confirmed matching contrast orientation.`,results:`${out.filter(row=>row[4]==='yes').length} of ${out.length} matched candidates were directionally concordant with the discovery cohort; ${out.filter(row=>row[4]==='yes'&&row[3]<.05).length} were concordant and had external adjusted P < 0.05.`});
}

function installPlans(){
  const section=document.createElement('section');
  section.id='analysisPlans';
  section.className='plan-panel';
  section.innerHTML=`
    <h2 id="plansTitle"></h2>
    <p id="plansLead"></p>
    <div id="planButtons"></div>
    <div id="planDetails" hidden>
      <h3 id="planSelected"></h3>
      <p id="planScope"></p><ul id="planReadiness" aria-live="polite"></ul>
      <details id="planData"><summary id="planDataCaption"></summary>
        <label id="planGeoTimeLabel"><span></span><select id="planGeoTime"></select></label>
        <label id="planGeoStatusLabel"><span></span><select id="planGeoStatus"></select></label>
        <label id="planTcgaOsLabel"><input id="planTcgaOs" type="checkbox" checked> <span></span></label>
        <label id="planXgbLabel"><span></span><input id="planXgb" type="file" accept=".tsv,.txt"></label>
        <label id="planStringLimitLabel"><span></span><input id="planStringLimit" type="number" min="3" max="1000" step="1" value="250"></label>
        <label id="planStringFileLabel"><span></span><input id="planStringFile" type="file" accept=".tsv,.txt,.gz"></label>
        <label id="planExtMatrixLabel"><span></span><input id="planExtMatrix" type="file" accept=".tsv,.txt"></label>
        <label id="planExtSurvivalLabel"><span></span><input id="planExtSurvival" type="file" accept=".tsv,.txt"></label>
        <label id="planExtBinaryLabel"><span></span><input id="planExtBinary" type="file" accept=".tsv,.txt"></label>
        <label id="planResponseLabel"><span></span><input id="planResponse" type="file" accept=".tsv,.txt"></label>
        <label id="planTideLabel"><span></span><input id="planTide" type="file" accept=".tsv,.txt"></label>
        <label id="planGdscLabel"><span></span><input id="planGdsc" type="file" accept=".tsv,.txt"></label>
        <label id="planCmapLabel"><span></span><input id="planCmap" type="file" accept=".tsv,.txt"></label>
        <label id="planDockLabel"><span></span><input id="planDock" type="file" accept=".tsv,.txt"></label>
        <label id="planHotLabel"><span></span><textarea rows="3" id="planHot" placeholder="TP53, CDKN1A"></textarea></label>
        <label id="planSurvivalLabel"><span></span><input id="planSurvival" type="file" accept=".tsv,.txt"></label>
        <label id="planTimeLabel"><span></span><input id="planTime" type="number" min="0.01" step="any" value="365"></label>
        <label id="planDgidbLabel"><span></span><input id="planDgidb" type="file" accept=".tsv,.txt"></label>
        <label id="planExternalLabel"><span></span><input id="planExternal" type="file" accept=".tsv,.txt"></label>
        <label id="planCnvLabel"><span></span><input id="planCnv" type="file" accept=".tsv,.txt"></label>
        <label id="planMethLabel"><span></span><input id="planMeth" type="file" accept=".tsv,.txt"></label>
        <label id="planMutationLabel"><span></span><input id="planMutation" type="file" accept=".tsv,.txt"></label>
      </details>
      <button id="runSelectedPlan" type="button"></button>
    </div>
    <p id="planStatus" role="status"></p><ol id="planLog"></ol>
    <div id="planDownload" class="file-ready"></div>
  `;
  $('model1').after(section);
  let current='';
  const labels={
    planGeoTimeLabel:['已有样本注释：生存时间字段','Imported metadata: survival time field'],
    planGeoStatusLabel:['已有样本注释：事件字段（0/1 或 Alive/Dead）','Imported metadata: event field (0/1 or Alive/Dead)'],
    planTcgaOsLabel:['TCGA：从 NCI GDC 补齐原发肿瘤样本的总生存（天）','TCGA: retrieve primary tumor overall survival in days from NCI GDC'],
    planXgbLabel:['XGBoost 本地训练排名（可选：gene / gain，须对应导出的训练特征）','Optional local XGBoost ranks: gene / gain from the exported training features'],
    planStringLimitLabel:['STRING 在线候选上限（按训练 DEG 的 FDR 排序）','Online STRING candidate limit, ordered by DEG FDR'],
    planStringFileLabel:['完整 STRING 边表（可选，gene symbol 两端和 score，不受在线上限）','Complete STRING edge TSV (optional, gene symbols and score, bypasses online limit)'],
    planExtMatrixLabel:['独立队列表达矩阵（基因符号与训练一致，单位和预处理一致）','Independent expression matrix (same symbols, scale and preprocessing as discovery)'],
    planExtSurvivalLabel:['独立队列生存 TSV：sample / time / status（时间单位同训练）','Independent survival TSV: sample / time / status (same time unit)'],
    planExtBinaryLabel:['独立队列结局 TSV：sample / status（0 参照，1 比较）','Independent outcome TSV: sample / status (0 reference, 1 comparison)'],
    planResponseLabel:['独立治疗响应/耐药结果：sample / feature / value（0/1）','Independent response/resistance: sample / feature / value (0/1)'],
    planTideLabel:['已计算 TIDE 结果：sample / feature / value','Precomputed TIDE: sample / feature / value'],
    planGdscLabel:['已匹配的 GDSC 衍生 IC50：sample / feature（药物）/ value','Matched GDSC-derived IC50: sample / feature (drug) / value'],
    planCmapLabel:['CMap/L1000FWD 结果：drug / connectivity / p / cell_line','CMap/L1000FWD results: drug / connectivity / p / cell_line'],
    planDockLabel:['对接结果：drug / target / energy（kcal/mol）/ method','External docking results: drug / target / energy (kcal/mol) / method'],
    planHotLabel:['热点人类基因符号（逗号、空格或换行分隔）','Prior gene symbols (comma, space or newline separated)'],
    planSurvivalLabel:['生存 TSV：sample / time / status（0 删失，1 事件）','Survival TSV: sample / time / status (0 censored, 1 event)'],
    planTimeLabel:['时间 ROC 评价时间（与 time 同单位）','Time-dependent ROC horizon (same unit as time)'],
    planDgidbLabel:['DGIdb 官方 interactions TSV（可选，在线查询失败时使用）','Official DGIdb interactions TSV (optional alternative to API)'],
    planExternalLabel:['同方向独立队列 TSV：gene / log2fc / padj','Independent cohort, same contrast: gene / log2fc / padj TSV'],
    planCnvLabel:['CNV：sample / gene / value（log₂ ratio）','CNV: sample / gene / value (log₂ ratio)'],
    planMethLabel:['甲基化：sample / gene / value（每个样本和基因一个预定义指标）','Methylation: sample / gene / value (one prespecified metric per gene and sample)'],
    planMutationLabel:['突变：sample / gene / value（已检测未突变填 0，突变填 1）','Mutation: sample / gene / value (0 assayed wild-type, 1 mutated)']
  };
  const buttonGroups=[['2–4',['2A','2B','2C']],['5–8',['5A','5B','5C']],['8–12',['8A','8B','8C']]];
  const buttons=new Map();
  for(const [range,ids] of buttonGroups){
    const row=document.createElement('div'),title=document.createElement('h3');
    row.className='plan-button-group';
    title.textContent=range;
    row.append(title);
    for(const id of ids){
      const button=document.createElement('button');
      button.type='button';button.className='secondary';
      button.onclick=()=>{current=id;render();};
      buttons.set(id,button);row.append(button);
    }
    $('planButtons').append(row);
  }
  function readInputs(){
    const file=key=>$('plan'+key).files[0];
    return {tcgaOs:$('planTcgaOs').checked,geoTime:$('planGeoTime').value,geoStatus:$('planGeoStatus').value,xgb:file('Xgb'),
      networkLimit:$('planStringLimit').valueAsNumber,stringFile:file('StringFile'),
      extMatrix:file('ExtMatrix'),extSurvival:file('ExtSurvival'),extBinary:file('ExtBinary'),
      response:file('Response'),tide:file('Tide'),gdsc:file('Gdsc'),cmap:file('Cmap'),dock:file('Dock'),
      survival:file('Survival'),time:$('planTime').valueAsNumber,dgidb:file('Dgidb'),external:file('External'),
      omics:{cnv:file('Cnv'),methylation:file('Meth'),mutation:file('Mutation')}};
  }
  function readiness(){
    const plan=planDefinitions[current];
    if(!plan)return;
    $('planTcgaOsLabel').hidden=!plan.survival||!planCanFetchTcga();
    const available=plan.survival?state.metadata||[]:[];
    for(const id of ['planGeoTime','planGeoStatus']){
      const selected=$(id).value;
      const fields=[['',lng('请明确选择字段','Select a field explicitly')],...available.map((field,i)=>[String(i),field.label])];
      if($(id).options.length!==fields.length||fields.some(([value,text],i)=>$(id).options[i]?.value!==value||$(id).options[i]?.textContent!==text)){
        options(id,fields,fields.some(([value])=>value===selected)?selected:'');
      }
      $(id+'Label').hidden=!available.length;
    }
    const status={file:['已提供文件','File provided'],auto:['运行时查询','Fetch during run'],missing:['缺少数据','Input missing']};
    $('planReadiness').replaceChildren(...planDataChecklist(plan,readInputs(),planCanFetchTcga()).map(([zh,en,state,hintZh,hintEn])=>{
      const li=document.createElement('li');
      li.dataset.state=state;
      li.textContent=lng(zh,en)+' · '+lng(...status[state])+' — '+lng(hintZh,hintEn);
      return li;
    }));
  }
  for(const id of ['design','planData'])$(id).addEventListener('change',readiness);
  document.addEventListener('workbenchdatachange',()=>{
    $('planGeoTime').value='';
    $('planGeoStatus').value='';
    readiness();
  });
  function render(){
    $('plansTitle').textContent=lng('一键分析方案','One-click analysis plans');
    $('plansLead').textContent=lng('选定方案、确认样本分组后运行。手稿只纳入成功产生的结果，缺数据或尚未支持的步骤会列在运行记录中。','Choose a plan and confirm the comparison. The draft includes completed results. Missing inputs and unavailable steps are listed in the run log.');
    $('planDataCaption').textContent=lng('设置与方案输入','Settings and plan inputs');
    for(const [id,pair] of Object.entries(labels))$(id).querySelector('span').textContent=lng(...pair);
    for(const [id,button] of buttons){
      button.textContent='Plan '+id+' · '+lng(...planDefinitions[id].title);
      button.setAttribute('aria-pressed',String(current===id));
    }
    $('planDetails').hidden=!current;
    if(!current)return;
    const plan=planDefinitions[current];
    $('planSelected').textContent='Plan '+current;
    $('runSelectedPlan').textContent=lng('运行 Plan ','Run Plan ')+current;
    const availability=[
      plan.split?lng('先划分发现集和内部留出集','Discovery/holdout split before screening'):null,
      plan.network?'STRING '+(plan.network/1000).toFixed(1):null,
      plan.wgcna?'WGCNA · R² ≥ 0.85':null,
      plan.survival?'Cox · KM / time ROC / C-index':null,
      plan.diagnostic?'LASSO → logistic → ROC / calibration / DCA':null,
      plan.pathways?'Hallmark + KEGG GSVA → limma':null,
      plan.tf?'TRRUST TF → Hub':null,
      plan.omics?lng('配对多组学','Paired multi-omics'):null
    ].filter(Boolean);
    if(plan.validateCox||plan.five)availability.push(lng('默认在线查询前 250 个 DEG，可上传完整网络','Online STRING defaults to 250 DEGs; upload an edge table for the full input set'));
    $('planScope').textContent=(availability.length?availability.join(' · '):lng('当前可运行差异分析','Differential expression is available'))+
      (plan.pending?.length?lng('。该方案包含尚未自动化的步骤，下载包会逐项列明。','. Some requested steps are not automated. The bundle will list them.'):'');
    for(const [label,show] of Object.entries({Xgb:plan.five,StringLimit:plan.validateCox||plan.five,StringFile:plan.network,ExtMatrix:plan.validateCox||plan.five,ExtSurvival:plan.validateCox,ExtBinary:plan.five,Response:plan.five,Tide:plan.therapy,Gdsc:plan.therapy,Cmap:plan.cmap,Dock:plan.cmap,Hot:plan.hot,Survival:plan.survival,Time:plan.survival,Dgidb:plan.drugs,External:plan.external,Cnv:plan.omics,Meth:plan.omics,Mutation:plan.omics}))$('plan'+label+'Label').hidden=!show;
    $('planData').hidden=!(plan.network||plan.hot||plan.drugs||plan.external||plan.omics||plan.survival);
    if(plan.hot||plan.survival||plan.five)$('planData').open=true;
    readiness();
  }
  $('language').addEventListener('click',render);
  render();
  $('runSelectedPlan').onclick=async()=>{
    if($('demo').disabled||!current)return;
    const id=current,plan=planDefinitions[id],hot=plan.hot?planGeneList($('planHot').value):[];
    if(!state.matrix||!$('confirmGroups').checked){
      message('planStatus',lng('请先导入矩阵并确认分组。','Import a matrix and confirm groups first.'),true);return;
    }
    if(state.organism&&!/Homo sapiens/i.test(state.organism)){
      message('planStatus',lng('这些方案当前使用人类注释、基因集与互作数据库。','These plans currently use human annotations, gene sets and databases.'),true);return;
    }
    if(plan.hot&&!hot.length){
      message('planStatus',lng('请先填入热点基因列表。','Enter a prior gene list first.'),true);return;
    }
    for(const button of buttons.values())button.disabled=true;
    $('runSelectedPlan').disabled=true;
    $('planLog').replaceChildren();
    clearDownload($('planDownload'));
    try{await action('plan','planStatus',()=>runNamedPlan(id,plan,{...readInputs(),hot}));}finally{
      for(const button of buttons.values())button.disabled=false;
      $('runSelectedPlan').disabled=false;
    }
  };
}

async function runNamedPlan(id,plan,inputs){
  const archive=new JSZip(),notes=[],records=[];
  const outputs={
    notes,archive,
    tsv:(name,rows)=>archive.file(name+'.tsv',asTsv(rows)),
    async figure(canvas,name,caption,include=true){
      for(const format of ['png','tiff','pdf']){
        const file=await figureFile(canvas,format);
        archive.file('figures/'+name+'.'+format,await file.arrayBuffer());
      }
      if(include)notes.push({figure:canvas,caption});
    }
  };
  function record(name,status,detail=''){
    records.push([name,status,detail]);
    const li=document.createElement('li');
    li.textContent=name+' · '+lng(({completed:'完成',unavailable:'未完成',dependency:'未运行',planned:'待接入'})[status],status)+(detail?' · '+detail:'');
    $('planLog').append(li);
  }
  async function step(name,work){
    message('planStatus',lng('正在运行 ','Running ')+name+'…');
    try{const value=await work();record(name,'completed');return value;}
    catch(error){record(name,'unavailable',error.message);return null;}
  }
  let survival=null;
  if(plan.survival&&inputs.survival){
    survival=await step('Survival input validation',()=>planSurvivalInput(inputs.survival));
    if(survival)notes.push({methods:'Survival was supplied by the user ('+inputs.survival.name+'), using exact expression sample IDs.'});
  }else if(plan.survival&&inputs.geoTime!==''&&inputs.geoStatus!==''&&inputs.geoTime!=null&&inputs.geoStatus!=null){
    const data=await step('Imported survival field mapping',()=>planMappedSurvival(inputs.geoTime,inputs.geoStatus));
    if(data){
      survival=data.survival;
      outputs.tsv('mapped-OS-paired',[['sample','time','status'],...[...survival].map(([sample,pair])=>[sample,...pair])]);
      notes.push({methods:data.source+'. The two fields were explicitly selected and event coding was verified.',results:survival.size+' samples had both a valid positive time and an unambiguous status.'});
    }
  }else if(plan.survival&&inputs.tcgaOs&&planCanFetchTcga()){
    const data=await step('NCI GDC overall survival',()=>planTcgaSurvival(state.samples,state.source));
    if(data){
      survival=data.survival;
      outputs.tsv('GDC-OS-paired',[['sample','time_days','status'],...[...survival].map(([sample,pair])=>[sample,...pair])]);
      notes.push({methods:data.source+'. Overall survival used days to death for deceased cases or the latest positive diagnosis follow-up for living cases. Only unique primary tumor samples were matched.',
        results:`GDC supplied usable overall survival for ${survival.size} of ${data.eligible} primary tumors.`});
      record('GDC survival coverage',survival.size?'completed':'unavailable',survival.size+' / '+data.eligible+' primary tumors');
      if(!survival.size)survival=null;
    }
  }else if(plan.survival)record('Survival input','dependency','Requires sample / time / status or eligible TCGA/GDC primary tumor barcodes.');
  const split=plan.split?planSplit(state.samples,$('reference').value,$('case').value):null;
  await runDifferential({alpha:.05,effect:1,strict:true,indices:split?.train});
  const r=state.result,genes=advancedGenes(r);
  $('alpha').value='.05';$('effect').value='1';
  record('Differential expression','completed',split?'Discovery partition only':'Current selected comparison');
  notes.push({methods:`Plan ${id} applied adjusted P < 0.05 and |log2 fold change| ≥ 1. ${split?'The discovery and internal holdout partitions were fixed before testing using outcome-stratified sampling with seed 2026.':'The current confirmed comparison was used.'}`});
  outputs.tsv('differential-expression',[['feature','gene','log2FC','p','padj','direction'],...r.rows.map(row=>[row.id,row.gene,row.fc,row.p,row.q,row.call])]);
  if(split)outputs.tsv('partitions',[['sample','group','partition'],...[...r.indices,...split.test].map(i=>[state.samples[i].id,state.samples[i].group,split.train.has(i)?'discovery':'internal_holdout'])]);
  await step('Differential figures',async()=>{
    for(const id of ['volcano','pca','heat'])if(id!=='heat'||r.heat.length)await outputs.figure($(id),id,'',false);
  });
  const hot=new Set(inputs.hot);
  let candidates=genes.filter(row=>row.call&&(!plan.hot||hot.has(row.gene)));
  if(plan.hot)outputs.tsv('prior-set-DEG-intersection',[['gene','log2fc','padj'],...candidates.map(row=>[row.gene,row.fc,row.q])]);

  const clusters=plan.cluster?await step('ConsensusClusterPlus / subtype stability',()=>planSubtypes(r,candidates,outputs)):null;
  let moduleHubs=null;
  if(plan.wgcna){
    const inputs=plan.hot?genes.filter(row=>hot.has(row.gene)):genes;
    moduleHubs=(await step('WGCNA and DEG intersection',()=>planWgcnaScreen(r,inputs,outputs)))?.hubs||[];
    if(plan.network)candidates=candidates.filter(row=>moduleHubs.includes(row.gene));
  }

  const file=plan.network?inputs.stringFile:null;
  const priority=plan.validateCox||plan.five;
  const limit=priority?(Number.isInteger(inputs.networkLimit)?Math.min(1000,Math.max(3,inputs.networkLimit)):250):candidates.length;
  const networkGenes=planNetworkInputs(candidates,limit,Boolean(file));
  const submitted=new Set(networkGenes);
  let networkEdges;
  if(plan.network){
    outputs.tsv('STRING-input-genes',[['gene','log2FC','FDR','submitted'],...candidates.map(row=>[row.gene,row.fc,row.q,submitted.has(row)?'yes':'no'])]);
    if(networkGenes.length<candidates.length)notes.push({methods:`The online STRING request used the top ${networkGenes.length} of ${candidates.length} mapped DEGs by adjusted P, absolute fold change and gene symbol. A full input-set edge-file mode was available. The cutoff was set before the STRING request.`});
  }
  async function network(score,suffix){
    if(networkGenes.length<3)throw Error('At least three mapped DEGs are required.');
    if(!file&&!priority&&networkGenes.length>2000)throw Error('Upload a full STRING edge TSV for more than 2,000 mapped DEGs.');
    if(!networkEdges)networkEdges=await (file?planImportString(file,networkGenes):fetchPpiEdges(networkGenes,'functional',plan.sensitivity?400:score,true));
    const report=await runPpi(networkGenes,{limit:networkGenes.length,score,type:'functional',edges:networkEdges});
    const original=$('ppiAdvancedPlot');
    const copy=document.createElement('canvas');
    copy.width=original.width;copy.height=original.height;
    copy.getContext('2d').drawImage(original,0,0);
    copyScene(copy,original);
    await outputs.figure(copy,'STRING-'+suffix,`STRING functional network at score ≥ ${score/1000}. The plot shows selected connected nodes.`);
    outputs.tsv('STRING-edges-'+suffix,report.extra);
    outputs.tsv('STRING-degree-'+suffix,report.rows);
    notes.push({references:['ppi'],methods:`STRING functional associations used score ≥ ${score/1000}, no added interactors and ${networkGenes.length} of ${candidates.length} mapped candidate genes. ${file?'Edges were read from '+file.name+'.':'The same online input list was used at each score.'}`,
      results:`STRING score ≥ ${score/1000} returned ${report.rows.length-1} connected proteins and ${report.extra.length-1} edges.`});
    if(plan.degree)return report.rows.slice(1,plan.degree+1).map(row=>row[0]);
    const ranks=rankModel1Hubs(report.extra.slice(1),plan.top,plan.algorithms);
    outputs.tsv('hub-rankings-'+suffix,ranks.table);
    outputs.tsv('hub-intersection-'+suffix,[['gene'],...ranks.hubs.map(gene=>[gene])]);
    notes.push({references:['hub'],methods:`Strict intersection of top ${plan.top} ranks: ${plan.algorithms===3?'Degree, MCC and MNC':'Degree, MCC, MNC, EPC (256 simulations, edge retention 0.5), Betweenness and Closeness'}. Ties were resolved by symbol.`,
      results:`At STRING score ≥ ${score/1000}, ${ranks.hubs.length} genes were common to all rankings${ranks.hubs.length?' ('+ranks.hubs.join(', ')+')':''}.`});
    return ranks.hubs;
  }

  let hubs=[],risk=null,externalRisk=null,five=null,validation=null;
  if(plan.network&&(!plan.cluster||clusters))hubs=(await step('STRING and hub ranking',()=>network(plan.network,'primary')))||[];
  else if(plan.network)record('STRING and hub ranking','dependency','Subtype analysis required');
  if(clusters&&hubs.length){
    await step('Subtype-discriminating hubs',async()=>{
      hubs=hubs.filter(g=>clusters.ranges.has(g)).sort((a,b)=>clusters.ranges.get(b)-clusters.ranges.get(a)||a.localeCompare(b)).slice(0,5);
      await planSubtypeHubs(r,hubs,clusters,outputs);
    });
  }
  if(plan.sensitivity){
    const less=await step('STRING sensitivity · 0.4',()=>network(400,'sensitivity'));
    if(less)outputs.tsv('STRING-sensitivity-agreement',[['gene','also_selected_at_0.4'],...hubs.map(gene=>[gene,less.includes(gene)?'yes':'no'])]);
  }
  if(plan.wgcna&&!plan.network)hubs=moduleHubs;
  const networkHubs=hubs;
  if(plan.survival){
    const minimum=plan.validateCox?3:2;
    if(survival&&hubs.length>=minimum&&Number.isFinite(inputs.time)&&inputs.time>0){
      risk=await step('Cox risk score and internal survival validation',()=>planFitSurvival(r,split,hubs,survival,inputs.time,outputs,minimum));
      hubs=risk?.names||[];
    }else{
      record('Cox risk score and survival validation','dependency','Requires survival TSV, positive ROC time and ≥ '+minimum+' screened candidates');
      hubs=[];
    }
  }
  if(plan.diagnostic){
    if(hubs.length>=3)hubs=(await step('LASSO and diagnostic validation',()=>planFitDiagnosis(r,split,hubs,outputs)))||[];
    else{record('LASSO and diagnostic validation','dependency','Requires ≥ 3 mapped STRING candidates');hubs=[];}
  }
  if(plan.validateCox){
    if(risk)externalRisk=await step('External locked Cox validation',()=>planValidateExternalCox(risk,inputs,outputs));
    else record('External locked Cox validation','dependency','Requires a fitted training Cox model.');
  }
  if(plan.five){
    five=await step('Five-algorithm feature consensus',()=>planRunFiveModels(r,split,hubs,outputs,inputs.xgb));
    hubs=five?.hubs||[];
    if(five?.partial)record('Strict five-method intersection','dependency','XGBoost gain TSV required. The ZIP includes four rankings, the training matrix and the matching R script.');
    if(five?.coefficients.length)validation=await step('External ROC and direction',()=>planExternalAuc(five,inputs,r,outputs));
    else record('External ROC and direction','dependency','Requires a locked classifier from a nonempty strict consensus.');
    if(inputs.extMatrix&&inputs.extBinary)await step('Cross-cohort ssGSEA',async()=>{
      const cohort=validation||await planExternalImmuneCohort(inputs);
      await planImmuneAcrossCohorts(r,cohort,inputs.extMatrix,outputs);
    });
    else record('Cross-cohort ssGSEA','dependency','Requires external outcome and expression matches.');
  }
  if(plan.drugs){
    const drugHubs=hubs.length?hubs:(plan.validateCox||plan.five)?networkHubs:[];
    if(drugHubs.length)await step(hubs.length?'DGIdb':'DGIdb · network candidates',()=>planDgidb(drugHubs,inputs.dgidb,outputs));
    else record('DGIdb','dependency','No eligible hubs');
  }
  if(plan.pathways)await step('Hallmark + KEGG GSVA / limma',()=>planPathways(r,outputs));
  if(plan.immune){
    await step(plan.survival&&!risk?'ssGSEA immune · expression groups (exploratory)':'ssGSEA immune / Hub correlation',
      ()=>planImmune(r,hubs.length?hubs:networkHubs,risk,outputs));
  }
  if(plan.therapy){
    const groups=risk?new Map(risk.scores.filter(row=>row[3]==='validation').map(row=>[row[0],Number(row[5]==='high')])):
      validation?new Map(validation.rows.map(([sample,,probability])=>[sample,Number(probability>=.5)])):new Map();
    if(plan.validateCox&&risk)await step('Checkpoint expression by risk',()=>planCheckpoints(r,groups,outputs));
    else if(plan.validateCox)record('Checkpoint expression by risk','dependency','Requires locked holdout risk groups.');
    const endpointGroups=externalRisk?new Map(externalRisk.scores.map(([sample,,,,group])=>[sample,Number(group==='high')])):groups;
    for(const [name,input] of [['treatment-response',inputs.response],['TIDE',inputs.tide],['GDSC-IC50',inputs.gdsc]]){
      if(name==='treatment-response'&&!plan.five)continue;
      if(endpointGroups.size)await step(name,()=>planUploadEndpoints(input,endpointGroups,name,outputs));
      else record(name,'dependency','Requires matched validation risk or probability groups.');
    }
  }
  if(plan.cmap){
    await step('CMap/L1000FWD result import',()=>planCmapEvidence(inputs,outputs));
    await step('Docking result import',()=>planDockEvidence(inputs,outputs));
  }
  if(plan.tf)await step('TRRUST TF–Hub',()=>planTf(r,hubs,outputs));
  if(plan.external)await step('External direction',()=>planDirections(r,hubs,inputs.external,outputs));
  if(plan.omics)await step('Paired multi-omics',()=>planOmics(r,hubs,inputs.omics,outputs));
  for(const name of plan.pending||[])record(name,'planned');

  const missing=records.filter(([,status])=>status!=='completed').map(([name])=>name);
  if(missing.length)notes.push({discussion:'The following requested modules were unavailable in this run and support no conclusions: '+missing.join('; ')+'.'});
  state.planNotes=notes;
  state.planName='Plan '+id;
  outputs.tsv('plan-run-status',[['step','status','details'],...records]);
  message('planStatus',lng('正在生成手稿和结果包…','Generating manuscript and archive…'));
  const word=await buildManuscript({download:false});
  archive.file('Plan-'+id+'-manuscript.docx',await word.arrayBuffer());
  const zip=await archive.generateAsync({type:'blob',compression:'DEFLATE'});
  showDownload($('planDownload'),new File([zip],'Plan-'+id+'-results.zip',{type:'application/zip'}),lng,{
    manual:true,label:lng('下载 Plan '+id+' 图表和手稿','Download Plan '+id+' figures and manuscript')
  });
  message('planStatus',missing.length?lng('已生成部分分析结果和手稿。未执行步骤见运行记录。','Partial analyses and manuscript are ready. See the run log for unavailable steps.'):lng('方案结果和手稿已生成。','Plan results and manuscript are ready.'));
}



function planExpression(r,indices,names){
  // Symbol-level fits can use expression already collapsed across probes.
  if(r.expressionByGene){
    const positions=new Map(r.indices.map((id,j)=>[id,j]));
    return names.filter(name=>r.expressionByGene.has(name)).map(name=>{
      const values=r.expressionByGene.get(name);
      return {name,values:indices.map(id=>values[positions.get(id)])};
    });
  }
  const mapping=new Map(advancedGenes(r).map(row=>[row.gene,row.id]));
  const matrix=new Map(state.matrix.rows.map(row=>[row.id,row.values]));
  const totals=r.method==='limma'?null:sampleTotals(indices);
  const vectors=names.filter(name=>mapping.has(name)).map(name=>({
    name,values:normalizedValues(matrix.get(mapping.get(name)),indices,totals)
  }));
  if(!vectors.length)throw Error('None of the network symbols match the discovery expression data.');
  return vectors;
}

async function planSurvivalInput(file){
  const rows=cells(await file.text());
  if(rows.shift()?.map(v=>v.toLowerCase().trim()).join('\t')!=='sample\ttime\tstatus')throw Error('Use a survival TSV with sample, time, status.');
  const result=new Map();
  for(const [sample,time,status] of rows){
    if(!sample||!time?.trim()||!status?.trim()||!(Number(time)>0)||!Number.isFinite(+time)||!['0','1'].includes(status.trim()))throw Error('Invalid survival sample, time or event status.');
    if(result.has(sample))throw Error('Duplicate survival sample: '+sample);
    result.set(sample,[Number(time),Number(status)]);
  }
  return result;
}

async function planWgcnaScreen(r,genes,outputs){
  const {fit,mm,gs}=outputs.cuts||{fit:.85,mm:.8,gs:.5};
  if(r.indices.length<20)throw Error('WGCNA needs at least 20 discovery samples.');
  const vectors=planExpression(r,r.indices,genes.map(row=>row.gene)).filter(row=>row.values.every(Number.isFinite));
  const leading=vectors.map(row=>{
    const average=avg(row.values);
    return {...row,variance:avg(row.values.map(value=>(value-average)**2))};
  }).filter(row=>row.variance>0).sort((a,b)=>b.variance-a.variance||a.name.localeCompare(b.name)).slice(0,2000);
  if(leading.length<30)throw Error('WGCNA needs at least 30 nonconstant mapped features.');
  const input=asTsv([['gene',...(r.sampleIds||r.indices.map(i=>state.samples[i].id))],...leading.map(row=>[row.name,...row.values])]);
  const files=await networkFiles(input,r.indices.map((_,i)=>Number(i>=r.nA)),fit);
  const powers=cells(files.power);
  const chosen=powers.slice(1).find(row=>Number(row[1])>=fit);
  outputs.tsv('WGCNA-soft-threshold',powers);
  const beta=chosen?Number(chosen[0]):null;
  if(!outputs.fold)drawSoftPower(files,beta,fit);
  await outputs.figure($('networkPowerPlot'),'WGCNA-power','Signed scale-free fit and mean connectivity for the tested powers.');
  outputs.notes.push({references:['wgcna','dynamicTree'],methods:`We constructed a signed weighted co-expression network using ${files.version.split(' (exact-input')[0].replace(/\s*\(\d{4}-\d{2}-\d{2}\)/,'').replace(' dynamicTreeCut',' with dynamicTreeCut')}. We ranked variable genes by variance in the analyzed cohort and retained ${leading.length} (maximum 2,000). We tested powers 1–10 and even powers 12–30, requiring a negative slope and R² ≥ ${fit} in the ten-bin log–log connectivity fit. Average-linkage clustering used a dissimilarity matrix defined as 1 minus the signed topological overlap matrix (TOM). ${pythonPlan()?'The Python implementation used adaptive branch splitting with thresholds corresponding to deepSplit 3 and a minimum module size of 30.':'Dynamic tree cutting used deepSplit 3 and minimum module size 30.'} Modules were merged iteratively at eigengene dissimilarity 0.25.`});
  if(!chosen||!files.traits){
    if(!outputs.fold)outputs.tsv('WGCNA-diagnostics',[
      ['variable_genes','power','signed_R2','minModuleSize','mergeCutHeight','deepSplit','modules','target','target_size','passing_MM_GS','DEG_overlap'],
      [leading.length,beta??'NA',chosen?.[1]??'NA',30,.25,3,chosen?0:'NA','none',0,0,0]]);
    const reason=chosen?'No non-grey modules were detected.':'No tested power reached the signed fit threshold of '+fit+'.';
    outputs.notes.push({results:reason+' No module candidates were selected.'});
    return {hubs:[],version:files.version,summary:reason};
  }
  // Cached eigengenes are a structural result. Refit inference for the current participant IDs and fold.
  const tests=await moduleGroupTests(r,files.eigengenes,outputs.cuts.moduleP);
  const traits=tests.table;
  const [module,cor,, ,p,q]=traits.slice(1).find(row=>row[3]==='TRUE')||['none'];
  const de=new Set(genes.filter(row=>row.call).map(row=>row.gene));
  const membership=cells(files.membership).slice(1);
  const screened=membership.filter(row=>row[1]===module.replace('ME','M')&&Math.abs(+row[2])>mm&&Math.abs(+row[3])>gs);
  const hubs=screened.map(row=>row[0]).filter(gene=>de.has(gene));
  if(outputs.fold)return {hubs,module,cor,p,q,beta,test:tests.method,version:files.version};
  const selected=new Set(hubs);
  outputs.tsv('WGCNA-discovery-module',[['gene','module','MM_target','GS','selected'],...membership.map(row=>[...row,selected.has(row[0])])]);
  outputs.tsv('WGCNA-module-traits',traits);
  outputs.tsv('WGCNA-eigengenes',cells(files.eigengenes));
  outputs.tsv('WGCNA-DEG-intersection',[['gene'],...hubs.map(name=>[name])]);
  const assignments=cells(files.modules).slice(1),sizes=new Map();
  for(const [,name] of assignments)if(name!=='grey')sizes.set(name,(sizes.get(name)||0)+1);
  const modules=[...sizes].sort((a,b)=>b[1]-a[1]);
  drawNetworkFigures({modules,power:beta,files,tests},files,assignments,r,false);
  for(const [id,caption] of [['networkTree','Gene clustering and merged module assignments.'],['networkHeat','Row-standardized module eigengenes in discovery sample order.'],['networkTrait',tests.description]]){
    await outputs.figure($(id),'WGCNA-'+id,caption);
  }
  const diag=[['variable_genes','power','signed_R2','minModuleSize','mergeCutHeight','deepSplit','modules','target','target_size','passing_MM_GS','DEG_overlap'],
    [leading.length,beta,chosen[1],30,.25,3,sizes.size,module,sizes.get(module.replace('ME','M'))||0,screened.length,hubs.length]];
  outputs.tsv('WGCNA-diagnostics',diag);
  const sparse=sizes.size<=3?' Few modules were recovered. The variance filter, minimum module size and merging threshold can limit resolution. Module count alone has no specific biological interpretation.':'';
  const pairedModule=tests.showPairs&&tests.selected;
  const pairedNote=pairedModule&&Number.isFinite(pairedModule.withinR)?
    ' Among '+r.design.paired+' paired participants, the same module had a within-participant correlation of '+pairedModule.withinR.toFixed(3)+' (paired P '+reportP(pairedModule.withinP)+', BH-adjusted P '+reportP(pairedModule.withinQ)+').':'';
  const summary='Power β = '+beta+' (signed R² = '+Number(chosen[1]).toFixed(3)+', minModuleSize = 30, mergeCutHeight = 0.25) yielded '+sizes.size+' modules. '+
    (module==='none'?'No positive module reached the nominal P cutoff.':
    module+' ('+(tests.clustered?'marginal r':tests.complete?'within-participant r':'r')+' = '+Number(cor).toFixed(3)+', P = '+reportP(Number(p))+', BH-adjusted P = '+reportP(Number(q))+') contained '+sizes.get(module.replace('ME','M'))+' genes. Of these, '+screened.length+' passed |MM| > '+mm+' and |GS| > '+gs+'. The overlap with '+de.size+' DEGs was '+hubs.length+' genes.')+pairedNote+sparse+await moduleSensitivity(cells(files.eigengenes),r,outputs,module);
  const inference=tests.clustered?' Module tests used participant-clustered CR2 inference.':tests.complete?' We tested paired eigengene differences.':'';
  outputs.notes.push({references:tests.clustered?['cr2']:[],methods:'We coded '+r.test+' as 1 and '+r.ref+' as 0.'+inference+(tests.detail?' '+tests.detail:'')+' We selected the strongest positive '+(tests.complete?'within-participant':'point-biserial')+' module–group correlation among modules with two-sided nominal P < '+outputs.cuts.moduleP+'. We also reported BH-adjusted P across modules. We intersected module genes with |MM| > '+mm+' and |GS| > '+gs+' with the differential gene list. The nominal module screen was exploratory. Module counts depend on the variance filter, minimum size and merge threshold.',results:summary});
  return {hubs,version:files.version,summary:tests.method+'. '+summary,brief:module==='none'?'No eligible positive module':
    module+'   ·   '+screened.length+' passed MM and GS   ·   '+hubs.length+' DEGs'};
}

async function planFitSurvival(r,split,hubs,survival,time,outputs,minimum=2){
  const indices=[...r.indices,...split.test].filter(id=>survival.has(state.samples[id].id));
  const features=planExpression(r,indices,hubs);
  const rows=indices.map((id,i)=>[
    state.samples[id].id,...survival.get(state.samples[id].id),split.train.has(id)?'train':'validation',...features.map(g=>g.values[i])
  ]).filter(row=>row.slice(4).every(Number.isFinite));
  const {planCox}=await analysisEngine();
  const [coef,scores,metrics,km,roc,screen]=await planCox(asTsv([['sample','time','status','split',...features.map(g=>g.name)],...rows]),time,minimum);
  const coefTable=cells(coef),metricTable=cells(metrics),kmRows=cells(km).slice(1),rocRows=cells(roc).slice(1);
  outputs.tsv('Cox-coefficients',coefTable);
  outputs.tsv('Cox-training-univariate',cells(screen));
  outputs.tsv('Cox-risk-scores',cells(scores));
  outputs.tsv('Cox-validation-metrics',metricTable);
  outputs.tsv('Cox-KM-points',cells(km));
  outputs.tsv('Cox-time-ROC-points',cells(roc));
  const maxTime=Math.max(...kmRows.map(row=>Number(row[2])));
  for(const sub of ['train','validation']){
    const series=['low','high'].map(label=>{
      const points=[[0,1]];
      for(const row of kmRows.filter(row=>row[0]===sub&&row[1]===label)){
        const t=Number(row[2])/maxTime,s=Number(row[3]);
        points.push([t,points.at(-1)[1]],[t,s]);
      }
      return {label,points:points.length>1?points:[]};
    }).filter(row=>row.points.length);
    if(series.length)await outputs.figure(planChart('Kaplan–Meier · '+sub,'Risk groups use the discovery median',series,'Follow-up / '+maxTime.toFixed(1),'Survival probability'),'KM-'+sub,'Kaplan–Meier curves with a risk threshold fixed in discovery.');
  }
  const curves=['train','validation'].map(label=>({label,points:rocRows.filter(row=>row[0]===label).map(row=>[+row[1],+row[2]]).filter(row=>row.every(Number.isFinite))})).filter(row=>row.points.length);
  if(curves.length)await outputs.figure(planChart('Time-dependent ROC','Prespecified evaluation time: '+time,curves,'False positive rate','True positive rate'),'time-ROC','Time-dependent ROC at the specified time horizon.');
  const names=coefTable.slice(1).map(row=>row[0]);
  outputs.notes.push({references:['glmnet','cox','timeroc'],methods:`Training-only univariate Cox tests used BH FDR < 0.05, followed by five-fold LASSO Cox and multivariable Cox (selected lambda and coefficients in the results table). Risk scores used training-standardized expression and a training median risk cutoff. Harrell C and marginal IPCW time-dependent ROC at time ${time} were calculated separately in discovery and internal holdout; the same cutoff was used for both risk groups.`,
    results:`The fitted Cox model retained ${names.join(', ')}. ${metricTable.slice(1).map(([name,n,events,c,auc])=>`${name}: n=${n}, events=${events}, C-index=${fmt(Number(c))}, time-dependent AUC=${fmt(Number(auc))}`).join('; ')}.`});
  return {names,scores:cells(scores).slice(1),coefficients:planReadCoefficients(coefTable),cutoff:Number(coefTable[1][coefTable[0].indexOf('train_cutoff')])};
}


async function planImmune(r,hubs,risk,outputs,scope){
  let indices=r.indices,nA=r.nA;
  if(risk){
    const labels=new Map(risk.scores.filter(row=>row[3]==='validation').map(row=>[row[0],row[5]]));
    const low=[],high=[];
    state.samples.forEach((s,i)=>{if(labels.get(s.id)==='low')low.push(i);if(labels.get(s.id)==='high')high.push(i);});
    if(Math.min(low.length,high.length)<3)throw Error('At least three holdout samples in each risk group are required.');
    indices=[...low,...high];nA=low.length;
  }
  const symbols=advancedGenes(r).map(row=>row.gene);
  const vectors=planExpression(r,indices,symbols).filter(g=>g.values.every(Number.isFinite));
  const usable=new Set(vectors.map(row=>row.name)),sets=new Map();
  const markerRows=cells(await response('mcpcounter-markers.tsv').then(res=>res.text())).slice(1);
  for(const [name,cell] of markerRows){
    const gene=name.replaceAll('"',''),type=cell.replaceAll('"','');
    if(!usable.has(gene))continue;
    if(!sets.has(type))sets.set(type,new Set());
    sets.get(type).add(gene);
  }
  const pathwayRows=[...sets].flatMap(([type,genes])=>genes.size>=5?[...genes].map(gene=>[type,gene]):[]);
  if(!pathwayRows.length)throw Error('Insufficient coverage of human immune marker sets.');
  const {compareScores,model3Spearman}=await analysisEngine();
  const cohort=[['gene',...indices.map(id=>state.samples[id].id)],...vectors.map(row=>[row.name,...row.values])];
  const matrix=planSsGsea(cohort,pathwayRows),scores=matrix.slice(1).map(([name,...values])=>({name,values}));
  const p=await compareScores(scores.map(row=>row.values),nA);
  const ranked=adjust(scores.map((row,i)=>({...row,p:p[i],delta:avg(row.values.slice(nA))-avg(row.values.slice(0,nA))})).filter(row=>Number.isFinite(row.p)));
  const {immQ,rho,immP}=outputs.cuts||{immQ:.05,rho:.3,immP:.05};
  const differential=ranked.filter(row=>row.q<immQ);
  outputs.tsv('immune-ssGSEA-scores',matrix);
  outputs.tsv('immune-ssGSEA-differences',[['signature','mean_difference','Wilcoxon_p','padj'],...ranked.map(o=>[o.name,o.delta,o.p,o.q])]);
  const fit=[];
  for(const gene of vectors.filter(v=>hubs.includes(v.name)&&new Set(v.values).size>1)){
    for(const cell of (scope?ranked:differential)){
      fit.push({gene:gene.name,name:cell.name,x:gene.values,y:cell.values});
    }
  }
  const raw=await model3Spearman(fit.map(row=>[row.x,row.y]));
  const correlations=adjust(fit.map((row,i)=>({...row,rho:raw[i][0],p:raw[i][1]})).filter(row=>Number.isFinite(row.p)&&Number.isFinite(row.rho)));
  const significant=correlations.filter(row=>Math.abs(row.rho)>rho&&(scope?row.p:row.q)<immP);
  const criterion=scope?'nominal P':'BH-adjusted P';
  outputs.tsv('hub-immune-ssGSEA-correlations',[['gene','cell_signature','n','spearman_rho','p','padj','passes','scope'],...correlations.map(row=>[row.gene,row.name,row.x.length,row.rho,row.p,row.q,significant.includes(row)?'yes':'no',scope||'differential signatures'])]);
  if(ranked.length){
    const canvas=effectPlot('Immune ssGSEA','Mean score difference   /   * Wilcoxon BH-adjusted P < '+immQ,ranked.map(o=>({label:o.name,value:o.delta,pass:o.q<immQ})),
      risk?'High minus low risk':'Comparison minus reference');
    await outputs.figure(canvas,'immune-ssGSEA','Mean differences in relative ssGSEA activity of immune and stromal signatures with BH-adjusted Wilcoxon tests.');
  }
  if(correlations.length){
    const plot=effectPlot('Immune associations', (scope||'Selected genes')+'   /   * |rho| > '+rho+' and '+criterion+' < '+immP,
      correlations.map(o=>({label:o.gene+'   ·   '+o.name,value:o.rho,pass:significant.includes(o)})),'Spearman correlation');
    await outputs.figure(plot,'immune-correlations','Up to 14 associations ranked by P value. '+(scope||'Selected genes')+'. Asterisks indicate |rho| > '+rho+' and '+criterion+' < '+immP+'.');
  }
  const summary=differential.length+' of '+ranked.length+' signatures differed at BH < '+immQ+'. '+significant.length+' of '+correlations.length+' expression–signature pairs reached |rho| > '+rho+' and '+criterion+' < '+immP+'. '+significant.filter(row=>row.q<immQ).length+' also met BH < '+immQ+'.';
  const first=correlations[0];
  outputs.notes.push({references:['immune','gsva'],methods:'MCP-counter gene sets with 5–500 measured markers were scored using weighted rank-integral ssGSEA (exponent 0.25, global score-range scaling). We compared '+(risk?'holdout risk groups':'the confirmed groups')+' by two-sided Wilcoxon tests, BH-adjusted across signatures. Spearman correlations linked gene expression with '+(scope?'all eligible':'differential')+' signatures. We report nominal and BH-adjusted P values across pairs. Wilcoxon BH < '+immQ+' defined differential signatures. Correlations required |rho| > '+rho+' and '+criterion+' < '+immP+'.',
    results:(scope==='Exploratory external candidates'?'Immune profiling was exploratory and included externally concordant candidates before genetic filtering. ':'')+summary+(first?' The smallest nominal P value was observed for '+first.gene+' and '+first.name+' (rho = '+first.rho.toFixed(3)+', adjusted P = '+reportP(first.q)+').':''),
    discussion:'The ssGSEA scores reflect relative marker enrichment. Tissue composition, grouping and shared marker genes may influence the observed correlations.'});
  return {summary};

}

async function planSubtypes(r,candidates,outputs){
  const genes=planExpression(r,r.indices,candidates.map(row=>row.gene)).filter(row=>row.values.every(Number.isFinite)&&new Set(row.values).size>1);
  if(genes.length<5||r.indices.length<15)throw Error('Subtype discovery requires at least five mapped genes and 15 samples.');
  const {planConsensus}=await analysisEngine();
  const [clusters,metrics,ranges]=await planConsensus(asTsv([['gene',...r.indices.map(i=>state.samples[i].id)],...genes.map(row=>[row.name,...row.values])]));
  const labels=cells(clusters),table=cells(metrics),rangeTable=cells(ranges);
  outputs.tsv('subtype-assignments',labels);
  outputs.tsv('consensus-stability',table);
  outputs.tsv('subtype-mean-ranges',rangeTable);
  const k=table.find(row=>row[3]==='TRUE');
  outputs.notes.push({references:['consensus'],methods:'ConsensusClusterPlus used 100 hierarchical Euclidean subsamples with 80% of samples, the complete prespecified mapped DEG set and seed 2026. Candidate k values ranged from 2 to 6, subject to sample size; solutions with fewer than three members per class were excluded. The maximum mean silhouette on consensus dissimilarity was used, with lowest PAC as the tie-breaker.',
    results:`The selected number of subtypes was ${k?.[0]} (silhouette ${fmt(Number(k?.[1]))}, PAC ${fmt(Number(k?.[2]))}).`});
  return {labels:new Map(labels.slice(1)),ranges:new Map(rangeTable.slice(1).map(([gene,value])=>[gene,+value]))};
}

async function planSubtypeHubs(r,hubs,clusters,outputs){
  if(!hubs.length)throw Error('No eligible network hub genes match the subtype expression matrix.');
  const vectors=planExpression(r,r.indices,hubs);
  const groups=[...new Set(clusters.labels.values())].sort();
  const rows=vectors.flatMap(({name,values})=>r.indices.map((id,i)=>[
    name,state.samples[id].id,clusters.labels.get(state.samples[id].id),values[i]
  ]));
  outputs.tsv('subtype-hub-expression',[['gene','sample','subtype','expression'],...rows]);
  outputs.tsv('subtype-hubs',[['gene','max_standardized_mean_difference'],...hubs.map(g=>[g,clusters.ranges.get(g)])]);
  const {canvas,ctx}=planCanvas('Subtype hubs','Exploratory expression distributions');
  const all=rows.map(row=>row[3]).filter(Number.isFinite),min=Math.min(...all),max=Math.max(...all);
  const y=v=>1150-870*(v-min)/(max-min||1),width=1170/vectors.length;
  const colors=['#276b9a','#c95743','#76569b','#54834f','#9a701a','#45747b'];
  plotLegend(ctx,groups.map((group,i)=>['Subtype '+group,colors[i]]),197,76,1364,true);
  ctx.font='26px Arial';
  ctx.textAlign='right';
  for(const v of plotTicks(min,max)){
    ctx.fillStyle='#20384c';
    ctx.fillText(scatterTick(v,max-min),152,y(v)+9,89);
    ctx.strokeStyle='#e2e8ef';
    ctx.beginPath();ctx.moveTo(170,y(v));ctx.lineTo(1340,y(v));ctx.stroke();
  }
  ctx.textAlign='center';
  ctx.save();ctx.translate(42,714);ctx.rotate(-Math.PI/2);
  ctx.fillText(r.method==='limma'?'Expression (log₂)':'log₂ CPM',0,0);
  ctx.restore();
  const quantile=(arr,p)=>arr[Math.floor((arr.length-1)*p)];
  for(const [i,{name}] of vectors.entries()){
    const step=width/(groups.length+1);
    ctx.font='bold 27px Arial';ctx.fillStyle='#153653';ctx.fillText(name,170+(i+.5)*width,1230,width-10);
    for(const [j,g] of groups.entries()){
      const x=170+i*width+(j+1)*step,values=rows.filter(row=>row[0]===name&&row[2]===g).map(row=>row[3]).filter(Number.isFinite).sort((a,b)=>a-b);
      if(!values.length)continue;
      const lo=y(quantile(values,.25)),hi=y(quantile(values,.75)),median=y(quantile(values,.5));
      ctx.fillStyle=colors[j];ctx.strokeStyle=colors[j];ctx.lineWidth=2.5;
      ctx.beginPath();ctx.moveTo(x,y(values[0]));ctx.lineTo(x,y(values.at(-1)));ctx.stroke();
      const half=Math.min(step*.32,44);
      for(const v of [values[0],values.at(-1)]){
        ctx.beginPath();ctx.moveTo(x-half*.55,y(v));ctx.lineTo(x+half*.55,y(v));ctx.stroke();
      }
      ctx.fillStyle='#fff';ctx.fillRect(x-half,hi,2*half,Math.max(2,lo-hi));
      ctx.fillStyle=colors[j];ctx.globalAlpha=.4;
      ctx.fillRect(x-half,hi,2*half,Math.max(2,lo-hi));
      ctx.globalAlpha=1;
      ctx.strokeRect(x-half,hi,2*half,Math.max(2,lo-hi));
      ctx.strokeStyle='#243546';ctx.beginPath();ctx.moveTo(x-half,median);ctx.lineTo(x+half,median);ctx.stroke();
    }
  }
  ctx.font='25px Arial';ctx.fillStyle='#43596b';
  ctx.fillText('Box: interquartile range     ·     Line: median     ·     Whiskers: observed range',720,1330);
  await outputs.figure(canvas,'subtype-hub-boxplots','Same-cohort subtype hub expression. Boxes show interquartile ranges and whiskers show the full observed range.');
  outputs.notes.push({results:`Subtype hub candidates were ${hubs.join(', ')} based on the range of subtype mean standardized expression among Degree-ranked candidates. Same-cohort boxplots are exploratory.`});
}
