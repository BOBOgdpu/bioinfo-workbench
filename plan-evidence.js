'use strict';

// The local human functional graph retains STRING v12 combined scores ≥ 400.
// Each row holds the larger endpoint and score for each undirected edge.
let stringGraph;
async function readStringGraph(){
  const raw=await response('string-human.bin.gz');
  const bytes=await new Response(raw.body.pipeThrough(new DecompressionStream('gzip'))).arrayBuffer();
  const data=new DataView(bytes);
  const boundary=new Uint8Array(bytes).indexOf(10);
  const names=new TextDecoder().decode(bytes.slice(0,boundary)).split('\t');
  const offsets=[];
  let pos=boundary+1;
  for(const name of names){
    offsets.push(pos);
    pos+=4+data.getUint32(pos,true)*4;
  }
  if(pos!==bytes.byteLength)throw Error('Incomplete STRING reference.');
  return {data,names,offsets};
}
function sourceDate(value){
  if(!value)return 'unreported';
  const date=new Date(value);
  return Number.isFinite(date.getTime())&&date<=new Date()?date.toISOString().slice(0,10):'unreported';
}

async function planNetworkEdges(candidates,score) {
  const submitted=candidates.map(row=>row.gene).sort();
  const snapshots=await response('plan-string.json').then(res=>res.json()).catch(()=>[]);
  const snapshot=snapshots.find(entry=>entry.genes.join('|')===submitted.join('|'));
  const genes=new Set(submitted);
  if(snapshot)return {
    edges:snapshot.edges.filter(([a,b])=>genes.has(a)&&genes.has(b)&&a!==b),
    source:'STRING functional network (saved response)',releaseDate:sourceDate(snapshot.responseSaved)
  };
  if(score<400)return {edges:await fetchPpiEdges(candidates,'functional',score,true),source:'STRING API (live)',releaseDate:new Date().toISOString()};
  const {data,names,offsets}=stringGraph??=await readStringGraph();
  const edges=[];
  names.forEach((name,i)=>{
    if(!genes.has(name))return;
    const start=offsets[i],count=data.getUint32(start,true);
    for(let j=1;j<=count;j++){
      const index=start+j*4,other=names[data.getUint16(index,true)];
      const value=data.getUint16(index+2,true);
      if(value>=score&&genes.has(other))edges.push([name,other,value/1000]);
    }
  });
  return {edges:uniquePpiEdges(edges),source:'STRING v12.0 human functional links (exact preferred symbols)'};
}

function effectPlot(title,subtitle,rows,axis,counts=false) {
  const {canvas,ctx}=planCanvas(title,subtitle);
  const visible=rows.slice(0,14);
  const frequency=counts==='frequency';
  const maxValue=Math.max(.001,...visible.flatMap(row=>[Math.abs(row.value),Math.abs(row.low??row.value),Math.abs(row.high??row.value)]));
  const limit=frequency?1:counts?2*Math.ceil(maxValue/2):maxValue*1.08;
  const x=v=>counts?592+v*600/limit:892+v*300/limit;
  ctx.lineWidth=2;
  ctx.textAlign='center';
  for(let i=counts?0:-2;i<=2;i++){
    const v=i*limit/2;
    ctx.fillStyle=i?'#e7edf1':'#94adbc';
    ctx.fillRect(x(v),200,i?1.5:3,1050);
    ctx.fillStyle='#455f74';
    ctx.fillText(Number(v.toPrecision(3)).toString(),x(v),1298);
  }
  ctx.fillText(axis,892,1364,940);
  ctx.font='bold 24px Arial';
  ctx.textAlign='right';
  ctx.fillText(frequency?'Frequency':counts?'Drugs':'Estimate',1368,185);
  const spacing=Math.min(175,1020/visible.length);
  visible.forEach(({label,value,low,high,pass,highlight},i)=>{
    const y=720+(i-(visible.length-1)/2)*spacing;
    ctx.fillStyle='#1f405a';
    ctx.font='bold 27px Arial';
    // Keep long pathway names readable at the width of a two-panel manuscript row.
    if(ctx.measureText(label).width>510 && label.includes(' ')){
      const middle=Math.floor(label.length/2);
      const before=label.lastIndexOf(' ',middle),after=label.indexOf(' ',middle);
      const split=before<0||after>=0&&after-middle<middle-before?after:before;
      ctx.font='bold 24px Arial';
      ctx.fillText(label.slice(0,split).trim(),560,y-5,498);
      ctx.fillText(label.slice(split+1).trim(),560,y+22,498);
    }else ctx.fillText(label,560,y+10,498);
    ctx.font='26px Arial';
    const interval=Number.isFinite(low)&&Number.isFinite(high);
    ctx.fillText(value.toFixed(counts&&!frequency?0:3)+(pass?' *':''),1368,interval?y-5:y+10);
    if(interval){
      ctx.font='23px Arial';
      ctx.fillText('['+low.toFixed(3)+', '+high.toFixed(3)+']',1368,y+25,172);
    }
    ctx.fillStyle=counts?'#087d84':(pass||highlight)?(value>0?'#b84664':'#157982'):'#8ca5b9';
    const a=low??0,b=high??value;
    ctx.fillRect(Math.min(x(a),x(b)),y-3,Math.abs(x(b)-x(a)),6);
    if(interval){
      for(const end of [low,high])ctx.fillRect(x(end)-2,y-13,4,26);
    }
    ctx.beginPath();
    ctx.arc(x(value),y,interval?7:12,0,Math.PI*2);
    ctx.fill();
  });
  return canvas;
}

function planGsvaMatrix(r,outputs){
  // Optional phenotype and hub contrasts share one score matrix for this run.
  outputs.gsvaMatrix??=scorePlanPathways(r,outputs);
  return outputs.gsvaMatrix;
}

async function scorePlanPathways(r,outputs){
  const vectors=planExpression(r,r.indices,advancedGenes(r).map(row=>row.gene))
    .filter(row=>row.values.every(Number.isFinite)&&new Set(row.values).size>1)
    .sort((a,b)=>a.name.localeCompare(b.name));
  const position=new Map(vectors.map((row,i)=>[row.name,i]));
  const pathways=[];
  for(const [library,file] of [['Hallmark','hallmark.gmt'],['KEGG','KEGG_2021_Human.gmt'],...(outputs.planStars>=2?[['Reactome','Reactome_2022.gmt']]:[])]){
    const sets=advancedGmt(await response(file).then(res=>res.text()));
    for(const [name,genes] of sets){
      const ids=[...genes].filter(g=>position.has(g)).map(g=>position.get(g));
      if(ids.length>=10&&ids.length<=500&&ids.length<vectors.length)pathways.push({name,library,ids,genes});
    }
  }
  if(!pathways.length)throw Error('No pathways with 10–500 matched genes.');
  const scores=await (await analysisEngine()).pathwayActivity(vectors.map(row=>row.values),pathways.map(row=>row.ids));
  const samples=r.indices.map(i=>state.samples[i].id);
  outputs.tsv('GSVA-scores',[['library','pathway',...samples],...pathways.map((path,i)=>[path.library,path.name,...scores[i]])]);
  return {vectors,position,pathways,scores,samples};
}

async function planGroupPathways(r,outputs){
  const {pathways,scores}=await planGsvaMatrix(r,outputs);
  const cutoff=outputs.cuts.gsvaQ;
  const rows=scores.map((values,i)=>{
    const path=pathways[i];
    const reference=avg(values.slice(0,r.nA)),comparison=avg(values.slice(r.nA));
    return {name:path.name,library:path.library,values,reference,comparison,
      delta:comparison-reference};
  });
  const test=await testParticipantScores(rows,r,true);
  rows.sort((a,b)=>a.p-b.p);
  outputs.tsv('GSVA-phenotype',[['library','pathway','reference','comparison','difference','p','padj',...test.header],
    ...rows.map(x=>[x.library,x.name,x.reference,x.comparison,x.delta,x.p,x.q,...test.fields(x)])]);
  const hits=rows.filter(x=>x.q<cutoff);
  const summary=hits.length+' of '+rows.length+' pathways differed between the original phenotype groups at BH-adjusted P < '+cutoff+'.';
  const figure=effectPlot('Pathway scores by phenotype',[...new Set(pathways.map(x=>x.library))].join(' / ')+'   ·   '+(hits.length?'* ':'')+'BH-adjusted P < '+cutoff,
    rows.map(row=>({label:row.name.replace(/^HALLMARK_/,'').replaceAll('_',' '),value:row.delta,pass:row.q<cutoff})),
    'Mean GSVA score difference   ·   comparison minus reference');
  await outputs.figure(figure,'GSVA-phenotype','GSVA contrasts by the original phenotype labels ranked by '+test.method+' P value.');
  outputs.notes.push({references:['gsva','hallmark','kegg','bh'],
    methods:'Empirical CDF GSVA (tau 1, difference of absolute excursions) scored Hallmark 2020, KEGG Human 2021'+(outputs.planStars>=2?' and Reactome 2022 (Enrichr)':'')+' pathways with 10–500 matched variable genes. We compared the original study groups with '+test.method+' and BH adjustment. '+test.detail,
    results:summary+' The leading pathway was '+rows[0].name+' (mean score difference '+rows[0].delta.toFixed(3)+', adjusted P '+reportP(rows[0].q)+').'});
  return {summary,brief:hits.length+' / '+rows.length+' significant pathways'};
}

function hubSplits(hubs,vectors,position,start,nA){
  const groups=[];
  for(const gene of hubs){
    if(!position.has(gene))continue;
    const values=Array.from(vectors[position.get(gene)].values).slice(start);
    const median=cohortMedian(values);
    const labels=values.map(value=>Number(value>median));
    const high=labels.filter(Boolean).length,low=labels.length-high;
    if(Math.min(high,low)<(start?3:2))continue;
    const caseHigh=labels.slice(start?0:nA).filter(Boolean).length;
    const caseLow=labels.length-(start?0:nA)-caseHigh;
    const difference=caseHigh/high-caseLow/low;
    groups.push({gene,median,labels,low,high,caseHigh,caseLow,difference});
  }
  return groups;
}

async function planHubPathways(r,hubs,outputs) {
  const {gsvaQ,permutations}=outputs.cuts;
  const {vectors,position,pathways:allPathways,scores:allScores,samples}=await planGsvaMatrix(r,outputs);
  const keep=allPathways.map((p,i)=>p.library!=='Reactome'?i:-1).filter(i=>i>=0);
  const pathways=keep.map(i=>allPathways[i]),scores=keep.map(i=>allScores[i]);
  const groups=hubSplits(hubs,vectors,position,0,r.nA);
  if(!groups.length)throw Error('No expression split yielded at least two samples per group.');
  const caseGroups=r.nB>=10?hubSplits(hubs,vectors,position,r.nA,r.nA):[];
  const table=[['scope','stratifying_gene','n','median','n_low','n_high','comparison_low','comparison_high','comparison_fraction_difference','excluded_pathways']];
  const warning=groups.filter(g=>Math.abs(g.difference)>=.3);
  const details=g=>g.gene+' (high n='+g.high+', low n='+g.low+', median '+g.median.toFixed(3)+')';
  async function contrast(list,within){
    const scope=within?r.test+' only':'Full cohort';
    const offset=within?r.nA:0,n=samples.length-offset;
    for(const g of list)table.push([scope,g.gene,n,g.median,g.low,g.high,g.caseLow,g.caseHigh,g.difference,pathways.filter(path=>path.genes.has(g.gene)).length]);
    outputs.tsv(within?'GSVA-case-groups':'GSVA-groups',[['gene','median','n_low','n_high',...samples.slice(offset)],...list.map(g=>[g.gene,g.median,g.low,g.high,...g.labels])]);
    const blocks=r.design.repeated?[...r.design.blocks.values()].map(block=>block.filter(i=>i>=offset)).filter(x=>x.length).map(block=>({key:block.map(i=>+(i>=r.nA)).join(''),rows:block.map(i=>i-offset)})):null;
    const contrasts=await cohortPermutation(within?scores.map(row=>row.slice(offset)):scores,list,pathways,permutations,gsvaQ,blocks?.some(x=>x.rows.length>1)?blocks:null);
    if(!contrasts.length)return null;
    const key=within?'GSVA-case':'GSVA-permutation';
    outputs.tsv(key,[['gene','library','pathway','size','contains_gene','high_minus_low','p','padj','scope','n'],
      ...contrasts.map(row=>[row.gene,row.path.library,row.path.name,row.path.ids.length,row.path.genes.has(row.gene),row.value,row.p,row.q,scope,n])]);
    const hits=contrasts.filter(row=>row.pass);
    // Many contrasts reach the same minimum Monte Carlo P. Rank the text
    // and each plotted gene by the same secondary, absolute-effect rule.
    const ranked=contrasts.slice().sort((a,b)=>a.p-b.p||Math.abs(b.value)-Math.abs(a.value));
    const display=list.flatMap(group=>ranked.filter(row=>row.gene===group.gene)
      .slice(0,Math.max(1,Math.floor(14/list.length))));
    const lines=display.map(row=>({...row,label:row.gene+'  ·  '+row.path.name.replace(/^HALLMARK_/,'').replaceAll('_',' ')}));
    const canvas=effectPlot('Hub-stratified GSVA',scope+'   ·   n = '+n+'   ·   sets containing the splitting gene excluded'+(lines.some(x=>x.pass)?'   ·   * BH P < '+gsvaQ:''),lines,'GSVA score difference   ·   high minus low');
    const summary=scope+' (n = '+n+'): '+hits.length+' of '+contrasts.length+' contrasts met BH-adjusted P < '+gsvaQ+'.';
    await outputs.figure(canvas,key,scope+' (n = '+n+'). Median split by hub expression. Pathways containing the splitting gene were excluded. Within each hub, pathways are ordered by P then absolute difference.'+(lines.some(x=>x.pass)?' Asterisks mark BH-adjusted P < '+gsvaQ+'.':''));
    const lead=ranked[0];
    return {summary,lead,ties:ranked.filter(row=>row.p===lead.p).length,count:hits.length,total:contrasts.length};
  }
  const main=await contrast(groups,false);
  if(!main)throw Error('No eligible GSVA contrasts.');
  const {lead}=main;
  const leadingText=main.ties>1?
    main.ties+' contrasts shared the minimum permutation P of '+reportP(lead.p)+'. The largest absolute difference among them involved ':
    'The smallest permutation P ('+reportP(lead.p)+') involved ';
  const caution=warning.length?' For '+warning.map(g=>g.gene).join(', ')+', the proportion of '+r.test+' samples differed by at least 30 percentage points between strata. A median split may partly reproduce group labels or cell composition differences.':'';
  outputs.gsvaSummary=main.summary;
  const summary=main.summary+caution;
  outputs.notes.push({references:['gsva','hallmark','kegg'],methods:'We computed GSVA scores with empirical CDFs, tau 1 and the difference of the absolute positive and negative excursions. Hallmark 2020 and KEGG Human 2021 sets with 10–500 variable measured genes were included. The primary median split used the full cohort. For each hub we compared expression above the median against the remaining samples using '+permutations+' two-sided label permutations (seed 2026, add-one correction) of the mean score difference. '+(r.design.repeated?'For scopes containing repeated specimens, label vectors were exchanged between participant blocks with identical tissue patterns. ':'')+'Pathways containing the splitting gene were excluded. We applied BH correction across eligible contrasts separately for each scope. An absolute difference of at least 0.30 in the proportion of '+r.test+' samples triggered a composition flag.',
    results:main.summary+' '+groups.map(details).join(', ')+'. '+leadingText+lead.gene+' and '+lead.path.name+' (high minus low '+lead.value.toFixed(3)+', adjusted P '+reportP(lead.q)+').',
    discussion:'The gene-stratified pathway contrasts describe within-cohort associations.'+caution});
  const sensitivity=caseGroups.length?await contrast(caseGroups,true):null;
  outputs.tsv('GSVA-split-audit',table);
  const message=sensitivity?sensitivity.summary+' '+caseGroups.map(details).join(', ')+'.':'Within-group contrasts were unavailable under these sample-size and variability criteria.';
  outputs.notes.push({supplement:true,label:'Within-group pathway sensitivity',methods:'Sensitivity analysis within '+r.test+' (n = '+r.nB+') required at least 10 samples and at least three per stratum.'+(sensitivity?' We recomputed medians and permutations using the original full-cohort pathway scores. Pathways containing each splitting gene were excluded.':''),results:message});
  return {summary:summary+' '+message,brief:main.count+'/'+main.total+' full cohort'+(sensitivity?'   ·   '+sensitivity.count+'/'+sensitivity.total+' within group':''),version:'Empirical GSVA with label permutation'};
}

async function candidateInstrumentReader(profile) {
  if(profile.publicMR){
    const records=cells(await response('melanoma-instruments.tsv').then(r=>r.text())).slice(1);
    return async gene=>{
      const exp=new Map(),out=new Map();
      for(const [symbol,id,chr,pos,a,b,beta,se,p,ea,oa,by,sy] of records){
        if(symbol!==gene||!(+p<5e-8))continue;
        exp.set(id,{id,chr,pos:+pos,a,b,beta:+beta,se:+se,pvalue:+p});
        if(ea&&oa&&by&&+sy>0)out.set(id,{id,a:ea,b:oa,beta:+by,se:+sy});
      }
      return {exp,out};
    };
  }
  const token=enteredGwasToken($('rpToken').value.trim()||$('mrToken').value);
  const outcome=profile.outcome;
  const info=studyList(await openGwas('gwasinfo',{id:[outcome]},token));
  if(!info.some(row=>row.id===outcome))throw Error('Unknown outcome GWAS ID.');
  const loci=new Map(cells(await response('eqtlgen-cis-loci.tsv.gz').then(unzip)).map(([id,chr,pos])=>[id,{chr,pos:+pos}]));
  return async gene=>{
    const exposure=await mrExposure(gene);
    const locus=loci.get(exposure.slice(7));
    const exp=new Map(),out=new Map();
    if(exposure===outcome)throw Error('The exposure and outcome IDs must be different.');
    if(!locus)return {exp,out};
    const hits=await openGwas('tophits',{id:[exposure],pval:5e-8,r2:.001,kb:10000},token);
    for(const [id,snp] of mrApiRows(hits,exposure)){
      if(snp.pvalue!=null&&snp.pvalue<5e-8&&snp.chr===locus.chr&&Math.abs(snp.pos-locus.pos)<=1e6&&
        complements[snp.a]!==snp.b&&(snp.beta/snp.se)**2>10)exp.set(id,snp);
    }
    const ids=[...exp.keys()];
    for(let i=0;i<ids.length;i+=200){
      const data=await openGwas('associations',{id:[outcome],variant:ids.slice(i,i+200)},token);
      for(const [id,row] of mrApiRows(data,outcome))out.set(id,row);
    }
    return {exp,out};
  };
}

async function planCandidateMr(r,genes,profile,outputs) {
  const {minF,mrP}=outputs.cuts;
  const readInstruments=await candidateInstrumentReader(profile);
  const direction=new Map(advancedGenes(r).map(row=>[row.gene,row.fc]));
  const estimates=[],coverage=[['gene','instruments','harmonized','status']];
  let serviceError='';
  for(const [index,gene] of genes.entries()){
    message('researchRunStatus','MR · '+gene+'  '+(index+1)+' / '+genes.length);
    if(serviceError){coverage.push([gene,'','','Not queried after service error']);continue;}
    try{
      const {exp,out}=await readInstruments(gene);
      const rows=sharedVariants(exp,out,false).filter(x=>(x.bx/x.sx)**2>minF);
      coverage.push([gene,exp.size,rows.length,!exp.size?'No eligible instrument in source':!rows.length?'No aligned SNP above the F cutoff':'Estimated']);
      if(rows.length)estimates.push({gene,...mrEstimate(rows,minF)});
    }catch(error){
      coverage.push([gene,'','',error.message]);
      if(error.stopBatch)serviceError=error.message;
    }
  }
  outputs.tsv('MR-coverage',coverage);
  const {mrDiagnostics}=await analysisEngine();
  const diagnostics=await mrDiagnostics(estimates);
  const binary=profile.outcomeScale==='binary';
  const summaryTable=[['gene','outcome','method','SNPs','beta','SE','beta_low','beta_high','OR','OR_low','OR_high','P','bonferroni','min_F','Q','Q_df','Q_p','Egger_intercept','intercept_p','discovery_log2FC','concordant','confirmed']];
  const instruments=[['gene','snp','chr','pos_GRCh37','EA','OA','beta_X','se_X','p_X','beta_Y_aligned','se_Y','F']];
  for(const [i,row] of estimates.entries()){
    const {gene,method,beta,se,p,low,high,q}=row;
    const n=row.instruments.length,fc=direction.get(gene);
    const concordant=Math.sign(fc)===Math.sign(beta);
    row.adjusted=Math.min(1,p*genes.length);
    row.pass=concordant&&row.adjusted<mrP&&n>=2;
    const odds=binary?[beta,low,high].map(Math.exp):['','',''];
    const diagnosticsRow=diagnostics[i].map(v=>Number.isFinite(v)?v:'');
    summaryTable.push([gene,profile.outcome,method,n,beta,se,low,high,...odds,p,row.adjusted,Math.min(...row.instruments.map(v=>v.f)),
      n>=2?q:'',n>=2?n-1:'',...diagnosticsRow,fc,concordant,row.pass]);
    for(const x of row.instruments)instruments.push([gene,x.snp,x.chr,x.pos,x.a,x.b,x.bx,x.sx,x.px,x.by,x.sy,x.f]);
  }
  outputs.tsv('MR-estimates',summaryTable);
  outputs.tsv('MR-harmonized-instruments',instruments);
  const sorted=estimates.sort((a,b)=>a.p-b.p);
  const confirmed=sorted.filter(v=>v.pass),final=confirmed.slice(0,4).map(v=>v.gene);
  const ivw=estimates.filter(v=>v.instruments.length>=2);
  const summary='Of '+genes.length+' candidates, '+estimates.length+' yielded estimates ('+ivw.length+' IVW, '+(estimates.length-ivw.length)+' Wald ratio, '+(instruments.length-1)+' aligned SNPs). '+confirmed.length+' passed direction and Bonferroni criteria.';
  const source=profile.publicMR?'Whole-blood eQTLGen phase 1 summary statistics were paired by rsID and alleles with FinnGen R10 C3_MELANOMA_SKIN_EXALLC (GRCh38). Allele frequency f, signed Z and per-SNP sample size N gave approximate exposure SE = [2f(1−f)(N+Z²)]^−0.5 and beta = Z × SE. We used the European 1000 Genomes phase 3 panel (503 individuals, minor allele frequency > 0.01).':
    'The OpenGWAS gateway provided eQTLGen eqtl-a estimates and outcome '+profile.outcome+'. The exposure query used the European reference panel.';
  const lead=ivw[0];
  const diag=lead?summaryTable.find(row=>row[0]===lead.gene):null;
  const diagnosticText=diag?' The minimum F statistic was '+diag[13].toFixed(1)+' and Cochran’s Q was '+diag[14].toFixed(3)+' (P = '+reportP(diag[16])+').'+(diag[17]!==''?' The MR-Egger intercept was '+diag[17].toFixed(3)+' (P = '+reportP(diag[18])+').':''):'';
  const example=lead?' The leading IVW estimate for '+lead.gene+' was '+(binary?'OR '+Math.exp(lead.beta).toFixed(3):'beta '+lead.beta.toFixed(3))+' (95% CI '+[lead.low,lead.high].map(v=>(binary?Math.exp(v):v).toFixed(3)).join(' to ')+', P = '+reportP(lead.p)+', adjusted P = '+reportP(lead.adjusted)+').':'';
  if(estimates.length){
    const plot=effectPlot('Candidate-level Mendelian randomization','Fixed-effect IVW and single-variant Wald ratios   /   95% CI   /   * concordant IVW, Bonferroni P < '+mrP,
      sorted.map(v=>({...v,label:v.gene+'   ·   '+v.method,value:v.beta})),binary?'Outcome log odds per unit of expression':'Outcome effect per unit of expression');
    await outputs.figure(plot,'MR-forest','Harmonized gene expression estimates with 95% confidence intervals. Single-SNP Wald ratios are exploratory.');
  }
  outputs.notes.push({references:['mr','eqtlGen','egger',...(profile.publicMR?['finnGen']:[])],
    methods:source+' We restricted instruments to cis variants within 1 Mb of the gene center (GRCh37), P < 5 × 10⁻⁸, LD r² < 0.001 within 10 Mb and F > '+minF+'. Palindromic variants were removed and outcome alleles harmonized. Fixed-effect inverse-variance weighting (IVW) was primary. Single-instrument Wald ratios were descriptive. We evaluated Cochran’s Q with at least two instruments and the oriented MR-Egger intercept with at least three, where estimable. Direction agreement and IVW P < '+mrP+'/'+genes.length+' were required. At most four candidates were retained by P value.',
    results:summary+example+diagnosticText,
    discussion:'Whole-blood genetic instruments may have limited relevance to the sampled tissue. Instrument coverage and horizontal pleiotropy limit causal interpretation.'+(profile.publicMR?' We thank the participants and investigators of the FinnGen study.':'')});
  const failures=coverage.slice(1).filter(row=>row[1]==='');
  return {value:final,summary:summary+(failures.length?' '+failures.length+' query errors. '+failures[0][3]:''),status:failures.length?'partial':'completed',
    version:profile.publicMR?'eQTLGen phase 1 / FinnGen R10 / R stats':'OpenGWAS eqtl-a / R stats'};
}

async function pairedPublicInputs(profile,files,ref,test) {
  const tcga=state.bundledTcga&&state.tcga&&['TCGA-ESCA','TCGA-LIHC'].includes(state.source)&&
    !files.omics.cnv&&!files.omics.methylation&&!files.omics.mutation;
  const melanoma=state.bundledGeo&&state.source==='GSE15605'&&ref==='Normal skin'&&test==='Primary melanoma'&&
    profile.referenceN===16&&profile.comparisonN===46&&!files.external&&!profile.externalSource&&!profile.outcome&&profile.eqtlSource==='unknown';
  $('rpPublicBox').hidden=!(tcga||melanoma);
  if(!tcga&&!melanoma)return;
  $('rpPublicLabel').textContent=tcga?
    lng('二星使用 cBioPortal 配套肿瘤 CNV（部分基因）','Use matched tumor CNV from cBioPortal for two stars (selected genes)'):
    lng('三星使用 GSE3189（45 例黑色素瘤、7 例正常皮肤）及配套 eQTLGen × FinnGen R10 黑色素瘤位点数据，可直接运行。','Use GSE3189 (45 melanomas, 7 normal skin samples) and the bundled eQTLGen × FinnGen R10 melanoma instrument subset.');
  if(!$('rpPublic').checked)return;
  if(tcga){
    const name=state.source.toLowerCase()+'-cnv.tsv';
    files.omics.cnv=new File([await response(name+'.gz').then(unzip)],'cBioPortal-'+name);
    profile.publicCnv=true;
  }else{
    files.external=new File([await response('gse3189-direction.tsv.gz').then(unzip)],'GSE3189.tsv');
    Object.assign(profile,{publicMR:true,externalSource:'GSE3189 (GPL96, 45 melanomas and 7 normal skin samples, log2 transformed with a pseudocount of one, averaged over uniquely annotated probes, two-sided Welch tests)',externalN:52,
      outcome:'FinnGen R10 C3_MELANOMA_SKIN_EXALLC',outcomeScale:'binary',eqtlSource:'eQTLGen',eqtl:'declared'});
  }
}
