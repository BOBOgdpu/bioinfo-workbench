'use strict';

function clinicalKey(label){
  const key=label.trim().toLowerCase().replace(/[\s_\-:：.]+/g,'');
  if(/^(sample(id|name)?|样本(名|编号|id)?)$/.test(key))return 'sample';
  if(/^(group|组别|分组|组)$/.test(key))return 'group';
  if(/^(patient|subject|participant|donor|individual|患者|病人|受试者|供者|个体)(id|number|编号)?$/.test(key))return 'participant';
  if(/^(histology|histologic(al)?type|组织学(类型)?|病理类型)$/.test(key))return 'histology';
  if(/^(subtype|molecularsubtype|(分子)?亚型)$/.test(key))return 'subtype';
  return '';
}

function attachClinicalFields(samples,metadata){
  for(const field of metadata){
    const key=clinicalKey(field.label);
    if(['participant','histology','subtype'].includes(key)){
      samples.forEach((s,i)=>{s[key]=field.values[i];});
    }
  }
  for(const s of samples){
    for(const key of ['participant','histology','subtype']){
      const value=String(s[key]??'').trim();
      s[key]=/^(?:na|n\/a|none|null|unknown|missing|-|未知)$/i.test(value)?'':value;
    }
    s.participant ||= s.id.match(/^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})-\d\d/i)?.[1]?.toUpperCase()||'';
  }
}

function participantDesign(samples){
  const blocks=new Map(),ids=[];
  for(const [i,s] of samples.entries()){
    const key=s.participant?'subject:'+s.participant:'observation:'+i;
    if(!blocks.has(key))blocks.set(key,[]);
    blocks.get(key).push(i);
  }
  let paired=0,repeated=0,number=0;
  for(const rows of blocks.values()){
    ++number;
    rows.forEach(i=>{ids[i]=number;});
    if(rows.length>1)repeated++;
    if(new Set(rows.map(i=>samples[i].group)).size===2)paired++;
  }
  return {blocks,ids,paired,repeated,known:samples.filter(s=>s.participant).length};
}

const MIN_ORA_BACKGROUND=2000;
const DEG_STABILITY=.8;
const percent=(n,total)=>total?(100*n/total).toFixed(1)+'%':'not estimable';

function mappedGroups(r){
  const words={'病例':'Cases','病例组':'Cases','疾病组':'Cases','对照':'Controls','对照组':'Controls','正常':'Normal','正常组':'Normal','肿瘤':'Tumor','肿瘤组':'Tumor','处理组':'Treated','实验组':'Experimental'};
  const names=[r.ref,r.test].map((s,i)=>/[^\x00-\x7f]/.test(s)?(words[s]||['Reference group','Comparison group'][i]):s);
  if(names[0]===names[1])return ['Reference group','Comparison group'];
  return names;
}

function cohortRecord(r){
  const n=r.indices.length,minor=Math.min(r.nA,r.nB);
  const design=r.design;
  const sourceN=state.gdcEligible?state.gdcEligible[0]+state.gdcEligible[1]:state.samples.length;
  const imbalance=minor/n<.05?'Extreme imbalance (<5%) limits power and precision.':
    minor/n<.10?'Severe imbalance (<10%) limits power and precision.':'';
  const lowCounts=r.method!=='limma'&&(n<20||minor<5);
  const warnings=[imbalance,lowCounts?'Small count cohort (n < 20 or either group < 5). Interpret estimates cautiously.':''].filter(Boolean).join(' ');
  const balance=r.nA===r.nB?'Balanced groups ('+percent(minor,n)+' each).':
    'The smaller group ('+(r.nA<r.nB?r.ref:r.test)+') contributed '+minor+' samples ('+percent(minor,n)+').';
  const summary='Of '+sourceN+' input samples, '+(sourceN-n)+' were excluded and '+n+' were analyzed ('+r.ref+', n = '+r.nA+' and '+r.test+', n = '+r.nB+'). '+
    (design.known?design.paired+' participants contributed both groups. ':'Paired participants: 0 identified (participant IDs unavailable). ')+balance+(warnings?' '+warnings:'');
  return {sourceN,groupCap:state.gdcCap||undefined,loaded:state.samples.length,excluded:sourceN-n,n,paired:design.paired,repeated:design.repeated,identified:design.known,
    referenceN:r.nA,comparisonN:r.nB,minor,minorityPercentage:percent(minor,n),fit:r.fitInfo,warnings,summary};
}

function compositionAudit(r){
  const samples=r.indices.map(i=>state.samples[i]);
  const rows=[['variable','group','level','n','group_n','percentage']];
  const descriptions=[];
  for(const field of ['histology','subtype']){
    if(!samples.some(s=>s[field]))continue;
    for(const group of [r.ref,r.test]){
      const subset=samples.filter(s=>s.group===group),counts=new Map();
      for(const s of subset){
        const level=s[field]||'Missing';
        counts.set(level,(counts.get(level)||0)+1);
      }
      for(const [level,n] of counts)rows.push([field,group,level,n,subset.length,percent(n,subset.length)]);
      const sorted=[...counts].filter(([level])=>level!=='Missing').sort((a,b)=>b[1]-a[1]);
      descriptions.push(group+' '+field+': '+(subset.length-(counts.get('Missing')||0))+'/'+subset.length+' annotated'+
        (sorted.length?', '+sorted.length+' categories, most frequent '+sorted[0][0]+' (n = '+sorted[0][1]+')':''));
    }
  }
  return {rows,results:descriptions.join('. ')+(descriptions.length?'.':''),
    limitation:(descriptions.length?'Available histology or subtype annotations were summarized by group without covariate adjustment.':
      'Histology and subtype annotations were unavailable. The cohort may contain distinct histologies or subtypes that were neither assessed nor adjusted for.')+
      ' The pooled contrast cannot establish a shared mechanism across subtypes.'};
}

// Two balanced, complementary selections of actual tissues. Neither replaces the primary fit.
function tissueSelections(r){
  const samples=r.indices.map(i=>state.samples[i]),a=new Set(),b=new Set();
  const ordered=[...r.design.blocks.values()].map(rows=>rows.slice().sort((i,j)=>samples[i].id.localeCompare(samples[j].id)))
    .sort((x,y)=>samples[x[0]].id.localeCompare(samples[y[0]].id));
  const random=cohortRandom(2026);
  cohortShuffle(ordered,random);
  let arm=random(2);
  for(const rows of ordered){
    const ref=rows.filter(i=>i<r.nA),test=rows.filter(i=>i>=r.nA);
    if(ref.length&&test.length){
      a.add(r.indices[arm?ref[0]:test[0]]);
      b.add(r.indices[arm?test[0]:ref[0]]);
      arm=1-arm;
    }else{
      a.add(r.indices[rows[0]]);
      b.add(r.indices[rows.at(-1)]);
    }
  }
  return [a,b];
}

async function tissueSensitivity(r,outputs,designs){
  const sizes=designs.map(set=>{
    const ref=[...set].filter(i=>state.samples[i].group===r.ref).length;
    return [ref,set.size-ref];
  });
  const primary=advancedGenes(r).filter(x=>x.call);
  if(Math.min(...sizes.flat())<2){
    return {estimated:false,sizes,result:'Selection sensitivity was not estimable because a complementary sample set had fewer than two observations in a group. DEG findings are exploratory.'};
  }
  const arms=[];
  for(const indices of designs){
    const fit=await runDifferential({indices,fold:true,strict:r.operator==='<',alpha:r.alpha,effect:r.effect,
      planner:!!r.autoContrast,autoContrast:r.autoContrast});
    arms.push(new Map(advancedGenes(fit).map(row=>[row.gene,row])));
  }
  let first=0,swapped=0,both=0;
  const rows=[['gene','primary_log2FC','primary_padj','A_log2FC','A_padj','B_log2FC','B_padj','A_same_direction_DEG','B_same_direction_DEG','both']];
  for(const {gene,fc,q,call} of primary){
    const [a,b]=arms.map(arm=>arm.get(gene)),x=a?.call===call,y=b?.call===call;
    first+=Number(x);swapped+=Number(y);both+=Number(x&&y);
    rows.push([gene,fc,q,a?.fc??'NA',a?.q??'NA',b?.fc??'NA',b?.q??'NA',x,y,x&&y]);
  }
  outputs.tsv('tissue-switch-DEG',rows);
  const total=primary.length;
  const exploratory=total>0&&both/total<DEG_STABILITY;
  const summary=total?(r.design.paired?'After the tissue swap, ':'After switching same-group repeats, ')+swapped+' of '+total+' primary DEGs ('+percent(swapped,total)+') retained significance, effect size threshold and direction. '+both+' ('+percent(both,total)+') passed in both selections.'+
    (exploratory?' Retention across both selections was below 80%, so the DEG list is exploratory.':''):'Selection sensitivity could not be quantified because the primary list contained no DEGs.';
  const result='Selection A and the switched selection B included '+sizes.map(s=>s.join('/')).join(' and ')+' samples (reference/comparison), respectively. '+first+' primary DEGs passed with concordant direction in A. '+summary;
  return {estimated:true,sizes,first,swapped,both,total,exploratory,summary,result};
}

async function assessSelection(r,outputs,selections=tissueSelections(r)){
  try{
    r.cohort.sensitivity=await tissueSensitivity(r,outputs,selections);
  }catch(error){
    r.cohort.sensitivity={estimated:false,result:'Selection sensitivity could not be estimated. Interpret the DEG findings as exploratory.',reason:error.message};
  }
}

async function recordCohort(r,outputs,mark){
  const c=r.cohort,d=r.design;
  const designLabel=engineMethod(r.method)+' '+r.version;
  const selections=d.repeated?tissueSelections(r):[];
  const included=new Set(r.indices);
  outputs.tsv('samples',[['sample','group','participant','histology','subtype'],...r.indices.map(i=>{
    const s=state.samples[i];return [s.id,s.group,s.participant,s.histology,s.subtype];
  })]);
  outputs.tsv('participant-selection',[['sample','participant','group','primary','reason',...(d.repeated?['selection_A','switched_B']:[])],
    ...state.samples.map((s,i)=>[s.id,s.participant,s.group,included.has(i),included.has(i)?'in contrast':'outside contrast',...selections.map(set=>set.has(i))])]);
  outputs.tsv('group-labels',[['contrast','original','display'],['reference',r.ref,reportText(r.ref)],['comparison',r.test,reportText(r.test)]]);
  mark('Final cohort','completed',c.sourceN,'All eligible tissues · minority alerts <10% and <5%',designLabel,c.summary+' '+r.fitInfo,'Sampling and design');
  if(r.method!=='limma'){
    mark('Count preprocessing','completed',state.matrix.rows.length,'Total count ≥ 10',designLabel,countProtocol(r)+(c.warnings?' '+c.warnings:''),'Normalization');
    if(r.deseqLocal===false)mark('DESeq2 environment','completed','Local installation','Optional package','WebR','Environment limitation: DESeq2 unavailable locally. Offline use requires a compatible installation. The requested voom model ran independently.','Environment check');
  }
  const clinical=compositionAudit(r);
  if(clinical.results){
    outputs.tsv('clinical-composition',clinical.rows);
    mark('Clinical composition','completed',c.n,'Group-wise counts with missing category','Metadata',clinical.results,'Descriptive only');
  }
  if(d.repeated){
    message('researchRunStatus',lng('正在交换实际组织，复算两次差异分析…','Refitting two complementary tissue selections…'));
    await assessSelection(r,outputs,selections);
    const s=c.sensitivity;
    mark('Paired tissue sensitivity',s.estimated?'completed':'unavailable',c.n,'Two complementary selections · concordant DEG retention ≥80%',designLabel,s.result+' '+(s.reason||''),'Sensitivity only');
  }
  const {sensitivity,summary,...record}=c;
  const fields={...record,reference:r.ref,comparison:r.test,measured_symbols:advancedGenes(r).length,primary_DEG:r.mapping.n,
    up:r.mapping.up,down:r.mapping.down,retained_A:sensitivity?.first??'NA',retained_switched:sensitivity?.swapped??'NA',retained_both:sensitivity?.both??'NA',
    dual_retention_cutoff:DEG_STABILITY,retention_below_cutoff:sensitivity?.total?sensitivity.exploratory:'NA',
    retained_switched_pct:sensitivity?.total?percent(sensitivity.swapped,sensitivity.total):'NA',
    retained_both_pct:sensitivity?.total?percent(sensitivity.both,sensitivity.total):'NA'};
  outputs.tsv('selection-summary',[Object.keys(fields),Object.values(fields)]);
}

function countProtocol(r){
  if(pythonPlan()&&r.method==='voom')return 'We removed features with fewer than 10 total counts. Python estimated observation-level precision weights from the mean–variance trend using prefilter library totals without TMM rescaling.'+
    (r.fitInfo.includes('blocked')?' We re-estimated weights with the consensus participant correlation.':'');
  return r.method==='voom'?'Features with fewer than 10 total counts were removed. Normalization used prefilter library totals (no TMM rescaling) and voom observation-level precision weights.'+
    (r.fitInfo.includes('blocked')?' We re-estimated voom weights with the consensus participant correlation.':''):
    'DESeq2 used size-factor normalization after retaining features with at least 10 total counts.';
}

// Inference uses participant/group means. Fractions and eigengenes stay available per specimen.
function scoreDesign(r) {
  const d=r.design;
  const blocks=Array.from(d.blocks.values(),indices=>[
    indices.filter(i=>i<r.nA),indices.filter(i=>i>=r.nA)
  ]);
  const [a,b]=[0,1].map(group=>blocks.filter(pair=>pair[group].length).length);
  if(Math.min(a,b)<2)throw Error('At least two participants per group are required.');
  const complete=d.paired===blocks.length;
  const clustered=d.repeated>0&&!complete;
  const label=complete?'Paired t':clustered?'Participant CR2':'Independent';
  const unit=' Within-participant replicates were averaged separately for each group.';
  const method=complete?'We tested within-participant differences using two-sided paired t tests. Correlations used participant-centered values.'+unit:
    clustered?'We tested group contrasts using participant-clustered CR2 standard errors and Satterthwaite degrees of freedom under working independence.'+unit+
      ' The primary contrast included paired and unpaired participants. We additionally summarized within-pair changes where estimable.':'';
  const detail=method+(clustered&&d.paired>1?' The paired subset used two-sided paired t tests and a separate BH correction.':'')+
    (clustered||complete?' Zero-variance contrasts were assigned P = 1 for screening.':'');
  return {blocks,paired:d.paired,a,b,complete,clustered,label,method,detail};
}

function participantContrast(values,design) {
  const {blocks,a,b,paired,complete}=design;
  const pairs=blocks.map(pair=>pair.map(indices=>indices.length?avg(indices.map(i=>values[i])):null));
  const means=[0,1].map(g=>avg(pairs.flatMap(row=>row[g]===null?[]:[row[g]])));
  const delta=means[1]-means[0];
  const diffs=pairs.flatMap(([x,y])=>x===null||y===null?[]:[y-x]);
  const within=paired?avg(diffs):NaN;
  const squares=diffs.reduce((sum,d)=>sum+d*d,0);
  const withinR=paired>1&&squares>0?within/Math.sqrt(squares/paired):NaN;
  const pairSE=paired>1?Math.sqrt(diffs.reduce((sum,d)=>sum+(d-within)**2,0)/(paired*(paired-1))):NaN;
  let variance=0,residual=0;
  const scaleA=1/Math.sqrt(a*(a-1)),scaleB=1/Math.sqrt(b*(b-1));
  for(const [x,y] of pairs){
    const u=x===null?0:x-means[0],v=y===null?0:y-means[1];
    // For two disjoint group indicators the CR2 leverage adjustment is diagonal.
    variance+=(v*scaleB-u*scaleA)**2;
    residual+=u*u+v*v;
  }
  // Satterthwaite df = trace(K)^2 / trace(K^2) for the residual quadratic form.
  const cross=paired*(1-1/a-1/b+paired/(a*b));
  const traceSq=(a-1)*scaleA**4+(b-1)*scaleB**4+2*cross*scaleA**2*scaleB**2;
  const df=complete?paired-1:(1/a+1/b)**2/traceSq;
  const se=complete?pairSE:Math.sqrt(variance);
  const between=delta*delta*a*b/(a+b);
  const marginal=between+residual>0?Math.sign(delta)*Math.sqrt(between/(between+residual)):NaN;
  return {reference:means[0],comparison:means[1],delta,r:complete?withinR:marginal,
    df,se,within,withinR,pairSE};
}

async function testParticipantScores(rows,r,immune=false) {
  const design=scoreDesign(r);
  const {paired,blocks,a,b,clustered,complete}=design;
  const method=r.design.repeated?design.label:immune?'Wilcoxon rank sum':'Pearson';
  const pairs=[];
  const labels=r.indices.map((_,i)=>Number(i>=r.nA));
  const estimates=r.design.repeated&&rows.length
    ?await (await analysisEngine()).participantContrasts(rows.map(row=>Array.from(row.values)),design.blocks):null;
  let estimateIndex=0;
  for(const row of rows){
    if(row.values.length!==r.indices.length||!row.values.every(Number.isFinite))throw Error('Scores and samples must match exactly.');
    row.rawR=immune?NaN:pearson(row.values,labels);
    if(!r.design.repeated){
      row.r=row.rawR;
      row.df=immune?NaN:labels.length-2;
      if(!immune)pairs.push([row.r*Math.sqrt(row.df/Math.max(1-row.r**2,1e-14)),row.df]);
      continue;
    }
    Object.assign(row,estimates[estimateIndex++]);
    pairs.push([row.se>0?row.delta/row.se:NaN,row.df]);
    if(paired>1)pairs.push([row.pairSE>0?row.within/row.pairSE:NaN,paired-1]);
  }
  if(!r.design.repeated&&immune)await testScoreGroups(rows,r.nA);
  else{
    const {contrastTails}=await analysisEngine();
    const tails=await contrastTails(pairs);
    let pos=0;
    for(const row of rows){
      row.p=tails[pos++];
      if(paired>1)row.withinP=tails[pos++];
    }
    adjust([...rows]);
    if(paired>1)adjust(rows.map(row=>({row,p:row.withinP}))).forEach(x=>x.row.withinQ=x.q);
  }
  const header=['test','participants','paired_participants','reference_participants','comparison_participants','df','SE_delta','pair_delta','pair_r','pair_p','pair_BH'];
  const fields=row=>[method,blocks.length,paired,a,b,...[row.df,row.se,row.within,row.withinR,row.withinP,row.withinQ].map(x=>Number.isFinite(x)?x:'NA')];
  return {method,detail:design.detail,header,fields,clustered,complete};
}

async function moduleGroupTests(r,eigengenes,limit=.05) {
  const [header,...samples]=cells(eigengenes);
  const byId=new Map(samples.map(row=>[row[0],row]));
  if(byId.size!==samples.length)throw Error('Duplicate samples in module eigengenes.');
  const ordered=(r.sampleIds||r.indices.map(i=>state.samples[i].id)).map(id=>byId.get(id));
  const rows=header.slice(1).map((name,j)=>({name,values:ordered.map(row=>Number(row?.[j+1]))}));
  if(!rows.length)return null;
  const test=await testParticipantScores(rows,r);
  const selected=rows.filter(x=>x.r>0&&x.p<limit).sort((a,b)=>b.r-a.r)[0];
  const type=test.complete?'Within-participant r':test.clustered?'Marginal r':'Pearson r';
  const showPairs=test.clustered&&r.design.paired>=2;
  const description=(test.complete?'Within-participant correlations':test.clustered?'Marginal point-biserial correlations with participant-clustered tests':'Pearson correlations')+
    ' between module eigengenes and the binary group indicator. '+(test.clustered?'The primary test used participant-clustered CR2 standard errors. ':'')+
    (showPairs?'The second column shows the within-participant sensitivity analysis for '+r.design.paired+' complete pairs. Only the primary test determined module selection. ':'')+
    'P values are two-sided. BH correction covers all tested modules separately for each analysis.';
  const table=[['module','r','n','selected','p','padj','raw_sample_r','delta',...test.header],
    ...rows.map(x=>[x.name,Number.isFinite(x.r)?x.r:'NA',r.indices.length,x===selected?'TRUE':'FALSE',x.p,x.q,
      Number.isFinite(x.rawR)?x.rawR:'NA',x.delta??avg(x.values.slice(r.nA))-avg(x.values.slice(0,r.nA)),...test.fields(x)])];
  return {...test,type,description,table,showPairs,selected,
    byModule:new Map(rows.map(row=>[row.name.replace(/^ME/,'M'),row]))};
}
