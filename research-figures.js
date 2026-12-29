'use strict';

function protocolGroup(name) {
  if(name.startsWith('Docking'))return 'supp-docking';
  const groups = {
    composition: ['immune-differences','immune-boxes','estimate','immune-all-boxes'],
    network: ['WGCNA-power','WGCNA-networkTree','WGCNA-networkTrait'],
    selection: ['STRING-PPI','Hub-UpSet','Hub-expression','CV-weights'],
    validation: ['CV-ROC','CV-PR','CV-calibration','CV-DCA'],
    interpretation: ['immune-correlations','TF-activity','TRRUST-network'],
    'supp-patterns': ['immune-heat','WGCNA-networkHeat'],
    'supp-function': ['DEG-bp','DEG-kegg','GSEA-hallmark','GSEA-kegg','GSEA-reactome','GSVA-permutation','GSVA-case','GSVA-phenotype']
  };
  return Object.keys(groups).find(key=>groups[key].includes(name)) ||
    'supp-'+(name.startsWith('CCP')?'consensus':name);
}

function inspectPca(r,outputs){
  const flags=r.indices.map(()=>false);
  const rows=[['sample','group','PC1','PC2','robust_z1','robust_z2','flag']];
  for(const [start,end] of [[0,r.nA],[r.nA,r.indices.length]]){
    const axes=[0,1].map(axis=>{
      const values=r.pca.slice(start,end).map(point=>point[axis]);
      const center=cohortMedian(values);
      const scale=1.4826*cohortMedian(values.map(x=>Math.abs(x-center)));
      return values.map(x=>scale>1e-10?(x-center)/scale:null);
    });
    for(let i=start;i<end;i++){
      const sample=state.samples[r.indices[i]];
      const scores=axes.map(a=>a[i-start]);
      flags[i]=scores.some(z=>z!==null&&Math.abs(z)>3.5);
      rows.push([sample.id,sample.group,...r.pca[i],...scores,flags[i]]);
    }
  }
  outputs.tsv('PCA-influence',rows);
  outputs.flags=flags;
  const count=flags.filter(Boolean).length;
  const byGroup=[{group:r.ref,n:r.nA,flagged:flags.slice(0,r.nA).filter(Boolean).length},
    {group:r.test,n:r.nB,flagged:flags.slice(r.nA).filter(Boolean).length}];
  r.flagSummary=count?'PCA flags: '+byGroup.map(g=>g.group+' '+g.flagged+'/'+g.n).join(', ')+'.':'PCA flagged no samples.';
  const minority=byGroup.find(g=>g.n<flags.length/2);
  const overlap=[0,1].every(axis=>{
    const a=r.pca.slice(0,r.nA).map(x=>x[axis]),b=r.pca.slice(r.nA).map(x=>x[axis]);
    return Math.max(Math.min(...a),Math.min(...b))<=Math.min(Math.max(...a),Math.max(...b));
  });
  const breakdown=byGroup.map(g=>g.flagged+' of '+g.n+' '+g.group+' samples ('+(100*g.flagged/g.n).toFixed(1)+'%)').join(' and ');
  const imbalance=minority&&minority.n/flags.length<.2?
    'The smaller group ('+minority.group+') comprised '+minority.n+' of '+flags.length+' samples ('+(100*minority.n/flags.length).toFixed(1)+'%). '+minority.flagged+' of those '+minority.n+' samples ('+(100*minority.flagged/minority.n).toFixed(1)+'%) were flagged. Estimates of immune differences and module associations may be sensitive to individual observations in this group. ':'';
  outputs.notes.push({methods:'We flagged observations more than 3.5 scaled median absolute deviations (scale factor 1.4826) from their group median along PC1 or PC2. Axes with zero spread were skipped. All samples were retained.',
    results:'PCA served as sample quality control.'+(overlap?' The groups overlapped in their marginal ranges on both PC1 and PC2.':'')+' The screen flagged '+count+' of '+flags.length+' samples for review'+(count?' including '+breakdown:'')+'.',
    discussion:imbalance+(count?'Excluding flagged observations from fixed-score analyses assesses their influence without repeating feature selection.':'')});
  return count;
}

async function moduleSensitivity(eigengenes,r,outputs,module){
  if(!outputs.flags?.some(Boolean)||module==='none')return '';
  const column=eigengenes[0].indexOf(module);
  const byId=new Map(eigengenes.slice(1).map(row=>[row[0],Number(row[column])]));
  const x=[],indices=[];
  r.indices.forEach((id,j)=>{
    if(outputs.flags[j])return;
    const value=byId.get(state.samples[id].id);
    if(Number.isFinite(value)){x.push(value);indices.push(id);}
  });
  const design=participantDesign(indices.map(i=>state.samples[i]));
  const nA=indices.filter(i=>state.samples[i].group===r.ref).length;
  if([true,false].some(group=>new Set(design.ids.filter((_,i)=>(i<nA)===group)).size<2))
    return ' Too few participants remained for the PCA sensitivity analysis.';
  const row={values:x};
  const test=await testParticipantScores([row],{indices,design,nA});
  const cor=row.r;
  if(!Number.isFinite(cor))return '';
  outputs.tsv('WGCNA-influence',[['module','retained_n','fixed_ME_r','p',...test.header],[module,x.length,cor,row.p,...test.fields(row)]]);
  return ' Omitting flagged samples from the fixed eigengene correlation gave r = '+cor.toFixed(3)+' (n = '+x.length+').';
}

async function differentialPathways(genes,library,outputs){
  const [label,path]=libraries[library];
  const result=await bulkOra(genes,await response(path).then(res=>res.text()),'all');
  result.library=library;
  result.strict=true;
  const {size,count,terms}=result,cut=outputs.cuts.oraQ;
  outputs.tsv('DEG-'+library,[['term','measured_size','overlap','p','padj','genes'],
    ...terms.map(t=>[t.name,t.size,t.overlap.length,t.p,t.q,t.overlap.join(';')])]);
  const lead=terms.find(t=>t.overlap.length);
  if(lead){
    const {canvas}=planCanvas(label,'');
    drawOra(result,canvas,cut);
    await outputs.figure(canvas,'DEG-'+library,label+' over-representation. Point size indicates overlap and position shows −log₁₀ BH-adjusted P.');
  }
  const significant=terms.filter(t=>t.q<cut).length;
  const summary=label+' yielded '+significant+' of '+terms.length+' terms at BH-adjusted P < '+cut+'.';
  outputs.notes.push({references:[library==='bp'?'go':'kegg','enrichr','bh'],
    methods:'We tested '+count+' differential genes against '+size+' measured symbols using one-sided hypergeometric tests with BH correction across eligible '+label+' terms. Enrichment provided functional context only.',
    results:summary+(lead?' The leading overlap was '+lead.name+' ('+lead.overlap.length+' genes, adjusted P = '+reportP(lead.q)+').':'')});
  return {summary,brief:significant+' / '+terms.length+' terms at BH P < '+cut};
}

async function selectionFigures(r,genes,ranking,protocol,outputs){
  const {table,selected,intersection}=ranking;
  const labels=table[0].slice(2,2+protocol.algorithms).map(s=>s.replace(' estimated',''));
  const membership=table.slice(1).map(row=>({
    gene:row[0],bits:row.slice(-labels.length).map(rank=>+(rank<=protocol.top))
  }));
  outputs.tsv('Hub-membership',[['gene',...labels,'strict_overlap','retained'],
    ...membership.map(({gene,bits})=>[gene,...bits,bits.every(Boolean),selected.includes(gene)])]);
  const patterns=new Map();
  for(const {gene,bits} of membership){
    if(!bits.some(Boolean))continue;
    const key=bits.join('');
    if(!patterns.has(key))patterns.set(key,{bits,genes:[]});
    patterns.get(key).genes.push(gene);
  }
  const sets=[...patterns.values()].sort((a,b)=>Number(b.bits.every(Boolean))-Number(a.bits.every(Boolean))||b.genes.length-a.genes.length);
  outputs.tsv('Hub-exclusive-overlaps',[[...labels,'size','genes'],...sets.map(s=>[...s.bits,s.genes.length,s.genes.join(';')])]);
  const cols=sets.slice(0,18);
  const {canvas,ctx}=extraFigure('Network rank intersections',membership.length+' connected genes   ·   Top '+protocol.top+' per method   ·   '+intersection.length+' shared   ·   '+selected.length+' retained');
  const left=375,width=975/Math.max(1,cols.length),base=674;
  const barWidth=Math.min(148,width*.58);
  const maximum=Math.max(1,...cols.map(s=>s.genes.length));
  const gap=Math.min(134,454/labels.length),y=i=>942+(i-(labels.length-1)/2)*gap;
  ctx.font='bold 27px Arial';ctx.fillStyle='#334a62';ctx.textAlign='right';
  ctx.fillText('Exclusive count',left-32,250);
  ctx.fillText('Method  /  selected',left-32,base-14);
  labels.forEach((label,i)=>{
    ctx.fillStyle=i%2?'#ffffff':'#f1f5f8';ctx.fillRect(70,y(i)-gap/2,1300,gap);
    ctx.fillStyle='#223d53';ctx.fillText(label,259,y(i)+9,188);
    ctx.fillStyle='#16776f';ctx.fillText(membership.filter(s=>s.bits[i]).length,339,y(i)+9);
  });
  ctx.textAlign='center';
  cols.forEach(({bits,genes},j)=>{
    const x=left+(j+.5)*width,h=genes.length/maximum*422;
    const color=bits.every(Boolean)?'#c75532':'#176e85';
    ctx.fillStyle=color;ctx.fillRect(x-barWidth/2,base-h,barWidth,h);
    ctx.fillText(genes.length,x,base-h-15);
    ctx.strokeStyle=color;ctx.lineWidth=6;
    ctx.beginPath();ctx.moveTo(x,y(bits.indexOf(1)));ctx.lineTo(x,y(bits.lastIndexOf(1)));ctx.stroke();
    bits.forEach((hit,i)=>{
      ctx.fillStyle=hit?color:'#d6e0e6';
      ctx.beginPath();ctx.arc(x,y(i),hit?15:9,0,Math.PI*2);ctx.fill();
    });
  });
  ctx.font='bold 28px Arial';ctx.fillStyle='#a44128';
  const lines=[];
  let line='Strict overlap   ·   ';
  for(const gene of intersection){
    const next=line+(line.endsWith(' ')?'':' / ')+gene;
    if(ctx.measureText(next).width>1290){
      lines.push(line);
      line=gene;
    }else line=next;
  }
  lines.push(intersection.length?line:'No gene shared across all lists');
  if(lines.length>3)lines.splice(2,lines.length-2,'Full list of '+intersection.length+' genes in the topology intersection table');
  lines.forEach((text,i)=>ctx.fillText(text,720,1239+(i-(lines.length-1)/2)*33,1300));
  ctx.font='bold 31px Arial';
  ctx.fillText(selected.length?'Retained   ·   '+selected.join(' / '):'',720,1314,1280);
  ctx.font='26px Arial';ctx.fillStyle='#486077';
  ctx.fillText('Each column counts one exact membership pattern   ·   '+cols.length+' of '+sets.length+' patterns shown',720,1355);
  ctx.font='25px Arial';
  ctx.fillText(topologyName(protocol.algorithms),720,1390,1320);
  await outputs.figure(canvas,'Hub-UpSet','UpSet of '+topologyName(protocol.algorithms)+'. Each column is an exclusive pattern. Red shows the strict intersection ('+intersection.length+' genes). Ranks, membership and retention decisions are tabulated for all shared genes.');
  if(!selected.length)return;
  const stats=new Map(genes.map(row=>[row.gene,row]));
  const rows=planExpression(r,r.indices,selected).map(row=>({...row,p:stats.get(row.name).p,q:stats.get(row.name).q}));
  outputs.tsv('Hub-expression',[['gene','feature','log2FC','p','BH',...r.indices.map(i=>state.samples[i].id)],
    ...rows.map(x=>[x.name,stats.get(x.name).id,stats.get(x.name).fc,x.p,x.q,...x.values])]);
  const box=planCanvas('Hub expression','').canvas;
  drawScoreBoxplots(box,'Hub gene expression','Full cohort   ·   differential test and feature-wide BH correction',r.method==='limma'?'Expression (log₂)':'log₂ CPM',rows,r.nA,r.ref,r.test);
  await outputs.figure(box,'Hub-expression','Full-cohort expression of '+selected.join(', ')+'. P values and BH adjustment come from the original differential tests. These genes were selected in the same cohort.');
}

async function modelWeights(weights,outputs){
  outputs.tsv('CV-weights',[['fold','gene','feature','training_mean','training_sd','coefficient','intercept'],...weights]);
  const names=[...new Set(weights.map(row=>row[1]))];
  if(!names.length)return '';
  const {canvas,ctx}=extraFigure('Features in held-out prediction','Training-fold coefficients   ·   standardized log odds per SD   ·   comparison vs reference');
  const scale=Math.max(.001,...weights.map(w=>Math.abs(w[5])));
  const dy=Math.min(134,985/names.length);
  const x=k=>410+(k-1)*180;
  const counts=[];
  ctx.fillStyle='#1b374b';ctx.font='bold 29px Arial';
  for(let fold=1;fold<=5;fold++)ctx.fillText('Fold '+fold,x(fold),234);
  ctx.fillText('Fits',1300,234);
  names.forEach((gene,i)=>{
    const y=276+(i+.5)*dy;
    const entries=weights.filter(row=>row[1]===gene);
    counts.push(gene+' ('+entries.length+'/5)');
    ctx.fillStyle='#213c52';ctx.font='bold '+Math.min(31,dy*.62)+'px Arial';
    ctx.textAlign='right';ctx.fillText(gene,298,y+10,249);ctx.textAlign='center';
    ctx.fillText(entries.length+'/5',1300,y+10);
    for(let k=1;k<=5;k++){
      const row=entries.find(row=>row[0]===k);
      const v=row?.[5];
      ctx.fillStyle=row?(v>0?'#b84932':'#19648c'):'#ecf0f3';
      ctx.globalAlpha=row?(.1+.9*Math.abs(v)/scale):1;
      ctx.fillRect(x(k)-87,y-dy/2+2,174,dy-4);
      ctx.globalAlpha=1;
      ctx.fillStyle=row&&Math.abs(v)>.57*scale?'white':'#1a3749';
      ctx.fillText(row?(v>0?'+':'')+v.toFixed(3):'–',x(k),y+9);
    }
  });
  ctx.font='27px Arial';ctx.fillStyle='#38556b';
  ctx.fillText('Blue   negative      /      Rust   positive      /      Dash   omitted from the fold',720,1340);
  await outputs.figure(canvas,'CV-weights','Standardized ridge coefficients and training-fold selection counts. Coefficients describe model direction, not separate contributions to AUC.');
  return ' Fold-specific predictors were '+counts.join(', ')+'.';
}


// Full-cohort discovery and contextual analyses branch from the same
// expression matrix. The CV lane has its own fold-specific discovery.
function studyWorkflow(r,protocol,highlights,hubs,flagged,outputs){
  const mapping=r.mapping;
  const context=[
    ['GO / KEGG enrichment','GO / KEGG'],
    ['GO biological process',libraries.bp[0]],
    ['KEGG pathways',libraries.kegg[0]],
    ['LM22 deconvolution','Immune composition'],
    ['ESTIMATE','ESTIMATE'],
    ['Hallmark GSEA','GSEA hallmark'],['KEGG GSEA','GSEA kegg'],['Reactome GSEA','GSEA reactome'],
    ['Orthogonal immune scores','Orthogonal immune signatures'],
    ['xCell enrichment','xCell enrichment'],
    ['Global TF activity','Global inferred TF activity differences (DoRothEA)'],
    ['Phenotype GSVA','GSVA by original phenotype'],
    ['TIDE immune escape','TIDE'],
    ['Consensus clustering','ConsensusClusterPlus'],
    ['CMap / LINCS','CMap / LINCS']
  ].filter(([,key])=>highlights.has(key));
  const downstream=[
    ['Bootstrap stability','Internal bootstrap stability'],
    ['Full-pipeline bootstrap','Full-pipeline bootstrap feature selection'],
    ['Hub GSVA · significant contrasts','Hub-stratified GSVA'],
    ['Hub–immune correlations','Hub–immune association'],
    ['TF hypotheses','TRRUST hypotheses'],
    ['CollecTRI activity / Hub links','CollecTRI TF activity and Hub annotation'],
    ['DGIdb','DGIdb associations'],
    ['ceRNA links','ceRNA'],
    ['Hub collinearity','Hub collinearity and truncation'],
    ['Focused phenotype','Focused phenotype score']
  ].filter(([,key])=>highlights.has(key));
  if(protocol.layout!=='branches'){
    const c=r.cohort,cv=outputs.validation;
    const items=[
      ['Samples',r.ref+' (n='+r.nA+') vs '+r.test+' (n='+r.nB+')'],
      ['Quality control',c.sourceN+' input · '+c.excluded+' excluded · '+c.paired+' paired · PCA flags: '+flagged],
      [enginePlotLabel(r,false)+' · BH P '+r.operator+' '+r.alpha+' · |log₂FC| ≥ '+r.effect,mapping.n+' DEGs · '+mapping.up+' up · '+mapping.down+' down'],
      ...context.map(([label,key])=>[label,highlights.get(key)]),
      ['WGCNA ∩ DEG',highlights.get('WGCNA module ∩ DEG')||'Unavailable'],
      ['STRING ≥ '+protocol.network/1000+' · '+protocol.algorithms+' metrics · Top '+protocol.top,highlights.get('STRING and topology intersection')||highlights.get('STRING / topology')||'No eligible genes'],
      ['Hub expression',hubs.join(' / ')||'No eligible hubs'],
      ...downstream.map(([label,key])=>[label,highlights.get(key)])
    ];
    if(protocol.stars===3)items.push(['Internal validation · five-fold CV',cv?'OOF AUC '+cv.auc+' · Brier '+cv.brier+' · Sens '+cv.sensitivity+' · Spec '+cv.specificity:'Unavailable']);
    return workflowPrint(items,protocol.layout,state.source+'   /   '+c.n+' samples   /   '+size(r.rows.length)+' tested features');
  }
  const w=1680,margin=60,width=750,right=w-margin-width;
  const start=459;
  const midHeight=Math.max(685,context.length*91+26);
  const midEnd=start+midHeight;
  const downstreamHeight=downstream.length?104+Math.ceil(downstream.length/2)*98:0;
  const bottom=midEnd+downstreamHeight+42;
  const canvas=document.createElement('canvas');
  canvas.width=w;
  canvas.height=bottom+(protocol.stars===3?242:0)+38;
  const ctx=figureContext(canvas);
  const ink='#143148',blue='#21578b',teal='#087467',plum='#754575';
  ctx.fillStyle='#fff';
  ctx.fillRect(0,0,w,canvas.height);
  function label(value,x,y,font,color=ink,align='left',max=w-140){
    ctx.textAlign=align;
    ctx.fillStyle=color;
    ctx.font=font+'px Arial';
    ctx.fillText(value,x,y,max);
  }
  function box(x,y,dx,dy,background,stroke){
    ctx.beginPath();
    ctx.roundRect(x,y,dx,dy,18);
    ctx.fillStyle=background;
    ctx.fill();
    ctx.lineWidth=2;
    ctx.strokeStyle=stroke;
    ctx.stroke();
  }
  function connect(x,y,end){
    ctx.lineWidth=4;
    ctx.strokeStyle='#688699';
    ctx.beginPath();ctx.moveTo(x,y);ctx.lineTo(x,end-8);ctx.stroke();
    ctx.fillStyle=ctx.strokeStyle;
    ctx.beginPath();ctx.moveTo(x-10,end-15);ctx.lineTo(x,end-2);ctx.lineTo(x+10,end-15);ctx.fill();
  }
  function rows(list,x,y,spacing,columns,color){
    for(const [i,[title,key]] of list.entries()){
      const a=x+(i%columns)*width,b=y+Math.floor(i/columns)*spacing;
      label(title,a,b,'bold 30',color,'left',width-70);
      label(highlights.get(key),a,b+38,'29',ink,'left',width-70);
    }
  }
  label('Study workflow and findings',w/2,75,'bold 53',ink,'center');
  label(state.source+'    ·    '+r.indices.length+' samples    ·    '+enginePlotLabel(r,false)+'    ·    '+size(r.rows.length)+' tested features',w/2,128,'34',blue,'center');
  box(margin,158,w-2*margin,214,'#f3f7fa','#c8d7e3');
  label(r.ref+'  (n = '+r.nA+')     vs     '+r.test+'  (n = '+r.nB+')',w/2,204,'bold 35',ink,'center');
  const c=r.cohort,s=c.sensitivity;
  label(c.sourceN+' input   ·   '+c.excluded+' excluded   ·   '+c.paired+' paired participants   ·   '+c.n+' analyzed',w/2,250,'30',ink,'center');
  label('Smaller group: '+c.minor+' ('+c.minorityPercentage+')    ·    '+r.flagSummary,w/2,294,'30',ink,'center');
  label(s?.total?'DEGs retained after swap: '+s.swapped+'/'+s.total+' ('+percent(s.swapped,s.total)+')   ·   Both selections: '+s.both+'/'+s.total+(s.exploratory?'   ·   Exploratory':''):
    c.repeated?'Participant-adjusted contrast   ·   Selection sensitivity unavailable':'Independent-sample contrast',w/2,338,'bold 29',teal,'center');
  const center=margin+width/2;
  for(const x of [center,right+width/2])connect(x,372,407);
  label('Gene prioritization',center,438,'bold 35',blue,'center');
  label('Biological context',right+width/2,438,'bold 35',teal,'center');
  const gap=40,block=(midHeight-2*gap)/3;
  function branch(i,title,lines){
    const y=start+i*(block+gap);
    box(margin,y,width,block,'#f0f6fd','#b6cfe7');
    label(title,center,y+block/2-41,'bold 33',blue,'center',width-46);
    lines.forEach((v,j)=>label(v,center,y+block/2+9+j*44,'30',ink,'center',width-46));
    if(i<2)connect(center,y+block,y+block+gap);
  }
  branch(0,'Differential expression',[
    'BH P '+r.operator+' '+r.alpha+'   ·   |log₂FC| ≥ '+r.effect,
    size(mapping.n)+' DEGs   ·   '+size(mapping.up)+' up   ·   '+size(mapping.down)+' down'
  ]);
  branch(1,'WGCNA and DEG overlap',[
    'Positive module   ·   |MM| > '+outputs.cuts.mm+'   ·   |GS| > '+outputs.cuts.gs,
    highlights.get('WGCNA module ∩ DEG')||'Unavailable'
  ]);
  branch(2,'STRING ≥ '+protocol.network/1000+' and network topology',[
    protocol.algorithms+' centrality measures   ·   Top '+protocol.top+' intersection',
    highlights.get('STRING and topology intersection')||highlights.get('STRING / topology')||'No eligible genes'
  ]);
  box(right,start,width,midHeight,'#f1faf8','#b1dcd4');
  const spacing=(midHeight-36)/context.length;
  rows(context,right+37,start+spacing/2+10,spacing,1,teal);
  if(downstream.length){
    connect(center,midEnd,midEnd+42);
    box(margin,midEnd+42,w-margin*2,downstreamHeight,'#fcf7fc','#dbc5df');
    label(hubs.length?'Hub expression and follow-up    ·    '+hubs.join('   /   '):'No eligible hubs for follow-up',w/2,midEnd+98,'bold 35',plum,'center');
    rows(downstream,margin+42,midEnd+159,98,2,plum);
  }
  if(protocol.stars===3){
    const cv=outputs.validation;
    box(margin,bottom+30,w-margin*2,212,'#eef4f7','#c1d4df');
    label('Internal validation    ·    stratified five-fold cross-validation',w/2,bottom+81,'bold 35',ink,'center');
    label(cv?'Feature selection repeated in each training fold    ·    pooled held-out predictions':'Validation unavailable. See the analysis log.',w/2,bottom+126,'30',ink,'center');
    if(cv){
      label('ROC AUC '+cv.auc+'     ·     Brier '+cv.brier+'     ·     Sensitivity '+cv.sensitivity+'     ·     Specificity '+cv.specificity,w/2,bottom+176,'bold 33',blue,'center');
      label('Classification threshold 0.5    ·    calibration and decision curves',w/2,bottom+218,'28',ink,'center');
    }
  }
  return canvas;
}

function workflowPrint(items,layout,subtitle){
  const journal=layout==='journal';
  const canvas=document.createElement('canvas');
  const half=Math.ceil(items.length/2);
  const step=journal?163:94;
  canvas.width=1800;
  canvas.height=250+step*(journal?half:items.length);
  const ctx=figureContext(canvas);
  const ink='#182f41',accent=journal?'#923c24':'#146e70';
  ctx.fillStyle='white';
  ctx.fillRect(0,0,canvas.width,canvas.height);
  function print(value,x,y,font,color,align,width){
    ctx.font=font;ctx.fillStyle=color;ctx.textAlign=align;
    ctx.fillText(String(value),x,y,width);
  }
  print('Study workflow and findings',900,88,journal?'bold 62px Georgia':'bold 54px Arial',ink,'center',1650);
  print(subtitle,900,144,'34px Arial',accent,'center',1650);
  ctx.fillStyle=journal?ink:'#a7c7c7';
  if(journal)ctx.fillRect(65,185,1670,4);
  else ctx.fillRect(898,255,4,step*(items.length-1));
  items.forEach(([title,detail],i)=>{
    const y=255+step*(journal?i%half:i);
    const n=String(i+1).padStart(2,'0');
    if(journal){
      const x=i<half?65:940;
      print(n,x,y,'italic 44px Georgia',accent,'left',65);
      print(title,x+82,y,'bold 34px Arial',ink,'left',715);
      print(detail,x+82,y+52,'32px Arial',ink,'left',715);
      ctx.fillStyle='#ced5d8';ctx.fillRect(x,y+88,795,2);
    }else{
      const right=i%2===1,x=right?975:825,align=right?'left':'right';
      ctx.fillStyle=right?accent:ink;
      ctx.beginPath();ctx.arc(900,y,32,0,Math.PI*2);ctx.fill();
      print(n,900,y+10,'bold 27px Arial','white','center',50);
      print(title,x,y-5,'bold 34px Arial',right?accent:ink,align,760);
      print(detail,x,y+40,'31px Arial',ink,align,760);
    }
  });
  return canvas;
}
