'use strict';

// xCell 2017 reference: percentile ranks, unnormalized ssGSEA, signature aggregation,
// assay-specific calibration and nonnegative least-squares spillover compensation.
function xcellNnls(matrix,target){
  const n=target.length,result=new Float64Array(n),residual=Float64Array.from(target);
  const norm=matrix[0].map((_,j)=>matrix.reduce((s,row)=>s+row[j]**2,0));
  for(let iter=0;iter<2000;iter++){
    let shift=0;
    for(let j=0;j<n;j++){
      const next=Math.max(0,result[j]+matrix.reduce((s,row,i)=>s+row[j]*residual[i],0)/norm[j]);
      const d=next-result[j]; result[j]=next; shift=Math.max(shift,Math.abs(d));
      if(d)for(let i=0;i<n;i++)residual[i]-=matrix[i][j]*d;
    }
    if(shift<1e-9)return Array.from(result);
  }
  throw Error('xCell spillover compensation failed to converge.');
}
async function cohortXcell(r,profile,outputs){
  const reference=JSON.parse(await unzip(await response('xcell-reference.json.gz'+releaseQuery)));
  const allowed=new Set(reference.genes);
  const vectors=planExpression(r,r.indices,advancedGenes(r).map(x=>x.gene)).filter(x=>allowed.has(x.name)&&x.values.every(Number.isFinite));
  if(vectors.length<5000)throw Error('xCell requires at least 5,000 measured reference genes; found '+vectors.length+'.');
  const lookup=new Map(vectors.map((x,i)=>[x.name,i]));
  const sets=reference.signatures.map(([name,genes])=>({name,cell:name.split('%')[0],members:genes.flatMap(g=>lookup.has(g)?[lookup.get(g)]:[])})).filter(s=>s.members.length>0&&s.members.length<vectors.length);
  const n=vectors.length,raw=sets.map(s=>({...s,values:[]}));
  for(let j=0;j<r.indices.length;j++){
    const order=vectors.map((_,i)=>i).sort((a,b)=>vectors[b].values[j]-vectors[a].values[j]||a-b);
    const ranks=new Int32Array(n),weights=new Float64Array(n);
    for(let i=0;i<n;){let end=i+1;while(end<n&&vectors[order[end]].values[j]===vectors[order[i]].values[j])end++;
      const w=(n-(i+end-1)/2)**.25;for(;i<end;i++){ranks[order[i]]=i;weights[order[i]]=w;}}
    for(const s of raw){let hit=0,total=0,area=0;for(const k of s.members){const a=n-ranks[k];hit+=a*weights[k];total+=weights[k];area+=a;}s.values.push(hit/total-(n*(n+1)/2-area)/(n-s.members.length));}
    if(j%25===24)await new Promise(resolve=>setTimeout(resolve,0));
  }
  const calibration=reference[profile.type==='rna'?'rna':'array'];
  const names=calibration.names;
  const aggregated=names.map(name=>{
    const ss=raw.filter(s=>s.cell===name);if(!ss.length)throw Error('No measured signature for '+name);
    const shifted=ss.map(s=>{const lo=Math.min(...s.values);return s.values.map(v=>v-lo);});
    const values=r.indices.map((_,i)=>avg(shifted.map(v=>v[i]))),lo=Math.min(...values),[,power,scale]=calibration.fit[names.indexOf(name)];
    return values.map(v=>(Math.max(0,v-lo)/5000)**power/(2*scale));
  });
  const K=calibration.matrix.map((row,i)=>row.map((v,j)=>i===j?1:.5*v));
  const adjusted=r.indices.map((_,i)=>xcellNnls(K,aggregated.map(v=>v[i])));
  const rows=names.map((name,i)=>({name,values:adjusted.map(v=>v[i])}));
  const score=(labels,divisor)=>r.indices.map((_,i)=>labels.reduce((s,name)=>s+(rows.find(x=>x.name===name)?.values[i]||0),0)/divisor);
  const immune=score(['B-cells','CD4+ T-cells','CD8+ T-cells','DC','Eosinophils','Macrophages','Monocytes','Mast cells','Neutrophils','NK cells'],1.5);
  const stroma=score(['Adipocytes','Endothelial cells','Fibroblasts'],2);
  rows.push({name:'ImmuneScore',values:immune},{name:'StromaScore',values:stroma},{name:'MicroenvironmentScore',values:immune.map((v,i)=>v+stroma[i])});
  rows.forEach(x=>x.delta=avg(x.values.slice(r.nA))-avg(x.values.slice(0,r.nA)));
  const test=await testParticipantScores(rows,r,true);const hits=rows.filter(x=>x.q<outputs.cuts.immQ);
  outputs.tsv('xCell-scores',[['signature',...r.indices.map(i=>state.samples[i].id)],...rows.map(x=>[x.name,...x.values])]);
  outputs.tsv('xCell-groups',[['signature','difference','p','BH',...test.header],...rows.map(x=>[x.name,x.delta,x.p,x.q,...test.fields(x)])]);
  outputs.tsv('xCell-coverage',[['signature','measured_genes'],...raw.map(s=>[s.name,s.members.length])]);
  await outputs.figure(effectPlot('xCell cell-type enrichment',test.method+' · BH < '+outputs.cuts.immQ,rows.slice().sort((a,b)=>a.p-b.p).map(x=>({...x,label:x.name,value:x.delta,pass:x.q<outputs.cuts.immQ})),'Mean enrichment score difference'),'immune-xCell','Top 14 xCell cell-type or composite contrasts ordered by P. Asterisks indicate BH-adjusted significance. Full scores and coverage are exported.');
  const summary=hits.length+'/'+rows.length+' xCell signatures or composite scores passed BH; '+vectors.length+' reference genes mapped.';
  outputs.resources?.('xCell',reference.source+' · '+reference.blob,reference.retrieved);
  outputs.notes.push({references:['xcell','bh'],methods:'xCell 2017 reference signatures were scored by unnormalized rank-weighted ssGSEA (exponent 0.25), minimum-centered and averaged by cell type, using assay-specific calibration and nonnegative least-squares spillover compensation (alpha 0.5). The browser implementation uses deterministic tie ordering and independently implements the published steps; it has not been numerically benchmarked against the R package. '+test.method+' and BH correction across all reported scores were used.',results:summary,discussion:'xCell scores are relative enrichment measures rather than absolute cell fractions; shared expression measurements may induce correlated results across immune methods.'});
  return {summary,brief:hits.length+'/'+rows.length+' significant signatures or composite scores'};
}

async function cohortCollectri(r,outputs,hubs){
  const ref=JSON.parse(await unzip(await response('collectri-reference.json.gz'+releaseQuery)));
  const vectors=planExpression(r,r.indices,advancedGenes(r).map(x=>x.gene));
  const z=new Map();
  for(const {name,values} of vectors){const m=avg(values),sd=Math.sqrt(avg(values.map(v=>(v-m)**2)));if(sd>0&&Number.isFinite(sd))z.set(name,values.map(v=>(v-m)/sd));}
  const records=new Map();
  for(const [tf,gene,sign,source,pmid] of ref.rows){
    if(!tf||!gene)continue;const key=tf+'\t'+gene;
    if(!records.has(key))records.set(key,{tf,gene,signs:new Set(),sources:new Set(),refs:new Set()});
    const v=records.get(key);v.signs.add(sign);source.split(';').filter(Boolean).forEach(s=>v.sources.add(s));pmid.split(';').filter(Boolean).forEach(s=>v.refs.add(s));
  }
  const edges=[...records.values()].map(v=>({...v,sign:v.signs.size===1?[...v.signs][0]:0}));
  const factors=new Map();
  for(const v of edges){if(!v.sign||!z.has(v.gene))continue;if(!factors.has(v.tf))factors.set(v.tf,[]);factors.get(v.tf).push(v);}
  const rows=[];
  for(const [name,targets] of factors){if(targets.length<outputs.cuts.minTargets)continue;const values=r.indices.map((_,i)=>avg(targets.map(v=>v.sign*z.get(v.gene)[i])));rows.push({name,values,targets,delta:avg(values.slice(r.nA))-avg(values.slice(0,r.nA))});}
  if(!rows.length)throw Error('No eligible CollecTRI regulons.');
  const test=await testParticipantScores(rows,r,true);rows.sort((a,b)=>a.p-b.p);
  const stats=new Map(rows.map(x=>[x.name,x]));const linked=edges.filter(v=>hubs.includes(v.gene));
  const significant=linked.filter(v=>stats.get(v.tf)?.q<outputs.cuts.tfQ);
  outputs.tsv('CollecTRI-activity',[['TF','signed_targets','delta','p','BH',...test.header,...r.indices.map(i=>state.samples[i].id)],...rows.map(x=>[x.name,x.targets.length,x.delta,x.p,x.q,...test.fields(x),...x.values])]);
  outputs.tsv('CollecTRI-Hub',[['TF','Hub','direction','global_TF_BH','resources','references'],...linked.map(x=>[x.tf,x.gene,x.sign===0?'Unknown':x.sign>0?'Activation':'Repression',stats.get(x.tf)?.q??'NA',[...x.sources].join(';'),[...x.refs].join(';')])]);
  const hits=rows.filter(x=>x.q<outputs.cuts.tfQ);
  await outputs.figure(effectPlot('Global inferred TF activity (CollecTRI)',test.method+' · computational prediction · BH < '+outputs.cuts.tfQ,rows.map(x=>({...x,label:x.name,value:x.delta,pass:x.q<outputs.cuts.tfQ})),'Signed target score difference'),'CollecTRI-activity','Top inferred CollecTRI TF activity contrasts. Asterisks denote BH significance.');
  const summary='In CollecTRI, '+hits.length+' of '+rows.length+' inferred TF activities differed at BH-adjusted P < '+outputs.cuts.tfQ+'. Of '+linked.length+' TF–hub annotations, '+significant.length+' involved a TF with a significant global activity difference.';
  outputs.resources?.('CollecTRI',ref.source,ref.retrieved);
  outputs.notes.push({references:['collectri','bh'],methods:'CollecTRI signed consensus interactions retrieved from OmniPath were collapsed by TF and target; conflicting or unknown signs were excluded from activity scoring but retained in annotated Hub evidence. Standardized target expression was averaged with signed weights (at least '+outputs.cuts.minTargets+' measured targets), followed by '+test.method+' and BH correction. This is a signed mean score, not decoupleR ULM.',results:summary,discussion:'Regulatory annotations and inferred activities are hypothesis-generating and may reflect cell composition.'});
  return {summary,brief:hits.length+'/'+rows.length+' TF activities; '+linked.length+' TF–Hub links'};
}

async function cohortFullBootstrap(r,protocol,outputs,retainedHubs){
  const repeats=outputs.cuts.fullBoot,random=cohortRandom(2026),strata=new Map(),frequency=new Map(),rankFrequency=new Map();
  const audit=[['replicate','status','samples','DEG','module','module_DEG','strict_intersection','retained','detail',
    'participant_draws','paired_draws','module_test','module_p','module_BH','DE_model']];
  for(const block of r.design.blocks.values()){
    const key=block.filter(i=>i<r.nA).length+':'+block.filter(i=>i>=r.nA).length;
    if(!strata.has(key))strata.set(key,[]);strata.get(key).push(block);
  }
  let completed=0;
  for(let b=0;b<repeats;b++){
    message('researchRunStatus',lng('全流程 Bootstrap · ','Full-pipeline bootstrap · ')+(b+1)+'/'+repeats);
    const draw=[];let serial=0;
    for(const blocks of strata.values())for(let j=0;j<blocks.length;j++){
      const block=blocks[random(blocks.length)];const participant='bootstrap-'+(++serial);
      block.forEach((i,k)=>draw.push({index:r.indices[i],sample:{...state.samples[r.indices[i]],id:participant+'-'+k,participant}}));
    }
    try{
      const training=await runDifferential({draw,strict:true,fold:true,training:true,alpha:r.alpha,effect:r.effect});
      const genes=advancedGenes(training);const out={fold:true,cuts:outputs.cuts,notes:[],tsv(){},figure(){}};
      const screen=await planWgcnaScreen(training,genes,out);let intersection=[],selected=[];
      if(screen.hubs.length>=3){const pool=new Set(screen.hubs),network=await planNetworkEdges(genes.filter(x=>pool.has(x.gene)),protocol.network);const valid=network.edges.filter(x=>x[2]>=protocol.network/1000);if(valid.length){const ranked=cohortTopology(valid,protocol);intersection=ranked.intersection;selected=ranked.selected;}}
      intersection.forEach(g=>rankFrequency.set(g,(rankFrequency.get(g)||0)+1));selected.forEach(g=>frequency.set(g,(frequency.get(g)||0)+1));
      completed++;
      audit.push([b+1,'completed',training.indices.length,genes.filter(x=>x.call).length,screen.module||'none',
        screen.hubs.length,intersection.join(';'),selected.join(';'),screen.summary||'',training.design.blocks.size,
        training.design.paired,screen.test||'NA',screen.p??'NA',screen.q??'NA',training.fitInfo]);
    }catch(error){audit.push([b+1,'failed',draw.length,'','','','','',error.message,serial,'NA','NA','NA','NA','NA']);}
    outputs.tsv('full-bootstrap-audit',audit);await new Promise(resolve=>setTimeout(resolve,0));
  }
  if(!completed)throw Error('All full-pipeline bootstrap replicates failed; see audit.');
  const rows=[...new Set([...rankFrequency.keys(),...frequency.keys()])].map(g=>({label:g,strict:rankFrequency.get(g)||0,count:frequency.get(g)||0,value:(frequency.get(g)||0)/completed})).sort((a,b)=>b.count-a.count||b.strict-a.strict||a.label.localeCompare(b.label));
  outputs.tsv('full-bootstrap-selection',[['gene','strict_count','retained_count','completed_replicates','requested_replicates','retained_frequency'],...rows.map(x=>[x.label,x.strict,x.count,completed,repeats,x.value])]);
  const unit=r.design.repeated?'Participant-block':'Sample';
  if(rows.length){
    const plot=effectPlot('Full-pipeline bootstrap selection',unit+' resampling · '+completed+'/'+repeats+' completed',
      rows.map(x=>({...x,pass:false})),'Selection frequency','frequency');
    const scope=rows.length>14?' The figure shows the first 14 of '+rows.length+' genes sorted by retention frequency.':'';
    await outputs.figure(plot,'bootstrap-full','Frequency of retention after rerunning DEG, WGCNA, STRING and topology.'+scope+' Empty selections count as completed replicates. Technical failures are audited separately.');
  }
  const summary='The full screening pipeline completed '+completed+' of '+repeats+' bootstrap replicates. Across these replicates, '+rows.length+' genes entered at least one strict intersection and '+frequency.size+' were retained at least once.';
  const sampling=r.design.repeated?
    'We resampled participant blocks within strata defined by tissue patterns, keeping all samples from each draw together.':
    'We resampled individual samples within each group.';
  const retention=retainedHubs.map(gene=>gene+' '+(frequency.get(gene)||0)+'/'+completed);
  const detail=retention.length?' The original hubs were retained after full reselection at the following frequencies: '+retention.join(', ')+'.':'';
  outputs.notes.push({
    references:['resample'],
    methods:sampling+' We drew '+repeats+' replicates with replacement (seed 2026). We repeated differential expression, probe selection, WGCNA, STRING and topology screening in each replicate. Frequencies include completed replicates with empty selections and exclude technical failures.',
    results:summary+detail,
    discussion:'Full-pipeline selection frequencies describe internal stability in this cohort. Their precision depends on the number of resamples.'
  });
  return {summary,brief:completed+'/'+repeats+' replicates; '+rows.length+' strict-intersection genes',status:completed===repeats?'completed':'partial'};
}
