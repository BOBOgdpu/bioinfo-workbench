'use strict';

// Repeatable stratification and label permutations. Each analysis owns its stream.
function cohortRandom(seed=2026){
  return n=>{
    seed=(Math.imul(seed,1664525)+1013904223)>>>0;
    return Math.floor(n*seed/4294967296);
  };
}
function cohortShuffle(indices,random){
  for(let i=indices.length-1;i>0;i--){
    const j=random(i+1);
    [indices[j],indices[i]]=[indices[i],indices[j]];
  }
}

async function networkFiles(tsv,labels,fit){
  // Cached public computations are valid only for identical input, parameters and code.
  if(globalThis.crypto?.subtle&&fit===.85){
    const script=await response('wgcna-online.R').then(res=>res.text());
    const input=script+'|30|'+fit+'|'+labels.join(',')+'|'+tsv;
    const digest=await crypto.subtle.digest('SHA-256',new TextEncoder().encode(input));
    const key=Array.from(new Uint8Array(digest),n=>n.toString(16).padStart(2,'0')).join('');
    const available=await response('network-cache/index.json'+releaseQuery).then(res=>res.json()).catch(()=>[]);
    if(available.includes(key)){
      try{
        const data=JSON.parse(await unzip(await response('network-cache/'+key+'.json.gz')));
        if(data.traits&&data.membership)return {...data,version:data.version+' (exact-input WebR cache)'};
      }catch{ /* Run the same R code if the cached file is unavailable. */ }
    }
  }
  const {runNetwork}=await analysisEngine();
  return runNetwork(tsv,0,30,labels,fit);
}

async function cohortImmune(r,profile,outputs){
  const report=await runImmuneSvr(r,profile.scale);
  const rows=report.figureData.rows;
  const stats=[...rows].sort((a,b)=>a.p-b.p);
  outputs.tsv('LM22-fractions',report.extra);
  outputs.tsv('LM22-groups',[['cell','reference','comparison','delta','p','padj',...report.test.header],...stats.map(x=>[x.name,x.reference,x.comparison,x.delta,x.p,x.q,...report.test.fields(x)])]);
  const hits=stats.filter(x=>x.q<outputs.cuts.immQ);
  outputs.compositionSignal=hits.length>0;
  const scale=r.method!=='limma'?'raw integer counts on the linear scale':({log:'normalized log2(x), back-transformed as 2^x',log1:'log2(x + 1), back-transformed as 2^x − 1',linear:'linear expression'})[profile.scale];
  outputs.tsv('LM22-input',[['technology','expression_method','input_scale','marker_collapse','estimator'],[profile.type,r.method,scale,'linear arithmetic mean',report.estimator]]);
  const lead=stats[0];
  const summary='Relative fractions differed for '+hits.length+' of 22 LM22 cell types at BH-adjusted P < '+outputs.cuts.immQ+'.';
  const pairedNote=report.test.clustered&&r.design.paired>=2?
    ' In a sensitivity analysis restricted to '+r.design.paired+' complete pairs, '+stats.filter(x=>x.withinQ<outputs.cuts.immQ).length+' of 22 fractions met the same BH threshold.':'';
  outputs.immuneSummary=summary+pairedNote;
  for(const [id,key,caption] of [
    ['immuneAdvancedPlot','differences','Lollipop plot of mean LM22 fraction differences, '+r.test+' minus '+r.ref+'.'],
    ['immuneHeatmap','heat','Row-standardized relative LM22 fractions across samples.'],
    ['immuneBoxplots','boxes','Group box plots for the three cell types with the largest absolute mean differences. Significance marks for LM22 use BH-adjusted P values across all 22 tests.'],
    ['lm22All','all-boxes',lm22Legend(report.test.method)]
  ])await outputs.figure($(id),'immune-'+key,caption);
  outputs.notes.push({references:['cibersort','bh',...(report.test.clustered?['cr2']:[])],methods:report.method+' Input scale was '+scale+'.',
    results:summary+pairedNote+' The smallest nominal P value was observed for '+lead.name.replaceAll('.',' ')+' ('+r.ref+' '+(100*lead.reference).toFixed(2)+'%, '+r.test+' '+(100*lead.comparison).toFixed(2)+'%, adjusted P '+reportP(lead.q)+').',
    discussion:'The LM22 estimates describe relative composition within the inferred immune compartment. They do not measure absolute cell density.'});
  return {value:rows,version:report.estimator,brief:hits.length+' / 22 cell types at BH P < '+outputs.cuts.immQ,summary:report.flow+'. '+report.test.method+'. '+summary+pairedNote};
}

async function cohortPermutation(scores,groups,pathways,repeats,cutoff,blocks=null){
  const random=cohortRandom(),results=[];
  for(const group of groups){
    const {labels,low,high}=group;
    const order=labels.map((_,i)=>i);
    const strata=new Map();
    if(blocks)for(const block of blocks){
      const key=block.key;
      if(!strata.has(key))strata.set(key,[]);
      strata.get(key).push(block.rows);
    }
    const selected=[];
    function permute(){
      if(!blocks){cohortShuffle(order,random);return order;}
      selected.length=0;
      for(const rows of strata.values()){
        const shuffled=rows.slice();cohortShuffle(shuffled,random);
        rows.forEach((block,i)=>block.forEach((j,k)=>{if(labels[shuffled[i][k]])selected.push(j);}));
      }
      return selected;
    }
    const tests=scores.map((values,i)=>{
      let sum=0,positive=0;
      for(let j=0;j<labels.length;j++){
        sum+=values[j];
        if(labels[j])positive+=values[j];
      }
      return {path:pathways[i],gene:group.gene,values,sum,value:positive/high-(sum-positive)/low,extreme:0};
    }).filter(row=>!row.path.genes.has(group.gene)&&Number.isFinite(row.value));
    for(let b=0;b<repeats;b++){
      const permuted=permute();
      for(const row of tests){
        let positive=0;
        for(let j=0;j<high;j++)positive+=row.values[permuted[j]];
        if(Math.abs(positive/high-(row.sum-positive)/low)>=Math.abs(row.value)-1e-12)row.extreme++;
      }
      if(b%100===0)await new Promise(resolve=>setTimeout(resolve,0));
    }
    for(const row of tests)row.p=(row.extreme+1)/(repeats+1);
    results.push(...tests);
  }
  advAdjust(results);
  for(const row of results)row.pass=row.q<cutoff;
  return results;
}

// Conditional expression robustness is evaluated separately from network topology.
async function cohortBootstrap(r,hubs,outputs){
  const random=cohortRandom(),repeats=outputs.cuts.boot;
  const vectors=planExpression(r,r.indices,hubs);
  const reference=r.indices.map((_,i)=>i).slice(0,r.nA);
  const comparison=r.indices.map((_,i)=>i).slice(r.nA);
  const difference=(x,a,b)=>avg(b.map(i=>x[i]))-avg(a.map(i=>x[i]));
  const rows=vectors.map(({name,values})=>({name,values,original:difference(values,reference,comparison),effects:[]}));
  const strata=[[],[],[]];
  for(const rows of r.design.blocks.values()){
    const nRef=rows.filter(i=>i<r.nA).length;
    strata[nRef===0?1:nRef===rows.length?0:2].push(rows);
  }
  for(let b=0;b<repeats;b++){
    const a=[],c=[];
    for(const stratum of strata){
      for(let j=0;j<stratum.length;j++){
        const block=stratum[random(stratum.length)];
        for(const i of block)(i<r.nA?a:c).push(i);
      }
    }
    for(const row of rows)row.effects.push(difference(row.values,a,c));
  }
  for(const row of rows){
    row.effects.sort((a,b)=>a-b);
    row.low=row.effects[Math.floor(.025*repeats)];
    row.high=row.effects[Math.ceil(.975*repeats)-1];
    row.frequency=row.effects.filter(x=>Math.sign(x)===Math.sign(row.original)&&Math.abs(x)>=r.effect).length/repeats;
  }
  rows.sort((a,b)=>b.frequency-a.frequency);
  outputs.tsv('bootstrap-stability',[['gene','delta','percentile_025','percentile_975','direction_and_effect_frequency','replicates'],...rows.map(x=>[x.name,x.original,x.low,x.high,x.frequency,repeats])]);
  const canvas=effectPlot('Bootstrap stability of hub expression',repeats+' stratified resamples  ·  95% percentile intervals  ·  fixed-hub effect retention',
    rows.map(x=>({...x,label:x.name+'   '+(100*x.frequency).toFixed(1)+'%',value:x.original,highlight:x.low*x.high>0})),'Mean difference on the log₂ scale');
  await outputs.figure(canvas,'bootstrap','Fixed-hub mean expression differences with 95% bootstrap percentile intervals. Color indicates intervals excluding zero. Percentages describe the fraction of resamples retaining the original effect direction and magnitude threshold.');
  const summary=rows.map(x=>x.name+' '+(x.frequency*100).toFixed(1)+'%').join(', ');
  const expressionScale=r.method==='limma'?'We used the input log₂ expression values.':'We used log₂ counts per million, calculated as log₂[10⁶ × (count + 0.5)/(library size + 1)].';
  outputs.notes.push({methods:(r.design.repeated?'We resampled participant blocks with replacement within strata defined by tissue availability (both groups or either alone) ':'Within each group we resampled samples with replacement ')+repeats+' times (seed 2026). '+expressionScale+' For each fixed hub we calculated the fraction of resamples retaining both the original direction and an absolute mean difference ≥ '+r.effect+'. The 2.5th and 97.5th percentiles of the resampled differences defined the 95% interval.',
    results:'The expression effect retention rates were '+summary+'.',
    discussion:'The fixed-hub bootstrap evaluates expression robustness conditional on the selected hubs. These retention rates describe the expression contrast and cannot establish independent replication.'});
  const frequencies=rows.map(x=>100*x.frequency);
  return {summary,brief:repeats+' resamples, '+Math.min(...frequencies).toFixed(1)+'–'+Math.max(...frequencies).toFixed(1)+'% retention'};
}

async function cohortActivity(r,outputs,hubs){
  const targets=cells(await response('dorothea-ab.tsv').then(res=>res.text())).slice(1);
  const vectors=planExpression(r,r.indices,advancedGenes(r).map(x=>x.gene));
  const z=new Map();
  for(const {name,values} of vectors){
    const center=avg(values);
    const sd=Math.sqrt(avg(values.map(v=>(v-center)**2)));
    if(sd>0)z.set(name,values.map(v=>(v-center)/sd));
  }
  const factors=new Map();
  for(const [tf,,gene,sign] of targets){
    if(!z.has(gene))continue;
    if(!factors.has(tf))factors.set(tf,[]);
    factors.get(tf).push([gene,+sign]);
  }
  const rows=[];
  for(const [tf,genes] of factors){
    if(genes.length<outputs.cuts.minTargets)continue;
    const values=r.indices.map((_,i)=>avg(genes.map(([gene,sign])=>z.get(gene)[i]*sign)));
    rows.push({tf,genes,values,value:avg(values.slice(r.nA))-avg(values.slice(0,r.nA))});
  }
  if(!rows.length)throw Error('Too few mapped, variable DoRothEA targets.');
  const participantTest=await testParticipantScores(rows,r,true);
  if(!participantTest){
    const {compareScores}=await analysisEngine();
    const p=await compareScores(rows.map(x=>x.values),r.nA);
    rows.forEach((row,i)=>{row.p=Number.isFinite(p[i])?p[i]:1;});
    advAdjust(rows);
  }
  rows.sort((a,b)=>a.p-b.p);
  const hits=rows.filter(x=>x.q<outputs.cuts.tfQ);
  outputs.tsv('TF-activity',[['TF','signed_targets','delta','p','padj',...participantTest.header,...r.indices.map(i=>state.samples[i].id)],...rows.map(x=>[x.tf,x.genes.length,x.value,x.p,x.q,...participantTest.fields(x),...x.values])]);
  outputs.tsv('TF-regulons',[['TF','gene','direction'],...rows.flatMap(row=>row.genes.map(x=>[row.tf,...x]))]);
  const linked=rows.flatMap(row=>row.genes.filter(([g])=>hubs.includes(g)).map(([g,sign])=>[row.tf,g,sign,row.q,'computationally predicted']));
  outputs.tsv('TF-Hub-annotations',[['TF','Hub','direction','global_TF_padj','evidence'],...linked]);
  const supported=linked.filter(row=>row[3]<outputs.cuts.tfQ);
  const links=hubs.length?' Among the tested TFs, '+new Set(linked.map(x=>x[0])).size+' had at least one selected hub as an annotated DoRothEA A/B target ('+linked.length+' TF–hub pairs covering '+new Set(linked.map(x=>x[1])).size+' of '+hubs.length+' hubs). '+supported.length+' of these pairs involved a TF with a significant global activity difference. The activity test used the full measured regulon of each TF.':'';
  const canvas=effectPlot('Global inferred TF activity differences (DoRothEA)','DoRothEA A/B   ·   computational prediction   ·   '+(hits.length?'* ':'')+'BH-adjusted P < '+outputs.cuts.tfQ,
    rows.map(x=>({...x,label:x.tf,pass:x.q<outputs.cuts.tfQ})),'Signed target score difference');
  await outputs.figure(canvas,'TF-activity','Global inferred TF activity differences (DoRothEA). Signed target score contrasts are ordered by test P. '+(hits.length?'Asterisks mark BH-adjusted P < '+outputs.cuts.tfQ+'.':'No TF passed BH correction.'));
  const summary=hits.length+' of '+rows.length+' inferred TF activities passed BH-adjusted P < '+outputs.cuts.tfQ+'.';
  outputs.notes.push({references:['dorothea'],methods:'To infer TF activity, we averaged gene-wise standardized target expression weighted by the direction of regulation from human DoRothEA 1.7.4 (confidence A/B, ≥ '+outputs.cuts.minTargets+' measured targets). '+(participantTest?participantTest.method+' tests. '+participantTest.detail:'Two-sided Wilcoxon rank-sum tests.')+' BH adjustment was applied over TFs.',
    results:'Global inferred TF activity differences (DoRothEA). '+summary+links+' The smallest nominal P was observed for '+rows[0].tf+' (mean difference '+rows[0].value.toFixed(3)+', adjusted P '+reportP(rows[0].q)+'). This activity was computationally inferred and may reflect tissue composition.',
    discussion:'TF activity scores are computationally predicted from target expression and are hypothesis-generating. They do not establish direct binding or regulation.'});
  return {summary,brief:hits.length+' / '+rows.length+' TFs at BH P < '+outputs.cuts.tfQ};
}


function cohortTopology(edges,protocol){
  const ranked=rankModel1Hubs(edges,protocol.top,protocol.algorithms);
  const hits=new Set(ranked.hubs);
  const sum=row=>row.slice(-protocol.algorithms).reduce((a,b)=>a+b,0);
  const intersection=ranked.table.slice(1).filter(row=>hits.has(row[0]))
    .sort((a,b)=>sum(a)-sum(b)||a[0].localeCompare(b[0])).map(row=>row[0]);
  return {...ranked,intersection,selected:intersection.slice(0,protocol.max)};
}

function cohortFolds(r,seed=2026){
  const random=cohortRandom(seed);
  const folds=r.indices.map(()=>-1);
  if(r.design.repeated){
    const blocks=[...r.design.blocks.values()];
    cohortShuffle(blocks,random);
    const assigned=Array.from({length:5},()=>[0,0]);
    const counts=blocks.map(rows=>({rows,ref:rows.filter(i=>i<r.nA).length,test:rows.filter(i=>i>=r.nA).length}));
    if(['ref','test'].some(key=>counts.filter(x=>x[key]).length<5))throw Error('Grouped five-fold validation needs at least five participants per class.');
    counts.sort((a,b)=>b.rows.length-a.rows.length);
    for(const {rows,ref,test} of counts){
      const cost=assigned.map(([x,y])=>ref*x/r.nA+test*y/r.nB);
      const fold=cost.indexOf(Math.min(...cost));
      assigned[fold][0]+=ref;
      assigned[fold][1]+=test;
      rows.forEach(i=>{folds[i]=fold;});
    }
    return folds;
  }
  for(const label of [0,1]){
    const ids=r.indices.flatMap((_,i)=>Number(i>=r.nA)===label?[i]:[]);
    cohortShuffle(ids,random);
    ids.forEach((v,i)=>{folds[v]=i%5;});
  }
  return folds;
}

async function cohortCrossValidate(r,protocol,outputs){
  const primary=await cohortCrossValidateRound(r,protocol,outputs,2026,true);
  try{
    const repeat=await cohortCrossValidateRound(r,protocol,outputs,2027,false);
    const aucs=[primary.auc,repeat.auc],mean=avg(aucs),sd=Math.abs(aucs[0]-aucs[1])/Math.sqrt(2);
    outputs.tsv('CV-repeat-summary',[['seed','pooled_AUC'],[2026,aucs[0]],[2027,aucs[1]],['mean',mean],['sample_SD',sd]]);
    const digits=sd>0&&sd<0.0005?5:3;
    const sdLabel=sd>0&&sd<0.000005?sd.toExponential(2):sd.toFixed(digits);
    const meanLabel=mean.toFixed(digits);
    outputs.notes.push({supplement:true,label:'Repeated internal CV',methods:'A second five-fold participant-grouped or stratified partition (seed 2027) repeated the complete training-only feature selection and model fitting. No bootstrap optimism correction was performed.',results:'Two pooled AUCs were '+aucs.map(x=>x.toFixed(digits)).join(', ')+'; mean '+meanLabel+', sample SD '+sdLabel+'.'});
    return {summary:primary.summary+' Repeated CV AUC mean ± SD: '+meanLabel+' ± '+sdLabel+'.'};
  }catch(error){
    outputs.notes.push({supplement:true,label:'Repeated internal CV',results:'The second repetition was unavailable: '+error.message});
    return {summary:primary.summary+' Second CV repetition unavailable: '+error.message,status:'partial'};
  }
}

async function cohortCrossValidateRound(r,protocol,outputs,seed,primary){
  const folds=cohortFolds(r,seed),prob=[],y=r.indices.map((_,i)=>+(i>=r.nA));
  for(let f=0;f<5;f++)if(new Set(y.filter((_,i)=>folds[i]===f)).size!==2||new Set(y.filter((_,i)=>folds[i]!==f)).size!==2)throw Error('Both classes must be represented in each held-out and training fold.');
  outputs.tsv(primary?'CV-partitions':'CV-repeat-partitions',[['sample','participant','held_out_fold'],...r.indices.map((idx,i)=>[state.samples[idx].id,state.samples[idx].participant,folds[i]+1])]);
  const weights=[];
  const logs=[['fold','training_n','held_out_n','DEGs','module','module_r','module_p','network_input','network_source','intersection','model_features','software','training_participants','paired_participants','module_test','module_BH','DE_model']];
  for(let fold=0;fold<5;fold++){
    message('researchRunStatus',lng('在训练样本内重新筛选基因 · 第 ','Repeating selection in training samples · fold ')+(fold+1)+'/5 · seed '+seed);
    const train=new Set(r.indices.filter((_,i)=>folds[i]!==fold));
    const hold=folds.flatMap((v,i)=>v===fold?[i]:[]);
    const training=await runDifferential({indices:train,strict:true,fold:true,training:true,alpha:r.alpha,effect:r.effect});
    const genes=advancedGenes(training);
    const out={fold:true,cuts:outputs.cuts,notes:[],tsv(){},figure(){}};
    const screen=await planWgcnaScreen(training,genes,out);
    let selected=[],count=0,source='No eligible module';
    if(screen.hubs.length>=3){
      const pool=new Set(screen.hubs);
      const network=await planNetworkEdges(genes.filter(x=>pool.has(x.gene)),protocol.network);
      const edges=network.edges.filter(edge=>edge[2]>=protocol.network/1000).sort((a,b)=>b[2]-a[2]);
      source=network.source;
      outputs.resources?.('STRING',network.source,network.releaseDate);
      if(edges.length){
        const topology=cohortTopology(edges,protocol);
        selected=topology.selected;
        count=topology.intersection.length;
      }
    }
    const labels=training.indices.map((_,i)=>+(i>=training.nA));
    if(selected.length){
      // Probe mapping, thresholds, graph construction, scaling and fitting use only this fold's training data.
      const features=planExpression(training,r.indices,selected);
      const matrix=r.indices.map((_,i)=>features.map(x=>x.values[i]));
      if(matrix.some(row=>!row.every(Number.isFinite)))throw Error('Missing predictor value in fold '+(fold+1)+'.');
      const fit={};
      const estimates=classify(matrix.filter((_,i)=>folds[i]!==fold),labels,hold.map(i=>matrix[i]),true,fit);
      features.forEach(({name},j)=>weights.push([fold+1,name,genes.find(g=>g.gene===name).id,fit.mean[j],fit.sd[j],fit.w[j],fit.bias]));
      hold.forEach((id,j)=>{prob[id]=estimates[j];});
    }else{
      // Retain every test case in the pooled evaluation even for a null selection.
      hold.forEach(id=>{prob[id]=avg(labels);});
    }
    logs.push([fold+1,train.size,hold.length,genes.filter(x=>x.call).length,screen.module||'none',screen.cor??'',screen.p??'',screen.hubs.length,source,count,selected.join(';')||'intercept only',screen.version,training.design.blocks.size,training.design.paired,screen.test||'NA',screen.q??'NA',training.fitInfo]);
    outputs.tsv(primary?'CV-training-audit':'CV-repeat-training-audit',logs);
  }
  if(!r.indices.every((_,i)=>Number.isFinite(prob[i])))throw Error('Incomplete out-of-fold predictions.');
  const cutoff=0.5;
  const {points,values}=rocStats(prob,y,cutoff);
  if(!primary){
    outputs.tsv('CV-repeat-probabilities',[['sample','fold','comparison','out_of_fold_probability'],...r.indices.map((id,i)=>[state.samples[id].id,folds[i]+1,y[i],prob[i]])]);
    return {auc:values[0]};
  }
  const positives=y.reduce((a,b)=>a+b,0),ranked=prob.map((p,i)=>({p,y:y[i]})).sort((a,b)=>b.p-a.p);
  let prTP=0,prFP=0,ap=0,lastRecall=0;
  const pr=[[0,1]];
  ranked.forEach((v,i)=>{prTP+=v.y;prFP+=1-v.y;if(v.p===ranked[i+1]?.p)return;const recall=prTP/positives,precision=prTP/(prTP+prFP);ap+=(recall-lastRecall)*precision;lastRecall=recall;pr.push([recall,precision]);});
  const [TP,FP,TN,FN]=values.slice(7),mccDen=Math.sqrt((TP+FP)*(TP+FN)*(TN+FP)*(TN+FN));
  const mcc=mccDen?(TP*TN-FP*FN)/mccDen:0,balanced=(values[2]+values[3])/2;
  outputs.tsv('CV-additional-metrics',[['PR_AUC_average_precision','MCC','balanced_accuracy','positive_prevalence'],[ap,mcc,balanced,positives/y.length]]);
  outputs.tsv('CV-PR',[['recall','precision'],...pr]);
  await outputs.figure(planChart('Internal precision–recall','Average precision = '+ap.toFixed(3),[{label:'Ridge logistic',points:pr},{label:'Prevalence',points:[[0,positives/y.length],[1,positives/y.length]]}],'Recall','Precision'),'CV-PR','Precision–recall curve from the primary pooled out-of-fold predictions. Area summarized by average precision.');
  const bins=[];
  for(let i=0;i<5;i++){
    const ids=prob.flatMap((v,k)=>Math.min(4,Math.floor(v*5))===i?[k]:[]);
    if(ids.length)bins.push([avg(ids.map(k=>prob[k])),avg(ids.map(k=>y[k])),ids.length]);
  }
  const dca=Array.from({length:19},(_,i)=>{
    const t=(i+1)/20,odds=t/(1-t);
    return [t,avg(prob.map((p,j)=>p<t?0:y[j]?1:-odds)),avg(y)-(1-avg(y))*odds,0];
  });
  const metricNames=['AUC','accuracy','sensitivity','specificity','PPV','F1','Brier','TP','FP','TN','FN'];
  outputs.tsv('CV-metrics',[['cutoff',...metricNames],[cutoff,...values]]);
  // The maximum Youden index is descriptive. Equal optima use the highest cutoff.
  const sorted=prob.map((p,i)=>({p,y:y[i]})).sort((a,b)=>b.p-a.p);
  let tp=0,fp=0,best=-Infinity,youden=cutoff;
  sorted.forEach(({p,y},i)=>{
    if(y)tp++;else fp++;
    if(p===sorted[i+1]?.p)return;
    const score=tp*r.nA-fp*r.nB;
    if(score>best){best=score;youden=p;}
  });
  const thresholds=[['prespecified',cutoff],['exploratory_Youden_same_OOF',youden]];
  if(outputs.cuts.decision!==cutoff)thresholds.push(['user_sensitivity',outputs.cuts.decision]);
  outputs.tsv('CV-threshold-sensitivity',[['analysis','cutoff',...metricNames,'Youden_J'],
    ...thresholds.map(([name,t])=>{
      const result=rocStats(prob,y,t).values;
      return [name,t,...result,result[2]+result[3]-1];
    })]);
  outputs.notes.push({supplement:true,label:'Exploratory probability thresholds',
    methods:'The primary threshold was 0.5. CV-threshold-sensitivity.tsv also reports the cutoff maximizing sensitivity plus specificity minus one (Youden index) on the same pooled out-of-fold predictions. This post hoc threshold is exploratory and may overestimate performance.'});
  outputs.tsv('CV-probability',[['sample','fold','comparison','out_of_fold_probability'],...r.indices.map((id,i)=>[state.samples[id].id,folds[i]+1,y[i],prob[i]])]);
  outputs.tsv('CV-calibration',[['mean_probability','observed_fraction','n'],...bins]);
  outputs.tsv('CV-roc',[['false_positive_rate','true_positive_rate'],...points]);
  outputs.tsv('CV-DCA',[['threshold','net_benefit','treat_all','treat_none'],...dca]);
  const auc=values[0].toFixed(3),brier=values[6].toFixed(3);
  const roc=planChart('Internal discrimination','Stratified five-fold CV   ·   out-of-fold AUC = '+auc,[{label:'Ridge logistic',points},{label:'Chance',points:[[0,0],[1,1]]}],'False-positive rate','True-positive rate');
  await outputs.figure(roc,'CV-ROC','Receiver operating characteristic curve from pooled out-of-fold predictions.');
  const binText=bins.length+' of 5 equal-width bins populated';
  const calibration=planChart('Internal calibration',binText+'   ·   Brier score = '+brier,[{label:'Observed',points:bins},{label:'Ideal',points:[[0,0],[1,1]]}],'Mean predicted probability','Observed fraction');
  await outputs.figure(calibration,'CV-calibration','Observed fractions of '+r.test+' samples versus mean predicted probabilities ('+binText+', n = '+bins.map(row=>row[2]).join(', ')+' in increasing probability order).');
  const bottom=Math.min(-.05,...dca.map(row=>row[1]));
  const decision=planChart('Decision curve analysis','Out-of-fold predictions   ·   observed sample prevalence '+(100*avg(y)).toFixed(1)+'%',
    ['Model','Treat all','Treat none'].map((label,i)=>({label,points:dca.map(row=>[row[0],row[i+1]])})),'Threshold probability','Net benefit',bottom,1);
  await outputs.figure(decision,'CV-DCA','Exploratory net benefit at thresholds of 0.05 to 0.95. Values below the displayed range are provided in the table.');
  const selection=await modelWeights(weights,outputs);
  let sensitivity,sensitivityNote;
  if(outputs.flags?.some(Boolean)){
    const keep=(_,i)=>!outputs.flags[i];
    if(new Set(y.filter(keep)).size===2){
      const adjusted=rocStats(prob.filter(keep),y.filter(keep),cutoff);
      sensitivity=' Excluding flagged observations from the fixed held-out predictions yielded AUC '+adjusted.values[0].toFixed(3)+' (n = '+y.filter(keep).length+').';
      const delta=adjusted.values[0]-values[0];
      const change=delta!==0&&Math.abs(delta)<.001?delta.toExponential(2):delta.toFixed(3);
      sensitivityNote={supplement:true,label:'PCA sensitivity analysis',results:sensitivity.trim()+' The signed AUC change was '+change+'. '+(Math.abs(delta)>.05?'The absolute change exceeded 0.05, indicating sensitivity to flagged observations. ':'')+'We retained the original predictions without model refitting.'};
      outputs.tsv('CV-PCA-sensitivity',[[...metricNames,'pooled_primary_auc','delta_auc','absolute_change_gt_0.05','refitted'],[...adjusted.values,values[0],delta,Math.abs(delta)>.05,false]]);
    }
  }
  const nulls=logs.slice(1).filter(row=>row[10]==='intercept only').length;
  const imbalance=Math.min(r.nA,r.nB)<.2*y.length?
    ' The smaller class contributed only '+Math.min(r.nA,r.nB)+' of '+y.length+' samples. This imbalance can obscure poor minority-class performance in overall accuracy and makes calibration estimates imprecise.':'';
  const minority=Math.min(r.nA,r.nB);
  const minorityErrors=r.nA<r.nB?values[8]:values[10];
  const warning=r.nA===r.nB?' Classes had equal sample counts.':' The minority class comprised '+minority+' of '+y.length+' samples ('+(100*minority/y.length).toFixed(1)+'%); '+minorityErrors+' were misclassified.'+(minority<.2*y.length?' Class imbalance limits precision for '+(r.nA<r.nB?'specificity':'sensitivity')+'.':'');
  outputs.tsv('CV-minority-class',[['group','n','fraction','errors','sensitivity','specificity'],[r.nA===r.nB?'equal sizes':r.nA<r.nB?r.ref:r.test,minority,minority/y.length,r.nA===r.nB?'NA':minorityErrors,values[2],values[3]]]);
  if(!mccDen){
    const predicted=TP+FP?r.test:r.ref;
    r.modelCaution='At the prespecified threshold of 0.5, the model assigned every sample to the '+predicted+' group. It failed to distinguish the two groups at this threshold.';
  }else if(values[0]>=.9&&values[r.nA<r.nB?3:2]<.8&&r.nA!==r.nB){
    r.modelCaution='High pooled discrimination coexisted with limited '+(r.nA<r.nB?'specificity':'sensitivity')+' in the smaller class at 0.5. Clinical utility is unestablished.';
  }
  outputs.validation={auc,brier,sensitivity:values[2].toFixed(3),specificity:values[3].toFixed(3)};
  const summary='Pooled out-of-fold AUC = '+auc+', average precision = '+ap.toFixed(3)+', Brier score = '+brier+', MCC = '+mcc.toFixed(3)+', balanced accuracy = '+balanced.toFixed(3)+'. At threshold 0.5, sensitivity was '+values[2].toFixed(3)+' and specificity was '+values[3].toFixed(3)+'.'+warning;
  const sparse=nulls?' For '+nulls+' training folds with no eligible genes, predictions used the corresponding training prevalence.':'';
  const limited=y.length<100||Math.min(r.nA,r.nB)<20?' The small sample size limits precision'+(values[0]>=.9?' despite high apparent discrimination':'')+'.':'';
  outputs.notes.push({references:['prediction','resample','dca'],methods:(r.design.repeated?'All observations from a participant were assigned together, balancing classes across folds. ':'')+'Fold-specific feature selection was repeated within each training fold. The primary round of stratified five-fold cross-validation (seed 2026) included differential testing, probe selection, module construction, STRING filtering and topology ranking within each training fold. Up to '+protocol.max+' fold-specific features were standardized with training means and population standard deviations. Ridge logistic regression used mean log loss and penalty 0.1 × ‖β‖²/2 with an unpenalized intercept (180 gradient updates). Empty selections predicted training prevalence. The primary probability cutoff was 0.5 with '+r.test+' coded as positive. We used pooled out-of-fold probabilities for ROC analysis, precision–recall (average precision), MCC, balanced accuracy, calibration, the Brier score and decision curves from 0.05 to 0.95 in increments of 0.05. This design used internal validation only, with no external validation and no bootstrap optimism correction.',
    results:summary+(mccDen?'':' All predictions fell in one class. The Matthews correlation coefficient had a zero denominator and was reported as zero by convention.')+sparse+selection,
    discussion:'This is an internal estimate with no external validation. Clinical performance remains unknown. Internal validation evaluates the selection and modeling procedure. Full-cohort hubs can differ from fold-specific features. Calibration and decision curves reflect the sampled class proportions and require independent assessment before application to other populations.'+limited+imbalance});
  if(sensitivityNote)outputs.notes.push(sensitivityNote);
  return {summary,auc:values[0]};
}


function cohortRanks(values){
  const indices=values.map((_,i)=>i).sort((a,b)=>values[a]-values[b]),rank=[];
  for(let i=0;i<indices.length;){
    let end=i+1;
    while(end<indices.length&&values[indices[end]]===values[indices[i]])end++;
    for(let j=i;j<end;j++)rank[indices[j]]=(i+1+end)/2;
    i=end;
  }
  return rank;
}

async function cohortEstimate(r,profile,outputs){
  const common=new Set((await response('estimate-common.txt').then(res=>res.text())).trim().split('\n'));
  const defs=cells(await response('estimate-signatures.tsv').then(res=>res.text())).slice(1);
  const vectors=planExpression(r,r.indices,advancedGenes(r).map(x=>x.gene).filter(g=>common.has(g)))
    .filter(x=>x.values.every(Number.isFinite)).sort((a,b)=>a.name.localeCompare(b.name));
  const sets=[0,1].map(col=>{
    const names=new Set(defs.map(row=>row[col]));
    return new Set(vectors.flatMap((x,i)=>names.has(x.name)?[i]:[]));
  });
  if(vectors.length<5000||sets.some(set=>set.size<70))throw Error('Insufficient ESTIMATE coverage (need ≥ 5,000 common genes and ≥ 70 per signature).');
  const scores=r.indices.map((_,j)=>{
    const rank=cohortRanks(vectors.map(row=>row.values[j]));
    const order=rank.map((_,i)=>i).sort((a,b)=>rank[b]-rank[a]);
    const [stromal,immune]=sets.map(hits=>{
      let weight=0;
      for(const i of hits)weight+=rank[i]**.25;
      let sum=0,cumulative=0;
      for(const i of order){
        cumulative+=hits.has(i)?rank[i]**.25/weight:-1/(order.length-hits.size);
        sum+=cumulative;
      }
      return sum;
    });
    const combined=stromal+immune;
    const eligible=profile.tumor&&profile.affy&&profile.type==='array'&&r.method==='limma'&&j>=r.nA;
    const purity=eligible?Math.cos(.6049872018+.0001467884*combined):null;
    return {stromal,immune,combined,purity:purity!==null&&purity>=0?purity:null};
  });
  outputs.tsv('ESTIMATE',[['sample','group','stromal','immune','estimate','Affymetrix_tumor_purity'],...scores.map((s,i)=>[state.samples[r.indices[i]].id,i<r.nA?r.ref:r.test,s.stromal,s.immune,s.combined,s.purity??'NA'])]);
  const rows=['stromal','immune','combined'].map((key,i)=>({name:['Stromal','Immune','ESTIMATE'][i],values:scores.map(x=>x[key])}));
  const participantTest=await testParticipantScores(rows,r,true);
  if(!participantTest)await testScoreGroups(rows,r.nA);
  outputs.tsv('ESTIMATE-groups',[['score','mean_reference','mean_comparison','p','padj',...participantTest.header],
    ...rows.map(row=>[row.name,avg(row.values.slice(0,r.nA)),avg(row.values.slice(r.nA)),row.p,row.q,...participantTest.fields(row)])]);
  const pooled=rows[2].values;
  const center=avg(pooled),sd=Math.sqrt(avg(pooled.map(v=>(v-center)**2)));
  outputs.compositionSignal||=sd>0&&Math.abs(avg(pooled.slice(0,r.nA))-avg(pooled.slice(r.nA)))>=.8*sd;
  const {canvas}=planCanvas('Stromal and immune scores','');
  drawScoreBoxplots(canvas,'Stromal and immune scores','ESTIMATE   ·   bulk expression signatures','Enrichment score',rows,r.nA,r.ref,r.test);
  await outputs.figure(canvas,'estimate','Expression-derived stromal, immune and combined ESTIMATE scores. '+(participantTest?participantTest.method:'Two-sided Wilcoxon rank-sum')+' tests were BH-adjusted across the three scores.');
  const summary=vectors.length+' common genes, '+sets[0].size+' stromal and '+sets[1].size+' immune markers.';
  outputs.notes.push({references:['estimate'],methods:'ESTIMATE scores used the tidyestimate 1.1.1 common-gene background and signature sets. Within-sample enrichment scores integrated a weighted rank walk (exponent 0.25). We compared the three scores by '+(participantTest?participantTest.method:'two-sided Wilcoxon rank-sum')+' tests with BH correction. '+(profile.affy&&profile.tumor?'For Affymetrix tumor samples we used cos(0.6049872018 + 0.0001467884 × combined score) and excluded negative predictions.':'The combined score was treated as a proxy for non-tumor admixture.'),
    results:'The expression matrix covered '+summary+' Average combined scores were '+avg(rows[2].values.slice(0,r.nA)).toFixed(1)+' in '+r.ref+' and '+avg(rows[2].values.slice(r.nA)).toFixed(1)+' in '+r.test+'.'});
  return {value:scores,summary,brief:'Mean '+avg(pooled.slice(0,r.nA)).toFixed(1)+' vs '+avg(pooled.slice(r.nA)).toFixed(1)+' (reference vs comparison)'};
}

async function cohortAssociation(r,hubs,immune,estimate,profile,outputs){
  const usePurity=profile.tumor&&profile.affy;
  const control=usePurity?'Affymetrix ESTIMATE purity':profile.tumor?'ESTIMATE admixture proxy':'group indicator';
  if(profile.tumor&&!estimate)throw Error('Admixture adjustment requires adequate ESTIMATE gene coverage.');
  const covariate=r.indices.map((_,j)=>!profile.tumor?Number(j>=r.nA):usePurity?estimate[j].purity:estimate[j].combined);
  const indices=r.indices.flatMap((_,j)=>(!profile.tumor||j>=r.nA)&&Number.isFinite(covariate[j])?[j]:[]);
  if(indices.length<10)throw Error('At least 10 eligible samples are required for adjusted correlations.');
  if([...r.design.blocks.values()].some(block=>block.filter(j=>indices.includes(j)).length>1))throw Error('Adjusted associations need independent participants within the selected scope; repeated specimens remain.');
  const z=cohortRanks(indices.map(j=>covariate[j])),mean=avg(z);
  if(!z.some(x=>x!==z[0]))throw Error('The adjustment variable has zero variance.');
  const residual=values=>{
    const rank=cohortRanks(indices.map(j=>values[j])),center=avg(rank);
    const slope=avg(rank.map((v,i)=>(v-center)*(z[i]-mean)))/avg(z.map(v=>(v-mean)**2));
    return rank.map((v,i)=>v-center-slope*(z[i]-mean));
  };
  const features=planExpression(r,r.indices,hubs);
  const tests=[];
  for(const x of features){
    const a=residual(x.values);
    for(const cell of immune){
      const b=residual(cell.values);
      const value=pearson(a,b);
      if(Number.isFinite(value))tests.push({gene:x.name,cell:cell.name,value,
        raw:pearson(cohortRanks(indices.map(j=>x.values[j])),cohortRanks(indices.map(j=>cell.values[j]))) });
    }
  }
  if(!tests.length)throw Error('No variable adjusted gene and cell pairs.');
  const {partialP}=await analysisEngine();
  const p=await partialP(tests.map(t=>t.value),indices.length);
  const rawP=await partialP(tests.map(t=>t.raw),indices.length,0);
  const unadjusted=tests.map((test,i)=>({test,p:rawP[i]}));
  advAdjust(unadjusted);
  for(const entry of unadjusted){
    entry.test.rawP=entry.p;
    entry.test.rawQ=entry.q;
  }
  tests.forEach((test,i)=>{test.p=p[i];});
  advAdjust(tests);
  const {rho,immP}=outputs.cuts;
  for(const t of tests)t.pass=Math.abs(t.value)>rho&&t.q<immP;
  outputs.tsv('immune-associations',[['gene','cell','n','covariate','unadjusted_rho','partial_rho','p','padj','pass','unadjusted_p','unadjusted_BH'],...tests.map(x=>[x.gene,x.cell,indices.length,control,x.raw,x.value,x.p,x.q,x.pass,x.rawP,x.rawQ])]);
  outputs.adjustment=control;
  const passing=tests.filter(x=>x.pass).length;
  const heading=usePurity?'Purity-adjusted hub–immune associations':profile.tumor?'Admixture-adjusted hub–immune associations':'Group-adjusted hub–immune associations';
  const figure=effectPlot(heading,'Partial Spearman   ·   '+control+'   ·   n = '+indices.length+'   ·   '+passing+'/'+tests.length+' pass |ρ| > '+rho+' and BH P < '+immP,tests.slice().sort((a,b)=>Number(b.pass)-Number(a.pass)||a.q-b.q||a.p-b.p).map(x=>({...x,label:x.gene+' · '+x.cell.replaceAll('.',' ')})),'Partial Spearman ρ');
  await outputs.figure(figure,'immune-correlations','Partial Spearman estimates adjusted for '+control+' (n = '+indices.length+'). Only adjusted coefficients are plotted, up to 14 pairs ranked by eligibility, adjusted P and nominal P. '+(passing?'Asterisks require both |ρ| > '+rho+' and adjusted-model BH P < '+immP+'.':'No pair met both thresholds.'));
  const lead=tests.slice().sort((a,b)=>Math.abs(b.value)-Math.abs(a.value))[0];
  const summary=passing+'/'+tests.length+' pairs met both criteria after adjustment for '+control+'.'+(passing?'':' No association was detected under the prespecified criteria. Power was limited and unadjusted correlations may reflect cell composition.');
  outputs.notes.push({references:['spearman','bh'],methods:'We computed partial Spearman correlations between hub expression and LM22 relative fractions in '+indices.length+(profile.tumor?' '+r.test+' samples':' samples')+' by residualizing ranks on '+control+'. We used two-sided approximate t tests (n − 3 degrees of freedom), |ρ| > '+rho+' and BH-adjusted P < '+immP+' across pairs. Unadjusted Spearman tests used the same samples (n − 2 degrees of freedom) and separate BH correction. Only partial correlations determined figure annotations.',
    results:summary+' The largest absolute coefficient involved '+lead.gene+' and '+lead.cell.replaceAll('.',' ')+' (unadjusted ρ = '+lead.raw.toFixed(3)+', partial ρ = '+lead.value.toFixed(3)+', P = '+reportP(lead.p)+', adjusted P = '+reportP(lead.q)+').',
    discussion:'The fraction estimates and expression measurements share the same matrix. Marker overlap, compositional constraints and imperfect adjustment can contribute to these associations.'});
  return {summary,brief:passing+' / '+tests.length+' adjusted pairs passed'};
}


// Full ranked expression is independent of the DEG cutoff. Each library has its own BH family.
async function cohortGsea(r,genes,library,outputs){
  const cutoff=outputs.cuts.gseaQ;
  const report=await runPreranked({...r,alpha:cutoff},genes,{library,fdr:cutoff,strict:true});
  const rows=report.rows.slice(1),hits=rows.filter(x=>x[5]<cutoff);
  outputs.tsv('GSEA-'+library,report.rows);
  if(library==='hallmark')outputs.tsv('GSEA-ranking',report.extra);
  await outputs.figure($('gseaAdvancedPlot'),'GSEA-'+library,report.caption+' '+libraries[library][0]+'; BH adjustment within this library.');
  // Describe the shared method once, listing only libraries that actually ran.
  if(!outputs.gseaMethod){
    outputs.gseaMethod={libraries:[],references:['gsea','bh'],
      discussion:'The ranked enrichment tests assess coordinated shifts across the expression contrast and complement enrichment tests on thresholded genes.'};
    outputs.notes.push(outputs.gseaMethod);
  }
  const method=outputs.gseaMethod;
  method.libraries.push(libraries[library][0]);
  method.references.push(library==='reactome'?'enrichr':library);
  method.methods='We ranked '+size(genes.length)+' mapped genes by signed −log₁₀ nominal P for preranked GSEA ('+method.libraries.join(', ')+'). We tested sets of 15–500 mapped genes against 999 random sets per size (seed 2026), normalized enrichment scores by sign and applied BH correction separately within each library.';
  outputs.notes.push({results:libraries[library][0]+' GSEA. '+report.summary[1]});
  if(library==='reactome')outputs.resources?.('Reactome 2022','Enrichr library: https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=Reactome_2022');
  return {summary:hits.length+'/'+rows.length+' sets passed BH < '+cutoff,brief:hits.length+'/'+rows.length+' pathways'};
}

// The two scores use the same published marker definitions but different scoring rules.
async function cohortOrthogonalImmune(r,immune,outputs){
  const vectors=planExpression(r,r.indices,advancedGenes(r).map(x=>x.gene)).filter(x=>x.values.every(Number.isFinite));
  const lookup=new Map(vectors.map(x=>[x.name,x.values]));
  const sets=new Map();
  for(const [gene,cell] of cells(await response('mcpcounter-markers.tsv').then(x=>x.text())).slice(1)){
    const name=cell.replaceAll('"',''),symbol=gene.replaceAll('"','').toUpperCase();
    if(!sets.has(name))sets.set(name,new Set());
    sets.get(name).add(symbol);
  }
  const eligible=[...sets].map(([name,genes])=>({name,size:genes.size,genes:[...genes].filter(g=>lookup.has(g))})).filter(x=>x.genes.length>=5&&x.genes.length/x.size>=.2);
  if(!eligible.length)throw Error('Insufficient MCP-counter marker coverage (≥5 and ≥20%).');
  const matrix=[['gene',...r.indices.map(i=>state.samples[i].id)],...vectors.map(x=>[x.name,...x.values])];
  const ssgsea=planSsGsea(matrix,eligible.flatMap(x=>x.genes.map(g=>[x.name,g])));
  const mcp=eligible.map(x=>[x.name,...r.indices.map((_,j)=>avg(x.genes.map(g=>lookup.get(g)[j])))]);
  const stats=[];
  for(const [method,table] of [['MCP-counter marker mean',mcp],['ssGSEA',ssgsea.slice(1)]]){
    const rows=table.map(([name,...values])=>({name,values,delta:avg(values.slice(r.nA))-avg(values.slice(0,r.nA))}));
    const test=await testParticipantScores(rows,r,true);
    const key=method==='ssGSEA'?'ssGSEA':'MCP';
    outputs.tsv(key+'-scores',[matrix[0].map((x,i)=>i?x:'signature'),...table]);
    outputs.tsv(key+'-groups',[['signature','matched','total','difference','p','BH',...test.header],...rows.map(x=>[x.name,eligible.find(y=>y.name===x.name).genes.length,eligible.find(y=>y.name===x.name).size,x.delta,x.p,x.q,...test.fields(x)])]);
    await outputs.figure(effectPlot(method+' immune scores',test.method+' · BH < '+outputs.cuts.immQ,rows.slice().sort((a,b)=>a.p-b.p).map(x=>({...x,label:x.name,value:x.delta,pass:x.q<outputs.cuts.immQ})), 'Mean score difference'), 'immune-'+key,method+' signature group effects; BH correction within method.');
    stats.push({method,rows,test});
  }
  const paired=stats[0].rows.map(x=>{const y=stats[1].rows.find(y=>y.name===x.name);return [x.name,x.delta,x.q,y.delta,y.q,Math.sign(x.delta)===Math.sign(y.delta),x.q<outputs.cuts.immQ&&y.q<outputs.cuts.immQ];});
  outputs.tsv('immune-method-concordance',[['signature','marker_mean_delta','marker_mean_BH','ssGSEA_delta','ssGSEA_BH','same_direction','both_BH_pass'],...paired]);
  const summary=stats.map(x=>x.method+': '+x.rows.filter(y=>y.q<outputs.cuts.immQ).length+'/'+x.rows.length+' significant').join('; ')+'. '+paired.filter(x=>x[5]&&x[6]).length+'/'+paired.length+' signatures were significant in both and directionally consistent.';
  outputs.notes.push({references:['immune','gsva','bh'],methods:'MCP-counter marker sets (≥5 measured markers and ≥20% coverage) were summarized by mean normalized expression and weighted rank-integral ssGSEA (exponent 0.25, global score-range scaling). '+stats[0].test.method+' and separate BH correction were used for each scoring method. '+stats[0].test.detail,results:summary,discussion:'These complementary immune signature scores use the same expression data and marker reference, and therefore provide convergent scoring evidence rather than independent replication. LM22 estimates relative fractions; signature scores are not cell fractions. Absence of marker overlap does not exclude immune biology.'});
  return {summary,brief:paired.filter(x=>x[5]&&x[6]).length+'/'+paired.length+' concordant significant signatures'};
}

// Invert the standardized expression correlation matrix for VIF; singular designs are reported explicitly.
function correlationVif(matrix){
  const n=matrix.length;
  const a=matrix.map((row,i)=>[...row,...Array.from({length:n},(_,j)=>+(i===j))]);
  for(let i=0;i<n;i++){
    let pivot=i;
    for(let j=i+1;j<n;j++)if(Math.abs(a[j][i])>Math.abs(a[pivot][i]))pivot=j;
    if(!Number.isFinite(a[pivot][i])||Math.abs(a[pivot][i])<1e-10)return Array(n).fill('singular');
    [a[i],a[pivot]]=[a[pivot],a[i]];
    const d=a[i][i];a[i]=a[i].map(x=>x/d);
    for(let j=0;j<n;j++)if(j!==i){const f=a[j][i];a[j]=a[j].map((x,k)=>x-f*a[i][k]);}
  }
  return a.map((row,i)=>row[n+i]);
}
async function cohortCollinearity(r,ranking,outputs){
  const groups=[['all_strict',ranking.intersection],['top10',ranking.intersection.slice(0,10)],['retained',ranking.selected]];
  const all=planExpression(r,r.indices,ranking.intersection).filter(x=>x.values.every(Number.isFinite));
  const pairs=[['scope','gene_a','gene_b','spearman_rho']],vifs=[['scope','gene','VIF']],summaries=[['scope','n','max_abs_spearman','max_VIF','genes']];
  for(const [scope,names] of groups){
    const rows=all.filter(x=>names.includes(x.name)),ranks=rows.map(x=>cohortRanks(x.values));
    const pearsons=rows.map(x=>rows.map(y=>pearson(x.values,y.values)));
    const vif=correlationVif(pearsons),correlations=[];
    for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++){
      const rho=pearson(ranks[i],ranks[j]);correlations.push(Math.abs(rho));pairs.push([scope,rows[i].name,rows[j].name,rho]);
    }
    rows.forEach((x,i)=>vifs.push([scope,x.name,vif[i]]));
    summaries.push([scope,rows.length,correlations.length?Math.max(...correlations):'NA',!vif.length?'NA':vif.every(Number.isFinite)?Math.max(...vif):'singular',rows.map(x=>x.name).join(';')]);
  }
  outputs.tsv('Hub-collinearity',pairs);outputs.tsv('Hub-VIF',vifs);outputs.tsv('Hub-cap-sensitivity',summaries);
  const scopeNames={all_strict:'Strict intersection',top10:'Top 10 cap',retained:'Retained panel'};
  const vifLabel=value=>Number.isFinite(value)?value.toFixed(2):value;
  const summary=summaries.slice(1).map(x=>scopeNames[x[0]]+': '+x[1]+' genes, max |ρ| '+(Number.isFinite(x[2])?x[2].toFixed(3):x[2])+', max VIF '+vifLabel(x[3])).join('; ');
  const brief=ranking.intersection.length+' strict · '+ranking.selected.length+' retained · max VIF '+vifLabel(summaries[3][3]);
  outputs.notes.push({methods:'We assessed descriptive Spearman pairwise correlations and variance inflation factors from the inverse Pearson correlation matrix for all strict-intersection genes, the first 10 by rank sum and the retained hub panel. We flagged singular matrices.',results:summary+'. The feature cap did not change the strict intersection.',discussion:'The comparison describes full-cohort collinearity and panel size sensitivity.'+(outputs.planStars===3?' It does not evaluate out-of-fold predictive performance of alternative panel caps.':'')});
  return {summary,brief};
}

async function cohortFocusedPhenotype(r,signature,outputs){
  const {pathways,scores}=await planGsvaMatrix(r,outputs);
  const key=String(signature).toLowerCase().replaceAll('_',' ');
  const i=pathways.findIndex(p=>p.library==='Hallmark'&&p.name.toLowerCase().replace(/^hallmark[_ ]/,'').replaceAll('_',' ')===key);
  if(i<0)throw Error('Selected Hallmark signature did not meet measured gene coverage.');
  const row={name:pathways[i].name,values:scores[i]};
  const test=await testParticipantScores([row],r,true);
  outputs.tsv('Focused-phenotype',[['sample','group','score'],...r.indices.map((id,j)=>[state.samples[id].id,j<r.nA?r.ref:r.test,row.values[j]])]);
  outputs.tsv('Focused-phenotype-test',[['signature','matched','p','BH',...test.header],[row.name,pathways[i].ids.length,row.p,row.q,...test.fields(row)]]);
  const {canvas}=planCanvas('Focused phenotype score','');
  drawScoreBoxplots(canvas,row.name,'Hallmark GSVA · '+test.method,'GSVA score',[row],r.nA,r.ref,r.test);
  await outputs.figure(canvas,'Focused-phenotype','Prespecified Hallmark signature score by phenotype.');
  const summary=row.name+': '+pathways[i].ids.length+' measured genes, adjusted P = '+reportP(row.q)+'.';
  outputs.notes.push({references:['gsva','hallmark'],supplement:true,label:'Focused phenotype',methods:'Empirical GSVA score compared using '+test.method+'. '+test.detail,results:summary,discussion:'The selected signature is a descriptive expression score.'});
  return {summary};
}
