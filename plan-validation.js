'use strict';

function planNetworkInputs(candidates,limit,uploaded){
  const ordered=[...candidates].sort((a,b)=>a.q-b.q||Math.abs(b.fc)-Math.abs(a.fc)||a.gene.localeCompare(b.gene));
  return uploaded?ordered:ordered.slice(0,limit);
}

async function planImportString(file,candidates){
  const input=file.name.endsWith('.gz')?await unzip(await new Response(file)):await file.text();
  const data=cells(input);
  const header=data.shift().map(x=>x.toLowerCase().trim());
  const a=header.indexOf('preferredname_a'),b=header.indexOf('preferredname_b'),s=header.indexOf('score');
  const cols=a>=0&&b>=0&&s>=0?[a,b,s]:[header.indexOf('protein_a'),header.indexOf('protein_b'),header.indexOf('string_score')];
  if(cols.includes(-1))throw Error('STRING TSV must contain preferredName_A, preferredName_B, score (or protein_a, protein_b, STRING_score), with gene symbols.');
  const set=new Set(candidates.map(row=>row.gene));
  const result=uniquePpiEdges(data.flatMap(row=>{
    const [a,b,raw]=cols.map(i=>row[i]),n=Number(raw);
    return set.has(a)&&set.has(b)&&raw?.trim()&&Number.isFinite(n)?[[a,b,n>1?n/1000:n]]:[];
  }));
  if(!result.length)throw Error('No STRING edges matched the selected DEG symbols.');
  return result;
}

function readPlanExternalMatrix(text,genes){
  const [header,...body]=cells(text);
  if(header.length<3||new Set(header.slice(1)).size!==header.length-1||header.slice(1).some(x=>!x))throw Error('External expression TSV needs unique sample columns.');
  const rows=new Map();
  for(const [symbol,...values] of body){
    const gene=symbol?.toUpperCase();
    if(!genes.includes(gene))continue;
    if(rows.has(gene)||values.length!==header.length-1)throw Error('Duplicate gene or mismatched columns in external expression: '+gene);
    rows.set(gene,values.map(v=>v.trim()?Number(v):NaN));
  }
  const absent=genes.filter(gene=>!rows.has(gene));
  if(absent.length)throw Error('External expression is missing locked genes: '+absent.join(', '));
  return {samples:header.slice(1),rows};
}

function lockedPlanScore(matrix,coefficients,index){
  return coefficients.reduce((sum,c)=>sum+c.beta*(matrix.rows.get(c.gene)[index]-c.center)/c.scale,0);
}

async function planBinaryLabels(file){
  const data=cells(await file.text());
  if(data.shift()?.map(v=>v.trim().toLowerCase()).join('\t')!=='sample\tstatus')throw Error('Use an external outcome TSV with sample and status (0=reference, 1=comparison).');
  const result=new Map();
  for(const [id,status] of data){
    if(!id||result.has(id)||!['0','1'].includes(status))throw Error('Invalid/duplicate sample or non-binary status: '+id);
    result.set(id,Number(status));
  }
  return result;
}

function planReadCoefficients(table){
  const [header,...rows]=table;
  const fields=['gene','beta','center','scale'].map(name=>header.indexOf(name));
  if(fields.includes(-1))throw Error('The fitted model did not return training centers and scales.');
  return rows.filter(row=>row[0]!=='Intercept').map(row=>{
    const [gene,beta,center,scale]=fields.map(i=>row[i]);
    if(!gene||![beta,center,scale].every(v=>v?.trim()&&Number.isFinite(+v))||!(+scale>0))throw Error('Invalid locked coefficient table.');
    return {gene,beta:+beta,center:+center,scale:+scale};
  });
}

async function planValidateExternalCox(risk,inputs,outputs){
  if(!inputs.extMatrix||!inputs.extSurvival)throw Error('Upload an independent normalized expression matrix and survival TSV.');
  const metadata=await planSurvivalInput(inputs.extSurvival);
  const external=readPlanExternalMatrix(await inputs.extMatrix.text(),risk.names);
  const scores=external.samples.flatMap((id,i)=>{
    const observed=metadata.get(id);
    const score=lockedPlanScore(external,risk.coefficients,i);
    return observed&&Number.isFinite(score)?[[id,...observed,score,score>risk.cutoff?'high':'low',...risk.names.map(g=>external.rows.get(g)[i])]]:[];
  });
  const {planExternalCox}=await analysisEngine();
  const [meta,km,roc]=await planExternalCox(asTsv([['sample','time','event','score','risk',...risk.names],...scores]),inputs.time);
  outputs.tsv('external-Cox-risk-scores',[['sample','time','event','RiskScore','risk_group'],...scores.map(row=>row.slice(0,5))]);
  const effects=cells(meta).slice(1),betas=new Map(risk.coefficients.map(c=>[c.gene,c.beta]));
  const concordant=effects.filter(([gene,beta])=>Number.isFinite(Number(beta))&&Number(beta)!==0&&Math.sign(Number(beta))===Math.sign(betas.get(gene)));
  outputs.tsv('external-Cox-metrics-direction',[['gene','external_univariate_beta','n','events','C_index','time_AUC','same_sign_as_training_multivariable_beta'],
    ...effects.map(row=>[...row,concordant.includes(row)?'yes':row[1]==='NA'?'NA':'no'])]);
  outputs.tsv('external-KM-points',cells(km));
  outputs.tsv('external-time-ROC-points',cells(roc));
  const points=cells(km).slice(1),max=Math.max(...points.map(row=>Number(row[1])));
  if(max>0){
    const series=['low','high'].map(label=>{
      const curve=[[0,1]];
      for(const row of points.filter(row=>row[0]===label)){
        curve.push([Number(row[1])/max,curve.at(-1)[1]],[Number(row[1])/max,Number(row[2])]);
      }
      return {label,points:curve};
    });
    await outputs.figure(planChart('Kaplan–Meier · external','Fixed discovery risk threshold',series,'Follow-up / '+max.toFixed(1),'Survival probability'),'external-KM','External cohort Kaplan–Meier curves with the discovery threshold.');
  }
  const curve=cells(roc).slice(1).map(row=>row.map(Number)).filter(row=>row.every(Number.isFinite));
  if(curve.length)await outputs.figure(planChart('External time-dependent ROC','Time = '+inputs.time,[{label:'Locked Cox score',points:curve}],'False positive rate','True positive rate'),'external-time-ROC','External time-dependent ROC at the specified time horizon.');
  const [, ,n,events,c,auc]=effects[0]||[];
  outputs.notes.push({references:['cox','timeroc'],methods:`Independent expression (${inputs.extMatrix.name}) and survival (${inputs.extSurvival.name}) were joined by sample identifier. Training features, scaling, coefficients and median risk cutoff were reused without refitting. Kaplan–Meier, Harrell C and marginal IPCW time-dependent ROC at ${inputs.time} were computed in the external cohort. External univariate Cox signs were compared with the discovery multivariable coefficient signs.`,
    results:`The external analysis included ${n} samples and ${events} events (C-index ${c}, time AUC ${auc}). ${concordant.length} of ${effects.length} locked genes matched the direction of their training coefficients.`});
  return {scores,external};
}

async function planRunFiveModels(r,split,hubs,outputs,xgbFile){
  if(hubs.length<3)throw Error('At least three mapped strict network hubs are required for five-algorithm filtering.');
  const trainGenes=planExpression(r,r.indices,hubs);
  const input=[['label',...trainGenes.map(row=>row.name)],...r.indices.map((id,i)=>[
    Number(state.samples[id].group===r.test),...trainGenes.map(row=>row.values[i])
  ]).filter(row=>row.every(Number.isFinite))];
  outputs.tsv('8A-training-features',input);
  outputs.archive.file('8A-xgboost.R',await response('plan8a-xgboost.R').then(res=>res.text()));
  let xgb=[];
  if(xgbFile){
    const imported=planReadPriorEvidence(await xgbFile.text(),['gene','gain']);
    const allowed=new Set(trainGenes.map(row=>row.name));
    if(imported.some(([gene,gain])=>!allowed.has(gene)||!gain?.trim()||!Number.isFinite(+gain)||+gain<=0)||new Set(imported.map(row=>row[0])).size!==imported.length)
      throw Error('XGBoost TSV contains unknown or duplicate features, or invalid gain values.');
    xgb=imported.sort((a,b)=>+b[1]-+a[1]||a[0].localeCompare(b[0])).map(row=>row[0]);
  }
  const {planFiveModels}=await analysisEngine();
  const [ranks,fit,meta]=await planFiveModels(asTsv(input),20,xgb);
  const ranking=cells(ranks),coefs=cells(fit);
  const selected=ranking.slice(1).filter(row=>row.at(-1)==='TRUE').map(row=>row[0]);
  outputs.tsv('five-algorithm-ranks',ranking);
  outputs.tsv('five-algorithm-intersection',[['gene'],...selected.map(gene=>[gene])]);
  outputs.tsv('five-algorithm-locked-model',coefs);
  const [lambda,forest,availability,top,complete]=meta.split('\n');
  const partial=complete!=='TRUE';
  outputs.notes.push({references:['glmnet'],methods:`LASSO, radial SVM-RFE, Boruta and random forest feature selection used only discovery samples. LASSO used stratified five-fold CV at lambda.min (${lambda}), radial SVM-RFE used 5×5 resampling, Boruta used up to 100 runs at p=0.01 with confirmed features only, RF selected ${forest} trees by OOB error over 1–100 trees,; ${partial?'XGBoost ranks were unavailable, so a five-method intersection was not computed.':'XGBoost gains were supplied in '+xgbFile.name+' for the same discovery feature set; up to '+top+' features per algorithm were intersected.'}`,
    results:`${partial?'Four rankings were available.':'The strict five-method intersection retained '+selected.length+' genes'+(selected.length?' ('+selected.join(', ')+')':'')+'.'} Logistic fit status: ${availability}.`});
  const coefficients=planReadCoefficients(coefs);
  const intercept=Number(coefs.find(row=>row[0]==='Intercept')?.[1]);
  if(!coefficients.length||!Number.isFinite(intercept))return {hubs:selected,coefficients:[],intercept:NaN,partial};
  const indices=split.test,values=planExpression(r,indices,coefficients.map(c=>c.gene));
  const byGene=new Map(values.map(v=>[v.name,v.values]));
  const validation=indices.flatMap((id,i)=>{
    const score=intercept+coefficients.reduce((sum,c)=>sum+c.beta*(byGene.get(c.gene)[i]-c.center)/c.scale,0);
    return Number.isFinite(score)?[[state.samples[id].id,Number(state.samples[id].group===r.test),1/(1+Math.exp(-score))]]:[];
  });
  if(new Set(validation.map(row=>row[1])).size===2){
    const out=rocStats(validation.map(row=>row[2]),validation.map(row=>row[1]));
    outputs.tsv('8A-internal-holdout',[['sample','label','probability'],...validation]);
    await outputs.figure(planChart('Internal holdout ROC','Locked five-method model',[{label:'AUC '+out.values[0].toFixed(3),points:out.points}],'False positive rate','True positive rate'),'8A-holdout-ROC','Internal holdout ROC for the locked logistic model.');
    outputs.notes.push({results:`Internal holdout AUC was ${out.values[0].toFixed(3)} (n=${validation.length}).`});
  }
  return {hubs:selected,coefficients,intercept,partial};
}

async function planExternalAuc(model,inputs,r,outputs){
  if(!inputs.extMatrix||!inputs.extBinary)throw Error('Upload external normalized expression and binary outcome TSVs.');
  if(!model.coefficients.length)throw Error('No locked classifier was fitted.');
  const matrix=readPlanExternalMatrix(await inputs.extMatrix.text(),model.coefficients.map(c=>c.gene));
  const labels=await planBinaryLabels(inputs.extBinary);
  const rows=matrix.samples.flatMap((id,i)=>{
    const score=model.intercept+lockedPlanScore(matrix,model.coefficients,i);
    return labels.has(id)&&Number.isFinite(score)?[[id,labels.get(id),1/(1+Math.exp(-score)),i]]:[];
  });
  if(new Set(rows.map(row=>row[1])).size!==2)throw Error('Both external groups require matched complete samples.');
  const stats=rocStats(rows.map(row=>row[2]),rows.map(row=>row[1]));
  const discovery=new Map(advancedGenes(r).map(row=>[row.gene,row.fc]));
  const direction=model.coefficients.map(({gene})=>{
    const values=matrix.rows.get(gene);
    const delta=avg(rows.filter(row=>row[1]===1).map(row=>values[row[3]]))-avg(rows.filter(row=>row[1]===0).map(row=>values[row[3]]));
    const fc=discovery.get(gene);
    return [gene,fc,delta,delta!==0&&Math.sign(delta)===Math.sign(fc)?'yes':'no'];
  });
  outputs.tsv('8A-external-probabilities',[['sample','label','probability'],...rows.map(row=>row.slice(0,3))]);
  outputs.tsv('8A-external-direction',[['gene','discovery_log2fc','external_mean_difference','direction_concordant'],...direction]);
  await outputs.figure(planChart('External ROC','No refit or cutoff selection',[{label:'AUC '+stats.values[0].toFixed(3),points:stats.points}],'False positive rate','True positive rate'),'8A-external-ROC','External ROC with discovery coefficients kept fixed.');
  outputs.notes.push({methods:`External expression (${inputs.extMatrix.name}) and outcomes (${inputs.extBinary.name}) were matched by sample identifier and scored with the fixed discovery scaling and logistic coefficients. Group mean expression differences used the same comparison orientation.`,results:`External AUC was ${stats.values[0].toFixed(3)} (n=${rows.length}). ${direction.filter(row=>row[3]==='yes').length} of ${direction.length} hub genes had concordant mean-expression directions.`});
  return {rows,matrix,labels};
}

async function planTests(rows,type,outputs,source){
  if(!rows.length)throw Error('No matched observations for '+type+'.');
  const {planAnnotationTests}=await analysisEngine();
  const result=cells(await planAnnotationTests(asTsv([['feature','group','value','family'],...rows])));
  outputs.tsv(type,result);
  const hits=result.slice(1).filter(row=>Number.isFinite(+row.at(-1))&&+row.at(-1)<.05);
  outputs.notes.push({methods:`${type} used ${source}. Binary response was compared by Fisher exact tests and continuous values by two-sided Wilcoxon rank-sum tests. P values were BH adjusted within this endpoint family.`,
    results:`${hits.length} of ${result.length-1} ${type} endpoints had adjusted P < 0.05. These comparisons were exploratory.`});
  return result;
}

async function planUploadEndpoints(file,groupMap,type,outputs){
  if(!file)throw Error('Upload the endpoint TSV for '+type+'.');
  const rows=cells(await file.text());
  if(rows.shift()?.map(v=>v.trim().toLowerCase()).join('\t')!=='sample\tfeature\tvalue')throw Error('Endpoint TSV must have sample, feature and value columns.');
  const seen=new Set(),matched=[];
  for(const [sample,feature,value] of rows){
    if(!groupMap.has(sample)||!feature?.trim()||!value?.trim()||!Number.isFinite(+value))continue;
    const key=sample+'\t'+feature;
    if(seen.has(key))throw Error('Duplicate endpoint for sample and feature: '+key);
    seen.add(key);
    if(type==='treatment-response'&&![0,1].includes(+value))throw Error('Treatment response must be coded as 0 or 1.');
    matched.push([feature,groupMap.get(sample),+value,type==='treatment-response'?'response':'continuous']);
  }
  return planTests(matched,type,outputs,'user-provided '+file.name+' with matching sample IDs');
}

function planReadPriorEvidence(text,columns){
  const rows=cells(text);
  const header=rows.shift().map(x=>x.toLowerCase().trim());
  const positions=columns.map(x=>header.indexOf(x));
  if(positions.includes(-1))throw Error('Expected evidence TSV columns: '+columns.join(', '));
  return rows.map(row=>positions.map(i=>row[i]));
}
async function planCmapEvidence(inputs,outputs){
  if(!inputs.cmap)throw Error('Upload an official CMap/L1000FWD result table for this signature.');
  const rows=planReadPriorEvidence(await inputs.cmap.text(),['drug','connectivity','p','cell_line']);
  const usable=rows.filter(([drug,s,p,cell])=>drug&&cell&&s?.trim()&&p?.trim()&&Number.isFinite(+s)&&+p>=0&&+p<=1);
  if(!usable.length)throw Error('No finite connectivity results with cell line and P value.');
  const top=usable.filter(row=>+row[1]<0&&+row[2]<.05);
  outputs.tsv('uploaded-CMap',[['drug','connectivity','p','cell_line'],...usable]);
  outputs.notes.push({methods:`CMap/L1000FWD connectivity estimates were supplied in ${inputs.cmap.name} and summarized as uploaded. Connectivity was screened at a negative score and nominal P < 0.05.`,results:`${top.length} of ${usable.length} uploaded connectivity records passed this screen.`});
}

async function planDockEvidence(inputs,outputs){
  if(!inputs.dock)throw Error('Upload external docking results for the nominated compounds and targets.');
  const hits=planReadPriorEvidence(await inputs.dock.text(),['drug','target','energy','method'])
    .filter(([drug,target,energy,method])=>drug&&target&&method&&energy?.trim()&&Number.isFinite(+energy));
  if(!hits.length)throw Error('No valid docking energies and method records.');
  outputs.tsv('uploaded-docking',[['drug','target','energy_kcal_mol','method'],...hits]);
  outputs.notes.push({methods:`Docking energies were imported from ${inputs.dock.name}; the external method was retained per record and −7 kcal/mol was a descriptive reference.`,results:`${hits.filter(row=>+row[2]<=-7).length} of ${hits.length} supplied docking records were at or below −7 kcal/mol.`});
}

async function planCheckpoints(r,groups,outputs){
  const genes=['PDCD1','CD274','CTLA4','LAG3','TIGIT','HAVCR2','PDCD1LG2','VSIR','IDO1','CD80','CD86'];
  const indices=state.samples.flatMap((s,i)=>groups.has(s.id)?[i]:[]);
  if(!indices.length)throw Error('No matching patients for checkpoint analysis.');
  const vals=planExpression(r,indices,genes);
  return planTests(vals.flatMap(g=>g.values.flatMap((v,i)=>Number.isFinite(v)?[[g.name,groups.get(state.samples[indices[i]].id),v,'continuous']]:[])),
    'checkpoint-expression',outputs,'a prespecified checkpoint panel in the internal holdout, grouped by the frozen risk threshold');
}

async function planImmuneAcrossCohorts(r,externalResult,externalFile,outputs){
  const [header,...body]=cells(await externalFile.text());
  const bySymbol=new Map(),duplicates=new Set();
  for(const [name,...values] of body){
    const symbol=name?.toUpperCase();
    if(bySymbol.has(symbol))duplicates.add(symbol);
    else if(values.length===header.length-1)bySymbol.set(symbol,values.map(v=>v.trim()?Number(v):NaN));
  }
  const ext=externalResult.rows;
  const eligible=planExpression(r,r.indices,advancedGenes(r).map(row=>row.gene)).filter(g=>
    !duplicates.has(g.name)&&g.values.every(Number.isFinite)&&ext.every(row=>Number.isFinite(bySymbol.get(g.name)?.[row[3]])));
  const symbols=new Set(eligible.map(row=>row.name)),sets=new Map();
  for(const [name,cell] of cells(await response('mcpcounter-markers.tsv').then(res=>res.text())).slice(1)){
    const gene=name.replaceAll('"',''),type=cell.replaceAll('"','');
    if(symbols.has(gene)){
      if(!sets.has(type))sets.set(type,new Set());
      sets.get(type).add(gene);
    }
  }
  const pathways=[...sets].flatMap(([type,genes])=>genes.size>=5?[...genes].map(gene=>[type,gene]):[]);
  if(!pathways.length)throw Error('No common covered immune signatures across the two cohorts.');
  const {compareScores}=await analysisEngine();
  async function fit(input,labels,which){
    const order=labels.map((_,i)=>i).sort((a,b)=>labels[a]-labels[b]);
    const sorted=labels.map(i=>i).sort((a,b)=>a-b);
    const scores=planSsGsea(input.map(([name,...values])=>[name,...order.map(i=>values[i])]),pathways);
    const rows=scores.slice(1);

    const nA=sorted.filter(x=>x===0).length;
    const p=await compareScores(rows.map(row=>row[1]),nA);
    outputs.tsv('8A-immune-ssGSEA-'+which,scores);
    return new Map(adjust(rows.map(([name,v],i)=>({name,p:p[i],delta:avg(v.slice(nA))-avg(v.slice(0,nA))})).filter(row=>Number.isFinite(row.p))).map(row=>[row.name,row]));
  }
  const train=await fit([['gene',...r.indices.map(i=>state.samples[i].id)],...eligible.map(row=>[row.name,...row.values])],r.indices.map((_,i)=>Number(i>=r.nA)),'discovery');
  const val=await fit([['gene',...ext.map(row=>row[0])],...eligible.map(row=>[row.name,...ext.map(e=>bySymbol.get(row.name)[e[3]])])],ext.map(row=>row[1]),'external');
  const rows=[...train].filter(([name])=>val.has(name)).map(([name,t])=>{
    const v=val.get(name);return [name,t.delta,t.q,v.delta,v.q,t.delta!==0&&Math.sign(t.delta)===Math.sign(v.delta)?'yes':'no'];
  });
  outputs.tsv('8A-immune-direction',[['signature','discovery_difference','discovery_padj','external_difference','external_padj','direction_concordant'],...rows]);
  outputs.notes.push({references:['immune','gsva'],methods:'Prespecified human MCP-counter marker sets were scored by ssGSEA in each cohort using the same intersected expressed-gene universe. Two-sided Wilcoxon comparisons of case and reference groups were BH-adjusted within cohort. Signed group mean differences were compared across cohorts.',
    results:`${rows.filter(row=>row[5]==='yes').length} of ${rows.length} shared immune or stromal signatures were directionally concordant, with ${rows.filter(row=>row[5]==='yes'&&row[2]<.05&&row[4]<.05).length} concordant signatures passing adjusted P < 0.05 in both cohorts.`});
}

async function planExternalImmuneCohort(inputs){
  const header=(await inputs.extMatrix.text()).split(/\r?\n/,1)[0].split('\t').slice(1);
  if(header.some(x=>!x)||new Set(header).size!==header.length)throw Error('External RNA sample IDs must be unique.');
  const labels=await planBinaryLabels(inputs.extBinary);
  const rows=header.flatMap((id,i)=>labels.has(id)?[[id,labels.get(id),null,i]]:[]);
  if([0,1].some(label=>rows.filter(row=>row[1]===label).length<3))throw Error('Each external outcome group needs at least three matched samples.');
  return {rows};
}
