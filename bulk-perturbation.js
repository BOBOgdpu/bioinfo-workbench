'use strict';

function prepareBulkPredictor(values, nReference) {
  const groups=[values.slice(0,nReference),values.slice(nReference)];
  const mean=v=>v.reduce((sum,value)=>sum+value,0)/v.length;
  const centered=groups.flatMap(group=>{
    const average=mean(group);
    return group.map(value=>value-average);
  });
  const sumSquares=centered.reduce((sum,value)=>sum+value*value,0);
  if(sumSquares<=1e-12)return null;
  const baseLeverage=values.map((_,i)=>1/groups[i<nReference?0:1].length);
  const looScale=centered.map((value,i)=>1-baseLeverage[i]-value*value/sumSquares);
  if(looScale.some(value=>value<1e-8))return null;
  return {groups,centered,sumSquares,baseLeverage,looScale};
}

function fitBulkResponse(predictor, values, nReference, shift) {
  const {centered,sumSquares,baseLeverage,looScale}=predictor;
  const groups=[values.slice(0,nReference),values.slice(nReference)];
  const response=groups.flatMap(group=>{
    const mean=group.reduce((sum,value)=>sum+value,0)/group.length;
    return group.map(value=>value-mean);
  });
  const slope=response.reduce((sum,value,i)=>sum+value*centered[i],0)/sumSquares;
  let baselineError=0,modelError=0;
  for(const [i,value] of response.entries()){
    baselineError+=(value/(1-baseLeverage[i]))**2;
    modelError+=((value-slope*centered[i])/looScale[i])**2;
  }
  if(baselineError<=1e-12)return null;
  return {slope,delta:-shift*slope,cvGain:1-modelError/baselineError,response};
}

async function runBulkPerturbation(r){
  const entered=$('bulkTarget').value.trim().toUpperCase();
  const matches=r.rows.filter(row=>row.gene?.toUpperCase()===entered||
    row.symbols?.some(symbol=>symbol.toUpperCase()===entered));
  const exact=r.rows.find(row=>row.id.toUpperCase()===entered);
  const target=exact||matches[0];
  if(!target)throw Error(lng('当前差异分析结果中没有这个目标。请核对人类基因符号或特征 ID。','Target not found in the current contrast. Check the human gene symbol or feature ID.'));
  if(r.nA<3||r.nB<3)throw Error(lng('留一验证需要两组各至少 3 个样本。','Leave-one-out validation requires at least three samples per group.'));
  const sourceRows=state.matrix.rows;
  const totals=r.method==='limma'?null:sampleTotals(r.indices);
  const getValues=row=>normalizedValues(row.values,r.indices,totals);
  const targetValues=modelInputs(r,entered)[0].values;
  const predictor=prepareBulkPredictor(targetValues,r.nA);
  if(!predictor)throw Error(lng('目标缺少可用于留一验证的组内变化。可换一个目标基因。','The target lacks enough within-group variation for leave-one-out validation.'));
  const spans=predictor.groups.map(values=>{
    const sorted=[...values].sort((a,b)=>a-b);
    const median=(sorted[Math.floor((sorted.length-1)/2)]+sorted[Math.floor(sorted.length/2)])/2;
    const percentile=(sorted.length-1)*.1,lower=Math.floor(percentile);
    const tenth=sorted[lower]+(sorted[Math.ceil(percentile)]-sorted[lower])*(percentile-lower);
    return [median,tenth];
  });
  const requested=$('bulkShift').valueAsNumber;
  const shift=Math.min(requested,...spans.map(([median,tenth])=>median-tenth));
  if(!Number.isFinite(shift)||shift<.0001)
    throw Error(lng('至少一组的目标表达中位数接近第 10 百分位，目前无法在两组观察范围内模拟下调。','The target median is too close to the 10th percentile in at least one group to model a decrease within both observed ranges.'));
  const annotations=new Map(r.rows.map(row=>[row.id,row.gene]));
  const aliases=new Set([target.gene,...(target.symbols||[])].filter(Boolean).map(s=>s.toUpperCase()));
  const exclude=new Set(r.rows.filter(row=>[row.gene,...(row.symbols||[])].some(symbol=>symbol&&aliases.has(symbol.toUpperCase()))).map(row=>row.id));
  if(!exact)matches.forEach(row=>exclude.add(row.id));
  exclude.add(target.id);
  const rankings=[];
  await new Promise(resolve=>setTimeout(resolve,0));
  for(const row of sourceRows){
    if(exclude.has(row.id))continue;
    const values=getValues(row);
    if(!values.every(Number.isFinite))continue;
    const fit=fitBulkResponse(predictor,values,r.nA,shift);
    if(fit)rankings.push({id:row.id,gene:annotations.get(row.id)||'',slope:fit.slope,delta:fit.delta,cvGain:fit.cvGain});
  }
  if(!rankings.length)throw Error(lng('没有可用于拟合的响应特征。','No response features could be fitted.'));
  rankings.sort((a,b)=>Number(b.cvGain>0)-Number(a.cvGain>0)||Math.abs(b.delta)-Math.abs(a.delta)||a.id.localeCompare(b.id));
  const supported=rankings.filter(row=>row.cvGain>0),top=rankings[0],name=target.gene||target.id;
  const displayName=row=>row.gene||row.id;
  const selected=(supported.length?supported:rankings).slice(0,14);
  advancedBars('bulkPerturbationAdvancedPlot','Bulk virtual downshift',
    `${name} · modeled decrease ${fmt(shift)} · ${supported.length?'positive held-out gain':'exploratory, no positive held-out gain'}`,
    selected.map(row=>[displayName(row),row.delta]),'Modeled change in expression');
  const topFeature=sourceRows.find(row=>row.id===top.id);
  const {response}=fitBulkResponse(predictor,getValues(topFeature),r.nA,shift);
  const points=response.map((value,i)=>({x:predictor.centered[i],y:value,r:8,color:i<r.nA?'#267c94':'#b45c45'}));
  const xMin=Math.min(...predictor.centered),xMax=Math.max(...predictor.centered);
  scatter('bulkPerturbationFit','Observed within-group expression',`${displayName(top)} · leave-one-out error reduction ${(100*top.cvGain).toFixed(1)}%`,
    points,name+' · group-centered',displayName(top)+' · group-centered',[[r.ref,'#267c94'],[r.test,'#b45c45']],[],
    [{color:'#28384e',line:true,points:[{x:xMin,y:top.slope*xMin},{x:xMax,y:top.slope*xMax}]}]);
  return {
    method:`An exploratory virtual downshift of ${name} (${exact?target.id:matches.length+" matched features, complete probes averaged"}) was modeled across ${r.indices.length} bulk samples. Complete, nonconstant response features from the imported matrix were fitted by ordinary least squares, with group-specific intercepts and a common target-expression slope. Already normalized input values were used directly; count inputs were evaluated on the log2 CPM scale with a pseudocount. A requested ${requested}-unit shift was capped at the smaller of the two group-specific median-to-10th-percentile distances, yielding ${fmt(shift)} units. Changes were computed as minus the fitted slope times this shift. Leave-one-out squared prediction errors were compared with a group-only model.`,
    caption:'Modeled changes for up to 14 response features. Features with positive leave-one-out prediction gain were prioritized.',
    rows:[['feature','gene','modeled_change','adjusted_slope','LOOCV_error_reduction'],...rankings.map(row=>[row.id,row.gene,row.delta,row.slope,row.cvGain])],
    extra:[['sample','group','target_expression','centered_target_expression'],...r.indices.map((id,i)=>[state.samples[id].id,i<r.nA?r.ref:r.test,targetValues[i],predictor.centered[i]])],
    summary:[
      `对 ${name} 模拟下调 ${fmt(shift)} 个 log₂ 表达单位（设定 ${requested}，以两组观察范围为限）。评估了 ${size(rankings.length)} 个表达特征，其中 ${size(supported.length)} 个比仅用组别的模型拥有更低的留一预测误差。首位为 ${displayName(top)}，模型变化 ${fmt(top.delta)}，误差降低 ${(100*top.cvGain).toFixed(1)}%。排序用于筛选待验证候选，结果反映组内表达关联。`,
      `A ${fmt(shift)}-unit downshift of ${name} was modeled (requested: ${requested}, capped by observed expression). Of ${size(rankings.length)} features evaluated, ${size(supported.length)} had lower leave-one-out error than the group-only model. The first-ranked feature was ${displayName(top)} (modeled change ${fmt(top.delta)}, relative reduction in error ${(100*top.cvGain).toFixed(1)}%). This association-based ranking is exploratory.`
    ]
  };
}

if(typeof module!=='undefined')module.exports={prepareBulkPredictor,fitBulkResponse};
