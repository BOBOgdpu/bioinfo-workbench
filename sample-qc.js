'use strict';

const qcPanel=document.createElement('section');
qcPanel.id='sampleQC';qcPanel.hidden=true;
qcPanel.innerHTML=`
<h2 id="qcTitle"></h2><p id="qcIntro"></p>
<label><span id="qcMethodTitle"></span><select id="qcMetric"><option>Spearman</option><option>Pearson</option></select></label>
<button type="button" id="qcRun"></button><p id="qcStatus" role="status"></p>
<div id="qcResult" hidden>
  <div class="plot"><canvas id="sampleQCPlot" width="1440" height="1440" aria-label="Sample correlation heatmap"></canvas></div>
  <div class="actions" data-plot="sampleQCPlot"></div>
  <div class="table" id="qcTable"></div>
  <div class="actions"><button type="button" class="secondary" id="qcDownload"></button></div>
  <section class="result-guidance"><h3 id="qcInterpretation"></h3><p id="qcSummary"></p><h4 id="qcNextTitle"></h4><ul id="qcNext" class="next-analysis-list"></ul></section>
</div>`;
$('results').after(qcPanel);
const qcTab=document.createElement('button');
qcTab.type='button';qcTab.dataset.view='qc';
$('outputNav').querySelector('[data-view=charts]').after(qcTab);
bindFigureDownloads(qcPanel.querySelector('[data-plot]'));
let qcReport=null;
function hasSampleQC(){return Boolean(qcReport);}
function resetSampleQC(){
  qcReport=null;
  $('qcResult').hidden=true;
  message('qcStatus','');
}
function sampleRankVector(values,metric){
  if(metric==='Pearson'){
    const mean=avg(values);
    const centered=values.map(x=>x-mean);
    const norm=Math.hypot(...centered);
    return norm?centered.map(x=>x/norm):null;
  }
  const indices=values.map((_,i)=>i).sort((a,b)=>values[a]-values[b]);
  const ranks=new Float64Array(values.length),center=(values.length-1)/2;
  for(let i=0;i<indices.length;){
    let j=i+1;
    while(j<indices.length&&values[indices[j]]===values[indices[i]])j++;
    for(let k=i;k<j;k++)ranks[indices[k]]=(i+j-1)/2-center;
    i=j;
  }
  const norm=Math.sqrt(ranks.reduce((sum,value)=>sum+value*value,0));
  return norm?ranks.map(value=>value/norm):null;
}
function medianFinite(values){
  const sorted=values.filter(Number.isFinite).sort((a,b)=>a-b),mid=sorted.length>>1;
  return !sorted.length?NaN:sorted.length%2?sorted[mid]:(sorted[mid-1]+sorted[mid])/2;
}
function sampleQCStats(matrix,samples,indices,counts,metric='Spearman'){
  const totals=counts?sampleTotals(indices):null;
  const genes=[];
  for(const row of matrix.rows){
    const values=normalizedValues(row.values,indices,totals);
    if(!values.every(Number.isFinite))continue;
    const mean=values.reduce((sum,x)=>sum+x,0)/values.length;
    const variance=values.reduce((sum,x)=>sum+(x-mean)**2,0);
    if(variance>0)genes.push({values,variance});
  }
  genes.sort((a,b)=>b.variance-a.variance);
  const chosen=genes.slice(0,500);
  if(chosen.length<10)throw Error(lng('至少需要 10 个无缺失、有变异的表达特征。','At least 10 complete, variable expression features are required.'));
  const ranks=indices.map((_,i)=>sampleRankVector(chosen.map(gene=>gene.values[i]),metric));
  const pair=ranks.map((a,i)=>Float64Array.from(ranks,(_,j)=>j>i?NaN:ranks[j]&&a?Math.min(1,Math.max(-1,a.reduce((sum,x,k)=>sum+x*ranks[j][k],0))):NaN));
  for(let i=0;i<pair.length;i++)for(let j=i+1;j<pair.length;j++)pair[i][j]=pair[j][i];
  const rows=indices.map((index,i)=>{
    const sample=samples[index],within=medianFinite(indices.map((other,j)=>i!==j&&samples[other].group===sample.group?pair[i][j]:NaN));
    const between=medianFinite(indices.map((other,j)=>samples[other].group!==sample.group?pair[i][j]:NaN));
    return {id:sample.id,group:sample.group,within,between};
  });
  return {metric,rows,pair,features:chosen.length,counts};
}
function drawSampleQC(report){
  const ctx=frame('sampleQCPlot','Sample correlation QC',`${report.metric} · ${report.features} variable features · ${report.rows.length} samples`);
  const n=report.rows.length,start=158,span=1130,step=span/n,groups=[...new Set(report.rows.map(s=>s.group))];
  const palette=['#24788c','#a54866'];
  const style=plotOptions('sampleQCPlot');
  for(const [i,row] of report.pair.entries()){
    ctx.fillStyle=palette[groups.indexOf(report.rows[i].group)%palette.length];
    ctx.fillRect(start+i*step,start-12,step+.35,8);
    ctx.fillRect(start-12,start+i*step,8,step+.35);
    row.forEach((value,j)=>{
      const strength=Number.isFinite(value)?Math.min(1,Math.max(0,(Math.abs(value)-style.floor)/(1-style.floor))):0;
      const endpoint=(value<0?style.down:style.up).slice(1).match(/../g).map(v=>parseInt(v,16));
      ctx.fillStyle=Number.isFinite(value)?'rgb('+endpoint.map(c=>Math.round(250+(c-250)*strength)).join(',')+')':'#d8dee8';
      ctx.fillRect(start+j*step,start+i*step,step+.35,step+.35);
    });
  }
  ctx.fillStyle='#182a47';ctx.textAlign='center';ctx.font='25px Arial';
  const stops=[[style.down,'−1'],['#fafafa',(report.metric==='Pearson'?'|r| ≤ ':'|ρ| ≤ ')+style.floor],[style.up,'+1'],['#d8dee8','NA']];
  stops.forEach(([color,text],i)=>{
    ctx.fillStyle=color;
    ctx.fillRect(270+i*240,1327,30,27);
    ctx.strokeStyle='#c8d1df';
    ctx.strokeRect(270+i*240,1327,30,27);
    ctx.fillStyle='#182a47';
    ctx.fillText(text,380+i*240,1350);
  });
  ctx.textAlign='left';
}
function renderSampleQC(){
  $('qcTitle').textContent=qcTab.textContent=lng('样本相关性质控','Sample correlation QC');
  $('qcMethodTitle').textContent=lng('相关性方法','Correlation');
  $('qcIntro').textContent=lng('使用当前比较中的样本及最多 500 个高变异特征，计算样本之间的相关性。','Compute pairwise correlations on up to 500 variable features in the current contrast.');
  $('qcRun').textContent=lng('计算样本相关性','Compute sample correlations');
  $('qcDownload').textContent=lng('下载样本质控表','Download sample QC table');
  $('qcInterpretation').textContent=lng('结果解读','Interpretation');
  $('qcNextTitle').textContent=lng('推荐下一步','Suggested next steps');
  if(!qcReport)return;
  const symbol=qcReport.metric==='Pearson'?'r':'ρ';
  const rows=[...qcReport.rows].sort((a,b)=>(Number.isFinite(a.within)?a.within:Infinity)-(Number.isFinite(b.within)?b.within:Infinity));
  table('qcTable',[lng('样本','Sample'),lng('组别','Group'),lng('组内中位相关','Median within-group correlation'),lng('组间中位相关','Median between-group correlation')],
    rows.map(row=>[row.id,row.group,Number.isFinite(row.within)?fmt(row.within):'NA',Number.isFinite(row.between)?fmt(row.between):'NA']));
  const lowest=rows.find(row=>Number.isFinite(row.within));
  message('qcSummary',lowest?lng(
    `使用 ${qcReport.features} 个特征。与同组样本的相关性中位数最低的是 ${lowest.id}（${symbol} = ${fmt(lowest.within)}）。这是复核信号，可以结合 PCA 和批次信息判断。`,
    `Used ${qcReport.features} features. ${lowest.id} has the lowest median within-group correlation (${symbol} = ${fmt(lowest.within)}). Review it alongside PCA and batch metadata.`):
    lng('组内相关性无法估计，请检查样本数量和表达变化。','Within-group correlations are unavailable. Review sample counts and expression variation.'));
  renderNextAnalyses($('qcNext'),'qc');
  $('qcResult').hidden=false;
}
$('qcRun').onclick=()=>{
  try{runSampleQC();}catch(error){message('qcStatus',error.message,true);}
};
function runSampleQC(){
    resetSampleQC();
    const r=state.result;
    if(!r)throw Error(lng('请先运行差异分析以确定比较样本。','Run differential expression first to establish the comparison samples.'));
    if(r.indices.length>500)throw Error(lng('样本相关性图最多支持 500 个比较样本。','Sample correlation QC supports up to 500 contrast samples.'));
    qcReport=sampleQCStats(state.matrix,state.samples,r.indices,r.method!=='limma',$('qcMetric').value);
    addFlow(['样本质控','Sample QC'],qcReport.features+' features → '+r.indices.length+' samples');
    drawSampleQC(qcReport);renderSampleQC();refreshResultGuides();renderWordChoices();invalidateWord();
    return qcReport;
}
$('qcDownload').onclick=()=>saveTsv('qcDownload',[
  ['sample','group','median_within_'+qcReport.metric,'median_between_'+qcReport.metric],
  ...qcReport.rows.map(({id,group,within,between})=>[id,group,within,between])
],'sample-correlation-qc.tsv');
$('language').addEventListener('click',renderSampleQC);
renderSampleQC();
