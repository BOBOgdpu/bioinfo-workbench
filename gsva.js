'use strict';

// Dense GSVA with direct empirical CDFs, tau=1, maxDiff=TRUE, absRanking=FALSE.
function empiricalGsva(matrix, sets) {
  const count=matrix.length,samples=matrix[0].length;
  const cdf=matrix.map(values=>{
    const sorted=values.map((_,i)=>i).sort((a,b)=>values[a]-values[b]);
    const transformed=new Uint32Array(samples);
    for(let i=0;i<samples;){
      let end=i+1;
      while(end<samples&&values[sorted[end]]===values[sorted[i]])end++;
      for(;i<end;i++)transformed[sorted[i]]=end;
    }
    return transformed;
  });
  const result=sets.map(()=>[]);
  for(let sample=0;sample<samples;sample++){
    const order=Array.from({length:count},(_,i)=>i).sort((a,b)=>cdf[b][sample]-cdf[a][sample]||a-b);
    const ranks=new Int32Array(count);
    order.forEach((gene,i)=>{ranks[gene]=i;});
    for(const [index,set] of sets.entries()){
      const hits=set.map(gene=>ranks[gene]).sort((a,b)=>a-b);
      const weight=rank=>Math.abs(count/2-(count-rank));
      const total=hits.reduce((sum,rank)=>sum+weight(rank),0);
      if(!total||hits.length===count){result[index].push(NaN);continue;}
      let score=0,previous=-1,high=0,low=0;
      for(const rank of hits){
        score-=(rank-previous-1)/(count-hits.length);
        low=Math.min(low,score);
        score+=weight(rank)/total;
        high=Math.max(high,score);
        previous=rank;
      }
      result[index].push(high+low);
    }
  }
  return result;
}

async function runGsva(r,genes) {
  const library=$('gsvaLibrary').value;
  const sets=advancedGmt(await response(libraries[library][1]).then(res=>res.text()));
  const features=new Map(state.matrix.rows.map(row=>[row.id,row]));
  const totals=r.method==='limma'?null:sampleTotals(r.indices);
  const matrix=[],positions=new Map();
  for(const row of genes){
    const feature=features.get(row.id);
    if(!feature)continue;
    const values=normalizedValues(feature.values,r.indices,totals);
    if(!values.every(Number.isFinite)||values.every(value=>value===values[0]))continue;
    positions.set(row.gene,matrix.length);
    matrix.push(values);
  }
  const eligible=sets.map(([name,members])=>[name,[...members].filter(gene=>positions.has(gene)).map(gene=>positions.get(gene))])
    .filter(([,members])=>members.length>=10&&members.length<=500&&members.length<matrix.length);
  if(!eligible.length)throw Error(lng('没有通路满足 10–500 个可用基因的条件。','No pathways had 10–500 usable genes.'));
  await new Promise(resolve=>setTimeout(resolve,0));
  const scores=empiricalGsva(matrix,eligible.map(row=>row[1]));
  const mean=values=>values.reduce((sum,value)=>sum+value,0)/values.length;
  const ranked=eligible.map(([name,genes],i)=>{
    const values=scores[i];
    const reference=mean(values.slice(0,r.nA)),comparison=mean(values.slice(r.nA));
    return {name,count:genes.length,reference,comparison,delta:comparison-reference,values};
  }).filter(row=>Number.isFinite(row.delta)).sort((a,b)=>Math.abs(b.delta)-Math.abs(a.delta));
  if(!ranked.length)throw Error(lng('当前数据的通路得分无法估计。','Pathway scores could not be estimated for these inputs.'));
  const participantTest=await testParticipantScores(ranked,r,true);
  const top=ranked[0];
  const cutoff=$('gsvaQ').valueAsNumber;
  const passing=ranked.filter(row=>row.q<=cutoff).length;
  const figureData={library,cutoff,rows:ranked.slice(0,15),nA:r.nA,reference:r.ref,comparison:r.test};
  drawGsva(figureData);
  return {flow:matrix.length+' variable genes → '+ranked.length+' pathways',figureData,
    method:`Dense GSVA used the ${libraries[library][0]} library and empirical CDFs (kcdf = none, tau = 1, maxDiff = TRUE, absRanking = FALSE) across the ${r.indices.length} selected samples. Constant or incomplete genes were excluded and 10–500 mapped genes per set were required. Group scores were compared using ${participantTest.method} tests, with BH correction across eligible pathways. ${participantTest.detail}`,
    caption:'Mean GSVA score differences (comparison minus reference) for pathways with the largest absolute differences. Asterisks indicate BH-adjusted P ≤ '+cutoff+'.',
    rows:[['pathway','genes','mean_reference','mean_comparison','difference','P','BH_FDR',...participantTest.header],...ranked.map(o=>[o.name,o.count,o.reference,o.comparison,o.delta,o.p,o.q,...participantTest.fields(o)])],
    extra:[['pathway',...r.indices.map(i=>state.samples[i].id)],...ranked.map(row=>[row.name,...row.values])],
    summary:[
      passing+' 条通路达到 FDR ≤ '+cutoff+'。'+`从 ${matrix.length} 个可用基因计算出 ${ranked.length} 条通路的样本 GSVA 得分。差值最大的 ${top.name} 在 ${r.test} 中均值为 ${fmt(top.comparison)}，在 ${r.ref} 中为 ${fmt(top.reference)}（差值 ${fmt(top.delta)}）。图中标注${participantTest.method} P 值及 BH FDR。`,
      passing+' pathways met FDR ≤ '+cutoff+'. '+`GSVA produced scores for ${ranked.length} pathways from ${matrix.length} usable genes. ${top.name} had the largest absolute mean difference (${fmt(top.delta)}), with means of ${fmt(top.comparison)} in ${r.test} and ${fmt(top.reference)} in ${r.ref}. Plots annotate ${participantTest.method} P values and BH FDR.`
    ]
  };
}
function drawGsva({library,cutoff,rows,nA,reference,comparison}){
  const marked=rows.map(row=>({...row,name:(row.q<=cutoff?'* ':'')+row.name}));
  const rule='* BH FDR ≤ '+cutoff;
  advancedBars('gsvaAdvancedPlot','Gene set variation analysis',libraries[library][0]+' · comparison − reference · '+rule,
    marked.map(row=>[row.name,row.delta]),'Difference in mean GSVA score');
  drawScoreHeatmap('gsvaHeatmap','GSVA scores by sample','Top pathways by absolute mean difference · row Z-scores · '+rule,marked,nA,reference,comparison);
  drawScoreBoxplots('gsvaBoxplots','GSVA pathway distributions','Top pathways by absolute mean difference','GSVA score',rows.slice(0,3),nA,reference,comparison);
}

async function scoreGroupPValues(scores,nReference){
  const {compareScores}=await analysisEngine();
  return compareScores(scores,nReference);
}
async function testScoreGroups(rows,nReference){
  const tests=await scoreGroupPValues(rows.map(row=>row.values),nReference);
  rows.forEach((row,i)=>row.p=Number.isFinite(tests[i])?tests[i]:1);
  // Adjust the complete test family before choosing the display subset.
  adjust([...rows]);
}
const plotPValue=reportP;
const boxStarRule='BH-adjusted P     * < 0.05     ** < 0.01     *** < 0.001';
function boxStars(q){
  if(!Number.isFinite(q)||q<0)return '';
  return q<.001?'***':q<.01?'**':q<.05?'*':'';
}
function drawBoxComparison(ctx,center,halfWidth,height,q){
  const stars=boxStars(q);
  if(!stars)return;
  ctx.save();
  ctx.strokeStyle='#40566b';
  ctx.lineWidth=2.4;
  ctx.beginPath();
  ctx.moveTo(center-halfWidth,height+10);
  ctx.lineTo(center-halfWidth,height);
  ctx.lineTo(center+halfWidth,height);
  ctx.lineTo(center+halfWidth,height+10);
  ctx.stroke();
  ctx.fillStyle='#192e46';
  ctx.font='bold 34px Arial';
  ctx.textAlign='center';
  ctx.fillText(stars,center,height-3);
  ctx.restore();
}

const scoreReferenceColor='#276b9a',scoreComparisonColor='#c95743';
function drawScoreHeatmap(id,title,subtitle,rows,nA,reference,comparison){
  const ctx=frame(id,title,subtitle,Boolean(state.cleanFigures));
  const n=rows[0].values.length;
  const left=465,top=270,width=875;
  const dx=width/n,dy=Math.min(106,860/rows.length);
  const mean=values=>values.reduce((sum,value)=>sum+value,0)/values.length;
  const fill=z=>{
    const stop=z<0?[42,105,159]:[176,64,76];
    const weight=Math.min(1,Math.abs(z)/2);
    return 'rgb('+stop.map(value=>Math.round(247+(value-247)*weight)).join(',')+')';
  };
  ctx.font='25px Arial';
  rows.forEach(({name,values},i)=>{
    const observed=values.filter(Number.isFinite);
    const y=top+i*dy,avg=mean(observed),sd=Math.sqrt(mean(observed.map(v=>(v-avg)**2)));
    ctx.fillStyle='#192e46';ctx.textAlign='right';ctx.fillText(name,left-18,y+dy*.57,395);
    values.forEach((value,j)=>{
      ctx.fillStyle=Number.isFinite(value)?fill(sd?(value-avg)/sd:0):'#b6bcc5';
      ctx.fillRect(left+j*dx,y,dx+.5,dy+.5);
    });
  });
  const split=left+nA*dx;
  ctx.fillStyle=scoreReferenceColor;ctx.fillRect(left,top-28,nA*dx,17);
  ctx.fillStyle=scoreComparisonColor;ctx.fillRect(split,top-28,(n-nA)*dx,17);
  ctx.strokeStyle='#fff';ctx.lineWidth=3;ctx.beginPath();ctx.moveTo(split,top-28);ctx.lineTo(split,top+dy*rows.length);ctx.stroke();
  ctx.textAlign='left';ctx.fillStyle=scoreReferenceColor;ctx.fillText(reference+' (n='+nA+')',left,198,410);
  ctx.fillStyle=scoreComparisonColor;ctx.fillText(comparison+' (n='+(n-nA)+')',left+445,198,430);
  ctx.textAlign='center';
  for(let i=0;i<200;i++){
    ctx.fillStyle=fill(-2+4*i/199);ctx.fillRect(710+i*2,1210,2,24);
  }
  ctx.fillStyle='#192e46';ctx.fillText('−2',710,1275);ctx.fillText('0',910,1275);ctx.fillText('+2',1110,1275);
  ctx.fillText('Within-row Z-score',910,1320);ctx.textAlign='left';
  if(rows.some(row=>row.values.some(value=>!Number.isFinite(value)))){
    ctx.fillStyle='#b6bcc5';ctx.fillRect(475,1210,24,24);
    ctx.fillStyle='#192e46';ctx.fillText('Missing score',510,1230);
  }
}
// Score plots show every observation; the compact LM22 grid shows outliers only.
function drawDistributionBox(ctx,group,x,y,color,halfWidth,points='all') {
  const values=group.filter(Number.isFinite);
  if(!values.length)return;
  const [q1,median,q3]=scoreQuartiles(values);
  const spread=1.5*(q3-q1);
  const within=values.filter(v=>v>=q1-spread&&v<=q3+spread);
  const low=Math.min(...within),high=Math.max(...within);
  const top=y(q3),bottom=y(q1);
  const cap=halfWidth*.58;
  ctx.save();
  ctx.strokeStyle=color;
  ctx.lineWidth=halfWidth>20?3:2.4;
  ctx.beginPath();
  for(const [tip,base] of [[y(low),bottom],[y(high),top]]){
    ctx.moveTo(x,tip);ctx.lineTo(x,base);
    ctx.moveTo(x-cap,tip);ctx.lineTo(x+cap,tip);
  }
  ctx.stroke();
  ctx.fillStyle=color;
  ctx.globalAlpha=points==='all' ? .2 : .48;
  ctx.fillRect(x-halfWidth,top,2*halfWidth,Math.max(1,bottom-top));
  const opacity=values.length>150 ? .26 : .48;
  ctx.globalAlpha=points==='all' ? opacity : .62;
  const radius=Math.min(halfWidth*.19,values.length>150?3.7:5.2);
  values.forEach((value,i)=>{
    if(points==='outliers'&&value>=low&&value<=high)return;
    const jitter=(((i+1)*.61803398875)%1-.5)*halfWidth*1.52;
    ctx.beginPath();
    ctx.arc(x+jitter,y(value),radius,0,Math.PI*2);
    ctx.fill();
  });
  ctx.globalAlpha=1;
  if(bottom>top)ctx.strokeRect(x-halfWidth,top,2*halfWidth,bottom-top);
  ctx.strokeStyle='#1f3445';
  ctx.lineWidth=halfWidth>20?4:3;
  ctx.beginPath();ctx.moveTo(x-halfWidth,y(median));ctx.lineTo(x+halfWidth,y(median));ctx.stroke();
  ctx.restore();
}

function scoreLabel(ctx,name,center,baseline,width){
  const words=name.replaceAll('_',' ').trim().split(/\s+/);
  const lines=[''];
  for(const word of words){
    const i=lines.length-1,phrase=(lines[i]+' '+word).trim();
    if(lines[i]&&i<2&&ctx.measureText(phrase).width>width)lines.push(word);
    else lines[i]=phrase;
  }
  lines.forEach((line,i)=>ctx.fillText(line,center,baseline+32*i,width));
}

function drawScoreBoxplots(id,title,subtitle,axis,rows,nA,reference,comparison){
  const ctx=frame(id,title,subtitle,Boolean(state.cleanFigures));
  const data=rows.flatMap(row=>row.values.filter(Number.isFinite));
  if(!data.length)return;
  const min=Math.min(...data),max=Math.max(...data);
  const hasTests=rows.some(row=>row.p!==undefined);
  const top=hasTests?335:246,bottom=1190,left=188,right=1360;
  const pad=(max-min||1)*.065;
  const y=value=>bottom-(value-min+pad)/(max-min+2*pad)*(bottom-top-40);
  const width=(right-left)/rows.length;
  const colors=[scoreReferenceColor,scoreComparisonColor];
  const legend=[[reference,colors[0]],[comparison,colors[1]]];
  plotLegend(ctx,legend,193,80,1360,true);
  ctx.textAlign='right';ctx.font='26px Arial';
  if(hasTests){
    ctx.fillStyle='#f1f5f8';
    ctx.fillRect(left,230,right-left,90);
    ctx.fillStyle='#354e61';
    ctx.fillText('P',left-18,265);
    ctx.fillText('BH P',left-18,305);
  }
  for(const v of plotTicks(min,max)){
    ctx.fillStyle='#20384c';ctx.fillText(scatterTick(v,max-min),left-17,y(v)+9,100);
    ctx.strokeStyle='#e2e8ef';ctx.beginPath();ctx.moveTo(left,y(v));ctx.lineTo(right,y(v));ctx.stroke();
  }
  ctx.strokeStyle='#283e52';ctx.lineWidth=2.5;
  ctx.beginPath();ctx.moveTo(left,top);ctx.lineTo(left,bottom);ctx.lineTo(right,bottom);ctx.stroke();
  const offset=Math.min(width*.185,144);
  const halfWidth=Math.min(64,offset*.66);
  for(const [i,row] of rows.entries()){
    const center=left+(i+.5)*width;
    ctx.textAlign='center';ctx.fillStyle='#192e46';ctx.font='bold 27px Arial';
    scoreLabel(ctx,row.name,center,1236,width-16);
    if(hasTests){
      ctx.font='25px Arial';ctx.fillStyle='#4b6276';
      ctx.fillText(plotPValue(row.p),center,265,width-16);
      ctx.font='bold 25px Arial';ctx.fillStyle='#21384c';
      ctx.fillText(plotPValue(row.q),center,305,width-16);
      const measured=row.values.filter(Number.isFinite);
      if(measured.length)drawBoxComparison(ctx,center,offset,y(Math.max(...measured))-35,row.q);
    }
    drawDistributionBox(ctx,row.values.slice(0,nA),center-offset,y,colors[0],halfWidth);
    drawDistributionBox(ctx,row.values.slice(nA),center+offset,y,colors[1],halfWidth);
  }
  if(hasTests){
    ctx.textAlign='center';
    ctx.fillStyle='#41586e';
    ctx.font='26px Arial';
    ctx.fillText(boxStarRule,720,1370);
  }
  ctx.save();ctx.translate(51,(top+bottom)/2);ctx.rotate(-Math.PI/2);
  ctx.textAlign='center';ctx.font='30px Arial';ctx.fillStyle='#1b3043';
  ctx.fillText(axis,0,0,bottom-top);ctx.restore();
}
if(typeof module!=='undefined')module.exports={empiricalGsva};
