'use strict';

const moduleMarkup=`
<details id="expressionPanel"><summary data-zh="基因表达与相关性" data-en="Gene expression and correlation"></summary>
<form id="expressionForm" class="settings">
<label><span data-zh="基因符号或特征 ID" data-en="Gene symbol or feature ID"></span><input id="expressionGene" required></label>
<label><span data-zh="第二个基因（可选）" data-en="Second gene (optional)"></span><input id="expressionSecond"></label>
<label><span data-zh="相关性方法" data-en="Correlation"></span><select id="expressionMetric"><option>Pearson</option><option>Spearman</option></select></label>
<button data-zh="查看表达" data-en="Inspect expression"></button>
</form>
<div id="expressionFigure" hidden><div class="plot"><canvas id="expressionCorrelation" width="1440" height="1440" aria-label="Gene expression correlation scatter plot"></canvas></div><div class="actions" data-plot="expressionCorrelation"></div></div><div id="expressionOutput" aria-live="polite"></div></details>
<details id="networkPanel"><summary data-zh="WGCNA · 在线共表达分析" data-en="WGCNA · Online co-expression analysis"></summary>
<p data-zh="直接使用当前表达矩阵，至少需 15 个样本。使用有符号网络、TOM 和动态剪枝识别模块。不同批次或细胞类型混合时，请先确认样本可比性。" data-en="Use the current expression matrix with at least 15 samples. This workflow uses a signed network, TOM and dynamic tree cutting. Review comparability across batches and cell types."></p>
<form id="networkForm" class="settings">
<label><span data-zh="样本范围" data-en="Sample scope"></span><select id="networkScope"><option value="all" data-zh="全部导入样本" data-en="All imported samples"></option><option value="contrast" selected data-zh="仅本次比较的样本" data-en="Contrast samples only"></option></select></label>
<label><span data-zh="高变异特征数" data-en="Most variable features"></span><input id="networkGenes" type="number" min="100" max="2000" value="800" required></label>
<label><span data-zh="软阈值 β" data-en="Soft power β"></span><input id="networkPower" type="number" min="1" max="30" value="6" required></label>
<label><span data-zh="最小模块大小" data-en="Minimum module size"></span><input id="networkMinSize" type="number" min="5" max="100" value="30" required></label>
<button data-zh="运行在线 WGCNA" data-en="Run WGCNA online"></button>
</form>
<p id="networkResults" role="status"></p><div id="networkTable" class="table"></div>
<div id="networkFigures" hidden>
<div class="figure-grid">
<div><div class="plot"><canvas id="networkPowerPlot" width="1440" height="1440" aria-label="Soft threshold diagnostics"></canvas></div><div class="actions" data-plot="networkPowerPlot"></div></div>
<div><div class="plot"><canvas id="networkTree" width="1440" height="1440" aria-label="Gene dendrogram and module colors"></canvas></div><div class="actions" data-plot="networkTree"></div></div>
<div id="networkTraitPanel"><div class="plot"><canvas id="networkTrait" width="1440" height="1440" aria-label="Module and group correlation heatmap"></canvas></div><div class="actions" data-plot="networkTrait"></div></div>
<div id="networkHeatPanel"><div class="plot"><canvas id="networkHeat" width="1440" height="1440" aria-label="Module eigengene heatmap"></canvas></div><div class="actions" data-plot="networkHeat"></div></div>
</div>
<p data-zh="modules.tsv 可查询每个基因或探针所属模块。eigengenes.tsv 提供每个样本的模块代表值，可用于后续关联临床或实验指标。" data-en="Use modules.tsv to find the module for each gene or probe. Use eigengenes.tsv to relate sample-level module scores to clinical or experimental traits."></p></div>
<div class="actions" id="networkDownloads" hidden><button type="button" class="secondary" id="networkModuleFile">modules.tsv</button><button type="button" class="secondary" id="networkEigengeneFile">eigengenes.tsv</button><button type="button" class="secondary" id="networkPowerFile">soft-threshold.tsv</button><button type="button" class="secondary" id="networkTraitsFile">module-traits.tsv</button></div>
<div id="networkOutput" class="file-ready" aria-live="polite"></div></details>`;
$('analysisModules').innerHTML=moduleMarkup;
bindFigureDownloads($('expressionFigure').querySelector('[data-plot]'));
for(const actions of $('networkFigures').querySelectorAll('[data-plot]'))bindFigureDownloads(actions);
function translateModules(){
  for(const node of $('analysisModules').querySelectorAll('[data-zh]'))node.textContent=lng(node.dataset.zh,node.dataset.en);
}
translateModules();
$('language').addEventListener('click',translateModules);

function expressionFeature(name){
  const key=name.trim().toUpperCase();
  const match=state.result?.rows.find(row=>row.id.toUpperCase()===key)||
    state.result?.rows.find(row=>row.gene?.toUpperCase()===key);
  return match&&{...match,values:state.matrix.rows.find(row=>row.id===match.id)?.values};
}
function sampleTotals(indices){
  return indices.map(i=>state.matrix.rows.reduce((sum,row)=>sum+(Number.isFinite(row.values[i])?row.values[i]:0),0));
}
function normalizedValues(values,indices,totals){
  return indices.map((i,j)=>{
    const x=values[i];
    return totals?Math.log2((x+.5)/(totals[j]+1)*1e6):x;
  });
}
function pearson(a,b){
  const n=a.length;
  if(n<3)return NaN;
  const ma=a.reduce((s,x)=>s+x,0)/n,mb=b.reduce((s,x)=>s+x,0)/n;
  let xy=0,xx=0,yy=0;
  a.forEach((v,i)=>{const x=v-ma,y=b[i]-mb;xy+=x*y;xx+=x*x;yy+=y*y;});
  return xx&&yy?xy/Math.sqrt(xx*yy):NaN;
}
$('expressionForm').onsubmit=event=>{
  event.preventDefault();
  const output=$('expressionOutput');
  output.replaceChildren();
  $('expressionFigure').hidden=true;
  clearDownload($('expressionFigure').querySelector('.file-ready'));
  state.expressionResult=null;
  invalidateWord();renderWordChoices();
  const first=$('expressionGene').value.trim(),second=$('expressionSecond').value.trim();
  const a=expressionFeature(first),b=second?expressionFeature(second):null;
  if(!a?.values||(second&&!b?.values)){output.textContent=lng('本次结果中找不到该基因或特征。','This gene or feature is absent from the current results.');return;}
  const r=state.result,indices=r.indices,totals=r.method==='limma'?null:sampleTotals(indices);
  const x=normalizedValues(a.values,indices,totals),y=b?normalizedValues(b.values,indices,totals):null;
  const rows=indices.map((i,j)=>[state.samples[i].id,state.samples[i].group,fmt(x[j]),...(y?[fmt(y[j])]:[])]);
  const summary=document.createElement('p');
  const scale=totals?'log₂ CPM':'log₂';
  const display=f=>f.gene&&f.gene!==f.id?`${f.gene} (${f.id})`:f.id;
  const pairs=y?indices.map((i,j)=>({x:x[j],y:y[j],group:state.samples[i].group})).filter(p=>Number.isFinite(p.x)&&Number.isFinite(p.y)):[];
  const metric=$('expressionMetric').value;
  const metricLabel=metric==='Spearman'?'Spearman ρ':'Pearson r';
  function coefficient(points){
    if(points.length<3)return NaN;
    const axis=k=>points.map(p=>p[k]);
    const transform=metric==='Spearman'?cohortRanks:values=>values;
    return pearson(transform(axis('x')),transform(axis('y')));
  }
  const corr=coefficient(pairs);
  const within=b?[r.ref,r.test].map(group=>{
    const subset=pairs.filter(p=>p.group===group);
    const value=coefficient(subset);
    return group+' (n='+subset.length+'): '+(Number.isFinite(value)?value.toFixed(3):'NA');
  }).join(', '):'';
  let fit=false,redraw=null;
  if(pairs.length){
    const xs=pairs.map(p=>p.x),ys=pairs.map(p=>p.y);
    const mean=values=>values.reduce((sum,value)=>sum+value,0)/values.length;
    const mx=mean(xs),my=mean(ys);
    const variance=xs.reduce((sum,value)=>sum+(value-mx)**2,0);
    const slope=variance?xs.reduce((sum,value,i)=>sum+(value-mx)*(ys[i]-my),0)/variance:NaN;
    const fitted=metric==="Pearson"&&Number.isFinite(slope)&&pairs.length>=3?[{color:'#202e42',line:true,points:[Math.min(...xs),Math.max(...xs)].map(x=>({x,y:my+slope*(x-mx)}))}]:[];
    fit=fitted.length>0;
    const title=f=>f.gene||f.id;
    redraw=()=>{
      const style=plotOptions('expressionCorrelation');
      const colors=[[r.ref,style.down],[r.test,style.up]];
      const byGroup=new Map(colors);
      if(fit)fitted[0].color=style.fit;
      scatter('expressionCorrelation',title(a)+' vs '+title(b),
        (Number.isFinite(corr)?`Pooled ${metricLabel} = ${corr.toFixed(3)} · `:'')+`n = ${pairs.length}`+(fitted.length?' · Pooled linear fit':''),
        pairs.map(p=>({...p,r:style.radius,color:byGroup.get(p.group)||'#8793a1'})),
        title(a)+' ('+scale+')',title(b)+' ('+scale+')',colors,[],fitted);
    };
    redraw();
    $('expressionFigure').hidden=false;
  }
  const groupMeans=(feature,values)=>{
    const mean=arr=>arr.reduce((sum,value)=>sum+value,0)/arr.length;
    return `${display(feature)} · ${r.ref}: ${fmt(mean(values.slice(0,r.nA)))} · ${r.test}: ${fmt(mean(values.slice(r.nA)))}`;
  };
  summary.textContent=lng('各组均值','Group means')+' ('+scale+') — '+groupMeans(a,x)+
    (b?' | '+groupMeans(b,y)+(Number.isFinite(corr)?` | ${metricLabel} = ${corr.toFixed(3)} (n = ${pairs.length})`:lng(' | 无法估计 相关',' | Correlation unavailable')):'');
  addFlow(['基因表达与相关性','Gene expression'],[a,b].filter(Boolean).map(display).join(' · ')+' → '+indices.length+' samples');
  if(b)summary.textContent+=' · '+lng('组内 ','Within groups ')+metricLabel+' '+within;
  state.expressionResult={metric,scale,redraw,plot:pairs.length>0,fit,summary:groupMeans(a,x)+(b?'; '+groupMeans(b,y)+(Number.isFinite(corr)?`; ${metricLabel} = ${corr.toFixed(3)} across ${pairs.length} samples. Within-group estimates were ${within}`:''):'')+'.'};
  invalidateWord();renderWordChoices();
  const wrapper=document.createElement('div');wrapper.className='table';wrapper.id='expressionTable';
  output.append(summary,wrapper);
  table('expressionTable',[lng('样本','Sample'),lng('组别','Group'),display(a),...(b?[display(b)]:[])],rows);
};
$('networkForm').onsubmit=event=>{
  event.preventDefault();
  if($('demo').disabled)return;
  const output=$('networkOutput'),form=$('networkForm');
  action('networkForm','networkResults',async()=>{
    const r=state.result;
    if(!r)throw Error(lng('请先完成差异分析。','Complete differential analysis first.'));
    state.networkResult=null;
    for(const option of $('direction').querySelectorAll('[value^="module:"]'))option.remove();
    clearDownload(output);
    $('networkDownloads').hidden=true;
    $('networkFigures').hidden=true;
    $('networkTable').replaceChildren();
    invalidateWord();renderWordChoices();
    const scope=$('networkScope').value;
    const indices=scope==='contrast'?r.indices:state.samples.map((_,i)=>i);
    if(indices.length<15)throw Error(lng(`所选范围只有 ${indices.length} 个样本。在线 WGCNA 需要至少 15 个样本。`,`Only ${indices.length} samples selected. Online WGCNA requires at least 15.`));
    const total=r.method==='limma'?null:sampleTotals(indices);
    const top=Number($('networkGenes').value),power=Number($('networkPower').value);
    const minSize=Number($('networkMinSize').value);
    if(total?.some(value=>!Number.isFinite(value)||value<=0))throw Error(lng('存在文库大小为零的样本。','One or more samples have zero library size.'));
    const controls=[...form.elements];
    controls.forEach(control=>control.disabled=true);
    message('networkResults',lng('正在筛选表达特征、构建网络并识别模块…','Selecting features, building the network, and detecting modules…'));
    try{
      const keep=[];
      for(const row of state.matrix.rows){
        const values=normalizedValues(row.values,indices,total);
        if(!values.every(Number.isFinite))continue;
        const mean=values.reduce((sum,value)=>sum+value,0)/values.length;
        const variation=values.reduce((sum,value)=>sum+(value-mean)**2,0);
        if(variation>0)keep.push({row,variation});
      }
      keep.sort((a,b)=>b.variation-a.variation);
      const features=keep.slice(0,top);
      if(features.length<100)throw Error(lng('至少需要 100 个完整且有变异的表达特征。','At least 100 complete and variable features are required.'));
      const rows=[['feature',...indices.map(i=>state.samples[i].id)],...features.map(({row})=>
        [row.id,...normalizedValues(row.values,indices,total).map(value=>Number(value.toPrecision(10)))])];
      const {runNetwork}=await analysisEngine();
      const files=await runNetwork(asTsv(rows),power,minSize);
      const assignments=cells(files.modules).slice(1);
      const symbols=new Map(r.rows.map(row=>[row.id,row.gene]));
      const sizes=new Map();
      for(const [,name] of assignments)sizes.set(name,(sizes.get(name)||0)+1);
      const unassigned=sizes.get('grey')||0;
      const modules=[...sizes].filter(([name])=>name!=='grey').sort((a,b)=>b[1]-a[1]);
      const tests=await moduleGroupTests(r,files.eigengenes);
      $('networkTraitsFile').hidden=!tests;
      state.networkResult={tests,samples:indices.length,total:assignments.length,modules,unassigned,power,minSize,scope,
        scale:total?'log₂ CPM':'log₂ expression',files:{modules:asTsv([['feature','module','gene_symbol'],...assignments.map(([id,module])=>[id,module,symbols.get(id)||''])]),eigengenes:files.eigengenes,power:files.power,'module-traits':tests?asTsv(tests.table):''}};
      addFlow(['WGCNA','WGCNA'],assignments.length+' features → '+modules.length+' modules');
      table('networkTable',[lng('模块','Module'),lng('表达特征数','Features')],[...modules,...(unassigned?[['grey',unassigned]]:[])]);
      drawNetworkFigures(state.networkResult,files,assignments,r);
      $('networkDownloads').hidden=false;
      const passing=cells(files.power).slice(1).map(row=>row.map(Number)).find(([beta,fit])=>fit>=.8);
      const powerNote=passing?lng(`首个达到诊断参考线 0.80 的 β 为 ${passing[0]}。可结合平均连通性判断；本次使用 β = ${power}。`,
        `The first tested β reaching a signed fit of 0.80 is ${passing[0]}. Review connectivity as well; this run used β = ${power}.`):
        lng(`扫描的 β 未达到参考线 0.80。本次仍按所选 β = ${power} 构网。`,`No tested power reached the 0.80 reference. The network used β = ${power}.`);
      message('networkResults',lng(
        `已完成：${indices.length} 个样本，${assignments.length} 个表达特征，${modules.length} 个模块。${modules.length?'':' 当前设置没有检出模块，可调整软阈值或最小模块大小。'}`,
        `Completed: ${indices.length} samples, ${assignments.length} features, ${modules.length} modules.${modules.length?'':' No modules detected. Review the soft power and minimum module size.'}`)+' '+powerNote);
      renderWordChoices();
    } finally {controls.forEach(control=>control.disabled=false);}
  });
};
for(const [id,key] of [['networkModuleFile','modules'],['networkEigengeneFile','eigengenes'],['networkPowerFile','power'],['networkTraitsFile','module-traits']]){
  $(id).onclick=()=>showDownload($('networkOutput'),new File([state.networkResult.files[key]],datasetFilename(key+'.tsv'),{type:'text/tab-separated-values'}),lng);
}

const moduleColors=['#3678ac','#ca7952','#3f967e','#9b6bb1','#ceaa35','#b85b75','#537a67','#5999ac'];
function networkModuleColor(name){
  return name==='grey'?'#9aa3ae':moduleColors[(Number(name.slice(1))-1)%moduleColors.length];
}
function drawSoftPower(files,power,fit=null){
  const values=cells(files.power).slice(1).map(row=>row.map(Number));
  const ctx=frame('networkPowerPlot','Soft-threshold diagnostics',power===null?'No power reached the signed fit threshold ('+fit+')':`Signed network · highlighted power used for clustering: β = ${power}`);
  const left=165,right=1285,px=v=>left+(right-left)*(v-1)/29;
  const panels=[{y:255,h:380,title:'Signed scale-free fit (R²)',col:1,min:-1,max:1},
    {y:760,h:380,title:'Mean connectivity',col:2,min:0,max:Math.max(1,...values.map(v=>v[2]))}];
  for(const {y,h,title,col,min,max} of panels){
    const py=v=>y+h*(max-v)/(max-min);
    ctx.fillStyle='#f6f8fc';ctx.fillRect(left,y,right-left,h);
    ctx.fillStyle='#152a42';ctx.font='bold 30px Arial';ctx.textAlign='center';ctx.fillText(title,(left+right)/2,y-30);
    ctx.font='23px Arial';ctx.textAlign='right';
    for(let i=0;i<5;i++){
      const v=min+(max-min)*i/4;
      ctx.strokeStyle='#d5dfeb';ctx.beginPath();ctx.moveTo(left,py(v));ctx.lineTo(right,py(v));ctx.stroke();
      ctx.fillStyle='#3d516b';ctx.fillText(v.toFixed(col===1?2:1),left-10,py(v)+6);
    }
    if(col===1&&fit!==null){
      ctx.save();
      ctx.strokeStyle='#ab496f';ctx.setLineDash([12,8]);
      ctx.beginPath();ctx.moveTo(left,py(fit));ctx.lineTo(right,py(fit));ctx.stroke();
      ctx.restore();
    }
    if(power!==null){
      ctx.strokeStyle='#8899b0';ctx.beginPath();ctx.moveTo(px(power),y);ctx.lineTo(px(power),y+h);ctx.stroke();
    }
    ctx.textAlign='center';
    for(const [beta,fit,degree] of values){
      const metric=col===1?fit:degree;
      if(!Number.isFinite(metric))continue;
      ctx.fillStyle=beta===power?'#ab496f':'#257c8c';
      ctx.beginPath();ctx.arc(px(beta),py(metric),beta===power?10:6,0,Math.PI*2);ctx.fill();
    }
    ctx.textAlign='left';
  }
  ctx.fillStyle='#152a42';ctx.font='24px Arial';ctx.textAlign='center';
  for(const beta of [1,5,10,15,20,25,30])ctx.fillText(String(beta),px(beta),1190);
  ctx.fillText('Soft power β',720,1250);
  ctx.textAlign='left';
}
function drawModuleTree(files,assignments){
  const merges=cells(files.tree).slice(1).map(row=>row.map(Number));
  const order=cells(files.order).slice(1).map(([v])=>Number(v));
  const ctx=frame('networkTree','Gene dendrogram and modules','Average-linkage clustering of topological-overlap dissimilarity');
  const left=140,top=195,span=1150,base=1120,step=span/order.length;
  const max=Math.max(.001,...merges.map(m=>m[2]));
  const py=v=>base-(base-top)*v/max;
  ctx.font='23px Arial';
  ctx.textAlign='right';
  for(let i=0;i<=5;i++){
    const height=max*i/5;
    ctx.fillStyle='#e2ebef';
    ctx.fillRect(left,py(height),span,1.5);
    ctx.fillStyle='#3d516b';
    ctx.fillText(height.toFixed(2),left-10,py(height)+7);
  }
  ctx.textAlign='left';
  const positions=new Map(order.map((leaf,i)=>[-leaf,[left+(i+.5)*step,base]]));
  ctx.strokeStyle='#2e4960';
  ctx.lineWidth=Math.min(1.7,Math.max(.7,step*.6));
  for(const [i,[a,b,height]] of merges.entries()){
    const [x1,y1]=positions.get(a),[x2,y2]=positions.get(b),y=py(height);
    // Hang leaves below their first merge to keep dense trees legible.
    const tip=Math.min(base,y+24);
    ctx.beginPath();ctx.moveTo(x1,a<0?tip:y1);ctx.lineTo(x1,y);ctx.lineTo(x2,y);ctx.lineTo(x2,b<0?tip:y2);ctx.stroke();
    positions.set(i+1,[(x1+x2)/2,y]);
  }
  order.forEach((leaf,i)=>{
    ctx.fillStyle=networkModuleColor(assignments[leaf-1][1]);
    ctx.fillRect(left+i*step,base+32,step+.25,44);
  });
  ctx.fillStyle='#182a47';ctx.font='25px Arial';
  ctx.fillText('Dynamic tree cut · gray = unassigned',left,base+125);
  ctx.save();ctx.translate(42,680);ctx.rotate(-Math.PI/2);ctx.textAlign='center';ctx.fillText('TOM dissimilarity',0,0);ctx.restore();
}
function drawModuleTrait(net,r){
  const valid=net.tests&&net.modules.length;
  $('networkTraitPanel').hidden=!valid;
  if(!valid)return;
  const {byModule,selected,showPairs,type,method}=net.tests;
  const rows=net.modules.map(([module])=>byModule.get(module));
  net.trait=rows.filter(row=>Number.isFinite(row.r))
    .sort((a,b)=>Math.abs(b.r)-Math.abs(a.r)).map(row=>[row.name,row.r,r.indices.length]);
  const shown=rows.sort((a,b)=>Number(b===selected)-Number(a===selected)||b.r-a.r).slice(0,20);
  const ctx=frame('networkTrait','Module–group correlation',`Reference: ${r.ref} (0) · Comparison: ${r.test} (1) · n = ${r.indices.length}`);
  const step=Math.min(170,920/shown.length);
  const width=showPairs?540:970,left=showPairs?230:330;
  const columnLabels=[method==='Pearson'?type:type+' · '+method];
  if(showPairs)columnLabels.push('Within-patient r · '+r.design.paired+' pairs');
  ctx.textAlign='center';
  ctx.font='bold 27px Arial';
  ctx.fillStyle='#182a47';
  const start=240+(920-shown.length*step)/2;
  columnLabels.forEach((label,i)=>ctx.fillText(label,left+(i+.5)*width,start-27,width-12));
  function drawCell(column,y,corr,p,q,outline){
    const x=left+column*width;
    const endpoint=corr<0?[50,106,177]:[178,60,74],v=Number.isFinite(corr)?Math.abs(corr):0;
    ctx.fillStyle='rgb('+endpoint.map(c=>Math.round(247+(c-247)*v)).join(',')+')';
    ctx.fillRect(x,y,width-6,step-4);
    ctx.fillStyle=v>.62?'#fff':'#142738';
    const value=Number.isFinite(corr)?corr.toFixed(3):'NA';
    const pLabel=p=>{const label=reportP(p);return label.startsWith('<')?label:'= '+label;};
    ctx.fillText(value+'    P '+pLabel(p)+'    BH '+pLabel(q),x+width/2-3,y+step/2+6,width-30);
    if(outline){
      ctx.lineWidth=4;
      ctx.strokeStyle='#142738';
      ctx.strokeRect(x,y,width-6,step-4);
    }
  }
  ctx.font='25px Arial';
  shown.forEach((row,i)=>{
    const y=start+i*step;
    ctx.fillStyle=networkModuleColor(row.name.replace(/^ME/,'M'));
    ctx.fillRect(left-152,y,30,step-4);
    ctx.fillStyle='#142738';
    ctx.fillText(row.name,left-64,y+step/2+6,108);
    drawCell(0,y,row.r,row.p,row.q,row===selected);
    if(showPairs)drawCell(1,y,row.withinR,row.withinP,row.withinQ,false);
  });
  ctx.fillStyle='#182a47';
  ctx.fillText('Blue: negative r   ·   Red: positive r   ·   BH: adjusted P'+(selected?'   ·   Outline: selected module':''),720,1280,1260);
}
function drawNetworkFigures(net,files,assignments,r,publish=true){
  drawSoftPower(files,net.power);
  drawModuleTree(files,assignments);
  const shown=net.modules.slice(0,20);
  const [header,...samples]=cells(net.files.eigengenes);
  drawModuleTrait(net,r);
  $('networkHeatPanel').hidden=!shown.length;
  if(shown.length&&samples.length){
    const heat=frame('networkHeat','Module eigengene heatmap',
      `${samples.length} samples in matrix order · row Z-scores · largest ${shown.length} modules`);
    const left=186,w=1160/samples.length,h=Math.min(190,970/shown.length),top=210+(970-h*shown.length)/2;
    shown.forEach(([module],i)=>{
      const col=header.indexOf('ME'+module.slice(1));
      const vals=samples.map(row=>Number(row[col]));
      const avg=vals.reduce((a,b)=>a+b,0)/vals.length;
      const sd=Math.sqrt(vals.reduce((a,b)=>a+(b-avg)**2,0)/Math.max(1,vals.length-1));
      const y=top+i*h;
      heat.font='29px Arial';heat.fillStyle='#182a47';heat.fillText(module,80,y+h*.65);
      vals.forEach((value,j)=>{
        const z=sd?(value-avg)/sd:0,t=Math.min(1,Math.abs(z)/2);
        const hue=z<0?[53,105,182]:[187,72,93];
        heat.fillStyle='rgb('+hue.map(c=>Math.round(247+(c-247)*t)).join(',')+')';
        heat.fillRect(left+j*w,y,w+.2,h-2);
      });
    });
    const scale=heat.createLinearGradient(480,0,1020,0);
    scale.addColorStop(0,'#3569b6');
    scale.addColorStop(.5,'#f7f7f7');
    scale.addColorStop(1,'#bb485d');
    heat.fillStyle=scale;
    heat.fillRect(480,1250,540,28);
    heat.fillStyle='#182a47';heat.font='25px Arial';heat.textAlign='center';
    ['−2','0','+2'].forEach((tick,i)=>heat.fillText(tick,480+i*270,1317));
    heat.fillText('Within-module Z-score',750,1360);
  }
  if(publish)$('networkFigures').hidden=false;
}
