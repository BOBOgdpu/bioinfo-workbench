'use strict';

// Display settings are intentionally separate from the fitted statistics.
const plotSettings=new Map();
const rawPlots=new WeakMap();
const corePlots=['volcano','pca','heat'];
const customPlots=new Set([...corePlots,'expressionCorrelation','venn','pathways','sampleQCPlot']);
function plotDefaults(id){
  const pair={up:'#c95743',down:'#276b9a'};
  if(id==='volcano')return {...pair,neutral:'#98a4af',radius:5,opacity:76};
  if(id==='pca')return {...pair,ellipseUp:pair.up,ellipseDown:pair.down,fill:17,radius:10,opacity:82};
  if(id==='heat')return {up:'#b64547',down:'#276b9a',limit:10,range:2};
  if(id==='expressionCorrelation')return {down:'#2859a8',up:'#d55864',fit:'#202e42',radius:10,opacity:78};
  if(id==='sampleQCPlot')return {down:'#316ab1',up:'#b74648',floor:0};
  if(id==='venn')return {first:'#5369c4',second:'#bb6557',fill:30};
  if(id==='pathways')return {limit:10,significant:'#087c83',other:'#94a4bd',radius:22};
  return {hue:0,saturation:100,contrast:100};
}
function plotOptions(id){
  if(id==='pathways'&&state.ora?.style)return state.ora.style;
  if(!plotSettings.has(id))plotSettings.set(id,plotDefaults(id));
  return plotSettings.get(id);
}


function readProtocolStyles(plots){
  const ranges={radius:[2,14],opacity:[10,100],fill:[0,100],limit:[1,20],range:[1,4],hue:[-180,180],saturation:[0,180],contrast:[80,145]};
  const styles=new Map();
  for(const [name,settings] of Object.entries(plots)){
    const key=corePlots.includes(name)?name:'protocol-'+name;
    const style=plotDefaults(key);
    for(const field of Object.keys(style)){
      const value=settings[field];
      if(typeof style[field]==='string'){
        if(typeof value!=='string'||!/^#[0-9a-f]{6}$/i.test(value))throw Error();
      }else{
        const [min,max]=ranges[field];
        if(!Number.isFinite(value)||value<min||value>max||!Number.isInteger(value*(field==='range'?2:1)))throw Error();
      }
      style[field]=value;
    }
    styles.set(key,style);
  }
  if(!styles.has('volcano')||!styles.has('pca'))throw Error();
  return styles;
}

function heatColor(value,options){
  const t=Math.min(1,Math.abs(value)/options.range);
  const target=value>0?options.up:options.down;
  const channels=[1,3,5].map(i=>Math.round(250+(parseInt(target.slice(i,i+2),16)-250)*t));
  return 'rgb('+channels.join(',')+')';
}

// Repaint from unmodified pixels so repeated switches never accumulate color changes.
function paintPalette(canvas,key){
  // Molecular element colors and the key must stay in sync with the PyMOL file.
  if(vectorScenes.get(canvas)?.fixedColors)return;
  const {hue=0,saturation=100,contrast=100}=plotOptions(key);
  const scene=vectorScenes.get(canvas);
  if(scene)scene.palette=hue||saturation!==100||contrast!==100?'hue-rotate('+hue+'deg) saturate('+saturation+'%) contrast('+contrast+'%)':'';
  const ctx=canvas.getContext('2d');
  if(!rawPlots.has(canvas)){
    if(!Paper.active&&!hue&&saturation===100&&contrast===100)return;
    const base=document.createElement('canvas');
    base.width=canvas.width;
    base.height=canvas.height;
    base.getContext('2d').drawImage(canvas,0,0);
    rawPlots.set(canvas,base);
  }
  const base=rawPlots.get(canvas);
  if(!('filter' in ctx)){
    // Some mobile browsers expose CSS filters only. Transform the exported pixels too.
    const pixels=base.getContext('2d').getImageData(0,0,base.width,base.height);
    const data=pixels.data;
    const angle=hue*Math.PI/180;
    const c=Math.cos(angle)*saturation/100,s=Math.sin(angle)*saturation/100;
    for(let i=0;i<data.length;i+=4){
      const red=data[i],green=data[i+1],blue=data[i+2];
      const gray=.213*red+.715*green+.072*blue;
      const mid=127.5+(gray-127.5)*contrast/100;
      data[i]=mid+((red-gray)*c+(blue-gray)*s)*contrast/100;
      data[i+1]=mid+((green-gray)*c+(.143*red+.14*green-.283*blue)*s)*contrast/100;
      data[i+2]=mid+((blue-gray)*c+(gray-red)*s)*contrast/100;
    }
    ctx.putImageData(pixels,0,0);
    Paper.recolor(ctx);
    return;
  }
  ctx.save();
  ctx.resetTransform();
  ctx.globalAlpha=1;
  ctx.filter='hue-rotate('+hue+'deg) saturate('+saturation+'%) contrast('+contrast+'%)';
  ctx.clearRect(0,0,canvas.width,canvas.height);
  ctx.drawImage(base,0,0);
  ctx.restore();
  Paper.recolor(ctx);
}

function beginPlot(canvas){
  rawPlots.delete(canvas);
  const key=canvas.id||canvas.dataset.figureKey;
  if(key)queueMicrotask(()=>{
    if(Paper.active||!customPlots.has(key))paintPalette(canvas,key);
    if(canvas.isConnected)refreshFigurePixels(canvas);
  });
}

function syncEditors(key){
  const style=plotOptions(key);
  for(const panel of document.querySelectorAll('.plot-tools')){
    if(panel.dataset.key!==key)continue;
    for(const input of panel.querySelectorAll('[data-setting]')){
      const name=input.dataset.setting;
      const value=name==='ellipseMode'?$('ellipseMode').value:style[name];
      input.value=value;
      if(input.type==='range')input.parentElement.querySelector('output').value=value+input.dataset.unit;
    }
  }
}

function updatePresentation(canvas,key){
  if(corePlots.includes(key)){
    if(!state.result)return;
    if(key==='pca')drawPca(state.result);
    if(key==='heat')drawHeat(state.result);
    if(key==='volcano')drawVolcano(state.result);
  }else if(key==='sampleQCPlot'){
    if(qcReport)drawSampleQC(qcReport);
  }else if(key==='expressionCorrelation'){
    state.expressionResult?.redraw?.();
  }else if(key==='venn'){
    if(state.overlapInfo)drawVenn(state.overlapInfo.a,state.overlapInfo.b,state.overlap.length);
  }else if(key==='pathways'){
    if(state.ora)drawOra(state.ora,canvas,state.ora.alpha);
  }else paintPalette(canvas,key);
  const download=canvas.id&&document.querySelector('[data-plot="'+canvas.id+'"]');
  if(download?.nextElementSibling?.classList.contains('file-ready'))clearDownload(download.nextElementSibling);
  invalidateWord();
  syncEditors(key);
  refreshFigurePixels(canvas);
  state.planExport?.changed(canvas);
}

function createPlotTools(canvas,key){
  const tools=document.createElement('details');
  tools.className='plot-tools';
  tools.dataset.key=key;
  tools.open=corePlots.includes(key);
  const summary=document.createElement('summary');
  summary.textContent=lng('图表设置','Figure settings');
  const body=document.createElement('div');
  body.className='plot-tool-fields';
  tools.append(summary,body);
  if(vectorScenes.get(canvas)?.fixedColors){
    body.textContent=lng('分子图保留元素颜色。可用结构包中的 PyMOL 脚本调整视角和配色。','Element colors are fixed. Edit the view and palette in the supplied PyMOL script.');
    return tools;
  }
  tools.addEventListener('change',event=>event.stopPropagation());
  function field(name,title,type,values,unit=''){
    const label=document.createElement('label');
    const caption=document.createElement('span');
    caption.textContent=title;
    const input=document.createElement(type==='select'?'select':'input');
    const value=name==='ellipseMode'?$('ellipseMode').value:plotOptions(key)[name];
    if(type==='select'){
      for(const [code,text] of values)input.add(new Option(text,code));
    }else input.type=type;
    input.dataset.setting=name;
    input.setAttribute('aria-label',title);
    label.append(caption);
    if(type==='range'){
      [input.min,input.max,input.step]=values;
      input.dataset.unit=unit;
      const current=document.createElement('output');
      current.value=value+unit;
      label.append(current);
    }
    input.value=value;
    label.append(input);
    body.append(label);
    input.addEventListener(type==='select'?'change':'input',()=>{
      if(name==='ellipseMode')$('ellipseMode').value=input.value;
      else plotOptions(key)[name]=type==='range'?input.valueAsNumber:input.value;
      updatePresentation(canvas,key);
    });
  }
  if(key.startsWith('protocol-'))planFigureControls(body,key.slice(9));
  else addModuleControls(body,canvas);
  if(key==='volcano'){
    const box=document.createElement('div');
    box.className='plot-cutoffs';
    box.innerHTML='<label>|log₂FC| ≥<input type="number" step="any" min="0" required></label><label>FDR<input type="number" min="0.0001" max="1" step="any" required></label>';
    const [effect,alpha]=box.querySelectorAll('input');
    effect.value=state.result?.effect??$('effect').value;
    alpha.value=state.result?.alpha??$('alpha').value;
    function syncCutoffs(){
      for(const editor of document.querySelectorAll('.plot-cutoffs')){
        if(editor===box)continue;
        const [otherEffect,otherAlpha]=editor.querySelectorAll('input');
        otherEffect.value=effect.value;
        otherAlpha.value=alpha.value;
      }
    }
    box.addEventListener('input',syncCutoffs);
    const group=document.createElement('div');
    group.className='plot-presets';
    for(const n of [0.585,1,2]){
      const button=document.createElement('button');
      button.type='button';
      button.className='secondary';
      button.textContent=n;
      button.onclick=()=>{effect.value=n;syncCutoffs();};
      group.append(button);
    }
    const apply=document.createElement('button');
    apply.type='button';
    apply.textContent=lng('应用阈值并重新分析','Apply thresholds and rerun');
    apply.onclick=()=>{
      if(!effect.reportValidity()||!alpha.reportValidity())return;
      const plan=state.planExport;
      const action=plan?$('rpRun'):$('run');
      if(action.disabled){
        const status=plan?$('rpRecommendation'):$('runStatus');
        status.scrollIntoView({block:'center'});
        return;
      }
      $('effect').value=effect.value;
      $('alpha').value=alpha.value;
      $('rpEffect').value=effect.value;
      $('rpAlpha').value=alpha.value;

      action.click();
      if(plan)$('researchRunStatus').scrollIntoView({block:'center'});
    };
    box.append(group,apply);
    body.append(box);
    field('up',lng('上调','Higher'),'color');
    field('down',lng('下调','Lower'),'color');
    field('neutral',lng('未过阈值','Other'),'color');
    const labels=document.createElement('div');
    labels.className='plot-labels';
    const feedback=document.createElement('small');
    feedback.setAttribute('role','status');
    for(const [text,command] of [
      [lng('上调 Top 1','Top up'),'标注上调最显著'],
      [lng('下调 Top 1','Top down'),'标注下调最显著'],
      [lng('清除标注','Clear labels'),'清除标注']
    ]){
      const button=document.createElement('button');
      button.type='button';
      button.className='secondary';
      button.textContent=text;
      button.onclick=()=>{feedback.textContent=annotateVolcano(command,true);};
      labels.append(button);
    }
    labels.append(feedback);
    body.append(labels);
  }else if(key==='pca'){
    field('ellipseMode',lng('椭圆类型','Ellipse'),'select',[['samples',lng('95% 样本分布','95% sample distribution')],['mean',lng('95% 组均值区间','95% mean CI')],['off',lng('不显示','Off')]]);
    field('ellipseDown',lng('参照组椭圆','Reference ellipse'),'color');
    field('ellipseUp',lng('比较组椭圆','Comparison ellipse'),'color');
    field('fill',lng('椭圆填充不透明度','Ellipse fill opacity'),'range',[0,100,1],'%');
    field('down',lng('参照组散点','Reference points'),'color');
    field('up',lng('比较组散点','Comparison points'),'color');
  }else if(key==='expressionCorrelation'){
    field('down',lng('参照组散点','Reference points'),'color');
    field('up',lng('比较组散点','Comparison points'),'color');
    field('fit',lng('拟合线','Fit line'),'color');
  }else if(key==='sampleQCPlot'){
    field('floor',lng('色阶起点 |ρ|','Scale floor |ρ|'),'range',[0,.95,.05]);
    field('down',lng('负相关','Negative'),'color');
    field('up',lng('正相关','Positive'),'color');
  }else if(key==='venn'){
    field('first',lng('列表 A','List A'),'color');
    field('second',lng('列表 B','List B'),'color');
    field('fill',lng('填充不透明度','Fill opacity'),'range',[0,80,1],'%');
  }else if(key==='pathways'){
    field('limit',lng('展示条目上限','Terms shown'),'range',[3,18,1]);
    field('radius',lng('最大点半径','Maximum point radius'),'range',[10,25,1]);
    field('significant',lng('通过 FDR 阈值','Passing FDR'),'color');
    field('other',lng('未过阈值','Other'),'color');
  }else if(key==='heat'){
    field('limit',lng('每个方向基因数','Genes per direction'),'range',[1,20,1]);
    field('range',lng('色阶范围 ±Z','Color range ±Z'),'range',[1,4,.5]);
    field('up',lng('高表达','High expression'),'color');
    field('down',lng('低表达','Low expression'),'color');
  }else{
    const palettes=document.createElement('div');
    palettes.className='palette-choices';
    for(const [hue,title] of [[0,lng('原色','Original')],[45,lng('旋转 45°','Rotate 45°')],[110,lng('旋转 110°','Rotate 110°')],[-65,lng('旋转 −65°','Rotate −65°')]]){
      const choice=document.createElement('button');
      choice.type='button';
      choice.title=title;
      choice.setAttribute('aria-label',title);
      choice.style.filter='hue-rotate('+hue+'deg)';
      choice.onclick=()=>{
        plotOptions(key).hue=hue;
        updatePresentation(canvas,key);
      };
      palettes.append(choice);
    }
    body.append(palettes);
    field('hue',lng('配色色相','Hue'),'range',[-180,180,5],'°');
    field('saturation',lng('饱和度','Saturation'),'range',[0,180,5],'%');
    field('contrast',lng('对比度','Contrast'),'range',[80,145,5],'%');
  }
  if(key==='pca'||key==='volcano'||key==='expressionCorrelation'){
    field('radius',lng('点大小','Point size'),'range',[2,14,1]);
    field('opacity',lng('散点不透明度','Point opacity'),'range',[10,100,1],'%');
  }
  const reset=document.createElement('button');
  reset.type='button';
  reset.className='secondary';
  reset.textContent=lng('恢复默认样式','Reset styling');
  reset.onclick=()=>{
    if(key==='pathways'&&state.ora)state.ora.style=plotDefaults(key);
    plotSettings.delete(key);
    if(key==='pca')$('ellipseMode').value='samples';
    updatePresentation(canvas,key);
  };
  body.append(reset);
  return tools;
}

function installPlotEditors(){
  for(const canvas of document.querySelectorAll('canvas[id]')){
    const plot=canvas.closest('.plot');
    if(!plot)continue;
    const previous=plot.querySelector('.plot-tools');
    const controls=createPlotTools(canvas,canvas.id);
    if(previous)controls.open=previous.open;
    previous?.remove();
    plot.classList.add('editable-plot');
    plot.append(controls);
  }
  $('ellipseMode').closest('label').hidden=true;
}
$('language').addEventListener('click',installPlotEditors);
$('figureStylePicker').addEventListener('change',()=>state.planExport?.changed($('volcano')));

window.addEventListener('paperchange',()=>{
  const session=state.planExport;
  const plots=new Set([...(session?.previews||[]).map(row=>row.canvas),...document.querySelectorAll('.plot canvas[id]')]);
  for(const canvas of plots){
    if(!canvas.width||!canvas.height||(!vectorScenes.has(canvas)&&!rawPlots.has(canvas)))continue;
    paintPalette(canvas,canvas.dataset.figureKey||canvas.id);
    refreshFigurePixels(canvas);
    session?.changed(canvas);
  }
  document.dispatchEvent(new Event('figureschanged'));
});

function installPlanGallery(previews,generate,id,cuts){
  const pending=new Set();
  let active=false,timer;
  async function save(){
    if(active||state.planExport!==session)return;
    const changes=[...pending];
    pending.clear();
    active=true;
    const revision=session.revision;
    try{
      await generate(changes,revision);
    }catch(error){
      if(state.planExport===session)message('researchRunStatus',error.message,true);
    }finally{
      active=false;
      if(revision!==session.revision&&state.planExport===session)schedule();
    }
  }
  function schedule(){
    clearTimeout(timer);
    timer=setTimeout(save,480);
  }
  function changed(canvas){
    const target=previews.find(row=>row.canvas===canvas);
    if(!target)return;
    refreshFigurePixels(canvas);
    pending.add(target);
    queueExport(lng('图表已更新，正在同步 Word 和结果包…','Updating the manuscript and result archive…'));
  }
  function queueExport(status){
    session.revision++;
    clearDownload($('researchDownload'));
    clearDownload($('researchWord'));
    clearDownload($('researchWordZh'));
    message('researchRunStatus',status);
    schedule();
  }
  function close(){
    clearTimeout(timer);
    pending.clear();
  }
  function rename(){
    queueExport(lng('正在更新下载文件和文件夹名称…','Updating file and folder names…'));
  }
  const session={id,cuts,previews,save,changed,rename,close,revision:0};
  state.planExport=session;
  $('rpFigureTitle').hidden=!previews.length;
  document.dispatchEvent(new Event('figureschanged'));
  return session;
}
