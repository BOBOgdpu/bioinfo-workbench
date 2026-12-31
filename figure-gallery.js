'use strict';

const figureNames={
  'Study-workflow':['研究流程与结果概览','Study workflow and findings'],
  'immune-all-boxes':['LM22 全部 22 类免疫细胞箱线图','All 22 LM22 cell types'],
  lm22All:['LM22 全部 22 类免疫细胞箱线图','All 22 LM22 cell types'],
  TIDE:['TIDE 免疫逃逸','TIDE immune evasion'],
  CMap:['CMap 药物反向匹配','CMap reversal'],
  ceRNA:['ceRNA 预测网络','ceRNA hypotheses'],
  'Docking-pose-2':['对接构象与邻近残基 2','Docked pose and contacts 2'],
  'Docking-pose-3':['对接构象与邻近残基 3','Docked pose and contacts 3'],
  'Docking-overlay':['对接构象与邻近残基','Docked pose and contacts'],
  Docking:['分子对接评分','Docking scores'],
  CCP:['共识聚类矩阵','Consensus matrix'],
  'CCP-metrics':['聚类稳定性','Cluster stability'],
  volcano:['火山图','Volcano plot'],
  pca:['样本 PCA','Sample PCA'],
  heat:['差异表达热图','Expression heatmap'],
  'WGCNA-power':['WGCNA 软阈值','WGCNA power'],
  'WGCNA-networkTree':['基因聚类树','Gene dendrogram'],
  'WGCNA-networkHeat':['模块特征热图','Module heatmap'],
  'WGCNA-networkTrait':['模块与表型','Module traits'],
  'Hub-UpSet':['算法交集 UpSet','Rank intersections'],
  'Hub-expression':['Hub 表达与 FDR','Hub expression and FDR'],
  'CV-weights':['每折模型基因与系数','Fold-specific coefficients'],
  'DEG-bp':['差异基因 GO BP','DEG GO BP'],
  'DEG-kegg':['差异基因 KEGG','DEG KEGG'],
  'STRING-PPI':['STRING 互作网络','STRING network'],
  'TRRUST-network':['TF–Hub 网络','TF–Hub network'],
  'immune-differences':['LM22 组间差异','LM22 differences'],
  'immune-heat':['免疫细胞热图','LM22 heatmap'],
  'immune-boxes':['免疫细胞箱线图','LM22 distributions'],
  'estimate':['ESTIMATE 评分','ESTIMATE scores'],
  'DGIdb':['药物互作','Drug interactions'],
  'TF-activity':['全局 TF 活性差异（DoRothEA）','Global inferred TF activity differences (DoRothEA)'],
  'GSEA-hallmark':['Hallmark GSEA','Hallmark GSEA'],
  'GSEA-kegg':['KEGG GSEA','KEGG GSEA'],
  'GSEA-reactome':['Reactome GSEA','Reactome GSEA'],
  'immune-MCP':['MCP-counter 评分','MCP-counter scores'],
  'immune-ssGSEA':['ssGSEA 免疫评分','Immune ssGSEA'],
  'CV-PR':['精准率–召回率曲线','Precision–recall curve'],
  'Focused-phenotype':['聚焦表型评分','Focused phenotype score'],
  'CV-ROC':['内部验证 ROC','Internal ROC'],
  'CV-calibration':['校准曲线','Calibration'],
  'CV-DCA':['决策曲线','Decision curve'],
  'bootstrap':['Bootstrap 稳健性','Bootstrap stability'],
  'GSVA-phenotype':['原始分组 GSVA','Phenotype GSVA'],
  'GSVA-permutation':['Hub 分组 GSVA · 全队列','Hub GSVA · full cohort'],
  'GSVA-case':['Hub 分组 GSVA · 比较组内','Hub GSVA · comparison group'],
  'matched-omics':['配对多组学','Paired omics'],
  'GSVA-limma':['Hub 分组 GSVA','Hub GSVA'],
  'external-direction':['外部队列验证','External validation'],
  'MR-forest':['候选基因 MR','Candidate MR'],
  'immune-ssGSEA':['免疫评分差异','Immune ssGSEA'],
  'immune-correlations':['校正后的免疫相关性','Adjusted immune correlations'],
  sampleQCPlot:['样本相关性','Sample correlation'],
  expressionCorrelation:['基因表达与相关性','Gene expression'],
  venn:['基因交并集','Gene overlap'],
  mrPlot:['MR 森林图','MR forest'],
  mrScatter:['MR 散点图','MR scatter'],
  mrFunnel:['MR 漏斗图','MR funnel'],
  mrLeaveOneOut:['MR 留一法','MR leave-one-out'],
  colocPlot:['共定位后验概率','Coloc posterior'],
  colocRegionPlot:['区域曼哈顿图','Regional Manhattan'],
  gsvaHeatmap:['GSVA 热图','GSVA heatmap'],
  gsvaBoxplots:['GSVA 箱线图','GSVA box plots'],
  immuneHeatmap:['免疫评分热图','Immune heatmap'],
  immuneBoxplots:['免疫评分箱线图','Immune box plots'],
  deletionEnrichmentPlot:['扰动通路富集','Perturbation pathways']
};
const resultContainers='[id$="AdvancedResult"],#networkFigures,#expressionFigure,#qcResult,#vennPanel,#mrResult,#colocResult';
function moduleView(canvas){
  const advanced=canvas.closest('[id$="AdvancedResult"]');
  if(advanced)return advanced.id.slice(0,-'AdvancedResult'.length);
  if(canvas.id==='pathways')return 'enrichment';
  return {networkFigures:'network',expressionFigure:'expression',qcResult:'qc',
    vennPanel:'venn',mrResult:'genetics',colocResult:'genetics'}[canvas.closest(resultContainers)?.id];
}

// Keep a single source canvas per result, regardless of which module is currently open.
function availableFigures(){
  const entries=[];
  function add(name,canvas,source,ora=null){
    const view=moduleView(canvas);
    const alias=view==='network'?'WGCNA-'+(name==='networkPowerPlot'?'power':name):name;
    const label=figureNames[alias]||advancedNames[view];
    const title=canvas.dataset.gseaTitle||(ora?enrichmentLabel(ora):label?lng(...label):name);
    entries.push({name,canvas,source,ora,title,view});
  }
  if(state.result){
    for(const id of corePlots)if(id!=='heat'||state.result.heat.length)add(id,$(id),'core');
  }
  for(const item of state.planExport?.previews||[]){
    if(!corePlots.includes(item.name))add(item.name,item.canvas,'plan');
  }
  if(state.result&&state.ora){
    for(const [key,ora] of state.enrichments)add(key,$('pathways'),'manual',ora);
  }
  for(const canvas of document.querySelectorAll('.plot canvas[id]')){
    const boundary=canvas.closest(resultContainers);
    if(!boundary)continue;
    const hidden=canvas.closest('[hidden]');
    if(hidden&&boundary.contains(hidden))continue;
    add(canvas.id,canvas,'manual');
  }
  const overview=entries.findIndex(entry=>entry.name==='Study-workflow');
  if(overview>0)entries.unshift(...entries.splice(overview,1));
  return entries;
}

function addModuleControls(body,canvas){
  const view=moduleView(canvas);
  if(!view||view==='qc')return;
  const advanced=canvas.closest('[id$="AdvancedResult"]');
  const panel=advanced?.parentElement||$(({network:'networkPanel',expression:'expressionPanel',
    venn:'overlapPanel',enrichment:'enrichmentPanel',genetics:canvas.id.startsWith('mr')?'mrPanel':'colocPanel'})[view]);
  if(!panel)return;
  const kind=canvas.id.startsWith('mr')?'mr':'coloc';
  const fields=document.createElement('div');
  fields.className='stage-fields';
  if(view==='enrichment'){
    const label=document.createElement('label');
    label.textContent=lng('富集 FDR ≤','Enrichment FDR ≤');
    const input=document.createElement('input');
    Object.assign(input,{type:'number',step:'any',min:.000001,max:1,required:true,value:state.ora?.alpha??.05});
    input.dataset.oraFdr='';
    const apply=document.createElement('button');
    apply.type='button';
    apply.textContent=lng('更新富集筛选','Apply enrichment cutoff');
    apply.onclick=()=>{
      if(!input.reportValidity()||!state.ora)return;
      state.ora.alpha=input.valueAsNumber;
      selectOra(state.ora.key);
      invalidateWord();
      refreshResultGuides();
    };
    label.append(input);
    fields.append(label,apply);
    body.append(fields);
    return;
  }
  const copies=[];
  const params=view==='network'?['networkPower','networkMinSize','networkGenes']:
    view==='expression'?['expressionGene','expressionSecond']:
    view==='genetics'?kind==='mr'?['mrF','mrOnlineF','mrP','mrR2','mrKb']:['colocP1','colocP2','colocP12','colocSD1','colocSD2']:
    (advancedSettings[view]||[]).map(row=>row[1]);
  function geneticForm(){
    const online=$(kind+'Result').dataset.source==='online';
    return $(kind+(online?'OnlineForm':'Form'));
  }
  function submission(){
    return view==='genetics'?geneticForm():panel.querySelector('form');
  }
  function adjustVisible(){
    for(const [original,edit] of copies){
      if(view==='immune'&&['immuneCoverage','immuneSpecies'].includes(original.id)){
        const mode=copies.find(([control])=>control.id==='immuneMethod');
        edit.parentElement.hidden=mode?.[1].value==='svr';
      }
      if(view==='genetics'&&kind==='mr')edit.parentElement.hidden=!geneticForm().contains(original);
    }
  }
  function populate(){
    for(const [original,edit] of copies){
      if(original.tagName==='SELECT')edit.replaceChildren(...[...original.options].map(opt=>opt.cloneNode(true)));
      edit.value=original.value;
    }
    adjustVisible();
  }
  for(const id of params){
    const original=$(id);
    if(!original||!panel.contains(original))continue;
    const edit=original.cloneNode(false);
    edit.removeAttribute('id');
    edit.removeAttribute('name');
    const label=document.createElement('label');
    label.textContent=original.parentElement.querySelector('span')?.textContent||original.parentElement.firstChild?.textContent?.trim()||id;
    label.append(edit);
    copies.push([original,edit]);
    fields.append(label);
  }
  const action=document.createElement('button');
  action.type='button';
  action.className='secondary';
  action.textContent=copies.length?lng('应用参数并重新分析','Apply and rerun'):lng('查看分析与参数','Analysis parameters');
  if(view==='genetics')action.textContent=lng('带入参数并核对数据','Review inputs with these settings');
  action.onclick=()=>{
    if(copies.some(([,edit])=>!edit.parentElement.hidden&&!edit.reportValidity()))return;
    if($('demo').disabled)return;
    for(const [original,edit] of copies){
      if(edit.parentElement.hidden)continue;
      original.value=edit.value;
      if(original.id==='immuneMethod')updateImmuneMethod();
      if(original.id==='mlMode')updateGenePrompt();
    }
    selectView(view);
    if(panel.tagName==='DETAILS')panel.open=true;
    panel.scrollIntoView({block:'start'});
    const form=submission();
    if(view==='genetics'){
      for(let node=form;node&&node!==panel;node=node.parentElement){
        if(node.tagName==='DETAILS')node.open=true;
      }
      form.scrollIntoView({block:'start'});
    }else if(copies.length)form.requestSubmit();
  };
  if(copies.length){
    populate();
    fields.onchange=adjustVisible;
    body.parentElement.addEventListener('toggle',()=>{if(body.parentElement?.open)populate();});
  }
  fields.append(action);
  body.append(fields);
}

let galleryItems=[];
let selectedFigure='';
const galleryDownload=document.querySelector('[data-plot="rpFigureImage"]').nextElementSibling;
function copyFigure(target,source,side=source.width){
  target.width=side;
  target.height=Math.round(side*source.height/source.width);
  const ctx=target.getContext('2d');
  ctx.imageSmoothingQuality='high';
  ctx.drawImage(source,0,0,target.width,target.height);
  if(side===source.width)copyScene(target,source);
}
function refreshFigurePixels(canvas){
  if($('galleryView').hidden)return;
  for(const item of galleryItems){
    if(item.canvas!==canvas||(item.ora&&item.ora!==state.ora))continue;
    copyFigure(item.thumbnail,canvas,300);
    if(item.name===selectedFigure){
      copyFigure($('rpFigureImage'),canvas);
      clearDownload(galleryDownload);
    }
  }
}

function showFigure(item,scroll){
  selectedFigure=item.name;
  for(const row of galleryItems)row.button.setAttribute('aria-pressed',String(item===row));
  const {canvas,title,ora}=item;
  if(ora&&ora!==state.ora){
    $('oraHistory').value=ora.key;
    selectOra(ora.key);
  }
  $('figureName').textContent=title;
  $('rpFigureImage').setAttribute('aria-label',title);
  $('rpFigureImage').dataset.exportName=canvas.dataset.exportName||item.name.replace(/[^A-Za-z0-9._-]/g,'-');
  copyFigure($('rpFigureImage'),canvas);
  clearDownload(galleryDownload);
  const panel=createPlotTools(canvas,canvas.id||canvas.dataset.figureKey);
  panel.open=true;
  $('rpGallery').querySelector('.plot-tools')?.remove();
  $('rpGallery').append(panel);
  if(scroll)$('figureFocus').scrollIntoView({block:'start'});
}

function renderFigureGallery(){
  galleryItems=availableFigures();
  if(!galleryItems.length){
    selectView('charts');
    return;
  }
  $('galleryTitle').textContent=lng('全部图表','All figures')+' · '+galleryItems.length;
  $('backToGrid').textContent=lng('返回总览 ↑','Overview ↑');
  const archive=$('galleryArchive');
  const energy=$('galleryEnergy');
  const dialog=document.querySelector('#toxResult .dock-energy-popup');
  energy.hidden=!dialog||!galleryItems.some(item=>item.name==='tox-dock-scores');
  energy.textContent=lng('结合能三线表','Energy table');
  energy.onclick=()=>document.querySelector('#toxResult .dock-energy-popup')?.showModal();
  archive.hidden=!state.planExport;
  syncArchiveAction();
  archive.onclick=()=>{
    const link=$('researchDownload').querySelector('a');
    if(link)link.click();
    else $('researchRunStatus').scrollIntoView({block:'center'});
  };
  const grid=$('figureGrid');
  grid.replaceChildren();
  let scratch;
  for(const item of galleryItems){
    const button=item.button=document.createElement('button');
    button.type='button';
    const thumbnail=item.thumbnail=document.createElement('canvas');
    thumbnail.setAttribute('aria-hidden','true');
    let source=item.canvas;
    if(item.ora&&item.ora!==state.ora){
      if(!scratch){
        scratch=document.createElement('canvas');
        scratch.width=scratch.height=1440;
      }
      drawOra(item.ora,scratch,item.ora.alpha);
      source=scratch;
    }
    copyFigure(thumbnail,source,300);
    const caption=document.createElement('span');
    caption.textContent=item.title;
    button.title=item.title;
    if(state.planExport&&item.source==='manual'){
      const tag=document.createElement('small');
      tag.textContent=lng('单项分析','Standalone');
      button.append(tag);
    }
    button.append(thumbnail,caption);
    button.onclick=()=>showFigure(item,true);
    grid.append(button);
  }
  showFigure(galleryItems.find(item=>item.name===selectedFigure)||galleryItems[0],false);
}

const planShortcuts=document.createElement('div');
planShortcuts.id='planShortcuts';
$('outputNav').append(planShortcuts);
function showPlanShortcuts(view){
  const shortcuts={
    network:['WGCNA-power','WGCNA-networkTree','WGCNA-networkHeat','WGCNA-networkTrait'],
    ppi:['STRING-PPI','Hub-UpSet','Hub-expression','bootstrap','DGIdb'],tf:['TRRUST-network','TF-activity'],gsea:['GSEA'],gsva:['GSVA-permutation','GSVA-phenotype'],prediction:['CV-weights','CV-ROC','CV-calibration','CV-DCA'],
    genetics:['MR-forest'],immune:['immune-differences','immune-heat','immune-boxes','estimate','immune-correlations']
  };
  planShortcuts.replaceChildren();
  const items=state.planExport?.previews.filter(row=>
    shortcuts[view]?.includes(row.name)||(view==='gsea'&&row.name.startsWith('GSEA-'))) || [];
  planShortcuts.hidden=!items.length;
  if(!items.length)return;
  const title=document.createElement('span');
  title.textContent=lng('方案已出图','Plan results');
  planShortcuts.append(title);
  for(const {name,canvas} of items){
    const button=document.createElement('button');
    button.type='button';
    button.className='secondary';
    button.textContent=canvas.dataset.gseaTitle||(figureNames[name]?lng(...figureNames[name]):name);
    button.onclick=()=>{
      selectedFigure=name;
      selectView('gallery');
      $('figureFocus').scrollIntoView({block:'start'});
    };
    planShortcuts.append(button);
  }
}

function syncFigureIndex(){
  showPlanShortcuts($('outputNav').querySelector('[data-view][aria-pressed=true]')?.dataset.view);
  const entries=availableFigures();
  $('allFigures').hidden=!entries.length;
  $('allFigures').textContent=lng('全部图表','All figures')+' · '+entries.length;
  if(!$('galleryView').hidden&&entries.length){
    renderFigureGallery();
  }else{
    if(!$('galleryView').hidden)selectView('charts');
    galleryItems=[];
    $('figureGrid').replaceChildren();
    $('rpGallery').querySelector('.plot-tools')?.remove();
    $('rpFigureImage').width=1;
    clearDownload(galleryDownload);
  }
}

function syncArchiveAction(){
  const ready=!!$('researchDownload').querySelector('a');
  $('galleryArchive').textContent=ready?lng('下载方案图表与手稿','Download plan & draft'):lng('查看打包进度','Packaging status');
}
new MutationObserver(syncArchiveAction).observe($('researchDownload'),{childList:true});
installPlotEditors();
$('backToGrid').onclick=()=>$('galleryTitle').scrollIntoView({block:'start'});
$('language').addEventListener('click',syncFigureIndex);
document.addEventListener('workbenchdatachange',()=>{selectedFigure='';});
document.addEventListener('figureschanged',()=>queueMicrotask(syncFigureIndex));
const figureIndexWatcher=new MutationObserver(syncFigureIndex);
for(const node of document.querySelectorAll(resultContainers+',#resultBody,#oraBody,#deletionEnrichment,#networkTraitPanel,#networkHeatPanel,#mrScatterBox,#mrFunnelBox,#mrLeaveOneOutBox')){
  figureIndexWatcher.observe(node,{attributes:true,attributeFilter:['hidden']});
}
syncFigureIndex();
