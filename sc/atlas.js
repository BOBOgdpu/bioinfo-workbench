'use strict';
const el=id=>document.getElementById(id);
const fmt=x=>Number(x).toLocaleString('en-US');
const valid=x=>x!==''&&x!==null&&Number.isFinite(Number(x));
const hit=r=>valid(r.padj)&&Number(r.padj)<.05;
const pval=x=>!valid(x)?'—':+x===0?'<1e−300':+x<.001?Number(x).toExponential(2):String(+Number(x).toPrecision(3));
const unique=values=>[...new Set(values)];
const plans=['','标准差异发现','调控机制深挖','临床转化探索'];
const tables={cellmarker_matches:'CellMarker 2024 · 候选与证据',sampleMarkers:'样本平均表达',
  lineage_panel:'作者注释 · 谱系标记复核',
  composition_tests:'细胞比例检验',de_audit:'差异检验覆盖',de:'伪批量差异',markers:'簇标记基因',annotation:'注释复核',marker_expression:'标记表达',
  qc:'各样本质控',cells:'细胞与坐标',composition:'每个样本的组成',trajectory:'轨迹坐标',beam:'分支基因',cytotrace:'分化潜能',
  module_traits:'模块与性状',modules:'模块成员',hub_genes:'模块枢纽',module_preservation:'模块保守性',low_preservation_hubs:'低保守模块枢纽',
  module_GO:'模块 GO',module_KEGG:'模块 KEGG',regulon_tests:'调控子活性',branch_overlap:'分支与模块',regulatory_axes:'候选调控轴',
  cellchat:'细胞通讯',communication_overlap:'通讯候选交集',candidate_evidence:'候选基因核对',gene_switches:'状态转换基因',switch_clinical:'临床相关性',
  annotation_status:'注释日志',run_status:'计算记录',advanced_status:'轨迹与网络日志',regulation_status:'调控分析日志',clinical_status:'临床模块日志'
};
const figureNames={pca:'主成分分析',
  soft_power_all:'联合网络软阈值',soft_power_comparison:'比较组软阈值',soft_power_reference:'参照组软阈值',
  feature:'标记分布',umap:'UMAP',composition:'细胞组成',de:'伪批量差异',marker_expression:'标记基因',trajectory:'轨迹',trajectory_group:'DDRTree 分支',
  trajectory_time:'拟时序',trajectory_genes:'动态基因',beam:'分支检验',cytotrace:'分化潜能',module_traits:'模块关联',module_preservation:'模块保守性',
  module_GO:'模块 GO',module_KEGG:'模块 KEGG',cellchat:'细胞通讯',regulon_network:'调控网络',regulon_heatmap:'调控子活性',
  regulon_umap:'调控子 UMAP',gene_switches:'状态开关',infercnv:'染色体表达趋势'
};
const plotNames={pca:'Principal component analysis',feature:'Marker expression',umap:'Single-cell map',composition:'Cell-type composition by sample',de:'Pseudobulk differential expression',
  marker_expression:'Cluster marker expression',trajectory:'Monocle 2 · DDRTree'};
let plan=1, study, active='umap', activeRows=[], page=0, generation=0;
function saveFile(blob,name){
  const link=document.createElement('a');
  link.href=URL.createObjectURL(blob);link.download=name;
  document.body.append(link);link.click();link.remove();
  setTimeout(()=>URL.revokeObjectURL(link.href),60000);
}
function tsv(text){
  const lines=text.replace(/^\uFEFF/,'').trimEnd().split(/\r?\n/);
  const names=lines.shift().split('\t');
  return lines.filter(Boolean).map(line=>{
    const row=Object.create(null), values=line.split('\t');
    names.forEach((key,i)=>row[key]=values[i]??'');
    return row;
  });
}
function toTSV(rows){
  if(!rows.length)return '';
  const keys=Object.keys(rows[0]);
  return [keys.join('\t'),...rows.map(r=>keys.map(k=>r[k]??'').join('\t'))].join('\n')+'\n';
}
function selectList(node,options,value){
  node.replaceChildren(...options.map(([id,text])=>new Option(text,id)));
  if(options.some(([id])=>id===value))node.value=value;
}
async function readArchive(input){
  const zip=await JSZip.loadAsync(input,{checkCRC32:true});
  const data={};
  for(const [name,file] of Object.entries(zip.files)){
    if(!/^[a-zA-Z0-9_-]+\.(tsv|json|png|pdf|graphml)$/.test(name))continue;
    if(name.endsWith('.tsv'))data[name.slice(0,-4)]=tsv(await file.async('string'));
  }
  async function json(name){return zip.file(name)?JSON.parse(await zip.file(name).async('string')):{}}
  return {data,zip,core:await json('core.json'),config:await json('config.json'),markerMap:await json('marker_map.json'),source:await json('source.json')};
}
async function exampleZip(name){
  const response=await fetch('sc/example/'+name+'.zip');
  if(!response.ok)throw Error('示例文件 '+name+' 暂时无法读取。');
  return readArchive(await response.arrayBuffer());
}
async function loadStudy(file){
  const ticket=++generation;
  el('status').textContent=file?'正在核对结果包…':'正在载入 GSE96583 的实测结果…';
  el('summaryCard').hidden=el('workspace').hidden=true;
  try{
    let next;
    if(file){
      next=await readArchive(file);
      if(next.config.online&&next.zip.file('online.json')){
        const meta=JSON.parse(await next.zip.file('online.json').async('string'));
        if(ticket!==generation)return;
        presentOnline({...next.data,meta,matches:next.data.cellmarker_matches},next.config.name);
        setPlan(+next.config.plan);return;
      }
    }
    else{
      const [base,extra,...sets]=await Promise.all(['core','shared','plan1','plan2','plan3'].map(exampleZip));
      const response=await fetch('sc/pbmc.tsv?v=1');
      if(!response.ok)throw Error('无法载入作者标签复核数据');
      const panel=await response.text();
      extra.data.lineage_panel=tsv(panel);
      try{
        const matches=await cellReference.match(base.data.markers||extra.data.markers,'Blood','Human');
        extra.data.cellmarker_matches=matches;
        base.zip.file('cellmarker_matches.tsv',toTSV(matches));
        for(const row of base.data.annotation||extra.data.annotation||[]){
          row.CellMarker=matches.find(m=>m.cluster===row.cluster)?.candidate||'Unresolved';
        }
        base.zip.file('annotation.tsv',toTSV(base.data.annotation||extra.data.annotation||[]));
      }catch(e){console.warn(e)}
      base.zip.file('lineage_panel.tsv',panel);
      for(const [name,entry] of Object.entries(extra.zip.files))base.zip.files[name]=entry;
      next={...base,markerMap:extra.markerMap,baseData:{...base.data,...extra.data},baseFiles:{...base.zip.files},sets,config:{name:'GSE96583',focus:'CD14+ Monocytes',example:true},demo:true};
    }
    if(ticket!==generation)return;
    const d=next.data,c=next.core;
    if(!d.cells?.length||!d.de_audit||!d.composition_tests||!d.composition?.length||!d.qc||!c.reference||
       d.cells.length!==c.cells||!d.cells.every(r=>valid(r.UMAP1)&&valid(r.UMAP2)&&r.cell_type&&r.cluster&&[c.reference,c.comparison].includes(r.group)))throw Error('请打开完整的 results.zip，核对细胞表、分组和坐标。');
    if(file&&![1,2,3].includes(+next.config.plan))throw Error('未找到有效的单细胞方案编号。');
    study=next;
    el('status').textContent='';
    el('summaryCard').hidden=el('workspace').hidden=false;
    setPlan(file?+next.config.plan:1);
  }catch(e){
    if(ticket!==generation)return;
    el('status').textContent='载入失败。'+e.message;
    el('demo').hidden=false;
    if(study)el('summaryCard').hidden=el('workspace').hidden=false;
  }
}
function getRows(key){return study.data[key]||[]}
function filename(){return String(study.config.name||'scRNA').replace(/[^\p{L}\d._-]/gu,'_')+'_plan'+plan}
function setPlan(id){
  if(!study)return;
  plan=id;
  if(study.online)onlinePlan(id);
  if(study.demo){
    const subset=study.sets[id-1];
    study.data={...study.baseData,...subset.data};
    study.zip.files=Object.assign(Object.create(null),study.baseFiles,subset.zip.files);
  }
  const {core:c,config,source,demo}=study;
  const d=study.data;
  el('demo').hidden=!!demo;
  document.querySelectorAll('[data-plan]').forEach(button=>{
    button.setAttribute('aria-pressed',String(+button.dataset.plan===plan));
    button.querySelector('span').textContent=study.online?liveTitles[+button.dataset.plan]+' · 快速版':originalPlanText[button.dataset.plan-1];
    button.disabled=!demo&&!study.online&&+button.dataset.plan!==plan;
    button.title=button.disabled?'请新建该方案的计算任务':'';
  });
  el('subtitle').textContent=study.online?'GEO 快速探索 · '+study.meta.tissue+' · '+c.comparison+' vs '+c.reference:demo?'公开示例 · 人外周血单个核细胞 · 对照与 IFN-β 刺激':'已载入独立计算结果 · 新建分析可更换方案';
  el('dataset').textContent=(config.name||'单细胞')+(demo?'  ·  预计算':'');
  el('counts').textContent=fmt(c.cells)+' 个细胞  ·  '+c.donors+' 名供者  ·  '+c.paired_donors+' 对  ·  '+c.clusters+' 个簇';
  el('source').replaceChildren();
  if(study.online){
    el('counts').textContent=c.cells+' 个细胞 · '+c.samples+' 个样本 · '+c.clusters+' 个簇';
    el('source').textContent='分组字段 '+study.meta.key+' · '+study.meta.file+'。作者逐细胞标签优先，? 表示标记表或 CellMarker 候选。';
  }
  if(source.doi==='10.1038/nbt.4042'){
    const a=document.createElement('a');
    a.href='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583';
    a.textContent='GSE96583 · 原始数据 ↗';a.target='_blank';a.rel='noopener';
    const paper=document.createElement('a');
    paper.href='https://doi.org/10.1038/nbt.4042';
    paper.target='_blank';paper.rel='noopener';paper.textContent='Kang 等原文 ↗';
    el('source').append(a,' · ',paper,document.createElement('br'),'细胞类型来自 GEO batch 2 逐细胞注释。','每组只有一个混合文库。刺激与文库效应无法完全区分。');
  }
  if(!c.mito_available)el('source').append(' 线粒体计数不可用，跳过该项过滤。');
  if(c.harmony_skipped)el('source').append(' 可用于跨组校正的批次或供者不足，未运行 Harmony。');
  if(c.cell_type==='cluster only')el('source').append(' 缺少可信注释，细胞身份用簇编号暂代。');
  if(c.cell_type==='provisional')el('source').append(' 参考库提供候选注释，请核对原文标记。');
  const focus=config.focus;
  const options=d.de_audit.filter(r=>r.status==='completed').map(r=>[r.cell_type,r.cell_type]);
  selectList(el('population'),options,focus);
  const images=Object.keys(study.zip.files).filter(n=>n.endsWith('.png')&&/^[\w-]+\.png$/.test(n)).map(n=>n.slice(0,-4));
  study.figures=['umap',...(d.lineage_panel?.length?['marker_expression']:[]),...(Object.keys(study.markerMap).length?['feature']:[]),'composition',...(d.de?.length?['de']:[]),...(!d.lineage_panel?.length&&d.marker_expression?.length?['marker_expression']:[]),
    ...(d.trajectory?.length?['trajectory']:[]),...images.filter(k=>!(k in plotNames))];
  if(study.online)study.figures=['pca','marker_expression','composition',...(d[liveKeys[id]].length?[liveKeys[id]]:[])];
  const starting=study.online?'pca':plan===2?'module_preservation':plan===3?'module_traits':'umap';
  const first=study.figures.includes(starting)?starting:plan===2&&images.includes('cellchat')?'cellchat':'umap';
  el('tabs').replaceChildren(...study.figures.map(key=>{
    const button=document.createElement('button');
    button.dataset.key=key;button.textContent=figureNames[key]||key;
    button.onclick=()=>showPlot(key);return button;
  }));
  const keys=unique([...Object.keys(tables),...Object.keys(d)]).filter(k=>d[k]?.length);
  selectList(el('whichTable'),keys.map(k=>[k,tables[k]||k]));
  describe();
  showPlot(first);
}
function describe(){
  const {data:d}=study;
  if(study.online){
    const sections=onlineArticle(true);
    el('analysisTitle').textContent=liveTitles[plan]+' · 快速版';
    el('story').replaceChildren(...[1,3,4].map(i=>{const p=document.createElement('p');p.textContent=sections[i][1];return p}));
    el('coverage').textContent=liveDetails[plan]+' 详见 CellMarker 候选与证据表。';
    return;
  }
  const {zh}=findings();
  el('analysisTitle').textContent=plans[plan];
  el('story').replaceChildren(...zh.map(s=>{const p=document.createElement('p');p.textContent=s;return p}));
  const steps=[['簇标记','markers'],['SingleR 核对','annotation'],['CellMarker 评分','cellmarker_matches'],
    ['Monocle 2 / BEAM','beam'],['CytoTRACE','cytotrace'],['hdWGCNA','modules'],['SCENIC / AUCell','aucell']];
  if(plan===2)steps.push(['模块保守性','module_preservation']);
  if(plan>=2)steps.push(['CellChat','cellchat']);
  if(plan===3)steps.push(['GeneSwitches','gene_switches'],['临床性状','module_traits'],['肿瘤 inferCNV','infercnv_cells']);
  const missing={cellmarker_matches:'需外部评分',aucell:'需调控数据库及环境',infercnv_cells:'需肿瘤与正常参考',gene_switches:'需起点及可用路径',module_traits:'缺临床变量'};
  el('coverage').replaceChildren(...steps.map(([name,key])=>{
    const row=document.createElement('div'), tag=document.createElement('span');
    let done=!!d[key]?.length;
    if(key==='module_traits')done=d[key]?.some(x=>x.trait==='clinical'&&valid(x.r));
    if(key==='annotation')done=d[key]?.some(x=>x.SingleR);
    tag.textContent=done?(key==='cellmarker_matches'?'已匹配':'已计算'):study.demo?(missing[key]||'无可用结果'):'未产生结果';
    if(!done)tag.className='missing';
    row.append(name,tag);return row;
  }));
}
function draw(canvas,key,color,group){
  const c=study.core;
  const title=plotNames[key]+(key==='de'?' · '+group:key==='trajectory'?' · '+study.config.focus:'');
  if(key==='marker_expression'&&getRows('lineage_panel').length){
    const subset=['CTRL','STIM'].includes(color)?color:'All';
    makePlot(canvas,key,'PBMC lineage markers  ·  '+(subset==='All'?'Both conditions':subset),
      {rows:getRows('lineage_panel').filter(r=>r.condition===subset)});
    return;
  }
  if(key==='feature'){
    const gene=Object.hasOwn(study.markerMap,color)?color:Object.keys(study.markerMap)[0];
    const [indices,levels]=study.markerMap[gene];
    const expression=new Float32Array(study.data.cells.length);
    indices.forEach((v,i)=>expression[v]=levels[i]);
    makePlot(canvas,'umap',title+' · '+gene,{color:'cell_type',expression,rows:study.data.cells});
    return;
  }
  makePlot(canvas,key,title,{color,group,rows:getRows(key==='umap'||key==='pca'?'cells':key),labels:[c.reference,c.comparison]});
}
let imageUrl, imageRequest=0;
async function showPlot(key){
  const token=++imageRequest;
  active=key;
  const d=study.data,c=study.core;
  const select=el('colorBy'), pop=el('population');
  const colorsBy=key==='marker_expression'&&d.lineage_panel?.length?
    [['All','全部细胞'],['CTRL','对照 · CTRL'],['STIM','刺激 · STIM']]:key==='feature'?Object.keys(study.markerMap).map(g=>[g,g]):(key==='umap'||key==='pca')?[['cell_type','按细胞类型'],['group','按组别'],['cluster','按簇'],['donor','按供者']]:
    key==='trajectory'?[['group','按组别'],['State','按状态']]:[];
  selectList(select,colorsBy);
  select.hidden=!colorsBy.length;pop.hidden=key!=='de';
  const img=el('image'), canvas=el('chart');
  canvas.hidden=!(key in plotNames);
  img.hidden=!canvas.hidden;
  el('plotTitle').textContent=figureNames[key]||key;
  canvas.setAttribute('aria-label',el('plotTitle').textContent);
  for(const tab of el('tabs').children){
    const selected=tab.dataset.key===key;
    tab.setAttribute('aria-pressed',String(selected));
    if(selected)el('tabs').scrollLeft=Math.max(0,tab.offsetLeft-el('tabs').firstChild.offsetLeft-el('tabs').clientWidth/2);
  }
  const descriptions={
    feature:'在同一 UMAP 上查看单基因表达。颜色表示 log1p 归一化计数。下拉菜单最多列出 60 个特征，优先使用上传的原文标记。',
    umap:'Scanpy · '+fmt(c.hvg)+' 个高变基因 · '+c.pcs+' 个主成分 · Leiden 分辨率 '+c.resolution+'。'+(c.harmonized!=='none'?'Harmony 校正 '+c.harmonized+'。':'')+
      (c.cell_type==='cluster only'?'当前仅有簇编号，细胞身份待确认。':c.cell_type==='provisional'?'数据库候选标签，需人工复核。':'保留逐细胞原始注释。'),
    composition:'每根柱代表一个样本。下表按供者汇总比较，差值为 '+c.comparison+' 减 '+c.reference+'，在细胞类型间进行 BH 校正。',
    de:'Higher 为表达升高，Lower 为降低，灰色未达阈值。水平线表示 BH 校正 P = 0.05，纵坐标上限为 300。每种细胞类型单独校正。',
    marker_expression:d.lineage_panel?.length?
      '按 Kang 等在 GEO 提交的细胞类型汇总。每类选取两个在 CTRL 和 STIM 中均有较高相对表达的候选标记。点面积表示检出率，颜色按每个基因在当前视图中的最高均值缩放。下表 target_vs_next 是目标细胞与其他类型最高均值之比。标记用于同队列复核，低检出率仍需留意。':
      '按 Leiden 簇展示，点面积表示检出率，颜色表示各基因相对其峰值的平均表达。优先显示原文标记，最多展示 38 个基因。',
    trajectory:'所选谱系 · '+study.config.focus+'。'+(d.trajectory?.[0]?.direction==='Unoriented DDRTree'?'未指定生物学起始状态，轨迹仅供比较分布。':'方向以输入起始状态为准。'),
    beam:'BEAM 检验分支依赖的表达变化。'+(getRows('advanced_status').some(r=>r.step==='BEAM design'&&r.status==='warning')?'分支的组别覆盖不均，表达变化可能反映组别差异。':'结果用于提出候选分支假设。'),
    cellchat:'同一配体与受体在两组的 CellChat 得分差。P 值来自组内置换，组间差值仅作描述。',
    module_traits:'元细胞在样本内构建。汇总至供者后检验模块与性状的关联。'
  };
  if(study.online)Object.assign(descriptions,{pca:'浏览器 PCA · 前 10 个主成分用于 K 均值聚类。',composition:'每个柱代表一个样本。',marker_expression:'簇内检出率与相对平均表达，每簇最多选两个正标记。',[liveKeys[plan]]:liveDetails[plan]});
  el('caption').textContent=descriptions[key]||'聚焦细胞类型 · '+study.config.focus+'。分析参数与检验条件见下方结果表和日志。';
  const target={pca:'cellmarker_matches',marker_expression:d.lineage_panel?.length?'lineage_panel':'marker_expression',feature:'marker_expression',umap:'annotation',composition:'composition_tests',trajectory_group:'trajectory',trajectory_time:'trajectory',trajectory_genes:'trajectory',de:'de',module_traits:plan===3&&d.candidate_evidence?.length?'candidate_evidence':'module_traits'}[key]||key;
  el('whichTable').value=d[target]?.length?target:'composition_tests';
  resetTable();
  if(!canvas.hidden){draw(canvas,key,select.value,pop.value);return}
  img.removeAttribute('src');
  const blob=await Paper.image(await study.zip.file(key+'.png').async('blob'));
  if(token!==imageRequest)return;
  if(imageUrl)URL.revokeObjectURL(imageUrl);
  imageUrl=URL.createObjectURL(new Blob([blob],{type:'image/png'}));img.src=imageUrl;
}
function resetTable(){
  el('filter').value=el('whichTable').value==='de'?el('population').value:'';
  filterRows();
}
function filterRows(){
  page=0;
  const term=el('filter').value.trim().toLowerCase();
  const rows=getRows(el('whichTable').value);
  const base=el('whichTable').value==='lineage_panel'&&active==='marker_expression'?rows.filter(r=>r.condition===el('colorBy').value):rows;
  activeRows=term?base.filter(r=>Object.values(r).some(x=>String(x).toLowerCase().includes(term))):base;
  renderTable();
}
function renderTable(){
  const view=document.createElement('table');
  const columns=Object.keys(activeRows[0]||{});
  const head=view.createTHead().insertRow();
  for(const key of columns){const th=document.createElement('th');th.textContent=key;head.append(th)}
  const body=view.createTBody();
  for(const row of activeRows.slice(page*10,page*10+10)){
    const tr=body.insertRow();
    for(const k of columns)tr.insertCell().textContent=/^p$|^padj$/.test(k)?pval(row[k]):row[k];
  }
  el('table').replaceChildren(view);
  el('table').scrollLeft=0;
  el('nrows').textContent=fmt(activeRows.length)+' 条 · 第 '+(page+1)+' / '+Math.max(1,Math.ceil(activeRows.length/10))+' 页';
  el('prev').disabled=!page;el('next').disabled=page*10+10>=activeRows.length;el('saveTable').disabled=!activeRows.length;
}
el('prev').onclick=()=>{page--;renderTable()};
el('next').onclick=()=>{page++;renderTable()};
el('filter').oninput=filterRows;
el('whichTable').onchange=resetTable;
el('saveTable').onclick=()=>saveFile(new Blob(['\uFEFF',toTSV(activeRows)],{type:'text/tab-separated-values'}),filename()+'_'+el('whichTable').value+'.tsv');
el('colorBy').onchange=el('population').onchange=()=>{
  draw(el('chart'),active,el('colorBy').value,el('population').value);
  if(active==='de'||active==='marker_expression')resetTable();
};
el('saveFig').onclick=()=>{
  const name=filename()+'_'+active+'.png';
  if(active in plotNames)el('chart').toBlob(blob=>saveFile(blob,name));
  else study.zip.file(active+'.png').async('blob').then(Paper.image).then(blob=>saveFile(blob,name));
};
el('import').onchange=e=>{const file=e.target.files[0];e.target.value='';if(file)loadStudy(file)};
el('demo').onclick=()=>loadStudy();
document.querySelectorAll('[data-plan]').forEach(button=>button.onclick=()=>setPlan(+button.dataset.plan));
window.addEventListener('paperchange',()=>{if(study)showPlot(active)});
window.addEventListener('DOMContentLoaded',()=>loadStudy());
