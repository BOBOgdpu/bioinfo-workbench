'use strict';
const el=id=>document.getElementById(id);
const fmt=x=>Number(x).toLocaleString('en-US');
const valid=x=>x!=null&&String(x).trim()!==''&&Number.isFinite(Number(x));
const hit=r=>valid(r.padj)&&Number(r.padj)<.05;
const pval=x=>!valid(x)?'—':+x===0?'<1e−300':+x<.001?Number(x).toExponential(2):String(+Number(x).toPrecision(3));
const unique=values=>[...new Set(values)];
const plans=['','标准差异发现','调控机制深挖','临床转化探索'];
const browserPlans=['','细胞组成与表达差异','标记基因共表达','组成与表达稳健性'];
const tables={pca:'主成分坐标',cellchat_status:'通讯分析日志',marker_evidence:'标记来源与支持度',cleanup:'双细胞筛查',cellchat_info:'通讯分析参数',metacell_settings_all:'联合网络参数',metacell_settings_reference:'参照组网络参数',metacell_settings_comparison:'比较组网络参数',cellmarker_matches:'CellMarker 2024 · 候选与证据',sampleMarkers:'样本平均表达',
  lineage_panel:'作者注释 · 谱系标记复核',
  composition_tests:'细胞比例检验',de_audit:'差异检验覆盖',de:'伪批量差异',markers:'簇标记基因',annotation:'注释复核',marker_expression:'标记表达',
  qc:'各样本质控',cells:'细胞与坐标',composition:'每个样本的组成',trajectory:'轨迹坐标',beam:'分支基因',cytotrace:'分化潜能',
  module_traits:'模块与性状',modules:'模块成员',hub_genes:'模块枢纽',module_preservation:'模块保守性',low_preservation_hubs:'低保守模块枢纽',
  module_GO:'模块 GO',module_KEGG:'模块 KEGG',regulon_tests:'调控子活性',branch_overlap:'分支与模块',regulatory_axes:'候选调控轴',
  cellchat:'细胞通讯',communication_overlap:'通讯候选交集',candidate_evidence:'候选基因核对',gene_switches:'状态转换基因',switch_clinical:'临床相关性',
  annotation_status:'注释日志',run_status:'计算记录',advanced_status:'轨迹与网络日志',regulation_status:'调控分析日志',clinical_status:'临床模块日志'
};
const figureNames={qc:'质控留存',pca:'主成分分析',
  soft_power_all:'联合网络软阈值',soft_power_comparison:'比较组软阈值',soft_power_reference:'参照组软阈值',
  feature:'标记分布',umap:'UMAP',composition:'细胞组成',de:'伪批量差异',marker_expression:'标记基因',trajectory:'轨迹',trajectory_group:'DDRTree 分支',
  trajectory_time:'拟时序',trajectory_genes:'动态基因',beam:'分支检验',cytotrace:'分化潜能',module_traits:'模块关联',module_preservation:'模块保守性',
  module_GO:'模块 GO',module_KEGG:'模块 KEGG',cellchat:'细胞通讯',regulon_network:'调控网络',regulon_heatmap:'调控子活性',
  regulon_umap:'调控子 UMAP',gene_switches:'状态开关',infercnv:'染色体表达趋势'
};
const plotNames={qc:'Cell retention after quality control',pca:'Principal component analysis',feature:'Marker expression',umap:'UMAP',composition:'Cell-type composition by sample',de:'Pseudobulk differential expression',
  marker_expression:'Cluster marker expression',trajectory:'Monocle 2 · DDRTree'};
// Keep display transformations separate from source tables and their adjusted P values.
const contrasts={
  composition_tests:['组成变化','Cell fraction change (percentage points)','composition_tests'],
  de_summary:['表达检验覆盖与差异','Expression tests and discoveries by population','de_audit'],
  browser_correlation:['标记共表达','Marker coexpression across samples (Pearson r)','coexpression'],
  browser_stability:['组成稳健性','Direction retained after leaving out one unit (%)','stability'],
  network_shift:['组间共表达变化','Within-population shifts in correlation (Δr)','network_shift'],
  expression_stability:['表达方向稳健性','Direction of expression change retained after omission (%)','expression_stability'],
  branch_counts:['分支与模块交集','Branch-associated genes by module','branch_overlap'],
  candidate_evidence:['候选基因复核','Candidate expression across cell populations (log₂ fold change)','candidate_evidence']
};
for(const [key,[name,title,table]] of Object.entries(contrasts)){
  figureNames[key]=name;
  plotNames[key]=title;
  if(!tables[table])tables[table]=name;
}
figureNames.spectral='谱嵌入';
plotNames.spectral='Neighborhood graph · spectral embedding';
figureNames.diversity=tables.diversity='细胞多样性';
tables.diversity_tests='多样性组间置换检验';
tables.author_markers='原文标记 · 检出情况';
tables.review='细胞注释 · 原文与 CellMarker 交叉复核';
tables.author_panel='原文标记 · 分群表达';
tables.marker_references='原文标记依据与链接';
figureNames.author_panel='原文标记复核';
plotNames.author_panel='Published lineage markers across clusters';
plotNames.diversity='Cell diversity across sampling units';
const enrichmentNames={module_GO:'Gene Ontology · biological processes',module_KEGG:'KEGG pathways'};
function expressionEffect(r){return browserStudy()?r.difference:r.log2FC}
function resultPanels(){
  const panels={};
  function add(key,rows){
    const eligible=rows.filter(r=>valid(r.value));
    if(eligible.length)panels[key]=eligible.sort((a,b)=>Math.abs(+b.value)-Math.abs(+a.value));
  }
  add('composition_tests',getRows('composition_tests').map(r=>({
    label:r.cell_type,value:valid(r.difference_pp)?+r.difference_pp:valid(r.delta)?100*r.delta:null,padj:r.padj
  })));
  const hits=new Map();
  for(const row of getRows('de')){
    if(!valid(row.padj)||!valid(expressionEffect(row)))continue;
    const total=hits.get(row.cell_type)||{label:row.cell_type,value:0,n:0,minP:1};
    total.n++;
    total.minP=Math.min(total.minP,+row.padj);
    if(hit(row))total.value++;
    hits.set(row.cell_type,total);
  }
  if(hits.size)panels.de_summary=[...hits.values()].sort((a,b)=>b.value-a.value||b.n-a.n);
  if(browserStudy()){
    if(plan===2)add('browser_correlation',getRows('coexpression').map(r=>({
      label:r.gene_a+' / '+r.gene_b,value:r.r,padj:r.padj
    })));
    if(plan===3)add('browser_stability',getRows('stability').filter(r=>valid(r.agreement)).map(r=>({
      label:r.cell_type,value:100*r.agreement
    })));
  }else if(plan===2){
    const counts=new Map();
    for(const row of getRows('branch_overlap')){
      if(!row.module||['grey','gray','NA'].includes(row.module)||!hit(row))continue;
      const label=[row.network,row.module].filter(Boolean).join(' · ');
      if(!counts.has(label))counts.set(label,new Set());
      counts.get(label).add(row.gene);
    }
    add('branch_counts',[...counts].map(([label,genes])=>({label,value:genes.size})));
  }else if(plan===3){
    add('candidate_evidence',getRows('candidate_evidence').filter(r=>valid(r.padj)).map(r=>({
      label:[r.gene,r.cell_type,r.role].filter(Boolean).join(' · '),value:r.log2FC,padj:r.padj
    })));
  }
  if(plan===2)add('network_shift',getRows('network_shift').map(r=>({
    label:r.cell_type+' · '+r.gene_a+' / '+r.gene_b,value:r.delta_r,reference:r.reference_r,comparison:r.test_r
  })));
  if(plan===3){
    const records=getRows('expression_stability').filter(r=>valid(r.padj)&&valid(r.agreement));
    if(records.length)panels.expression_stability=records.sort((a,b)=>a.padj-b.padj).map(r=>({
      label:r.cell_type+' · '+r.gene,value:100*r.agreement,padj:r.padj,n:r.n,difference:r.difference
    }));
  }
  return panels;
}
function hasCoordinates(rows,x,y){
  return rows?.length>0&&rows.every(r=>valid(r[x])&&valid(r[y]));
}
function browserStudy(){return study?.config?.engine==='browser'}
function expressionUnit(){
  return study.core.scale==='log'?'input log expression':study.core.scale==='normalized'?'log₂(1 + normalized expression)':'log₂(1 + CP10K)';
}
function planSteps(id){
  if(study?.online)return [['旧版结果包','按原始抽样范围展示 PCA、簇标记和细胞组成。'],[liveTitles[id],liveDetails[id]]];
  if(browserStudy())return [
    ...(study.multi?[['全部组别','联合聚类，按统计单位比较细胞比例和群内表达。按重复取样情况采用单因素或完整区组方差分析，再分别比较每个研究组与对照组。']]:[]),
    ['细胞质控与变换','按输入标度进行过滤与变换，记录各样本的细胞留存。'],
    ['降维、聚类与注释','随机化 PCA、近邻图、'+(study.embedding==='umap'?'UMAP 可视化和':'')+'谱聚类。优先保留作者注释，参考论文标记或 CellMarker 候选。'],
    ['两组细胞组成','按样本汇总细胞比例。比较两组均值并在各类细胞间校正多重检验。'],
    ['各细胞群内表达差异','对样本均值进行 Welch 或完整配对 t 检验。各细胞群内分别进行 BH 校正。'],
    [browserPlans[id],['','按样本计算 Shannon 多样性与检出类型数，双侧置换比较两组。','计算样本间标记基因的 Pearson 相关。每组至少 4 个合格单位时，比较同一细胞群内的相关变化。','逐一剔除供者或样本，检查细胞比例和每群前 10 个可检验基因的表达差异方向。'][id]]
  ];
  const steps=[
    ['质控与整合','基因数、总计数与线粒体比例。可选双细胞筛查、SoupX 和 Harmony 校正。'],
    ['聚类与身份复核','Scanpy 归一化、高变基因与 PCA，近邻图、UMAP 和 Leiden 聚类。作者注释优先，结合簇标记、CellMarker 和可用的 SingleR 参考。'],
    ['细胞组成与伪批量差异','按供者或样本比较细胞比例，分细胞群运行 PyDESeq2。配对设计保留完整配对。'],
    ['轨迹与分支','Monocle 2 / DDRTree、BEAM 分支检验及 CytoTRACE 分化潜能。'],
    ['共表达与富集','hdWGCNA 样本内元细胞、软阈值、模块与性状、枢纽基因及 GO / KEGG。']
  ];
  if(id===1)steps.splice(3,0,['细胞多样性','按样本计算 Shannon 多样性与检出类型数，使用双侧置换检验并在两个指标间作 BH 校正。']);
  if(id===2)steps.push(['分组建网与保守性','分别建网并双向比较 Zsummary，核对低保守模块枢纽与分支基因。']);
  if(id===3)steps.push(['临床性状与状态转换','临床变量可用时评估模块与性状。GeneSwitches 需要指定起点，肿瘤 inferCNV 需要基因坐标及正常参考。']);
  steps.push(['调控子活性','提供物种匹配的 TF、motif 和 cisTarget 资源后，运行 pySCENIC 共识推断与 AUCell。']);
  if(id>=2)steps.push(['细胞通讯与候选交集','CellChat 组内置换，比较两组分泌信号得分，核对候选配体、受体与调控因子。']);
  if(id===3)steps.push(['候选标志物复核','在相应细胞群的同队列伪批量结果中核对枢纽、转录因子、配体与受体。']);
  return steps;
}
function renderOutline(node,id){
  const title=document.createElement('h3');
  title.textContent=browserStudy()?browserPlans[id]:plans[id];
  const note=document.createElement('p');
  note.textContent=browserStudy()?'浏览器计算 · 以下分析以当前矩阵及样本信息为准。':
    study?.online?'此结果包采用旧版抽样流程。':'以下为方案设计。实际完成、缺少资源或未达检验条件的项目见「本次分析覆盖」。';
  const list=document.createElement('ol');
  for(const [name,details] of planSteps(id)){
    const row=document.createElement('li'),heading=document.createElement('strong'),text=document.createElement('span');
    heading.textContent=name;
    text.textContent=details;
    row.append(heading,text);
    list.append(row);
  }
  node.replaceChildren(...(node.id==='planPreview'?[title]:[]),note,list);
}
function initPlanPreview(){
  const preview=el('planPreview'),desktop=matchMedia('(min-width:991px) and (hover:hover)');
  let hovered,timer;
  function hide(){
    clearTimeout(timer);
    hovered?.removeAttribute('aria-describedby');
    preview.hidden=true;
    hovered=null;
  }
  function show(button){
    if(!desktop.matches)return;
    hide();
    hovered=button;
    renderOutline(preview,+button.dataset.plan);
    button.setAttribute('aria-describedby','planPreview');
    const box=button.getBoundingClientRect();
    preview.hidden=false;
    preview.scrollTop=0;
    preview.style.left=Math.min(window.innerWidth-preview.offsetWidth-12,box.right+14)+'px';
    preview.style.top=Math.max(12,Math.min(box.top,window.innerHeight-preview.offsetHeight-12))+'px';
  }
  function delayHide(event){
    if(event.currentTarget!==preview&&event.currentTarget!==hovered)return;
    clearTimeout(timer);
    timer=setTimeout(hide,180);
  }
  preview.addEventListener('mouseenter',()=>clearTimeout(timer));
  preview.addEventListener('mouseleave',delayHide);
  for(const button of document.querySelectorAll('[data-plan]')){
    button.onmouseenter=button.onfocus=()=>show(button);
    button.onmouseleave=button.onblur=delayHide;
    button.onclick=()=>{
      hide();
      if(button.getAttribute('aria-disabled')==='true'){
        renderOutline(el('outlineBody'),+button.dataset.plan);
        el('planOutline').open=true;
        el('planOutline').querySelector('summary').textContent=plans[+button.dataset.plan]+' · 当前结果包未包含此方案';
        return;
      }
      setPlan(+button.dataset.plan);
      if(!desktop.matches)el('planOutline').open=true;
    };
  }
  window.addEventListener('keydown',e=>{if(e.key==='Escape')hide()});
  window.addEventListener('scroll',()=>{
    if(!hovered)return;
    const box=hovered.getBoundingClientRect();
    if(box.bottom>0&&box.top<window.innerHeight&&(hovered.matches(':hover')||hovered===document.activeElement))show(hovered);
    else hide();
  },{passive:true});
  window.addEventListener('resize',hide);
  renderOutline(el('outlineBody'),plan);
}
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
async function loadStudy(file,accession='GSE96583'){
  currentRequest?.abort();
  currentRequest = new AbortController();
  if(!file)el('geoId').value=accession;
  const ticket=++generation;
  study=null;
  ++imageRequest;
  el('retryBrowser').hidden=el('demo').hidden=true;
  el('status').textContent=file?'正在核对结果包…':'正在载入 '+accession+'…';
  el('status').setAttribute('aria-busy','true');
  el('subtitle').textContent=file?'正在核对分组与坐标':accession+' · 单细胞分析';
  el('contrastControls').hidden=true;
  document.querySelectorAll('[data-study]').forEach(button=>button.setAttribute('aria-pressed','false'));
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
    else next=await loadCohort(accession,ticket,currentRequest.signal);
    if(ticket!==generation)return;
    const browser=next.config.engine==='browser';
    if(browser&&next.core.groups?.length>2)prepareGroups(next);
    const d=next.data,c=next.core;
    const levels=new Set(next.multi?c.groups:[c.reference,c.comparison]);
    const hasUmap=hasCoordinates(d.cells,'UMAP1','UMAP2');
    // Earlier browser archives only contain spectral coordinates.
    const legacy=file&&browser&&!c.umap&&!d.cells?.some(r=>'UMAP1' in r||'UMAP2' in r);
    if(!hasUmap&&!(legacy&&hasCoordinates(d.cells,'DC1','DC2'))){
      throw Error('UMAP 坐标不完整，请重新载入该队列计算。');
    }
    next.embedding=hasUmap?'umap':'spectral';
    if(browser){
      d.de_audit??=[];
      d.composition_tests??=[];
    }
    if(!d.de_audit||!d.composition_tests||!d.composition?.length||!d.qc||!c.reference||!c.comparison||
       d.cells.length!==+c.cells||!d.cells.every(r=>r.cell_type&&r.cluster!=null&&r.cluster!==''&&levels.has(r.group)))throw Error('请检查细胞表、分组、降维坐标与结果包是否完整。');
    if(file&&![1,2,3].includes(+next.config.plan))throw Error('未找到有效的单细胞方案编号。');
    study=next;
    study.imported=!!file;
    el('contrastControls').hidden=!study.multi;
    el('status').textContent='';
    el('summaryCard').hidden=el('workspace').hidden=false;
    setPlan(file?+next.config.plan:plan);
    document.querySelectorAll('[data-study]').forEach(button=>button.setAttribute('aria-pressed',String(!file&&button.dataset.study===accession)));
  }catch(e){
    if(ticket!==generation)return;
    const why=e instanceof TypeError&&/fetch/i.test(e.message)?'请检查网络连接、计算服务地址和允许的网页来源。':e.message;
    el('status').textContent='载入失败。'+why;
    el('retryBrowser').hidden=!!file||!useNode.checked;
    el('demo').hidden=false;
    study=null;
  }finally{
    if(ticket===generation)el('status').setAttribute('aria-busy','false');
  }
}
function getRows(key){return study.data[key]||[]}
function filename(){
  const suffix=study.multi?'_all_'+study.multi.selected.key:'';
  return String(study.config.name||'scRNA').replace(/[^\p{L}\d._-]/gu,'_')+suffix+'_plan'+plan;
}
function setPlan(id){
  plan=id;
  el('planOutline').querySelector('summary').textContent='查看所选方案的全部分析';
  renderOutline(el('outlineBody'),id);
  if(!study){
    document.querySelectorAll('[data-plan]').forEach(button=>button.setAttribute('aria-pressed',String(+button.dataset.plan===id)));
    return;
  }
  if(study.online)onlinePlan(id);
  if(study.demo){
    const subset=study.sets[id-1];
    study.data={...study.baseData,...subset.data};
    study.config=subset.config;
    study.zip.files=Object.assign(Object.create(null),study.baseFiles,subset.files);
  }
  if(id===1&&!study.online&&!study.multi&&typeof addDiversity==='function')addDiversity(study);
  const {core:c,config,source,demo}=study;
  const d=study.data;
  el('demo').hidden=!!demo;
  document.querySelectorAll('[data-plan]').forEach(button=>{
    button.setAttribute('aria-pressed',String(+button.dataset.plan===plan));
    const n=+button.dataset.plan;
    button.querySelector('strong').textContent=browserStudy()?browserPlans[n]:study.online?liveTitles[n]:plans[n];
    button.querySelector('span').textContent=study.online?liveTitles[n]+' · 旧版结果包':
      browserStudy()?['','细胞多样性、组成与细胞群内表达差异','标记共表达与群内相关变化','逐一剔除后的组成与表达稳健性'][n]:originalPlanText[n-1];
    button.setAttribute('aria-disabled',String(!demo&&!study.online&&!browserStudy()&&n!==plan));
  });
  el('subtitle').textContent=study.online?'GEO 快速探索 · '+study.meta.tissue+' · '+c.comparison+' vs '+c.reference:[config.tissue,c.comparison+' vs '+c.reference,config.focus?'重点谱系 · '+config.focus:''].filter(Boolean).join(' · ');
  const origin=study.imported?'导入结果包':study.cached?'已发布分析结果':browserStudy()?'浏览器计算':study.online?'旧版结果包':'计算服务结果';
  el('dataset').textContent=(config.name||'单细胞')+' · '+origin;
  el('counts').textContent=(source.cells?fmt(source.cells)+' → ':'')+fmt(c.cells)+' 个细胞  ·  '+c.donors+(sampleUnitsOnly()?' 个样本':' 名供者')+(c.paired_donors?'  ·  '+c.paired_donors+' 对':'')+'  ·  '+c.clusters+' 个簇';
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
  else if(/^GSE\d+$/.test(config.name)){
    const a=document.createElement('a');
    a.href='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+config.name;
    a.textContent=config.name+' · GEO 原始数据 ↗';a.target='_blank';a.rel='noopener';
    el('source').append(a);
    for(const id of source.pubmed_ids||[]){
      if(!/^\d+$/.test(id))continue;
      const link=document.createElement('a');
      link.href='https://pubmed.ncbi.nlm.nih.gov/'+id+'/';link.textContent='原文 · PMID '+id+' ↗';
      link.rel='noopener';link.target='_blank';
      el('source').append(' · ',link);
    }
    el('source').append(document.createElement('br'));
    if(source.donor_note&&!browserStudy())el('source').append('按 GSM 作为统计单位，供者独立性待核实。');
    if(source.count_kind==='rsem_expected')el('source').append('保留 RSEM 期望计数，按供者与细胞类型聚合后取整。');
  }
  if(browserStudy()){
    el('counts').textContent=fmt(c.cells)+' 个质控后细胞 · '+c.samples+' 个样本 · '+c.donors+' 个统计单位（'+browserUnit(true)+'）'+
      (+c.paired_donors?' · '+c.paired_donors+' 对':'')+' · '+c.clusters+' 个簇';
    if(study.multi){
      el('subtitle').textContent=[config.tissue,source.group,'全部 '+c.groups.length+' 组'].filter(Boolean).join(' · ');
      el('counts').textContent=fmt(c.cells)+' 个质控后细胞 · '+c.samples+' 个样本 · '+c.donors+' 个统计单位 · '+c.clusters+' 个簇';
    }
    el('source').append(inputSummary(true));
    if(valid(source.author_cells))el('source').append(fmt(source.author_cells)+' 个质控后细胞沿用作者原始标签。');
    if(source.selected_libraries)el('source').append('按本次比较选取 '+source.selected_libraries+' / '+source.total_libraries+' 份文库。');
    else if(source.file)el('source').append('矩阵来源：'+source.file+'。');
    if(source.label_file)el('source').append('作者注释表：'+source.label_file+'。');
    if(source.group)el('source').append('分组依据：'+source.group+'。');
    if(source.annotationSource)el('source').append('注释或映射依据：'+(source.annotationSourceZh||source.annotationSource)+'。');
    if(source.marker_source)el('source').append('作者标记来源：'+source.marker_source+'。');
    if(d.review?.length){
      const details=document.createElement('details'),summary=document.createElement('summary');
      summary.textContent='查看注释依据与原文链接';
      details.append(summary);
      for(const row of d.marker_references||[]){
        const p=document.createElement('p');
        p.textContent=row.note+' ';
        if(/^https:\/\//.test(row.url)){
          const link=document.createElement('a');
          link.href=row.url;link.target='_blank';link.rel='noopener noreferrer';
          link.textContent='查阅来源';
          p.append(link);
        }
        details.append(p);
      }
      el('source').append(details);
    }
    const unresolved=getRows('cells').filter(r=>r.annotation_source==='unresolved').length;
    if(unresolved)el('source').append(fmt(unresolved)+' 个细胞缺少充分注释证据，保留簇编号。');
    if(sampleUnitsOnly())el('source').append('统计单位为'+browserUnit(true)+'，供者独立性待核实。');
  }
  if(!c.mito_available&&!study.online)el('source').append(' 线粒体计数不可用，跳过该项过滤。');
  if(c.harmony_skipped)el('source').append(' 可用于跨组校正的批次或供者不足，未运行 Harmony。');
  if(c.cell_type==='cluster only')el('source').append(' 缺少可信注释，细胞身份用簇编号暂代。');
  if(c.cell_type==='provisional')el('source').append(' 参考库提供候选注释，请核对原文标记。');
  study.panels=resultPanels();
  const populations=study.panels.de_summary||[];
  const options=populations.map(({label})=>[label,label]);
  // Match the manuscript's lead hit. With no discoveries, prioritize test coverage.
  const leading=populations.filter(r=>r.value>0).sort((a,b)=>a.minP-b.minP)[0];
  const focus=study.selectedPopulation||config.focus||leading?.label||populations[0]?.label;
  selectList(el('population'),options,focus);
  const images=Object.keys(study.zip.files).filter(n=>n.endsWith('.png')&&/^[\w-]+\.png$/.test(n)).map(n=>n.slice(0,-4));
  for(const [key,title] of Object.entries(enrichmentNames)){
    if(getRows(key).some(r=>valid(r.padj)&&valid(r.overlap)&&r.term))plotNames[key]=title;
    else delete plotNames[key];
  }
  const order=Object.keys(figureNames);
  images.sort((a,b)=>(order.indexOf(a)+1||Infinity)-(order.indexOf(b)+1||Infinity));
  const coordinates=d.pca;
  const hasPCA=coordinates?.length===d.cells.length&&coordinates.every((r,i)=>r.cell===d.cells[i].cell&&valid(r.PC1)&&valid(r.PC2));
  const embedding=study.embedding;
  study.figures=[
    ...(study.multi?['group_means']:[]),
    ...(d.qc?.length&&d.qc.every(r=>valid(r.input)&&valid(r.retained))?['qc']:[]),
    ...(hasPCA?['pca']:[]),embedding,
    ...(browserStudy()&&embedding==='umap'&&hasCoordinates(d.cells,'DC1','DC2')?['spectral']:[]),
    ...(d.author_panel?.length?['author_panel']:[]),
    ...(d.lineage_panel?.length||d.marker_expression?.length?['marker_expression']:[]),
    ...(Object.keys(study.markerMap).length?['feature']:[]),'composition',
    ...(plan===1&&getRows('diversity').length?['diversity']:[]),
    ...Object.keys(study.panels),...(options.length?['de']:[]),
    ...(d.trajectory?.length&&!images.includes('trajectory_group')?['trajectory']:[]),
    ...images.filter(k=>!(k in plotNames)),...Object.keys(enrichmentNames).filter(k=>k in plotNames)
  ];
  if(study.online)study.figures=['pca','marker_expression','composition',...(d[liveKeys[id]].length?[liveKeys[id]]:[])];
  const starting=study.online?'pca':browserStudy()?embedding:
    plan===2?'module_preservation':plan===3&&study.panels.candidate_evidence?'candidate_evidence':plan===3?'module_traits':'umap';
  const first=study.figures.includes(starting)?starting:plan===2&&images.includes('cellchat')?'cellchat':embedding;
  el('tabs').replaceChildren(...study.figures.map(key=>{
    const button=document.createElement('button');
    button.dataset.key=key;button.textContent=browserStudy()&&key==='de'?'样本均值差异':figureNames[key]||key;
    button.onclick=()=>showPlot(key);return button;
  }));
  const specific={diversity:1,diversity_tests:1,coexpression:2,network_shift:2,stability:3,expression_stability:3};
  const overview=study.multi?['group_summary','contrasts','group_means','omnibus_composition','omnibus_de','omnibus_audit']:[];
  const keys=unique([...overview,...Object.keys(tables),...Object.keys(d)]).filter(k=>d[k]?.length&&(!specific[k]||plan===specific[k]));
  selectList(el('whichTable'),keys.map(k=>[k,browserStudy()&&k==='de'?'样本均值差异':tables[k]||k]));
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
  const zh=browserStudy()?browserNarrative(true).results:findings().zh;
  el('analysisTitle').textContent=browserStudy()?browserPlans[plan]:plans[plan];
  el('story').replaceChildren(...zh.map(s=>{const p=document.createElement('p');p.textContent=s;return p}));
  const steps=[['细胞质控','qc'],[study.embedding==='umap'?'UMAP 与聚类':'谱嵌入与聚类','cells'],['簇标记','markers'],['CellMarker 评分','marker_evidence'],['细胞组成','composition_tests']];
  if(study.multi)steps.push(['多组比例总体检验','omnibus_composition'],['多组表达总体检验','omnibus_de']);
  if(d.author_markers?.length)steps.splice(3,0,['原文标记复核','author_markers']);
  if(d.review?.length)steps.splice(5,0,['细胞身份交叉复核','review']);
  if(plan===1)steps.push(['细胞多样性','diversity'],['多样性检验','diversity_tests']);
  if(browserStudy()){
    steps.push(['注释来源复核','annotation'],['样本均值差异','de']);
    if(plan===2)steps.push(['样本标记共表达','coexpression'],['群内相关变化','network_shift']);
    if(plan===3)steps.push(['组成方向复核','stability'],['表达方向复核','expression_stability']);
  }else{
    steps.push(['SingleR 核对','annotation'],['伪批量差异','de'],['Monocle 2','trajectory'],['BEAM','beam'],['CytoTRACE','cytotrace'],
      ['hdWGCNA','modules'],['模块与分组','module_traits'],['模块 GO','module_GO'],['模块 KEGG','module_KEGG'],['SCENIC / AUCell','aucell']);
    if(plan===2)steps.push(['模块保守性','module_preservation'],['分支与模块交集','branch_overlap']);
    if(plan>=2)steps.push(['CellChat','cellchat']);
    if(plan===3)steps.push(['候选基因核对','candidate_evidence'],['GeneSwitches','gene_switches'],['临床性状','clinical_traits'],['肿瘤 inferCNV','infercnv_cells']);
  }
  const missing={marker_evidence:'无匹配参考',annotation:'缺匹配参考',beam:'无可用分支',module_preservation:'需两组可用网络',
    aucell:study.cached?'未进行共识推断':'未生成调控子',infercnv_cells:'需肿瘤与正常参考',gene_switches:'需起点及可用路径',clinical_traits:'缺临床变量',
    composition_tests:'仅描述组成',coexpression:'样本或标记不足',stability:'无可复核的对比',
    expression_stability:'未获得有效剔除',network_shift:'需每组 ≥4 个合格单位及有效标记',diversity_tests:'仅描述多样性'};
  el('coverage').replaceChildren(...steps.map(([name,key])=>{
    const row=document.createElement('div'), tag=document.createElement('span');
    let done=!!d[key]?.length;
    if(key==='clinical_traits')done=d.module_traits?.some(x=>x.trait==='clinical'&&valid(x.r));
    if(key==='module_traits')done=d[key]?.some(x=>x.trait==='group'&&valid(x.r));
    if(key==='composition_tests')done=d[key]?.some(x=>valid(x.padj));
    if(key.startsWith('omnibus_')){
      done=d[key]?.some(x=>valid(x.padj));
      if(!done)missing[key]='见总体检验记录';
    }
    if(key==='annotation'&&!browserStudy())done=d[key]?.some(x=>x.SingleR&&x.SingleR!=='NA');
    if(key==='stability'||key==='expression_stability')done=d[key]?.some(x=>valid(x.agreement));
    if(key==='diversity_tests')done=d[key]?.some(x=>valid(x.padj));
    if(key==='marker_evidence'){
      const evidence=d.marker_evidence?.length?d.marker_evidence:d.cellmarker_matches||[];
      done=evidence.some(x=>{const label=x.database_type??x.candidate??x.cell_type;return label&&!['Unresolved','NA'].includes(label)});
    }
    tag.textContent=done?(key==='marker_evidence'?'已匹配':'已计算'):(missing[key]||'无可用结果');
    if(key==='marker_evidence'&&d.review?.length){
      const refs=d.cellmarker_matches||[];
      if(refs.some(row=>row.status==='library unavailable'))tag.textContent='参考库加载失败';
      else if(!refs.some(row=>+row.sets>0))tag.textContent='无对应组织参考';
      else tag.textContent=refs.filter(row=>row.status==='candidate').length+' / '+refs.length+' 簇有候选';
    }
    const log=['advanced_status','cellchat_status','annotation_status','regulation_status','clinical_status'].flatMap(getRows);
    const failed=log.find(x=>x.status==='failed' && x.step?.toLowerCase().includes(name.split(' ')[0].toLowerCase()));
    if(failed){tag.textContent='计算失败，见日志';tag.title=failed.detail}
    if(key==='de'){
      const audits=getRows('de_audit');
      const tested=audits.filter(x=>x.status==='completed');
      if(audits.length)tag.textContent=tested.length+' / '+audits.length+' 类可检验';
      done=tested.length>0;
    }
    if(key==='candidate_evidence'&&done){
      const records=getRows(key);
      const n=records.filter(x=>valid(x.padj)).length;
      tag.textContent=n+' / '+records.length+' 项可核对';
      done=n>0;
    }
    if(!done||failed)tag.className='missing';
    row.append(name,tag);return row;
  }));
}
function draw(canvas,key,color,group){
  const c=study.core;
  const view={cell_type:'Cell type',group:'Group',cluster:'Cluster',donor:sampleUnitsOnly()?'Sample':'Donor'};
  const reviewed=study.source?.marker_rule;
  const level=study.source?.marker_level==='cluster'?'cluster':'cell population';
  const heading=key==='umap'?'UMAP · '+view[color]:
    reviewed&&key==='marker_expression'?'Specific markers by '+level:
    browserStudy()&&key==='de'?'Sample-level expression differences':plotNames[key];
  const title=heading+(key==='de'?' · '+group:key==='trajectory'?' · '+study.config.focus:'');
  if(key==='author_panel'){
    const panelTitle=study.source?.control_panel?'Published controls and state markers':
      reviewed?'Published markers by '+level:title;
    makePlot(canvas,'marker_expression',panelTitle,{rows:getRows('author_panel')});
    return;
  }
  if(key==='marker_expression'&&getRows('lineage_panel').length){
    const levels=unique(getRows('lineage_panel').map(row=>row.condition));
    const subset=levels.includes(color)?color:levels.includes('All')?'All':levels[0];
    makePlot(canvas,key,'Lineage markers  ·  '+(subset==='All'?'Both conditions':subset),
      {rows:getRows('lineage_panel').filter(r=>r.condition===subset)});
    return;
  }
  if(key==='feature'){
    const gene=Object.hasOwn(study.markerMap,color)?color:Object.keys(study.markerMap)[0];
    const [indices,levels]=study.markerMap[gene];
    const expression=new Float32Array(study.data.cells.length);
    indices.forEach((v,i)=>expression[v]=levels[i]);
    makePlot(canvas,study.embedding,(study.embedding==='umap'?'UMAP':'Spectral embedding')+' · '+gene,{color:'cell_type',expression,rows:study.data.cells});
    return;
  }
  const points=key==='pca'&&getRows('pca').length?getRows('pca').map((r,i)=>({...getRows('cells')[i],...r})):null;
  const rows=study.panels?.[key]||points||getRows(['umap','spectral','pca'].includes(key)?'cells':key);
  const all=study.multi&&['qc','composition','pca','umap','spectral','group_means'].includes(key);
  makePlot(canvas,key,title,{color,group,rows,labels:all?c.groups:[c.reference,c.comparison]});
}
function interpretPlot(){
  const target=el('interpretation');
  target.textContent='';
  const panel=study.panels?.[active];
  if(active==='group_means'){
    target.textContent=overallSummary(true);
  }else if(getRows('review').length&&['umap','marker_expression','author_panel'].includes(active)){
    const rows=getRows('review');
    const agreed=rows.filter(r=>r.comparison==='same label').length;
    const different=rows.filter(r=>r.comparison==='different label / review').length;
    const rare=rows.filter(r=>+r.cells<5).map(r=>r.population+' (n='+r.cells+')');
    const weak=rows.filter(r=>+r.cells>=5&&!r.markers).map(r=>r.population);
    const missing=rows.some(r=>r.comparison==='library unavailable');
    const note=study.source.marker_level==='cluster'?'只有一个细胞类型标签，图中比较其内部各簇。簇间差异不能验证细胞谱系。':
      missing?'CellMarker 加载失败，本次只有表达与作者证据。':
      '共 '+rows.length+' 群，CellMarker 候选与标签同名或同义 '+agreed+' 群，名称不同需核查 '+different+' 群。其余群见交叉复核表。';
    const details=[note];
    if(rare.length)details.push(rare.join('、')+' 少于 5 个细胞，仅展示表达，身份需另行核实。');
    if(weak.length)details.push(weak.join('、')+' 未筛出达标的特异标记。');
    if(active==='marker_expression'){
      const comparable=new Set(rows.filter(r=>+r.cells>=5).map(r=>String(r.population)));
      const frequent=getRows('marker_expression').filter(r=>r.target&&r.cell_type!==r.target&&comparable.has(String(r.cell_type))&&+r.pct>=.6);
      const shared=unique(frequent.map(r=>r.gene));
      if(shared.length)details.push(shared.join('、')+' 在其他至少含 5 个细胞的群中也有检出率达到 60% 的情况，需结合多个标记判断。');
    }
    if(rows.some(r=>String(r.population).endsWith('?')))details.push('问号表示推断候选。');
    details.push('逐群证据见下方结果表“细胞注释 · 原文与 CellMarker 交叉复核”。');
    target.textContent=details.join(' ');
  }else if(active==='author_panel'){
    const markers=getRows('author_markers');
    const support=getRows('cells').filter(r=>r.annotation_source==='author markers');
    target.textContent='原文中 '+markers.length+' 条标记记录有 '+markers.filter(r=>+r.detected_cells>0).length+' 条在本次数据中检出。'+
      fmt(support.length)+' 个缺少作者逐细胞标签的细胞采用原文标记候选。请结合各簇的其他标记核对。';
  }else if(active==='diversity')target.textContent=diversityText(true).result;
  else if(active==='network_shift'||active==='expression_stability'){
    target.textContent=specialResult(true,active);
  }else if(panel?.length){
    const first=panel[0];
    const evaluated=panel.filter(r=>valid(r.padj));
    const metric={composition_tests:'百分点',browser_correlation:'',browser_stability:'%',candidate_evidence:' log₂FC',
      branch_counts:' 个分支基因',de_summary:' / '+fmt(first.n)+' 个基因'};
    const wording=active==='browser_correlation'?'r = ':'';
    target.textContent=first.label+' · '+wording+Number((+first.value).toPrecision(3))+metric[active]+
      (evaluated.length?'。全部 '+fmt(evaluated.length)+' 项有效检验中，'+fmt(evaluated.filter(hit).length)+' 项达到 BH 校正 P < 0.05。':'。');
  }else if(active in enrichmentNames){
    const tested=getRows(active).filter(r=>valid(r.padj));
    if(tested.length)target.textContent=fmt(tested.filter(hit).length)+' / '+fmt(tested.length)+' 项有效富集检验达到各网络、模块及基因集库内 BH 校正 P < 0.05。图中按校正 P 展示前 9 项，灰色表示未达阈值。';
  }else if(active==='de'){
    const selected=el('population').value;
    const tests=getRows('de').filter(r=>r.cell_type===selected&&valid(r.padj)&&valid(expressionEffect(r)));
    const hits=tests.filter(hit);
    const top=hits.sort((a,b)=>a.padj-b.padj)[0];
    target.textContent=selected+' · '+fmt(tests.length)+' 个有效检验中，'+fmt(hits.length)+' 个达到 BH 校正 P < 0.05。'+
      (top?top.gene+' 在 '+study.core.comparison+' 组的表达'+(+expressionEffect(top)>0?'较高':'较低')+'。':'');
  }else if(active==='qc'){
    const input=getRows('qc').reduce((n,r)=>n+Number(r.input),0);
    if(input>0)target.textContent='质控后保留 '+fmt(study.core.cells)+' / '+fmt(input)+' 个细胞（'+(100*study.core.cells/input).toFixed(1)+'%）。';
  }
}
let imageUrl, imageRequest=0;
async function showPlot(key,selectedColor){
  const token=++imageRequest;
  active=key;
  const d=study.data,c=study.core;
  const select=el('colorBy'), pop=el('population');
  const colorsBy=key==='marker_expression'&&d.lineage_panel?.length?
    unique(d.lineage_panel.map(row=>row.condition)).map(g=>[g,g==='All'?'全部细胞':g]):
    key==='feature'?Object.keys(study.markerMap).map(g=>[g,g]):
    ['umap','spectral','pca'].includes(key)?[['cell_type','按细胞类型'],['group','按组别'],['cluster','按簇'],
      ...(key!=='pca'&&d.cells.every(r=>r.donor)?[['donor',sampleUnitsOnly()?'按样本':'按供者']]:[])]:
    key==='trajectory'?[['group','按组别'],['State','按状态']]:[];
  selectList(select,colorsBy,selectedColor);
  select.hidden=!colorsBy.length;pop.hidden=key!=='de';
  const img=el('image'), canvas=el('chart');
  canvas.hidden=!(key in plotNames);
  img.hidden=!canvas.hidden;
  el('plotTitle').textContent=browserStudy()&&key==='de'?'样本均值差异':figureNames[key]||key;
  canvas.setAttribute('aria-label',el('plotTitle').textContent);
  for(const tab of el('tabs').children){
    const selected=tab.dataset.key===key;
    tab.setAttribute('aria-pressed',String(selected));
    if(selected)el('tabs').scrollLeft=Math.max(0,tab.offsetLeft-el('tabs').firstChild.offsetLeft-el('tabs').clientWidth/2);
  }
  const descriptions={
    qc:'每列对应一个样本。色块按原始输入数计算，柱顶标注保留细胞数。样本量与双细胞筛查明细见表格。',
    pca:'质控后全部细胞的前两个主成分。展示 Harmony 校正前的 PCA 坐标，用于核对样本分布。',
    feature:'在同一 UMAP 上查看单基因表达。颜色表示 log1p 归一化计数。下拉菜单最多列出 60 个特征，优先使用上传的原文标记。',
    umap:'Scanpy · '+fmt(c.hvg)+' 个高变基因 · '+c.pcs+' 个主成分 · Leiden 分辨率 '+c.resolution+'。'+(c.harmonized!=='none'?'Harmony 校正 '+c.harmonized+'。':'')+
      (c.cell_type==='cluster only'?'当前仅有簇编号，细胞身份待确认。':c.cell_type==='provisional'?'数据库候选标签，需人工复核。':'保留逐细胞原始注释。'),
    composition:'每根柱代表一个样本。下表按供者汇总比较，差值为 '+c.comparison+' 减 '+c.reference+'，在细胞类型间进行 BH 校正。',
    de:'Higher 为表达升高，Lower 为降低，灰色未达阈值。水平线表示 BH 校正 P = 0.05，纵坐标上限为 300。每种细胞类型单独校正。',
    marker_expression:d.lineage_panel?.length?
      '按 Kang 等在 GEO 提交的细胞类型汇总。每类选取两个在 CTRL 和 STIM 中均有较高相对表达的候选标记。点面积表示检出率，颜色按每个基因在当前视图中的最高均值缩放。下表 target_vs_next 是目标细胞与其他类型最高均值之比。标记用于同队列复核，低检出率仍需留意。':
      '按 Leiden 簇展示，点面积表示检出率，颜色表示各基因相对其峰值的平均表达。优先显示原文标记，最多展示 60 个基因。',
    trajectory:'所选谱系 · '+study.config.focus+'。'+(d.trajectory?.[0]?.direction==='Unoriented DDRTree'?'未指定生物学起始状态，轨迹仅供比较分布。':'方向以输入起始状态为准。'),
    beam:'BEAM 检验分支依赖的表达变化。'+(getRows('beam').filter(r=>valid(r.padj)&&+r.padj<=1e-300).length>=20?'按 BH 校正 P 排列全部有效检验，−log₁₀ 值最高显示至 300。':'')+(getRows('advanced_status').some(r=>r.step==='BEAM design'&&r.status==='warning')?'分支的组别覆盖不均，表达变化可能反映组别差异。':'结果用于提出候选分支假设。'),
    cellchat:'同一配体与受体在两组的 CellChat 得分差。P 值来自组内置换，组间差值仅作描述。',
    module_traits:'元细胞在样本内构建。汇总至供者后检验模块与性状的关联。',
    cytotrace:'以 '+study.config.focus+' 为分析对象。分数越高表示预测的分化程度越低。轨迹方向仍需独立确定。',
    module_preservation:'分别以两组为参照，进行 100 次置换。Zsummary < 2 表示保守性证据较弱。',
    module_GO:'各模块按建网基因背景检验 GO 生物学过程，在同一模块和基因集库内进行 BH 校正。',
    module_KEGG:'各模块按建网基因背景检验 KEGG 通路，在同一模块和基因集库内进行 BH 校正。'
  };
  if(browserStudy())Object.assign(descriptions,{
    qc:inputSummary(true)+'柱形显示进入质控后的留存比例，按检出基因数'+(c.scale==='counts'&&c.mito_available?'和线粒体比例':'')+'过滤，排除作者标记的双细胞。',
    composition:'每根柱代表一个统计单位与条件的组合。差值为 '+c.comparison+' 减 '+c.reference+'，在细胞类型间进行 BH 校正。',
    umap:fmt(c.cells)+' 个质控后细胞 · '+c.pcs+' 个主成分'+
      (c.umap?' · '+c.umap.method+' '+c.umap.version+' · n_neighbors = '+c.umap.n_neighbors+' · min_dist = '+c.umap.min_dist:'')+
      '。各组共用同一套坐标，簇由近邻图谱聚类得到。',
    spectral:(study.embedding==='spectral'?'此旧结果包仅含谱嵌入。重新载入 GSE 可计算 UMAP。':'')+
      '高变基因经 PCA 和近邻构图后作谱嵌入。两轴用于展示局部邻域，方向不代表发育时间。',
    pca:'高变基因随机化 PCA 的前两个主成分。每点为一个细胞，可切换组别、细胞群或簇。',
    marker_expression:'按谱聚类结果汇总。点面积表示检出率，颜色按各基因在不同簇间的最高均值缩放。',
    author_panel:'原文每类标记按跨簇检出率极差选出最多两个基因，全图最多 30 个。点面积表示检出率，颜色按各基因峰值缩放。完整对应关系见原文标记表。',
    feature:(study.embedding==='umap'?'UMAP':'谱嵌入')+' 上的单基因表达，色标为 '+expressionUnit()+'。',
    de:'横坐标为两组样本平均表达之差（'+expressionUnit()+'），水平线表示 BH 校正 P = 0.05。灰色点未达阈值。',
    browser_correlation:'对不同样本的标记基因均值计算 Pearson 相关。按 |r| 展示至多 12 对。'+(+c.paired_donors?'存在配对，仅作描述。':'右侧为 BH 校正 P。'),
    browser_stability:'依次去掉一个供者或样本，计算细胞比例差与完整数据同向的百分比。最多展示 12 类细胞。'
  });
  Object.assign(descriptions,{
    diversity:'每点代表一个统计单位，横线为均值，细线连接配对单位。Shannon 指数采用自然对数，检出类型数只计比例大于零的群体。'+
      (getRows('diversity_tests').some(r=>valid(r.padj))?'组间双侧置换，两个指标间 BH 校正。':'重复数不足，仅作描述。'),
    network_shift:'同一细胞群内分别计算标记基因对的 Pearson 相关。Δr 为 '+c.comparison+' 减 '+c.reference+'，图示绝对变化最大的至多 12 对，仅作描述。',
    expression_stability:'各细胞群按原始分析的 BH 校正 P 纳入前 10 个可检验基因，逐一剔除统计单位后复核差异方向。图中按校正 P 展示至多 12 项。右侧 P 值属于原始表达检验。',
    composition_tests:'按绝对差展示至多 12 类细胞。差值为 '+c.comparison+' 减 '+c.reference+'，以百分点计。'+
      (study.panels?.composition_tests?.slice(0,12).some(r=>valid(r.padj))?'右侧为组间检验的 BH 校正 P。':'当前展示的差值仅作描述。'),
    de_summary:'每行显示有效检验数及其中达到 BH 校正 P < 0.05 的基因数。优先展示显著基因较多的细胞群，数量相同时按有效检验数排序，最多展示 12 类。',
    candidate_evidence:'按表达变化绝对值展示至多 12 条基因、细胞群和候选角色记录。右侧为对应伪批量检验的 BH 校正 P。',
    branch_counts:'在各网络和非灰色模块内，统计 BEAM 检验 BH 校正 P < 0.05 的不同基因。最多展示 12 项。'
  });
  if(study.source?.marker_rule){
    const dot='点面积表示检出率，颜色表示该基因相对峰值的平均表达。';
    descriptions.marker_expression='每群最多两个区分度较高的标记，优先使用原文基因，其次为同名 CellMarker 命中和本次筛选。'+dot;
    descriptions.author_panel=(study.source.control_panel?'原文质控与状态相关基因，仅作表达复核。':
      '每套原文标记按最高群内外表达均值差选取至多两个，完整记录见原文标记表。')+dot;
  }
  if(+c.paired_donors)descriptions.diversity+='仅显示完整配对。全部样本的组成见堆叠图。';
  if(browserStudy())descriptions.de+='默认展示含最低显著校正 P 的细胞群，无显著结果时展示有效检验最多的细胞群。可在上方切换。';
  if(!getRows('composition_tests').some(r=>valid(r.padj)))descriptions.composition='每根堆叠柱代表一个样本，仅展示细胞群的相对组成。';
  if(study.online)Object.assign(descriptions,{pca:'浏览器 PCA · 前 10 个主成分用于 K 均值聚类。',composition:'每个柱代表一个样本。',marker_expression:'簇内检出率与相对平均表达，每簇最多选两个正标记。',[liveKeys[plan]]:liveDetails[plan]});
  if(study.source?.donor_note&&!browserStudy())descriptions.composition=descriptions.composition.replace('按供者','按 GSM');
  el('caption').textContent=descriptions[key]||'聚焦细胞类型 · '+study.config.focus+'。分析参数与检验条件见下方结果表和日志。';
  if(key==='group_means')el('caption').textContent='按样本等权计算各组平均比例。右侧为总体检验的 BH 校正 P，横线表示无法检验。完整数据见下方各组平均细胞比例表。';
  else if(study.multi&&['diversity','de','de_summary','composition_tests','browser_correlation','network_shift','expression_stability','browser_stability'].includes(key)){
    el('caption').prepend(c.comparison+' vs '+c.reference+' · ');
  }
  if(study.source?.donor_note && key==='module_traits')el('caption').textContent='元细胞在样本内构建。按 GSM 汇总后检验模块与性状的关联，供者独立性待核实。';
  interpretPlot();
  const target=contrasts[key]?.[2]||{diversity:d.diversity_tests?.length?'diversity_tests':'diversity',spectral:d.annotation?.length?'annotation':'cells',pca:study.online?'cellmarker_matches':'pca',marker_expression:d.lineage_panel?.length?'lineage_panel':'marker_expression',feature:'marker_expression',umap:browserStudy()?'cells':'annotation',composition:'composition_tests',trajectory_group:'trajectory',trajectory_time:'trajectory',trajectory_genes:'trajectory'}[key]||key;
  el('whichTable').value=study.multi&&key==='composition'?'composition':d[target]?.length?target:d.composition_tests?.length?'composition_tests':'cells';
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
  const base=el('whichTable').value==='lineage_panel'&&active==='marker_expression'?rows.filter(r=>r.condition===el('colorBy').value):
    el('whichTable').value==='de'&&term===el('population').value.toLowerCase()?rows.filter(r=>r.cell_type===el('population').value):rows;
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
  if(active==='de')study.selectedPopulation=el('population').value;
  draw(el('chart'),active,el('colorBy').value,el('population').value);
  if(active==='de'||active==='marker_expression')resetTable();
  interpretPlot();
};
el('saveFig').onclick=()=>{
  const name=filename()+'_'+active+'.png';
  if(active in plotNames)el('chart').toBlob(blob=>saveFile(blob,name));
  else study.zip.file(active+'.png').async('blob').then(Paper.image).then(blob=>saveFile(blob,name));
};
el('import').onchange=e=>{const file=e.target.files[0];e.target.value='';if(file)loadStudy(file)};
el('demo').onclick=()=>loadStudy();
initPlanPreview();
window.addEventListener('paperchange',()=>{if(study)showPlot(active,el('colorBy').value)});
window.addEventListener('DOMContentLoaded',()=>{
  const params=new URLSearchParams(location.search);
  const studyId=params.get('gse')?.toUpperCase();
  if(['1','2','3'].includes(params.get('plan')))plan=Number(params.get('plan'));
  loadStudy(null,/^GSE[1-9]\d{2,8}$/.test(studyId)?studyId:'GSE96583');
});
