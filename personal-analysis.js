'use strict';

if(personalWorkspace){
  const specs={
    estimate:['ESTIMATE 基质/免疫评分','ESTIMATE',[],['tumor'],['immune','expression']],
    signatures:['免疫与基质评分','Immune signatures',['immQ'],['scoreMode','tech'],['immune','expression']],
    activity:['TF 活性推断','TF activity',['minTargets','tfQ'],['tfMode'],['tf','expression']],
    dgidb:['DGIdb 药物互作','DGIdb',[],['genes','drugFile'],['ppi','docking']],
    tide:[...optionalStudies.tide,['tideCut'],['tumor','cancer'],['immune','expression']],
    cmap:[...optionalStudies.cmap,['cmapN','cmapQ'],[],['dgidb','docking']],
    ceRNA:[...optionalStudies.ceRNA,['ceSources'],['genes'],['tf','expression']],
    consensus:[...optionalStudies.consensus,['clusterK','clusterReps','clusterGenes'],['scope'],['gsva','immune']],
    docking:['分子对接','Molecular docking',['dockCut'],['dockSpecies','dockTarget','dockDrug','valence','metalPdb','pocketCode','full','dockFile','dockSource'],['dgidb','expression']],
    association:['Hub–免疫关联','Hub–immune association',['rho','immP'],['genes','tumor','scale'],['immune','gsva']]
  };
  const direct=new Set(['docking','dgidb','ceRNA']);
  const prerequisite=document.createElement('section');
  prerequisite.id='personalPrerequisite';
  prerequisite.hidden=true;
  const need=document.createElement('strong'),prepare=document.createElement('button');
  prepare.type='button';
  prepare.id='personalPrepare';
  const contrast=document.createElement('div'),progress=document.createElement('p');
  contrast.className='settings';
  progress.setAttribute('role','status');
  progress.id='personalPrepareStatus';
  const controls=['reference','case','method','alpha','effect'].map(id=>{
    const label=document.createElement('label'),caption=document.createElement('span');
    const field=$(id).cloneNode(false);
    field.id='personal'+id[0].toUpperCase()+id.slice(1);
    field.disabled=false;field.required=true;
    label.append(caption,field);contrast.append(label);
    return field;
  });
  const [reference,comparison,method,alpha,effect]=controls;
  prerequisite.append(need,contrast,prepare,progress);
  $('outputNav').after(prerequisite);
  let preparing=false;
  const triggerFor=view=>{
    const buttons={qc:'qcRun',network:'networkForm',expression:'expressionForm',enrichment:'enrich',word:'word'};
    const host=view.startsWith('extra-')?$('personalExtraForm'):buttons[view]?$(buttons[view]):$(view+'Advanced');
    return host?.tagName==='BUTTON'?host:host?.querySelector('form button,button[type=submit],button');
  };
  function updateComparison(){
    const preferred=comparison.value||$('case').value;
    const choices=[...reference.options].filter(o=>o.value!==reference.value);
    comparison.replaceChildren(...choices.map(o=>new Option(o.text,o.value)));
    if(choices.some(o=>o.value===preferred))comparison.value=preferred;
  }
  function updateDefaults(){
    const fields=$('personalExtraFields');
    const tumorField=fields.querySelector('[name=tumor]');
    if(tumorField)tumorField.checked=isTumorComparison(comparison.value);
    const cancer=fields.querySelector('[name=cancer]');
    if(cancer)cancer.value=/melanoma/i.test(comparison.value)?'Melanoma':'Other';
  }
  function isTumorComparison(group){
    return Boolean(state.tcga&&group===tumor||state.bundledGeo&&group==='Primary melanoma');
  }
  reference.onchange=()=>{updateComparison();updateDefaults();};
  comparison.onchange=updateDefaults;
  method.onchange=()=>{
    const scale=method.value==='limma'?personalExpressionScale('limma'):'linear';
    const entry=$('personalExtraFields').querySelector('[name=scale]');
    if(entry)entry.value=scale;
    $('immuneScale').value=scale;
  };
  function showPrerequisite(view){
    if(preparing)return;
    const needsResult=['qc','expression','enrichment','network','word',...Object.keys(advancedNames)].includes(view)||
      view.startsWith('extra-')&&!direct.has(view.slice(6));
    prerequisite.hidden=!needsResult||!!state.result;
    const nested=Object.hasOwn(analysisTabs,view)&&!state.result;
    $('results').classList.toggle('personal-before-analysis',nested);
    for(const node of document.querySelectorAll('.personal-waiting-trigger'))node.classList.remove('personal-waiting-trigger');
    if(prerequisite.hidden)return;
    triggerFor(view)?.classList.add('personal-waiting-trigger');
    progress.textContent='';
    contrast.hidden=!state.matrix||$('reference').options.length<2;
    if(contrast.hidden){
      need.textContent=state.matrix?lng('请指定至少两组，每组至少两个样本。','Assign at least two samples to each of two groups.'):
        lng('本项分析需要表达矩阵和两组样本。','This analysis requires an expression matrix and two groups.');
      prepare.textContent=state.matrix?lng('填写样本分组','Assign groups'):lng('导入数据','Import data');
      return;
    }
    const labels=lng(['参照组','比较组','分析方法','FDR 阈值','最小 |log₂FC|'],['Reference','Comparison','Method','FDR cutoff','Minimum |log₂FC|']);
    controls.forEach((field,i)=>field.previousElementSibling.textContent=labels[i]);
    reference.replaceChildren(...[...$('reference').options].map(o=>new Option(o.text,o.value)));
    reference.value=$('reference').value;
    comparison.replaceChildren();
    updateComparison();
    method.replaceChildren(...[...$('method').options].map(o=>new Option(o.text,o.value)));
    method.value=$('method').value;
    alpha.value=$('alpha').value;effect.value=$('effect').value;
    for(const option of method.options){
      if(state.geoCounts)option.disabled=option.value==='limma';
      else if(state.tcga||state.bundledGeo||state.geoImport?.converted||state.geoImport?.kind==='log')option.disabled=option.value!=='limma';
    }
    const target=$('outputNav').querySelector('[data-view="'+view+'"]').textContent;
    need.textContent=state.source+lng(' · 先计算比较组相对参照组的差异，再用结果运行当前分析。',' · Compute differential expression relative to the reference, then run this analysis.');
    prepare.textContent=lng('确认分组并运行 ','Confirm and run ')+target;
    if(view==='prediction')progress.textContent=lng('请在下方输入预先指定的预测基因。留空时只准备比较数据。','Enter prespecified predictors below. With no predictors, only the comparison will be prepared.');
    if(view==='expression'||view==='deletion')progress.textContent=lng('在下方填写目标基因或特征 ID。留空时只准备比较数据。','Enter a gene or feature ID below. If blank, only the comparison will be prepared.');
    if(view==='pathwayScores')progress.textContent=lng('在下方选择要评分的 Hallmark 通路。','Choose a Hallmark pathway below.');
    if(view==='extra-association')progress.textContent=lng('可在下方指定基因。留空时按 BH 校正 P 值选择最多 5 个显著差异基因。','Optional genes can be supplied below. If blank, up to five significant DE genes are chosen by BH-adjusted P.');
    if(view==='enrichment')options('direction',['all','up','down'].map(key=>[key,directionLabel(key)]),$('direction').value);
  }
  document.addEventListener('submit',event=>{
    if(prerequisite.hidden||event.target!==triggerFor(currentView)?.form)return;
    event.preventDefault();
    event.stopPropagation();
    prepare.focus();
  },true);
  new MutationObserver(()=>{
    if(preparing&&$('runStatus').textContent)progress.textContent=$('runStatus').textContent;
  }).observe($('runStatus'),{childList:true});
  prepare.onclick=async()=>{
    if(preparing||$('demo').disabled)return;
    if(!state.matrix){
      (window.parent===window?document:window.parent.document).getElementById('data')?.scrollIntoView({block:'start'});
      return;
    }
    if(contrast.hidden){
      goToView('charts');$('sampleDetails').open=true;
      $('sampleDetails').scrollIntoView({block:'start'});return;
    }
    if(!controls.every(field=>field.reportValidity()))return;
    const view=currentView,trigger=triggerFor(view),matrix=state.matrix;
    // Independent gene-list analyses may have been completed before the first contrast.
    const overlap=state.overlap,overlapInfo=state.overlapInfo,overlapText=$('overlapResult').textContent;
    const previousSteps=flowSteps.slice();
    const requestedDirection=$('direction').value;
    if(view.startsWith('extra-'))remember();
    $('reference').value=reference.value;
    updateContrast();
    $('case').value=comparison.value;
    $('method').value=method.value;
    $('alpha').value=alpha.value;$('effect').value=effect.value;
    $('confirmGroups').checked=true;
    preparing=true;
    prepare.disabled=true;
    contrast.inert=$('outputNav').inert=true;
    if(trigger.form)trigger.form.inert=true;
    progress.textContent=lng('正在准备比较数据…','Preparing the contrast…');
    try{
      await action('run','runStatus',async()=>{
        try{await runDifferential();}
        catch(error){state.result=null;throw error;}
      });
    }finally{
      preparing=false;
      prepare.disabled=false;
      contrast.inert=$('outputNav').inert=false;
      if(trigger.form)trigger.form.inert=false;
    }
    if(state.matrix!==matrix)return;
    if(overlap){
      Object.assign(state,{overlap,overlapInfo});
      $('vennPanel').hidden=$('overlapDownload').hidden=false;
      message('overlapResult',overlapText);
    }
    if(previousSteps.length){flowSteps.unshift(...previousSteps);renderFlow();}
    if(!state.result){
      message('personalPrepareStatus',$('runStatus').textContent,true);
      return;
    }
    renderWordChoices();
    selectView(view);
    if(view==='enrichment'&&$('direction').value!==requestedDirection){
      message('oraStatus',lng('所选方向没有可匹配的差异基因。请核对阈值或选择其他方向。','No matched differential genes for this direction. Review thresholds or choose another direction.'),true);
      return;
    }
    const required={prediction:'mlGenes',deletion:'koGene',expression:'expressionGene',pathwayScores:'scorePathway'}[view];
    if(required&&!$(required).value.trim()){
      const field=$(required);
      field.required=true;field.focus();field.reportValidity();return;
    }
    trigger.click();
  };
  const panel=document.createElement('section');
  panel.id='personalAdditional';
  panel.hidden=true;
  panel.innerHTML='<h2 id="personalExtraTitle"></h2><p id="personalExtraIntro"></p><form id="personalExtraForm"><div class="personal-extra-controls" id="personalExtraFields"></div><button>运行分析 / Run</button></form><p id="personalExtraStatus" role="status"></p><div id="personalExtraResult" class="personal-extra-result"></div>';
  $('history').after(panel);
  const tabs=document.createElement('div');
  tabs.className='module-buttons personal-extra-tabs';
  const heading=document.createElement('span');
  heading.className='module-label';heading.textContent=lng('扩展分析','Additional analyses');
  const group=document.createElement('div');group.className='module-group';group.append(heading,tabs);
  $('moduleGroups').append(group);
  const results=state.personalReports=new Map(),settings=new Map(),statuses=new Map();
  let active='',busy=false,currentView='charts';
  for(const [key,[zh,en]] of Object.entries(specs)){
    const b=document.createElement('button');
    b.type='button';b.dataset.view='extra-'+key;b.textContent=lng(zh,en);tabs.append(b);
  }
  // Existing navigation owns normal module visibility; this handler extends it.
  const originalSelect=selectView;
  selectView=function(view){
    if(preparing)return;
    const key=view.startsWith('extra-')?view.slice(6):'';
    originalSelect(view);
    currentView=view;
    showPrerequisite(view);
    panel.hidden=!Object.hasOwn(specs,key);
    if(!panel.hidden){
      remember();
      active=key;
      renderForm();
      renderResult();
      message('personalExtraStatus',statuses.get(key)||'');
    }
  };
  function suggestedGenes(){
    const ranked=state.advancedReports.ppi?.rows?.slice(1,6).map(row=>row[0]);
    if(ranked?.length)return {genes:ranked,source:'STRING degree'};
    if(!state.result)return {genes:[],source:''};
    return {genes:rankedCandidates(advancedGenes(state.result),5).map(row=>row.gene),source:'DEG · BH'};
  }
  function extraHint(key){
    switch(key){
      case 'docking':return lng('输入受体和配体。小分子使用 Vina 共晶口袋对接，Cu⁺、Cu²⁺ 或 Zn²⁺ 使用金属配位搜索。','Enter a receptor and ligand. Small molecules use Vina. Cu+, Cu2+ and Zn2+ use a metal coordination search.');
      case 'ceRNA':return lng('输入人类基因符号即可查询共享 miRNA 的候选路径。已有差异结果时会核对 lncRNA 覆盖。','Enter human gene symbols to find shared miRNA paths. Expression results enable lncRNA coverage checks.');
      case 'dgidb':return lng('输入人类基因符号即可查询内置药物互作记录，也可用自己的 DGIdb 表。','Enter human gene symbols to query bundled drug interactions or supply a DGIdb table.');
      case 'association':return lng('自动获取 LM22 比例。勾选肿瘤时只分析比较组，并用 ESTIMATE 校正。至少需要 10 个独立样本。','LM22 fractions are obtained automatically. Tumor mode restricts analysis to comparison tumors and adjusts for ESTIMATE. At least 10 independent samples are required.');
      case 'tide':return lng('仅分析比较组的肿瘤样本，至少需要 5 份。','Requires at least five tumor samples in the comparison group.');
      case 'consensus':return lng('选择至少含 15 份样本的范围。','Select a scope with at least 15 samples.');
      case 'activity':return lng('按调控数据库中有方向的靶基因估计全局转录因子活性差异。','Compare global TF activity inferred from signed target sets.');
      case 'estimate':return lng('比较基质、免疫和综合评分。至少需要 5,000 个共有基因。','Compare stromal, immune and combined scores. At least 5,000 shared genes are required.');
      case 'cmap':return lng('用上调与下调基因查询 LINCS，筛选表达变化方向相反的化合物。','Screen LINCS signatures for compounds that reverse the upregulated and downregulated gene sets.');
      default:return lng('比较两组免疫和基质细胞标志物的富集程度。','Compare immune and stromal marker enrichment between groups.');
    }
  }
  function remember(){
    if(!active)return;
    const saved={};
    for(const input of $('personalExtraFields').querySelectorAll('input,select')){
      saved[input.name]=input.type==='checkbox'?input.checked:input.type==='file'?input.files[0]:input.value;
    }
    settings.set(active,saved);
  }
  function renderForm(){
    const [zh,en,cuts,fields]=specs[active],box=$('personalExtraFields'),saved=settings.get(active)||{};
    $('personalExtraTitle').textContent=lng(zh,en);
    $('personalExtraIntro').textContent=extraHint(active);
    const comparison=state.result?.test||$('case').value;
    const knownTumor=isTumorComparison(comparison);
    box.replaceChildren();
    function control(name,label,type,value,opts){
      const wrap=document.createElement('label');
      wrap.textContent=label;
      const input=document.createElement(type==='select'?'select':'input');
      input.name=name;
      if(type==='select')for(const [v,t] of opts)input.add(new Option(t,v));
      else input.type=type;
      if(type==='file'){
        input.accept='.tsv,.txt,.pdbqt';
        if(saved[name]){const transfer=new DataTransfer();transfer.items.add(saved[name]);input.files=transfer.files;}
      }else if(type==='checkbox')input.checked=saved[name]??value;
      else input.value=saved[name]??value;
      wrap.append(input);box.append(wrap);return input;
    }
    for(const key of cuts){
      const [name,value,min,max,step]=stageFields[key];
      const input=control(key,name,'number',value);
      Object.assign(input,{min,max,step:step||'any',required:true});
    }
    for(const key of fields){
      if(key==='tfMode')control(key,lng('调控库','Regulons'),'select','dorothea',[['dorothea','DoRothEA A/B'],['collectri','CollecTRI']]);
      if(key==='scoreMode')control(key,lng('评分方法','Scoring method'),'select','xcell',[['xcell','xCell'],['markers','MCP-counter marker mean + ssGSEA']]);
      if(key==='tech')control(key,lng('xCell 校准平台','xCell platform'),'select',state.tcga||state.geoCounts||state.geoTechnology==='rna'||$('method').value!=='limma'?'rna':'array',[['rna','RNA-seq'],['array','Microarray']]);
      if(key==='dockSpecies')control(key,lng('受体物种','Receptor species'),'select','9606',[['9606','人 · Human'],['10090','小鼠 · Mouse']]);
      if(key==='genes'){
        const input=control(key,lng('基因符号（逗号/空格分隔）','Gene symbols (comma or space separated)'),'text','');
        const {genes,source}=suggestedGenes();
        if(genes.length){
          input.placeholder=genes.join(', ');
          $('personalExtraIntro').textContent+=lng(' 留空时按 '+source+' 排序，使用 '+genes.join('、')+'。',' Leave blank to use '+genes.join(', ')+' ranked by '+source+'.');
        }
      }
      if(key==='scale'){
        const fit=state.advancedReports.immune;
        if(fit?.figureData?.fractions){
          $('personalExtraIntro').textContent+=lng(' 复用本次比较已完成的 LM22 估计。',' Reusing LM22 estimates for this contrast.');
        }else{
          const scale=control(key,lng('LM22 表达尺度','LM22 input scale'),'select',personalExpressionScale(),[['',lng('请核对表达尺度','Choose a scale')],['log','log₂(x)'],['log1','log₂(x + 1)'],['linear',lng('线性表达 / counts','Linear / counts')]]);
          scale.required=true;
        }
      }
      if(key==='tumor')control(key,lng('比较组为肿瘤样本','Comparison samples are tumors'),'checkbox',knownTumor);
      if(key==='cancer')control(key,'TIDE','select',/melanoma/i.test(comparison)?'Melanoma':'Other',[['Other','Other'],['Melanoma','Melanoma'],['NSCLC','NSCLC']]);
      if(key==='scope')control(key,lng('聚类样本','Clustering samples'),'select','case',[['case',lng('比较组','Comparison')],['all',lng('全部','All')]]);
      if(key==='drugFile')control(key,lng('DGIdb TSV（可选）','DGIdb TSV (optional)'),'file');
      if(key==='dockFile')control(key,lng('对接结果 TSV/PDBQT（可选）','Docking TSV/PDBQT (optional)'),'file');
      if(['dockTarget','dockDrug','dockSource'].includes(key))control(key,{dockTarget:lng('受体基因符号或别名（如 STING）','Receptor gene symbol or alias (e.g. STING)'),dockDrug:lng('配体名称、PubChem CID 或离子','Ligand, PubChem CID or ion'),dockSource:lng('仅导入 PDBQT 时填结构来源','Structure source for PDBQT import')}[key],'text','');
      if(key==='valence')control(key,lng('铜离子价态','Copper oxidation state'),'select','',[['',lng('请选择','Select')],['Cu+', 'Cu⁺ · Cu(I)'],['Cu2+','Cu²⁺ · Cu(II)']]);
      if(key==='metalPdb')control(key,lng('PDB ID（留空自动匹配）','PDB ID (optional)'),'text','');
      if(key==='pocketCode')control(key,lng('可选 · 共晶配体三字码，限定口袋','Optional co-crystal ligand code'),'text','');
      if(key==='full')control(key,lng('标准搜索预算（大型配体建议勾选）','Standard search budget'),'checkbox',true);
    }
    if(active==='docking')bindMetalInputs(box);
    if(active==='signatures'){
      const method=box.querySelector('[name=scoreMode]');
      method.onchange=()=>{box.querySelector('[name=tech]').closest('label').hidden=method.value!=='xcell';};
      method.onchange();
    }
    $('personalExtraForm').querySelector('button').disabled=busy||!state.result&&!direct.has(active);
  }
  function renderResult(){
    const host=$('personalExtraResult');
    host.replaceChildren();
    const record=results.get(active);
    if(!record)return;
    host.append(record.node);
  }
  function nextQuestion({key,tables,metal}){
    const records=name=>tables.find(item=>item.name===name)?.rows.slice(1)||[];
    switch(key){
      case 'estimate':
        return records('ESTIMATE-groups').some(row=>row[4]<.05)?
          lng('先核对显著评分在两组的分布，再查看哪些免疫细胞的相对比例同向变化。','Check sample-level distributions for the significant scores and compare them with relative immune fractions.'):
          lng('先检查两组分数的重叠和离群样本，再用独立的标记集复核。','Check score overlap and outlying samples, then compare a different marker set.');
      case 'signatures':
        return lng('在完整评分表中查看效应方向，并与 LM22 的细胞相对比例比较。','Inspect effect directions in the full score table and compare them with LM22 fractions.');
      case 'activity':
        return lng('核对候选转录因子的靶基因数和方向，并查阅 TRRUST 中的直接注释。','Review target counts, signs and TRRUST annotations for the leading factors.');
      case 'dgidb':{
        const row=records('DGIdb-hub-drug-interactions')[0];
        return row?lng('例如 '+row[0]+' 与 '+row[1]+'。先核对互作类型和原始文献，确认有直接作用证据后再考虑结构分析。','For example, review the interaction type and references for '+row[0]+' and '+row[1]+' before considering structural analysis.'):
          lng('核对基因名称和数据库覆盖范围，必要时补充新版互作表。','Check nomenclature and coverage, or import a newer interaction table.');
      }
      case 'ceRNA':
        if(records('ceRNA-triplets').length&&!records('ceRNA-triplets').some(row=>row[5]===true)){
          return lng('先补充相同样本的 lncRNA 和 miRNA 表达，再核对三者的表达关系。','Obtain matched lncRNA and miRNA measurements before assessing the three expression profiles.');
        }
        return records('ceRNA-triplets').length?
          lng('优先核对表中有表达测量的 lncRNA，再补充同一样本的 miRNA 数据。','Prioritize measured lncRNAs and check for matched miRNA data.'):
          lng('核对输入基因与数据库覆盖范围，并保留本次阴性结果。','Review gene names and reference coverage and retain this negative finding.');
      case 'tide':
        return lng('结合免疫细胞比例检查评分较高的样本。要验证治疗获益，还需治疗记录和临床结局。','Compare high-scoring samples with immune fractions. Treatment benefit requires treatment records and clinical outcomes.');
      case 'cmap':
        return records('CMap-LINCS').some(row=>row[11])?
          lng('仅对通过负向得分和 BH 双重筛选的候选物核对药物靶点。','Review targets of compounds with negative scores passing the BH threshold.'):
          lng('本次没有通过筛选的逆转候选。先核对上调与下调基因的覆盖率。','No reversal candidate met both criteria. Review coverage of both gene lists.');
      case 'consensus':
        return lng('将聚类归属与原始分组、批次及免疫组成对照，检查是否由个别样本驱动。','Compare clusters with the original groups, batch and immune composition to identify possible confounding.');
      case 'association':
        return records('immune-associations').some(row=>row[8])?
          lng('优先检查校正后同时达到相关强度和 BH 阈值的基因–细胞对，并核对标记基因重叠。','Check marker overlap for pairs passing both the adjusted correlation and BH cutoffs.'):
          lng('校正后未见同时通过两项阈值的关联。对照原始相关系数，检查样本量和组成差异。','No adjusted pair met both thresholds. Review sample size and the change from unadjusted estimates.');
      case 'docking':
        return metal?lng('在下载包的 metal 目录中用 PyMOL 执行 @view.pml，核对配位距离和残基。','Run @view.pml in the extracted metal directory to inspect coordination geometry.'):
          lng('先核对口袋和重对接质控。质控未通过时应换用有明确配体证据的结构重新评估。','Inspect pocket selection and redocking QC. For a failed check, reassess with a structure supported by a bound ligand.');
    }
  }
  function profileFor(r,s){
    return {tumor:!!s.tumor,affy:state.source==='GSE15605',type:state.tcga||state.geoCounts||state.geoTechnology==='rna'?'rna':'array',scale:r.method!=='limma'?'linear':state.tcga||state.geoImport?.converted?'log1':'log',extras:{cancer:s.cancer||'Other',clusterScope:s.scope||'case',pairLimit:1,dockFull:!!s.full,
      targetFilter:'',ligandFilter:'',dockTarget:(s.dockTarget||'').trim().toUpperCase(),dockDrug:s.dockDrug||'',dockSource:s.dockSource||''}};
  }
  async function execute(key,s){
    const r=state.result;
    if(!r&&!direct.has(key))throw Error(lng('请先在此工作区运行差异分析。','Run differential analysis in this workspace first.'));
    if(key!=='docking'&&state.organism&&!/Homo sapiens/i.test(state.organism))throw Error(lng('该扩展分析使用人类参考库。','This analysis uses a human reference.'));
    const cuts={...stageDefaults(researchProtocols.validation)};
    for(const k of specs[key][2])cuts[k]=Number(s[k]);
    const genes=r?advancedGenes(r):[];
    const requested=[...new Set((s.genes||'').toUpperCase().split(/[\s,，、;；]+/).filter(Boolean))];
    const receptor=(s.dockTarget||'').trim().toUpperCase();
    const ligand=(s.dockDrug||'').trim().toUpperCase();
    const metal=key==='docking'?metalInput(ligand,s.valence):null;
    if(key==='docking'){
      if(metal?.unsupported)throw Error(lng('仅支持游离 Cu⁺、Cu²⁺、Zn²⁺。','Supported free ions: Cu+, Cu2+ and Zn2+.'));
      if(metal&&!metal.ion)throw Error(lng('请选择 Cu⁺ 或 Cu²⁺。','Choose Cu+ or Cu2+.'));
      if(!/^[A-Z0-9][A-Z0-9.-]{0,39}$/.test(receptor))throw Error(lng('请填写一个受体基因符号。','One receptor symbol required.'));
      if(!metal&&!s.dockFile&&!/^[A-Z0-9(][A-Z0-9(), .+'‐‑–-]{0,119}$/.test(ligand))throw Error(lng('请填写配体英文名或数字 CID。','Enter a ligand name or numeric CID.'));
    }
    const requiresGenes=specs[key][3].includes('genes');
    let hubs=[];
    if(key==='docking')hubs=[receptor];
    if(key==='activity')hubs=state.advancedReports.ppi?.rows.slice(1,6).map(row=>row[0])||[];
    if(requiresGenes){
      hubs=requested.length?requested:suggestedGenes().genes;
      if(!hubs.length)throw Error(lng('请输入人类基因符号。','Enter human gene symbols.'));
      if(key==='association'){
        const symbols=new Map(genes.map(row=>[row.gene.toUpperCase(),row.gene]));
        const missing=hubs.filter(g=>!symbols.has(g.toUpperCase()));
        if(missing.length)throw Error(lng('以下基因在当前矩阵中没有唯一匹配，请核对符号。','Check genes without an unambiguous match in this matrix. ')+missing.join(', '));
        hubs=hubs.map(g=>symbols.get(g.toUpperCase()));
      }else hubs=hubs.map(g=>g.toUpperCase());
    }
    const archive=new JSZip(),notes=[],figures=[],tables=[],sources=[];
    const outputs={personal:true,cuts,archive,notes,progress(text){statuses.set(key,text);if(active===key)message('personalExtraStatus',text);},tsv(name,rows){tables.push({name,rows});archive.file(name+'.tsv',resultTable(rows));},resources(...args){sources.push(args);},
      async figure(canvas,name,caption){
        const copy=document.createElement('canvas');
        copy.width=canvas.width;copy.height=canvas.height;
        copy.getContext('2d').drawImage(canvas,0,0);copyScene(copy,canvas);
        copy.id='personal-'+key+'-'+name;
        figures.push({canvas:copy,name,caption});
      }};
    const profile=profileFor(r||{method:'limma'},s);
    let response;
    if(key==='estimate')response=await cohortEstimate(r,profile,outputs);
    if(key==='activity')response=s.tfMode==='collectri'?await cohortCollectri(r,outputs,hubs):await cohortActivity(r,outputs,hubs);
    if(key==='signatures')response=s.scoreMode==='xcell'?await cohortXcell(r,{...profile,type:s.tech},outputs):await cohortOrthogonalImmune(r,null,outputs);
    if(key==='dgidb')response={summary:'DGIdb records: '+await planDgidb(hubs,s.drugFile,outputs)};
    if(key==='tide'){
      if(!profile.tumor||r.nB<5)throw Error(lng('需要确认比较组至少五份肿瘤样本。','Confirm at least five comparison tumors.'));
      response=await tideScores(r,genes,profile,outputs);
    }
    if(key==='cmap')response=await cmapReversal(genes,outputs);
    if(key==='ceRNA')response=await ceRnaPrediction(genes,hubs,outputs);
    if(key==='consensus'){
      const indices=s.scope==='all'?r.indices:r.indices.slice(r.nA);
      if(indices.length<15)throw Error(lng('需要至少 15 例样本。','At least 15 samples required.'));
      response=await clusterSamples(r,indices,outputs);
    }
    if(key==='docking'){
      Object.assign(profile.extras,{taxon:Number(s.dockSpecies),manualLigand:ligand,pocketCode:s.pocketCode.trim().toUpperCase()});
      response=metal?await metalEvidence(receptor,metal.ion,profile.extras.taxon,s.metalPdb.trim().toUpperCase(),outputs):
        await dockingEvidence(hubs,profile,s.dockFile,outputs);
    }
    if(key==='association'){
      if(r.design.repeated&&!profile.tumor)throw Error(lng('重复受试者的全组偏相关尚需独立验证。请使用独立样本，或确认比较组肿瘤且每位受试者仅有一份肿瘤样本。','Repeated-participant pooled partial correlation is not validated. Use independent samples or confirm a tumor-only comparison with one tumor per participant.'));
      if(profile.tumor&&new Set(r.indices.slice(r.nA).map(i=>state.samples[i].participant||state.samples[i].id)).size!==r.nB)throw Error(lng('比较组含重复受试者，请先选择每人一份肿瘤样本。','The comparison group includes repeated participants; select one tumor per participant.'));
      if((profile.tumor?r.nB:r.indices.length)<10)throw Error(lng('所选范围内需要至少 10 个独立样本。','The chosen scope requires at least 10 independent samples.'));
      // Reuse the current contrast, or fit LM22 without changing an existing MCP result or plot.
      let fit=state.advancedReports.immune;
      if(!fit?.figureData?.fractions){
        if(!s.scale)throw Error(lng('请核对 LM22 的输入尺度。','Check the LM22 expression scale.'));
        outputs.progress(lng('正在估计 LM22 免疫细胞比例…','Estimating LM22 fractions…'));
        fit=await runImmuneSvr(r,s.scale,false);
      }
      profile.scale=fit.scale;
      outputs.tsv('LM22-fractions',fit.extra);
      outputs.tsv('LM22-input',[['signature','input_scale','estimator'],[fit.signature,fit.scale,fit.estimator]]);
      notes.push({references:['cibersort'],methods:fit.method+' The supplied scale was '+({log:'log₂(x)',log1:'log₂(x + 1)',linear:'linear expression'})[fit.scale]+'.'});
      const estimate=profile.tumor?await cohortEstimate(r,profile,outputs):null;
      response=await cohortAssociation(r,hubs,fit.figureData.rows,estimate?.value,profile,outputs);
    }
    if(state.result!==r)throw Error('The active dataset changed during computation.');
    const node=document.createElement('div');
    let dockingTable=null;
    if(key==='docking'){
      const label=document.createElement('h3');
      label.textContent=receptor+' / '+(metal?.ion||ligand||'Import')+' · '+(metal?lng('金属配位搜索','Metal coordination'):s.dockFile?lng('导入结果','Import'):'AutoDock Vina');
      node.append(label);
      const scores=tables.find(item=>item.name===(metal?'metal-sites':'docking-scores'));
      const rows=scores?.rows.slice(1)||[];
      if(rows.length){
        dockingTable=metal?{metal:rows}:{rows,quality:response.quality,qualityZh:response.qualityZh};
        DockTables.mount(node,dockingTable,receptor,archive);
      }
    }
    for(const figure of figures){
      const plot=document.createElement('div');plot.className='plot';plot.append(figure.canvas);
      const buttons=document.createElement('div');buttons.className='actions';buttons.dataset.plot=figure.canvas.id;
      node.append(plot,buttons);bindFigureDownloads(buttons);
      const caption=document.createElement('p');caption.className='subtle';caption.textContent=figure.caption;node.append(caption);
    }
    for(const item of tables){
      const details=document.createElement('details');
      const summary=document.createElement('summary');summary.textContent=item.name+' · '+Math.max(0,item.rows.length-1)+' records';
      const preview=document.createElement('div');preview.className='table';preview.id='personal-table-'+key+'-'+item.name;
      const download=document.createElement('button');download.type='button';download.className='secondary';download.textContent=lng('下载 TSV','Download TSV');
      details.append(summary,download,preview);node.append(details);
      download.onclick=()=>showDownload(null,new File([resultTable(item.rows)],datasetFilename('personal-'+item.name+'.tsv'),{type:'text/tab-separated-values'}),lng);
      details.addEventListener('toggle',()=>{if(details.open&&!preview.childNodes.length)table(preview.id,item.rows[0],item.rows.slice(1,21));});
    }
    const references=[...new Set(notes.flatMap(n=>n.references||[]))].map((k,i)=>metal?'['+(i+1)+'] '+k:papers[k]).filter(Boolean);
    const source=key==='docking'||!r?'':state.source;
    const [ref,test]=chineseGroups(source,r?.ref||'',r?.test||'');
    const context={key,metal,receptor,ligand,references,source,ref,test,r,tables,cuts,hubs,profile,figures,response};
    const guide=document.createElement('section');guide.className='result-guidance';
    const exportButton=document.createElement('button');exportButton.type='button';
    function renderGuide(){
      guide.replaceChildren();
      const line=(tag,text)=>{
        const el=document.createElement(tag);el.textContent=text;guide.append(el);
      };
      line('h3',lng('结果解读','Interpretation'));
      if(requiresGenes)line('p',lng('查询基因　','Genes queried: ')+hubs.join(', '));
      const cn=chineseStandalone(context).filter(([title])=>title==='结果'||title==='讨论').flatMap(section=>section.slice(1));
      const en=notes.flatMap(note=>[note.results,note.discussion]).filter(Boolean);
      for(const text of lng(cn,en))line('p',text);
      line('h4',lng('推荐下一步','Suggested next steps'));
      line('p',nextQuestion(context));
      for(const view of specs[key][4]){
        if(!r&&!direct.has(view))continue;
        const button=document.createElement('button');button.type='button';button.className='secondary';
        button.textContent=specs[view]?lng(...specs[view].slice(0,2)):$(view+'Advanced')?lng(...advancedNames[view]):view==='expression'?lng('基因表达与相关性','Expression and correlation'):view;
        button.onclick=()=>goToView(specs[view]?'extra-'+view:view);guide.append(button);
      }
      exportButton.textContent=lng('下载本分析图表与中英文报告','Download this analysis and both reports');
    }
    renderGuide();
    const downloadPanel=document.createElement('div');downloadPanel.className='file-ready';
    exportButton.onclick=async()=>{
      exportButton.disabled=true;
      try{
        const label=key==='docking'?receptor+' / '+(metal?.ion||ligand||'import'):source||hubs.join(', ');
        const sections=[[(metal?'Metal coordination search':specs[key][1])+' · '+label],['Methods',...notes.map(n=>n.methods).filter(Boolean)],['Results',...notes.map(n=>n.results).filter(Boolean)],['Discussion',...notes.map(n=>n.discussion).filter(Boolean),...(key==='docking'?[]:['Exploratory analysis.'])]];
        const zhSections=chineseStandalone(context);
        if(dockingTable){
          sections.splice(3,0,DockTables.sections(dockingTable,false));
          zhSections.splice(3,0,DockTables.sections(dockingTable,true));
        }
        const panels=figures.map((f,i)=>({canvas:f.canvas,name:f.name,legend:f.caption,key:'personal-'+key+'-'+i}));
        const pocket=panels.findIndex(p=>p.name==='Binding-site');
        if(pocket>0)panels.unshift(panels.splice(pocket,1)[0]);
        const pages=figurePages([{number:1,panels}]).map(({panels,offset},i)=>{
          const caption=zh=>panels.map((p,j)=>{
            const letter=panels.length>1?'('+figurePanelLetter(j+offset)+') ':'';
            const text=zh?chinesePersonalLegend(p.key,p.legend,context):p.legend;
            return letter+(text||p.legend);
          }).join(' ');
          const plate={
            en:{title:metal?'Metal coordination':specs[key][1],caption:caption(false)},
            zh:{title:metal?'金属配位':specs[key][0],caption:caption(true)}
          };
          return {number:i+1,panels:[{...composeFigurePage(panels,offset),plate}]};
        });
        if(references.length)sections.push(['References',...references]);
        if(references.length)zhSections.push(['参考文献',...references.map((ref,i)=>metal?ref:'['+(i+1)+'] '+ref)]);
        const drafts=await docx(sections,pages,null,zhSections);
        archive.file('analysis.docx',await drafts.en.arrayBuffer());
        archive.file('analysis-zh.docx',await drafts.zh.arrayBuffer());
        const parameters=metal?{receptor,ion:metal.ion,input:ligand,taxon:s.dockSpecies,method:'Rigid metal coordination search',parameters:response.parameters}:
          key==='docking'?{receptor,ligand,taxon:s.dockSpecies,pocket:s.pocketCode,full:s.full,source:s.dockSource,threshold:cuts.dockCut}:
          {dataset:source||null,reference:r?.ref,comparison:r?.test,nA:r?.nA,nB:r?.nB,method:s.tfMode||s.scoreMode,thresholds:cuts,genes:hubs,scale:s.scale,tumor:s.tumor,cancer:s.cancer,scope:s.scope,platform:s.tech};
        archive.file('settings.json',JSON.stringify({...parameters,resources:sources},null,2));
        for(const f of figures)for(const format of ['png','pdf','tiff','svg']){
          const file=await figureFile(f.canvas,format);archive.file('figures/'+f.name+'.'+format,await file.arrayBuffer());
        }
        showDownload(downloadPanel,new File([await archive.generateAsync({type:'blob'})],metal?receptor+'-'+metal.ion.replace('+','plus')+'-coordination.zip':datasetFilename('personal-'+key+'.zip'),{type:'application/zip'}),lng,{manual:true});
      }catch(error){downloadPanel.textContent=error.message;}finally{exportButton.disabled=false;}
    };
    node.append(guide,exportButton,downloadPanel);
    results.set(key,{node,name:specs[key][1],notes,figures,tables,cuts,hubs,profile,renderGuide});
    renderWordChoices();invalidateWord();
    if(active===key){renderResult();installPlotEditors();}
    addFlow(specs[key].slice(0,2),response?.summary||notes.map(n=>n.results).filter(Boolean).join(' '));
  }
  $('personalExtraForm').onsubmit=async event=>{
    event.preventDefault();
    if(busy||$('demo').disabled)return;
    remember();const key=active,s=settings.get(key);
    busy=true;results.delete(key);renderWordChoices();invalidateWord();renderResult();$('personalExtraForm').querySelector('button').disabled=true;
    $('personalExtraFields').inert=true;
    statuses.set(key,lng('正在运行…','Running…'));message('personalExtraStatus',statuses.get(key));
    await action(key,'personalExtraStatus',async()=>{
      try{
        await execute(key,s);
        statuses.set(key,lng('分析完成。','Analysis complete.'));
      }catch(error){
        statuses.set(key,error.message);
      }
      if(active===key)message('personalExtraStatus',statuses.get(key),!results.has(key));
    });
    busy=false;
    $('personalExtraFields').inert=false;
    $('personalExtraForm').querySelector('button').disabled=!state.result&&!direct.has(active);
  };
  $('personalExtraFields').addEventListener('change',()=>{
    if(!results.delete(active))return;
    statuses.delete(active);
    renderResult();renderWordChoices();invalidateWord();
    message('personalExtraStatus',lng('设置已更改，请重新运行本项分析。','Settings changed. Run this analysis again.'));
  });
  $('language').addEventListener('click',()=>{
    heading.textContent=lng('扩展分析','Additional analyses');
    for(const button of tabs.children)button.textContent=lng(...specs[button.dataset.view.slice(6)].slice(0,2));
    for(const record of results.values())record.renderGuide();
    if(active){remember();renderForm();}
    showPrerequisite(currentView);
  });
  document.addEventListener('workbenchresultsreset',()=>{
    if(preparing)return;
    results.clear();statuses.clear();renderResult();
    message('personalExtraStatus','');
    remember();
    // Tumor scope and input scale are specific to the previous contrast.
    for(const options of settings.values()){
      delete options.tumor;
      delete options.cancer;
      delete options.scale;
    }
    queueMicrotask(()=>{
      if(active)renderForm();
      showPrerequisite(currentView);
    });
  });
  document.addEventListener('workbenchdatachange',()=>{
    settings.clear();
    active='';
    message('personalExtraStatus','');
  });
  document.addEventListener('workbenchactioncomplete',()=>{
    if(preparing||prerequisite.hidden||!state.result)return;
    showPrerequisite(currentView);
    if(active&&!panel.hidden)renderForm();
  });
}
