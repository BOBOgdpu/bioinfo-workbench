'use strict';

const toxProtocol={
  stars:0,name:['网络毒理学+CTD污染物','Network toxicology + CTD'],
  network:400,algorithms:2,top:20,
  steps:[
    ['单队列差异表达与质控','Single-cohort expression and QC','BH < {alpha} · |log₂FC| ≥ {effect} · PCA'],
    ['关联基因交集与敏感性','Gene overlap and sensitivity','Hypergeometric · BH vs nominal P'],
    ['交集基因功能富集','Overlap enrichment','GO BP / CC / MF + KEGG · BH < 0.05'],
    ['互作网络与枢纽基因','Network and hub genes','STRING ≥ {score} · Degree ∩ MCC · Top {top} · ≤ 8'],
    ['免疫组成与表达关联','Immune context','LM22 · MCP-counter · Spearman · BH < 0.05'],
    ['转录因子注释','Transcription factors','TRRUST · PMID'],
    ['Hub 蛋白与污染物自动对接','Hub–pollutant docking','UniProt · PDB · PubChem · AutoDock Vina']
  ]
};
const toxPaper='https://doi.org/10.1016/j.envpol.2026.129582';
const toxCTDLink=id=>'https://ctdbase.org/detail.go?type=chem&acc='+encodeURIComponent(id);
const toxCitation='Davis AP et al. Comparative Toxicogenomics Database: update 2027. Nucleic Acids Res. 2026. doi:10.1093/nar/gkag1041.';
const toxDemo='GSE24807';
const toxDefaultChemical='C006780';
const toxPolystyrene='D011137';
const toxDimerCID='519286';


const toxGroups={
  plastics:['塑料与单体','Plastics and monomers'],
  additives:['塑料添加剂与相关化合物','Plastic additives and related compounds'],
  pfas:['全氟和多氟化合物','PFAS'],
  air:['空气污染物','Air pollutants'],
  metals:['金属与类金属','Metals and metalloids'],
  pesticides:['农药','Pesticides'],
  other:['其他污染物','Other pollutants']
};
let toxCatalog, toxCatalogRequest, toxOriginalGroups, toxLigandIndex;

function toxUsesCTD(){
  return ['all','retained','human'].includes($('toxSource').value);
}

function toxChemical(){
  return toxCatalog?.chemicals.find(item=>item.id===$('toxPollutant').value);
}

function toxPolystyreneStudy(){
  return $('toxSource').value==='experiment'||(toxUsesCTD()&&toxChemical()?.id===toxPolystyrene);
}

function toxDockOptions(){
  const ps=toxPolystyreneStudy();
  const entry=toxUsesCTD()?toxLigandIndex?.[toxChemical()?.id]:null;
  const available=!ps&&!entry?.reason;
  $('toxDirectChoice').hidden=!available;
  $('toxDimerChoice').hidden=!ps;
  $('toxDimerLabel').textContent=lng('补充对接苯乙烯二聚体','Dock a styrene dimer separately');
  const note=$('toxAutoNote');
  note.hidden=false;
  if(ps){
    note.textContent=lng('基因集仍取自聚苯乙烯相关研究。勾选后单独对接 2,4-二苯基-1-丁烯（CID 519286），评分仅适用于该二聚体。','The gene set remains specific to polystyrene. Opt in to dock 2,4-diphenyl-1-butene (CID 519286) separately. Scores apply only to this dimer.');
  }else if(entry?.reason){
    note.textContent=lng('仅做网络分析。'+entry.reasonZh+' 如需自动对接，请选标有 Vina 的条目。','Network analysis only. '+entry.reason+' Choose an entry marked Vina for docking.');
  }else if($('toxSource').value==='custom'){
    note.textContent=lng('填写小分子 PubChem CID 后可对接。','Enter a small-molecule PubChem CID to enable docking.');
  }else{
    note.textContent=entry?.cid?'PubChem CID '+entry.cid+lng(' · 有合格 Hub 结构时自动运行 Vina，约需数分钟。',' · Vina runs for eligible hub structures and may take several minutes.'):
      lng('运行时将核对配体与蛋白结构。','Ligand and receptor structures will be checked at run time.');
  }
  if(available)note.hidden=!$('toxAutoDock').checked;
}

function toxChemicalList(preferred){
  const search=$('toxSearch').value.trim().toLowerCase().replace(/\s/g,'');
  const select=$('toxPollutant');
  const terms=item=>[item.zh,item.en,item.id,...item.alias.split(',')].map(word=>word.toLowerCase().replace(/\s/g,''));
  const items=toxCatalog.chemicals.filter(item=>terms(item).some(word=>word.includes(search)));
  const previous=preferred||select.value;
  select.replaceChildren();
  if(!items.length){
    select.add(new Option(lng('没有匹配项，请调整搜索词','No match. Edit your search.'),''));
  }else if(search&&items.length>1){
    select.add(new Option(lng('请选择污染物','Select a pollutant'),''));
  }
  for(const [group,labels] of Object.entries(toxGroups)){
    const category=document.createElement('optgroup');
    category.label=lng(...labels);
    for(const entry of items.filter(x=>x.group===group)){
      const alias=entry.alias.split(',')[0];
      const name=lng(entry.zh,entry.en);
      const shortName=alias.length<=10&&/^[a-z0-9()]+$/i.test(alias)&&alias!==name?' · '+alias:'';
      const ligand=toxLigandIndex?.[entry.id];
      const tag=entry.id===toxPolystyrene?lng(' · 二聚体可选',' · Optional dimer'):
        ligand?.cid?' · Vina':ligand?.reason?lng(' · 仅网络',' · Network only'):'';
      category.append(new Option(name+shortName+tag,entry.id));
    }
    if(category.childElementCount)select.append(category);
  }
  const exact=search?items.filter(item=>terms(item).includes(search)):[];
  if(exact.length===1)select.value=exact[0].id;
  else if(items.some(x=>x.id===previous))select.value=previous;
  select.disabled=false;
  select.dataset.language=document.documentElement.lang;
  $('toxSearch').disabled=false;
  showToxReference();
}

function showToxReference(){
  const item=toxChemical();
  $('toxCite').hidden=!item;
  toxDockOptions();
  if(!item)return;
  $('toxCTD').textContent='CTD · '+item.id;
  $('toxCTD').href=toxCTDLink(item.id);
  const release=toxCatalog.version.replace(/(\w+ )?(\w+ \d+) \S+ \S+ (\d{4})/,'$2 $3');
  const date=new Date(release);
  const label=Number.isFinite(date.getTime())?date.toLocaleDateString(lng('zh-CN','en-GB'),{year:'numeric',month:'short',day:'numeric'}):release;
  $('toxRelease').textContent=$('toxLocal').checked?lng('使用自选版本','Local release'):lng('自动读取 · ','Auto-load · ')+label;
  $('toxCTDLabel').textContent=lng('载入官方互作表，自动提取 ','Select the CTD interaction file for ')+item.id+' (.tsv.gz)';
}

async function loadToxCatalog(){
  if(toxCatalog)return toxCatalog;
  if(!toxCatalogRequest){
    toxCatalogRequest=(async()=>{
      const [res,entries]=await Promise.all([
        fetch('ctd-panel/manifest.json',{cache:'no-cache'}),
        loadToxLigands().catch(()=>null)
      ]);
      if(!res.ok)throw Error('CTD '+res.status);
      const catalog=await res.json();
      if(!catalog.version||!catalog.chemicals.length||!catalog.chemicals.every(x=>
          /^[CD]\d+$/.test(x.id)&&Object.hasOwn(toxGroups,x.group)&&/^[0-9a-f]{64}$/.test(x.sha256)&&x.rows>0&&x.records>=x.rows)){
        throw Error('Invalid CTD catalog');
      }
      toxCatalog=catalog;
      toxLigandIndex=entries;
      toxChemicalList(toxDefaultChemical);
      $('toxRetry').hidden=true;
      return catalog;
    })().catch(error=>{
      toxCatalogRequest=null;
      $('toxRetry').hidden=false;
      $('toxRetry').textContent=lng('重新载入 CTD 目录','Reload CTD catalog');
      options('toxPollutant',[['',lng('CTD 目录加载失败','CTD catalog unavailable')]]);
      throw error;
    });
  }
  return toxCatalogRequest;
}

// Only trust the original unedited GEO labels and an identifiable reference.
function toxAutoContrast(){
  if(!toxOriginalGroups||toxOriginalGroups.matrix!==state.matrix||$('confirmGroups').checked)return '';
  const ref=$('reference').value,test=$('case').value;
  if(!ref||!test||!state.samples.every((s,i)=>s.group===toxOriginalGroups.groups[i]))return '';
  if(state.bundledGeo&&state.source==='GSE15605'&&ref==='Normal skin'&&test==='Primary melanoma')return 'Bundled primary vs normal contrast';
  if(!state.geoImport?.groupField||state.geoImport.external||eligibleGroups().size!==2)return '';
  if(!state.samples.every(s=>s.group===ref||s.group===test)||!GeoMatrix.control.test(ref)||GeoMatrix.control.test(test))return '';
  return 'GEO · '+state.geoImport.groupField;
}

function toxRequestedGSE(){
  return $('toxAccession').value.trim().toUpperCase();
}

function toxNeedsImport(){
  const id=toxRequestedGSE();
  return !state.matrix||id!==state.source&&(!!id||/^GSE\d+$/.test(state.source));
}

async function importToxGSE(id){
  const previous=state.matrix;
  $('accession').value=id;
  if(id==='GSE15605')await $('demo').onclick();
  else await $('geo').onclick();
  if(!state.matrix||state.matrix===previous||state.source!==id){
    throw Error($('geoStatus').innerText||lng('请检查该编号在 GEO 中的可用矩阵。','Check the available GEO matrices.'));
  }
}

function installToxOptions(){
  $('toxOptions').innerHTML=`
    <div class="tox-byline"><label id="toxGSELabel" for="toxAccession"></label><button type="button" class="secondary" id="toxDemo"></button></div>
    <input id="toxAccession" type="text" autocomplete="off" placeholder="GSE24807" maxlength="16">
    <small id="toxGroupHint"></small>
    <div id="toxPicker">
      <div class="tox-byline"><label for="toxPollutant" id="toxPollutantLabel"></label>
        <button type="button" id="toxFind" aria-controls="toxSearch" aria-expanded="false"></button></div>
      <input id="toxSearch" type="search" autocomplete="off" maxlength="75" hidden disabled>
      <select id="toxPollutant" required disabled></select>
      <button type="button" class="secondary" id="toxRetry" hidden></button>
      <div id="toxCite" hidden><a id="toxCTD" target="_blank" rel="noopener"></a><span id="toxRelease"></span></div>
    </div>
    <label class="tox-switch" id="toxDirectChoice"><input type="checkbox" id="toxAutoDock" checked aria-describedby="toxAutoNote"><span id="toxAutoLabel"></span></label>
    <label class="tox-switch" id="toxDimerChoice" hidden><input type="checkbox" id="toxDimer" aria-describedby="toxAutoNote"><span id="toxDimerLabel"></span></label>
    <small id="toxAutoNote" aria-live="polite"></small>
    <details id="toxAdvanced"><summary id="toxAdvancedTitle"></summary>
      <label><span id="toxLabel"></span><select id="toxSource"></select></label>
      <div id="toxImport">
        <label class="tox-switch"><input type="checkbox" id="toxLocal"><span id="toxLocalLabel"></span></label>
        <div id="toxUpload" hidden><label><span id="toxCTDLabel"></span><input id="toxCTDFile" type="file" accept=".gz,.tsv" required></label>
          <a id="toxGet" target="_blank" rel="noopener" href="https://ctdbase.org/reports/CTD_chem_gene_ixns.tsv.gz"></a></div>
        <small><a target="_blank" rel="noopener" href="https://doi.org/10.1093/nar/gkag1041">CTD · Davis et al.</a> · <a target="_blank" rel="noopener" id="toxLegal" href="https://ctdbase.org/about/legal.jsp#datause"></a></small>
      </div>
    <div id="toxStudy"><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307179" target="_blank" rel="noopener">GSE307179</a> · A549 · 3 + 3 · limma-voom</div>
    <div id="toxCustom"><label><span id="toxNameLabel"></span><input id="toxName" maxlength="75" required></label>
    <label><span id="toxCidLabel"></span><input id="toxCid" type="text" inputmode="numeric" pattern="[1-9][0-9]{0,9}" maxlength="10"></label>
    <label><span id="toxOriginLabel"></span><input id="toxOrigin" maxlength="200" required></label>
    <label><span id="toxTargetLabel"></span><input id="toxTargets" type="file" accept=".txt,.tsv,.csv" required></label></div>
      <a id="toxArticle" target="_blank" rel="noopener"></a>
    </details>
    <details><summary id="toxExtras"></summary><label><span id="toxQualityLabel"></span><input type="file" accept=".tsv,.txt" id="toxQuality"></label>
    <label><span id="toxDockLabel"></span><input type="file" accept=".tsv,.txt" id="toxDock"></label>
    <small id="toxDockNote"></small> <a href="https://cadd.labshare.cn/cb-dock2/" target="_blank" rel="noopener">CB-Dock2</a></details>`;
  $('toxArticle').href=toxPaper;
  $('toxRetry').onclick=()=>loadToxCatalog().catch(()=>{});
  $('toxFind').onclick=()=>{
    const field=$('toxSearch');
    field.hidden=!field.hidden;
    $('toxFind').setAttribute('aria-expanded',String(!field.hidden));
    if(!field.hidden)field.focus();
    else{
      field.value='';
      const before=$('toxPollutant').value;
      if(toxCatalog)toxChemicalList();
      if(before!==$('toxPollutant').value)$('toxPollutant').dispatchEvent(new Event('change',{bubbles:true}));
    }
  };
  $('toxSearch').oninput=()=>{
    if(!toxCatalog)return;
    const before=$('toxPollutant').value;
    toxChemicalList();
    if(before!==$('toxPollutant').value)$('toxPollutant').dispatchEvent(new Event('change',{bubbles:true}));
  };
  $('toxSearch').onchange=event=>event.stopPropagation();
  $('toxOptions').addEventListener('change',event=>{
    if(['toxSource','toxPollutant'].includes(event.target.id))$('toxDimer').checked=false;
    if(['toxQuality','toxDock'].includes(event.target.id))event.target.dataset.cohort=toxRequestedGSE()||state.source||'';
    if(['toxSource','toxPollutant','toxName','toxTargets','toxLocal','toxCTDFile'].includes(event.target.id))$('toxDock').value='';
    if(event.target.id==='toxLocal')$('toxCTDFile').value='';
  });
  document.addEventListener('workbenchdatachange',()=>{
    toxOriginalGroups={matrix:state.matrix,groups:state.samples.map(s=>s.group)};
    $('toxAccession').value=/^GSE\d+$/.test(state.source)?state.source:'';
    for(const id of ['toxQuality','toxDock']){
      const field=$(id);
      if(!/^GSE\d+$/.test(state.source)||field.dataset.cohort!==state.source)field.value='';
    }
  });
  $('accession').addEventListener('input',()=>{
    if($('geo').disabled)return;
    $('toxAccession').value=$('accession').value;
    if(!$('toxOptions').hidden)$('toxAccession').dispatchEvent(new Event('change',{bubbles:true}));
  });
  $('toxAccession').oninput=()=>{
    $('accession').value=toxRequestedGSE();
    $('toxAccession').dispatchEvent(new Event('change',{bubbles:true}));
  };
  $('toxAccession').onkeydown=event=>{
    if(event.key==='Enter'){event.preventDefault();$('rpRun').click();}
  };
  $('toxDemo').onclick=async()=>{
    if($('geo').disabled)return;
    $('accession').value=toxDemo;
    await $('geo').onclick();
    if(state.source!==toxDemo)$('data').scrollIntoView({block:'start'});
  };
}

function drawToxOptions(selected,profile,busy){
  const hasData=profile.hasMatrix;
  $('toxOptions').hidden=!selected;
  $('toxOptions').inert=busy;
  $('rpLayout').closest('label').hidden=selected;
  $('optionalDemo').hidden=hasData||selected;
  $('rpOptional').hidden=!hasData||selected;
  $('rpEvidenceTitle').textContent=selected?lng('免疫分析的表达尺度','Immune input scale'):lng('表达尺度与可选补充','Scale and optional analyses');
  if(!selected)return;
  $('toxDemo').disabled=busy||$('demo').disabled||state.source===toxDemo;
  $('toxDemo').textContent=lng('载入 GSE24807','Load GSE24807');
  $('toxArticle').textContent=lng('原文 · Zhang 等 ↗','Zhang et al. ↗');
  $('toxGSELabel').textContent=lng('单个 Bulk 队列','Single bulk cohort');
  $('toxAccession').placeholder=hasData&&!/^GSE\d+$/.test(state.source)?state.source:lng('输入 GSE 编号，如 GSE24807','Enter an accession, e.g. GSE24807');
  $('toxGroupHint').textContent=toxRequestedGSE()==='GSE15605'?
    lng('示例默认比较原发黑色素瘤与正常皮肤，排除转移样本。','Example preset: primary melanoma vs normal skin, excluding metastases.'):
    hasData&&!toxNeedsImport()?lng('当前矩阵 · ','Current matrix · ')+state.source:
    lng('自动读取人类 Bulk 矩阵，以可识别的对照组为参照。','Load human bulk data and use the identifiable control as reference.');
  $('toxPollutantLabel').textContent=lng('研究污染物','Pollutant');
  $('toxFind').textContent=lng('搜索','Search');
  $('toxSearch').placeholder=lng('名称、缩写或 CTD 编号','Name, abbreviation or CTD ID');
  $('toxSearch').setAttribute('aria-label',$('toxSearch').placeholder);
  $('toxLabel').textContent=lng('关联基因来源','Associated genes');
  const current=$('toxSource').value;
  options('toxSource',[
    ['all',lng('CTD · 全部可映射人类基因','CTD · All mappable human genes')],
    ['retained',lng('CTD · 人源或高置信一对一同源','CTD · Human or high-confidence 1:1 orthology')],
    ['human',lng('CTD · 仅人源证据','CTD · Human evidence only')],
    ['experiment',lng('聚苯乙烯微塑料 · A549 暴露应答','Polystyrene microplastics · A549')],
    ['custom',lng('自定义化学物及基因表','Custom chemical and genes')]
  ],current||'all');
  $('toxAdvancedTitle').textContent=$('toxSource').value==='all'?
    lng('证据范围与数据来源','Evidence scope and source'):$('toxSource').selectedOptions[0].textContent;
  $('toxLocalLabel').textContent=lng('使用本地 CTD 版本','Use a local CTD release');
  $('toxLegal').textContent=lng('科研及教育使用条款','Research and education terms');
  $('toxGet').textContent=lng('下载官方数据表','Download CTD file');
  const custom=$('toxSource').value==='custom';
  const experiment=$('toxSource').value==='experiment';
  $('toxImport').hidden=$('toxPicker').hidden=!toxUsesCTD();
  $('toxUpload').hidden=!$('toxLocal').checked;
  if(toxUsesCTD()){
    if(!toxCatalog&&$('toxRetry').hidden){
      options('toxPollutant',[['',lng('正在读取 CTD 目录…','Loading CTD catalog…')]]);
      loadToxCatalog().catch(()=>{});
    }else if(toxCatalog&&$('toxPollutant').dataset.language!==document.documentElement.lang)toxChemicalList();
    showToxReference();
  }
  $('toxStudy').hidden=!experiment;
  if(experiment)$('toxStudy').lastChild.textContent=lng(' · A549 细胞 · 处理与对照各 3 份。原文采用 CTD，可在上方切换。',' · A549 · 3 treated and 3 controls. Choose CTD above for the paper’s source.');
  $('toxCustom').hidden=!custom;
  $('toxNameLabel').textContent=lng('化学物名称（建议英文）','Chemical name');
  $('toxOriginLabel').textContent=lng('基因集来源及版本或 DOI','Gene set source and release or DOI');
  $('toxTargetLabel').textContent=lng('人类基因符号（首列，每行一个）','Human symbols in the first column');
  $('toxCidLabel').textContent=lng('PubChem CID（自动对接时填写）','PubChem CID for docking');
  $('toxAutoLabel').textContent=lng('自动对接 Hub 蛋白与污染物','Dock the pollutant to hub proteins');
  if(!toxUsesCTD())toxDockOptions();
  $('toxExtras').textContent=lng('补充免疫质控或外部 TF 对接','Add immune QC or external TF docking');
  $('toxQualityLabel').textContent=lng('CIBERSORT 置换 P 值 · TSV','CIBERSORT permutation P · TSV')+' (sample, p)';
  $('toxDockLabel').textContent=lng('外部 TF 对接 · TSV','External TF docking · TSV')+' (tf, pdb, ligand, score, method)';
  $('toxDockNote').textContent=lng('每个 TF 和配体保留一条代表构象，评分单位为 kcal/mol。仅纳入本次匹配的 TF。','Supply one representative pose per TF and ligand in kcal/mol. Only linked TFs are eligible.');
}

function validateToxOptions(){
  if($('toxSource').value==='experiment')return true;
  if(toxUsesCTD()){
    if(!toxChemical()){
      message('researchRunStatus',lng('请从 CTD 目录选择污染物。','Select a pollutant from the CTD catalog.'),true);
      $('toxPollutant').focus();
      return false;
    }
    if(!$('toxLocal').checked)return true;
  }
  $('toxAdvanced').open=true;
  if($('toxSource').value==='custom'&&!$('toxCid').reportValidity())return false;
  const inputs=toxUsesCTD()?['toxCTDFile']:['toxName','toxOrigin','toxTargets'];
  return inputs.every(key=>$(key).reportValidity()&&$(key).value.trim());
}

function toxSettings(profile){
  const ps=toxPolystyreneStudy();
  const dimer=ps&&$('toxDimer').checked;
  const settings={evidence:$('toxSource').value,docking:ps?dimer:$('toxAutoDock').checked,
    separateLigandCID:dimer?toxDimerCID:'',customCID:$('toxSource').value==='custom'?$('toxCid').value.trim():'',scale:profile.scale,type:profile.type,disease:profile.disease,
    grouping:profile.autoContrast||'User-reviewed contrast'};
  if(toxUsesCTD()){
    const item=toxChemical();
    settings.chemicalId=item.id;
    settings.chemical=item.en;
    settings.automatic=!$('toxLocal').checked;
    if(settings.automatic){
      settings.ctdVersion=toxCatalog.version;
      settings.ctdSource=toxCatalog.source;
      settings.ctdReportSHA256=toxCatalog.sha256;
      settings.ctdPanelSHA256=item.sha256;
    }
  }
  return settings;
}

async function restoreToxSettings(profile){
  const choice=profile?.evidence;
  if(!['all','retained','human','experiment','custom'].includes(choice))throw Error('Missing evidence scope.');
  if(!['custom','experiment'].includes(choice)){
    const catalog=await loadToxCatalog();
    const id=profile.chemicalId||'D011137';
    if(!catalog.chemicals.some(x=>x.id===id))throw Error('Unknown CTD ID.');
    $('toxSearch').value='';
    toxChemicalList(id);
  }
  options('toxSource',[[choice,choice]],choice);
  $('toxAutoDock').checked=toxPolystyreneStudy()||profile.docking!==false;
  $('toxDimer').checked=toxPolystyreneStudy()&&profile.docking===true&&profile.separateLigandCID===toxDimerCID;
  $('toxCid').value=profile.customCID||'';
  $('toxLocal').checked=profile.automatic===false;
  $('toxAdvanced').open=!toxUsesCTD()||$('toxLocal').checked;
  for(const key of ['toxCTDFile','toxTargets','toxQuality','toxDock','toxName','toxOrigin'])$(key).value='';
}
