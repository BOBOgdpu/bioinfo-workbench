'use strict';

const toxProtocol={
  stars:0,name:['网络毒理学 × 转录组','Network toxicology × transcriptomics'],
  network:400,algorithms:2,top:20,
  steps:[
    ['差异表达与质控','Expression and QC','BH < {alpha} · |log₂FC| ≥ {effect} · PCA'],
    ['关联基因交集与敏感性','Gene overlap and sensitivity','Hypergeometric · BH vs nominal P'],
    ['交集基因功能富集','Overlap enrichment','GO BP / CC / MF + KEGG · BH < 0.05'],
    ['互作网络与枢纽基因','Network and hub genes','STRING ≥ {score} · Degree ∩ MCC · Top {top} · ≤ 8'],
    ['免疫组成与表达关联','Immune context','LM22 · MCP-counter · Spearman · BH < 0.05'],
    ['转录因子注释','Transcription factors','TRRUST · PMID'],
    ['可选的结构证据','Optional structural evidence','TF · PDB · ligand · docking score']
  ]
};
const toxPaper='https://doi.org/10.1016/j.envpol.2026.129582';
const toxCTD='https://ctdbase.org/detail.go?type=chem&acc=D011137';
const toxCitation='Davis AP et al. Comparative Toxicogenomics Database: update 2027. Nucleic Acids Res. 2026. doi:10.1093/nar/gkag1041.';
const toxDemo='GSE24807';

function installToxOptions(){
  $('toxOptions').innerHTML=`
    <div class="tox-byline"><a id="toxArticle" target="_blank" rel="noopener"></a><button type="button" class="secondary" id="toxDemo"></button></div>
    <p id="toxIntro"></p><label><span id="toxLabel"></span><select id="toxSource"></select></label>
    <div id="toxCite"><label><span id="toxCTDLabel"></span><input id="toxCTDFile" type="file" accept=".gz,.tsv" required></label>
    <a id="toxGet" target="_blank" rel="noopener" href="https://ctdbase.org/reports/CTD_chem_gene_ixns.tsv.gz"></a> · <a id="toxCTD" target="_blank" rel="noopener">CTD · D011137</a> · <a target="_blank" rel="noopener" href="https://doi.org/10.1093/nar/gkag1041">Davis et al.</a></div>
    <div id="toxStudy"><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307179" target="_blank" rel="noopener">GSE307179</a> · A549 · 3 + 3 · limma-voom</div>
    <div id="toxCustom"><label><span id="toxNameLabel"></span><input id="toxName" maxlength="75" required></label>
    <label><span id="toxOriginLabel"></span><input id="toxOrigin" maxlength="200" required></label>
    <label><span id="toxTargetLabel"></span><input id="toxTargets" type="file" accept=".txt,.tsv,.csv" required></label></div>
    <details><summary id="toxExtras"></summary><label><span id="toxQualityLabel"></span><input type="file" accept=".tsv,.txt" id="toxQuality"></label>
    <label><span id="toxDockLabel"></span><input type="file" accept=".tsv,.txt" id="toxDock"></label>
    <small id="toxDockNote"></small> <a href="https://cadd.labshare.cn/cb-dock2/" target="_blank" rel="noopener">CB-Dock2</a></details>`;
  $('toxArticle').href=toxPaper;
  $('toxCTD').href=toxCTD;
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
  $('toxIntro').textContent=lng('检验两组人类样本的差异基因是否富集于化学物相关基因集。在上方输入其他 GSE，或载入原文肝组织队列。','Test for chemical gene-set enrichment in a two-group human study. Enter another GSE above or use the paper’s liver cohort.');
  $('toxLabel').textContent=lng('化学物关联基因集','Chemical gene set');
  const current=$('toxSource').value;
  options('toxSource',[
    ['experiment',lng('聚苯乙烯微塑料 · A549 暴露应答（内置）','Polystyrene microplastics · A549 (built-in)')],
    ['all',lng('CTD 聚苯乙烯 · 全部人类符号映射','Polystyrenes · all human mappings')],
    ['retained',lng('CTD 聚苯乙烯 · 人源或高置信一对一同源','Polystyrenes · human or 1:1 orthology')],
    ['human',lng('CTD 聚苯乙烯 · 仅人源证据','Polystyrenes · human evidence only')],
    ['custom',lng('自定义化学物及基因表','Custom chemical and genes')]
  ],current||'experiment');
  $('toxCTDLabel').textContent=lng('载入官方 CTD_chem_gene_ixns.tsv.gz，浏览器自动提取 D011137，无需解压','Select CTD_chem_gene_ixns.tsv.gz for local D011137 extraction');
  $('toxGet').textContent=lng('下载官方数据表','Download CTD file');
  const custom=$('toxSource').value==='custom';
  const experiment=$('toxSource').value==='experiment';
  $('toxCite').hidden=custom||experiment;
  $('toxStudy').hidden=!experiment;
  if(experiment)$('toxStudy').lastChild.textContent=lng(' · A549 细胞 · 处理与对照各 3 份。原文采用 CTD，可在上方切换。',' · A549 · 3 treated and 3 controls. Choose CTD above for the paper’s source.');
  $('toxCustom').hidden=!custom;
  $('toxNameLabel').textContent=lng('化学物名称（建议英文）','Chemical name');
  $('toxOriginLabel').textContent=lng('基因集来源及版本或 DOI','Gene set source and release or DOI');
  $('toxTargetLabel').textContent=lng('人类基因符号（首列，每行一个）','Human symbols in the first column');
  $('toxExtras').textContent=lng('补充已有的免疫质控或对接结果','Add immune QC or docking results');
  $('toxQualityLabel').textContent=lng('CIBERSORT 置换 P 值 · TSV','CIBERSORT permutation P · TSV')+' (sample, p)';
  $('toxDockLabel').textContent=lng('对接结果 · TSV','Docking results · TSV')+' (tf, pdb, ligand, score, method)';
  $('toxDockNote').textContent=lng('每个 TF 和配体保留一条代表构象，评分单位为 kcal/mol。仅纳入本次匹配的 TF。','Supply one representative pose per TF and ligand in kcal/mol. Only linked TFs are eligible.');
}

function validateToxOptions(){
  if($('toxSource').value==='experiment')return true;
  if($('toxSource').value!=='custom')return $('toxCTDFile').reportValidity();
  return ['toxName','toxOrigin','toxTargets'].every(key=>$(key).reportValidity()&&$(key).value.trim());
}

function toxSettings(profile){
  return {evidence:$('toxSource').value,scale:profile.scale,type:profile.type,disease:profile.disease};
}

function restoreToxSettings(profile){
  const choice=profile?.evidence;
  if(!['all','retained','human','experiment','custom'].includes(choice))throw Error('Missing evidence scope.');
  options('toxSource',[[choice,choice]],choice);
  for(const key of ['toxCTDFile','toxTargets','toxQuality','toxDock','toxName','toxOrigin'])$(key).value='';
}
