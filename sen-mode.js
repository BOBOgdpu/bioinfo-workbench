'use strict';

const senProtocol={
  stars:0,name:['细胞衰老 + ML 预后','Senescence + ML survival'],
  steps:[
    ['随访与基因覆盖','Follow-up and gene coverage','CellAge · OS'],
    ['共识聚类与样本来源','Consensus clusters and sample composition','ConsensusClusterPlus · PAC · silhouette'],
    ['共表达网络','Co-expression modules','Signed TOM · dynamicTreeCut'],
    ['117 种预后模型组合','117 survival specifications','Nested CV · Harrell C'],
    ['风险分层与临床增益','Risk and clinical comparison','KM · AUC(t) · Brier · DCA'],
    ['表达与通路','Expression and pathways','limma · GO BP · KEGG · Hallmark GSEA'],
    ['免疫微环境与治疗应答','Immune context and response','LM22 · checkpoints · ICI response']
  ]
};
function installSenOptions(){
  $('senOptions').innerHTML=`
    <div class="sen-line"><label id="senLabel" for="senGSE"></label><button class="secondary" type="button" id="senDemo"></button></div>
    <input id="senGSE" type="text" list="tcgaCodes" autocomplete="off" maxlength="16" spellcheck="false">
    <small id="senCohort"></small>
    <small id="senHint"></small>
    <details>
      <summary id="senOptTitle"></summary>
      <label id="senUploadLabel" for="senUpload"></label>
      <input id="senUpload" type="file" accept=".tsv,.txt">
      <small id="senFormat"></small>
      <label for="senUnit" id="senUnitLabel"></label>
      <select id="senUnit"></select>
      <div class="sen-line"><a id="senArticle" href="https://doi.org/10.1038/s41698-025-01260-6" target="_blank" rel="noopener"></a>
      <a href="https://genomics.senescence.info/cells/" target="_blank" rel="noopener">CellAge · HAGR</a></div>
    </details>`;
  $('senDemo').onclick=()=>{
    $('senGSE').value='GSE43378';
    $('senGSE').dispatchEvent(new Event('input',{bubbles:true}));
    $('senGSE').focus();
  };
}
function drawSenOptions(selected,busy,importing,available){
  $('senOptions').hidden=!selected;
  $('senOptions').inert=busy;
  $('rpReuse').closest('label').hidden=selected;
  if(!selected)return;
  for(const field of ['rpEvidence','rpReview','rpContrast','rpOptional','optionalDemo','rpSave','rpCutoffs','rpRuntime','rpScope'])$(field).hidden=true;
  $('rpDataSettings').hidden=importing||state.tcga||plannerSpecies(state.organism)==='human'&&['rna','array'].includes(state.geoTechnology);
  if(!importing&&!state.tcga){
    $('rpEvidence').hidden=false;
    $('rpEvidenceTitle').textContent=lng('免疫分析的表达尺度','Immune input scale');
  }
  $('rpLayout').closest('label').hidden=true;
  $('rpActions').hidden=false;
  drawBulkSource('senescence');
  $('senCohort').textContent=bulkSourceDescription('senescence');
  const project=bulkAccession('senescence')||state.source||'';
  const tcga=!!tcgaProjectCode(project);
  $('senDemo').textContent=lng('示例 GSE43378','Try GSE43378');
  $('senHint').textContent=tcga?
    lng('每位患者保留一份原发肿瘤。自动匹配 TCGA 总生存随访，天数换算为月。上传临床表时优先使用该表。','One primary tumor per participant. TCGA overall survival is matched automatically and converted from days to months. An uploaded clinical table takes priority.'):
    lng('从 GEO 元数据或样本表读取随访。可另行上传临床表，按样本编号匹配。','Read follow-up from GEO or the sample sheet. A separate clinical table can be matched by sample ID.');
  $('senOptTitle').textContent=lng('补充随访与治疗应答（可选）','Follow-up and treatment response (optional)');
  $('senUploadLabel').textContent=tcga?lng('临床 TSV · sample 可填样本或患者编号','Clinical TSV · sample or TCGA participant ID'):lng('按样本 ID 匹配临床表 · TSV','Clinical TSV matched by sample ID');
  $('senFormat').textContent=lng('必填 sample、time（月）、event（死亡 1，删失 0）。可加 patient、age、sex、grade 和 ici_response（应答 1，未应答 0）。','Required: sample, time (months), event (death 1, censored 0). Optional: patient, age, sex, grade, ici_response (response 1, nonresponse 0).');
  $('senUnitLabel').textContent=lng('原始生存时间单位','Source time unit');
  options('senUnit',[['auto',lng('自动识别 · 自定义表默认月','Auto · TSV defaults to months')],['days',lng('天','Days')],['months',lng('月','Months')],['years',lng('年','Years')]],$('senUnit').value||'auto');
  $('senArticle').textContent=lng('方案原文 · Xu 等 ↗','Xu et al. ↗');
  $('rpRecommendation').textContent=!importing&&!available?
    lng('请确认人类物种与表达数据类型。','Confirm human species and assay type.'):
    lng('有至少 5 个可变 CellAge 基因、20 位有效随访患者和 8 例死亡时，比较 117 种预后模型组合。条件不足时保留可用的表达分析。','The 117 survival models require ≥5 variable CellAge genes, ≥20 patients with usable follow-up and ≥8 deaths. Otherwise, only supported expression analyses run.');
}
