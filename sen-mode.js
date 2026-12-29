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
    <input id="senGSE" type="text" autocomplete="off" maxlength="16" spellcheck="false">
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
function senRequestedGSE(){
  return $('senGSE').value.trim().toUpperCase();
}
function drawSenOptions(selected,busy){
  $('senOptions').hidden=!selected;
  $('senOptions').inert=busy;
  $('rpReuse').closest('label').hidden=selected;
  if(!selected)return;
  for(const field of ['rpDataSettings','rpEvidence','rpReview','rpContrast','rpOptional','optionalDemo','rpSave','rpCutoffs','rpRuntime','rpScope'])$(field).hidden=true;
  $('rpLayout').closest('label').hidden=true;
  $('rpActions').hidden=false;
  $('rpRun').disabled=busy;
  $('senLabel').textContent=lng('人类 Bulk 数据集','Human bulk cohort');
  $('senGSE').placeholder=state.matrix?state.source:lng('输入 GSE 编号','GSE accession');
  $('senDemo').textContent=lng('示例 GSE43378','Try GSE43378');
  $('senHint').textContent=lng('单个队列即可运行。自动读取总生存时间和结局。至少 20 例有效随访、8 例死亡时，比较 117 种组合（20 种直接建模，97 种先筛选再建模）。','One cohort. We read overall survival and vital status automatically. With ≥20 patients and ≥8 deaths we evaluate 117 combinations (20 direct, 97 two-stage).');
  $('senOptTitle').textContent=lng('补充随访与治疗应答（可选）','Follow-up and treatment response (optional)');
  $('senUploadLabel').textContent=lng('按样本 ID 匹配临床表 · TSV','Clinical TSV matched by sample ID');
  $('senFormat').textContent=lng('必填 sample、time（月）、event（死亡 1，删失 0）。可加 patient、age、sex、grade 和 ici_response（应答 1，未应答 0）。','Required: sample, time (months), event (death 1, censored 0). Optional: patient, age, sex, grade, ici_response (response 1, nonresponse 0).');
  $('senUnitLabel').textContent=lng('原始生存时间单位','Source time unit');
  options('senUnit',[['auto',lng('自动识别 · 自定义表默认月','Auto · TSV defaults to months')],['days',lng('天','Days')],['months',lng('月','Months')],['years',lng('年','Years')]],$('senUnit').value||'auto');
  $('senArticle').textContent=lng('方案原文 · Xu 等 ↗','Xu et al. ↗');
  $('rpRecommendation').classList.remove('needs-data');
  $('rpRecommendation').textContent=lng('随访不足时跳过预后建模，以全部可用样本进行表达聚类，核对原始分组构成，并在样本量允许时做组内敏感性分析。免疫治疗应答率仅依据实际结局计算。','With insufficient follow-up, all eligible samples enter expression clustering. We check the input groups and repeat contrasts within a group when supported. Response rates require documented immunotherapy outcomes.');
}
