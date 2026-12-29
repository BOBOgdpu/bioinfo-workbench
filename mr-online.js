'use strict';

const mrGateway='https://transcriptome-opengwas-gateway.paperyaster64.chatgpt.site';
$('mrPanel').querySelector('summary').insertAdjacentHTML('afterend',`
<form id="mrOnlineForm">
  <h3 data-zh="从 OpenGWAS 运行基因表达 MR" data-en="Run gene expression MR from OpenGWAS"></h3>
  <div class="settings"><label><span data-zh="研究疾病（可从数据集识别，也可修改）" data-en="Disease (for outcome suggestions)"></span><input id="mrDisease" placeholder="如 2 型糖尿病 / type 2 diabetes" maxlength="100"></label>
  <button type="button" id="mrFindOutcome" data-zh="查找 GWAS 结局" data-en="Find GWAS outcomes"></button>
  </div><div id="mrOutcomeChoices" class="actions"></div><p id="mrOutcomeStatus" role="status"></p>
  <div class="settings">
    <label><span data-zh="人类基因符号或 Ensembl ID（最多 200 个）" data-en="Human gene symbols or Ensembl IDs (up to 200)"></span><textarea id="mrGene" placeholder="ADAMTS5, IL6" required maxlength="16000" rows="2"></textarea></label>
    <label><span data-zh="结局 GWAS ID" data-en="Outcome GWAS ID"></span><input id="mrOutcome" placeholder="ieu-a-7" list="mrOutcomes" required maxlength="80"></label>
    <datalist id="mrOutcomes"></datalist>

  </div>
  <details><summary data-zh="工具变量阈值" data-en="Instrument thresholds"></summary>
    <div class="settings">
      <label><span data-zh="暴露 eQTL P 值上限" data-en="Maximum exposure eQTL P"></span><input id="mrP" type="number" min="1e-300" max=".01" step="any" value="5e-8" required></label>
      <label>LD r²<input id="mrR2" type="number" min=".0001" max=".99" step="any" value=".001" required></label>
      <label><span data-zh="LD 窗口（kb）" data-en="LD window (kb)"></span><input id="mrKb" type="number" min="1" max="10000" value="5000" required></label>
      <label><span data-zh="最小 F 统计量" data-en="Minimum F statistic"></span><input id="mrOnlineF" type="number" min="0" step="any" value="10" required></label>
    </div>
  </details>
  <p data-zh="暴露取自 eQTLGen 全血，按 EUR 参考做 LD 筛选。请核对结局人群。结局 P 值不参与工具选择。" data-en="Exposure uses eQTLGen whole blood with EUR LD clumping. Check outcome ancestry. Outcome P values are not used to select instruments."></p>
  <div class="actions"><button type="submit" data-zh="查询并运行 MR" data-en="Fetch and run MR"></button>
  <button type="button" class="secondary" id="mrExportR" data-zh="下载本地批量 R 脚本" data-en="Download local R batch script"></button></div>
  <p data-zh="网关连接失败或基因较多时，可下载 R 脚本，在可连接 OpenGWAS 的电脑上运行。脚本不包含令牌。" data-en="For large batches or gateway connection failures, download the script and run it on a machine that can reach OpenGWAS. The export contains no token."></p>
</form>`);
$('mrPanel').before(Object.assign(document.createElement('section'),{id:'openGwasConnection'}));
$('openGwasConnection').innerHTML=`<h3>OpenGWAS</h3><div class="settings">
    <label><span data-zh="OpenGWAS API 令牌（仅当前页面）" data-en="OpenGWAS API token (this page only)"></span><input id="mrToken" type="password" autocomplete="off" maxlength="4090"></label>
<p class="subtle" id="mrTokenHint"></p><button type="button" id="mrCheckToken" data-zh="测试 OpenGWAS 连接" data-en="Test OpenGWAS connection"></button>
</div><p id="mrConnection" role="status"></p><p><a href="https://api.opengwas.io/profile/" rel="noopener noreferrer" target="_blank" data-zh="在 OpenGWAS 获取 JWT" data-en="Get a JWT from OpenGWAS"></a></p>`;
const localMr=$('mrForm');
const localBox=document.createElement('details');
localBox.innerHTML='<summary data-zh="使用本地 SNP 文件" data-en="Use local SNP files"></summary>';
for(const node of [localMr.previousElementSibling.previousElementSibling,localMr.previousElementSibling,localMr]){
  if(node.id==='mrOnlineForm')continue;
  if(!localBox.isConnected)node.before(localBox);
  localBox.append(node);
}
$('mrTable').before(Object.assign(document.createElement('p'),{id:'mrStudyInfo'}));
const mrExtra=document.createElement('div');
mrExtra.className='figure-grid';
mrExtra.innerHTML=['Scatter','Funnel','LeaveOneOut'].map(name=>`<div id="mr${name}Box" hidden><div class="plot"><canvas id="mr${name}" width="1440" height="1440" aria-label="MR ${name}"></canvas></div><div class="actions" data-plot="mr${name}"></div></div>`).join('');
$('mrTable').before(mrExtra);
for(const actions of mrExtra.querySelectorAll('[data-plot]'))bindFigureDownloads(actions);
geneticsLanguage();

function renderTokenHint(){
  $('mrTokenHint').textContent=lng('在这里粘贴 OpenGWAS JWT，然后点击测试连接。刷新页面后需要重新输入。','Paste your OpenGWAS JWT here, then test the connection. Enter it again after refreshing.');
}
$('language').addEventListener('click',renderTokenHint);
renderTokenHint();

function enteredGwasToken(value=$('mrToken').value){
  const token=value.trim().replace(/^Bearer\s+/i,'');
  if(!/^[\w-]+\.[\w-]+\.[\w-]+$/.test(token))
    throw Error(lng('请在上方粘贴 OpenGWAS JWT 令牌（通常有三段，以点分隔）。','Paste an OpenGWAS JWT above (three dot-separated sections).'));
  try{
    const claims=JSON.parse(atob(token.split('.')[1].replace(/-/g,'+').replace(/_/g,'/')));
    if(Number.isFinite(claims.exp)&&claims.exp<=Date.now()/1000)
      throw Object.assign(Error(lng('此 JWT 已过期。请到 OpenGWAS 重新生成。','This JWT has expired. Generate a new one in OpenGWAS.')),{expired:true});
  }catch(error){if(error.expired)throw error;}
  return token;
}
async function openGwas(route,body,token){
  let res;
  try{
    res=await fetch(mrGateway+'/'+route,{method:'POST',signal:AbortSignal.timeout(65000),
      headers:{...(token?{Authorization:'Bearer '+token}:{}),'Content-Type':'application/json'},body:JSON.stringify(body)});
  }catch{throw Object.assign(Error(lng('浏览器无法访问网关。请检查网页域名是否已授权、网络是否可达，或使用本地 R 脚本。','Cannot reach the gateway. Check the allowed website origin and network, or use the local R script.')),{stopBatch:true});}
  if(res.status===502||res.status===504){
    const reason=(await res.json().catch(()=>({}))).error;
    const hint=reason==='upstream_timeout'?lng('OpenGWAS 响应超时。','OpenGWAS timed out.'):
      reason==='upstream_service'?lng('OpenGWAS 服务返回错误。','OpenGWAS returned a service error.'):
      lng('站点网关到 OpenGWAS 的连接失败，令牌尚未验证。','The gateway could not reach OpenGWAS; the token was not validated.');
    throw Object.assign(Error(hint),{stopBatch:true});
  }

  if(res.status===401||res.status===403)throw Object.assign(Error(lng('OpenGWAS 令牌无效、已过期或无权访问该数据集。','The OpenGWAS token is invalid, expired or lacks study access.')),{stopBatch:true});
  if(res.status===429)throw Object.assign(Error(lng('OpenGWAS 查询额度已用完，请稍后重试。','OpenGWAS quota exhausted. Try again later.')),{stopBatch:true});
  if(!res.ok)throw Error(lng('OpenGWAS 查询失败','OpenGWAS request failed')+' ('+res.status+', '+route+').');
  return res.json();
}
let mrGeneIndex;
function loadMrGeneIndex(){
  if(!mrGeneIndex)mrGeneIndex=response('tcga-symbols.json').then(r=>r.json()).then(map=>{
    const index=new Map();
    for(const [id,symbol] of Object.entries(map))index.set(symbol,index.has(symbol)?null:id);
    return index;
  }).catch(error=>{mrGeneIndex=null;throw error;});
  return mrGeneIndex;
}
async function mrExposure(input){
  if(/^eqtl-a-ENSG\d{11}$/i.test(input))return 'eqtl-a-'+input.slice(7).toUpperCase();
  if(/^ENSG\d{11}$/i.test(input))return 'eqtl-a-'+input.toUpperCase();
  const id=(await loadMrGeneIndex()).get(input.toUpperCase());
  if(!id)throw Error(lng('基因符号无法唯一映射，请输入人类 Ensembl 基因 ID。','Gene mapping is missing or ambiguous. Enter a human Ensembl gene ID.'));
  return 'eqtl-a-'+id;
}
function mrApiRows(items,id){
  const found=new Map(),duplicates=new Set();
  for(const item of items){
    if(item.id&&item.id!==id)continue;
    const snp=String(item.rsid??'').toLowerCase(),a=String(item.ea??'').toUpperCase(),b=String(item.nea??'').toUpperCase();
    const beta=Number(item.beta),se=Number(item.se);
    if(!/^rs\d+$/.test(snp)||!complements[a]||!complements[b]||a===b||item.beta==null||!Number.isFinite(beta)||!Number.isFinite(se)||se<=0)continue;
    if(found.has(snp))duplicates.add(snp);
    found.set(snp,{id:snp,a,b,beta,se,pvalue:item.p==null?null:Number(item.p),chr:String(item.chr??item.chromosome??'').replace(/^chr/i,'').toUpperCase(),pos:Number(item.position??item.pos)});
  }
  for(const snp of duplicates)found.delete(snp);
  return found;
}
const batchPanel=document.createElement('section');
batchPanel.hidden=true;
batchPanel.innerHTML='<p id="mrCandidateSummary"></p><div id="mrColocCandidates" class="actions"></div><div id="mrBatchTable" class="table"></div><label><span data-zh="查看单基因图表" data-en="View plots for a gene"></span><select id="mrBatchGene"></select></label><div class="actions"><button type="button" id="mrBatchDownload" class="secondary" data-zh="下载多基因结果表" data-en="Download batch results"></button></div>';
$('mrResult').before(batchPanel);
localMr.addEventListener('submit',()=>{batchPanel.hidden=true;});
const diseaseNames=new Map([
  ['2型糖尿病','type 2 diabetes'],['糖尿病','type 2 diabetes'],['高血压','hypertension'],
  ['冠心病','coronary artery disease'],['冠状动脉疾病','coronary artery disease'],['哮喘','asthma'],
  ['乳腺癌','breast cancer'],['结直肠癌','colorectal cancer'],['阿尔茨海默病','alzheimer'],
  ['帕金森病','parkinson'],['脂肪肝','fatty liver'],['代谢相关脂肪性肝病','fatty liver'],
  ['膀胱癌','bladder cancer'],['膀胱尿路上皮癌','bladder cancer'],
  ['肝纤维化','liver fibrosis'],['抑郁症','depression'],['类风湿关节炎','rheumatoid arthritis']
]);
async function gwasButton(button,work){
  button.disabled=true;
  message('mrConnection',lng('正在查询 OpenGWAS…','Querying OpenGWAS…'));
  try{await work(enteredGwasToken());}
  catch(error){message('mrConnection',error.message,true);}
  finally{button.disabled=false;}
}
$('mrCheckToken').onclick=()=>gwasButton($('mrCheckToken'),async token=>{
  await openGwas('user',{},token);
  message('mrConnection',lng('已连接，OpenGWAS 已验证此令牌。','Connected. OpenGWAS accepted the token.'));
});
const curatedGwas={
  'breast cancer':[
    {id:'finn-b-C3_BREAST_EXALLC',trait:'Breast cancer (other cancers excluded, FinnGen R5)',population:'European',ncase:8401,ncontrol:99321},
    {id:'finn-b-C3_BREAST_HERPLUS',trait:'HER-positive breast cancer (FinnGen R5)',population:'European',ncase:4263,ncontrol:119039}
  ],
  'colorectal cancer':[
    {id:'finn-b-C3_COLORECTAL',trait:'Colorectal cancer (FinnGen R5)',population:'European',ncase:3022,ncontrol:215770},
    {id:'finn-b-C3_COLON',trait:'Colon cancer only (FinnGen R5)',population:'European',ncase:1803,ncontrol:216989},
    {id:'finn-b-C3_RECTUM',trait:'Rectal cancer only (FinnGen R5)',population:'European'}
  ],
  'bladder cancer':[
    {id:'finn-b-C3_BLADDER',trait:'Malignant neoplasm of bladder (FinnGen R5)',population:'European',ncase:1115,ncontrol:217677},
    {id:'ieu-b-4874',trait:'Bladder cancer (UK Biobank, Burrows)',population:'European',ncase:1279,ncontrol:372016},
    {id:'ukb-b-8193',trait:'Self-reported bladder cancer (UK Biobank)',population:'European',sample_size:462933}
  ]
};
const tcgaDiseases={
  ACC:'adrenocortical carcinoma', BLCA:'bladder cancer', BRCA:'breast cancer',
  CESC:'cervical cancer', CHOL:'cholangiocarcinoma', COAD:'colorectal cancer',
  DLBC:'diffuse large B-cell lymphoma', ESCA:'esophageal cancer', GBM:'glioblastoma',
  HNSC:'head and neck cancer', KICH:'chromophobe renal cell carcinoma',
  KIRC:'clear cell renal cell carcinoma', KIRP:'papillary renal cell carcinoma',
  LAML:'acute myeloid leukemia', LGG:'glioma', LIHC:'hepatocellular carcinoma',
  LUAD:'lung adenocarcinoma', LUSC:'lung squamous cell carcinoma', MESO:'mesothelioma',
  OV:'ovarian cancer', PAAD:'pancreatic cancer', PCPG:'pheochromocytoma',
  PRAD:'prostate cancer', READ:'colorectal cancer', SARC:'sarcoma', SKCM:'cutaneous melanoma',
  STAD:'gastric cancer', TGCT:'testicular cancer', THCA:'thyroid cancer',
  THYM:'thymoma', UCEC:'endometrial cancer', UCS:'uterine carcinosarcoma', UVM:'uveal melanoma'
};
function researchDisease(){
  if(state.organism&&!/Homo sapiens/i.test(state.organism))return '';
  const source=state.source||'';
  if(state.tcga&&source.startsWith('TCGA-'))return tcgaDiseases[source.slice(5)]||'';
  const title=state.geoTitle||(source==='GSE15605'?'cutaneous melanoma':'');
  const matches=[
    ['bladder cancer',/bladder (?:cancer|carcinoma)|膀胱癌/i],
    ['breast cancer',/breast (?:cancer|carcinoma)|乳腺癌/i],
    ['colorectal cancer',/(?:colorectal|colon|rectal) (?:cancer|carcinoma|adenocarcinoma)|结直肠癌/i],
    ['cutaneous melanoma',/\b(?:cutaneous|skin) melanoma|皮肤黑色素瘤/i],
    ['type 2 diabetes',/type (?:2|II) diabetes|2型糖尿病/i],
    ['fatty liver',/fatty liver disease|steatotic liver disease|脂肪肝/i],
    ...Object.values(tcgaDiseases).map(label=>[label,new RegExp('\\b'+label+'\\b','i')])
  ];
  const diseases=new Set(matches.filter(([,pattern])=>pattern.test(title)).map(([disease])=>disease));
  return diseases.size===1?[...diseases][0]:'';
}
let lastDiseaseContext='',suggestedOutcome='';
function renderOutcomeChoices(studies,query){
  $('mrOutcomeChoices').replaceChildren();
  options('mrOutcomes',studies.map(({id,trait})=>[id,trait]));
  for(const study of studies){
    const box=document.createElement('span');
    const button=document.createElement('button');
    button.type='button';button.className='secondary';
    button.textContent=[study.id,study.trait,study.population,
      study.ncase&&study.ncontrol?`${study.ncase.toLocaleString()} cases / ${study.ncontrol.toLocaleString()} controls`:study.sample_size?'n='+study.sample_size:''].filter(Boolean).join(' · ');
    button.onclick=()=>{
      if(personalWorkspace&&$('mrOutcome').value!==study.id)clearGeneticReport('mr');
      $('mrOutcome').value=suggestedOutcome=study.id;
      message('mrOutcomeStatus',lng('已选结局 ','Selected outcome ')+study.id);
    };
    const source=document.createElement('a');
    source.href='https://opengwas.io/datasets/'+encodeURIComponent(study.id)+'/';
    source.target='_blank';source.rel='noopener noreferrer';
    source.textContent=lng('查看研究','Study details');
    box.append(button,' ',source);
    $('mrOutcomeChoices').append(box);
  }
  const link=document.createElement('a');
  link.href='https://opengwas.io/datasets/?trait__icontains='+encodeURIComponent(query);
  link.target='_blank';link.rel='noopener noreferrer';
  link.textContent=lng('查看 OpenGWAS 的更多结局','Find more outcomes in OpenGWAS');
  $('mrOutcomeChoices').append(link);
}
$('mrFindOutcome').onclick=async()=>{
  const button=$('mrFindOutcome'),term=$('mrDisease').value.trim()||researchDisease();
  const query=(diseaseNames.get(term.replace(/\s/g,''))||term).toLowerCase();
  if(!query||/[^\x00-\x7F]/.test(query)){
    message('mrOutcomeStatus',lng('请输入疾病英文名，或使用常见中文疾病名称。','Enter an English disease name.'),true);
    return;
  }
  $('mrDisease').value=term;
  const curated=curatedGwas[query]||[];
  renderOutcomeChoices(curated,query);
  if(curated.length){
    message('mrOutcomeStatus',lng('已列出已核验的候选。点击一项即可填入 ID，请先核对表型定义与人群。','Verified candidates are listed. Click one to fill its ID after checking phenotype and ancestry.'));
    return;
  }
  button.disabled=true;
  try{
    if(!$('mrToken').value.trim()){
      message('mrOutcomeStatus',lng('可在公开目录搜索。输入令牌可在工作台内搜索更多研究。','Browse the public catalog, or enter a token to search more studies here.'));
      return;
    }
    const matches=await openGwas('catalog',{query},enteredGwasToken());
    if((diseaseNames.get($('mrDisease').value.trim().replace(/\s/g,''))||$('mrDisease').value.trim()).toLowerCase()!==query)return;
    renderOutcomeChoices(matches,query);
    message('mrOutcomeStatus',matches.length?lng('点击一项填入 ID。请核对表型与人群。','Click a study to fill its ID. Check phenotype and ancestry.'):
      lng('没有匹配结局，可换一个英文疾病名。','No matching outcomes. Try another English disease name.'));
  }catch(error){message('mrOutcomeStatus',error.message,true);}
  finally{button.disabled=false;}
};
function prefillGwasOutcomes(){
  const context=[state.source||'',state.geoTitle||''].join('|');
  if(context===lastDiseaseContext)return;
  if($('mrOutcome').value===suggestedOutcome)$('mrOutcome').value='';
  suggestedOutcome='';
  lastDiseaseContext=context;
  const query=researchDisease();
  $('mrDisease').value=query;
  $('mrOutcomeChoices').replaceChildren();
  $('mrOutcomes').replaceChildren();
  if(query){
    $('mrFindOutcome').click();
    $('mrOutcomeStatus').prepend(lng(`从 ${state.source} 推测疾病为 ${query}，请核对。 `,`Suggested from ${state.source}: ${query}. Please confirm. `));
  }else message('mrOutcomeStatus',lng('可输入研究疾病查找结局，或直接填写已知 GWAS ID。','Enter a disease to find outcomes, or enter a known GWAS ID.'));
}
const studyList=info=>Array.isArray(info)?info:Object.entries(info||{}).map(([id,item])=>({...item,id:item?.id||id}));
function enteredMrGenes(){
  const genes=[...new Set($('mrGene').value.split(/[\s,，、;；]+/).filter(Boolean).map(g=>g.toUpperCase()))];
  if(!genes.length||genes.length>200||genes.some(g=>! /^[A-Z0-9][A-Z0-9.-]{0,44}$/.test(g)))
    throw Error(lng('请输入 1–200 个有效的基因符号或 Ensembl ID。','Enter 1–200 valid gene symbols or Ensembl IDs.'));
  return genes;
}
$('mrExportR').onclick=async()=>{
  try{
    const genes=enteredMrGenes(),outcome=$('mrOutcome').value.trim();
    if(!/^[A-Za-z0-9_.-]{1,80}$/.test(outcome))throw Error(lng('请先填有效的结局 GWAS ID。','Enter a valid outcome GWAS ID.'));
    if(!$('mrOnlineForm').querySelector('#mrP').checkValidity()||!['mrR2','mrKb','mrOnlineF'].every(id=>$(id).checkValidity()))
      throw Error(lng('请检查工具变量参数。','Check instrument-selection settings.'));
    const config=Object.fromEntries([['p1','mrP'],['r2','mrR2'],['kb','mrKb'],['min_f','mrOnlineF']].map(([key,id])=>[key,$(id).valueAsNumber]));
    await loadMrGeneIndex();
    const [template,mapped]=await Promise.all([
      response('mr-batch.R').then(r=>r.text()),
      Promise.all(genes.map(g=>mrExposure(g).catch(()=>null)))
    ]);
    const vector=items=>'c('+items.map(v=>v===null?'NA_character_':JSON.stringify(v)).join(', ')+')';
    const script=template.replace(/^genes <- .*$/m,'genes <- '+vector(genes))
      .replace(/^outcome <- .*$/m,'outcome <- '+JSON.stringify(outcome))
      .replace(/^p1 <- .*$/m,'p1 <- '+config.p1)
      .replace(/^r2 <- .*$/m,'r2 <- '+config.r2)
      .replace(/^kb <- .*$/m,'kb <- '+config.kb)
      .replace(/^min_f <- .*$/m,'min_f <- '+config.min_f)
      .replace('rep(NA_character_, length(genes))',vector(mapped));
    showDownload(null,new File([script],'run-mr.R',{type:'text/plain'}),lng);
    message('mrStatus',lng('已生成 R 脚本。基因映射失败的记录为 unmapped。','The script is ready. Missing gene mappings are reported as unmapped.'));
  }catch(error){message('mrStatus',error.message,true);}
};
$('mrOnlineForm').onsubmit=async event=>{
  event.preventDefault();
  const matrix=state.matrix;
  const outcome=$('mrOutcome').value.trim();
  const pval=Number($('mrP').value),r2=Number($('mrR2').value),kb=Number($('mrKb').value),f=Number($('mrOnlineF').value);
  const controls=[...event.currentTarget.elements,...localMr.elements];
  controls.forEach(c=>c.disabled=true);
  $('mrResult').hidden=true;
  batchPanel.hidden=true;
  try{
    const token=enteredGwasToken();
    const genes=enteredMrGenes();
    const [out]=studyList(await openGwas('gwasinfo',{id:[outcome]},token)).filter(s=>s.id===outcome);
    if(state.matrix!==matrix)return;
    if(!out)throw Error(lng('未找到这个结局 GWAS ID。','Outcome GWAS ID not found.'));
    const batch=[],plots=[];
    for(const [index,gene] of genes.entries()){
      if(state.matrix!==matrix)return;
      message('mrStatus',lng('正在分析 ','Analyzing ')+gene+' ('+(index+1)+'/'+genes.length+')');
      try{
        const exposure=await mrExposure(gene);
        if(exposure===outcome)throw Error(lng('暴露与结局必须为不同的数据集。','Select different exposure and outcome datasets.'));
        const info=studyList(await openGwas('gwasinfo',{id:[exposure]},token));
        if(!info.some(s=>s.id===exposure))throw Error(lng('找不到该基因的 eQTL 数据。','eQTL dataset not found.'));
        const hits=await openGwas('tophits',{id:[exposure],pval,r2,kb},token);
        const exp=mrApiRows(hits,exposure),variants=[...exp.keys()];
        if(!variants.length)throw Error(lng('当前阈值下未找到可用工具 SNP。','No usable instruments at the current thresholds.'));
        if(variants.length>500)throw Error(lng('工具 SNP 超过 500 个，请收紧暴露 P 值阈值。','More than 500 instruments. Use a stricter exposure P threshold.'));
        const assoc=await openGwas('associations',{id:[outcome],variant:variants},token);
        const rows=sharedVariants(exp,mrApiRows(assoc,outcome),false);
        const result=mrEstimate(rows,f);
        batch.push([gene,exposure,outcome,result.method,result.instruments.length,result.beta,result.low,result.high,result.p,'']);
        plots.push({gene,exposure,result,matched:rows.length});
      }catch(error){
        batch.push([gene,'',outcome,'','','','','','',error.message]);
        if(error.stopBatch)break;
      }
    }
    if(state.matrix!==matrix)return;
    for(const gene of genes.slice(batch.length))batch.push([gene,'',outcome,'','','','','','',lng('未运行','Not run')]);
    plots.sort((a,b)=>a.result.p-b.result.p);
    const qByGene=new Map();
    let adjusted=1;
    for(let i=plots.length-1;i>=0;i--){
      const plot=plots[i];
      adjusted=Math.min(adjusted,plot.result.p*genes.length/(i+1));
      qByGene.set(plot.gene,adjusted);
    }
    const candidates=plots.filter(plot=>qByGene.get(plot.gene)<=.05);
    const header=['Gene','Exposure ID','Outcome ID','Method','SNPs','Beta','95% CI lower','95% CI upper','P','BH FDR','Status'];
    const results=batch.map(row=>[...row.slice(0,9),qByGene.get(row[0])??'',row[9]]);
    table('mrBatchTable',header,results.map(row=>row.map(v=>typeof v==='number'?fmt(v):v)));
    $('mrBatchDownload').onclick=()=>saveTsv('mrBatchDownload',[header,...results],'mr-batch.tsv');
    message('mrCandidateSummary',lng(
      `有 ${candidates.length} 个基因达到 MR 的 BH FDR ≤ 0.05（按提交的 ${genes.length} 个基因校正）。下方按 MR P 值排序，可选择候选进入共定位。`,
      `${candidates.length} genes passed MR BH FDR ≤ 0.05 (adjusted over ${genes.length} submitted genes). Select a candidate below for colocalization.`
    ));
    const select=$('mrBatchGene');
    options('mrBatchGene',plots.map((p,i)=>[String(i),p.gene+' · FDR '+fmt(qByGene.get(p.gene))]));
    $('mrToColoc').hidden=!plots.length;
    select.parentElement.hidden=!plots.length;
    select.onchange=()=>{
      const {gene,exposure,result,matched}=plots[Number(select.value)];
      for(const panel of $('mrResult').querySelectorAll('.file-ready'))clearDownload(panel);
      reportGenetics('mr',result,matched,[f],'online');
      $('mrStudyInfo').textContent=`${gene} · ${exposure} → ${out.trait||outcome} (${outcome})${out.population?' · '+out.population:''}`;
      const [columns,values]=geneticResults.mr.summary;
      columns.push('gene','exposure_id','outcome_id','outcome_trait','outcome_population','exposure_p_threshold','ld_r2','ld_kb','ld_population','batch_BH_FDR');
      values.push(gene,exposure,outcome,out.trait||'',out.population||'',pval,r2,kb,'EUR',qByGene.get(gene));
      $('mrToColoc').onclick=()=>{
        transferMrToColoc({gene,exposure,outcome,result});
      };
      $('mrResult').hidden=false;
    addFlow(['孟德尔随机化','Mendelian randomization'],'GWAS → MR');
    };
    $('mrColocCandidates').replaceChildren(...candidates.slice(0,10).map(plot=>{
      const button=document.createElement('button');
      button.type='button';
      button.className='secondary';
      button.textContent=lng(`${plot.gene} 做共定位`,`Colocalize ${plot.gene}`);
      button.onclick=()=>{
        select.value=String(plots.indexOf(plot));
        select.onchange();
        transferMrToColoc({...plot,outcome});
      };
      return button;
    }));
    if(plots.length)select.onchange();
    batchPanel.hidden=false;
    message('mrStatus',lng(`已完成 ${plots.length} / ${genes.length} 个基因，详细状态见下表。`,`Completed ${plots.length} / ${genes.length} genes. See the table for details.`),!plots.length);
  }catch(error){if(state.matrix===matrix)message('mrStatus',error.message,true);}
  finally{controls.forEach(c=>c.disabled=false);}
};

const mrToColoc=document.createElement('button');
mrToColoc.type='button';
mrToColoc.id='mrToColoc';
mrToColoc.className='secondary';
mrToColoc.dataset.zh='用此基因做共定位';
mrToColoc.dataset.en='Colocalize this gene';
mrToColoc.hidden=true;
$('mrStudyInfo').after(mrToColoc);
localMr.addEventListener('submit',()=>{mrToColoc.hidden=true;});

function transferMrToColoc({gene,exposure,outcome,result}){
  if(personalWorkspace)clearGeneticReport('coloc');
  $('colocStudy1').value=exposure;
  $('colocStudy2').value=outcome;
  const lead=[...result.instruments].sort((a,b)=>b.f-a.f)
    .find(r=>/^(?:[1-9]|1\d|2[0-2]|X|Y)$/.test(r.chr)&&Number.isSafeInteger(r.pos)&&r.pos>0);
  $('colocLocus').value=lead?`${lead.chr}:${Math.max(1,lead.pos-250000)}-${lead.pos+250000}`:'';
  $('colocOnlineForm').dataset.mrRegion=[$('colocStudy1').value,$('colocStudy2').value,$('colocLocus').value].join('|');
  $('colocOnlineForm').dataset.lead=lead?.snp||'';
  $('colocPanel').open=true;
  colocUpload.open=false;
  $('colocPanel').scrollIntoView({block:'start'});
  message('colocStatus',lead?lng(`已带入 ${gene} 的两项研究。请核对以 ${lead.snp} 为中心的 GRCh37 窗口。令牌有效时，直接点「下载并运行共定位」，无需上传文件。`,`Studies for ${gene} were carried over. Verify the GRCh37 window centered on ${lead.snp}, then choose Fetch and run colocalization. No files are needed when the token is valid.`):
    lng(`已带入 ${gene} 的两项研究。工具 SNP 缺少可用坐标，请填写 GRCh37 区域。`,`Studies for ${gene} were carried over. Enter a GRCh37 region because instrument coordinates are unavailable.`));
}
const colocLocal=$('colocForm');
colocLocal.insertAdjacentHTML('beforebegin',`
<form id="colocOnlineForm">
  <h3 data-zh="从 MR 结果在线运行共定位" data-en="Run online colocalization from an MR result"></h3>
  <p data-zh="从 MR 结果带入基因后，确认下方两个研究 ID 和 GRCh37 区域。使用上方的有效 OpenGWAS 令牌，点击「下载并运行共定位」，即可生成区域曼哈顿图和后验概率图，无需上传文件。" data-en="After carrying a gene over from MR, check both study IDs and the GRCh37 locus. With a valid OpenGWAS token above, click Fetch and run colocalization to generate a regional Manhattan plot and posterior probabilities. No uploads are needed."></p>
  <div class="settings">
    <label><span data-zh="性状 1：基因表达 eQTL ID" data-en="Trait 1: gene expression eQTL ID"></span><input id="colocStudy1" required maxlength="80"></label>
    <label><span data-zh="性状 2：疾病结局 GWAS ID" data-en="Trait 2: outcome GWAS ID"></span><input id="colocStudy2" required maxlength="80"></label>
    <label><span data-zh="GRCh37 位点（染色体:起点-终点，最多 500 kb）" data-en="GRCh37 locus (chr:start-end, up to 500 kb)"></span><input id="colocLocus" placeholder="7:105400000-105900000" required maxlength="32"></label>
  </div>
  <p data-zh="使用上方的 OpenGWAS 令牌。按同一区域取两项性状的 SNP；不筛选显著 SNP，也不使用代理 SNP。可在「共定位先验参数」中调整模型。" data-en="Uses the OpenGWAS token above. Fetches both traits across the same locus without filtering for significance or using proxies. Adjust priors in the colocalization settings if needed."></p>
  <button type="button" class="secondary" id="colocExportR" data-zh="下载区域统计 R 脚本" data-en="Download regional statistics script"></button>
  <button type="submit" data-zh="下载并运行共定位" data-en="Fetch and run colocalization"></button>
</form>`);
const colocPriors=document.createElement('details');
colocPriors.innerHTML='<summary data-zh="共定位先验参数（在线与本地共用）" data-en="Colocalization priors (online and local)"></summary>';
const colocPriorInputs=['P1','P2','P12','SD1','SD2'].map(key=>$('coloc'+key));
const priorFields=document.createElement('div');
priorFields.className='settings';
priorFields.append(...colocPriorInputs.map(field=>field.closest('label')));
colocPriors.append(priorFields);
const colocUpload=document.createElement('details');
colocUpload.innerHTML='<summary data-zh="手动上传区域统计（可选）" data-en="Upload regional statistics (optional)"></summary><p data-zh="仅在已有两份区域 TSV 或在线下载失败时使用。性状 1 上传基因表达 eQTL 区域统计，性状 2 上传疾病 GWAS 同一区域统计。若用上面的 R 脚本，将 trait1.tsv 和 trait2.tsv 分别传到两个框。两份文件须使用相同基因组版本，并覆盖同一片区域的 SNP。" data-en="Use this when you already have two regional TSVs or online retrieval fails. Upload the gene-expression eQTL region as trait 1 and the disease GWAS for the same region as trait 2. The R script produces trait1.tsv and trait2.tsv. Both files need the same genome build and dense coverage of the same region."></p><p><code>snp · effect_allele · other_allele · beta · se · chr · pos</code></p>';
colocLocal.before($('colocStatus'),colocPriors,colocUpload);
colocUpload.append(colocLocal);
const colocFiles=document.createElement('div');
colocFiles.id='colocFetchedFiles';
colocFiles.className='actions';
$('colocResult').append(colocFiles);
colocLocal.addEventListener('submit',()=>colocFiles.replaceChildren());
function clearGeneticReport(kind){
  const result=$(kind+'Result');
  if(kind==='mr'){
    batchPanel.hidden=true;
    mrToColoc.hidden=true;
    $('mrBatchGene').replaceChildren();
    $('mrBatchGene').onchange=null;
    $('mrBatchDownload').onclick=null;
    $('mrColocCandidates').replaceChildren();
  }else colocFiles.replaceChildren();
  message(kind+'Status','');
  if(!geneticResults[kind])return;
  delete geneticResults[kind];
  result.hidden=true;
  for(const panel of result.querySelectorAll('.file-ready'))clearDownload(panel);
  renderWordChoices();
  invalidateWord();
}
if(personalWorkspace){
  for(const kind of ['mr','coloc']){
    for(const form of [$(kind+'Form'),$(kind+'OnlineForm')]){
      form.addEventListener('change',()=>clearGeneticReport(kind));
      form.addEventListener('submit',()=>clearGeneticReport(kind),true);
    }
  }
  colocPriors.addEventListener('change',()=>clearGeneticReport('coloc'));
  document.addEventListener('workbenchdatachange',()=>{
    for(const kind of ['mr','coloc']){
      clearGeneticReport(kind);
      $(kind+'Form').reset();
      $(kind+'OnlineForm').reset();
    }
    delete $('colocOnlineForm').dataset.mrRegion;
    delete $('colocOnlineForm').dataset.lead;
    lastDiseaseContext='';
    suggestedOutcome='';
    $('mrOutcomes').replaceChildren();
    $('mrOutcomeChoices').replaceChildren();
    message('mrOutcomeStatus','');
  });
}
function regionalTsv(items,id,locus){
  const [chr,range]=locus.split(':'),[start,end]=range.split('-').map(Number);
  const base=mrApiRows(items,id);
  const rows=[['snp','effect_allele','other_allele','beta','se','chr','pos','p']];
  for(const item of items){
    if(item.id!==id)continue;
    const variant=base.get(String(item.rsid||'').toLowerCase());
    const position=Number(item.position??item.pos),chrom=String(item.chr??item.chromosome??'').replace(/^chr/i,'').toUpperCase();
    if(variant&&chrom===chr&&Number.isSafeInteger(position)&&position>=start&&position<=end)
      rows.push([variant.id,variant.a,variant.b,variant.beta,variant.se,chrom,position,variant.pvalue??'']);
  }
  return rows;
}
function enteredColocRegion(){
  const first=$('colocStudy1').value.trim(),second=$('colocStudy2').value.trim();
  const locus=$('colocLocus').value.trim().replace(/^chr/i,'').toUpperCase();
  const range=locus.match(/^(?:[1-9]|1\d|2[0-2]|X|Y):(\d{1,9})-(\d{1,9})$/);
  if(![first,second].every(id=>/^[A-Za-z0-9_.-]{1,80}$/.test(id))||first===second||!range||+range[1]<1||+range[2]<=+range[1]||+range[2]-+range[1]>500000)
    throw Error(lng('请选择两个不同的研究和一个不超过 500 kb 的有效 GRCh37 位点。','Select different studies and a GRCh37 locus of at most 500 kb.'));
  return {first,second,locus};
}
$('colocExportR').onclick=async()=>{
  try{
    const {first,second,locus}=enteredColocRegion();
    const script=(await response('coloc-region.R').then(res=>res.text()))
      .replace(/^studies <- .*$/m,`studies <- c("${first}", "${second}")`)
      .replace(/^locus <- .*$/m,`locus <- "${locus}"`);
    showDownload(null,new File([script],'coloc-region.R',{type:'text/plain'}),lng);
    message('colocStatus',lng('在本机运行脚本，再把生成的 trait1.tsv 和 trait2.tsv 上传到下方。','Run the script locally, then upload trait1.tsv and trait2.tsv below.'));
  }catch(error){message('colocStatus',error.message,true);}
};
$('colocOnlineForm').onsubmit=async event=>{
  event.preventDefault();
  const matrix=state.matrix;
  const controls=[...event.currentTarget.elements,...colocLocal.elements,...colocPriorInputs];
  controls.forEach(c=>c.disabled=true);
  $('colocResult').hidden=true;
  colocFiles.replaceChildren();
  try{
    const token=enteredGwasToken();
    const {first,second,locus}=enteredColocRegion();
    const params=getColocPriors();
    message('colocStatus',lng('正在下载两项性状的区域统计…','Fetching regional summary data…'));
    const items=await openGwas('region',{id:[first,second],locus},token);
    if(state.matrix!==matrix)return;
    const tables=[regionalTsv(items,first,locus),regionalTsv(items,second,locus)];
    const rows=sharedVariants(summaryTable(asTsv(tables[0]),true),summaryTable(asTsv(tables[1]),true),true);
    const result=colocEstimate(rows,...params);
    result.region={locus,labels:[first,second],lead:$('colocOnlineForm').dataset.mrRegion===[first,second,locus].join('|')?$('colocOnlineForm').dataset.lead:''};
    reportGenetics('coloc',result,rows.length,params,'online');
    geneticResults.coloc.summary[0].push('trait1_id','trait2_id','GRCh37_locus');
    for(const row of geneticResults.coloc.summary.slice(1))row.push(first,second,locus);
    for(const [i,id] of [first,second].entries()){
      const button=document.createElement('button');
      button.type='button';button.className='secondary';button.id='colocRegionFile'+i;
      button.textContent=id+' · TSV';
      button.onclick=()=>saveTsv(button.id,tables[i],id+'-regional.tsv');
      colocFiles.append(button);
    }
    $('colocResult').hidden=false;
    addFlow(['共定位','Colocalization'],'GWAS → Coloc');
    message('colocStatus',`${first} / ${second} · GRCh37 ${locus} · ${rows.length} shared variants`);
  }catch(error){if(state.matrix===matrix)message('colocStatus',error.message,true);}
  finally{controls.forEach(c=>c.disabled=false);}
};
geneticsLanguage();

function renderMrDiagnostics(result){
  $('mrStudyInfo').textContent='';
  const variants=result.instruments;
  const color='#306caf';
  const display=(name,show)=>$(name+'Box').hidden=!show;
  const points=(pairs)=>pairs.map(([x,y])=>({x,y,r:9,color}));
  display('mrScatter',true);
  const effects=variants.map(r=>[Math.abs(r.bx),r.by*Math.sign(r.bx)]);
  const xmax=Math.max(...effects.map(([x])=>x));
  scatter('mrScatter','Instrument effects','Orientation aligned to the expression-increasing allele',
    points(effects),'SNP effect on gene expression','SNP effect on outcome',[],[],
    [{color:'#b95770',points:[{x:0,y:0},{x:xmax,y:result.beta*xmax}],line:true}]);
  display('mrFunnel',variants.length>=3);
  display('mrLeaveOneOut',variants.length>=3);
  if(variants.length<3)return;
  scatter('mrFunnel','MR funnel plot','Each dot represents one instrument',
    points(variants.map(r=>[r.by/r.bx,Math.abs(r.bx/r.sy)])),'Ratio estimate','Precision',[],[['x',result.beta]]);
  const shown=variants.slice(0,20);
  const estimates=shown.map((r,i)=>{
    const estimate=mrEstimate(variants.filter((_,j)=>j!==i),0);
    return [r.snp,estimate];
  });
  const ctx=frame('mrLeaveOneOut','Leave-one-out analysis',`IVW after removing one SNP · ${shown.length} of ${variants.length} instruments`);
  const min=Math.min(0,...estimates.map(([,e])=>e.low)),max=Math.max(0,...estimates.map(([,e])=>e.high));
  const x=v=>345+935*(v-min)/(max-min||1);
  ctx.strokeStyle='#c2cde0';ctx.lineWidth=3;
  ctx.beginPath();ctx.moveTo(x(result.beta),195);ctx.lineTo(x(result.beta),1190);ctx.stroke();
  estimates.forEach(([snp,e],i)=>{
    const y=235+i*Math.min(97,960/shown.length);
    ctx.font='25px Arial';ctx.fillStyle='#182a47';ctx.fillText(snp,76,y+8,250);
    ctx.strokeStyle=ctx.fillStyle=color;ctx.lineWidth=4;
    ctx.beginPath();ctx.moveTo(x(e.low),y);ctx.lineTo(x(e.high),y);ctx.stroke();
    ctx.beginPath();ctx.arc(x(e.beta),y,8,0,Math.PI*2);ctx.fill();
  });
  drawMrEffectAxis(ctx,x,min,max);
  ctx.fillStyle='#182a47';ctx.textAlign='center';ctx.fillText('IVW estimate and 95% confidence interval',810,1300);
}
