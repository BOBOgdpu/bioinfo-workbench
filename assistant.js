'use strict';

function assistantMessage(text,user=false){
  const node=document.createElement('p');
  node.className=user?'user':'reply';
  node.textContent=text;
  const log=$('assistantLog');
  log.append(node);
  while(log.childElementCount>30)log.firstElementChild.remove();
  log.scrollTop=log.scrollHeight;
  return node;
}
function applyPersonalChart(){
  for(const id of ['volcano','pca'])clearDownload(document.querySelector(`[data-plot=${id}]`).nextElementSibling);
  invalidateWord();
  drawVolcano(state.result);
  state.planExport?.changed($('volcano'));
}
function annotateVolcano(command,stay=false){
  if(!state.result)return lng('请先运行差异分析。','Run differential analysis first.');
  if(/清除|取消|移除|clear|remove/i.test(command)){
    state.volcanoLabels=[];
    applyPersonalChart();
    return lng('已清除火山图标注。','Volcano labels cleared.');
  }
  const requestedDirection=/上调|up[- ]?regulated/i.test(command)?'up':/下调|down[- ]?regulated/i.test(command)?'down':'';
  const ranked=requestedDirection&&/最显著|第一|排名最高|most significant|top[- ]ranked/i.test(command);
  if(ranked){
    const row=state.result.rows.filter(row=>row.call===requestedDirection)
      .sort((a,b)=>a.q-b.q||a.p-b.p||a.id.localeCompare(b.id))[0];
    if(!row)return lng('当前阈值下没有这一方向的显著基因。','No significant features in this direction at the current cutoffs.');
    const label=row.gene||row.id;
    if(state.volcanoLabels.length>=12&&!state.volcanoLabels.some(item=>item.id===row.id))
      return lng('火山图最多保留 12 个标注，请先清除旧标注。','The volcano plot supports 12 labels. Clear the current labels first.');
    state.volcanoLabels=[...state.volcanoLabels.filter(item=>item.id!==row.id),{id:row.id,label}];
    applyPersonalChart();
    if(!stay)goToView('charts');
    return lng(`按 FDR 排名已选中 ${label}（log₂FC ${fmt(row.fc)}，FDR ${fmt(row.q)}）。`,`Selected ${label} by FDR (log₂FC ${fmt(row.fc)}, FDR ${fmt(row.q)}).`);
  }
  const names=[...new Set((command.match(/[a-z0-9][a-z0-9_.-]*/gi)||[])
    .filter(x=>! /^(label|highlight|show|add|volcano|plot|on|the|gene|genes|and)$/i.test(x)).map(x=>x.toUpperCase()))];
  if(!names.length)return lng('请输入基因符号或探针 ID，例如：标注 CDKN1A、CDKN2A。','Enter gene symbols or probe IDs, for example: label CDKN1A and CDKN2A.');
  if(names.length>12)return lng('一次可标注最多 12 个基因或探针。','You can label up to 12 genes or probes at once.');
  const found=[],missing=[];
  for(const name of names){
    const row=state.result.rows.find(r=>r.id.toUpperCase()===name)||
      state.result.rows.find(r=>r.gene?.toUpperCase()===name);
    if(row)found.push({id:row.id,label:row.gene||row.id});
    else missing.push(name);
  }
  if(found.length){
    const labels=new Map(state.volcanoLabels.map(row=>[row.id,row]));
    for(const row of found)labels.set(row.id,row);
    if(labels.size>12)return lng('火山图最多保留 12 个标注，请先清除旧标注。','The volcano plot supports 12 labels. Clear the current labels first.');
    state.volcanoLabels=[...labels.values()];
    applyPersonalChart();
  }
  return [
    found.length?lng('已在火山图标记：','Marked on the volcano plot: ')+found.map(row=>row.label).join(', ')+
      lng('。同一基因有多个探针时，默认标记 P 值最小的探针。','. For genes with multiple probes, the smallest P value takes precedence.'): '',
    missing.length?lng('本次结果未找到：','Absent from this run: ')+missing.join(', '): ''
  ].filter(Boolean).join('\n');
}
function assistantReply(command){
  if($('demo').disabled)return lng('当前任务正在运行，完成后可继续调整。','Wait for the current task before making changes.');
  if(/孟德尔|共定位|\bmr\b|coloc|mendelian/i.test(command)){
    const coloc=/共定位|coloc/i.test(command);
    goToView('genetics');
    $(coloc?'colocPanel':'mrPanel').open=true;
    return coloc?lng('已打开共定位。请选择同一位点和同一基因组版本的 eQTL 与 GWAS。','Colocalization is open. Select eQTL and GWAS studies covering the same locus and genome build.'):
      lng('已打开 MR。可输入候选基因和结局 GWAS ID，并核对 eQTL 组织及工具变量。','MR is open. Enter candidate genes and an outcome GWAS ID, then check eQTL tissue and instruments.');
  }
  if(/wgcna|共表达网络/i.test(command))return openNext('networkPanel');
  if(/表达量|表达水平|基因表达|相关性|gene expression|correlation/i.test(command))return openNext('expressionPanel');
  if(/下一步|不知道|建议|what next|suggest/i.test(command))return nextSuggestions(state.assistantStage||'results');
  if(/标注|标记|火山图|volcano|highlight|^label\b/i.test(command))return annotateVolcano(command);
  if(/椭圆|ellipse/i.test(command)){
    if(!state.result)return lng('请先运行差异分析。','Run differential analysis first.');
    $('ellipseMode').value=/关闭|隐藏|取消|不要|hide|remove|off/i.test(command)?'off':/均值|中心|mean/i.test(command)?'mean':'samples';
    $('ellipseMode').onchange();
    return $('ellipseMode').value==='off'?lng('已隐藏 PCA 椭圆。','PCA ellipses hidden.'):lng('已更新 PCA 椭圆类型。','Updated the PCA ellipse type.');
  }
  if(/富集|enrich|hallmark|kegg|\bgo\b/i.test(command)){
    if(!state.result)return lng('请先运行差异分析，再选择富集方向和数据库。','Run differential analysis before selecting an enrichment direction and library.');
    const test=command.toLowerCase();
    const library=/hallmark/.test(test)?'hallmark':/kegg/.test(test)?'kegg':/\bgo\b|\bbp\b|\bmf\b|\bcc\b/.test(test)?
      (/\bmf\b|分子功能/.test(test)?'mf':/\bcc\b|细胞组分/.test(test)?'cc':'bp'):'';
    const direction=/上调|\bup\b|upregulated/.test(test)?'up':/下调|\bdown\b|downregulated/.test(test)?'down':/全部|\ball\b/.test(test)?'all':'';
    if(library)$('library').value=library;
    if(direction)$('direction').value=direction;
    selectView('enrichment');
  $('enrichmentPanel').open=true;
    return lng('当前选项：','Current choices: ')+libraries[$('library').value][0]+' · '+directionLabel($('direction').value)+
      lng('。核对后点击「运行富集」。','. Confirm the choices and click Run enrichment.');
  }
  return lng('可以试试「火山图标注 CDKN1A、CDKN2A」「清除火山图标注」「隐藏 PCA 椭圆」或「用下调基因做 KEGG 富集」。','Try “Label CDKN1A and CDKN2A on the volcano plot”, “Clear volcano labels”, “Hide PCA ellipses”, or “KEGG enrichment with downregulated genes”.');
}
const assistantModules={
  charts:['差异分析','Differential expression'],qc:['样本质控','Sample QC'],
  enrichment:['通路富集','Pathway enrichment'],gsea:['GSEA','GSEA'],gsva:['GSVA','GSVA'],
  pathwayScores:['样本通路评分','Sample pathway scores'],expression:['基因表达与相关性','Expression and correlation'],
  network:['WGCNA','WGCNA'],ppi:['PPI 与枢纽基因','PPI and hubs'],tf:['TF–靶基因网络','TF–target network'],
  immune:['免疫浸润评分','Immune signature scores'],
  mr:['孟德尔随机化','Mendelian randomization'],coloc:['共定位','Colocalization'],venn:['基因交集','Gene overlap'],word:['英文手稿','English draft']
};
let assistantHistory=[],assistantRequest=null,assistantGoalPrompt=false;
function refreshChatControls(){
  const online=$('assistantOnline').checked;
  $('assistantOnlineLabel').textContent=lng('在线 AI 对话','Online AI chat');
  $('assistantClear').textContent=lng('清空对话','Clear conversation');
  $('assistantContextOption').hidden=!online;
  $('assistantContextLabel').textContent=lng('附上公开数据编号、分析步骤和结果解读（可能含组名和基因名）','Include the current analysis summary');
  $('assistantPrivacy').textContent=online?
    lng('对话发送给硅基流动。可选发送分析阶段、样本数和结果计数。请勿输入令牌或个人信息。','Messages are sent to SiliconFlow. Analysis stage, sample counts, and result counts are optional. Do not enter tokens or personal information.'):
    lng('本地助手会根据你的研究目标推荐下一步。','The local assistant suggests next steps based on your research goal.');
}
$('assistantOnline').onchange=()=>{
  assistantRequest?.abort();
  assistantHistory=[];
  message('assistantStatus','');
  refreshChatControls();
};
$('assistantClear').onclick=()=>{
  assistantRequest?.abort();
  assistantHistory=[];
  assistantGoalPrompt=false;
  $('assistantLog').replaceChildren();
  message('assistantStatus','');
};
function assistantAction(key,entry,source='',target=''){
  if(!Object.hasOwn(assistantModules,key))return;
  const button=document.createElement('button');
  button.type='button';
  button.className='secondary';
  button.textContent=lng('打开 ','Open ')+lng(...assistantModules[key]);
  button.onclick=()=>{
    if(key==='mr'||key==='coloc'){
      goToView('genetics');
      $(key+'Panel').open=true;
    }else{
      goToView(key);
      if(key==='expression'&&target){$('expressionGene').value=target;$('expressionSecond').value='';}
      if(key==='pathwayScores'&&target)loadPathwayScores(target);
      if(key==='enrichment'&&source)updateEnrichmentSources(source);
    }
  };
  entry.insertAdjacentElement('afterend',button);
}
const assistantActionDescriptions={
  immune:['这一步会比较两组的免疫和基质细胞标记评分。可以在结果里查看每个样本的分布。','Compare immune and stromal marker scores between groups and inspect the sample distributions.'],
  mr:['先确认候选基因的 eQTL 和疾病结局 GWAS，再检查工具变量。','Confirm candidate eQTLs, the outcome GWAS and instrument strength.'],
  coloc:['需要同一基因组版本、同一区域的 eQTL 和疾病 GWAS 汇总统计。','Use dense regional eQTL and outcome GWAS data from the same genome build.'],
};
function assistantContext(){
  const r=state.result,stage=state.assistantStage||'differential';
  if(!r)return JSON.stringify({stage,expressionResultsAvailable:false});
  return JSON.stringify({
    stage,source:/^(GSE[0-9]+|TCGA-[A-Z]+)$/.test(state.source)?state.source:'local',method:r.method,
    interpretation:document.querySelector('#assistant')?.closest('.result-guidance')?.querySelector('p')?.textContent.slice(0,360),
    referenceSamples:r.nA,comparisonSamples:r.nB,testedFeatures:r.rows.length,
    higherExpression:r.up,lowerExpression:r.down,fdrCutoff:r.alpha,foldChangeCutoff:r.effect,
    modulesCompleted:Object.keys(state.advancedReports||{}),
    overrepresentationRuns:state.enrichments?.size||0,networkModules:state.networkResult?.modules.length||0
  });
}
function localAssistantNext(command){
  if(!state.result){
    assistantMessage(lng('你现在有 GEO/TCGA 编号，还是已经准备好表达矩阵？导入并确认分组后，我可以根据差异结果继续推荐。','Do you have a GEO/TCGA accession or an expression matrix? Import it and confirm the groups so I can suggest next steps.'));
    return;
  }
  const pickedGoal=[
    ['genetic',/遗传|因果|孟德尔|共定位|causal|coloc|mendelian|\bmr\b/i],
    ['mechanism',/机制|调控|mechanism|regulat/i],
    ['targets',/靶点|枢纽|关键分子|target|hub/i],
    ['phenotype',/临床|表型|免疫|phenotyp|immune/i],
    ['narrow',/缩小|收敛|narrow/i],
    ['function',/通路|功能|pathway|functional/i]
  ].find(([,pattern])=>pattern.test(command))?.[0];
  const shortChoice=assistantGoalPrompt?{1:'function',2:'targets',3:'genetic',4:'phenotype'}[command.trim()]:null;
  if(!pickedGoal&&!shortChoice&&!assistantGoalPrompt){
    assistantGoalPrompt=true;
    assistantMessage(lng('你现在想回答哪个问题？回复 1 看通路，2 找候选基因，3 查遗传证据，或 4 比较免疫与表型。','What is your goal? Reply 1 for pathways, 2 for candidate genes, 3 for genetic evidence, or 4 for immune or trait associations.'));
    return;
  }
  if(!pickedGoal&&!shortChoice){
    assistantMessage(lng('我还没确定你的研究目标。可以回复 1、2、3、4，或直接说你想比较的内容。','I could not identify your goal. Reply 1–4, or describe the comparison you want to make.'));
    return;
  }
  assistantGoalPrompt=false;
  researchGoal=pickedGoal||shortChoice;
  refreshResultGuides();
  const stage=state.assistantStage||'differential';
  const key=stage==='genetics'?(!$('colocResult').hidden?'coloc':!$('mrResult').hidden?'mr':'expression'):stage;
  for(const [view,zh,en,explanation,,source,target] of rankNextAnalyses(key,researchGoal,researchScenario,state).slice(0,3)){
    const entry=assistantMessage(lng(zh,en)+' — '+explanation);
    assistantAction(view==='genetics'?target:view,entry,source,target);
  }
}
async function sendAssistant(text){
  const command=text.trim();
  if(!command||assistantRequest)return;
  assistantMessage(command,true);
  if(/机器学习|分组预测|预测分组|ROC|classifier/i.test(command)){
    assistantAction('prediction',assistantMessage(lng('可以用预先指定的基因预测分组，比较十种模型的交叉验证 ROC。','Compare ten classifiers with cross-validated ROC curves.')));
    return;
  }
  if(assistantGoalPrompt&&/^[1-4]$/.test(command)){localAssistantNext(command);return;}
  const explicit=/^(?:请\s*)?(?:标注|标记|清除.*标注|火山图.*(?:标注|标记)|(?:隐藏|显示).*椭圆|highlight\b|label\b|clear.*volcano|(?:hide|show).*ellipse|用(?:上调|下调|全部).*做.*富集|(?:打开|open)\s*(?:wgcna|\bmr\b|coloc|共定位|孟德尔)|GO BP enrichment with upregulated genes$)/i.test(command);
  if(explicit||/^(wgcna|共表达网络|mr|coloc|孟德尔随机化|共定位|基因表达)$/i.test(command)){
    assistantMessage(assistantReply(command));
    return;
  }
  if(!$('assistantOnline').checked){
    localAssistantNext(command);
    return;
  }
  if(/(?:sk-[A-Za-z0-9_-]{16,}|eyJ[A-Za-z0-9_-]+\.[A-Za-z0-9_-]+\.[A-Za-z0-9_-]+)/.test(command)){
    assistantMessage(lng('请移除疑似令牌后再发送。','Remove the apparent credential before sending.'));
    return;
  }
  const submit=$('assistantForm').querySelector('button'),controller=new AbortController();
  assistantRequest=controller;
  submit.disabled=true;
  message('assistantStatus',lng('AI 正在回复…','AI is responding…'));
  const history=[...assistantHistory.slice(-8),{role:'user',content:command}];
  const timer=setTimeout(()=>controller.abort('timeout'),35000);
  try{
    const res=await fetch(mrGateway+'/analysis-chat',{
      method:'POST',signal:controller.signal,headers:{'Content-Type':'application/json'},
      body:JSON.stringify({history,language:lng('zh','en'),...($('assistantShareContext').checked?{context:assistantContext()}:{})})
    });
    const data=await res.json().catch(()=>({}));
    const knownAction=Object.hasOwn(assistantModules,data.action);
    if(!res.ok||(!data.advice&&!knownAction))throw Object.assign(Error(data.error||'invalid_reply'),{providerStatus:data.providerStatus,httpStatus:res.status});
    const reply=data.advice||(Object.hasOwn(assistantActionDescriptions,data.action)?lng(...assistantActionDescriptions[data.action]):
      lng('建议下一步查看 ','Suggested next step: ')+lng(...assistantModules[data.action]));
    assistantHistory=[...history,{role:'assistant',content:reply.slice(0,800)}];
    const entry=assistantMessage(reply);
    assistantAction(data.action,entry);
    message('assistantStatus',lng('硅基流动在线回复','Online reply from SiliconFlow'));
  }catch(error){
    if(!controller.signal.aborted||controller.signal.reason==='timeout'){
      const reasons={
        not_configured:lng('网关未配置模型密钥。','The gateway has no model key.'),
        upstream_connection:lng('网关无法连接模型服务。','The gateway cannot reach the model provider.'),
        upstream_timeout:lng('模型服务超时。','The model provider timed out.'),
        rate_limit:lng('在线助手已达到请求上限。','The online assistant reached its request limit.'),
        provider:lng('硅基流动请求失败','SiliconFlow returned an error')+' ('+error.providerStatus+').'
      };
      const reason=Object.hasOwn(reasons,error.message)?reasons[error.message]:
        lng('在线请求失败，请检查网络和站点域名。','Online request failed. Check the network and site origin.');
      message('assistantStatus',reason+' '+lng('已切换到本地助手。','Using the local assistant.'),true);
      localAssistantNext(command);
    }
  }finally{
    clearTimeout(timer);
    assistantRequest=null;
    submit.disabled=false;
  }
}
function assistantExamples(){
  const examples=[
    lng('火山图标注上调基因里最显著的那个','Label the most significant upregulated gene on the volcano plot'),
    lng('火山图标注 CDKN1A、CDKN2A','Label CDKN1A and CDKN2A on the volcano plot'),
    lng('用上调基因做 GO BP 富集','GO BP enrichment with upregulated genes'),
    lng('下一步建议','Suggest next steps')
  ];
  $('assistantExamples').replaceChildren(...examples.map(example=>{
    const button=document.createElement('button');
    button.type='button';button.className='secondary';button.textContent=example;
    button.onclick=()=>sendAssistant(example);return button;
  }));
}
$('assistantForm').onsubmit=event=>{
  event.preventDefault();
  sendAssistant($('assistantInput').value);
  $('assistantInput').value='';
};
$('language').addEventListener('click',()=>{assistantExamples();refreshChatControls();});
refreshChatControls();
assistantExamples();

function openNext(id){
  if(id!=='manuscript'&&!state.result)return lng('请先运行差异分析。','Run differential analysis first.');
  if(typeof selectView==='function') selectView(({manuscript:'word',volcano:'charts',networkPanel:'network',expressionPanel:'expression',enrichmentPanel:'enrichment'})[id]||'charts');
  if($(id).tagName==='DETAILS')$(id).open=true;
  $(id).scrollIntoView({block:'start',behavior:'smooth'});
  return lng('已打开对应设置。','Opened the relevant settings.');
}
function nextSuggestions(stage,request=''){
  for(const [goal,pattern] of [
    ['genetic',/遗传|因果|孟德尔|共定位|causal|coloc|mendelian|\bmr\b/i],
    ['mechanism',/机制|调控|mechanism|regulat/i],
    ['targets',/靶点|枢纽|关键分子|target|hub/i],
    ['phenotype',/临床|表型|免疫|phenotyp|immune/i],
    ['narrow',/缩小|收敛|narrow/i],
    ['function',/通路|功能|pathway|functional/i]
  ]){
    if(!pattern.test(request))continue;
    researchGoal=goal;
    refreshResultGuides();
    break;
  }
  if(stage==='word')return lng('选择能回答研究问题的图和结果。Word 会按分析问题和结果来源组织正文。','Select figures and results that answer your research question. The draft follows the analysis questions and result provenance.');
  const key=stage==='genetics'?(!$('colocResult').hidden?'coloc':!$('mrResult').hidden?'mr':'expression'):stage;
  return rankNextAnalyses(key,researchGoal,researchScenario,state).map(([,zh,en,description])=>lng(zh,en)+' — '+description).join('\n');
}
