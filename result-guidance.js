'use strict';

const resultGuideTargets={
  differential:['chartView','metrics'],
  enrichment:['oraBody','oraStatus'],
  expression:['expressionPanel','expressionOutput'],
  network:['networkPanel','networkResults'],
  overlap:['overlapPanel','overlapResult'],
  mr:['mrResult','mrTable'],
  coloc:['colocResult','colocTable']
};
const resultGuides={};
for(const [key,[parent]] of Object.entries(resultGuideTargets)){
  const panel=document.createElement('section');
  panel.className='result-guidance';
  panel.hidden=true;
  const title=document.createElement('h3');
  const summary=document.createElement('p');
  const next=document.createElement('h4');
  const choices=document.createElement('ul');
  const nav=document.createElement('button');
  nav.type='button';
  nav.className='secondary';
  nav.onclick=()=>{
    const active=$('outputNav').querySelector('[aria-pressed=true]');
    $('outputNav').scrollIntoView({block:'start',behavior:'smooth'});
    active?.focus({preventScroll:true});
  };
  panel.append(title,summary,next,choices,nav);
  $(parent).append(panel);
  resultGuides[key]={panel,title,summary,next,choices,nav};
}

function explainResult(key){
  const r=state.result,o=state.ora,e=state.expressionResult,n=state.networkResult;
  if(key==='differential'&&r){
    const hits=r.rows.filter(row=>row.call);
    const top=hits.reduce((best,row)=>!best||row.q<best.q?row:best,null);
    return lng(
      `比较组「${r.test}」（n=${r.nB}）相对于参照组「${r.ref}」（n=${r.nA}）。在 FDR ${r.operator||"≤"} ${r.alpha} 且 |log₂FC| ≥ ${r.effect} 的条件下，${size(r.up)} 个表达特征上调，${size(r.down)} 个下调。`,
      `Comparing ${r.test} (n=${r.nB}) with ${r.ref} (n=${r.nA}), ${size(r.up)} features were higher and ${size(r.down)} were lower at FDR ${r.operator||"≤"} ${r.alpha} and |log₂FC| ≥ ${r.effect}.`
    )+(top?lng(` FDR 最低的候选特征是 ${displaySymbols(top.gene)||top.id}（log₂FC ${fmt(top.fc)}，FDR ${fmt(top.q)}）。`,` The lowest-FDR feature was ${displaySymbols(top.gene)||top.id} (log₂FC ${fmt(top.fc)}, FDR ${fmt(top.q)}).`):
      lng(' 本次未检出符合这两个阈值的表达特征。可先查看 PCA 和样本分组。',' No features passed both cutoffs. Review the PCA and sample group assignments.'));
  }
  if(key==='enrichment'&&o&&r){
    const significant=o.terms.filter(t=>t.q<=o.alpha);
    const best=significant.reduce((top,t)=>!top||t.q<top.q?t:top,null);
    return lng(
      `${enrichmentLabel(o)} 使用 ${o.count} 个可匹配的输入基因和 ${o.size} 个背景基因，${significant.length} 个条目通过 FDR ≤ ${o.alpha}。`,
      `${enrichmentLabel(o)} used ${o.count} mapped input genes and ${o.size} background genes. ${significant.length} terms passed FDR ≤ ${o.alpha}.`
    )+(best?lng(
      `「${best.name}」的 FDR 最低（${fmt(best.q)}），与输入列表重叠 ${best.overlap.length} 个基因。这里检验的是基因列表与通路的重叠。`,
      ` The lowest-FDR term was ${best.name} (FDR ${fmt(best.q)}), overlapping ${best.overlap.length} input genes. The test measures overlap with the input gene list.`
    ):lng(' 可核对基因映射或尝试另一类基因集。',' Check gene mapping or try another gene-set collection.'));
  }
  if(key==='expression'&&e){
    return e.summary+(e.plot?lng(
      ' 图中各点代表一个样本。拟合与相关系数基于合并样本，建议同时观察不同组的点是否各自呈现类似趋势。',
      ' Each dot is a sample. The fit and correlation pool all samples; check whether each group shows a similar trend.'
    ):'');
  }
  if(key==='network'&&n){
    const largest=n.modules.reduce((top,m)=>!top||m[1]>top[1]?m:top,null);
    return lng(
      `在 ${n.samples} 个样本的 ${size(n.total)} 个表达特征中识别出 ${n.modules.length} 个共表达模块，${size(n.unassigned)} 个特征未分配。`,
      `Across ${n.samples} samples, ${n.modules.length} co-expression modules were detected among ${size(n.total)} features, with ${size(n.unassigned)} unassigned.`
    )+(largest?lng(` 最大模块 ${largest[0]} 含 ${size(largest[1])} 个特征。可用模块热图查看样本间的模块表达模式。`,` The largest module, ${largest[0]}, contains ${size(largest[1])} features. The heatmap shows the module patterns across samples.`):'');
  }
  if(key==='overlap'&&state.overlap){
    return state.overlap.length?lng(
      `两组去重后的列表共有 ${state.overlap.length} 个基因。可导出交集表，结合列表来源选择优先核对的候选基因。`,
      `The deduplicated lists share ${state.overlap.length} genes. Export the overlap table and use the list provenance to prioritize candidates.`
    ):lng('两组列表没有共同基因。可核对物种和基因标识符是否一致。','The lists share no genes. Check the species and identifier types.');
  }
  const exportRows=geneticResults[key]?.summary;
  if(key==='mr'&&exportRows){
    const [method,count,beta,,low,high,p]=exportRows[1];
    return lng(
      `${method} 纳入 ${count} 个 SNP，估计效应为 ${fmt(beta)}（95% CI ${fmt(low)} 至 ${fmt(high)}，P=${fmt(p)}）。结合置信区间、工具变量强度和可用的敏感性图解读。`,
      `${method} used ${count} SNPs and estimated an effect of ${fmt(beta)} (95% CI ${fmt(low)} to ${fmt(high)}, P=${fmt(p)}). Consider the interval, instrument strength, and available sensitivity plots.`
    );
  }
  if(key==='coloc'&&exportRows){
    const h4=exportRows[5][2],h3=exportRows[4][2];
    const best=exportRows.slice(1).reduce((a,b)=>a[2]>=b[2]?a:b);
    const interpretation=['两种性状均无关联','仅性状 1 有关联','仅性状 2 有关联','两种性状由不同变异解释','两种性状共享变异'][Number(best[0][1])];
    return lng(
      `共匹配 ${best[3]} 个变异。当前先验下后验概率最高的是 ${best[0]}（${interpretation}，${fmt(best[2])}）。共享变异 PP.H4 为 ${fmt(h4)}，不同变异 PP.H3 为 ${fmt(h3)}。请结合位点覆盖和先验敏感性判断支持力度。`,
      `Among ${best[3]} matched variants, ${best[0]} (${best[1]}) had the highest posterior at ${fmt(best[2])}. The posterior is ${fmt(h4)} for a shared variant (PP.H4) and ${fmt(h3)} for distinct variants (PP.H3). Check locus coverage and sensitivity to priors.`
    );
  }
  return '';
}

const researchGoals=[
  ['function','看功能主题','Functional themes'],['targets','找关键分子或靶点','Key genes or targets'],
  ['mechanism','推调控机制','Regulatory mechanisms'],['phenotype','做表型关联','Trait association'],
  ['narrow','缩小候选范围','Narrow candidates'],['multiomics','整合多组学','Multi-omics'],
  ['model','分型或建模','Subtyping or modeling'],['genetic','遗传证据 / 潜在因果','Genetic evidence / potential causality']
];
let researchGoal='function',researchScenario='';
function choiceField(parent,items,id,onChange){
  const label=document.createElement('label');
  label.className='guidance-field';
  const caption=document.createElement('span'),select=document.createElement('select');
  select.id=id;
  select.onchange=()=>{onChange(select.value);refreshResultGuides();};
  label.append(caption,select);
  parent.append(label);
  return {caption,select,items};
}
for(const [key,guide] of Object.entries(resultGuides)){
  if(['mr','coloc'].includes(key))continue;
  const controls=document.createElement('div');
  controls.className='guidance-controls';
  guide.next.after(controls);
  guide.goal=choiceField(controls,researchGoals,key+'ResearchGoal',value=>{researchGoal=value;});
  guide.scenario=choiceField(controls,[
    ['auto','按数据来源判断','Infer from data source'],['standard','通用','General'],
    ['immune','肿瘤 / 炎症 / 免疫','Tumor / inflammation / immunity']
  ],key+'ResearchScenario',value=>{researchScenario=value==='auto'?'':value;});
}
function rankNextAnalyses(key,goal,scenario,session){
  const r=session.result,n=session.networkResult,done=session.advancedReports||{};
  if(key==='mr'||key==='coloc'){
    const other=key==='mr'?'coloc':'mr';
    if($(other+'Result').hidden){
      return [other==='coloc'?
        ['genetics','共定位','Colocalization',lng('有同一位点的完整 eQTL 与疾病 GWAS 汇总统计时，再检查是否可能共享遗传信号。','If regional eQTL and disease GWAS summaries are available, test for a shared signal.'),'','','coloc']:
        ['genetics','孟德尔随机化','Mendelian randomization',lng('若组织相关的 eQTL 有强工具变量，可结合疾病 GWAS 估计基因表达与结局的效应。','If tissue-relevant eQTLs offer strong instruments, estimate the expression–outcome effect using the disease GWAS.'),'','','mr']];
    }
    if(!r)return [['genetics','对照遗传证据','Compare genetic evidence',lng('对照 MR 效应和共定位后验概率。检查性状、组织和区域是否匹配，并从各自的结果区下载表格。','Compare the MR effect and colocalization posteriors. Check trait, tissue and locus matching and download the tables from the two result panels.'),'','',other]];
    return [['word','整理遗传证据','Summarize genetic evidence',lng('结合 MR 效应、共定位后验概率、工具强度及组织匹配解读。','Interpret the MR estimate, colocalization posterior, instrument strength and tissue match together.')]];
  }
  if(!r)return [['charts','差异分析','Differential expression',lng('导入数据并确认分组后运行。','Import data and confirm groups first.')]];
  const unique=new Map();
  for(const row of r.rows)if(row.gene&&!unique.has(row.gene))unique.set(row.gene,row);
  const hits=[...unique.values()].filter(row=>row.call).length;
  const ranked=[...unique.values()].filter(row=>Number.isFinite(row.p)&&Number.isFinite(row.fc)).length;
  const topGene=key==='ppi'?done.ppi?.rows[1]?.[0]:key==='overlap'?rankedCandidates([...unique.values()].filter(row=>session.overlap?.includes(row.gene)),1)[0]?.gene:null;
  const samples=session.samples?.length||0;
  const reports=[...(session.enrichments?.values()||[])];
  const basicOra=reports.some(o=>['all','up','down'].includes(o.direction));
  const modules=Boolean(n?.modules.length);
  const tumor=scenario==='immune'||(!scenario&&session.tcga);
  const human=!session.organism||/Homo sapiens/i.test(session.organism);
  const result=[];
  const add=(on,score,...step)=>{if(on)result.push({score,step});};
  add(goal==='model'&&!done.prediction&&Math.min(r.nA,r.nB)>=5,21,'prediction','机器学习预测','Group prediction',lng('用预先指定的基因比较十种分类模型。','Compare ten classifiers with prespecified genes.'));
  add(key==='differential'&&!hasSampleQC(),hits<10?18:9,'qc','样本相关性质控','Sample correlation QC',
    lng('先检查低相关样本，并和 PCA、分组和批次信息一起核对。','Review low-correlation samples against PCA, group and batch metadata.'));
  add(human&&hits>=10&&!basicOra,goal==='function'&&key==='differential'?15:7,'enrichment','差异基因通路富集','Differential gene enrichment',
    lng(`有 ${hits} 个带注释的差异基因。可分开分析上调和下调基因。`,`There are ${hits} annotated differential genes. Analyze higher and lower expression separately.`),'','all');
  add(human&&ranked>=50&&!done.gsea,hits<10?17:key==='enrichment'?16:10,'gsea','GSEA','GSEA',
    lng('用完整的差异排序补充阈值筛选的富集，比较通路方向。','Use the full differential ranking to complement list-based enrichment and determine pathway direction.'));
  add(human&&ranked>=50&&!done.gsva&&(key==='gsea'||goal==='phenotype'),goal==='phenotype'?16:14,'gsva','GSVA','GSVA',
    lng('为每个样本计算多条通路的表达得分，便于比较组内异质性和组间模式。','Score multiple pathways per sample to compare within-group variation and between-group patterns.'));
  const gseaTop=done.gsea?.rows[1];
  const pathway=done.gsea?.library==='hallmark'&&gseaTop?.[5]<=(done.gsea.fdr??r.alpha)?gseaTop[0]:
    session.ora?.library==='hallmark'&&session.ora?.terms[0]?.q<=session.ora.alpha?session.ora.terms[0].name:'';
  add(human&&!done.pathwayScores&&(pathway||key==='gsea'||goal==='phenotype'),key==='gsea'?16:10,'pathwayScores','查看样本通路评分','Inspect sample pathway scores',
    lng(pathway?`查看 ${pathway} 的组内分布，检查结果是否集中在少量样本中。`:'选择一个 Hallmark 通路，查看组内和组间的评分分布。',
      pathway?`Inspect the distribution of ${pathway} scores across samples.`:'Select a Hallmark pathway and inspect scores across samples.'),'','',pathway);
  add(human&&hits>=3&&!done.ppi,goal==='targets'?17:5,'ppi','PPI 与枢纽基因','PPI and hubs',
    lng('检查显著候选基因的 STRING 互作，优先追踪高连接节点。','Inspect STRING associations and prioritize highly connected candidates.'));
  add(human&&hits>0&&!done.tf,goal==='mechanism'?17:5,'tf','TF–靶基因网络','TF–target network',
    lng('用已整理的调控关系寻找可能连接候选基因的转录因子。','Use curated links to find transcription factors connected to candidates.'));
  add((human||/Mus musculus/i.test(session.organism))&&tumor&&!done.immune,goal==='phenotype'?17:key==='pathwayScores'?16:8,'immune','免疫浸润评分','Immune signature scores',
    lng('比较免疫和基质细胞标记评分，帮助判断 bulk 表达差异是否伴随组织微环境变化。','Compare immune and stromal signatures to assess whether bulk expression differences coincide with microenvironment changes.'));
  add(samples>=15&&!n,goal==='narrow'?17:5,'network','WGCNA','WGCNA',
    lng(`已导入 ${samples} 个样本。若可比样本不少于 15 个，可识别共表达模块。`,`${samples} samples were imported. Use at least 15 comparable samples to identify co-expression modules.`));
  const module=moduleSelect.value||n?.modules[0]?.[0];
  const moduleSource='module:'+module;
  add(human&&module&&key==='network'&&!reports.some(o=>o.direction===moduleSource),goal==='narrow'?12:16,'enrichment','模块基因富集','Module enrichment',
    lng(`用构网基因为背景，解读模块 ${module} 的功能。`,`Interpret module ${module} against the genes used to build the network.`),'',moduleSource);
  add(modules&&hits>0&&key!=='overlap'&&!session.overlap,goal==='narrow'?16:8,'network','模块与差异基因取交集','Intersect module and differential genes',
    lng('在 WGCNA 结果里选择模块，保留同时属于模块和差异列表的候选。','In WGCNA, select a module and retain candidates that also appear in the differential list.'));
  add(key!=='expression'&&!session.expressionResult,goal==='targets'||key==='tf'||key==='ppi'||key==='overlap'?14:6,'expression','基因表达与相关性','Expression and correlation',
    lng(topGene?`先检查 ${topGene||lng('预先指定的基因','your prespecified gene')} 等候选的样本表达及组内变异。`:'查看候选基因在各组和各样本中的表达。',topGene?`Inspect sample expression and within-group variation for candidates such as ${topGene}.`:'Inspect candidate expression across both groups.'));
  const geneticStage=['ppi','tf','overlap','expression','network','gsea','enrichment'].includes(key);
  add(human&&(topGene||goal==='genetic')&&(goal==='genetic'||geneticStage)&&$('mrResult').hidden,goal==='genetic'?22:12,'genetics','孟德尔随机化','Mendelian randomization',
    lng(`如有 ${topGene||lng('预先指定的基因','your prespecified gene')} 等候选的组织相关 cis-eQTL 和疾病 GWAS，可评估遗传预测表达与疾病的关联。先核对工具变量强度与数据来源。`,
      `With tissue-relevant cis-eQTLs for candidates such as ${topGene||'your prespecified gene'} and a disease GWAS, assess genetically predicted expression. Check instrument strength and data sources first.`),'','','mr');
  add(human&&(topGene||goal==='genetic')&&(goal==='genetic'||geneticStage)&&$('colocResult').hidden,goal==='genetic'?21:11,'genetics','共定位','Colocalization',
    lng('若可获取候选基因所在位点的 eQTL 与疾病 GWAS，同一区域、同一基因组版本的数据可用来判断是否共享遗传信号。',
      'Use regional eQTL and disease GWAS summary statistics on the same genome build to assess whether the traits share a signal.'),'','','coloc');
  add(true,key==='immune'||key==='pathwayScores'||Object.keys(done).length>=4?15:6,'word','整理中英文手稿','Assemble both drafts',
    lng('选取能回答当前研究问题的结果，用样本层面和候选基因结果补充主线。','Select results that address the research question and support the main findings.'));
  const root=['differential','charts','results','qc'].includes(key);
  const routes={function:['enrichment','gsea'],targets:['ppi'],mechanism:['tf'],phenotype:['gsva','immune'],narrow:['network'],multiomics:['network'],model:['prediction'],genetic:['genetics']};
  const allowed=root?(routes[goal]||routes.function):
    key==='network'?['enrichment','network']:
    key==='enrichment'||key==='gsea'?(pathway?['pathwayScores']:[]):
    (key==='ppi'||key==='overlap')&&topGene?['expression']:[];
  if(root&&!hasSampleQC()&&key!=='qc')allowed.unshift('qc');
  const next=result.filter(({step})=>allowed.includes(step[0])&&
    (key!=='network'||step[0]!=='enrichment'||step[5]?.startsWith('module:'))).sort((a,b)=>allowed.indexOf(a.step[0])-allowed.indexOf(b.step[0])||b.score-a.score);
  if(!next.length)return result.filter(({step})=>step[0]==='word').map(({step})=>step);
  return next.slice(0,2).map(({step})=>step[0]==='expression'?[...step.slice(0,4),'','',topGene]:step);
}
function renderNextAnalyses(container,key){
  const steps=rankNextAnalyses(key,researchGoal,researchScenario,state);
  if(personalWorkspace&&state.result){
    const done=state.advancedReports||{};
    const human=!state.organism||/Homo sapiens/i.test(state.organism);
    if(key==='immune'&&done.immune?.figureData?.fractions)steps.unshift(['extra-association','Hub–免疫关联','Hub–immune association',lng('使用本次 LM22 评分，输入候选基因并核对肿瘤或独立样本条件。','Use these LM22 fractions with nominated genes and check the sample-design requirements.')]);
    else if(key==='immune'&&human)steps.unshift(['extra-signatures','对照免疫评分','Compare immune scores',lng('用 xCell 复核对应细胞的变化方向，注意不同方法的得分尺度。','Check directions in comparable cell populations with xCell. Score scales differ across methods.')]);
    if(key==='ppi'&&done.ppi)steps.unshift(['extra-dgidb','DGIdb 药物互作','DGIdb drug interactions',lng('使用网络候选基因查询已有药物互作证据。','Query reported drug interactions for network candidates.')]);
    if(key==='gsva'||key==='pathwayScores')steps.unshift(['immune','免疫浸润评分','Immune signature scores',lng('将通路活性变化与样本免疫组成结合解读。','Interpret pathway activity alongside sample immune composition.')]);
    if(key==='tf')steps.unshift(['extra-activity','TF 活性推断','TF activity',lng('比较已注释的调控因子与有方向的靶基因评分，检查注释和活性是否一致。','Compare annotated regulators with activity inferred from signed target sets.')]);
    if(key==='deletion'&&done.deletion?.rows[1]){
      const neighbor=done.deletion.rows[1][0];
      steps.unshift(['expression','检查网络邻居','Inspect a network neighbor',lng('查看 '+neighbor+' 的表达分布，核对最强连接是否受个别样本影响。','Inspect '+neighbor+' expression for unusual samples that could influence the strongest edge.'),'','',neighbor]);
    }
    if(key==='prediction'&&done.prediction?.rows[1]){
      const baseline=done.prediction.rows[1];
      steps.unshift(['qc','复核误判样本','Check classification errors',lng(baseline[0]+' 在当前阈值下有 '+baseline[9]+' 例假阳性、'+baseline[11]+' 例假阴性。对照折外预测表和样本相关性排查异常值。',baseline[0]+' had '+baseline[9]+' false positives and '+baseline[11]+' false negatives at this cutoff. Compare held-out predictions with sample correlations.')]);
    }
    if(key==='expression'&&human)steps.unshift(['extra-dgidb','查询基因注释','Check gene annotations',lng('使用已核对的基因符号查阅药物互作类型和原始证据。','Use verified gene symbols to inspect drug interaction types and their underlying evidence.')]);
    if(key==='gsea'&&!steps.some(step=>step[0]==='pathwayScores'))steps.unshift(['gsva','样本通路活性','Pathway activity',lng('比较通路得分的组内分布，检查是否由少量样本驱动。','Review within-group pathway scores to see whether a few samples drive the signal.')]);
  }
  container.replaceChildren(...steps.map(([view,zh,en,explanation,english,source,target])=>{
    const row=document.createElement('li');
    const button=document.createElement('button');
    button.className='secondary';
    button.type='button';
    button.textContent=lng(zh,en);
    button.onclick=()=>{
      goToView(view);
      if(view==='enrichment')updateEnrichmentSources(source||'all');
      if(view==='expression'&&target){$('expressionGene').value=target;$('expressionSecond').value='';}
      if(view==='pathwayScores')loadPathwayScores(target).catch(error=>message('pathwayScoresAdvancedStatus',error.message,true));
      if(view==='genetics')$(target+'Panel').open=true;
    };
    const detail=document.createElement('span');
    detail.textContent=english?lng(explanation,english):explanation;
    row.append(button,detail);
    return row;
  }));
}

const moduleActions=document.createElement('div');
moduleActions.className='guidance-controls';
const moduleLabel=document.createElement('label'),moduleCaption=document.createElement('span'),moduleSelect=document.createElement('select');
const moduleOverlap=document.createElement('button');
moduleOverlap.type='button';
moduleOverlap.className='secondary';
moduleLabel.append(moduleCaption,moduleSelect);
moduleActions.append(moduleLabel,moduleOverlap);
resultGuides.network.next.before(moduleActions);
moduleSelect.onchange=refreshResultGuides;
moduleOverlap.onclick=()=>{
  const selected=moduleSelect.value;
  const moduleGenes=cells(state.networkResult.files.modules).slice(1).filter(([,name,gene])=>name===selected&&gene).map(row=>row[2]);
  const differential=state.result.rows.filter(row=>row.call&&row.gene).map(row=>row.gene);
  if(!moduleGenes.length||!differential.length)return;
  $('overlapInput').value=[...new Set(differential)].join('\n');
  $('overlapOther').value=[...new Set(moduleGenes)].join('\n');
  goToView('venn');
  calculateOverlap(selected);
};
function updateModuleActions(){
  const network=state.networkResult;
  if(moduleActions.network!==network){
    moduleActions.network=network;
    const available=new Set(network?cells(network.files.modules).slice(1).filter(row=>row[2]).map(row=>row[1]):[]);
    moduleSelect.replaceChildren(...(network?.modules||[]).filter(([name])=>available.has(name)).map(([name])=>new Option(name,name)));
  }
  moduleActions.hidden=!moduleSelect.options.length||!state.result?.rows.some(row=>row.call&&row.gene);
  moduleCaption.textContent=lng('目标模块','Target module');
  moduleOverlap.textContent=lng('与已有差异基因取交集','Intersect with differential genes');
}
function refreshResultGuides(){
  if(typeof refreshAdvancedGuides==='function')refreshAdvancedGuides();
  updateModuleActions();
  for(const [key,{panel,title,summary,next,choices,nav,goal,scenario}] of Object.entries(resultGuides)){
    const info=explainResult(key);
    panel.hidden=!info;
    if(!info)continue;
    title.textContent=lng('结果解读','Interpretation');
    summary.textContent=info;
    next.textContent=lng('推荐下一步','Suggested next steps');
    for(const [field,caption,value] of [
      [goal,lng('研究目标','Research goal'),researchGoal],
      [scenario,lng('研究场景','Research setting'),researchScenario||'auto']
    ]){
      if(!field)continue;
      field.caption.textContent=caption;
      options(field.select.id,field.items.map(([id,zh,en])=>[id,lng(zh,en)]),value);
    }
    choices.className='next-analysis-list';
    renderNextAnalyses(choices,key);
    nav.textContent=lng('返回右上方选择分析','Back to the analysis menu');
  }
}
for(const [parent,trigger] of Object.values(resultGuideTargets)){
  new MutationObserver(refreshResultGuides).observe($(trigger),{childList:true,subtree:true});
  if(parent.endsWith('Result'))new MutationObserver(refreshResultGuides).observe($(parent),{attributes:true,attributeFilter:['hidden']});
}
$('language').addEventListener('click',refreshResultGuides);
refreshResultGuides();
