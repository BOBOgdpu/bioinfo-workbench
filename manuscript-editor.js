'use strict';

// Assemble the two languages from one run. The same code also handles reports
// reconstructed from an earlier archive with the original figure bytes.
const reportingRelease='bulk-2.22.0';
const sourceRepository='https://github.com/BOBOgdpu/bioinfo-workbench/tree/pages-v63';

function manuscriptContext(study,zh){
  const {settings,rows,plan,mapping,englishNames,sourceType}=study;
  const {source,reference,comparison,cohort}=settings;
  const [ref,test]=zh?chineseGroups(source,reference,comparison):englishNames.map(s=>s.replace(/^(Primary|Normal) /,m=>m.toLowerCase()));
  const hubs=rows('final-hub').map(x=>x.gene).filter(Boolean);
  const deg=mapping.n;
  const context={...study,zh,ref,test,cohort,hubs,deg,
    say:(cn,en)=>zh?cn:en,
    fmt:n=>Number(n).toLocaleString('en-US'),
    paired:cohort.paired>0,blocked:cohort.repeated>0,
    hasSwap:!!cohort.sensitivity?.estimated,
    isTCGA:sourceType==='xena'||sourceType==='gdc',
    module:rows('WGCNA-module-traits').find(x=>x.selected==='TRUE'),
    linked:rows('topology-rankings').length,
    lm:rows('LM22-groups'),cv:rows('CV-metrics')[0],
    fixed:rows('bootstrap-stability'),
    reruns:rows('full-bootstrap-audit').filter(x=>x.status==='completed'),
    splits:rows('GSVA-permutation')
  };
  context.findings=plan?manuscriptFindings(context):{conclusions:[],discussion:[]};
  context.stats=plan?manuscriptStatistics(context):{};
  return context;
}

function analysisTitle(c){
  const {say,sourceType,settings,ref,test,plan,reruns,cv,blocked,hubs}=c;
  const suffix=sourceType==='upload'?'':' ('+settings.source+')';
  const prefix=sourceType==='upload'?'':settings.source+' 队列';
  const contrast=test+'与'+ref;
  if(reruns.length)return say(prefix+contrast+'的表达差异与枢纽基因筛选稳定性',
    'Stability of transcriptomic differences and hub selection in '+test+' and '+ref+suffix);
  if(cv)return say(prefix+contrast+'的表达特征与分类模型内部验证',
    'Transcriptomic profiles and internal validation of a classifier for '+test+' and '+ref+suffix);
  const focus=plan&&hubs.length?say('表达差异与共表达网络','Differential expression and co-expression networks'):
    say('转录组差异','Transcriptomic differences');
  return say(prefix+contrast+'的'+focus,focus+' in '+test+' and '+ref+suffix);
}

function studyAbstract(c){
  const {say,zh,settings,cohort:k,deg,fmt,test,ref,blocked,hasSwap,paired,module,linked,cv,lm,reruns,fixed,hubs,rows,findings,plan}=c;
  const intro=reruns.length?say('比较两组的基因表达，并评估样本构成对枢纽基因筛选的影响。',
    'We compared gene expression between groups and examined how sample composition affected hub selection.'):
    cv?say('评估基因表达特征对两组样本的区分能力及其在预设阈值下的误判。',
      'We assessed how well expression profiles distinguished the two groups and examined errors at the prespecified threshold.'):
      say('比较两组的表达差异'+(linked?'，并识别与表型相关的网络枢纽':'')+'。',
        'We characterized differences in gene expression'+(linked?' and prioritized network hubs associated with the phenotype':'')+'.');
  const model=modelLabel(settings.method,zh);
  const pair=paired?say('，其中 '+k.paired+' 名受试者提供了配对样本',', including pairs from '+k.paired+' participants'):'';
  const methods=[say('使用 '+model+' 比较'+test+'与'+ref+'，共纳入 '+k.n+' 份样本'+pair+'。',
    'We compared '+test+' with '+ref+' using '+model+' in '+k.n+' samples'+pair+'.')];
  if(blocked)methods.push(say('模型考虑同一受试者内的相关性'+(hasSwap?'，并以两套互补选样检验结果对取样的敏感性':'')+'。',
    'The model accounted for within-participant correlation'+(hasSwap?', and we repeated the contrast in two complementary sample selections':'')+'.'));
  if(lm.length&&linked)methods.push(say('用 LM22 估计相对免疫组成，并将共表达模块与差异基因的交集用于 STRING 网络筛选。',
    'We estimated relative immune composition with LM22 and ranked differentially expressed module members in STRING.'));
  if(fixed.length&&reruns.length)methods.push(say('重抽样分别检验固定基因的表达差异和完整流程中基因的再次入选情况。',
    'Resampling assessed expression contrasts for fixed genes and selection frequencies after repeating the full screen.'));
  else if(reruns.length)methods.push(say('每次自助重抽样均从差异分析开始重新筛选候选基因。',
    'We repeated candidate selection from differential expression onward in each bootstrap sample.'));
  else if(fixed.length)methods.push(say('固定候选基因名单后，重抽样评估表达差异的稳定性。',
    'We resampled the cohort to assess expression differences for a fixed set of candidates.'));
  if(cv)methods.push(say('分层五折交叉验证在每个训练折内重复特征筛选。',
    'Stratified five-fold cross-validation repeated feature selection within each training fold.'));
  const s=k.sensitivity;
  let first=say('共检出 '+fmt(deg)+' 个差异表达基因','We identified '+fmt(deg)+' differentially expressed genes');
  if(hasSwap&&s.total)first+=say('，其中 '+(100*s.both/s.total).toFixed(1)+'% 在两次选样中均保持方向并达到阈值',
    ', of which '+(100*s.both/s.total).toFixed(1)+'% retained direction and met both thresholds in both sample selections');
  const results=[first+say('。','.')];
  const lead=lm.filter(x=>x.padj!==''&&+x.padj<settings.cuts.immQ&&+x.delta!==0).sort((a,b)=>a.padj-b.padj)[0];
  if(lead){
    const cell=lead.cell.replace(/\./g,' ');
    const difference=Math.abs(lead.delta*100).toFixed(2);
    results.push(say(test+'中'+cell+'的估计相对比例较'+ref+(lead.delta>0?'高 ':'低 ')+difference+' 个百分点。',
      'The estimated relative fraction of '+cell+' was '+difference+' percentage points '+(lead.delta>0?'higher':'lower')+' in '+test+' than in '+ref+'.'));
  }else if(lm.length)results.push(say('校正后未检出免疫细胞相对比例的组间差异。','No immune fraction met the adjusted threshold.'));
  if(reruns.length&&hubs.length){
    const freq=hubs.map(g=>reruns.filter(x=>x.retained.split(';').includes(g)).length);
    const range=Math.min(...freq)===Math.max(...freq)?String(freq[0]):Math.min(...freq)+'–'+Math.max(...freq);
    results.push(say(hubs.length+' 个候选基因各自在 '+reruns.length+' 次完整重筛中入选 '+range+' 次。',
      'Each of the '+hubs.length+' candidates was selected in '+range+' of '+reruns.length+' complete screens.'));
  }else if(reruns.length){
    const empty=reruns.filter(x=>!x.retained.trim()).length;
    results.push(say('全队列未筛得枢纽基因。完成的 '+reruns.length+' 次重筛中，'+empty+' 次未选出基因。',
      'The full-cohort screen retained no hubs. Of '+reruns.length+' completed bootstrap screens, '+empty+' retained no genes.'));
  }else if(cv){
    const sens=(100*cv.sensitivity).toFixed(1)+'%',spec=(100*cv.specificity).toFixed(1)+'%';
    results.push(say('合并折外预测的 AUC 为 '+(+cv.AUC).toFixed(3)+'。在阈值 '+cv.cutoff+' 下，灵敏度为 '+sens+'，特异度为 '+spec+'。',
      'The pooled out-of-fold AUC was '+(+cv.AUC).toFixed(3)+'. At a threshold of '+cv.cutoff+', sensitivity was '+sens+' and specificity was '+spec+'.'));
    const training=rows('CV-training-audit');
    const empty=training.filter(x=>x.model_features==='intercept only').length;
    if(empty)results.push(say('主轮交叉验证中，'+training.length+' 个训练折有 '+empty+' 个未筛得特征，仅按训练集阳性率预测。',
      'In the primary validation, '+empty+' of '+training.length+' training folds yielded no features, so predictions for their held-out samples used the training prevalence alone.'));
  }else if(module&&hubs.length){
    const overlap=rows('WGCNA-DEG-intersection').length;
    results.push(say(module.module+' 模块中有 '+overlap+' 个基因同时通过模块和差异筛选，拓扑排名后保留 '+hubs.length+' 个候选基因。',
      'Of '+overlap+' genes passing both the '+module.module+' membership screen and differential testing, '+hubs.length+' were retained by network ranking.'));
  }
  const main=findings.conclusions[0]||directionSummary(c);
  const singleClass=cv&&(+cv.sensitivity===0||+cv.specificity===0);
  const scope=singleClass?say('预设阈值下未能识别'+(+cv.specificity===0?ref:test)+'样本，模型的区分能力未转化为可靠的分类。','At the prespecified threshold the classifier failed to recognize any samples from '+(+cv.specificity===0?ref:test)+'.'):
    cv&&Math.min(cv.sensitivity,cv.specificity)<.7?say('两组识别能力不均衡，仍需独立验证。','Uneven class performance limits the interpretation of discrimination in this single cohort.'):
    s?.exploratory?say('差异基因名单对选样敏感，需独立验证。','The gene list was sensitive to tissue selection and requires independent assessment.'):
    say('该单队列结果有待独立验证。','These single-cohort results require independent validation.');
  const parts=[intro,methods.join(zh?'':' '),results.join(zh?'':' '),main+say('',' ')+scope];
  const labels=zh?['目的','方法','结果','结论']:['Objective','Methods','Results','Conclusion'];
  const prose=parts.map((p,i)=>labels[i]+say('　','. ')+p);
  return [say('摘要','Abstract'),...(zh?prose:[prose.join(' ')])];
}

function directionSummary({mapping,test,say,fmt}){
  if(!mapping.n)return say('当前样本中没有基因同时达到效应量和显著性阈值。',
    'No gene met both the statistical and effect-size criteria in this cohort.');
  return say('与参照组比较，'+test+'中 '+fmt(mapping.up)+' 个基因表达较高，'+fmt(mapping.down)+' 个基因表达较低。',
    'Relative to the reference group, '+fmt(mapping.up)+' genes showed higher expression and '+fmt(mapping.down)+' showed lower expression in '+test+'.');
}


// Use one section for implementation details so that the design can be read
// without interrupting the rationale for each analysis.
function articleMethods(original,c){
  const {say,zh,settings,rows,plan,stats,cohort,module,linked,reruns,fixed,cv,lm,hasSwap}=c;
  const methods=[original[0]];
  if(plan&&cohort.n<20){
    methods.push({heading:say('分析层次与研究问题','Analysis hierarchy')},
      say('主分析比较两组的基因表达差异。免疫组成与通路分析用于解释表达模式。纳入样本不足 20 份，按预设规则跳过共表达网络构建和依赖该网络的枢纽基因筛选。',
        'The primary analysis compared gene expression between groups. Immune composition and pathways provided context for the expression patterns. The cohort fell below the prespecified minimum of 20 samples for co-expression analysis, so we omitted network construction and downstream hub selection.'));
  }else if(plan){
    methods.push({heading:say('分析层次与研究问题','Analysis hierarchy')},
      say('主分析依次回答三个问题。两组有哪些表达差异？免疫细胞的相对组成有何变化？与分组正相关的共表达模块中，哪些差异基因同时位于互作网络的中心？通路和免疫评分用于解释组织差异，不参与候选基因的筛选。'+
         (fixed.length||reruns.length||cv?'内部重抽样用于检验主分析的稳健性。':'')+'调控因子、药物互作及补充分析用于提出后续研究假设。',
        'The primary analyses examined differential expression, relative immune composition and the prioritization of network hubs among differentially expressed members of a positively associated module. We used pathway and immune scores to interpret the tissue contrast. Neither determined eligibility for hub selection.'+
         (fixed.length||reruns.length||cv?' Internal resampling assessed the robustness of the primary findings.':'')+' Regulatory annotations, drug interactions and supplementary analyses generated hypotheses for follow-up.'));
  }
  for(const item of original.slice(1)){
    if(item.heading){methods.push(item);continue;}
    const paragraph=item
      .replace('We used differential expression and phenotype-associated co-expression to define the candidate set for network analysis. Pathway and cell-composition analyses provided biological context and did not determine eligibility. Multiplicity adjustments were applied within the reported test families. All follow-up analyses used the same cohort and were exploratory. ','')
      .replace(/分析环境为 Python [^。]+。/g,'')
      .replace(/Statistical environment: Python [^)]*\)\./g,'')
      .replace(/分析环境为 R [^。]+。/g,'')
      .replace(/Statistical environment: R [^.]*?(?:\d[\d.]+)(?: \([^)]*\))?\.(?=\s|$)/g,'')
      .replace(/using R version [\d.]+ with dynamicTreeCut [\d.]+(?=\. )/g,'with dynamic tree cutting')
      .replace(/采用 limma [\d.]+ 对/g,'采用 limma 对')
      .replace(/using limma [\d.]+ linear/g,'using limma linear')
      .replace(/We tested ([\d,]+) differentially expressed genes against a background/,'We tested the differentially expressed genes against a background')
      .replace('. The nominal module screen was exploratory. Module counts depend on the variance filter, minimum size and merge threshold','')
      .replaceAll('Participant CR2 tests. BH adjustment was applied over TFs','We used participant-clustered CR2 tests and applied BH correction across TFs')
      .trim();
    if(paragraph)methods.push(paragraph);
  }
  if(module){
    const reason=[say('正相关筛选聚焦于比较组中模块特征值较高的协同表达模式。在达到名义显著性阈值的模块中，按相关系数选择一个模块，可在查阅功能注释前固定筛选范围。该规则会忽略反向变化或相关性次强的模块。',
      'The positive screen focused on coordinated expression patterns with higher eigengene values in the comparison group. Taking the largest positive correlation among eligible modules fixed a single search space before functional interpretation. Inverse associations and weaker positive modules therefore fell outside the screen.')];
    if(linked){
      const limit=settings.hubLimit??5;
      reason.push(say('预先将主名单上限定为 '+limit+' 个，以限制逐基因分层和后续检验的数量。上限属于报告设计，未按分组预测效果优化，完整排名交集另列于补充表。',
        'We capped the panel at '+limit+' genes to limit the number of downstream gene-specific contrasts. This design choice was independent of predictive performance. The supplementary tables retain the entire rank intersection.'));
    }
    const idx=methods.findIndex(m=>m.heading==='WGCNA and hub selection'||m.heading==='共表达网络与枢纽基因筛选');
    const end=methods.findIndex((m,i)=>i>idx&&m.heading);
    methods.splice(end<0?methods.length:end,0,reason.join(zh?'':' '));
  }
  if(stats.methods?.length){
    methods.push({heading:say('区间估计与内部参照','Interval estimates and internal benchmarks')},
      stats.methods.join(zh?'':' '));
  }
  const table=plan?familyRows(c):[];
  if(table.length>1){
    const pairs=table[0][1].includes('/');
    methods.push({heading:say('表 1　多重检验家族与报告位置','Table 1. Multiple testing families and reporting locations')},
      {table},
      say('每行列出有可用校正值的检验数。各家族分别按 Benjamini–Hochberg（BH）法校正。'+
         (pairs?'同一行有两个数字时，依次为主分析和完整配对复核的检验数，分别校正。':'')+
         '枢纽基因表达沿用全体表达特征的校正结果。',
         'Counts include tests with an available adjusted value. Each family received a separate Benjamini–Hochberg (BH) correction.'+
         (pairs?' Paired entries give the main and complete-pair test counts, each adjusted separately.':'')+
         ' Hub expression retained the adjustment across all tested expression features.'));
  }
  const runtime=[settings.runtime,settings.software||[settings.method,settings.version].filter(Boolean).join(' ')].filter(Boolean).join(zh?'，':', ');
  const software=[];
  if(runtime)software.push(say('运行日志记录的统计环境为 '+runtime+'。','The analysis log recorded '+runtime+'.'));
  const release=settings.release;
  software.push(say((release?'分析版本为 '+release+'，':'')+'报告版本为 '+reportingRelease+'。',
    (release?'The analysis used '+release+'. ':'')+'We generated the report with '+reportingRelease+'.'));
  const runs=[];
  if(hasSwap&&cohort.paired)runs.push(say('配对组织互换','tissue exchange'));
  if(plan){
    if(['hallmark','kegg','reactome'].some(lib=>rows('GSEA-'+lib).length))runs.push('GSEA');
    if(linked&&Number(settings.algorithms)>=4)runs.push('EPC');
    if(fixed.length||reruns.length)runs.push(say('自助重抽样','bootstrap resampling'));
    if(c.splits.length)runs.push(say('通路置换','pathway permutations'));
    if(cv)runs.push(say('首次交叉验证','primary cross-validation'));
    if(rows('research-step-audit').some(x=>/consensus\s*cluster/i.test(x.step)&&x.status==='completed'))runs.push(say('共识聚类','consensus clustering'));
  }
  if(runs.length)software.push(say(runs.join('、')+'使用随机种子 2026。','Seed 2026 was used for '+new Intl.ListFormat('en').format(runs)+'.'));
  if(cv&&rows('CV-repeat-summary').length)software.push(say('重复交叉验证使用种子 2027。','The repeat cross-validation used seed 2027.'));
  if(stats.seeds)software.push(say('附加分析的随机种子分别为'+stats.seeds+'。',
    stats.seeds==='interval estimation 4301'?'The seed for interval estimation was 4301.':'The additional analyses used '+stats.seeds.replace(/(\d{4})/g,'(seed $1)')+'.'));
  methods.push({heading:say('软件与可重复性','Software and reproducibility')},software.join(zh?'':' '));
  return methods;
}

function articleResults(section,supplement,c){
  const {say,zh,findings:f,stats}=c;
  const result=[section[0]];
  const connect=zh?'':' ';
  function interpret(...sentences){
    const text=sentences.filter(Boolean).join(connect);
    if(!text)return;
    const last=result.at(-1);
    if(result.length>1&&typeof last==='string'&&last.length+text.length<(zh?255:925))result[result.length-1]+=connect+text;
    else result.push(text);
  }
  let topic='';
  function closeTopic(){
    switch(topic){
      case 'Differential expression':
      case '差异表达的功能背景': interpret(f.de);break;
      case 'Immune microenvironment':
      case '微环境差异': interpret(f.immune);break;
      case 'WGCNA and hub selection':
      case '从共表达模块到候选基因': interpret(f.network);break;
      case 'Pathway associations':
      case 'Internal stability and pathway associations':
      case '枢纽基因分层与通路活性': interpret(f.functional);break;
      case 'Model performance':
      case '内部验证的分类表现': interpret(f.model);break;
      case 'TF–hub annotations and drug interactions':
      case 'Global TF activity and hub associations':
      case '转录调控线索与药物互作记录':
        if(c.rows('TF-activity').some(x=>x.padj!==''&&+x.padj<c.settings.cuts.tfQ))interpret(f.exploration);
        break;
    }
  }
  const insertOnce=new Set();
  function addOnce(key){
    if(insertOnce.has(key)||!stats[key])return;
    insertOnce.add(key);
    interpret(stats[key]);
  }
  for(const item of section.slice(1)){
    if(item.heading){
      closeTopic();
      topic=item.heading;
      let name=topic;
      if(topic==='WGCNA and hub selection')name=c.linked?'Co-expression and network hubs':'Co-expression screening';
      if(topic==='Internal stability and pathway associations'||(topic==='Pathway associations'&&c.reruns.length)){
        name=c.fixed.length?'Expression stability and repeat selection':'Repeat selection and pathway analysis';
      }
      if(!c.hubs.length){
        if(topic==='Global TF activity and hub associations')name='Global TF activity';
        if(topic==='Pathways by phenotype and hub expression')name='Pathways by phenotype';
        if(topic==='表达差异与基因名单的稳定性')name='重抽样筛选结果';
      }
      result.push({heading:name});
      continue;
    }
    const collinear=item.search(/Strict intersection:|不同范围的共线性评估显示/);
    if(collinear>=0){
      if(collinear>0){
        result.push(item.slice(0,collinear).trim());
        addOnce('module');
      }
      supplement.push({heading:say('候选名单长度与共线性','Panel size and collinearity')},
        item.slice(collinear).replace(' The feature cap did not change the strict intersection.',''));
      continue;
    }
    let p=item.replace('The study design and main findings are summarized in Figure 1. ','')
      .replace('of PCA input variance','of the variance in the selected features')
      .replace('The screen flagged','The principal component analysis (PCA) identified')
      .replace('PCA served as sample quality control. ','')
      .replace('The hub selection cap was 5 per selection. ','')
      .replace('The positive module screen yielded ','The selected module and differential expression list shared ')
      .replace('. These associations provide hypotheses for experimental review ',' ')
      .replace('The expression effect retention rates were','With the panel held fixed, the proportions of replicates retaining the expression contrast were')
      .replace('The original hubs were retained after full reselection at the following frequencies:','Reselection counts for the original candidates were')
      .replace(/Full cohort \(n = \d+\): (\d+) of (\d+) contrasts met /,'Across the full cohort, $1 of $2 hub-stratified pathway contrasts met ');
    if(!zh&&p.includes('TRRUST returned')){
      const unknown=c.rows('TRRUST-directed-links').filter(x=>x.display_mode==='direction unannotated').length;
      p=p.replace(/TRRUST returned (\d+) TF–hub annotations, with (\d+) TF target sets below adjusted P ([\d.]+)(?= )/,
        (_,edges,hits,q)=>'TRRUST linked transcription factors to the hubs through '+edges+' annotations'+(unknown?', including '+unknown+' without a recorded direction':'')+'. '+(+hits?hits+' target sets met':'No target set met')+' the enrichment criterion of BH-adjusted P < '+q);
    }
    if(!zh&&topic==='Differential expression'&&c.figures.some(x=>String(x.number)==='1')&&result.length===2&&!p.includes('Figure 1'))p='Figure 1 outlines the study design. '+p;
    const isFixed=p.includes('With the panel held fixed')||p.includes('固定名单时');
    const isRerun=p.includes('full screening pipeline')||p.includes('完整流程')||p.includes('全部流程');
    const isSplit=/Across the full cohort, \d+ of \d+ hub-stratified|全队列（n = \d+）共有/.test(p);
    if(!zh&&isSplit&&topic==='Internal stability and pathway associations'){
      result.push({heading:'Pathway differences by hub expression'});
    }
    if(isSplit&&stats.pathway){
      const fraction=stats.pathway.match(/\d+\.\d+%/)?.[0];
      if(fraction){
        p=zh?p.replace(/(\d+\/\d+) 项比较达到/,'$1 项比较（'+fraction+'）达到'):
          p.replace(/(\d+ of \d+) hub-stratified/,'$1 ('+fraction+') hub-stratified');
      }
    }
    if(isSplit&&!zh){
      const details=p.match(/(?:[^ .]+ \(high n=\d+, low n=\d+, median [^)]+\)(?:, |\. ))+/)?.[0];
      if(details){
        p=p.replace(details,'');
        supplement.push({heading:'Group sizes at the hub-specific medians'},details.trim());
      }
    }
    if(!zh&&topic==='Model performance'){
      const predictors=p.match(/Fold-specific predictors were [^.]+\./);
      if(predictors){
        supplement.push({heading:'Selection across training folds'},predictors[0]);
        p=p.replace(predictors[0],'').trim();
      }
    }
    if(!zh&&topic==='Immune microenvironment'&&p.includes('The expression matrix covered')){
      const index=p.indexOf('The expression matrix covered');
      result.push(p.slice(0,index).trim());
      addOnce('immune');
      p=p.slice(index);
    }
    if(!zh&&isFixed&&p.includes('The full screening pipeline')){
      const index=p.indexOf('The full screening pipeline');
      result.push(p.slice(0,index).trim());
      addOnce('stability');
      p=p.slice(index);
    }
    if(!zh&&isRerun&&p.includes(' pathways differed between the original phenotype groups')){
      const split=p.search(/\d+ of \d+ pathways differed between the original phenotype groups/);
      if(split>0){
        result.push(p.slice(0,split).trim());
        addOnce('stability');
        addOnce('control');
        result.push({heading:'Pathways by phenotype and hub expression'});
        topic='Pathway associations';
        p=p.slice(split);
      }
    }
    if(p)result.push(p);
    if(topic==='Immune microenvironment'||topic==='微环境差异')addOnce('immune');
    if(topic==='WGCNA and hub selection'||topic==='从共表达模块到候选基因')addOnce('module');
    if(isFixed)addOnce('stability');
    if(isRerun)addOnce('control');
    if(isSplit&&stats.pathway){
      const detail=stats.pathway.replace(/^This represents [\d.]+% of eligible full-cohort contrasts\. */,'')
        .replace(/^达到阈值的比较占全队列合格比较总数的 [\d.]+%。/,'');
      interpret(detail);
    }
  }
  closeTopic();
  return result;
}

function studyContribution(c){
  const {say,zh,cohort:k,paired,hasSwap,blocked,reruns,fixed,hubs,cv}=c;
  const text=[];
  if(blocked){
    const pairedOnly=k.paired*2===k.n;
    if(paired&&!pairedOnly&&k.n>k.paired*2&&k.repeated===k.paired&&/duplicateCorrelation/.test(k.fit)){
      text.push(say('配对组织可以控制个体间差异，单次取样的组织则扩大了观察范围。以受试者为分块单位，使用 limma 的 duplicateCorrelation 估计个体内相关性，使两类样本都能参与主分析。',
        'The paired tissues provided within-person comparisons, while participants sampled once broadened the cohort. Estimating within-person correlation with limma’s duplicateCorrelation let us use both sources of information in a single model.'));
    }else text.push(say('在表达模型中考虑同一受试者内的相关性，使重复采样的组织得以保留。',
      'Accounting for within-person correlation allowed the expression model to retain repeated specimens.'));
  }
  if(hasSwap&&k.sensitivity.total){
    const s=k.sensitivity;
    const p=(s.both*100/s.total).toFixed(1)+'%';
    text.push(say('两次互补选样只改变同一受试者保留的样本，因而能直接检验名单对选样的敏感性。两次都保持同向且达到阈值的基因占 '+p+'，'+
      (s.exploratory?'低于预设的 80% 保留标准，表明名单受选样影响较大。':'达到预设的 80% 保留标准。'),
      'Changing only the retained specimens for repeatedly sampled participants isolated the effect of sample choice. The proportion of genes meeting the thresholds in the original direction in both selections ('+p+') '+(s.exploratory?'fell below':'met')+' the prespecified 80% retention criterion.'));
  }
  const network=c.rows('WGCNA-diagnostics')[0];
  if(!c.linked&&network&&network.power==='NA'){
    text.push(say('候选软阈值均未达到预设拟合标准，主分析无法据此确定共表达模块和枢纽基因。',
      'No tested soft power met the prespecified fit criterion, so the primary analysis yielded no co-expression modules or hub genes.'));
  }else if(!text.length&&!c.linked){
    text.push(say('本研究在同一队列内比较两组的表达差异，现有结果不足以确定网络枢纽。',
      'We compared expression profiles within one cohort. The available results did not establish a set of network hubs.'));
  }
  if(!text.length)text.push(say('研究以单队列内部的证据一致性为重点，分别考察组间效应与分子网络中的位置。',
    'This study examined concordance within one cohort by relating group differences to a gene’s position in the co-expression and interaction networks.'));
  if(reruns.length&&!hubs.length&&reruns.some(x=>x.retained.trim())){
    text.push(say('仅在部分重抽样中入选的基因提示筛选对样本构成敏感，不能据此替代全队列的筛选结果。',
      'Selection in individual bootstrap samples suggests sensitivity to sample composition. These genes do not define a full-cohort panel.'));
  }
  if(fixed.length&&reruns.length&&hubs.length){
    const counts=hubs.map(g=>reruns.filter(x=>x.retained.split(';').includes(g)).length);
    const lowest=Math.min(...counts);
    const weakest=hubs.filter((g,i)=>counts[i]===lowest);
    const contrast=lowest===Math.max(...counts)?say('所有候选基因的重选次数相同。',
      'All candidates had the same reselection count.'):
      say('其中 '+weakest.join('、')+' 的重选次数最少，在 '+reruns.length+' 次中入选 '+lowest+' 次。',
        new Intl.ListFormat('en').format(weakest)+' had the lowest reselection count ('+lowest+' of '+reruns.length+').');
    text.push(say('固定名单后的重抽样回答表达差异能否维持。每次从差异分析重新开始，则同时检验代表特征、模块组成、互作网络及排名边界对名单的影响。'+contrast+'这两项指标区分了效应的可重复性和候选基因入选的可重复性。',
      'Resampling a fixed panel asks whether its expression contrasts persist. Starting again from differential testing also exposes sensitivity to feature mapping, module membership, network edges and rank thresholds. '+contrast+' A persistent expression contrast can therefore coexist with variable selection of the corresponding gene.'));
  }
  if(cv)text.push(say('每折都从训练样本重新筛选基因，折外预测因而反映了从基因筛选到模型拟合的全部步骤。阈值下的分组误判数说明了总体排序能力在实际分类中的表现。',
      'Repeating selection in each training fold allowed held-out predictions to evaluate the entire procedure. Class-specific errors show how well the ranking translated into classification at the chosen cutoff.'));
  return text.join(zh?'':' ');
}

function studyDiscussion(c,cite){
  const {zh,say,sourceType,settings,cohort:k,clinical,findings:f,stats,cv,blocked}=c;
  const discussion=[say('讨论','Discussion'),{heading:say('本研究的增量贡献','What this analysis adds')},studyContribution(c)];
  const audit=c.rows('research-step-audit');
  const skippedValidation=audit.find(row=>row.step==='Internal cross-validation'&&row.status==='dependency');
  const unavailable=audit.filter(row=>row!==skippedValidation&&!['completed','empty'].includes(row.status));
  if(unavailable.length){
    const stages=unavailable.map(row=>row.step).join(zh?'、':', ');
    discussion.push(say('以下分析未完整执行，解释范围限于已有结果。'+stages+'。','Interpretation was restricted to the available results. Incomplete steps included '+stages+'.'));
  }
  if(f.discussion.length)discussion.push({heading:say('表达程序与组织组成','Expression programs and tissue composition')},...f.discussion);
  const related=literatureComparison({...c,source:c.isTCGA?settings.source:'',ref:settings.reference,test:settings.comparison,
    hasReselection:c.reruns.length>0,cuts:settings.cuts,cite});
  if(related.length)discussion.push({heading:say('与既往研究的比较','Comparison with earlier studies')},...related);
  const limitations=[];
  if(skippedValidation)limitations.push(say('样本构成未达到五折验证要求，因此未拟合分类模型。验证要求至少 26 份样本，每组至少 5 名独立受试者，且每折训练集至少 20 份样本，训练集和测试集都包含两组。',
    'We omitted classifier fitting because the sample distribution did not support five-fold validation. The design required at least 26 samples, at least five independent participants per group, at least 20 training samples per fold and representation of both groups in every training and test set.'));
  if(k.minor/k.n<.1)limitations.push(say('样本较少的一组占比不足 10%，其估计对个别样本更为敏感。',
    'The smaller group comprised less than 10% of samples, making estimates sensitive to individual observations.'));
  if(!k.identified)limitations.push(say('缺少受试者标识，无法排除同一个体的重复取样。','Without participant identifiers, repeated sampling could not be ruled out.'));
  if(sourceType==='xena')limitations.push(say('低丰度基因的表达差异易受 TPM 对数转换所用伪计数影响。',
    'For low-abundance transcripts, the pseudocount in the TPM transformation can influence the estimated contrast.'));
  if(c.isTCGA||clinical.results)limitations.push(clinical.results?
    say('亚型或组织学构成仅作描述，未在表达模型中校正。','Histology or subtype distributions were described but were not covariates in the expression model.'):
    say('缺少组织学和亚型资料，无法判断不同亚型是否具有相同的表达模式。','Histology and subtype data were unavailable, precluding assessment of whether the patterns were shared across subtypes.'));
  limitations.push(say('主模型未校正其他临床因素或批次效应。','The primary model omitted additional clinical covariates and batch effects.'));
  const inference=[];
  if(c.lm.length)inference.push(say('表达和免疫组成来自同一矩阵，细胞混合及共享标记可能影响两者的关联。',
    'Expression and immune composition came from the same matrix, so cell mixtures and shared markers can influence their associations.'));
  if(c.module)inference.push(say('模块筛选依据名义 P 值，名单还取决于模块选择、STRING 置信度和排名截点。',
    'Module selection used nominal P values. The candidate panel depends on the selected module, STRING confidence and rank cutoffs.'));
  if(stats.limitations)inference.push(stats.limitations);
  if(c.reruns.length)inference.push(say('完整重筛仅 '+c.reruns.length+' 次，频率估计的精度有限。',
    'With '+c.reruns.length+' complete screens, reselection frequencies have limited precision.'));
  inference.push(say('本研究限于单一队列。'+(cv?'分类表现仅经内部验证。':'')+'需在独立样本中检验可重复性，并以实验评估调控机制。',
    'The analyses used a single cohort. '+(cv?'Model performance was evaluated internally. ':'')+'Independent samples are needed to assess reproducibility, and proposed regulatory mechanisms require experimental testing.'));
  discussion.push({heading:say('局限性','Limitations')},limitations.join(zh?'':' '),inference.join(zh?'':' '));
  return discussion;
}

function articleDeclarations(c,original){
  const {say,plan,sourceType,settings,zh}=c;
  const data=original[2];
  const pub=sourceType!=='upload';
  const lines=[say('声明','Declarations'),{heading:say('数据可用性','Data availability')}];
  if(pub)lines.push(typeof data==='string'&&!data.includes('[')?data:
    say('原始表达数据可通过 '+settings.source+' 获取。','The source expression data are available under accession '+settings.source+'.'));
  else lines.push(say('分析使用研究者提供的表达矩阵，数据共享条件由数据持有方决定。',
    'The analysis used an investigator-supplied expression matrix. Access is governed by the data custodian.'));
  lines.push({heading:say('代码可用性','Code availability')},
    say('第 '+reportingRelease.replace('bulk-','')+' 版双语报告生成代码见 '+sourceRepository,
      'The bilingual report generator is available in release '+reportingRelease+' at '+sourceRepository),
    {heading:say('伦理、经费与利益冲突','Ethics, funding and competing interests')},
    say((pub?'本研究为公开表达数据的二次分析。':'')+'分析记录未提供作者的伦理审查、经费或利益冲突声明。',
      (pub?'This secondary analysis used public expression data. ':'')+'The analysis records contained no author declarations regarding ethics review, funding or competing interests.'),
    {heading:say('写作辅助说明','Writing assistance')},
    say('本稿由双语模板根据实际分析结果生成。模板的撰写与修订使用了人工智能辅助工具。',
      'A bilingual template generated this draft from the analysis results. AI tools assisted in drafting and editing the reporting template.'));
  return lines;
}

// Database identifiers are kept in the source tables. Use natural cell names
// for the same LM22 subsets in the text, including the abstract and intervals.
const manuscriptCellNames={
  'Monocytes':['单核细胞','monocytes'],
  'Mast cells activated':['活化肥大细胞','activated mast cells'],
  'Mast cells resting':['静息肥大细胞','resting mast cells'],
  'T cells CD4 memory activated':['活化记忆 CD4⁺ T 细胞','activated memory CD4⁺ T cells'],
  'T cells CD4 memory resting':['静息记忆 CD4⁺ T 细胞','resting memory CD4⁺ T cells'],
  'T cells CD4 naive':['初始 CD4⁺ T 细胞','naive CD4⁺ T cells'],
  'T cells CD8':['CD8⁺ T 细胞','CD8⁺ T cells'],
  'T cells gamma delta':['γδ T 细胞','γδ T cells'],
  'T cells follicular helper':['滤泡辅助性 T 细胞','follicular helper T cells'],
  'T cells regulatory Tregs':['调节性 T 细胞','regulatory T cells'],
  'NK cells resting':['静息自然杀伤细胞','resting NK cells'],
  'NK cells activated':['活化自然杀伤细胞','activated NK cells'],
  'Macrophages M0':['M0 巨噬细胞','M0 macrophages'],
  'Macrophages M1':['M1 巨噬细胞','M1 macrophages'],
  'Macrophages M2':['M2 巨噬细胞','M2 macrophages'],
  'Dendritic cells activated':['活化树突状细胞','activated dendritic cells'],
  'Dendritic cells resting':['静息树突状细胞','resting dendritic cells'],
  'B cells naive':['初始 B 细胞','naive B cells'],
  'B cells memory':['记忆 B 细胞','memory B cells'],
  'Plasma cells':['浆细胞','plasma cells'],
  'Eosinophils':['嗜酸性粒细胞','eosinophils'],
  'Neutrophils':['中性粒细胞','neutrophils']
};
function figureRange(ids,separator){
  const first=ids[0],prefix=first.startsWith('S')?'S':'';
  const start=Number(first.slice(prefix.length));
  if(ids.length>1&&ids.every((id,i)=>id===prefix+(start+i)))return first+'–'+ids.at(-1);
  return ids.join(separator);
}

function linkChineseFigures(section,c){
  const locations=new Map(c.figures.flatMap(fig=>fig.panels.map(p=>[p.key,fig.number])));
  const profiles=[...locations.keys()].filter(key=>key?.startsWith('GSEA-'));
  const topics={
    '差异表达与样本特征':['volcano','pca','heat'],
    '差异表达的功能背景':['DEG-bp','DEG-kegg','GSVA-phenotype'],
    '微环境差异':['immune-differences','immune-heat','immune-MCP','immune-ssGSEA','immune-xCell'],
    '从共表达模块到候选基因':['WGCNA-networkTrait','STRING-PPI','Hub-expression'],
    '表达差异与基因名单的稳定性':['bootstrap','bootstrap-full'],
    '枢纽基因分层与通路活性':['GSVA-permutation'],
    '内部验证的分类表现':['CV-ROC','CV-PR'],
    '校正后的免疫关联':['immune-correlations'],
    '转录调控线索与药物互作记录':['TRRUST-network','TF-activity','CollecTRI-activity','DGIdb'],
    '组内分层敏感性分析':['GSVA-case'],
    '药物表达签名逆转':['CMap'],
    '免疫逃逸评分':['TIDE'],
    '候选竞争性内源 RNA 网络':['ceRNA'],
    '探索性共识聚类':['CCP','CCP-metrics'],
    '预设表型评分':['Focused-phenotype']
  };
  return section.map((item,i)=>{
    if(typeof item==='string'&&item.startsWith('GSEA ')&&profiles.length){
      const ids=profiles.map(key=>String(locations.get(key)));
      return item.replace(/。$/,'（图 '+figureRange(ids,'、')+'）。');
    }
    const keys=topics[section[i-1]?.heading];
    if(!keys||typeof item!=='string')return item;
    const ids=new Set(keys.map(key=>locations.get(key)).filter(Boolean));
    return ids.size?item.replace(/。$/,'（图 '+[...ids].join('、')+'）。'):item;
  });
}

function articleNotation(value,zh){
  if(!zh)value=value.replace(/Figure S?\d+(?:(?: and |, )Figure S?\d+)+/g,
    labels=>'Figures '+figureRange(labels.match(/S?\d+/g),', '));
  for(const [label,names] of Object.entries(manuscriptCellNames)){
    value=value.replaceAll(label,names[zh?0:1]);
  }
  if(zh)value=value.replace(/([\u4e00-\u9fa5])(?=[A-Za-z])/g,'$1 ')
    .replace(/([\u4e00-\u9fa5]) +(?=[\u4e00-\u9fa5])/g,'$1')
    .replace('其中 0 次未选出基因。','');
  else value=value.replace(/^(monocytes|activated|resting|neutrophils|eosinophils|memory|plasma|naive)\b/,x=>x[0].toUpperCase()+x.slice(1));
  const exponents='⁰¹²³⁴⁵⁶⁷⁸⁹';
  return value
    .replace(/\blog2(?=FC|\b)/g,'log₂')
    .replace(/\b(\d+(?:\.\d+)?)e([+-]?\d+)\b/gi,(_,mantissa,exponent)=>
      mantissa+' × 10'+String(Number(exponent)).replace(/[-\d]/g,x=>x==='-'?'⁻':exponents[x]))
    .replace(/(?<!BH-)\badjusted P\b/g,'BH-adjusted P')
    .replace(/(?<!BH )校正后? P/g,'BH 校正 P')
    .replace(/BH 校正后 P/g,'BH 校正 P')
    .replace(/(?:BH )?FDR(?= [<=>≤≥0-9])/g,zh?'BH 校正 P':'BH-adjusted P')
    .replace(/(?<!-)\bBH (?=[<≤]|\d)/g,zh?'BH 校正 P ':'BH-adjusted P ')
    .replace(/([\u4e00-\u9fa5])BH 校正/g,'$1 BH 校正')
    .replace('below BH-adjusted P ','with BH-adjusted P < ')
    .replace('at  |log₂FC|','at |log₂FC|')
    .replace(/BH-adjusted P < = /g,'BH-adjusted P < ')
    .replace(/\b(\d{4,5})\b(?= (?:genes|measured|terms|features|transcripts|pathways|gene sets|replicates|two-sided|hub-stratified|DEGs|compounds|common genes|of \d)| \(\d+(?:\.\d+)?%\))/g,n=>Number(n).toLocaleString('en-US'))
    .replace(/(BH-adjusted P|nominal P|paired P|BH 校正 P) (?=\d)/g,'$1 = ')
    .replace(/ *\(seed 202[67]\)/g,'')
    .replace(' (seed 2026, add-one correction)',' (add-one correction)')
    .replace(/, seed 2026\)/g,')')
    .replace('（种子 2026）','').replace('以种子 2027 重复五折验证','重复五折验证')
    .replace(/\s+\./g,'.').trim();
}

function prepareArticle(sections,study,zh){
  const c=manuscriptContext(study,zh);
  const {say,plan,findings:f}=c;
  const byTitle=new Map(sections.map(s=>[s[0],s]));
  const section=(cn,en)=>byTitle.get(say(cn,en));
  const refs=(section('参考文献','References')||[]).slice(1).map(text=>text.replace(/^\[\d+\]\s*/,''));
  function cite(key){
    const paper=manuscriptStudies[key];
    if(!refs.includes(paper))refs.push(paper);
    return '['+(refs.indexOf(paper)+1)+']';
  }
  const supplement=(section('补充分析','Supplementary analyses')||[say('补充分析','Supplementary analyses')]).slice();
  const results=section('结果','Results');
  const legends=section('图注','Figure Legends');
  const out=[
    [analysisTitle(c)],studyAbstract(c),
    articleMethods(section('研究方法','Methods'),c),
    plan?articleResults(results,supplement,c):results,
    plan?studyDiscussion(c,cite):section('讨论','Discussion'),
    [say('结论','Conclusion'),f.conclusions.length?f.conclusions.join(zh?'':' '):directionSummary(c)],
    articleDeclarations(c,section('声明','Declarations'))
  ];
  if(supplement.length>1)out.push(supplement);
  if(legends)out.push(plan?compactLegends(legends,c):legends);
  // Number references by first use after moving sections and adding context.
  const numbers=new Map();
  function renumber(match,i){
    const paper=refs[Number(i)-1];
    if(!paper)return match;
    if(!numbers.has(paper))numbers.set(paper,numbers.size+1);
    return '['+numbers.get(paper)+']';
  }
  if(zh&&plan){
    for(const [i,section] of out.entries()){
      if(['结果','补充分析'].includes(section[0]))out[i]=linkChineseFigures(section,c);
    }
  }
  const numbered=out.map(([title,...lines])=>[title,...lines.map(x=>{
    if(typeof x!=='string')return x;
    if(x.endsWith(sourceRepository))return x.replace(/\[(\d+)\]/g,renumber);
    return articleNotation(x,zh).replace(/\[(\d+)\]/g,renumber);
  })]);
  if(numbers.size)numbered.push([say('参考文献','References'),...Array.from(numbers,([paper,n])=>'['+n+'] '+paper)]);
  return numbered;
}
