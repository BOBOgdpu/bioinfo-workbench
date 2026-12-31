'use strict';

Object.assign(tables,{
  group_summary:'各组样本与细胞数',contrasts:'各研究组与对照组比较',
  omnibus_composition:'总体检验 · 细胞比例',omnibus_de:'总体检验 · 群内表达',
  omnibus_audit:'总体检验 · 有效样本与跳过原因',group_means:'各组平均细胞比例'
});
figureNames.group_means='多组总览';
plotNames.group_means='Mean cell fractions across groups';

// The cell atlas and the omnibus tests are shared. Each follow-up has its
// own tables, including the complete pairs available for that contrast.
function prepareGroups(cohort){
  const {core,data}=cohort;
  const groups=core.groups;
  const shared=Object.create(null);
  for(const [name,rows] of Object.entries(data)){
    if(!/^contrast\d+_/.test(name))shared[name]=rows;
  }
  if(!Array.isArray(groups)||new Set(groups).size!==groups.length||
     groups[0]!==core.reference||data.contrasts?.length!==groups.length-1||
     data.group_summary?.length!==groups.length||!data.omnibus_audit?.length){
    throw Error('多组结果缺少组别或检验记录，请重新生成完整结果包。');
  }
  const counts=new Map();
  for(const row of data.cells)counts.set(row.group,(counts.get(row.group)||0)+1);
  const means=[];
  for(const [i,group] of groups.entries()){
    const summary=data.group_summary[i];
    if(summary.group!==group||+summary.cells!==counts.get(group))throw Error('组别与质控后细胞数不一致，请检查结果包。');
    const parts=new Map();
    for(const row of data.composition){
      if(row.group===group)parts.set(row.cell_type,(parts.get(row.cell_type)||0)+Number(row.fraction));
    }
    for(const [type,total] of parts)means.push({group,cell_type:type,samples:summary.samples,mean_pct:100*total/summary.samples});
  }
  shared.group_means=data.group_means=means;
  const views=new Map();
  for(const [i,row] of data.contrasts.entries()){
    const {key,comparison,reference}=row;
    if(key!=='contrast'+(i+1)||comparison!==groups[i+1]||reference!==groups[0]||
       !data[key+'_composition_tests']?.length||!data[key+'_de_audit']?.length){
      throw Error('对照组、研究组与检验表不匹配，请重新生成多组结果包。');
    }
    const pair=Object.create(null);
    const prefix=key+'_';
    for(const [name,rows] of Object.entries(data)){
      if(name.startsWith(prefix))pair[name.slice(prefix.length)]=rows;
    }
    // Never pool all non-control samples into the second arm of a permutation.
    const composition=data.composition.filter(r=>r.group===reference||r.group===comparison);
    const diversity={composition};
    addDiversity({data:diversity,core});
    for(const name of ['diversity','diversity_tests']){
      pair[name]=data[prefix+name]=diversity[name];
    }
    const tests=pair.composition_tests.filter(r=>valid(r.padj));
    let tested=0,significant=0;
    for(const r of pair.de||[]){
      if(valid(r.padj))tested++;
      if(hit(r))significant++;
    }
    Object.assign(row,{composition_tested:tests.length,composition_significant:tests.filter(hit).length,
      expression_tested:tested,expression_significant:significant});
    views.set(key,{...shared,...pair});
  }
  cohort.multi={core,data,views};
  const selected=data.contrasts.find(r=>r.comparison===core.comparison)||data.contrasts[0];
  selectList(el('contrastSelect'),data.contrasts.map(r=>[r.key,r.comparison+' vs '+r.reference]),selected.key);
  el('groupScope').textContent='全部 '+groups.length+' 组 · 对照组 '+core.reference;
  el('groupHelp').textContent='总览与总体检验涵盖所有组。切换对比可更新分组图表和手稿中的重点结果。';
  activateContrast(cohort,selected.key);
}

function activateContrast(cohort,key){
  const {multi}=cohort;
  const row=multi.data.contrasts.find(r=>r.key===key);
  multi.selected=row;
  cohort.core={...multi.core,comparison:row.comparison,paired_donors:+row.paired_donors};
  cohort.data=multi.views.get(key);
  cohort.selectedPopulation=null;
}

el('contrastSelect').onchange=event=>{
  if(!study?.multi)return;
  const chart=active,color=el('colorBy').value;
  activateContrast(study,event.target.value);
  setPlan(plan);
  if(chart==='group_means'||!study.figures.includes(chart))showPlot('composition_tests');
  else showPlot(chart,color);
};

function overallSummary(zh){
  const t=(a,b)=>zh?a:b;
  const families=getRows('omnibus_audit');
  const fractions=families.find(r=>r.family==='composition');
  const expression=families.filter(r=>r.family==='expression');
  const tested=expression.reduce((n,r)=>n+Number(r.tested),0);
  const hits=expression.reduce((n,r)=>n+Number(r.significant),0);
  const count=study.core.groups.length;
  if(!+fractions.tested&&!tested)return t('可用重复、完整配对或组内变异不足，'+count+' 组仅作描述性汇总。各单项对比分别核对有效重复数。',
    'The '+count+' groups are summarized descriptively because replication, complete blocks or within-group variation was insufficient for overall testing. Each contrast was assessed separately.');
  const composition=+fractions.tested?t('总体检验中，'+fractions.tested+' 类可评估细胞中有 '+fractions.significant+' 类的比例达到 BH 校正 P < 0.05。',
    'In the overall test, '+fractions.significant+' of '+fractions.tested+' population fractions met the BH-adjusted P < 0.05 threshold. '):
    t('细胞比例的总体差异无法检验。','The overall test of population fractions was not estimable. ');
  return composition+(tested?t('各细胞群内共 '+fmt(hits)+' / '+fmt(tested)+' 项基因检验达到同一阈值。',
    'Within populations, '+fmt(hits)+' of '+fmt(tested)+' gene tests met the same threshold.'):
    t('群内表达缺少可检验的总体对比。','No overall gene test was estimable within a population.'));
}

function multiReport(zh){
  const t=(a,b)=>zh?a:b;
  const {core,selected}=study.multi;
  const groups=getRows('group_summary');
  const design=t('按 '+study.source.group+' 纳入全部 '+groups.length+' 组，共 '+core.samples+' 份样本、'+fmt(core.cells)+' 个细胞。以 '+core.reference+' 为对照，分别进行 '+(groups.length-1)+' 项比较。',
    'We included all '+groups.length+' groups defined by '+study.source.group+' ('+core.samples+' samples, '+fmt(core.cells)+' cells) and compared each study group with '+core.reference+'.');
  const focus=t('重点对比为 '+selected.comparison+' 与 '+selected.reference+'，共 '+selected.samples+' 份样本、'+fmt(selected.cells)+' 个细胞。',
    'The focal comparison of '+selected.comparison+' with '+selected.reference+' included '+selected.samples+' samples and '+fmt(selected.cells)+' cells.');
  const method=+core.repeated_donors?
    t('有 '+core.repeated_donors+' 个统计单位跨组重复，总体检验采用完整区组方差分析。全部组别均有记录的单位共 '+core.paired_donors+' 个，各细胞群另按覆盖情况筛选完整区组。',
      core.repeated_donors+' units contributed to multiple groups. Overall tests used complete-block ANOVA with '+core.paired_donors+' units observed in every group before applying population-specific coverage requirements.'):
    t('总体检验采用单因素方差分析，以各组内的独立统计单位估计残差。','We specified one-way ANOVA across groups, using within-group variation among independent sampling units to estimate residual variance.');
  const families=t('总体检验和各项对照比较分别校正。细胞比例为一个 BH 检验家族，每类细胞内的表达检验各自校正。每组至少需要两个统计单位，配对分析至少需要两个完整区组或配对。总体检验只反映组间异质性。各研究组与对照组的比较采用各自的有效配对，无重叠时使用 Welch t 检验。各项对比间未额外校正。',
    'Overall and reference contrasts were adjusted separately by Benjamini–Hochberg across population fractions and within each population for gene tests. Testing required at least two units in every group or two complete blocks or pairs. Overall tests assess heterogeneity across groups. Follow-up contrasts used complete pairs for the two groups concerned or Welch t tests for independent groups. There was no additional adjustment across contrasts.');
  const table=[[t('组别','Group'),t('样本数','Samples'),t('细胞数','Cells'),t('相对对照组的显著项*','Hits vs reference*')]];
  function ratio(hits,tests){return +tests?fmt(hits)+'/'+fmt(tests):'—'}
  for(const [i,row] of groups.entries()){
    const pair=getRows('contrasts')[i-1];
    const summary=pair?t('比例 ','Fractions ')+ratio(pair.composition_significant,pair.composition_tested)+
      t('，表达 ',', genes ')+ratio(pair.expression_significant,pair.expression_tested):t('对照组','Reference');
    table.push([row.group,fmt(row.samples),fmt(row.cells),summary]);
  }
  const note=t('* 分子为 BH 校正 P < 0.05 的项目数，分母为有效检验数。表达按基因与细胞群组合统计。横线表示无有效检验。',
    '* Entries show discoveries at BH-adjusted P < 0.05 over evaluable tests. Gene tests count gene–population combinations. Dashes indicate no evaluable test.');
  return {design,method,families,focus,table,note,overall:overallSummary(zh)};
}
