'use strict';
function chinesePageLabel(text){return text.replace(/^Figure /,'图 ')}
function browserUnit(zh){
  const {source={}}=study;
  const units={'two-person library pool':'双人混合文库','tumor sample':'肿瘤样本','Drop-seq sample':'Drop-seq 样本','group pool':'分组混合样本','GSM library':'GSM 文库'};
  if(source.unit)return (zh&&units[source.unit])||source.unit;
  if(source.donor)return zh?'供者':'donor';
  return zh?'样本':'sample';
}
function inputSummary(zh){
  const {source={}}=study;
  const input=getRows('qc').reduce((n,r)=>n+Number(r.input),0);
  const before=valid(source.cells)?Number(source.cells):input;
  const excluded=valid(source.input_cells)?Number(source.input_cells)-before:Number(source.excluded);
  if(excluded>0&&source.author_filter&&source.author_excluded>0){
    const rule=source.author_filter.field+' = '+source.author_filter.keep.join(' / ');
    return zh?'输入 '+fmt(before+excluded)+' 个细胞，质控前排除 '+fmt(excluded)+' 个，其中 '+fmt(source.author_excluded)+' 个不符合作者纳入条件（'+rule+'）。'+fmt(before)+' 个进入质控。':
      'Of '+fmt(before+excluded)+' input cells, '+fmt(excluded)+' were excluded before quality control, including '+fmt(source.author_excluded)+' outside the author inclusion criterion ('+rule+'). '+fmt(before)+' cells entered quality control.';
  }
  if(excluded>0)return zh?'输入 '+fmt(before+excluded)+' 个细胞，质控前按样本和作者标签排除 '+fmt(excluded)+' 个，'+fmt(before)+' 个进入质控。':
    'Of '+fmt(before+excluded)+' input cells, '+fmt(excluded)+' were excluded on the basis of sample or author labels before '+fmt(before)+' entered quality control.';
  if(!before)return '';
  return zh?'共 '+fmt(before)+' 个细胞进入质控。':fmt(before)+' cells entered quality control.';
}
function sampleUnitsOnly(){
  if(browserStudy())return browserUnit(false)!=='donor';
  return study.source?.donor_field===null||/independence is unverified/i.test(study.source?.donor_note||'');
}
function diversityText(zh){
  if(plan!==1||!getRows('diversity').length)return {};
  const choose=(a,b)=>zh?a:b;
  const rows=getRows('diversity_tests');
  const parts=[];
  for(const name of ['Shannon','Richness']){
    const row=rows.find(r=>r.metric===name);
    if(!row||!valid(row.difference))continue;
    const metric=name==='Shannon'?choose('Shannon 指数','Shannon diversity'):choose('检出类型数','population richness');
    const p=valid(row.padj)?choose('，BH 校正 P ', ', BH-adjusted P ')+pval(row.padj):choose('，仅作描述',', descriptive only');
    parts.push(choose(metric+'差值为 '+(+row.difference).toFixed(3)+p,metric+' changed by '+(+row.difference).toFixed(3)+p));
  }
  const result=parts.length?choose('比较组相对参照组的','Compared with the reference, ')+parts.join(choose('。',' and '))+choose('。','.'):
    choose('可用重复不足，仅描述样本的多样性与检出类型数。','Available replication supported descriptive summaries of diversity and richness only.');
  const method=choose('逐样本计算 Shannon 指数（自然对数）和相对丰度大于零的细胞群数。','We calculated sample-level Shannon diversity with natural logarithms and counted populations with nonzero fractions.')+
    (rows.some(r=>valid(r.padj))?
      (+study.core.paired_donors?choose('双侧检验仅在完整配对内部交换组别。',' Two-sided permutation tests swapped labels within complete pairs.'):
        choose('双侧检验在独立样本之间置换组别。',' Two-sided permutation tests shuffled labels across independent samples.'))+
      choose('排列数不超过 9,999 时穷举，否则进行 9,999 次随机置换并加一修正。对两个指标作 BH 校正。',' We enumerated up to 9,999 arrangements, otherwise using 9,999 random permutations with a plus-one correction. BH correction covered both metrics.'):'');
  return {method,result};
}
function specialResult(zh,key){
  const first=study.panels[key]?.[0];
  if(!first)return '';
  if(key==='network_shift'){
    const a=Number(first.reference).toFixed(2),b=Number(first.comparison).toFixed(2),diff=Number(first.value).toFixed(2);
    return zh?'群内标记相关变化幅度最大的是 '+first.label+'。参照组 r = '+a+'，比较组 r = '+b+'，Δr = '+diff+'，仅作描述。':
      'The largest absolute within-population correlation shift involved '+first.label+' (reference r = '+a+', comparison r = '+b+', Δr = '+diff+'). This contrast is descriptive.';
  }
  const agreement=(+first.value).toFixed(1)+'%';
  const evidence=hit(first)?(zh?'达到':'met'):(zh?'未达到':'did not meet');
  return zh?first.label+' 的表达差异'+evidence+' BH 校正 P < 0.05，在 '+first.n+' 次有效剔除中，'+agreement+' 与原始表达差异同向。':
    'The expression contrast for '+first.label+' '+evidence+' the BH-adjusted P < 0.05 criterion. Direction was retained in '+agreement+' of '+first.n+' eligible omissions.';
}
function findings(){
  const unitZh=sampleUnitsOnly()?'样本':'供者';
  const unitEn=sampleUnitsOnly()?'Sample':'Donor';
  const {core:c,config}=study;
  const zh=[],en=[];
  function add(a,b){zh.push(a);en.push(b)}
  const audits=getRows('de_audit'),tested=audits.filter(x=>x.status==='completed');
  const comp=getRows('composition_tests').filter(x=>valid(x.padj));
  const markers=getRows('de').filter(x=>x.cell_type===config.focus&&hit(x)).sort((a,b)=>Number(a.padj)-Number(b.padj));
  const focus=tested.find(x=>x.cell_type===config.focus);
  const hits=comp.filter(hit);
  const trajectories=getRows('trajectory'),beam=getRows('beam').filter(r=>valid(r.padj));
  const traits=getRows('module_traits').filter(r=>valid(r.r));
  const groups=traits.filter(r=>r.trait==='group');
  const signals=getRows('cellchat').filter(r=>valid(r.delta)&&+r.delta!==0).sort((a,b)=>Math.abs(+b.delta)-Math.abs(+a.delta));
  const candidates=getRows('candidate_evidence');
  const pool=candidates.filter(r=>valid(r.padj));
  const axes=getRows('regulatory_axes');
  if(plan===1){
    if(getRows('diversity').length)add(diversityText(true).result,diversityText(false).result);
    if(comp.length){
      add('在 '+comp.length+' 类细胞中，'+hits.length+' 类的'+unitZh+'层面比例差异达到 BH 校正 P < 0.05。'+
        (!hits.length?'当前样本量下，组成差异的证据有限。':'建议检查各'+unitZh+'的变化方向。'),
        'Of '+comp.length+' tested cell populations, '+hits.length+' differed in relative abundance at BH-adjusted P < 0.05.');
    }else add('生物学重复不足，仅描述组成分布。','Cell composition was summarized descriptively because biological replication was insufficient.');
    add('共 '+tested.length+' / '+audits.length+' 类完成伪批量检验。'+audits.filter(r=>r.status!=='completed').slice(0,3).map(r=>r.cell_type+'（'+r.reference_n+' / '+r.test_n+' 个合格'+unitZh+'）未完成检验。').join(''),
      unitEn+'-level pseudobulk contrasts were estimable for '+tested.length+' of '+audits.length+' cell populations.');
  }
  if(plan===2&&beam.length){
    const members=unique(getRows('branch_overlap').map(x=>x.gene)).length;
    add(config.focus+' 中，BEAM 检出 '+beam.filter(hit).length+' / '+beam.length+' 个分支相关基因。'+(members?members+' 个同时归入共表达模块。':'')+'这些结果用于提出分支假设。',
      'In '+config.focus+', '+beam.filter(hit).length+' of '+beam.length+' ordering genes showed branch-dependent expression at BH-adjusted P < 0.05.'+
      (members?' Of these, '+members+' mapped to coexpression modules.':''));
  }
  if(plan===2&&getRows('module_preservation').some(r=>valid(r.Zsummary))){
    const z=getRows('module_preservation').filter(r=>valid(r.Zsummary));
    const low=z.filter(r=>r.Zsummary<2).length;
    add(low?low+' / '+z.length+' 个有向模块比较的 Zsummary 低于 2，建议复核这些模块的枢纽。':z.length+' 项双向模块比较中，无一项 Zsummary 低于 2。当前阈值下未检出低保守模块。','In '+low+' of '+z.length+' directional comparisons, preservation Zsummary was below 2.');
  }
  if(plan===3){
    const eligible=groups.filter(r=>valid(r.p)&&+r.p<.05&&Math.abs(+r.r)>.5);
    if(groups.length)add(
      '组别相关模块中，'+eligible.length+' / '+groups.length+' 个达到探索性标准（|r| > 0.5，原始 P < 0.05）。',
      'Of '+groups.length+' modules tested against condition, '+eligible.length+' met the exploratory criteria of |r| > 0.5 and nominal P < 0.05.');
    if(pool.length)add('伪批量核对覆盖 '+pool.length+' / '+candidates.length+' 条候选记录，其中 '+pool.filter(hit).length+' 条达到 BH 校正 P < 0.05。按基因、细胞类型和角色计数。','Pseudobulk tests covered '+pool.length+' of '+candidates.length+' candidate gene, population and role combinations. Of these, '+pool.filter(hit).length+' met BH-adjusted P < 0.05.');
    if(traits.some(r=>r.trait==='clinical')){
      const clinical=traits.filter(r=>r.trait==='clinical');
      add('临床性状关联中，'+clinical.filter(r=>r.selected_plan3==='TRUE').length+' / '+clinical.length+' 项满足 |r| > 0.5 且原始 P < 0.05。','Of '+clinical.length+' clinical associations, '+clinical.filter(r=>r.selected_plan3==='TRUE').length+' met the exploratory threshold of |r| > 0.5 and nominal P < 0.05.');
    }else add('未获得可检验的临床性状。当前结果仅支持同队列候选筛选。','No clinical trait was evaluable. The available evidence addresses within-cohort expression differences.');
  }
  if(focus){
    const g=markers[0];
    add(config.focus+' 的 '+fmt(focus.tested)+' 项基因检验中，'+fmt(markers.length)+' 项达到 BH 校正 P < 0.05。'+
      (g?g.gene+' 在 '+c.comparison+' 组表达'+(+g.log2FC>0?'升高':'降低')+'（log₂FC = '+(+g.log2FC).toFixed(2)+'）。':''),
      'In '+config.focus+', '+fmt(markers.length)+' of '+fmt(focus.tested)+' gene tests met BH-adjusted P < 0.05.'+
      (g?' For '+g.gene+', log₂ fold change was '+(+g.log2FC).toFixed(2)+' for '+c.comparison+' relative to '+c.reference+'.':''));
  }
  if(plan!==1&&signals.length){
    const s=signals[0];
    add('CellChat 组间得分差绝对值最大的是 '+s.ligand+' → '+s.receptor+'（'+s.source+' → '+s.target+'）。得分差仅作描述。',
      'Among '+signals.length+' nonzero differences in CellChat scores, the largest absolute change involved '+s.ligand+' and '+s.receptor+' from '+s.source+' to '+s.target+' (Δ = '+(+s.delta).toFixed(3)+'). This comparison is descriptive.');
  }
  if(plan===2&&getRows('advanced_status').some(row=>row.step==='BEAM design'&&row.status==='warning'))
    add('部分分支内两组细胞比例不均，分支相关表达可能受到组别构成的影响。','Uneven group representation within branches may confound branch-associated expression.');
  const enriched=row=>row.network==='all'&&hit(row);
  const leading=[...getRows('module_GO'),...getRows('module_KEGG')].filter(enriched).sort((a,b)=>a.padj-b.padj)[0];
  if(leading){
    const members=getRows('hub_genes').filter(x=>x.network==='all'&&x.module===leading.module).slice(0,3).map(x=>x.gene);
    const group=groups.find(row=>row.module===leading.module);
    const direction=group&&+group.r!==0?(+group.r>0?c.comparison:c.reference):'';
    add('在联合网络中，'+leading.module+' 模块富集于 '+leading.term+'。'+(members.length?'模块成员度排名靠前的基因包括 '+members.join('、')+'。':'')+
      (direction?'该模块的特征值在 '+direction+' 组较高。':''),
      'In the pooled network, the '+leading.module+' module was enriched for '+leading.term+' (BH-adjusted P '+pval(leading.padj)+'). '+
      (members.length?'Leading module members included '+members.join(', ')+'. ':'')+(direction?'The module eigengene was higher in '+direction+'.':''));
  }
  if(plan===2&&!beam.length)add('当前轨迹未提供可评估的分支检验。','No branch-dependent expression test was evaluable.');
  if(!zh.length)add('请结合下方运行日志检查所选分析的前置条件。','The requested downstream analysis had no evaluable result.');
  const detail=[...en],cn=[...zh];
  const top=study.panels?.composition_tests?.[0];
  if(top){
    cn.push(top.label+' 在两组之间的平均比例差绝对值最大（比较组减去参照组为 '+(+top.value).toFixed(2)+' 个百分点）。');
    detail.push('The largest absolute shift in mean fraction involved '+top.label+' ('+(+top.value).toFixed(2)+' percentage points, comparison minus reference).');
  }
  if(plan!==1){
    cn.push(unitZh+'层面完成 '+tested.length+' / '+audits.length+' 类细胞的差异表达分析。');
    detail.push(unitEn+'-level differential expression was assessed in '+tested.length+' of '+audits.length+' cell populations.');
  }
  const pooled=getRows('metacells_all');
  if(pooled.length&&getRows('modules').some(row=>row.network==='all')){
    const covered=unique(pooled.map(row=>row.sample)).length;
    const modules=unique(getRows('modules').filter(row=>row.network==='all'&&!['grey','gray'].includes(row.module)).map(row=>row.module)).length;
    cn.push('联合网络使用 '+covered+' 个样本的 '+fmt(pooled.length)+' 个元细胞，共识别 '+modules+' 个非灰色模块。');
    detail.push('The pooled network comprised '+fmt(pooled.length)+' metacells from '+covered+' samples and yielded '+modules+' assigned modules.');
  }
  if(groups.length){
    const first=[...groups].sort((a,b)=>Math.abs(+b.r)-Math.abs(+a.r))[0];
    cn.push('在 '+groups.length+' 项模块与组别的关联中，绝对相关系数最大的是 '+first.module+' 模块（r = '+(+first.r).toFixed(3)+'，BH 校正 P '+pval(first.padj)+'）。');
    detail.push('Across '+groups.length+' module–condition associations, the largest absolute correlation occurred in the '+first.module+' module (r = '+(+first.r).toFixed(3)+', BH-adjusted P '+pval(first.padj)+').');
  }
  if(trajectories.length){
    cn.push('轨迹包括 '+fmt(trajectories.length)+' 个 '+config.focus+' 细胞。'+(trajectories[0].direction==='Unoriented DDRTree'?'未指定起始状态，拟时序仅描述相对位置。':''));
    detail.push('The trajectory included '+fmt(trajectories.length)+' '+config.focus+' cells.'+(trajectories[0].direction==='Unoriented DDRTree'?' Without a specified root, pseudotime indicates relative position only.':''));
  }
  if(getRows('regulon_tests').some(r=>valid(r.padj))){
    const r=getRows('regulon_tests').filter(x=>valid(x.padj));
    cn.push(r.filter(hit).length+' / '+r.length+' 项调控子活性比较达到 BH 校正 P < 0.05。候选调控轴共 '+axes.length+' 条。');
    detail.push('Of '+r.length+' regulon activity contrasts, '+r.filter(hit).length+' met BH-adjusted P < 0.05. Integration identified '+axes.length+' candidate regulatory axes.');
  }
  return {zh,en,cn,detail};
}
function annotationNotes(t){
  const {core:c, source={}}=study;
  const notes=[];
  if(source.annotations||source.annotation_field){
    notes.push(t('保留 GEO 原始逐细胞注释。','We retained the original per-cell annotations from GEO.'));
  }else if(c.cell_type==='metadata'){
    notes.push(t('沿用细胞元数据中的标签。','We used cell labels supplied in the metadata.'));
  }else if(c.cell_type==='provisional'){
    notes.push(t('根据参考库匹配结果赋予候选标签，未匹配的簇保留编号。','Reference matches supplied provisional identities. Unmatched clusters retained their identifiers.'));
  }else if(c.cell_type==='cluster only'){
    notes.push(t('以聚类编号表示细胞群。','Cluster identifiers served as population labels.'));
  }
  const cm=getRows('cellmarker_matches')[0];
  if(cm?.library){
    const library=cm.library.replaceAll('_',' ') + (cm.tissue?' ('+cm.tissue+')':'');
    notes.push(t('使用 '+library+' 的标记集按余弦相似度评估簇标签。','Cluster labels were assessed by cosine similarity to marker sets from '+library+'.'));
  }
  if(getRows('annotation').some(r=>r.SingleR&&r.SingleR!=='NA')){
    notes.push(t('另以 SingleR 核对簇标签。','SingleR provided a cluster-level label check.'));
  }
  return notes;
}
function samplingNotes(t){
  const {core:c, config, source={}}=study;
  const qc=getRows('qc');
  const input=qc.reduce((total,row)=>total+Number(row.input),0);
  const perGroup=group=>fmt(qc.filter(row=>row.group===group).reduce((total,row)=>total+Number(row.retained),0));
  const origin=[config.species,config.tissue].filter(Boolean).join(' ');
  const notes=[];
  if(origin){
    const labels={human:'人',mouse:'小鼠',pbmc:'外周血单个核细胞',skin:'皮肤','pancreatic islet':'胰岛'};
    const label=name=>labels[name?.toLowerCase()]||name;
    notes.push(t('样本来源为'+[label(config.species),label(config.tissue)].filter(Boolean).join('')+'。','We analyzed '+origin+' samples.'));
  }
  if(source.demultiplexing?.singlet&&/singlets only/i.test(source.selection)){
    notes.push(t('仅纳入原作者判定的单细胞。','Only author-designated singlets entered quality control.'));
  }
  const counts=+c.max_counts>=2147483647?t('至少为 '+fmt(c.min_counts)+' ','at least '+fmt(c.min_counts)):
    t('在 ','')+fmt(c.min_counts)+'–'+fmt(c.max_counts)+t(' 之间','');
  notes.push(t('保留检出基因数超过 '+fmt(c.min_genes_exclusive)+' 且总计数'+counts+'的细胞。','Cells had to express more than '+fmt(c.min_genes_exclusive)+' genes and have '+counts+' total counts.'));
  notes.push(c.mito_available?t('线粒体比例须低于 '+c.max_mito_exclusive+'%。','Mitochondrial content had to be below '+c.max_mito_exclusive+'%.'):
    t('线粒体计数不可用，该项过滤跳过。','Mitochondrial counts were unavailable, precluding filtering on this measure.'));
  if(c.doublets&&c.doublets!=='none'){
    const method=c.doublets==='scrublet'?'Scrublet':c.doublets;
    const removed=qc.every(row=>valid(row.doublets_removed))&&qc.length?fmt(qc.reduce((n,row)=>n+Number(row.doublets_removed),0)):'';
    notes.push(t('按文库使用 '+method+' 去除'+(removed?' '+removed+' 个':'')+'预测双细胞。',method+' removed '+(removed?removed+' ':'')+'predicted doublets after capture-specific screening.'));
  }
  if(c.ambient_correction==='SoupX')notes.push(t('使用 SoupX 校正环境 RNA。','SoupX was used for ambient RNA correction.'));
  const groups=input&&qc.every(r=>valid(r.retained))?t('（',' (')+c.reference+', '+perGroup(c.reference)+' vs '+c.comparison+', '+perGroup(c.comparison)+t('）',')'):'';
  notes.push(t((input?'质控前 '+fmt(input)+' 个细胞，':'')+'质控后纳入 '+fmt(c.cells)+' 个细胞'+groups+'，共 '+c.samples+' 个样本。',
    'We retained '+fmt(c.cells)+(input?' of '+fmt(input):'')+' cells'+groups+' across '+c.samples+' samples.'));
  if(sampleUnitsOnly()){
    const gsm=/\bGSM\b/.test(source.donor_note||'');
    notes.push(t('缺少供者标识，使用'+(gsm?' GEO 样本编号（GSM）':'样本编号')+'作为统计单位。',
      (gsm?'GEO sample identifiers (GSMs)':'Sample identifiers')+' defined the statistical units because donor identifiers were unavailable.'));
  }else if(+c.paired_donors){
    if(+c.paired_donors===+c.donors){
      notes.push(t(c.donors+' 名供者均有两组样本。','All '+c.donors+' donors contributed both conditions.'));
    }else{
      notes.push(t('共 '+c.donors+' 名供者，其中 '+c.paired_donors+' 名供者有两组样本。','Of '+c.donors+' donors, '+c.paired_donors+' contributed both conditions.'));
    }
  }else{
    notes.push(t('共 '+c.donors+' 名供者，组间无配对。','The '+c.donors+' donors contributed to one condition each.'));
  }
  return notes;
}
function manuscriptFigureName(key,zh){
  if(zh)return figureNames[key]||key.replaceAll('_',' ');
  if(key==='marker_expression'&&getRows('lineage_panel').length)return 'PBMC lineage markers';
  const names={
    trajectory_group:'DDRTree by condition',trajectory_time:'Relative pseudotime',trajectory_genes:'Expression along pseudotime',
    beam:'Branch-dependent expression',cytotrace:'CytoTRACE differentiation potential',module_traits:'Module–trait associations',
    module_preservation:'Module preservation',module_GO:'Gene Ontology enrichment',module_KEGG:'KEGG enrichment',
    cellchat:'CellChat communication scores',regulon_network:'Regulatory network',regulon_heatmap:'Regulon activity',
    regulon_umap:'Regulon activity on UMAP',gene_switches:'Expression switches',infercnv:'Chromosomal expression trends',
    soft_power_all:'Soft threshold selection in the pooled network',soft_power_comparison:'Soft threshold selection in the comparison group',
    soft_power_reference:'Soft threshold selection in the reference group'
  };
  return plotNames[key]||names[key]||key.replaceAll('_',' ');
}
function browserNarrative(zh){
  const t=(a,b)=>zh?a:b;
  const {core:c,config,source={}}=study;
  const multi=study.multi?multiReport(zh):null;
  const paired=+c.paired_donors>0;
  const unit=browserUnit(zh);
  const units=unit.endsWith('library')?unit.slice(0,-1)+'ies':unit+'s';
  const join=list=>list.filter(Boolean).join(zh?'':' ');
  const arms=[c.reference,c.comparison].map(group=>{
    const qc=getRows('qc').filter(row=>row.group===group&&+row.retained>0);
    const cells=qc.reduce((sum,row)=>sum+Number(row.retained),0);
    const label=group+t('（'+qc.length+' 个'+unit+'，'+fmt(cells)+' 个细胞）',
      ' ('+qc.length+' '+(qc.length===1?unit:units)+', '+fmt(cells)+' cells)');
    return {n:qc.length,label};
  });
  const replicates=paired?+c.paired_donors:Math.min(...arms.map(arm=>arm.n));
  const aims=[
    '',
    t('细胞回收比例的差异与同一细胞群内的表达变化可能同时存在。我们分别比较两组的细胞组成、多样性与群内表达，检验哪一层面呈现较稳定的组间差异。',
      'Differences in the mixture of recovered cells can accompany expression changes within a cell type. We examined composition, diversity and within-population expression separately to identify which contrasts were supported across samples.'),
    t('两种标记随样本同步变化，可能是携带这些标记的细胞群丰度同时变化。我们先比较群体组成，再考察标记在样本间的相关及其在同一细胞群内的组间差别。',
      'Two markers may covary across samples simply because the populations expressing them vary in abundance. We examined composition alongside sample-level coexpression and compared marker correlations within populations when coverage permitted.'),
    t('少数样本可能改变组间对比的方向。我们逐一剔除统计单位，分别评估细胞比例和群内表达对单个样本的敏感程度。',
      'A small number of observations can determine the direction of a group contrast. We assessed how sensitive cell fractions and within-population expression were to the omission of individual sampling units.')
  ];
  const tested=getRows('composition_tests').filter(r=>valid(r.padj));
  const lead=study.panels.composition_tests?.[0];
  const de=getRows('de').filter(r=>valid(r.padj)&&valid(r.difference));
  const effect=de.filter(hit).sort((a,b)=>a.padj-b.padj);
  const marker=effect[0];
  const n=unique(de.map(row=>row.cell_type)).length;
  const matched=getRows('cellmarker_matches').filter(row=>{
    const label=row.database_type||row.candidate||row.cell_type;
    return label&&!['NA','Unresolved'].includes(label);
  });
  const title=t(browserPlans[plan],['','Cellular composition and expression','Sample-level marker coexpression','Sensitivity of composition and expression contrasts'][plan]);
  const design=multi?multi.design:t('比较 '+c.comparison+' 与 '+c.reference+'，纳入 '+c.samples+' 个样本的 '+fmt(c.cells)+' 个细胞。',
    'We compared '+c.comparison+' with '+c.reference+' using '+fmt(c.cells)+' cells from '+c.samples+' samples.');
  const results=[];
  if(tested.length)results.push(t(tested.length+' 类细胞中，'+tested.filter(hit).length+' 类比例差异达到 BH 校正 P < 0.05。',
    'Population fractions meeting BH-adjusted P < 0.05 comprised '+tested.filter(hit).length+' of '+tested.length+' evaluable contrasts.'));
  else results.push(t('重复数或变异不足，未获得可检验的细胞比例差异。','Replication or variation was insufficient to test population fractions.'));
  if(lead&&Math.abs(lead.value)>.0001){
    const q=valid(lead.padj)?t('，BH 校正 P ', ', BH-adjusted P ')+pval(lead.padj):t('，仅作描述',', descriptive only');
    results.push(t('比例差绝对值最大的是 '+lead.label+'，比较组相对参照组变化 '+(+lead.value).toFixed(2)+' 个百分点'+q+'。',
      'The largest absolute shift was observed for '+lead.label+' ('+(+lead.value).toFixed(2)+' percentage points, comparison minus reference'+q+').'));
  }
  const expressionStart=results.length;
  if(de.length)results.push(t(n+' 类细胞中共 '+fmt(de.length)+' 个基因与细胞群组合可检验，其中 '+fmt(effect.length)+' 项达到各细胞群内 BH 校正 P < 0.05。',
    'Across '+n+(n===1?' population, ':' populations, ')+fmt(effect.length)+' of '+fmt(de.length)+' evaluable gene–population contrasts met the within-population BH-adjusted P < 0.05 criterion.'));
  else results.push(t('没有获得可评估的细胞群内表达对比。','No within-population expression comparison was estimable.'));
  if(marker){
    const row=getRows('de_audit').find(r=>r.cell_type===marker.cell_type);
    const sizes=row?t('，参照组与比较组分别有 '+row.reference_n+' 和 '+row.test_n+' 个有效'+unit,
      ', with '+row.reference_n+' reference and '+row.test_n+' comparison '+units):'';
    results.push(t(marker.cell_type+' 中 '+marker.gene+' 的表达均值差为 '+(+marker.difference).toFixed(3)+'（BH 校正 P '+pval(marker.padj)+sizes+'）。',
      'The mean difference for '+marker.gene+' in '+marker.cell_type+' was '+(+marker.difference).toFixed(3)+' (BH-adjusted P '+pval(marker.padj)+sizes+').'));
  }
  const secondaryStart=results.length;
  const qcMethods=[
    multi?t('各组联合质控、聚类和注释，按'+unit+'和组别分别汇总。','All groups shared quality control, clustering and annotation. We aggregated cells by '+unit+' and group.'):
      t('以 GEO 的 '+(source.group||'元数据')+' 字段界定两组，按'+unit+'和组别汇总细胞。','We grouped cells by '+(source.group||'metadata')+' in GEO and aggregated observations by '+unit+' and group.'),
    source.selected_libraries?t('在 '+source.total_libraries+' 份文库中纳入 '+source.selected_libraries+' 份，以下质控统计仅涵盖入选文库。',
      'We included '+source.selected_libraries+' of '+source.total_libraries+' libraries. Quality control counts refer to these libraries.'):'',
    inputSummary(zh),
    t('合并重复基因符号后，要求每个细胞检出超过 200 个基因，排除作者标为双细胞或多细胞的观测。','After resolving repeated gene symbols we required more than 200 detected genes per cell and excluded author-labeled doublets and multiplets.'),
    c.scale==='counts'&&c.mito_available?t('线粒体转录本比例须低于 15%。','Mitochondrial content had to be below 15%.'):
      t('输入矩阵缺少可用的线粒体基因计数，未按线粒体比例过滤。','Mitochondrial gene counts were unavailable, so we omitted the mitochondrial fraction filter.'),
    t('质控后的参照组为 '+arms[0].label+'，比较组为 '+arms[1].label+'。',
      'The retained groups were '+arms[0].label+' and '+arms[1].label+', respectively the reference and comparison groups.')
  ];
  const graph=c.neighbors&&c.requested_clusters
    ?t('以 '+c.neighbors+' 个近邻构建对称加权图，对归一化邻接矩阵作谱分解，在归一化特征向量空间进行 k 均值聚类（k = '+c.requested_clusters+'）。',
      'We symmetrized a weighted graph with '+c.neighbors+' neighbors per cell and applied k-means (k = '+c.requested_clusters+') to row-normalized eigenvectors of its normalized adjacency matrix.')
    :t('对近邻图进行谱嵌入与聚类。','We used spectral embedding and clustering of a nearest-neighbor graph.');
  const u=c.umap;
  const embedding=study.embedding==='umap'&&u
    ?t('在主成分空间复用欧氏近邻，为所有质控后细胞联合计算二维 UMAP（'+u.method+' '+u.version+'，n_neighbors = '+u.n_neighbors+'，min_dist = '+u.min_dist+'，spread = '+u.spread+'，迭代 '+u.epochs+' 轮，种子 '+u.seed+'）。',
       'We fitted a two-dimensional UMAP to all retained cells using the same Euclidean neighborhoods in principal component space ('+u.method+' '+u.version+', n_neighbors = '+u.n_neighbors+', min_dist = '+u.min_dist+', spread = '+u.spread+', '+u.epochs+' epochs, seed '+u.seed+').')
    :'';
  const methods=[
    t('在 '+expressionUnit()+' 标度上选取方差最大的 '+fmt(c.hvg)+' 个特征，随机化主成分分析保留 '+c.pcs+' 个主成分。',
      'Randomized principal component analysis retained '+c.pcs+' components from the '+fmt(c.hvg)+' most variable features on the '+expressionUnit()+' scale.'),
    graph,embedding,
    source.annotationSource?t((source.annotationSourceZh||source.annotationSource)+'。','Annotation and sample mapping used the following information. '+source.annotationSource+'.'):''
  ];
  if(source.marker_rule){
    const tissues=getRows('review')[0]?.reference_tissue||source.tissue;
    methods.push(
      t('优先保留作者逐细胞标签。标记筛选要求群内外各至少 5 个细胞，群内检出率至少 25%，高出群外至少 10 个百分点，表达均值差大于 0.25。排除常见管家、线粒体和核糖体信号后，以检出率差和表达均值差的乘积排序。',
        'We prioritized author cell labels. Screening required at least five cells inside and outside each group, detection in at least 25% of the group, a detection advantage of at least 10 percentage points and a mean expression difference above 0.25. We excluded common housekeeping, mitochondrial and ribosomal signals and ranked genes by the product of the two differences.'),
      t('按簇及可比较的细胞群分别复核。每群至多 100 个标记与 '+tissues+' 的同物种 Enrichr CellMarker_2024 基因集进行余弦匹配。要求至少两个重叠基因、分数至少 0.05，且比其他类型的最高分高出 10% 以上。',
        'We checked clusters and evaluable populations against same-species Enrichr CellMarker_2024 sets for '+tissues+' using up to 100 markers each. A candidate required two or more overlaps, cosine similarity of at least 0.05 and a lead above 10% over any competing type.'));
    if(getRows('author_markers').length&&!source.control_panel)methods.push(t(
      '原文标记集以合格重叠基因数除以集合大小的平方根评分。依据原文单独提出候选时，要求至少命中两个基因且领先其他合格类型超过 10%。问号表示推断，跨库同名仅作支持证据。',
      'We scored each published panel by eligible overlap divided by the square root of panel size. Calls based on a published panel alone required at least two hits and a lead above 10% over competing eligible panels. Question marks denote inferred labels. Agreement in name provides supporting evidence only.'));
    if(source.corroborating_markers)methods.push(t(
      '若原文面板无法区分类型，另要求 CellMarker 候选至少命中三个标记，且包含该类型预设的原文标记。共享间质标记只提供背景信息。',
      'When the published panels were inconclusive, a provisional call required at least three CellMarker hits including a prespecified marker from the corresponding paper panel. Shared stromal markers provided context only.'));
    methods.push(t('特异性图另要求检出率比其他各群（至少 5 个细胞）高至少 5 个百分点，其他群最高表达均值不超过本群的 80%。依次优先采用原文、同名数据库和数据内标记。',
      'For the specificity plot, detection had to exceed each other group of at least five cells by at least five percentage points, with the highest competing mean at most 80% of the target mean. Published markers had priority, followed by matched database markers and cohort-derived genes.'));
  }else{
    methods.push(
    t('标记基因须在簇内至少 25% 的细胞中检出，且检出率高于簇外、表达均值差大于 0.25。以两项差值的乘积排序。',
      'We ranked markers by the product of detection and mean expression differences, requiring at least 25% detection within the cluster, greater detection than outside it and a mean difference above 0.25.'),
    t('优先使用原作者逐细胞标签，其次匹配可获得的作者标记集，再参考同物种同组织的 CellMarker_2024。带问号的类型为推断候选，证据不足时保留簇编号。',
      'Author cell labels took priority, followed by available author marker panels and tissue- and species-matched CellMarker_2024 candidates. Question marks denote provisional calls. Unresolved cells retained cluster identifiers.'));
  }
  if(!source.marker_rule&&getRows('author_markers').length){
    methods.push(t('原文标记集与每簇前 100 个候选标记至少重叠两个基因时，按重叠数除以标记集大小的平方根评分。若存在多个候选，最高分须高出次高分 10% 以上。',
      'For each published panel with at least two matches among the top 100 cluster markers, we divided the overlap count by the square root of the panel size. When multiple candidates qualified, the leading score had to exceed the next score by more than 10%.'));
  }
  const statistics=[
    t('按样本计算细胞比例。每个样本中至少有 5 个该类细胞时，才计算其表达均值用于组间比较。','We calculated fractions per sample. Within-population mean expression entered group comparisons only for samples represented by at least five cells of that population.'),
    paired?t('两组共有 '+c.paired_donors+' 对，各项配对 t 检验仅纳入该项的完整配对。','Paired t tests used only complete observations for each contrast from the '+c.paired_donors+' matched pairs.'):
      t('非配对比较采用 Welch t 检验。','We specified Welch t tests for unpaired contrasts.'),
    t('每组少于两个有效重复或不足两对时跳过检验。可检验的细胞比例及各群内的基因分别构成独立的 BH 校正范围。',
      'Testing required at least two observations per group or two complete pairs. We specified separate Benjamini–Hochberg families for evaluable population fractions and for genes within each population.')
  ];
  if(!tested.length&&!de.length){
    statistics.splice(0,statistics.length,t('各样本分别计算细胞比例。组间推断至少需要每组两个有效统计单位或两个完整配对，群内表达还要求每个单位至少有 5 个该类细胞。本次无满足重复数和变异要求的对比，仅报告描述性结果。',
      'We calculated cell fractions for each sample. Inference required at least two units per group or two complete pairs, with five or more cells per unit for expression comparisons within a population. No contrast met the replication and variation requirements, so we report descriptive estimates only.'));
  }
  let interpretation=t('细胞相对丰度与同类细胞内的表达反映不同层面的组间差异，需结合各样本的细胞数解读。',
    'Changes in relative abundance and within-population expression address distinct aspects of the comparison. Sample-specific cell recovery informs their interpretation.');
  if(plan===1&&getRows('diversity').length){
    const diversity=diversityText(zh);
    statistics.push(diversity.method);
    results.push(diversity.result);
  }
  if(plan===2){
    const pairs=getRows('coexpression').filter(r=>valid(r.r)),first=study.panels.browser_correlation?.[0];
    const evaluable=pairs.filter(r=>valid(r.padj));
    statistics.push(pairs.length?t('对各样本汇总全部细胞的基因均值，计算标记基因对的 Pearson 相关。',
      'We computed Pearson correlations between markers across sample means over all cells.'):
      t('样本间 Pearson 相关分析预设至少 4 份样本及两个有变异的标记。本次未满足条件。',
        'The prespecified minimum for Pearson correlations was four samples and two variable markers. These criteria were unmet.'));
    if(evaluable.length)statistics.push(t('对可检验的相关进行 BH 校正。','We applied BH correction across testable pairs.'));
    results.push(first?t(pairs.length+' 对标记基因中，'+first.label+' 的绝对相关系数最大（r = '+(+first.value).toFixed(3)+'）。',
      'Of '+pairs.length+' marker pairs, '+first.label+' had the largest absolute correlation (r = '+(+first.value).toFixed(3)+').'):
      t('样本数或表达变异不足，未获得可评估的标记共表达结果。','Sample coverage or expression variation was insufficient for marker correlations.'));
    if(evaluable.length)results.push(t(evaluable.filter(hit).length+' / '+evaluable.length+' 项相关达到 BH 校正 P < 0.05。',
      'Of '+evaluable.length+' evaluable correlations, '+evaluable.filter(hit).length+' met BH-adjusted P < 0.05.'));
    if(study.panels.network_shift){
      statistics.push(t('群内相关分析使用点图中的标记基因，每簇最多 3 个。要求样本中该细胞群至少有 5 个细胞且两组各至少有 4 个合格单位。各群体按组间 Pearson 相关系数差的绝对值保留前 10 对。',
        'Within populations, we compared Pearson correlations for the displayed markers, up to three per cluster. Each group required at least four units with five or more cells of that population. We retained up to ten pairs per population ranked by absolute correlation change.'));
      results.push(specialResult(zh,'network_shift'));
    }else results.push(t('标记覆盖或可用重复不足，未获得可比较的群内相关。','Marker coverage or replication was insufficient for within-population correlation contrasts.'));
    interpretation=t('样本间的标记共表达可能来自细胞比例差异，需回到相应细胞群复核。','Sample-level coexpression may reflect differences in population abundance and merits reassessment within specific cell types.');
  }
  if(plan===3){
    const rows=getRows('stability').filter(r=>valid(r.agreement)).sort((a,b)=>a.agreement-b.agreement);
    statistics.push(rows.length?t('依次剔除单个'+unit+'，统计各细胞群比例差方向与完整样本一致的次数占比。',
      'We omitted each '+unit+' in turn and quantified how often the sign of each population shift agreed with the full contrast.'):
      t('比例方向复核要求原始差值非零，且逐次剔除后两组仍能比较。没有细胞群满足本项条件。',
        'The sensitivity analysis required a nonzero fraction difference and representation of both groups after each omission. No population qualified.'));
    const first=rows[0];
    results.push(first?t(rows.length+' 类细胞中，'+rows.filter(r=>+r.agreement===1).length+' 类在全部有效剔除中保持同向。'+first.cell_type+' 的同向比例最低，为 '+(100*first.agreement).toFixed(1)+'%。',
      'Direction was unchanged after every eligible omission for '+rows.filter(r=>+r.agreement===1).length+' of '+rows.length+' populations. The lowest agreement was '+(100*first.agreement).toFixed(1)+'% for '+first.cell_type+'.'):
      t('没有可用于方向稳定性复核的对比。','No evaluable direction-stability contrast was available.'));
    if(study.panels.expression_stability){
      statistics.push(t('每种细胞群按原始表达检验的 BH 校正 P 由小到大纳入最多 10 个基因，逐一剔除统计单位后复核差异方向。入选基因可包括未达显著性阈值者。',
        'For each population we selected up to ten genes with the smallest original BH-adjusted P values, including nonsignificant contrasts when applicable. We reassessed expression direction after each single-unit omission.'));
      results.push(specialResult(zh,'expression_stability'));
    }else results.push(t('未获得可复核的表达差异剔除结果。','No expression contrast had an evaluable omission analysis.'));
    interpretation=rows.length||study.panels.expression_stability?
      t('逐一剔除评估单个'+unit+'对变化方向的影响，不能据此判断临床预测价值。',
        'Single-unit omissions quantify the influence of individual '+units+' on direction. Clinical predictive value remains untested.'):
      t('现有样本无法区分单份样本的影响与稳定的组间差异，需增加生物学重复后再评估稳健性。',
        'Additional biological replicates are needed to distinguish a consistent shift from the influence of individual samples.');
  }
  const limits=[t('本次为样本均值分析，未额外预测双细胞，也未进行批次整合、计数分布拟合或轨迹与调控网络推断。候选标签需结合组织标记复核。',
    'This sample-mean analysis omitted additional doublet prediction, batch integration, count-model fitting, trajectory reconstruction and regulatory network inference. Candidate labels require tissue-specific review.')];
  if(sampleUnitsOnly())limits.push(t('样本间的供者独立性尚未确认。','Independence of donors across samples could not be established.'));
  if(plan===2&&paired)limits.push(t('样本间相关未校正同一供者的重复观测，仅作描述。','Correlations are descriptive because samples from the same donor were not independent.'));
  if(replicates<4)limits.push(t('有效重复数有限，单个样本就可能明显改变效应值。增加同一样本的细胞数无法代替增加独立生物学重复。',
    'With limited replication, individual samples can materially change the estimates. Collecting additional cells from the same sample cannot resolve this limitation.'));
  if(plan===3&&study.panels.expression_stability)limits.push(t('候选筛选与逐一剔除复核使用同一队列，方向一致率衡量内部敏感性。','Selection and omission analyses used the same cohort, so directional agreement measures internal sensitivity.'));
  const inferred=getRows('cells').filter(r=>r.annotation_source==='author markers').length;
  const corroborated=getRows('cells').filter(r=>r.annotation_source==='author marker + CellMarker').length;
  const unresolved=getRows('cells').filter(r=>r.annotation_source==='unresolved').length;
  const checks=getRows('review');
  const concordant=checks.filter(r=>r.comparison==='same label').length;
  const different=checks.filter(r=>r.comparison==='different label / review').length;
  const withMarkers=checks.filter(r=>r.markers).length;
  const rare=checks.filter(r=>+r.cells<5).map(r=>r.population+' (n='+r.cells+')');
  if(rare.length)limits.push(t('以下群体不足 5 个细胞，无法可靠评估标记特异性，包括 '+rare.join('、')+'。',
    'Marker specificity could not be assessed reliably for groups containing fewer than five cells, including '+rare.join(', ')+'.'));
  const annotation=join([
    t('聚类得到 '+c.clusters+' 个簇。','Clustering identified '+c.clusters+' groups.'),
    valid(source.author_cells)&&+source.author_cells>0?t(fmt(source.author_cells)+' 个合格细胞沿用作者标签。','Author labels were available for '+fmt(source.author_cells)+' retained cells.'):'',
    inferred?t(fmt(inferred)+' 个细胞依据原文标记获得候选注释。','Published marker sets provided provisional identities for '+fmt(inferred)+' cells.'):'',
    corroborated?t('另有 '+fmt(corroborated)+' 个细胞由原文标记与 CellMarker 联合提出候选身份。','Combined evidence from published markers and CellMarker provided provisional identities for '+fmt(corroborated)+' cells.'):'',
    matched.length?t(unique(matched.map(x=>x.cluster)).length+' 个簇匹配到参考库候选。','Clusters with reference candidates numbered '+unique(matched.map(x=>x.cluster)).length+'.'):'',
    unresolved?t(fmt(unresolved)+' 个细胞身份未定。','Cell identity remained unresolved for '+fmt(unresolved)+' cells.'):'',
    !checks.length?'':source.marker_level==='cluster'?t('只有一类作者标签，标记图展示内部各簇的差异，无法据此验证谱系。','With one reported population, marker plots describe within-population clusters and cannot establish lineage specificity.'):
      checks.some(r=>r.comparison==='library unavailable')?t('CellMarker 参考库未载入，跨库复核缺失。','CellMarker was unavailable for this comparison.'):
      t(checks.length+' 个细胞群中，'+withMarkers+' 群具有符合图示标准的标记。CellMarker 候选与 '+concordant+' 群名称相符，与 '+different+' 群名称有差异需复核，其余群无法明确比较。',
        'Of '+checks.length+' populations, '+withMarkers+' had markers meeting the display criteria. CellMarker candidates agreed in name for '+concordant+' populations and differed for '+different+' requiring review. Other comparisons were inconclusive.')
  ]);
  const signal=tested.filter(hit).sort((a,b)=>a.padj-b.padj)[0];
  const interpretationLead=signal?t('与参照组相比，'+signal.cell_type+' 在比较组中所占比例'+(+signal.difference_pp>0?'升高':'降低')+'。这一相对变化也会受到其他细胞群回收数量的影响。',
    'The relative representation of '+signal.cell_type+' was '+(+signal.difference_pp>0?'higher':'lower')+' in the comparison group. Recovery of other populations can also affect this proportion.'):
    tested.length?t('在当前重复数下，尚无足够统计证据将组间差别归因于特定群体的丰度变化。','The available replication provided limited evidence of a shift in the abundance of any one population.'):'';
  let conclusion=marker?t('在 '+marker.cell_type+' 内，'+marker.gene+' 在 '+c.comparison+' 中的平均表达'+(+marker.difference>0?'高于':'低于')+' '+c.reference+'，值得在独立样本的同类细胞中复核。',
    'Within '+marker.cell_type+', average '+marker.gene+' expression was '+(+marker.difference>0?'higher':'lower')+' in '+c.comparison+' than in '+c.reference+'. This contrast merits replication in the same population in independent samples.'):
    de.length?t('在可检验的细胞群内，尚无基因达到预设的多重校正标准。群体间细胞覆盖差异限制了对微小效应的判断。',
      'No gene reached the prespecified adjusted threshold within the tested populations. Uneven coverage limits inference about smaller effects.'):
    t('现有细胞覆盖和重复数支持描述所观察到的细胞群，尚不足以推断群内表达差异。',
      'Cell coverage and replication supported a descriptive profile of the observed populations but were insufficient for within-population expression inference.');
  if(plan===2&&study.panels.browser_correlation&&!study.panels.network_shift){
    conclusion=t('样本间相关提供了可复核的标记组合。当前重复数或标记覆盖不足，无法确认相关模式在同一细胞群内是否也有组间差别。',
      'The sample-level correlations identify marker pairs for further study. Replication or marker coverage was insufficient to assess changes in those relationships within populations.');
  }
  if(plan===2&&study.panels.network_shift){
    const r=getRows('network_shift')[0];
    conclusion=t(r.cell_type+' 内的 '+r.gene_a+' 与 '+r.gene_b+' 是组间相关变化较大的标记组合。该比较基于 '+r.reference_n+' 与 '+r.test_n+' 个有效'+unit+'，须以独立样本验证相关方向。',
      'The '+r.gene_a+' and '+r.gene_b+' pair in '+r.cell_type+' showed a large descriptive shift relative to other pairs. With '+r.reference_n+' and '+r.test_n+' eligible '+units+', the correlation pattern warrants independent reassessment.');
  }
  if(plan===3&&study.panels.expression_stability){
    const retained=getRows('expression_stability').filter(hit);
    if(!retained.length)conclusion=t('所复核的表达对比均未达到校正阈值。剔除个别样本后的方向一致性可为后续重复取样提供参考。',
      'None of the expression contrasts assessed for stability met the adjusted threshold. Their sensitivity to individual observations can inform replication studies.');
    if(retained.length)conclusion=t('所复核的 '+retained.length+' 项显著表达对比中，有 '+retained.filter(r=>+r.agreement===1).length+' 项在全部有效剔除中保持同向。剔除后仍同向的候选可优先在独立样本中验证。',
      'Among '+retained.length+' significant expression contrasts selected for sensitivity analysis, '+retained.filter(r=>+r.agreement===1).length+' retained their direction after every eligible omission. Directionally consistent contrasts are candidates for independent assessment.');
  }
  const versions=c.software;
  const reproducibility=join([versions?'Python '+versions.python+', NumPy '+versions.numpy+', SciPy '+versions.scipy+t('。','.'):'',
    valid(c.seed)?t('降维和聚类使用随机种子 '+c.seed+'。','Dimension reduction and clustering used seed '+c.seed+'.'):'']);
  const summary=plan===1?results[expressionStart]:results[secondaryStart];
  const article=[[(config.name||'scRNA')+' · '+title+(multi?t('的多组比较',' across '+c.groups.length+' groups'):'')],
    [t('摘要','Abstract'),join([design,multi?.overall,multi?.focus,results[0],summary,marker&&plan===1?results[expressionStart+1]:null])],
    [t('研究目的','Study objective'),join([multi?t('先评估组间总体差异，再聚焦 '+c.comparison+' 与 '+c.reference+' 的比较。',
      'We assessed heterogeneity across groups and examined '+c.comparison+' relative to '+c.reference+' in detail.'):null,aims[plan]])],
    [t('样本与质控','Samples and quality control'),join(qcMethods)],
    [t('降维与细胞注释','Dimension reduction and cell annotation'),join(methods)],
    [t('统计方法','Statistical analysis'),...(multi?[join([multi.method,multi.families]),{heading:t('重点对比','Focal contrast')}]:[]),join(statistics),reproducibility],
    ...(multi?[[t('全部组别的结果','Results across all groups'),join([annotation,multi.overall]),{table:multi.table},multi.note]]:[]),
    [multi?t('重点对比','Focal results')+' · '+c.comparison+' vs '+c.reference:t('结果','Results'),
      join([multi?multi.focus:annotation,...results.slice(0,expressionStart)]),join(results.slice(expressionStart,secondaryStart)),join(results.slice(secondaryStart))],
    [t('讨论','Discussion'),join([interpretationLead,interpretation])],
    [t('局限性','Limitations'),join(limits)],
    [t('结论','Conclusion'),conclusion],
    [t('数据来源','Data sources'),...unique([source.title,'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+config.name,source.file,source.label_file,source.reference,source.marker_source,
      ...(source.pubmed_ids||[]).filter(id=>/^\d+$/.test(id)).map(id=>'https://pubmed.ncbi.nlm.nih.gov/'+id+'/')].filter(Boolean))]];
  return {results:multi?[multi.overall,multi.focus,...results]:results,article};
}
function article(isZh){
  if(browserStudy())return browserNarrative(isZh).article;
  if(study.online)return onlineArticle(isZh);
  const {core:c,config,source={}}=study;
  const f=findings();
  const t=(a,b)=>isZh?a:b;
  const method=samplingNotes(t);
  const unit=sampleUnitsOnly()?t('样本','sample'):t('供者','donor');
  const stats=[
    t('采用 Scanpy '+c.software.scanpy+' 将每个细胞归一化至 10,000 个计数，取 log1p，使用 '+c.hvg+' 个高变基因和 '+c.pcs+' 个主成分。',
      'Scanpy '+c.software.scanpy+' normalized each cell to 10,000 counts before log1p transformation. We retained '+c.hvg+' highly variable genes and '+c.pcs+' principal components.'),
    c.harmonized&&c.harmonized!=='none'?t('用 Harmony 校正 '+c.harmonized+'，仅用于近邻与降维。','Harmony adjusted the embedding for '+c.harmonized+'.'):'',
    t('以近邻图构建 UMAP 及 Leiden 聚类（分辨率 '+c.resolution+'），使用 Wilcoxon 检验筛查簇标记。',
    'A neighborhood graph supported UMAP and Leiden clustering at resolution '+c.resolution+'. Wilcoxon tests identified cluster markers.'),
    ...annotationNotes(t)
  ];
  const contrasts=[
    t('按'+unit+'、条件和细胞群汇总计数，每个组合至少 '+c.min_cells+' 个细胞。','Counts were aggregated by '+unit+', condition and population with a minimum of '+c.min_cells+' cells per combination.'),
    (c.count_kind||source.count_kind)==='rsem_expected'?t('RSEM 期望计数在伪批量汇总后仅取整一次。','Fractional RSEM expected counts were rounded once after pseudobulk aggregation.'):'',
    getRows('de').length?t('使用 PyDESeq2 '+c.software.pydeseq2+' 的 Wald 检验，在每个细胞群内进行 BH 校正。','PyDESeq2 '+c.software.pydeseq2+' Wald tests used BH correction within each cell population.'):
      t('本次未获得可评估的伪批量差异表达结果。','No pseudobulk differential expression contrast was evaluable.'),
    +c.paired_donors?t('用完整配对供者建模，校正供者固定效应。组成检验采用配对 Wilcoxon 检验。','Only complete pairs entered each contrast, with donor as a fixed effect. Composition tests used paired Wilcoxon signed ranks.'):
      t('组成比较采用'+unit+'层面的 Mann–Whitney 检验。','Mann–Whitney tests compared '+unit+'-level cell fractions between conditions.'),
    t('组成比较在所有细胞群间进行 BH 校正。随机种子为 '+c.seed+'。','Composition tests used BH correction across cell populations. The random seed was '+c.seed+'.')
  ];
  const downstream=[];
  if(plan===1&&getRows('diversity').length)downstream.push(diversityText(isZh).method);
  const describe=(key,a,b)=>{if(getRows(key).length)downstream.push(t(a,b))};
  describe('trajectory','Monocle 2 以 DDRTree 构建所选细胞群轨迹。','Monocle 2 reconstructed the selected population with DDRTree.');
  describe('beam','BEAM 检验考虑'+unit+'固定效应，按 BH 法校正分支相关基因检验。','BEAM assessed branch-dependent expression with a '+unit+' fixed effect and BH correction.');
  const advanced=getRows('advanced_status');
  if(advanced.some(r=>r.step==='CytoTRACE'&&r.status==='completed'&&r.detail?.includes('sparse implementation'))){
    describe('cytotrace','采用 CytoTRACE 0.3.1 评分算法的稀疏矩阵实现，对目标细胞群全量拟合非负最小二乘模型，评估相对分化潜能。','A sparse implementation of the CytoTRACE 0.3.1 scoring algorithm estimated relative differentiation potential by nonnegative least squares across the full selected population.');
  }else{
    describe('cytotrace','CytoTRACE 提供相对分化潜能评分。','CytoTRACE scored relative differentiation potential.');
  }
  const networks=unique(getRows('modules').map(row=>row.network));
  const graphSettings=['all',...(plan===2?['reference','comparison']:[])]
    .flatMap(tag=>getRows('metacell_settings_'+tag)).filter(row=>networks.includes(row.network));
  if(networks.length){
    const labels=graphSettings.map(row=>(row.network==='all'?t('联合网络','pooled'):row.network)+
      ' k = '+row.k+t('，至多共享 ', ', maximum overlap ')+row.max_shared+
      t(' 个细胞，每样本至少 ', ', minimum ')+row.min_cells+t(' 个细胞',' cells per sample'));
    const settings=labels.length?t('（',' (')+labels.join(' / ')+t('）',')'):'';
    downstream.push(t('hdWGCNA 在样本内构建元细胞'+settings+'，按模块成员度对基因排序。',
      'hdWGCNA constructed within-sample metacells'+settings+' and ranked genes by module membership.'));
    if(getRows('module_traits').some(r=>r.trait==='group'&&/9999.*permutations/.test(r.method))){
      downstream.push(t('使用点二列相关评估模块与组别的关联，按'+unit+'约束置换 9,999 次，在模块与性状组合间进行 BH 校正。','We tested point-biserial correlations with group using 9,999 '+unit+'-restricted permutations and applied BH correction across module–trait pairs.'));
    }else{
      describe('module_traits','在'+unit+'层面检验模块与性状的关联。','Module–trait associations were assessed at the '+unit+' level.');
    }
  }
  if(getRows('module_GO').length||getRows('module_KEGG').length)downstream.push(t('以建网基因为背景，在各模块和基因集库内对超几何检验进行 BH 校正。','One-sided hypergeometric tests used network genes as background and BH correction within each module and library.'));
  if(plan===2)describe('module_preservation','分别构建两组有符号邻接网络。WGCNA 双向检验各置换 100 次，每模块与随机背景最多取 100 个基因，Zsummary < 2 提示低保守性。','WGCNA assessed preservation of signed adjacency in both directions using 100 permutations, with up to 100 genes per module and background set. Zsummary below 2 flagged weak preservation.');
  if(plan===3)describe('module_traits','按 |r| > 0.5 且原始 P < 0.05 进行探索性筛选，同时列出 BH 校正值。','Exploratory module selection required |r| > 0.5 and nominal P < 0.05. BH-adjusted values were reported alongside these tests.');
  if(plan!==1&&getRows('cellchat').length){
    const cc=getRows('cellchat_info')[0]||{};
    const cap=+cc.max_per_donor_type_group;
    downstream.push(t('使用 CellChat '+(cc.package||'')+' 比较分泌信号。','CellChat '+(cc.package||'')+' evaluated secreted signaling.'));
    if(valid(cc.eligible_cells))downstream.push(t('仅分析每组至少含 10 个细胞的细胞群，覆盖 '+fmt(cc.eligible_cells)+' 个细胞。','We included populations represented by at least 10 cells in each group, covering '+fmt(cc.eligible_cells)+' cells.'));
    if(cap>0)downstream.push(t('每个'+unit+'、组别和细胞群组合至多取 '+cap+' 个细胞。','We used up to '+cap+' cells per '+unit+', condition and population.'));
    if(valid(cc.nboot))downstream.push(t('各组内部置换 '+cc.nboot+' 次。','We performed '+cc.nboot+' permutations within each condition.'));
  }
  if(plan===3&&getRows('candidate_evidence').length){
    downstream.push(t('将候选基因与相应细胞群的伪批量差异结果按基因、细胞群和候选角色核对。',
      'We cross-referenced candidates with pseudobulk tests in their corresponding populations and counted distinct gene, population and role combinations.'));
  }
  describe('gene_switches','在选定根至末端路径上，使用 GeneSwitches 估计基因表达状态的转折。','GeneSwitches estimated expression transitions along a selected root-to-tip path.');
  describe('infercnv_cells','根据用户给出的正常参考类型，用 inferCNV 估计染色体表达趋势。','inferCNV estimated chromosome-level expression trends relative to the designated reference populations.');
  describe('aucell','pySCENIC 按 100 次 GRNBoost2 中至少 80 次保留关联，应用 cisTarget 和 AUCell。','pySCENIC retained links in at least 80 of 100 GRNBoost2 runs before cisTarget pruning and AUCell scoring.');
  const limits=[t('同一队列的多项分析共享样本，结果需在独立队列复核。','These analyses share one cohort and require independent replication.')];
  if(sampleUnitsOnly())limits.push(t('无法确认各样本来自不同供者，组间统计推断须谨慎。','Donor independence could not be verified and may affect group comparisons.'));
  if(/one pooled library/i.test(source.selection||''))limits.push(t('每组仅一个混合文库，组别与文库效应无法分离。','Each condition used a single pooled library, confounding condition with library.'));
  if(c.cell_type==='provisional')limits.push(t('参考库给出的细胞身份仍需结合组织标记核实。','Provisional cell identities require confirmation with tissue-specific markers.'));
  if(!getRows('aucell').length){
    const scenic=getRows('regulation_status').find(r=>r.step?.startsWith('SCENIC')&&r.status!=='completed');
    limits.push(scenic?.detail?.startsWith('Missing:')?
      t('本次因缺少 pySCENIC 所需资源而跳过调控子推断，无法评估调控活性。','Regulon inference was skipped because pySCENIC resources were missing. Regulatory activity could not be assessed.'):
      scenic?.status==='skipped'?t('本次跳过 SCENIC，未推断调控子及其活性。','This run skipped SCENIC, leaving regulons and their activity unassessed.'):
      t('本次未获得 SCENIC 调控子活性结果。','SCENIC regulon activity was unavailable in this run.'));
  }
  if(!getRows('cytotrace').length&&advanced.some(r=>r.step==='CytoTRACE'))limits.push(t('本次未获得 CytoTRACE 分化潜能评分。','CytoTRACE scores were unavailable in this run.'));
  if(advanced.some(r=>r.step==='hdWGCNA all')&&!networks.includes('all')&&!getRows('module_traits').some(r=>valid(r.r)))limits.push(t('联合网络未能构建，无法评估模块与组别的关联。','The pooled network was unavailable, precluding tests of module–condition associations.'));
  if(plan===2&&!getRows('module_preservation').some(r=>valid(r.Zsummary)))limits.push(t('未获得可评估的模块保守性结果。','Between-group module preservation could not be evaluated.'));
  if(plan===3&&!getRows('gene_switches').length&&getRows('trajectory')[0]?.direction==='Unoriented DDRTree')limits.push(t('缺少有生物学依据的起始状态，未估计基因开关时间。','The trajectory lacked a biologically defined root, precluding directional gene-switch estimates.'));
  if(plan!==2&&getRows('advanced_status').some(x=>x.step==='BEAM design'&&x.status==='warning'))limits.push(t('部分分支内两组细胞比例不均，分支相关表达可能受到组别构成的影响。','Uneven group representation within branches may confound branch-associated expression.'));
  const join=list=>list.filter(Boolean).join(isZh?'':' ');
  const deHits=getRows('de').filter(x=>x.cell_type===config.focus&&hit(x));
  const composition=getRows('composition_tests').filter(x=>valid(x.padj));
  const synthesis=[];
  if(deHits.length&&composition.length&&!composition.some(hit))synthesis.push(t(
    '组间差异可见于 '+config.focus+' 内部的表达状态。现有'+unit+'数仍可能不足以检出较小的细胞比例变化。',
    'Differences were evident in gene expression within the '+config.focus+' population. The number of '+unit+'s may limit detection of small shifts in population abundance.'));
  if(plan===2&&getRows('beam').some(hit))synthesis.push(t('分支相关基因提示所选细胞群内部存在状态差异，区分短期应答与谱系转换仍需纵向观测。',
    'Branch-associated expression suggests state differences within the selected population. Longitudinal observations would help distinguish a transient response from lineage progression.'));
  if(plan===3&&getRows('candidate_evidence').some(hit))synthesis.push(t('具有'+unit+'层面表达支持的候选基因值得在独立样本的相应细胞群中复核。',
    'Candidates supported by '+unit+'-level expression warrant assessment in independent specimens of the corresponding cell population.'));
  const abstract=[t('纳入 '+fmt(c.cells)+' 个细胞，比较 '+c.comparison+' 与 '+c.reference+' 两组。','We analyzed '+fmt(c.cells)+' cells from the “'+c.comparison+'” and “'+c.reference+'” groups.')];
  const focal=getRows('de_audit').find(r=>r.cell_type===config.focus&&r.status==='completed');
  if(plan===1&&composition.length){
    const changed=composition.filter(hit).length;
    abstract.push(changed?t('经 BH 校正，'+changed+' / '+composition.length+' 类细胞的相对丰度存在组间差异。',changed+' of '+composition.length+' cell populations showed differences in relative abundance after BH correction.'):
      t('在 '+composition.length+' 类细胞中，未检出 BH 校正后显著的组间比例差异。','None of the '+composition.length+' cell populations showed significant shifts in relative abundance after BH correction.'));
  }
  if(plan===2){
    const branch=getRows('beam').filter(r=>valid(r.padj));
    const preservation=getRows('module_preservation').filter(r=>valid(r.Zsummary));
    if(branch.length)abstract.push(t('在 '+config.focus+' 的拟时序分支中，'+fmt(branch.filter(hit).length)+' 个基因表现出分支相关表达。','BEAM identified '+fmt(branch.filter(hit).length)+' genes with branch-dependent expression in the '+config.focus+' population.'));
    if(preservation.length){
      const weak=preservation.filter(row=>+row.Zsummary<2).length;
      abstract.push(t(weak+' / '+preservation.length+' 项有向模块比较提示低保守性。',weak+' of '+preservation.length+' directional module comparisons indicated weak preservation.'));
    }
  }
  if(plan===3){
    const evidence=getRows('candidate_evidence').filter(r=>valid(r.padj));
    if(evidence.length)abstract.push(t('同队列伪批量分析支持 '+evidence.filter(hit).length+' / '+evidence.length+' 条可检验的候选记录。','Pseudobulk contrasts supported '+evidence.filter(hit).length+' of '+evidence.length+' testable candidate records in the same cohort.'));
  }
  if(focal&&(plan!==2||abstract.length===1))abstract.push(t('在 '+config.focus+' 细胞群中，'+fmt(deHits.length)+' 个基因的伪批量表达差异达到 BH 校正 P < 0.05。','In the '+config.focus+' population, '+fmt(deHits.length)+' genes met the pseudobulk differential expression criterion of BH-adjusted P < 0.05.'));
  if(abstract.length===1)abstract.push((isZh?f.zh:f.en)[0]);
  const summary=join(abstract);
  const supported=getRows('candidate_evidence').filter(hit);
  const example=supported.sort((a,b)=>a.padj-b.padj)[0];
  const conclusion=plan===3&&example?t('在 '+example.cell_type+' 中，'+example.gene+' 兼具候选注释和同队列表达证据，适合在独立样本中进一步复核。',
    'In '+example.cell_type+', '+example.gene+' combined candidate annotation and within-cohort expression support, warranting reassessment in independent samples.'):
    plan===2&&getRows('beam').some(hit)?t(config.focus+' 中观察到与分支位置相关的表达变化。需要独立的时间信息判断这些差异是否反映状态转换。',
      'Branch position coincided with expression changes in '+config.focus+'. Independent timing information would be required to resolve the direction of state transitions.'):
    focal&&deHits.length?t(config.focus+' 的细胞群内表达存在组间差异，提示应结合细胞比例区分群体组成与细胞状态变化。',
      'Within-population expression differed in '+config.focus+', supporting joint examination of cell states and population abundance.'):
    composition.some(hit)?t('观察到部分细胞群的相对丰度变化，可结合样本来源进一步复核。','Some populations differed in abundance, warranting review of sample provenance.'):
    t('现有样本在所选细胞群中的组间差异证据有限，扩大独立样本覆盖有助于检验其稳定性。',
      'Evidence for differences in the selected population was limited. Additional independent samples would help assess these contrasts.');
  return [[(config.name||'scRNA')+' · '+t(plans[plan],['','Cell states and composition','Regulatory programs and communication','Candidate markers and trait associations'][plan])],
    [t('摘要','Abstract'),summary],
    [t('方法','Methods'),join(method),join(stats),join(contrasts),...(downstream.length?[join(downstream)]:[])],
    [t('结果','Results'),join((isZh?f.cn:f.detail).slice(0,3)),join((isZh?f.cn:f.detail).slice(3))].filter(Boolean),
    [t('讨论与局限','Interpretation and limitations'),join(synthesis),join(limits)].filter(Boolean),
    [t('结论','Conclusion'),conclusion],
    [t('数据与代码','Data and code'),...(source.source?[String(source.source)]:[]),
      ...(source.doi?['https://doi.org/'+source.doi]:[]),
      ...(source.pubmed_ids||[]).filter(id=>/^\d+$/.test(id)).map(id=>'https://pubmed.ncbi.nlm.nih.gov/'+id+'/'),
      'https://github.com/BOBOgdpu/bioinfo-workbench/tree/pages-v63/sc']];
}
function manuscriptGroups(){
  const groups=[];
  const remaining=new Set(study.figures);
  // Keep the alternate spectral view in the archive and use UMAP in the plate.
  if(remaining.has('umap'))remaining.delete('spectral');
  function add(zh,en,keys){
    const panels=keys.filter(k=>remaining.delete(k));
    if(panels.length)groups.push({zh,en,panels});
  }
  add('细胞质控与降维','Quality control and embedding',['qc','pca','umap','spectral','feature']);
  if(remaining.has('author_panel'))add('原文标记与分群表达','Published markers and population expression',['author_panel','marker_expression']);
  if(study.multi)add('各组的细胞组成','Population fractions across groups',['group_means','composition']);
  add('细胞身份及组成','Cell identity and composition',['marker_expression','composition','composition_tests','diversity','fraction_change']);
  add(browserStudy()?['','细胞群内表达','细胞群内表达与样本共表达','表达与组成差异的稳健性'][plan]:'细胞群内伪批量表达',
    browserStudy()?['','Expression by population','Expression and sample-level coexpression','Sensitivity of expression and composition contrasts'][plan]:'Pseudobulk expression by population',
    ['de_summary','de','browser_correlation','network_shift','browser_stability','expression_stability','coexpression','stability']);
  add('细胞状态与轨迹','Cell states and trajectories',['trajectory','trajectory_group','trajectory_time','trajectory_genes','cytotrace']);
  add('分支表达与共表达模块','Branch-dependent expression and modules',['beam','branch_counts','soft_power_all','module_traits']);
  add('双向网络保守性','Network preservation in both directions',['soft_power_reference','soft_power_comparison','module_preservation']);
  add('模块功能富集','Functional enrichment of modules',['module_GO','module_KEGG']);
  add('调控子活性','Regulon activity',['regulon_network','regulon_heatmap','regulon_umap']);
  add('通讯与候选基因','Signaling and candidate genes',['cellchat','candidate_evidence','gene_switches','infercnv']);
  if(remaining.size)add('其他分析','Additional analyses',[...remaining]);
  const pages=[];
  for(const g of groups){
    while(g.panels.length)pages.push({...g,panels:g.panels.splice(0,4)});
  }
  for(let i=pages.length-1;i>=0;i--){
    const current=pages[i];
    if(current.panels.length!==1||pages.length===1)continue;
    const j=i>0&&pages[i-1].panels.length<4?i-1:i+1;
    const next=pages[j];
    if(!next||next.panels.length>=4)continue;
    const pair=i<j?[current,next]:[next,current];
    const joined=pair.flatMap(p=>p.panels);
    const signaling=joined.includes('cellchat')&&joined.includes('module_GO');
    pages.splice(Math.min(i,j),2,{zh:signaling?'模块功能富集与细胞通讯':pair.map(p=>p.zh).join('及'),
      en:signaling?'Module enrichment and signaling':pair.map(p=>p.en).join(' · '),panels:joined});
  }
  return pages;
}
function panelLegend(key,zh,options){
  const t=(a,b)=>zh?a:b;
  const name=manuscriptFigureName(key,zh);
  const legends={
    group_means:t('各组按样本等权的平均细胞比例（%），按跨组最大均值选取前 16 类。右列为所有可检验细胞群总体检验的 BH 校正 P，横线表示无法检验',
      'Sample-weighted mean percentages with equal weight per sample, up to 16 populations ranked by their maximum group mean. Overall P values were BH-adjusted across all evaluable fractions. Dashes indicate unavailable tests'),
    qc:t('各样本的质控留存与剔除比例','Retained and excluded cell fractions by sample'),
    pca:t('按细胞群着色的前两个主成分','First two principal components colored by population'),
    umap:t('质控后全部细胞的联合 UMAP，按细胞群着色','Joint UMAP of all retained cells colored by cell population'),
    spectral:t('质控后细胞的谱嵌入，按细胞群着色','Spectral embedding of retained cells colored by cell population'),
    marker_expression:t('点面积为检出率，颜色按各基因峰值缩放','Marker detection by area and gene-wise relative mean expression by color'),
    author_panel:t('每组原文标记选取检出率跨簇极差最大的至多两个基因，全图最多 30 个。点面积为检出率，颜色按各基因峰值缩放','Up to two published markers per lineage ranked by range of detection across clusters, up to 30 genes in total. Area denotes detection and color denotes expression relative to the peak for each gene'),
    composition:t('样本内相对组成','Relative composition within samples'),
    composition_tests:study.panels?.composition_tests?.slice(0,12).some(r=>valid(r.padj))?
      t('组间平均比例差（百分点）及 BH 校正 P','Mean fraction shifts in percentage points with BH-adjusted P'):
      t('组间平均比例差（百分点），仅作描述','Descriptive mean fraction shifts in percentage points'),
    diversity:t('Shannon 指数与检出类型数，点表示统计单位，横线为均值','Shannon diversity and population richness. Points indicate sampling units and bars indicate means')+
      (+study.core.paired_donors?t('，仅展示完整配对',', showing complete pairs only'):''),
    network_shift:t('标记对群内 Pearson 相关变化，仅作描述','Descriptive shifts in within-population Pearson correlations'),
    expression_stability:t('剔除后表达方向同向率，BH 校正 P 来自原始对比','Expression-direction agreement after omissions with BH-adjusted P from the original contrast'),
    de_summary:t('各细胞群内达到 BH 校正 P < 0.05 的基因数与有效检验数','Genes meeting BH-adjusted P < 0.05 relative to evaluable tests in each population'),
    de:options.population+t(' 表达差异，横坐标为',' expression contrast. The x-axis shows ')+
      (browserStudy()?t('平均表达差','the mean expression difference'):t('log₂ 倍数变化','log₂ fold change'))+
      ' ('+study.core.comparison+' vs '+study.core.reference+')'+
      t('，水平虚线为 BH 校正 P = 0.05，灰色点未达阈值','. The dashed horizontal line marks BH-adjusted P = 0.05. Gray points fall short of significance'),
    feature:(study.embedding==='umap'?t('同一 UMAP 上的基因表达','Gene expression on the same UMAP'):
      t('单基因表达分布','Single-gene expression map'))+' · '+options.gene,
    branch_counts:t('各模块内 BEAM 校正 P < 0.05 的不同基因数','Distinct BEAM hits per module at BH-adjusted P < 0.05'),
    beam:t('分支依赖表达，极小 BH 校正 P 的负对数最多显示至 300','Branch-dependent expression with −log₁₀ BH-adjusted P capped at 300'),
    module_traits:t('模块与性状关联，星号为 BH 校正 P < 0.05','Module associations with traits. Stars denote BH-adjusted P < 0.05'),
    module_preservation:t('双向模块保守性，Zsummary < 2 提示证据较弱','Module preservation in both directions. Zsummary < 2 indicates weak evidence'),
    cellchat:t('CellChat 组间得分差，仅作描述','Descriptive CellChat score differences'),
    candidate_evidence:t('候选基因的伪批量表达差及 BH 校正 P','Pseudobulk contrasts and BH-adjusted P for candidates'),
    browser_correlation:+study.core.paired_donors?t('样本间 Pearson 相关，仅作描述','Descriptive Pearson correlations across sample means'):t('样本间 Pearson 相关与 BH 校正 P','Pearson correlations across sample means with BH-adjusted P'),
    browser_stability:t('逐一剔除后的细胞比例差方向一致率','Directional agreement of fraction shifts after single-unit omissions')
  };
  if(study.source?.marker_rule){
    const single=study.source.marker_level==='cluster';
    const scale=t('点面积表示检出率，颜色按各基因峰值均值缩放','Dot area denotes detection and color denotes mean expression relative to the gene maximum');
    legends.marker_expression=t(single?'同一标签内的簇间标记。':'各细胞群的特异标记。',single?'Within-population cluster markers. ':'Population-enriched markers. ')+scale;
    legends.author_panel=(study.source.control_panel?t('原文质控与状态基因。','Published control and state genes. '):
      t('原文每类至多两个标记，允许纳入表达均值差至少为 1 的跨群检出基因。','Up to two genes per published panel, allowing widely detected genes with a mean expression difference of at least one. '))+scale;
  }
  const pairPanel=study.multi&&['composition_tests','diversity','network_shift','expression_stability','de_summary','browser_correlation','browser_stability'].includes(key);
  const scope=pairPanel?study.core.comparison+' vs '+study.core.reference+' · ':'';
  return scope+(legends[key]||name)+t('。','. ');
}
async function panelImage(key,options){
  const canvas=document.createElement('canvas');
  if(key==='marker_expression'){
    const markers=getRows('lineage_panel').length?getRows('lineage_panel'):getRows('marker_expression');
    if(unique(markers.map(row=>row.gene)).length>30)canvas.dataset.wide='true';
  }
  if(key in plotNames){
    canvas.width=2160;
    canvas.height=1300;
    const color=['umap','pca','spectral'].includes(key)?'cell_type':key==='feature'?options.gene:'group';
    draw(canvas,key,color,options.population);
  }else{
    const blob=await Paper.image(await study.zip.file(key+'.png').async('blob'));
    const image=await createImageBitmap(blob);
    canvas.width=image.width;
    canvas.height=image.height;
    canvas.getContext('2d').drawImage(image,0,0);
    image.close();
  }
  return canvas;
}
function combinePanels(panels){
  const page=document.createElement('canvas');
  const pad=48,gap=52,heading=60;
  const stack=panels.length<=2&&panels.every(p=>p.width/p.height>=1.5);
  const ncol=stack||panels.length===1?1:2;
  const tile=ncol===1?2160:1270;
  const rows=[];
  for(let i=0;i<panels.length;){
    const wide=panels[i].dataset.wide==='true';
    const cells=panels.slice(i,i+(wide?1:ncol));
    const width=cells.length===1&&ncol===2?tile*(wide?1.82:1.55):tile;
    const heights=cells.map(c=>Math.min(tile*1.1,width*c.height/c.width));
    rows.push({cells,heights,height:Math.max(...heights)});
    i+=cells.length;
  }
  page.width=2*pad+tile*ncol+(ncol-1)*gap;
  page.height=Math.ceil(2*pad+(rows.length-1)*gap+rows.reduce((n,r)=>n+heading+r.height,0));
  const ctx=page.getContext('2d');
  ctx.fillStyle='#fff';
  ctx.fillRect(0,0,page.width,page.height);
  ctx.imageSmoothingQuality='high';
  ctx.fillStyle='#1d3046';
  ctx.font='bold 54px Arial';
  let y=pad,index=0;
  for(const row of rows){
    row.cells.forEach((canvas,j)=>{
      const h=row.heights[j],w=h*canvas.width/canvas.height;
      const x=row.cells.length===1?(page.width-w)/2:pad+j*(tile+gap)+(tile-w)/2;
      ctx.fillText(figurePanelLetter(index++),x+2,y+47);
      ctx.drawImage(canvas,x,y+heading+(row.height-h)/2,w,h);
      canvas.width=canvas.height=1;
    });
    y+=row.height+heading+gap;
  }
  return page;
}
async function downloadStudy(kind){
  const token=study,id=plan,prefix=filename(),output=new JSZip();
  const options={population:el('population').value,gene:active==='feature'?el('colorBy').value:Object.keys(study.markerMap)[0]};
  const palette=Paper.name,selected=study.multi?.selected;
  const images=[];
  const controls=['wordZh','wordEn','archive'].map(el);
  function check(){
    if(token!==study||id!==plan||palette!==Paper.name||selected!==study.multi?.selected)throw Error('数据、分组、方案或配色已切换，请重新下载。');
  }
  controls.forEach(button=>button.disabled=true);
  el('status').textContent='正在准备图件与下载文件…';
  try{
    const groups=manuscriptGroups();
    for(const [i,group] of groups.entries()){
      const panels=[];
      for(const key of group.panels){
        check();
        const canvas=await panelImage(key,options);
        if(kind==='zip')output.file(key+'.png',canvas.toDataURL('image/png').split(',')[1],{base64:true});
        panels.push(canvas);
      }
      check();
      const page=combinePanels(panels);
      const label='Figure '+(i+1);
      const legend=zh=>({title:zh?group.zh:group.en,caption:group.panels.map((key,j)=>
        '('+figurePanelLetter(j)+') '+panelLegend(key,zh,options)).join('').trim()});
      const plate={zh:legend(true),en:legend(false)};
      if(kind==='zip'){
        const folder=output.folder('Figures');
        folder.file(label+'.png',page.toDataURL('image/png').split(',')[1],{base64:true});
        folder.file(label+'.txt',[plate.zh.title,plate.zh.caption,plate.en.title,plate.en.caption].join('\n'));
      }else{
        const raster=wordRaster(page,label);
        const ratio=raster.height/raster.width;
        const cx=Math.min(6640000,Math.floor(Math.max(3200000,plateHeight(plate)-250000)/ratio));
        images.push({png:raster.toDataURL('image/png').split(',')[1],cx,cy:Math.round(cx*ratio),label,plate});
        raster.width=raster.height=1;
      }
      page.width=page.height=1;
      await new Promise(resolve=>setTimeout(resolve,0));
    }
    check();
    let file;
    if(kind==='zip'){
      if(token.figures.includes('umap')&&token.figures.includes('spectral')){
        const spectral=await panelImage('spectral',options);
        output.file('spectral.png',spectral.toDataURL('image/png').split(',')[1],{base64:true});
      }
      for(const [name,item] of Object.entries(token.zip.files)){
        if(!/^[\w-]+\.(tsv|pdf|json|graphml)$/.test(name))continue;
        if(browserStudy()&&name.endsWith('.tsv'))continue;
        output.file(name,item.async('uint8array'));
      }
      if(browserStudy()){
        for(const [name,rows] of Object.entries(token.multi?.data||token.data)){
          if(Array.isArray(rows)&&/^[\w-]+$/.test(name))output.file(name+'.tsv',toTSV(rows));
        }
        const core=token.multi?{...token.multi.core,comparison:selected.comparison}:token.core;
        output.file('core.json',JSON.stringify(core));
        output.file('marker_map.json',JSON.stringify(token.markerMap));
        output.file('source.json',JSON.stringify(token.source));
      }
      output.file('config.json',JSON.stringify({...token.config,plan:id,reference:token.core.reference,test:token.core.comparison},null,2));
      file=await output.generateAsync({type:'blob',compression:'DEFLATE'});
    }else file=await wordFile(article(kind==='zh'),images,kind==='zh');
    check();
    saveFile(file,kind==='zip'?prefix+'.zip':prefix+'_'+kind+'.docx');
    el('status').textContent='';
  }catch(error){if(token===study)el('status').textContent=error.message}
  finally{controls.forEach(button=>button.disabled=false)}
}
el('archive').onclick=()=>downloadStudy('zip');
el('wordZh').onclick=()=>downloadStudy('zh');
el('wordEn').onclick=()=>downloadStudy('en');
