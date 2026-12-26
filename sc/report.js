'use strict';
function chinesePageLabel(text){return text.replace(/^Figure /,'图 ')}
function sampleUnitsOnly(){
  return study.source?.donor_field===null||/independence is unverified/i.test(study.source?.donor_note||'');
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
  const leading=getRows('module_GO').find(enriched)||getRows('module_KEGG').find(enriched);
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
function article(isZh){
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
  const beamFits=getRows('beam').filter(row=>valid(row.padj));
  const capped=beamFits.filter(row=>Number(row.padj)<=1e-300).length;
  const figures=study.figures.map((key,i)=>(isZh?'图 '+(i+1)+'　':'Figure '+(i+1)+'. ')+manuscriptFigureName(key,isZh)+
    (key==='qc'?t('。每个堆叠柱以对应样本的输入细胞数为分母，表示保留及剔除比例。','. Each stacked bar shows retained and excluded fractions relative to the cells submitted for quality control in that sample.'):
    key==='pca'?t('。质控后全部细胞的前两个主成分，按细胞群着色。','. The first two principal components of all retained cells, colored by population.')+
      (c.harmonized&&c.harmonized!=='none'?t('图示为 Harmony 校正前的坐标。',' Coordinates precede Harmony correction.'):''):
    key==='beam'&&capped>=20?t(
      '。全部 '+fmt(beamFits.length)+' 项有效拟合按 BH 校正 P 排列。图中 '+fmt(capped)+' 个 −log₁₀（BH 校正 P）≥ 300 的值统一以 300 显示并突出标记。极小 P 值可能发生数值下溢，并列点间的顺序无统计含义。虚线标示 BH 校正 P = 0.05。',
      '. All '+fmt(beamFits.length)+' valid fits are ordered by BH-adjusted P. The '+fmt(capped)+' scores at or above −log₁₀(BH-adjusted P) = 300 are capped and highlighted. Very small P values can underflow, so the order within ties carries no statistical meaning. The dashed line marks BH-adjusted P = 0.05.'):
    key==='module_traits'?t('。星号表示 BH 校正 P < 0.05。','. Asterisks indicate BH-adjusted P < 0.05.'):
    key==='marker_expression'&&getRows('lineage_panel').length?t('。按 GEO 作者注释汇总两组细胞。标记依据两组内的表达特异性选取。点面积表示检出率，颜色为各基因均值与峰值之比。','. Both groups were pooled by author-assigned cell type. Markers were selected for consistent enrichment in both conditions. Area indicates detection rate and color indicates mean log-normalized expression relative to the peak for each gene.'):
    key==='marker_expression'?t('。点面积为检出率，颜色表示各基因均值相对其峰值的比例。','. Area indicates detection rate and color shows mean log-normalized expression scaled to the peak for each gene.'):
    key==='composition'?t('。每个堆叠柱代表一个样本。','. Each stacked bar represents one sample.'):
    key==='de'?t('。Higher 与 Lower 分别表示比较组上调与下调，BH 校正 P < 0.05。','. Higher and Lower denote higher and lower expression in the comparison group at BH-adjusted P < 0.05.'):''));
  return [[(config.name||'scRNA')+' · '+t(plans[plan],['','Cell states and composition','Regulatory programs and communication','Candidate markers and trait associations'][plan])],
    [t('摘要','Abstract'),summary],
    [t('方法','Methods'),join(method),join(stats),join(contrasts),...(downstream.length?[join(downstream)]:[])],
    [t('结果','Results'),join((isZh?f.cn:f.detail).slice(0,3)),join((isZh?f.cn:f.detail).slice(3))].filter(Boolean),
    [t('讨论与局限','Interpretation and limitations'),join([...synthesis,...limits])],
    [t('图注','Figure Legends'),...figures],
    [t('数据与代码','Data and code'),...(source.source?[String(source.source)]:[]),
      ...(source.doi?['https://doi.org/'+source.doi]:[]),
      ...(source.pubmed_ids||[]).filter(id=>/^\d+$/.test(id)).map(id=>'https://pubmed.ncbi.nlm.nih.gov/'+id+'/'),
      'https://github.com/BOBOgdpu/bioinfo-workbench/tree/pages-v63/sc']];
}
async function downloadStudy(kind){
  const token=study, id=plan, prefix=filename(), output=new JSZip();
  const images=[];
  el('status').textContent='正在准备图件与下载文件…';
  try{
    for(const key of study.figures){
      if(token!==study||id!==plan)throw Error('分析已切换，请重新下载。');
      let png,ratio;
      if(key in plotNames){
        const canvas=document.createElement('canvas');
        canvas.width=2160;canvas.height=1300;
        const color=(key==='umap'||key==='pca')?'cell_type':key==='feature'&&active==='feature'?el('colorBy').value:'group';
        draw(canvas,key,color,el('population').value);
        png=canvas.toDataURL('image/png').split(',')[1];
        ratio=canvas.height/canvas.width;
        if(kind==='zip')output.file(key+'.png',png,{base64:true});
      }else{
        const blob=await Paper.image(await study.zip.file(key+'.png').async('blob'));
        png=await new Promise((resolve,reject)=>{const reader=new FileReader();reader.onload=()=>resolve(reader.result.split(',')[1]);reader.onerror=reject;reader.readAsDataURL(blob)});
        if(kind==='zip')output.file(key+'.png',png,{base64:true});
        const image=new Image();
        image.src='data:image/png;base64,'+png;
        await image.decode();
        ratio=image.height/image.width;
      }
      const cx=Math.min(5420000,Math.floor(7400000/ratio));
      const name=manuscriptFigureName(key,kind==='zh');
      images.push({png,cx,cy:Math.round(cx*ratio),label:'Figure '+(images.length+1)+' · '+name});
    }
    if(token!==study||id!==plan)throw Error('分析已切换，请重新下载。');
    if(kind==='zip'){
      for(const [name,file] of Object.entries(token.zip.files)){
        if(!/^[\w-]+\.(tsv|png|pdf|json|graphml)$/.test(name))continue;
        if(name.endsWith('.png'))continue;
        output.file(name,file.async('uint8array'));
      }
      output.file('config.json',JSON.stringify({...token.config,plan:id,reference:token.core.reference,test:token.core.comparison},null,2));
      saveFile(await output.generateAsync({type:'blob',compression:'DEFLATE'}),prefix+'.zip');
    }else saveFile(await wordFile(article(kind==='zh'),images,kind==='zh'),prefix+'_'+kind+'.docx');
    el('status').textContent='';
  }catch(error){el('status').textContent=error.message}
}
el('archive').onclick=()=>downloadStudy('zip');
el('wordZh').onclick=()=>downloadStudy('zh');
el('wordEn').onclick=()=>downloadStudy('en');
