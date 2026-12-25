'use strict';
function chinesePageLabel(text){return text.replace(/^Figure /,'图 ')}
function findings(){
  const {core:c,config}=study;
  const zh=[],en=[];
  function add(a,b){zh.push(a);en.push(b)}
  const audits=getRows('de_audit'),tested=audits.filter(x=>x.status==='completed');
  const comp=getRows('composition_tests').filter(x=>valid(x.padj));
  const markers=getRows('de').filter(x=>x.cell_type===config.focus&&hit(x));
  const focus=tested.find(x=>x.cell_type===config.focus);
  const hits=comp.filter(hit);
  const trajectories=getRows('trajectory'),beam=getRows('beam');
  const traits=getRows('module_traits').filter(r=>valid(r.r));
  const groups=traits.filter(r=>r.trait==='group');
  const signals=getRows('cellchat').filter(r=>valid(r.delta)&&+r.delta!==0);
  const candidates=getRows('candidate_evidence');
  const pool=candidates.filter(r=>valid(r.padj));
  const axes=getRows('regulatory_axes');
  if(plan===1){
    if(comp.length){
      add('在 '+comp.length+' 类细胞中，'+hits.length+' 类的供者层面比例差异达到 BH 校正 P < 0.05。'+
        (!hits.length?'当前样本量下，组成差异的证据有限。':'建议检查各供者的变化方向。'),
        'Of '+comp.length+' tested cell populations, '+hits.length+' differed in relative abundance at BH-adjusted P < 0.05.');
    }else add('生物学重复不足，仅描述组成分布。','Cell composition was summarized descriptively because biological replication was insufficient.');
    add('共 '+tested.length+' / '+audits.length+' 类完成伪批量检验。'+audits.filter(r=>r.status!=='completed').slice(0,3).map(r=>r.cell_type+'（'+r.reference_n+' / '+r.test_n+' 名合格供者）未完成检验。').join(''),
      'Donor-level pseudobulk contrasts were estimable for '+tested.length+' of '+audits.length+' cell populations.');
  }
  if(plan===2&&beam.length){
    const members=unique(getRows('branch_overlap').map(x=>x.gene)).length;
    add(config.focus+' 中，BEAM 检出 '+beam.filter(hit).length+' / '+beam.length+' 个分支相关基因。'+(members?members+' 个同时归入共表达模块。':'')+'这些结果用于提出分支假设。',
      'In '+config.focus+', '+beam.filter(hit).length+' of '+beam.length+' ordering genes showed branch-dependent expression at BH-adjusted P < 0.05.'+
      (members?' Of these, '+members+' mapped to coexpression modules.':''));
  }
  if(plan===2&&getRows('module_preservation').length){
    const z=getRows('module_preservation').filter(r=>valid(r.Zsummary));
    const low=z.filter(r=>r.Zsummary<2).length;
    add(low?low+' / '+z.length+' 个有向模块比较的 Zsummary 低于 2，建议复核这些模块的枢纽。':z.length+' 项双向模块比较中，无一项 Zsummary 低于 2。当前阈值下未检出低保守模块。','In '+low+' of '+z.length+' directional comparisons, preservation Zsummary was below 2.');
  }
  if(plan===3){
    if(pool.length)add('伪批量核对覆盖 '+pool.length+' / '+candidates.length+' 条候选记录，其中 '+pool.filter(hit).length+' 条达到 BH 校正 P < 0.05。按基因、细胞类型和角色计数。','Pseudobulk tests covered '+pool.length+' of '+candidates.length+' candidate gene, population and role combinations. Of these, '+pool.filter(hit).length+' met BH-adjusted P < 0.05.');
    if(traits.some(r=>r.trait==='clinical')){
      const clinical=traits.filter(r=>r.trait==='clinical');
      add('临床性状关联中，'+clinical.filter(r=>r.selected_plan3==='TRUE').length+' / '+clinical.length+' 项满足 |r| > 0.5 且原始 P < 0.05。','Of '+clinical.length+' clinical associations, '+clinical.filter(r=>r.selected_plan3==='TRUE').length+' met the exploratory threshold of |r| > 0.5 and nominal P < 0.05.');
    }else add('未获得可检验的临床性状。当前结果仅支持同队列候选筛选。','No clinical trait was evaluable. The available evidence addresses within-cohort expression differences.');
  }
  if(plan!==2&&focus){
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
    add('一个分支缺少其中一组细胞，分支效应可能混入组别差异。','One branch lacked cells from one condition. Branch effects may therefore reflect differences between conditions.');
  const leading=getRows('module_GO').find(row=>row.network==='all'&&hit(row));
  if(leading){
    const members=getRows('hub_genes').filter(x=>x.network==='all'&&x.module===leading.module).slice(0,3).map(x=>x.gene);
    const group=groups.find(row=>row.module===leading.module);
    const direction=group?(+group.r>0?c.comparison:c.reference):'';
    add('在联合网络中，'+leading.module+' 模块富集于 '+leading.term+'。'+(members.length?'前排枢纽包括 '+members.join('、')+'。':'')+
      (direction?'该模块的特征值在 '+direction+' 组较高。':''),
      'In the pooled network, the '+leading.module+' module was enriched for '+leading.term+' (BH-adjusted P '+pval(leading.padj)+'). '+
      (members.length?'Leading module members included '+members.join(', ')+'. ':'')+(direction?'The module eigengene was higher in '+direction+'.':''));
  }
  if(!zh.length)add('请结合下方运行日志检查所选分析的前置条件。','The requested downstream analysis had no evaluable result.');
  const detail=[...en],cn=[...zh];
  if(plan!==1){
    cn.push('供者层面完成 '+tested.length+' / '+audits.length+' 类细胞的差异表达分析。');
    detail.push('Donor-level differential expression was assessed in '+tested.length+' of '+audits.length+' cell populations.');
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
  if(getRows('regulon_tests').length){
    const r=getRows('regulon_tests').filter(x=>valid(x.padj));
    cn.push(r.filter(hit).length+' / '+r.length+' 项调控子活性比较达到 BH 校正 P < 0.05。候选调控轴共 '+axes.length+' 条。');
    detail.push('Of '+r.length+' regulon activity contrasts, '+r.filter(hit).length+' met BH-adjusted P < 0.05. Integration identified '+axes.length+' candidate regulatory axes.');
  }
  return {zh,en,cn,detail};
}
function article(isZh){
  if(study.online)return onlineArticle(isZh);
  const {core:c,config,source}=study;
  const f=findings();
  const t=(a,b)=>isZh?a:b;
  const method=[
    ...(study.data.cellmarker_matches?.[0]?.library?[t('优先沿用作者标签，以 Enrichr CellMarker 2024 同组织标记集余弦匹配复核。','Author labels were retained and checked by cosine matching against tissue-specific Enrichr CellMarker 2024 signatures.')]:[]),
    t('按供者标识合并技术重复。分析纳入 '+fmt(c.cells)+' 个细胞、'+c.samples+' 个样本和 '+c.donors+' 名供者，其中 '+c.paired_donors+' 名供者有两组样本。',
      'The analysis included '+fmt(c.cells)+' cells from '+c.samples+' samples and '+c.donors+' donors. '+c.paired_donors+' donors contributed both conditions.'),
    t('保留检测基因数超过 '+c.min_genes_exclusive+' 且总计数为 '+c.min_counts+'–'+c.max_counts+' 的细胞。','Cells were required to express more than '+c.min_genes_exclusive+' genes and have '+c.min_counts+'–'+c.max_counts+' total counts.'),
    c.mito_available?t('线粒体比例须低于 '+c.max_mito_exclusive+'%。','Mitochondrial content had to be below '+c.max_mito_exclusive+'%.'):t('线粒体计数不可用，该项过滤跳过。','Mitochondrial counts were unavailable, precluding filtering on this measure.'),
    source.annotations?t('沿用 GEO 作者的单细胞判定与逐细胞注释。','We retained author-designated singlets and original per-cell annotations from GEO.'):
      t('细胞注释来源为 '+c.cell_type+'。','The cell annotation source was '+c.cell_type+'.'),
    c.doublets!=='none'&&c.doublets?t('按文库使用 '+c.doublets+' 去除双细胞。','Doublets were filtered by capture using '+c.doublets+'.'):'',
    c.ambient_correction==='SoupX'?t('使用 SoupX 校正环境 RNA。','SoupX was used for ambient RNA correction.'):'',
    getRows('annotation').some(r=>r.SingleR)?t('另以 SingleR 核对簇标签。','SingleR provided a cluster-level label check.'):''
  ];
  const stats=[
    t('采用 Scanpy '+c.software.scanpy+' 将每个细胞归一化至 10,000 个计数，取 log1p，使用 '+c.hvg+' 个高变基因和 '+c.pcs+' 个主成分。',
      'Scanpy '+c.software.scanpy+' normalized each cell to 10,000 counts before log1p transformation. We retained '+c.hvg+' highly variable genes and '+c.pcs+' principal components.'),
    c.harmonized!=='none'?t('用 Harmony 校正 '+c.harmonized+'，仅用于近邻与降维。','Harmony adjusted the embedding for '+c.harmonized+'.'):'',
    t('以近邻图构建 UMAP 及 Leiden 聚类（分辨率 '+c.resolution+'），使用 Wilcoxon 检验筛查簇标记。',
    'A neighborhood graph supported UMAP and Leiden clustering at resolution '+c.resolution+'. Wilcoxon tests identified cluster markers.'),
    t('每个供者、条件、细胞类型组合至少 '+c.min_cells+' 个细胞时聚合计数，使用 PyDESeq2 '+c.software.pydeseq2+' 的 Wald 检验，在每种细胞类型内进行 BH 校正。',
      'Counts were aggregated by donor, condition and cell type with a minimum of '+c.min_cells+' cells. PyDESeq2 '+c.software.pydeseq2+' Wald tests used BH correction within each cell population.'),
    c.paired_donors?t('用完整配对供者建模，校正供者固定效应。组成检验采用配对 Wilcoxon 检验。','Only complete pairs entered each contrast, with donor as a fixed effect. Composition tests used paired Wilcoxon signed ranks.'):
      t('组成比较采用供者层面的 Mann–Whitney 检验。','Mann–Whitney tests compared cell fractions across independent donors.'),
    t('组成比较按细胞类型整体进行 BH 校正。随机种子为 '+c.seed+'。','Composition tests used BH correction across cell types. The random seed was '+c.seed+'.')
  ];
  const downstream=[];
  const describe=(key,a,b)=>{if(getRows(key).length)downstream.push(t(a,b))};
  describe('trajectory','Monocle 2 以 DDRTree 构建所选细胞群轨迹。','Monocle 2 reconstructed the selected population with DDRTree.');
  describe('beam','BEAM 检验分支相关基因。','BEAM assessed branch-dependent expression.');
  describe('cytotrace','CytoTRACE 提供相对分化潜能评分。','CytoTRACE scored relative differentiation potential.');
  describe('module_GO','使用建网基因作为背景，在各模块和基因集库内对超几何检验进行 BH 校正。','One-sided hypergeometric tests used network genes as background and BH correction within each module and library.');
  describe('modules','hdWGCNA 在样本内构建元细胞（k = 25，最大共享 10），按模块成员度排序，使用供者层面的数据检验模块与性状关系。','hdWGCNA constructed within-sample metacells (k = 25, maximum overlap 10). Genes were ranked by module membership and trait associations were assessed at donor level.');
  if(plan===2)describe('module_preservation','分别构建两组有符号邻接网络。WGCNA 双向检验各置换 100 次，每模块与随机背景最多取 100 个基因，Zsummary < 2 提示低保守性。','WGCNA assessed preservation of signed adjacency in both directions using 100 permutations, with up to 100 genes per module and background set. Zsummary below 2 flagged weak preservation.');
  if(plan===3)describe('module_traits','按 |r| > 0.5 且原始 P < 0.05 进行探索性筛选，同时列出 BH 校正值。','Exploratory module selection required |r| > 0.5 and nominal P < 0.05. BH-adjusted values were reported alongside these tests.');
  if(plan!==1)describe('cellchat','CellChat 使用分泌信号数据库，每个供者、组别和细胞类型最多取 30 个细胞，组内置换 100 次。','CellChat evaluated secreted signaling using at most 30 cells per donor, condition and population with 100 within-condition permutations.');
  describe('gene_switches','在选定根至末端路径上，使用 GeneSwitches 估计基因表达状态的转折。','GeneSwitches estimated expression transitions along a selected root-to-tip path.');
  describe('infercnv_cells','根据用户给出的正常参考类型，用 inferCNV 估计染色体表达趋势。','inferCNV estimated chromosome-level expression trends relative to the designated reference populations.');
  describe('aucell','pySCENIC 按 100 次 GRNBoost2 中至少 80 次保留关联，应用 cisTarget 和 AUCell。','pySCENIC retained links in at least 80 of 100 GRNBoost2 runs before cisTarget pruning and AUCell scoring.');
  const limits=[t('同一队列的多项分析共享样本，结果需在独立队列复核。','These analyses share one cohort and require independent replication.')];
  if(source.annotations)limits.push(t('每组仅一个混合文库，组别与文库效应无法分离。','Each condition used a single pooled library, confounding condition with library.'));
  if(!getRows('aucell').length)limits.push(t('本次未获得调控子活性结果。','Regulon activity was unavailable in this run.'));
  if(plan!==2&&getRows('advanced_status').some(x=>x.step==='BEAM design'&&x.status==='warning'))limits.push(t('一个分支缺少其中一组细胞，分支效应可能混入组别差异。','Condition imbalance across branches limits interpretation of branch effects.'));
  const join=list=>list.filter(Boolean).join(isZh?'':' ');
  const deHits=getRows('de').filter(x=>x.cell_type===config.focus&&hit(x));
  const composition=getRows('composition_tests').filter(x=>valid(x.padj));
  const synthesis=[];
  if(deHits.length&&composition.length&&!composition.some(hit))synthesis.push(t(
    '组间差异主要体现在 '+config.focus+' 内部的表达状态。现有供者数仍可能不足以检出较小的细胞比例变化。',
    'The clearest differences involved expression within '+config.focus+'. The number of donors may limit detection of smaller shifts in population abundance.'));
  if(plan===2&&getRows('beam').some(hit))synthesis.push(t('分支基因和共表达模块提供候选状态程序，区分短期应答与谱系转换仍需纵向观测。',
    'Branch-associated genes and coexpression modules nominate state programs. Longitudinal observations would help distinguish a transient response from lineage progression.'));
  if(plan===3&&getRows('candidate_evidence').some(hit))synthesis.push(t('优先在独立样本中核对具有供者级表达支持的候选基因及其细胞来源。',
    'Candidates supported by donor-level expression warrant assessment in independent specimens of the corresponding cell population.'));
  const first=(isZh?f.zh:f.en);
  const summary=join([t('比较 '+c.comparison+' 与 '+c.reference+' 两组。','We compared '+c.comparison+' with '+c.reference+'.'),first[0],plan===1&&deHits.length?first[2]:first[1]]);
  const figures=study.figures.map((key,i)=>t('图 '+(i+1)+'　'+(figureNames[key]||key),'Figure '+(i+1)+'. '+(key==='marker_expression'&&getRows('lineage_panel').length?'PBMC lineage markers':plotNames[key]||key.replaceAll('_',' ')))+
    (key==='module_traits'?t('。星号表示 BH 校正 P < 0.05。','. Asterisks indicate BH-adjusted P < 0.05.'):
    key==='marker_expression'&&getRows('lineage_panel').length?t('。按 GEO 作者注释汇总两组细胞。标记依据两组内的表达特异性选取。点面积表示检出率，颜色为各基因均值与峰值之比。','. Both groups were pooled by author-assigned cell type. Markers were selected for consistent enrichment in both conditions. Area indicates detection rate and color indicates mean log-normalized expression relative to the peak for each gene.'):
    key==='marker_expression'?t('。点面积为检出率，颜色表示各基因均值相对其峰值的比例。','. Area indicates detection rate and color shows mean log-normalized expression scaled to the peak for each gene.'):
    key==='composition'?t('。每个堆叠柱代表一个样本。','. Each stacked bar represents one sample.'):
    key==='de'?t('。Higher 与 Lower 分别表示比较组上调与下调，BH 校正 P < 0.05。','. Higher and Lower denote higher and lower expression in the comparison group at BH-adjusted P < 0.05.'):''));
  return [[(config.name||'scRNA')+' · '+t(plans[plan],['','Cell states and composition','Regulatory programs and communication','Candidate markers and trait associations'][plan])],
    [t('摘要','Abstract'),summary],
    [t('方法','Methods'),join(method),join(stats),...(downstream.length?[join(downstream)]:[])],
    [t('结果','Results'),join((isZh?f.cn:f.detail).slice(0,3)),join((isZh?f.cn:f.detail).slice(3))].filter(Boolean),
    [t('讨论与局限','Interpretation and limitations'),join([...synthesis,...limits])],
    [t('图注','Figure Legends'),...figures],
    [t('数据与代码','Data and code'),...(source.doi?['GEO GSE96583, batch 2. Kang et al. doi:'+source.doi]:[]),'https://github.com/BOBOgdpu/bioinfo-workbench/tree/pages-v63/sc']];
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
      const name=kind==='zh'?figureNames[key]||key:key==='marker_expression'&&getRows('lineage_panel').length?'PBMC lineage markers':plotNames[key]||key.replaceAll('_',' ');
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
