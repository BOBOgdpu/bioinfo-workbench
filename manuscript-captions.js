'use strict';

// Keep captions aligned with the actual sheets, including panels on continuation pages.
function compactLegends(section,c){
  if(!c.plan||!c.figures?.length)return section;
  const pages=figurePages(c.figures);
  if(pages.length!==section.length-1)return section;
  const {zh,say,rows,settings,r={},cohort}=c;
  const {cuts={},algorithms}=settings;
  const contrast=say('比较组减参照组','comparison minus reference');
  const adjusted=say('BH 校正 P','BH-adjusted P');
  const stars=adjusted+' (* < 0.05, ** < 0.01, *** < 0.001)';
  const stop=say('。','. ');
  const method=table=>{
    const type=(table==='LM22-groups'?c.lm:rows(table))?.[0]?.test||'';
    if(/Participant CR2/i.test(type))return say('按受试者聚类的 CR2 检验','participant-clustered CR2 tests');
    if(/Paired t/i.test(type))return say('配对 t 检验','paired t-tests');
    if(/Wilcoxon/i.test(type))return say('Wilcoxon 秩和检验','Wilcoxon rank-sum tests');
    return type||say('组间检验','group comparison');
  };
  const scoreTest=(table,limit)=>method(table)+', * '+adjusted+' < '+limit;
  const n=cohort.n;
  function panel(key,legend,notes){
    switch(key){
      case 'Study-workflow':
        return say('研究设计与候选基因筛选流程，按唯一基因符号计数','Study design and candidate selection by unique gene symbol');
      case 'volcano':
        return say('差异表达火山图，虚线标示','Volcano plot with dashed cutoffs at')+' |log₂FC| = '+(settings.effect??r.effect)+say(' 和 ',' and ')+adjusted+' = '+(settings.alpha??r.alpha);
      case 'pca': {
        const ellipse=settings.ellipse==='mean'?say('，椭圆为组均值的 95% 置信域',', with 95% confidence regions for group means'):
          settings.ellipse==='samples'?say('，椭圆为组内 95% 样本分布范围',', with 95% sample distribution ellipses'):'';
        const flags=r.pcaFlags?.some(Boolean)||rows('PCA-influence').some(x=>x.flag==='true')||/Outlined samples/.test(legend);
        return say('样本主成分分析','Sample PCA')+ellipse+(flags?stop+say('描边点为 PC1 或 PC2 组内稳健 |Z| > 3.5 的样本，主分析保留','Outlines mark retained samples with within-group robust |Z| > 3.5 on PC1 or PC2'):'');
      }
      case 'heat':
        return say('显著上调与下调特征的逐行标准化表达，无法唯一映射时保留特征编号','Row-standardized expression of leading up- and downregulated features, with IDs retained for ambiguous mappings');
      case 'immune-differences':
        return say('LM22 平均相对比例差，','Mean differences in LM22 fractions, ')+contrast;
      case 'immune-boxes':
        return say('绝对均值差最大的三类细胞，散点代表样本','Boxplots for the three largest absolute differences, with individual samples overlaid');
      case 'immune-all-boxes':
        return say('22 类 LM22 细胞的相对比例。Mφ 为巨噬细胞，DCs 为树突状细胞。箱体表示四分位距，横线为中位数，须线延伸至 1.5 倍四分位距内的最远观测值','LM22 fractions for all 22 cell types (Mφ, macrophages, and DCs, dendritic cells). Boxes show medians and interquartile ranges (IQR), with whiskers extending to the last observations within 1.5 IQR');
      case 'estimate':
        return say('基质、免疫和 ESTIMATE 综合评分，三项分别检验后统一进行 BH 校正','Stromal, immune and combined ESTIMATE scores with BH correction across scores')+' ('+method('ESTIMATE-groups')+')';
      case 'immune-heat':
        return say('逐细胞类型标准化的 LM22 相对比例','LM22 fractions standardized within each cell type');
      case 'immune-MCP':
      case 'immune-ssGSEA':
      case 'immune-xCell': {
        const source=key.slice(7);
        return (source==='MCP'?'MCP-counter':source)+say(' 评分均值差，',' mean score differences, ')+contrast+' ('+scoreTest(source+'-groups',cuts.immQ)+')';
      }
      case 'WGCNA-power':
        return say('不同软阈值下的有符号无标度拟合指数和平均连接度','Signed scale-free fit and mean connectivity by soft power');
      case 'WGCNA-networkTree':
        return say('按拓扑重叠相异度聚类的基因树及合并后的模块颜色，灰色为未分配基因','Gene dendrogram based on topological overlap dissimilarity, with merged module colors and unassigned genes in gray');
      case 'WGCNA-networkHeat':
        return say('逐模块标准化的样本特征向量得分','Module eigengene scores standardized across samples');
      case 'WGCNA-networkTrait': {
        const table='WGCNA-module-traits';
        const row=rows(table)[0]||{};
        const pairs=Number(row.paired_participants??cohort.paired);
        const paired=row.test==='Participant CR2'&&pairs>=2?say('，另示 '+pairs+' 对样本的配对分析',', with a sensitivity analysis of '+pairs+' pairs'):'';
        const test=/Participant CR2|Paired t/.test(row.test)?method(table):say('Pearson 相关检验','Pearson correlation tests');
        return say('模块特征向量与组别的相关性，','Module eigengene correlations with group, ')+test+paired+stop+say('各分析分别跨模块进行双侧检验及 BH 校正','Two-sided tests with BH correction across modules per analysis');
      }
      case 'STRING-PPI':
        if(/ranked by degree/.test(legend))return say('按完整 STRING 网络节点度排序的蛋白质','Proteins ranked by degree in the full STRING network');
        return say('STRING 关联网络（评分 ≥ '+cuts.score+'），颜色深浅表示完整网络中的节点度，仅示入图节点间连边','STRING network (score ≥ '+cuts.score+') showing links between displayed proteins, with nodes shaded by full-network degree');
      case 'Hub-UpSet': {
        const methods=['Degree','MCC','MNC','EPC','Betweenness','Closeness'].slice(0,algorithms).join(say('、',', '));
        const count={2:'two',3:'three',6:'six'}[algorithms]??algorithms;
        return say(algorithms+' 种拓扑中心性算法（'+methods+'）各前 '+cuts.top+' 名的互斥交集，红色标示严格交集',
          'Exclusive UpSet overlaps among the top '+cuts.top+' genes from '+count+' topological centrality algorithms ('+methods+'), with the strict intersection in red');
      }
      case 'Hub-expression':
        return say('枢纽基因表达箱线图，原始差异分析全部特征的','Hub expression boxplots with original feature-wide ')+stars;
      case 'CV-weights':
        return say('各训练折的标准化岭回归系数及基因入选次数','Standardized ridge coefficients and selection counts across training folds');
      case 'CV-PR':
        return say('精确率–召回率曲线及平均精确率','Precision–recall curve and average precision');
      case 'CV-ROC':
        return say('ROC 曲线，对角线表示随机判别','ROC curve with chance diagonal');
      case 'CV-calibration':
        return say('按五个等宽区间比较平均预测概率与实际比较组占比','Mean predicted probability versus observed proportion in five equal-width bins');
      case 'CV-DCA':
        return say('决策曲线比较模型、全部干预和均不干预的净获益','Decision curves comparing net benefit of the model, treat-all and treat-none strategies');
      case 'TRRUST-network':
        return say('TRRUST 注释的调控关系计算预测。箭头表示激活，平头线表示抑制，灰色虚线表示方向未定。靶基因圆点颜色表示组间表达变化方向',
          'Computational predictions from TRRUST. Arrows indicate activation and bars indicate repression. Dashed gray lines denote interactions with direction unannotated. Target dots encode the direction of differential expression');
      case 'immune-correlations': {
        const row=rows('immune-associations')[0]||{};
        const covariate=zh?({'Affymetrix ESTIMATE purity':'ESTIMATE 肿瘤纯度','ESTIMATE admixture proxy':'ESTIMATE 细胞混合评分','group indicator':'组别'}[row.covariate]||row.covariate):row.covariate;
        return say('枢纽基因与 LM22 相对比例的偏 Spearman 相关，校正','Partial Spearman correlations of hubs with LM22 fractions adjusted for ')+covariate+' (n = '+row.n+')'+stop+'* |ρ| > '+cuts.rho+say(' 且 ',' and ')+adjusted+' < '+cuts.immP;
      }
      case 'TF-activity':
      case 'CollecTRI-activity':
        return (key==='TF-activity'?'DoRothEA A/B':'CollecTRI')+say(' 推断的全局转录因子活性差，',' inferred global TF activity differences, ')+contrast+' ('+scoreTest(key,cuts.tfQ)+')';
      case 'DEG-bp':
      case 'DEG-kegg':
        notes.add(say('富集点大小表示重叠基因数，横轴为 −log₁₀（BH 校正 P）','Enrichment dot size encodes overlap and the x-axis shows −log₁₀(BH-adjusted P)'));
        return (key==='DEG-bp'?'GO BP':'KEGG')+say(' 差异基因超几何富集检验',' overrepresentation by hypergeometric test');
      case 'GSEA-hallmark':
      case 'GSEA-kegg':
      case 'GSEA-reactome':
        notes.add(say('GSEA 曲线表示累积富集分数，短线标示成员位置，各库分别进行 BH 校正','GSEA curves show running enrichment scores, ticks mark gene hits and BH correction is library-specific'));
        return {'GSEA-hallmark':'Hallmark','GSEA-kegg':'KEGG','GSEA-reactome':'Reactome'}[key]+' GSEA';
      case 'GSVA-phenotype':
        return say('GSVA 评分均值差，','Mean GSVA differences, ')+contrast+' ('+scoreTest(key,cuts.gsvaQ)+')';
      case 'GSVA-permutation':
      case 'GSVA-case': {
        const within=key==='GSVA-case';
        const size=rows(key)[0]?.n??(within?cohort.comparisonN:n);
        notes.add(say('按枢纽基因表达中位数分组，剔除含分组基因的通路，置换 '+cuts.permutations+' 次','Median splits exclude pathways containing the splitting hub, with '+cuts.permutations+' permutations')+', * '+adjusted+' < '+cuts.gsvaQ);
        return (within?say('比较组内','Comparison group'):say('全队列','Full cohort'))+say(' GSVA 高表达组减低表达组',' GSVA scores, high minus low hub expression')+(within||+size!==+n?' (n = '+size+')':'');
      }
      case 'bootstrap':
        return say('固定枢纽基因的表达均值差和 95% 百分位区间，百分比为方向一致且达到效应阈值的比例','Mean expression differences for fixed hubs with 95% percentile intervals and percentages meeting both direction and effect criteria')+' ('+(rows('bootstrap-stability')[0]?.replicates??cuts.boot)+say(' 次分层重抽样',' stratified resamples')+')';
      case 'bootstrap-full':
        return say('差异分析、WGCNA、STRING 和拓扑筛选全部重跑后的入选频率，分母为成功重抽样次数','Selection frequencies across completed bootstrap runs repeating differential expression, WGCNA, STRING and centrality screening');
      case 'DGIdb':
        return say('按药物名去重的各枢纽基因 DGIdb 互作药物数','Distinct drug names per hub in DGIdb interaction records');
      case 'TIDE':
        return say('TIDE 预测免疫逃逸评分，颜色表示细胞毒性 T 细胞标志物分组，虚线阈值为 ','Predicted immune escape scores by TIDE, colored by cytotoxic T-cell marker group, with a dashed threshold at ')+cuts.tideCut+' (n = '+rows('TIDE-scores').length+')';
      case 'CMap':
        return say('LINCS L1000 有符号余弦相似度，星号标示负分且','LINCS L1000 signed cosine similarity. Asterisks mark negative scores with ')+adjusted+' < '+cuts.cmapQ;
      case 'ceRNA':
        return say('数据库共同支持的 lncRNA–miRNA–枢纽基因预测网络','Predicted lncRNA–miRNA–hub links supported by multiple databases');
      case 'CCP':
        return say('按树状图排序的共识矩阵，颜色越深表示重抽样中共同聚类越频繁','Dendrogram-ordered consensus matrix, with darker colors indicating more frequent co-clustering')+' (n = '+rows('CCP-samples').length+')';
      case 'CCP-metrics':
        return say('平均轮廓系数和模糊聚类比例（PAC），阴影标示所选簇数，任一簇少于 3 例时省略轮廓系数','Mean silhouette and proportion of ambiguous clustering (PAC), with selected k shaded. Silhouettes omitted for clusters below three samples');
      case 'Focused-phenotype':
        return (rows('Focused-phenotype-test')[0]?.signature||settings.profile?.extras?.signature||'Hallmark')+say(' 的 GSVA 评分，每点代表一个样本',' GSVA scores by group, one point per sample')+' ('+method('Focused-phenotype-test')+'), '+stars;
      default:
        return '';
    }
  }
  const captions=pages.map(({label,panels,offset},index)=>{
    const notes=new Set();
    const keys=panels.map(p=>p.key);
    const bits=panels.map(({key,legend},i)=>{
      const text=panel(key,legend,notes);
      if(!text)return '';
      const letter=panels.length>1||offset?figurePanelLetter(offset+i):'';
      return (letter?say('（'+letter+'）','('+letter+') '):'')+text;
    });
    // Unknown future panels keep their original, localized caption.
    if(bits.includes(''))return section[index+1];
    if(keys.some(key=>/^immune-(differences|boxes|all-boxes)$/.test(key))){
      notes.add(say('LM22 采用','LM22 fractions were compared using ')+method('LM22-groups')+say('，22 类细胞分别检验后统一校正',' with BH correction across 22 cell types'));
    }
    if(keys.some(key=>/^immune-(differences|boxes|all-boxes)$/.test(key)||key==='estimate'))notes.add(stars);
    if(keys.some(key=>/^CV-(PR|ROC|calibration|DCA)$/.test(key))){
      notes.add(say('各曲线均使用首轮交叉验证合并的折外预测','Curves use pooled out-of-fold predictions from the first cross-validation run'));
    }
    const samplePanel=keys.some(key=>!['TRRUST-network','immune-correlations','DGIdb','TIDE','ceRNA','CMap','CCP','CCP-metrics','GSVA-case'].includes(key));
    const size=samplePanel&&n?' (n = '+n+')':'';
    const prefix=zh?chinesePageLabel(label)+size+'　':label+size+'. ';
    return (prefix+[...bits,...notes].join(stop)+stop).trim();
  });
  return [section[0],...captions];
}
