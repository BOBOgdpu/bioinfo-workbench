'use strict';

// The caller assigns figure numbers and panel letters after pagination. Use the
// exported tests and plotting parameters, including the actual resampling scope.
function chineseLegend(key,caption,{rows=()=>[],settings={},ref,test,r={}}){
  if(gseaPlotIds.includes(key)){
    return state.advancedReports.gsea?.plots.find(plot=>plot.id===key)?.captionZh;
  }
  const profileKey=/^GSEA-(hallmark|kegg|reactome)-([123])$/.exec(key);
  if(profileKey){
    const [,lib,rank]=profileKey;
    const pathway=rows('GSEA-'+lib)[Number(rank)-1]?.pathway;
    if(pathway)return gseaCaption(lib,pathway,false,true);
  }
  const {cuts={},profile={},cohort=r.cohort||{}}=settings;
  const contrast=`${test}减去${ref}`;
  const boxKey='星号按 BH 校正后的 P 值标注（* P < 0.05，** P < 0.01，*** P < 0.001）。';
  const significance=threshold=>threshold==null?'':`星号表示 BH 校正后 P < ${threshold}。`;
  const testName=table=>{
    const method=rows(table)[0]?.test||caption;
    if(/Participant CR2/i.test(method))return '按受试者聚类的 CR2 稳健检验';
    if(/Paired t/i.test(method))return '配对 t 检验';
    if(/Wilcoxon/i.test(method))return 'Wilcoxon 秩和检验';
    return '组间检验';
  };
  switch(key){
    case 'Study-workflow': {
      const validation=rows('CV-metrics').length?'内部验证在每个训练折内重新筛选基因。':'';
      return '研究设计与候选基因筛选流程。基因数按映射后去重的基因符号统计。'+validation;
    }
    case 'volcano': {
      const labels=(settings.volcanoLabels||[]).map(item=>item.label).filter(Boolean);
      const marked=labels.length?`图中标注了 ${labels.join('、')}。`:'';
      return `${test}相对${ref}的差异表达火山图。虚线表示 |log₂FC| = ${settings.effect??r.effect} 和校正后 P = ${settings.alpha??r.alpha}。`+marked;
    }
    case 'pca': {
      const mode=settings.ellipse;
      const mean=mode==='mean'||(!mode&&/confidence region/.test(caption));
      const distribution=mode==='samples'||(!mode&&/distribution ellipse/.test(caption));
      const ellipse=mean?'椭圆表示组均值的 95% 置信域。':distribution?'椭圆表示正态假设下各组的 95% 样本分布范围。':'';
      const flags=r.pcaFlags?.some(Boolean)||rows('PCA-influence').some(x=>x.flag==='true')||/Outlined samples/.test(caption);
      return '样本主成分分析（PCA）。'+ellipse+(flags?'描边点表示 PC1 或 PC2 的组内稳健 Z 分数绝对值超过 3.5 的样本，主分析保留这些样本。':'');
    }
    case 'heat': {
      const range=settings.plots?.heat?.range??caption?.match(/±([\d.]+)/)?.[1];
      return '按显著性筛选的上调和下调特征表达热图。各行分别标准化，缺乏唯一基因符号的特征保留原始编号。'+(range?`色阶范围为 ±${range} 个标准差。`:'');
    }
    case 'DEG-bp':
    case 'DEG-kegg': {
      const library=key==='DEG-bp'?'GO 生物过程':'KEGG 通路';
      return `差异基因的 ${library}富集分析。点的大小表示重叠基因数，横坐标为 BH 校正后 P 值的负常用对数。`;
    }
    case 'GSEA-hallmark':
    case 'GSEA-kegg':
    case 'GSEA-reactome': {
      const library={'GSEA-hallmark':'MSigDB Hallmark','GSEA-kegg':'KEGG','GSEA-reactome':'Reactome'}[key];
      return `${library} 全基因排序富集分析。曲线表示累积富集分数，短线表示基因集成员在排序中的位置。各库分别进行 BH 校正。`;
    }
    case 'immune-differences':
      return `LM22 各类免疫细胞的平均相对比例差（${contrast}）。`+boxKey;
    case 'immune-boxes':
      return '按组间平均相对比例差的绝对值选出的前三类免疫细胞。散点代表单份样本，P 值在全部 22 类细胞中进行 BH 校正。';
    case 'immune-heat':
      return 'LM22 相对免疫细胞比例热图。每行对应一类细胞，颜色表示行内标准化后的相对比例。';
    case 'immune-all-boxes':
    case 'lm22All':
      return '22 类 LM22 免疫细胞的相对比例分布。Mφ 表示巨噬细胞，DCs 表示树突状细胞。箱内横线为中位数，箱体覆盖四分位距，箱须延伸至距箱体 1.5 倍四分位距以内的最远观测值，散点为超出范围的样本。采用'+testName('LM22-groups')+'，对 22 项双侧检验进行多重校正。'+boxKey;
    case 'estimate':
      return '基于表达谱的基质评分、免疫评分及 ESTIMATE 综合评分。采用'+testName('ESTIMATE-groups')+'比较两组，在三项评分间进行 BH 校正。';
    case 'immune-MCP':
    case 'immune-ssGSEA':
    case 'immune-xCell': {
      const metric={'immune-MCP':'MCP-counter 标志基因平均表达','immune-ssGSEA':'ssGSEA 免疫和基质细胞基因集评分','immune-xCell':'xCell 细胞类型富集评分及综合评分'}[key];
      return `${metric}的组间均值差（${contrast}），按 P 值排序。各方法分别校正。`+significance(cuts.immQ);
    }
    case 'WGCNA-power':
      return 'WGCNA 候选软阈值下的有符号无标度拓扑拟合指数和平均连接度。';
    case 'WGCNA-networkTree':
      return '基于拓扑重叠相异度的基因聚类树及合并后的模块归属。灰色表示未分配至模块的基因。';
    case 'WGCNA-networkHeat':
      return '各样本的模块特征向量热图。每行对应一个模块，颜色表示该模块内的标准化得分。';
    case 'WGCNA-networkTrait': {
      const row=rows('WGCNA-module-traits')[0];
      const pairs=Number(row?.paired_participants??cohort.paired);
      const comparison=row?.test==='Paired t'?'采用受试者内相关及配对 t 检验。':
        row?.test==='Participant CR2'?'主分析报告边际点二列相关系数，按受试者聚类计算 CR2 稳健标准误。'+
          (pairs>=2?`第二列展示 ${pairs} 对完整配对样本的敏感性分析，模块筛选依据主分析。`:''):
          '采用 Pearson 相关分析。';
      return '模块特征向量与二分类表型的相关性。'+comparison+'各分析分别对全部受检模块的双侧 P 值进行 BH 校正。';
    }
    case 'STRING-PPI': {
      if(/ranked by degree/.test(caption))return '按 STRING 完整网络中的节点度对蛋白质排序。';
      const count=rows('topology-rankings').length;
      const subset=count?`按节点度从 ${count} 个有连边的蛋白质中选取前 ${Math.min(20,count)} 个，`:'';
      return 'STRING 蛋白质功能关联网络。'+subset+'仅展示入图节点之间的连边。节点颜色越深，表示该蛋白质在完整网络中的节点度越高。';
    }
    case 'Hub-UpSet': {
      const algorithms=['Degree','MCC','MNC','EPC','Betweenness','Closeness'].slice(0,settings.algorithms);
      const count=rows('topology-intersection').length;
      const overlap=count?`所有名单的严格交集包含 ${count} 个基因。`:'所有名单的严格交集为空。';
      return `${algorithms.length} 种网络拓扑中心性指标（${algorithms.join('、')}）各自前 ${cuts.top} 名的 UpSet 图。每列代表一种互斥的入选组合，柱高表示基因数。`+overlap;
    }
    case 'Hub-expression': {
      const genes=rows('Hub-expression').map(x=>x.gene);
      return '全队列中枢纽基因'+(genes.length?`（${genes.join('、')}）`:'')+'的表达分布。基因筛选和组间检验使用同一队列。星号依据原差异分析中对全部受检特征校正的 P 值。';
    }
    case 'bootstrap': {
      const repeats=rows('bootstrap-stability')[0]?.replicates??cuts.boot;
      return `固定枢纽基因后，两组表达均值差及 ${repeats} 次分层重抽样的 95% 百分位区间。彩色区间未跨越零点。百分比表示效应方向与原结果一致且绝对均值差达到阈值的重抽样比例。`;
    }
    case 'bootstrap-full': {
      const draws=rows('full-bootstrap-selection')[0]?.completed_replicates;
      return '在每轮重抽样中重新进行差异表达、WGCNA、STRING 和拓扑筛选后，各基因进入最终名单的频率。分母为'+(draws?`成功完成的 ${draws} 轮`:'成功完成的轮数')+'，包括最终名单为空的轮次。';
    }
    case 'GSVA-phenotype':
      return `原始两组之间的 GSVA 通路评分均值差（${contrast}）。排序依据为${testName('GSVA-phenotype')}所得的 P 值。`+significance(cuts.gsvaQ);
    case 'GSVA-permutation':
    case 'GSVA-case': {
      const within=key==='GSVA-case';
      const n=rows(key)[0]?.n??(within?cohort.comparisonN:cohort.n);
      const scope=within?`仅纳入${test}样本`:'纳入全队列';
      return `${scope}（n = ${n}），按各枢纽基因的表达中位数分组。图示高表达组减低表达组的 GSVA 评分差，剔除含分组基因的通路。同一基因下按置换 P 值升序排列，并列时优先展示绝对差值较大的通路。`+significance(cuts.gsvaQ);
    }
    case 'CV-weights':
      return '各训练折的标准化岭回归系数及基因入选次数。系数正负表示模型中的关联方向，单个系数的大小无法量化该基因对 AUC 的贡献。';
    case 'CV-PR':
      return '合并首轮交叉验证的折外预测后绘制的精确率–召回率曲线，以平均精确率概括曲线表现。';
    case 'CV-ROC':
      return '合并首轮交叉验证的折外预测后绘制的受试者工作特征（ROC）曲线。对角线代表随机判别。';
    case 'CV-calibration': {
      const bins=rows('CV-calibration');
      const sizes=bins.length?`5 个等宽区间中有 ${bins.length} 个包含样本，按预测概率升序排列，各区间的样本数为 ${bins.map(x=>x.n).join('、')}。`:'';
      return `折外预测的校准曲线。横坐标为区间内平均预测概率，纵坐标为${test}的实际样本占比。`+sizes;
    }
    case 'CV-DCA':
      return '基于折外预测的探索性决策曲线。比较模型、全部干预和均不干预在阈值概率 0.05 至 0.95 内的净获益。';
    case 'TRRUST-network': {
      const links=rows('TRRUST-directed-links');
      const unresolved=links.filter(x=>x.display_mode==='direction unannotated').length;
      const note=links.length?`全部 ${links.length} 对注释中有 ${unresolved} 对方向未定。`:'';
      return '基于 TRRUST 注释的转录因子与枢纽基因调控假设。箭头表示激活，平头线表示抑制，灰色虚线表示方向未定。靶基因圆点的颜色表示'+test+'相对'+ref+'的表达变化方向。'+note+'这些计算预测无法证实队列内的直接调控。';
    }
    case 'immune-correlations': {
      const pairs=rows('immune-associations');
      const first=pairs[0];
      const variable={'Affymetrix ESTIMATE purity':'ESTIMATE 推算的肿瘤纯度','ESTIMATE admixture proxy':'反映细胞混合程度的 ESTIMATE 综合评分','group indicator':'组别'}[first?.covariate];
      const scope=variable?`在 ${first.n} 份样本中校正${variable}。`:'';
      const eligible=pairs.some(x=>String(x.pass).toLowerCase()==='true');
      const stars=eligible?`星号标记同时满足 |ρ| > ${cuts.rho} 和 BH 校正 P < ${cuts.immP} 的偏相关。`:'本次分析中未检出同时满足效应量与显著性阈值的组合。';
      return '枢纽基因表达与 LM22 细胞相对比例的偏 Spearman 相关。'+scope+stars;
    }
    case 'TF-activity':
    case 'CollecTRI-activity': {
      const library=key==='TF-activity'?'DoRothEA A/B':'CollecTRI';
      return `基于 ${library} 有方向注释的靶基因表达推算全局转录因子活性。图示组间评分差（${contrast}），按 P 值排序。`+significance(cuts.tfQ);
    }
    case 'DGIdb':
      return 'DGIdb 中与各枢纽基因存在互作记录的药物数，按药物名称去重。这些记录仅用于提出药物研究假设。';
    case 'TIDE':
      return `肿瘤样本的 TIDE 免疫逃逸预测评分。颜色表示按细胞毒性 T 淋巴细胞标志基因划分的类别，虚线对应阈值 ${cuts.tideCut}。`;
    case 'CMap':
      return `按有符号余弦相似度升序排列的 LINCS L1000 化合物。负分表示表达变化与查询特征方向相反。星号表示分数为负且联合检验的 BH 校正 P < ${cuts.cmapQ}。`;
    case 'ceRNA':
      return '预测的竞争性内源 RNA 网络。连线表示数据库共同支持的 lncRNA–miRNA 或 miRNA–枢纽基因关联，最多展示 12 条候选路径。';
    case 'CCP': {
      const scope=profile.extras?.clusterScope==='case'?test:'全队列';
      return `${scope}样本的共识聚类矩阵。行列按聚类树排序，颜色越深表示两个样本在重抽样时越常归入同一簇，色条表示探索性亚型。`;
    }
    case 'CCP-metrics': {
      const selected=rows('CCP-metrics').find(row=>row.selected==='TRUE');
      return '不同聚类数下的平均轮廓系数和模糊聚类比例（PAC）。若任一簇少于 3 个样本，则省略轮廓系数。阴影标出所选聚类数'+(selected?`（k = ${selected.k}）`:'')+'。';
    }
    case 'Focused-phenotype': {
      const signature=rows('Focused-phenotype-test')[0]?.signature||profile.extras?.signature;
      return '两组样本中预设的 Hallmark 基因集'+(signature?`（${signature}）`:'')+'的 GSVA 评分分布。散点代表单份样本。';
    }
    default:
      return null;
  }
}
