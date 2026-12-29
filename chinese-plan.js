'use strict';

// Build the narrative from the same exported records as the result tables. Empty
// tests, unavailable steps and completed tests with no hits have distinct meanings.
function chinesePlan({rows,settings,ref,test,cite}) {
  const {cuts,profile,cohort,algorithms,protocol}=settings;
  const methods=[],results=[],discussion=[],supplement=[];
  const design=[],findings=[];
  const audit=rows('research-step-audit');
  const complete=name=>audit.some(row=>row.step===name&&row.status==='completed');
  const finite=x=>x!==''&&x!=null&&Number.isFinite(Number(x));
  const fmt=(x,n=3)=>finite(x)?Number(x).toFixed(n):'未估计';
  const pct=x=>Number(x)>0&&Number(x)<.0005?'< 0.05%':fmt(Number(x)*100,1)+'%';
  const probability=x=>!finite(x)?'未估计':Number(x)===0?'< 1e-16':
    '= '+(Number(x)<.001?Number(x).toExponential(2):String(Number(Number(x).toPrecision(3))));
  const yes=x=>String(x).toLowerCase()==='true';
  const passes=(x,cut)=>finite(x)&&Number(x)<cut;
  const hits=(table,cut,column='padj')=>table.filter(row=>passes(row[column],cut)).length;
  const countDistinct=(table,column)=>new Set(table.map(row=>row[column]).filter(Boolean)).size;
  const heading=title=>({heading:title});
  const hubs=rows('final-hub').map(row=>row.gene);
  const clustered=cohort.repeated>0;
  const pairedOnly=clustered&&cohort.paired===cohort.referenceN&&cohort.paired===cohort.comparisonN;
  const lm=rows('LM22-groups');
  const modules=rows('WGCNA-module-traits');
  const diagnostic=rows('WGCNA-diagnostics')[0];
  const clinicalTest=lm[0]?.test||modules[0]?.test;

  // Family-specific corrections are kept separate from the DEG threshold.
  const ora=[['GO 生物过程','bp','go'],['KEGG','kegg','kegg']]
    .map(([name,id,key])=>({name,key,table:rows('DEG-'+id)})).filter(lib=>lib.table.length);
  const gsea=[['Hallmark','hallmark'],['KEGG','kegg'],['Reactome','reactome']]
    .map(([name,id])=>({name,key:id==='reactome'?'enrichr':id,table:rows('GSEA-'+id)})).filter(lib=>lib.table.length);
  const groups=rows('GSVA-phenotype');
  const splits=rows('GSVA-permutation');
  if(ora.length||gsea.length||groups.length) {
    methods.push(heading('通路富集与功能评分'));
    results.push(heading('差异表达的功能背景'));
    design.push('分析功能富集');
    const enrichment=[];
    if(ora.length) {
      enrichment.push('以可唯一映射的实测基因为背景，对差异基因进行单侧超几何检验'+cite('enrichr',...ora.map(lib=>lib.key))+'。');
      const observed=ora.map(({name,table})=>{
        const top=table.find(x=>passes(x.padj,cuts.oraQ));
        return name+(name==='KEGG'?' ':'')+'中达到阈值的条目为 '+hits(table,cuts.oraQ)+'/'+table.length+
          (top?'，其中 '+top.term+' 涉及 '+top.overlap+' 个差异基因（校正 P '+probability(top.padj)+'）':'');
      });
      results.push(observed.join('。')+'。');
    }
    if(gsea.length) {
      enrichment.push('为考察阈值以外的协同变化，按表达变化方向赋予 −log₁₀ P 正负号，对全基因排序后进行 GSEA'+cite('gsea',...gsea.map(lib=>lib.key))+'。纳入含 15–500 个实测基因的集合，每种规模抽取 999 个随机集合，按富集方向分别标准化。');
      const counts=gsea.map(({name,table})=>name+' '+hits(table,cuts.gseaQ,'BH_FDR')+'/'+table.length);
      const lead=gsea.map(lib=>lib.table.find(x=>passes(x.BH_FDR,cuts.gseaQ))).find(Boolean);
      results.push('GSEA 达到校正阈值的基因集数与检验总数分别为 '+counts.join('、')+'。'+
        (lead?'其中 '+lead.pathway+' 在'+(+lead.NES>0?test:ref)+'一端富集（NES = '+fmt(lead.NES)+'，校正 P '+probability(lead.BH_FDR)+'）。':''));
    }
    const cutoffs=[ora.length?'过度富集 '+cuts.oraQ:'',gsea.length?'GSEA '+cuts.gseaQ:''].filter(Boolean);
    if(cutoffs.length)methods.push(enrichment.join('')+'各基因集库分别采用 BH 校正，以校正 P 小于相应阈值为显著（'+cutoffs.join('，')+'）。');
    if(groups.length) {
      const first=groups[0];
      methods.push('以经验分布函数计算 GSVA 评分（τ = 1），通路需包含 10–500 个有表达变异的基因。按原始分组比较样本评分，在全部通路中进行 BH 校正'+cite('gsva')+'。');
      results.push('原始分组间共有 '+hits(groups,cuts.gsvaQ)+'/'+groups.length+' 条通路的 GSVA 评分存在差异（校正 P < '+cuts.gsvaQ+'）。原始 P 值最小的通路为 '+first.pathway+'，组间均值差为 '+fmt(first.difference)+'（校正 P '+probability(first.padj)+'）。');
    }
  }
  if(audit.some(x=>x.step==='GO / KEGG'&&x.status==='empty'))results.push('实测基因背景不足，未开展 GO 和 KEGG 过度富集检验。');

  const estimate=rows('ESTIMATE-groups');
  const mcp=rows('MCP-groups'),ss=rows('ssGSEA-groups'),xcell=rows('xCell-groups');
  if(lm.length||estimate.length||mcp.length||xcell.length) {
    methods.push(heading('免疫与基质组成'));
    results.push(heading('微环境差异'));
  }
  if(clinicalTest||estimate.length||groups.length||mcp.length||xcell.length) {
    const paired=clinicalTest==='Paired t'||(!clinicalTest&&pairedOnly);
    if(clustered) {
      const inference=paired?'在个体内计算组间差值并用双侧配对 t 检验评估，相关分析采用个体内中心化值。':
        '主分析同时纳入配对和非配对受试者，按个体聚类计算 CR2 稳健标准误，并采用 Satterthwaite 自由度'+cite('cr2')+'。'+
        (cohort.paired>=2?'另对完整配对进行双侧配对 t 检验，单独校正其 P 值。':'');
      methods.push('比较样本评分、相对比例或模块特征值时，先在每位受试者的各组内取重复样本均值。'+inference+'各类检验分别进行 BH 校正。');
    }else{
      methods.push('样本评分和相对比例的组间比较采用双侧 Wilcoxon 秩和检验。各类检验分别进行 BH 校正。');
    }
  }
  if(lm.length) {
    design.push('估算 LM22 免疫细胞组成');
    const scale=settings.method!=='limma'?'原始计数':({log1:'2ˣ − 1 反变换值',log:'2ˣ 反变换值',linear:'线性表达量'})[profile.scale]||'线性表达量';
    methods.push('按 CIBERSORT 的思路，使用 '+(pythonPlan()?'scikit-learn':'e1071')+' 线性 ν-SVR 和 LM22 特征矩阵估计相对组成'+cite('cibersort')+'。输入为 '+scale+'，同一标记基因的多个特征先取均值。比较 ν 为 0.25、0.50、0.75 时的拟合，将负权重置零并归一化后，保留均方根误差最小者。未使用分位数归一化或原始 CIBERSORT 置换检验。');
    const count='LM22 的 '+lm.length+' 类细胞中有 '+hits(lm,cuts.immQ)+' 类相对比例存在组间差异（校正 P < '+cuts.immQ+'）。';
    const paired=lm[0].test==='Participant CR2'&&lm.some(x=>finite(x.pair_BH))?
      '限于 '+lm[0].paired_participants+' 对样本时，有 '+hits(lm,cuts.immQ,'pair_BH')+' 类通过相同阈值。':'';
    findings.push(count);
    const top=lm[0];
    results.push(count+paired+'原始 P 值最小的是 '+top.cell.replaceAll('.',' ')+'，在'+ref+'和'+test+'中的平均比例分别为 '+pct(top.reference)+' 和 '+pct(top.comparison)+'（校正 P '+probability(top.padj)+'）。');
    discussion.push('LM22 估计的是免疫组分内部的相对比例，单一组分的变化也会影响其他组分的估计。组织中各类细胞的绝对丰度仍需独立测量。');
  }
  if(estimate.length) {
    methods.push('根据 ESTIMATE 基因集计算基质、免疫和综合评分，样本内加权秩积分指数为 0.25，在三项评分间校正 P 值'+cite('estimate')+'。');
    const names={Stromal:'基质',Immune:'免疫',ESTIMATE:'综合'};
    results.push('ESTIMATE 各项评分的均值差（'+test+'减'+ref+'）分别为'+estimate.map(x=>(names[x.score]||x.score)+' '+fmt(+x.mean_comparison- +x.mean_reference,1)+'（校正 P '+probability(x.padj)+'）').join('、')+'。');
  }
  if(mcp.length||xcell.length) {
    const text=[];
    if(mcp.length)text.push('对覆盖率至少为 20% 且实测标记不少于 5 个的 MCP-counter 基因集，分别计算标记表达均值和 ssGSEA 评分（加权指数 0.25）'+cite('immune','gsva')+'。');
    if(xcell.length)text.push('根据 xCell 参考基因集计算富集分数，按平台校准并补偿信号溢出（α = 0.5）'+cite('xcell')+'。该实现未经原 R 包的数值一致性验证。');
    methods.push(text.join(''));
    const scores=[['MCP-counter',mcp],['ssGSEA',ss],['xCell',xcell]].filter(([,table])=>table.length);
    results.push('在校正 P < '+cuts.immQ+' 的标准下，各方法检出差异的评分数与总评分数分别为 '+scores.map(([name,table])=>name+' '+hits(table,cuts.immQ,'BH')+'/'+table.length).join('、')+'。这些评分来自同一表达矩阵，反映相对富集程度。');
  }

  if(diagnostic) {
    const d=diagnostic;
    design.push('识别正相关共表达模块');
    methods.push(heading('共表达网络与枢纽基因筛选'));
    results.push(heading('从共表达模块到候选基因'));
    methods.push('选取方差居前的 '+d.variable_genes+' 个基因构建有符号加权共表达网络（WGCNA）'+cite('wgcna','dynamicTree')+'。要求双对数拟合斜率为负且 R² ≥ '+cuts.fit+'，以 1 减去有符号拓扑重叠度作为基因间的相异度，进行平均连接聚类。'+(pythonPlan()?'在 SciPy 聚类树上进行自适应剪枝':'动态剪枝参数 deepSplit 为 '+d.deepSplit)+'，最小模块含 '+d.minModuleSize+' 个基因，模块合并高度为 '+d.mergeCutHeight+'。');
    if(modules.length) {
      methods.push('以'+test+'为 1、'+ref+'为 0，从双侧原始 P < '+cuts.moduleP+' 的模块中选择与组别正相关最强者，同时报告跨模块 BH 校正结果。将模块成员度 |MM| > '+cuts.mm+' 且基因显著性 |GS| > '+cuts.gs+' 的基因与差异基因取交集。通路和免疫结果仅用于解释生物学背景。');
      const selected=modules.find(x=>yes(x.selected));
      let summary='软阈值 β 为 '+d.power+'（R² = '+fmt(d.signed_R2)+'），共识别 '+d.modules+' 个模块。';
      if(selected) {
        const x=selected;
        summary+=x.module+' 与分组呈正相关（r = '+fmt(x.r)+'，P '+probability(x.p)+'，校正 P '+probability(x.padj)+'）。该模块含 '+d.target_size+' 个基因，'+d.passing_MM_GS+' 个达到 MM 和 GS 阈值，其中 '+d.DEG_overlap+' 个属于差异基因。';
        if(x.test==='Participant CR2'&&finite(x.pair_r))summary+='限于 '+x.paired_participants+' 对样本时，个体内相关系数为 '+fmt(x.pair_r)+'（校正 P '+probability(x.pair_BH)+'）。';
        const sensitivity=rows('WGCNA-influence')[0];
        if(sensitivity&&finite(sensitivity.fixed_ME_r))summary+='剔除 PCA 标记样本后，沿用原模块定义得到 r = '+fmt(sensitivity.fixed_ME_r)+'（n = '+sensitivity.retained_n+'）。';
      }else summary+='未检出符合预设条件的正相关模块。';
      results.push(summary);
      if(+d.modules<=3)discussion.push('可分辨的模块较少，结果可能受方差筛选、模块最小规模和合并高度影响。');
    }else results.push(finite(d.power)?'所选软阈值下未识别出可用模块。':'候选软阈值均未达到拟合要求，无法据此确定枢纽基因。');
  }
  const network=rows('topology-rankings');
  if(network.length) {
    const ranks=['Degree','MCC','MNC','EPC','Betweenness','Closeness'].slice(0,algorithms).join('、');
    design.push('按 STRING 网络拓扑筛选候选基因');
    const small=protocol==='validation'&&algorithms===3?'因总样本数少于 40 或任一组少于 10 例，按预设规则将排名指标从 6 项减至 3 项。':'';
    methods.push('保留 STRING 置信分数 ≥ '+cuts.score+' 的功能关联'+cite('ppi','hub')+'。'+small+'对 '+ranks+' 各取前 '+cuts.top+' 名，按严格交集中各基因的排名总和升序排列，同分时按字母排序，最多保留 5 个。'+(algorithms===6?'EPC 通过 256 次边渗流模拟估计，边保留概率为 0.5。':''));
    const strict=rows('topology-intersection');
    const dropped=strict.filter(x=>!yes(x.retained)).map(x=>x.gene);
    results.push('STRING 网络中有 '+network.length+' 个基因形成 '+rows('STRING-edges').length+' 条关联。各项排名的严格交集包含 '+strict.length+' 个基因。'+
      (hubs.length?'最终保留 '+hubs.join('、')+'。':'')+(dropped.length?'受数量上限限制，排名靠后的 '+dropped.join('、')+' 未进入最终名单。':'')+
      (network.length<=cuts.top?'所有相连节点均进入每份排名列表，取交集未进一步缩小范围。':''));
    const cap=rows('Hub-cap-sensitivity');
    if(cap.length) {
      const scopes={all_strict:'全部交集',top10:'交集前十',retained:'最终名单'};
      methods.push('对不同数量上限下的基因计算两两 Spearman 相关和方差膨胀因子（VIF），评估共线性。');
      results.push('不同范围的共线性评估显示，'+cap.map(x=>(scopes[x.scope]||x.scope)+'（'+x.n+' 个）最大 |ρ| 为 '+fmt(x.max_abs_spearman)+'，'+(x.max_VIF==='singular'?'相关矩阵奇异':'最大 VIF 为 '+fmt(x.max_VIF,2))).join('。')+'。');
    }
    discussion.push('筛选结合了表达差异、表型相关性和网络连接特征。模块筛查采用原始 P 值，候选名单还会受到 STRING 阈值和拓扑指标的影响，因而应视为探索性结果。');
  }else if(complete('STRING and topology intersection'))results.push('没有 STRING 关联达到预设置信阈值。');
  if(hubs.length)findings.push('筛得 '+hubs.length+' 个候选枢纽基因（'+hubs.join('、')+'）。');
  const fixed=rows('bootstrap-stability');
  const draws=rows('full-bootstrap-audit');
  const completed=draws.filter(x=>x.status==='completed');
  if(fixed.length||completed.length) {
    design.push('以 Bootstrap 评价内部稳健性');
    methods.push(heading('内部重抽样'));
    results.push(heading('表达差异与基因名单的稳定性'));
    const sampling=clustered?'按组织组合分层，以受试者为单位有放回抽样，每次保留其所有样本。':'在各组内对样本进行有放回抽样。';
    const steps=[sampling];
    if(fixed.length) {
      steps.push('固定枢纽基因后重抽 '+fixed[0].replicates+' 次，计算组间均值差保持原方向且绝对值 ≥ '+settings.effect+' 的比例，取第 2.5 和 97.5 百分位数作为区间端点。');
      const rates=fixed.map(x=>x.gene+' '+pct(x.direction_and_effect_frequency));
      results.push('固定名单时，表达差异的保留率分别为 '+rates.join('、')+'。');
    }
    if(completed.length) {
      steps.push('另从差异分析开始重复筛选 '+draws.length+' 次，每次重新选择代表特征、构建共表达网络并计算 STRING 拓扑排名'+cite('resample')+'。以成功运行次数为分母，计入未选出基因的轮次。');
      const selected=completed.map(x=>new Set(x.retained.split(';').filter(Boolean)));
      const counts=hubs.map(g=>g+' '+selected.filter(s=>s.has(g)).length+'/'+completed.length);
      const summary='在 '+draws.length+' 次重抽样中，'+completed.length+' 次完成了从差异分析到网络筛选的全部流程。'+(counts.length?'各候选基因再次入选的频率为 '+counts.join('、')+'。':'');
      results.push(summary+'其中 '+selected.filter(set=>set.size===0).length+' 次未选出基因。');
      findings.push(summary);
      discussion.push('再次入选的频率反映候选名单对样本构成的敏感程度，估计精度受重抽样次数限制。'+(fixed.length?'固定基因后估计的效应保留率只回答表达差异是否稳定，不能替代名单重筛。':''));
    }
    methods.push(steps.join(''));
  }

  if(splits.length) {
    const lead=splits.slice().sort((a,b)=>a.p-b.p||Math.abs(b.high_minus_low)-Math.abs(a.high_minus_low))[0];
    const tied=splits.filter(x=>+x.p===+lead.p).length;
    methods.push(heading('按枢纽基因表达分层的通路分析'),
      '在全队列中逐基因以表达中位数分层，将高于中位数者与其余样本比较，剔除包含分层基因的通路。对 Hallmark 和 KEGG 的 GSVA 均值差进行 '+cuts.permutations+' 次双侧标签置换，P 值采用加一校正'+cite('gsva','hallmark','kegg')+'。'+(clustered?'存在重复标本时，在组织模式相同的受试者之间交换整组标签。':'')+'各分析范围内分别进行 BH 校正。');
    results.push(heading('枢纽基因分层与通路活性'),
      '全队列（n = '+splits[0].n+'）共有 '+hits(splits,cuts.gsvaQ)+'/'+splits.length+' 项比较达到校正 P < '+cuts.gsvaQ+'。'+
      (tied>1?tied+' 项比较的置换 P 值并列最小（P '+probability(lead.p)+'），其中均值差绝对值最大的是 ':'最小置换 P 值对应 ')+
      lead.gene+' 与 '+lead.pathway+'（高表达组相对低表达组的均值差为 '+fmt(lead.high_minus_low)+'，校正 P '+probability(lead.padj)+'）。');
    const flagged=rows('GSVA-split-audit').filter(x=>x.scope==='Full cohort'&&Math.abs(+x.comparison_fraction_difference)>=.3);
    if(flagged.length)discussion.push('按 '+flagged.map(x=>x.stratifying_gene).join('、')+' 分层后，两层中'+test+'所占比例相差至少 30 个百分点。相关通路差异可能部分来自原始分组或组织组成。');
    const within=rows('GSVA-case');
    if(within.length)supplement.push(heading('组内分层敏感性分析'),
      '在'+test+'内（n = '+within[0].n+'）重新计算中位数并置换标签，沿用全队列通路评分，排除含分层基因的通路。共有 '+hits(within,cuts.gsvaQ)+'/'+within.length+' 项比较达到校正 P < '+cuts.gsvaQ+'。');
  }

  const model=rows('CV-metrics')[0];
  if(model) {
    design.push('以分层五折交叉验证评价岭逻辑回归');
    methods.push(heading('分类模型的内部验证'),
      '以'+test+'为阳性类进行分层五折交叉验证（种子 2026）'+cite('prediction','resample')+'。'+(clustered?'同一受试者的全部组织划入同一折。':'')+
      '各训练折独立完成差异检验、代表特征选择、模块构建和网络筛选。按训练折均值与标准差对最多 5 个特征进行标准化，拟合岭逻辑回归模型（惩罚系数 0.1，截距不惩罚）。若无入选基因，以训练折阳性率作为预测概率。合并折外概率评价区分度、校准和决策曲线净获益，预设阈值为 '+model.cutoff+cite('dca')+'。');
    const extra=rows('CV-additional-metrics')[0];
    const minority=rows('CV-minority-class')[0];
    const onlyOne=+model.TP+ +model.FP===0||+model.TN+ +model.FN===0;
    const warning=onlyOne?'模型在该阈值下把所有样本均归为'+(+model.TP>0?test:ref)+'。':'';
    const summary='主轮折外 ROC 曲线下面积（AUC）为 '+fmt(model.AUC)+'，Brier 分数为 '+fmt(model.Brier)+'。阈值为 '+model.cutoff+' 时，灵敏度为 '+pct(model.sensitivity)+'，特异度为 '+pct(model.specificity)+'。'+
      (minority&&finite(minority.errors)?'少数类样本误判 '+minority.errors+'/'+minority.n+' 份。':'')+warning;
    findings.push(summary);
    const empty=rows('CV-training-audit').filter(x=>x.model_features==='intercept only').length;
    results.push(heading('内部验证的分类表现'),summary+(extra?'平均精确率为 '+fmt(extra.PR_AUC_average_precision)+'，平衡准确率为 '+pct(extra.balanced_accuracy)+'，Matthews 相关系数为 '+fmt(extra.MCC)+(onlyOne?'（分母为零，按约定记为零）':'')+'。':'')+
      '校准曲线的 5 个等宽区间中有 '+rows('CV-calibration').length+' 个包含样本。'+(empty?'有 '+empty+' 个训练折仅使用训练集阳性率。':''));
    const checks=[];
    const repeat=rows('CV-repeat-summary');
    const mean=repeat.find(x=>x.seed==='mean'),sd=repeat.find(x=>x.seed==='sample_SD');
    if(mean&&sd)checks.push('以种子 2027 重复五折验证，两轮 AUC 的均值为 '+fmt(mean.pooled_AUC,5)+'，样本标准差为 '+Number(sd.pooled_AUC).toPrecision(3)+'。');
    const alternate=rows('CV-threshold-sensitivity').find(x=>x.analysis==='exploratory_Youden_same_OOF');
    if(alternate)checks.push('同一批折外概率下，事后最大化 Youden 指数得到阈值 '+fmt(alternate.cutoff,5)+'，对应灵敏度 '+pct(alternate.sensitivity)+'、特异度 '+pct(alternate.specificity)+'。该估计可能偏乐观。');
    const sensitivity=rows('CV-PCA-sensitivity')[0];
    if(sensitivity)checks.push('仅从既有折外预测中剔除 PCA 标记样本后，AUC 为 '+fmt(sensitivity.AUC,5)+'，此处未重新拟合模型。');
    if(checks.length)supplement.push(heading('模型敏感性分析'),checks.join(''));
    discussion.push('内部验证评价了从基因筛选到模型拟合的完整过程，折内入选基因可与全队列名单不同。'+
      (minority&&+minority.fraction<.2?'类别不平衡限制了少数类表现和校准程度的估计精度。':'')+
      '尚未进行外部验证或 Bootstrap 乐观偏倚校正，折外 AUC 不能直接说明给定阈值下的临床效用。');
  }

  const associations=rows('immune-associations');
  if(associations.length) {
    const first=associations[0];
    const control=({'ESTIMATE admixture proxy':'ESTIMATE 综合评分（组织混合程度的代理指标）','Affymetrix ESTIMATE purity':'ESTIMATE 推算的纯度','group indicator':'原分组'})[first.covariate]||first.covariate;
    const lead=associations.reduce((a,b)=>Math.abs(+a.partial_rho)>=Math.abs(+b.partial_rho)?a:b);
    const n=associations.filter(x=>yes(x.pass)).length;
    methods.push(heading('枢纽基因与免疫组成的关联'),
      '在 '+first.n+' 份'+(profile.tumor?test:'')+'样本中，将表达量与 LM22 比例的秩分别对 '+control+'回归后计算残差相关，得到偏 Spearman 相关系数'+cite('spearman')+'。采用双侧近似 t 检验，要求 |ρ| > '+cuts.rho+' 且校正 P < '+cuts.immP+'，未校正协变量的分析单独控制多重检验。');
    results.push(heading('校正后的免疫关联'),
      n+'/'+associations.length+' 对关联同时达到效应和显著性阈值。绝对偏相关系数最大的是 '+lead.gene+' 与 '+lead.cell.replaceAll('.',' ')+'，校正前 ρ = '+fmt(lead.unadjusted_rho)+'，校正后 ρ = '+fmt(lead.partial_rho)+'（校正 P '+probability(lead.padj)+'）。'+
      (!n?'样本量和统计功效可能限制了检出能力。':''));
    discussion.push('基因表达与细胞组成估计来自同一矩阵，标记基因重叠和残余混杂均可能影响偏相关结果。');
  }

  const targets=rows('TRRUST-hub-enrichment');
  const drugs=rows('DGIdb-hub-drug-interactions');
  const factors=[
    ['DoRothEA A/B','dorothea',rows('TF-activity'),'padj','TF-Hub-annotations'],
    ['CollecTRI','collectri',rows('CollecTRI-activity'),'BH','CollecTRI-Hub']
  ].filter(([, ,table])=>table.length);
  const drugTest=drugs.length||complete('DGIdb associations');
  if(targets.length||factors.length||drugTest) {
    const name=[(targets.length||factors.length)?'转录调控线索':'',drugTest?'药物互作记录':''].filter(Boolean).join('与');
    methods.push(heading(name));
    results.push(heading(name));
  }
  if(targets.length) {
    const links=rows('TRRUST-directed-links');
    const unknown=links.filter(x=>x.display_mode==='direction unannotated').length;
    const summary='TRRUST 匹配到 '+links.length+' 条转录因子与枢纽基因间的注释，'+hits(targets,.05)+' 个靶基因集达到校正 P < 0.05。';
    methods.push('以实测基因为背景，对 TRRUST 转录因子靶基因集进行单侧超几何检验。按双方基因符号匹配原始调控方向与文献记录'+cite('tf')+'。');
    results.push(summary+(unknown?'其中 '+unknown+' 条注释的调控方向未确定。':''));
    if(protocol==='network') {
      design.push('检验转录因子靶基因集富集');
      findings.push(summary);
    }
  }
  if(factors.length) {
    methods.push('使用 '+factors.map(([name])=>name).join(' 和 ')+' 参考集，将至少 '+cuts.minTargets+' 个具有明确调控方向的实测靶基因按方向加权，取标准化表达均值估计转录因子全局活性，各库分别校正 P 值'+cite(...factors.map(([,key])=>key))+'。');
    results.push(factors.map(([name,,table,column,key])=>{
      const links=rows(key);
      const significant=new Set(table.filter(x=>passes(x[column],cuts.tfQ)).map(x=>x.TF));
      const linked=links.filter(x=>significant.has(x.TF));
      return name+' 推断的 '+table.length+' 个转录因子中，'+significant.size+' 个活性评分存在组间差异（校正 P < '+cuts.tfQ+'）'+
        (hubs.length?'，其中 '+countDistinct(linked,'TF')+' 个在枢纽基因中有靶点注释（'+linked.length+'/'+links.length+' 条关联）':'')+'。';
    }).join(''));
  }
  if(factors.length)discussion.push('转录因子活性根据靶基因表达推断，可能受组织成分影响。数据库收录的调控关系仍需在本研究组织中进行实验验证。');
  else if(targets.length)discussion.push('转录因子与枢纽基因的关系来自 TRRUST 注释，仍需实验检验其在本研究组织中的直接调控作用。');
  if(drugTest) {
    const summary='DGIdb 共返回 '+drugs.length+' 条互作记录，覆盖 '+countDistinct(drugs,'gene')+'/'+hubs.length+' 个枢纽基因。';
    methods.push('用枢纽基因查询 DGIdb，提取药物名称、互作类型、来源和可用的文献标识'+cite('dgidb')+'。');
    results.push(summary+'这些记录只用于提出候选药物假设。');
    if(protocol==='network') {
      design.push('检索药物互作');
      findings.push(summary);
    }
  }

  const cmap=rows('CMap-LINCS');
  if(cmap.length) {
    const hit=cmap.filter(x=>yes(x.hit));
    const query='从上、下调差异基因中各取至多 '+cuts.cmapN+' 个，与 Harmonizome LINCS L1000 共识签名计算有符号余弦相似度，取两个反向重叠检验中较大的 P 值进行 BH 校正'+cite('cmap','harmonizome')+'。';
    const summary=cmap.length+' 个化合物中有 '+hit.length+' 个同时满足负相似度和校正 P < '+cuts.cmapQ+'。该指标与 CLUE 的 τ 统计量定义不同。';
    if(hit.length) {
      methods.push(query);
      results.push(summary+'最低相似度的达标化合物为 '+hit[0].drug+'（'+fmt(hit[0].signed_cosine)+'，校正 P '+probability(hit[0].BH)+'）。');
    }else supplement.push(heading('药物表达签名逆转'),query+summary+'参考集覆盖与统计功效可能限制检出。');
  }
  const markers=rows('Hub-lineage-markers');
  if(markers.length) {
    const covered=markers.filter(x=>x.human_MCP_counter_markers).length;
    supplement.push(heading('细胞谱系标记覆盖'), '将枢纽基因与 MCP-counter 免疫及基质标记集比对'+cite('immune')+'，'+markers.length+' 个基因中有 '+covered+' 个直接匹配。标记集可能遗漏具有免疫功能的基因，缺少重叠仍不能排除细胞毒性或组织组成的影响。');
  }

  const tide=rows('TIDE-scores');
  if(tide.length) {
    const below=tide.filter(x=>yes(x.below_cutoff)).length;
    supplement.push(heading('免疫逃逸评分'),
      '在'+test+'内按基因中心化表达量，根据细胞毒性 T 细胞标记状态选用功能障碍或排斥特征，应用 TIDEpy 参考系数（'+profile.extras.cancer+'）'+cite('tide')+'。'+tide.length+' 份样本中 '+below+' 份 TIDE 分数低于 '+cuts.tideCut+'。该评分描述预测的免疫逃逸，实际治疗应答尚待验证。');
  }
  const ce=rows('ceRNA-triplets');
  if(ce.length||complete('ceRNA'))supplement.push(heading('候选竞争性内源 RNA 网络'),
    '利用 GDCRNATools 注释，以共享 miRNA 连接 lncRNA 和枢纽基因，每条边至少需 '+cuts.ceSources+' 个数据库支持'+cite('cerna')+'。预测得到 '+ce.length+' 条三元组，覆盖 '+countDistinct(ce,'hub')+'/'+hubs.length+' 个枢纽基因。仅凭共同注释无法确认竞争关系。');
  const clustering=rows('CCP-metrics').find(x=>yes(x.selected));
  if(clustering)supplement.push(heading('探索性共识聚类'),
    '对'+(profile.extras.clusterScope==='case'?test:'全队列')+'的 '+rows('CCP-samples').length+' 份样本，选取 '+rows('CCP-features').length+' 个高变基因，经行标准化后用 '+(pythonPlan()?'NumPy/SciPy 共识聚类':'ConsensusClusterPlus')+' 进行 '+cuts.clusterReps+' 次重抽样（每次 80% 样本，欧氏距离，Ward.D2）'+cite('consensus')+'。按最大平均轮廓系数选取聚类数，并列时优先选择模糊配对比例（PAC）较低的方案。选定 k = '+clustering.k+'，平均轮廓系数为 '+fmt(clustering.silhouette)+'，PAC 为 '+fmt(clustering.PAC)+'。'+(+clustering.PAC>.2?'模糊比例超过 20%，聚类边界仍有不确定性。':''));
  const focus=rows('Focused-phenotype-test')[0];
  if(focus)supplement.push(heading('预设表型评分'),
    '以 Hallmark 的 '+focus.signature+' 基因集计算样本 GSVA 评分'+cite('hallmark','gsva')+'。本次匹配 '+focus.matched+' 个基因，组间比较的校正 P '+probability(focus.BH)+'。');
  const missed=audit.filter(x=>['dependency','partial','unavailable'].includes(x.status));
  if(missed.length)supplement.push(heading('分析范围'), '以下步骤未完整执行，具体原因见运行记录。'+missed.map(x=>x.step).join('、')+'。');
  return {
    abstractMethods:design.length?design.join('，')+'。':'',
    abstractResults:findings.join(''),
    methods,results,discussion,supplement
  };
}
