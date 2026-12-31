'use strict';

// Read the completed report, never the current form: a user can edit thresholds after a run.
function personalTestZh(test) {
  switch(test) {
    case 'Participant CR2':return '按受试者聚类的 CR2 稳健检验（Satterthwaite 自由度）';
    case 'Paired t':return '受试者内双侧配对 t 检验';
    case 'Pearson':return 'Pearson 相关检验';
    default:return '双侧 Wilcoxon 秩和检验';
  }
}

function personalProbZh(value) {
  return value===''||value==null?'缺失':reportP(Number(value));
}

function personalValueZh(value) {
  if(value==null||value===''||!Number.isFinite(Number(value)))return '无法估计';
  return Number(value)===0?'0':fmt(Number(value));
}

function oraSourceZh(entry) {
  if(entry.sourceLabels)return entry.sourceLabels[0];
  if(entry.module)return 'WGCNA 模块 '+entry.module;
  return {all:'所有差异基因',up:'上调基因',down:'下调基因'}[entry.direction]||'选定基因集';
}

function personalAdvancedZh(key,report,test,r) {
  const {rows,extra,figureData}=report;
  const first=rows[1],count=rows.length-1;
  const value=personalValueZh,p=personalProbZh;
  const out={title:advancedNames[key][0],method:'',result:'',discussion:''};
  switch(key) {
    case 'gsea': {
      const by=extra[0][1]==='log2fc'?'log₂ 倍数变化':'带表达变化方向的 −log₁₀ P 值';
      out.title='全基因排序富集分析';
      out.method='按'+by+'对 '+(extra.length-1)+' 个基因排序，在 '+libraries[report.library][0]+' 中检验含 15–500 个匹配基因的集合。各集合采用 999 个同样大小的随机基因集构建零分布，按富集方向分别标准化，并对全部受检集合的 P 值进行 BH 校正。';
      out.result=report.summary[0];
      break;
    }
    case 'gsva': {
      const {library,cutoff}=figureData;
      const n=rows.slice(1).filter(row=>row[6]<=cutoff).length;
      out.title='样本级通路活性';
      out.method='从 '+libraries[library][0]+' 中保留可匹配 10–500 个基因的通路。剔除恒定或测量不全的基因后，采用经验分布函数计算 GSVA 得分（kcdf = none，τ = 1，maxDiff = TRUE，absRanking = FALSE）。组间差异采用'+personalTestZh(first[7])+'，在全部通路内进行 BH 校正。';
      out.result='共计算 '+count+' 条通路，其中 '+n+' 条达到 FDR ≤ '+cutoff+'。两组评分均值差绝对值最大的是 '+first[0]+'（比较组减参照组为 '+value(first[4])+'，FDR '+p(first[6])+'）。';
      break;
    }
    case 'immune': {
      const fractions=figureData.fractions;
      const marker=report.reference==='mmcp'?'小鼠 mMCP-counter':'人 MCP-counter';
      const coverage=report.method.match(/and ([\d.]+)% coverage/)?.[1];
      out.title=fractions?'免疫细胞相对组成':'免疫与基质细胞标志评分';
      out.method=(fractions?
        '基于 LM22 参考矩阵，在线性尺度合并同一基因的多个特征，采用 e1071 实现的线性 ν-SVR 估计细胞相对比例。分别尝试 ν 取 0.25、0.50 和 0.75，将负权重置零并归一化，保留均方根误差最小的解。该实现省略了分位数归一化和原始 CIBERSORT 置换检验。':
        '根据'+marker+'基因集计算各样本的标志基因表达均值。每个基因集至少匹配 2 个标志基因'+(coverage?'，覆盖率至少为 '+coverage+'%':'')+'。')+
        '组间比较采用'+personalTestZh(figureData.testName)+'，在可分析的细胞类型间进行 BH 校正。';
      const lead=figureData.rows[0];
      const hits=figureData.rows.filter(row=>row.q<.05);
      out.result='共评估 '+count+' 类细胞，其中 '+hits.length+' 类达到 BH 校正 P < 0.05。两组间'+(fractions?'相对比例':'标志评分')+'均值差绝对值最大的是 '+lead.name+'（比较组减参照组为 '+value(lead.delta)+'，校正 P '+p(lead.q)+'）。';
      out.discussion=fractions?'LM22 估计值反映免疫组分内部的相对构成。由于各类比例之和固定，单个成分的变化可能影响其他成分的相对占比。':'标志评分反映基因表达水平，无法直接换算成细胞比例。有限的标志物覆盖也可能遗漏部分免疫功能。';
      break;
    }
    case 'pathwayScores':
      out.method='将 '+report.pathway+' 通路中测量完整且表达有变异的基因逐个标准化，以每个样本的平均 Z 分数表示通路得分。组间比较采用'+personalTestZh(extra[1][3])+'。';
      out.result=report.summary[0].split('图中每点')[0]+'组间比较的 P 值为 '+p(extra[1][1])+'。';
      break;
    case 'ppi': {
      const score=report.method.match(/minimum score ([\d.]+)/)?.[1];
      out.method='按 FDR 对已注释的差异基因排序，查询人 STRING 数据库的'+(report.type==='physical'?'物理互作':'功能关联')+'网络'+(score?'（最低置信分数 '+score+'）':'')+'，并按连接度排列具有连边的蛋白。';
      out.result=report.summary[0];
      break;
    }
    case 'prediction': {
      const cutoff=report.caption.match(/threshold of ([\d.]+)\./)?.[1];
      const genes=report.method.match(/Predictors \(matched features\): (.+?)\. The positive class/)?.[1];
      out.title='分组预测的内部验证';
      out.method='以'+test+'为阳性组，采用'+(r.design.repeated?'按受试者分组的':'分层')+'五折交叉验证（随机种子 2026）。对同一基因的完整探针取样本内均值，使用训练折参数进行标准化。'+(genes?'预测变量及匹配特征数为 '+genes+'。':'')+'合并各折留出样本的预测概率计算 ROC 曲线下面积（AUC）'+(cutoff?'，分类阈值为 '+cutoff:'')+'。';
      out.result='各模型的折外 AUC、灵敏度和特异度依次为'+rows.slice(1).map(row=>row[0]+'（'+[row[1],row[3],row[4]].map(value).join('、')+'）').join('，')+'。';
      out.discussion='若候选基因来自本队列的全样本差异筛选，内部交叉验证可能高估预测表现。模型的可推广性仍需独立验证。';
      break;
    }
    case 'deletion':
      out.title='共表达网络的节点移除分析';
      out.method='对目标基因的完整探针取样本内均值，在各组内分别中心化表达值，以 Pearson 相关系数绝对值作为连边权重。移除目标节点后，按每个基因损失的最大连边权重排序。';
      out.result=report.summary[0];
      if(extra?.length>1) {
        const top=extra[1];
        out.method+='对前 '+top[3]+' 个基因进行单侧超几何检验，以 '+top[4]+' 个已评分基因为背景并采用 BH 校正。';
        out.result+='有重叠的条目中，'+top[0]+' 排名首位（FDR '+p(top[6])+'）。';
      }
      break;
    case 'tf': {
      const links=rows.slice(1).reduce((sum,row)=>sum+Number(row[1]),0);
      const targets=new Set(rows.slice(1).flatMap(row=>row[2].split(';')));
      out.method='将候选差异基因与 Enrichr 收录的人 TRRUST 靶基因集匹配，按匹配靶基因数排列转录因子。';
      out.result='共匹配 '+count+' 个转录因子和 '+targets.size+' 个候选靶基因，涉及 '+links+' 对调控注释。排名首位的 '+first[0]+' 匹配 '+first[1]+' 个靶基因。';
      out.discussion='数据库注释提示潜在调控关系，尚需验证相关转录因子在该组织中的活性和直接结合。';
      break;
    }
  }
  return out;
}

// These tables are shared by the independent module report and the selected-results manuscript.
function personalExtensionZh(key,report) {
  const {tables,cuts,hubs,profile}=report;
  const rows=name=>tables.find(item=>item.name===name)?.rows.slice(1)||[];
  const p=personalProbZh,value=personalValueZh;
  const unique=(list,col)=>new Set(list.map(row=>row[col])).size;
  const out={title:'',method:'',result:'',discussion:''};
  const estimate=rows('ESTIMATE-groups');
  if(estimate.length) {
    out.title='基质与免疫微环境评分';
    out.method='使用 tidyestimate 1.1.1 的共有基因和特征基因集，通过加权秩游走（指数 0.25）计算基质和免疫评分，两者相加得到 ESTIMATE 总分。三项评分均采用'+personalTestZh(estimate[0][5])+'，并进行 BH 校正。';
    out.result='按参照组、比较组的顺序，'+estimate.map(([score,a,b,,q])=>({Stromal:'基质评分',Immune:'免疫评分',ESTIMATE:'总分'})[score]+'均值为 '+value(a)+' 和 '+value(b)+'（校正 P '+p(q)+'）').join('，')+'。';
    out.discussion='ESTIMATE 评分提供组织组成的间接线索，评分差异可能来自多种细胞群同步变化。';
  }
  switch(key) {
    case 'signatures': {
      const xcell=rows('xCell-groups'),paired=rows('immune-method-concordance');
      out.title='免疫和基质细胞特征';
      if(xcell.length) {
        out.method='使用 xCell 2017 特征集计算加权 ssGSEA 得分（指数 0.25），按细胞类型汇总并进行平台校准。采用非负最小二乘法校正信号串扰（α = 0.5），使用'+personalTestZh(xcell[0][4])+'比较组间差异。';
        out.result=xcell.length+' 项细胞特征及综合评分中，'+xcell.filter(row=>row[3]<cuts.immQ).length+' 项达到 BH 校正 P < '+cuts.immQ+'。';
        out.discussion='该实现独立复现了 xCell 的评分流程，尚未与原始 R 包作数值对照。富集得分反映相对信号强度，无法推断绝对细胞比例。';
      }else {
        const markers=rows('MCP-groups');
        out.method='对至少匹配 5 个基因且覆盖率达到 20% 的 MCP-counter 标志集，分别计算表达均值及加权 ssGSEA 得分（指数 0.25）。采用'+personalTestZh(markers[0][6])+'，分别在两种方法内进行 BH 校正。';
        out.result='在 '+paired.length+' 个标志集中，表达均值法和 ssGSEA 分别有 '+paired.filter(row=>row[2]<cuts.immQ).length+' 个和 '+paired.filter(row=>row[4]<cuts.immQ).length+' 个达到校正 P < '+cuts.immQ+'，两种方法均显著且方向一致的有 '+paired.filter(row=>row[5]&&row[6]).length+' 个。';
        out.discussion='两种方法共享表达数据及标志物，结果一致仅说明不同计分方法得到了相似信号。缺少标志物重叠也无法排除免疫效应。';
      }
      break;
    }
    case 'activity': {
      const collectri=rows('CollecTRI-activity');
      const data=collectri.length?collectri:rows('TF-activity');
      const links=rows(collectri.length?'CollecTRI-Hub':'TF-Hub-annotations');
      const hits=data.filter(row=>row[4]<cuts.tfQ);
      out.title='全局转录因子活性推断';
      out.method='根据 '+(collectri.length?'CollecTRI':'DoRothEA A/B')+' 的调控方向对标准化靶基因表达值加权取均值。每个转录因子至少包含 '+cuts.minTargets+' 个可测靶基因。采用'+personalTestZh(data[0][5])+'比较两组活性评分，并在全部受检转录因子内进行 BH 校正。';
      out.result='在 '+data.length+' 个转录因子中，'+hits.length+' 个达到校正 P < '+cuts.tfQ+'。名义 P 值最小的为 '+data[0][0]+'（均值差 '+value(data[0][2])+'，校正 P '+p(data[0][4])+'）。';
      if(hubs.length)out.result+='参考库中有 '+links.length+' 条涉及候选基因的调控注释，其中 '+links.filter(row=>row[3]<cuts.tfQ).length+' 条对应全局活性差异显著的转录因子。';
      out.discussion='从靶基因表达推断的活性可能受到组织细胞组成的影响，调控关系有待实验检验。';
      break;
    }
    case 'dgidb': {
      const data=rows('DGIdb-hub-drug-interactions');
      out.title='药物与基因互作';
      out.method='针对 '+hubs.length+' 个候选基因检索 DGIdb 互作记录，保留药物名称、互作类型、证据来源及可用的文献编号。';
      out.result='共查到 '+data.length+' 条互作记录，涉及 '+unique(data,0)+' 个候选基因和 '+unique(data,1)+' 个不同的药物名称。';
      out.discussion='数据库互作可用于提出后续研究假设。实际结合和药物作用需要独立验证。';
      break;
    }
    case 'association': {
      const data=rows('immune-associations');
      const lead=data.reduce((a,b)=>Math.abs(a[5])>=Math.abs(b[5])?a:b);
      const control={'Affymetrix ESTIMATE purity':'ESTIMATE 推算的肿瘤纯度','ESTIMATE admixture proxy':'ESTIMATE 总分','group indicator':'组别'}[lead[3]];
      const rule='|ρ| > '+cuts.rho+' 且 BH 校正 P < '+cuts.immP;
      out.title='候选基因与免疫细胞组成的关联';
      const signature=rows('LM22-input')[0];
      if(signature)out.method+='LM22 采用 ν-SVR 估算相对免疫细胞组成，输入尺度为 '+({log:'log₂(x)',log1:'log₂(x + 1)',linear:'线性表达量'})[signature[1]]+'。';
      out.method+='在 '+lead[2]+' 份'+(profile.tumor?'肿瘤':'')+'样本中，以'+control+'为协变量，估计候选基因表达与 LM22 细胞比例的偏 Spearman 相关系数。以双侧近似 t 检验评估相关性，筛选标准为 '+rule+'。';
      out.result+='经校正后，'+data.length+' 对关联中有 '+data.filter(row=>row[8]).length+' 对同时达到两项标准。偏相关系数绝对值最大的是 '+lead[0]+' 与 '+lead[1].replaceAll('.',' ')+'（未校正 ρ 为 '+value(lead[4])+'，校正后 ρ 为 '+value(lead[5])+'，校正 P '+p(lead[7])+'）。';
      out.discussion='细胞比例与基因表达源于同一表达矩阵，标志基因重叠及组织组成差异均可能影响相关性。';
      break;
    }
    case 'tide': {
      const data=rows('TIDE-scores');
      out.title='预测免疫逃逸评分';
      out.method='采用 TIDEpy 参考系数（'+profile.extras.cancer+'）对肿瘤表达谱逐基因中心化并计算标准化相关评分。CD8A、CD8B、GZMA、GZMB 和 PRF1 均高于各自均值的样本采用功能障碍评分，其他样本采用免疫排斥评分。';
      out.result=data.length+' 份肿瘤样本的 TIDE 评分中位数为 '+value(cohortMedian(data.map(row=>row[4])))+'，其中 '+data.filter(row=>row[5]).length+' 份低于 '+cuts.tideCut+'。';
      out.discussion='该评分反映预测的免疫逃逸特征，对治疗应答的推断仍需独立的临床结局数据。';
      break;
    }
    case 'cmap': {
      const query=rows('CMap-query'),data=rows('CMap-LINCS');
      out.title='表达特征逆转筛选';
      out.method='从差异表达结果中提取 '+query.length+' 个上调或下调基因，与 Harmonizome 收录的 LINCS L1000 药物共识表达谱比较。采用有符号余弦相似度评估方向，以两项反向重叠的单侧超几何检验 P 值中较大者进行跨药物 BH 校正。';
      out.result='共评估 '+data.length+' 个化合物，其中 '+data.filter(row=>row[11]).length+' 个满足相似度为负且校正 P < '+cuts.cmapQ+'。最低得分见于 '+data[0][0]+'（'+value(data[0][1])+'，校正 P '+p(data[0][10])+'）。';
      out.discussion='LINCS 共识信号综合了不同细胞背景，余弦相似度与 CLUE 的 τ 统计量定义不同。特征逆转仅供候选药物筛选。';
      break;
    }
    case 'ceRNA': {
      const data=rows('ceRNA-triplets');
      out.title='竞争性内源 RNA 调控假设';
      out.method='使用 GDCRNATools 注释，以共有 miRNA 连接 lncRNA 与候选 mRNA，要求每条边至少获得 '+cuts.ceSources+' 项数据库注释支持。';
      out.result='共匹配 '+data.length+' 条候选调控路径，涉及 '+unique(data,0)+' 个候选基因、'+unique(data,1)+' 个 miRNA 和 '+unique(data,2)+' 个 lncRNA。';
      if(data.length)out.result+=data[0][5]==='NA'?'本次未核对 lncRNA 表达覆盖。':'其中 '+data.filter(row=>row[5]===true).length+' 条路径中的 lncRNA 在矩阵中有表达测量。';
      out.discussion='共享 miRNA 注释形成计算预测，尚需检验转录本丰度与竞争性结合。';
      break;
    }
    case 'consensus': {
      const samples=rows('CCP-samples'),metrics=rows('CCP-metrics');
      const [k,s,pac]=metrics.find(row=>String(row[3]).toUpperCase()==='TRUE');
      const counts=Array.from({length:Number(k)},(_,i)=>samples.filter(row=>Number(row[2])===i+1).length);
      out.title='探索性共识聚类';
      out.method='选取'+(profile.extras.clusterScope==='all'?'两组':'比较组')+'样本中的 '+rows('CCP-features').length+' 个高变基因，经逐行标准化后用 ConsensusClusterPlus 进行聚类（欧氏距离、Ward.D2、随机种子 2026）。每轮抽取 80% 的样本，共 '+cuts.clusterReps+' 轮。仅考虑每簇至少 3 份样本的划分，优先选择平均轮廓系数最高者，并列时取模糊聚类比例（PAC）较低者。';
      out.result=samples.length+' 份样本分为 '+k+' 簇，样本数依次为 '+counts.join('、')+'。平均轮廓系数为 '+value(s)+'，PAC 为 '+value(pac)+'。';
      out.discussion='分群可能受批次及细胞组成差异影响，分型的稳定性尚需独立队列检验。';
      break;
    }
  }
  return out;
}

function chinesePersonal({selected,ref,test,cite,r}) {
  const methods=[],results=[],discussion=[],topics=[],findings=[];
  const value=personalValueZh,p=personalProbZh;
  function add(item,...references) {
    if(!item.title||!item.method||!item.result)return;
    const citations=cite(...references);
    methods.push({heading:item.title},item.method.replace(/。$/,'')+citations+'。');
    results.push({heading:item.title},item.result);
    if(item.discussion)discussion.push(item.discussion);
    topics.push(item.title);
    const sentence=item.result.split('。')[0];
    if(sentence.length<=95)findings.push(sentence+'。');
  }
  if(selected.has('qc')&&hasSampleQC()) {
    const low=qcReport.rows.filter(row=>Number.isFinite(row.within)).sort((a,b)=>a.within-b.within)[0];
    add({title:'样本相关性质控',
      method:'采用 '+qcReport.features+' 个测量完整且表达有变异的特征，计算样本间 '+qcReport.metric+' 相关系数，分别汇总每份样本与组内和组外其他样本的相关系数中位数。',
      result:'共评估 '+qcReport.rows.length+' 份样本。'+(low?'组内相关系数中位数最低的样本为 '+low.id+'（'+value(low.within)+'）。':'组内相关性缺乏足够的有效观测。')},
      ...(qcReport.metric==='Spearman'?['spearman']:[]));
  }
  const enrichments=[...state.enrichments].filter(([key])=>selected.has(key)).map(([,entry])=>entry);
  if(enrichments.length) {
    const used=new Set(enrichments.map(entry=>entry.library));
    const refs=['enrichr'];
    if(used.has('hallmark'))refs.push('hallmark');
    if(used.has('kegg'))refs.push('kegg');
    if(['bp','mf','cc'].some(key=>used.has(key)))refs.push('go');
    methods.push({heading:'基因集过度富集分析'},'采用单侧超几何检验评估候选基因在 Enrichr 收录的基因集中的富集程度，按每个输入列表与数据库的组合分别进行 BH 校正。'+
      (enrichments.some(o=>!o.module)?'以所检验且有基因注释的特征对应的唯一基因为背景。':'')+
      (enrichments.some(o=>o.module)?'对共表达模块单独采用建网时有注释的基因为背景。':'')+'各基因集的定义沿用原数据库'+cite(...refs)+'。');
    results.push({heading:'功能富集特征'});
    topics.push('过度富集分析');
    for(const entry of enrichments) {
      const hits=entry.terms.filter(t=>t.q<=entry.alpha).sort((a,b)=>a.q-b.q||a.p-b.p);
      const lead=hits.slice(0,2).map(t=>t.name+'（重叠 '+t.overlap.length+' 个基因，FDR '+p(t.q)+'）');
      const summary=oraSourceZh(entry)+'的 '+libraries[entry.library][0]+' 分析共检出 '+hits.length+' 个达到 FDR ≤ '+entry.alpha+' 的条目。';
      results.push(summary+'输入基因和背景基因分别为 '+entry.count+' 个和 '+entry.size+' 个。'+(lead.length?'排名靠前的条目包括 '+lead.join('、')+'。':''));
      if(entry===enrichments[0])findings.push(summary);
    }
    if(enrichments.some(o=>o.sourceLabels||o.module))discussion.push('对同一队列中筛选的基因集进行富集分析有助于描述功能特征。不同输入列表间的基因重叠可能产生相似的富集结果。');
  }
  for(const [key,report] of Object.entries(state.advancedReports||{})) {
    if(!selected.has('advanced:'+key))continue;
    add(personalAdvancedZh(key,report,test,r),report.reference||key);
  }
  if(selected.has('wgcna')&&state.networkResult) {
    const net=state.networkResult,trait=net.trait?.[0];
    const peak=net.tests?.table?.find(row=>row[0]===trait?.[0]);
    const q=peak?'，BH 校正 P '+p(peak[5]):'';
    add({title:'加权基因共表达网络',
      method:'在 '+net.samples+' 份样本中选取 '+net.total+' 个高变特征，采用 Pearson 相关系数建立有符号共表达网络（β = '+net.power+'）。以 1 减去拓扑重叠系数为距离，进行平均连接层次聚类和混合动态剪枝（deepSplit = 2，最小模块大小为 '+net.minSize+'）。以模块内标准化表达的第一主成分代表模块特征。'+(trait?'采用'+personalTestZh(net.tests.method)+'评估模块与分组的关联，并在受检模块间进行 BH 校正。':''),
      result:net.total-net.unassigned+' 个特征分布于 '+net.modules.length+' 个模块，另有 '+net.unassigned+' 个特征未分配。'+(trait?'与分组相关系数绝对值最大的模块为 '+trait[0]+'（r = '+value(trait[1])+'，n = '+trait[2]+q+'）。':'')},
      'wgcna','dynamicTree',...(net.tests?.clustered?['cr2']:[]));
  }
  if(selected.has('overlap')&&state.overlap) {
    const info=state.overlapInfo;
    const lists=info?.module?'差异基因与 WGCNA 模块 '+info.module+' 的成员':'两份输入基因列表';
    add({title:'基因列表交集',method:'对'+lists+'去重，统一基因符号大小写后取交集。',
      result:(info?'两个列表分别包含 '+info.a+' 和 '+info.b+' 个条目，':'')+'共有 '+state.overlap.length+' 个不同的基因符号同时出现。'});
  }
  if(selected.has('expression')&&state.expressionResult) {
    const e=state.expressionResult;
    const summary=e.summary.replace(/ across (\d+) samples\. Within-group estimates were /,'（共 $1 份样本），两组内的相关系数分别为 ').replace(/; /g,'，').replace(/ · /g,'，').replace(/: /g,'为 ').replace(/\.$/,'。');
    add({title:'候选基因表达',method:'按组汇总候选基因在 '+e.scale+' 尺度上的平均表达水平。'+(e.plot?'在所有有效观测中及各组内分别计算 '+e.metric+' 相关系数，作描述性分析。':''),result:'各组表达均值'+(e.plot?'及相关性':'')+'如下。'+summary},
      ...(e.plot&&e.metric==='Spearman'?['spearman']:[]));
  }
  if(selected.has('mr')&&geneticResults.mr) {
    const row=geneticResults.mr.summary[1];
    add({title:'孟德尔随机化',method:'对齐暴露和结局的效应等位基因后，采用 '+row[0]+' 估计效应，工具变量的 F 统计量阈值为 '+row[9]+'。',
      result:'共纳入 '+row[1]+' 个工具变量，效应估计值为 '+value(row[2])+'（95% 置信区间 '+value(row[4])+' 至 '+value(row[5])+'，P '+p(row[6])+'）。',
      discussion:'遗传关联估计依赖工具变量假设，需结合组织来源、人群匹配及潜在多效性评估。'},'mr');
  }
  if(selected.has('coloc')&&geneticResults.coloc) {
    const row=geneticResults.coloc.summary[5];
    add({title:'区域遗传共定位',method:'在每个性状至多含有一个因果变异的假设下进行贝叶斯共定位分析，先验概率设为 p₁ = '+row[4]+'、p₂ = '+row[5]+'、p₁₂ = '+row[6]+'。',
      result:'在 '+row[3]+' 个匹配变异中，两个性状共享因果变异的后验概率为 '+value(row[2])+'。'},'coloc');
  }
  for(const [key,record] of state.personalReports||[]) {
    if(!selected.has('personal:'+key)||key==='docking')continue;
    const refs=new Set(record.notes.flatMap(note=>note.references||[]));
    add(personalExtensionZh(key,record),...refs);
  }
  return {methods,results,discussion,supplement:[],
    abstractMethods:topics.length?'进一步开展'+topics.slice(0,3).join('、')+(topics.length>3?'等分析':'')+'。':'',
    abstractResults:findings.slice(0,2).join('')};
}

function chineseStandalone(report) {
  const {key,metal,receptor,ligand,references,source,ref,test,r,tables,cuts}=report;
  const citations=(references||[]).map((_,i)=>'['+(i+1)+']').join('');
  if(key!=='docking') {
    const item=personalExtensionZh(key,report);
    const subset=key==='tide'||(key==='consensus'&&report.profile.extras.clusterScope!=='all');
    const cohort=r?'本次分析纳入'+test+'（n = '+r.nB+'）'+(subset?'':'和'+ref+'（n = '+r.nA+'）')+'。':'';
    const intro=key==='dgidb'||key==='ceRNA'?'':cohort;
    const sections=[[(source?source+' 的':'')+item.title],['研究方法',intro+item.method.replace(/。$/,'')+citations+'。'],['结果',item.result]];
    if(item.discussion)sections.push(['讨论',item.discussion]);
    return sections;
  }
  const rows=name=>tables.find(item=>item.name===name)?.rows.slice(1)||[];
  if(metal) {
    const params=report.response.parameters;
    const sites=rows('metal-sites');
    const proposed=sites.filter(row=>row[1]==='predicted');
    const complete=proposed.filter(row=>row[4]==='complete').length;
    const pdb=rows('metal-structure-audit').at(-1)?.[0];
    const geometry={'Cu+':'直线形、平面三角形或四面体','Cu2+':'赤道平面正方形','Zn2+':'四面体'}[metal.ion];
    const contacts=rows('metal-contacts').filter(row=>row[0]===sites[0]?.[0]).slice(0,6);
    return [[receptor+' 与 '+metal.ion+' 的候选配位位点'],
      ['研究方法','选取与受体 UniProt 标识匹配的 PDB 结构 '+pdb+'，去除水分子后，在固定受体构象中搜索侧链供体对附近的可能配位中心。按'+geometry+'几何约束筛选，距离容差为 '+params.distanceTolerance_A+' Å，角度容差为 '+params.maxAngleError_deg+'°。排除空间冲突并单独记录结构中已有的同元素离子'+citations+'。'],
      ['结果','共检出 '+proposed.length+' 个候选位点，其中 '+complete+' 个满足完整几何约束，'+(proposed.length-complete)+' 个为部分配位。结构中另有 '+(sites.length-proposed.length)+' 个邻近蛋白供体的同元素离子。'+(contacts.length?'首个'+(proposed.length?'预测位点':'已记录离子')+'附近的供体及距离包括 '+contacts.map(row=>row[2]+' '+row[3]+'（'+row[4]+' Å）').join('、')+'。':'')],
      ['讨论','几何匹配仅提示可能的配位位置。单一刚性结构无法反映溶剂化、氧化还原过程或构象变化，部分配位的空间定位存在不确定性。结合能力仍需独立验证。']];
  }
  const scores=rows('docking-scores'),best=scores[0];
  const imported=best?.[7]==='user';
  const qc=tables.find(item=>item.name==='docking-QC')?.rows;
  const rmsd=Number(qc?.[1]?.[qc[0].indexOf('top_pose_RMSD_A')]);
  const validation=Number.isFinite(rmsd)?
    '共晶配体重对接首位构象的重原子 RMSD 为 '+rmsd.toFixed(2)+' Å。'+(rmsd>2?'超过预设的 2 Å 质控界值，本次分数不作为结合证据。':''):
    '未获得可用的重对接验证。';
  const method=imported?'从提供的对接记录中保留与受体基因符号一致的条目。记录的计算方法为 '+[...new Set(scores.map(row=>row[3]))].join('、')+'。':'利用 AutoDock Vina 1.2.7 在所选受体的共晶配体口袋中搜索候选构象。';
  return [[receptor+' 与 '+(imported?'导入配体':ligand)+' 的探索性分子对接'],
    ['研究方法',method+'以对接分数 ≤ '+cuts.dockCut+' kcal/mol 作为描述性界值'+citations+'。'],
    ['结果',best?validation+'共获得 '+scores.length+' 条匹配记录，其中 '+scores.filter(row=>row[6]).length+' 条达到界值。最低得分为 '+personalValueZh(best[2])+' kcal/mol，对应受体 '+best[0]+'、配体 '+best[1]+(best[4]?' 和结构 '+best[4]:'')+'。':'本次筛选未获得符合条件的对接记录。'],
    ['讨论','口袋选择、配体准备和受体柔性均可能影响所选构象。对接分数仅用于探索，实际结合亲和力和生物学效应需要实验验证。']];
}

function chinesePersonalLegend(key,caption,context) {
  const current=typeof state==='undefined'?{}:state;
  const custom=String(key).match(/^personal-([^-]+)-(.+)$/);
  if(custom) {
    const [,module,id]=custom;
    const record=context?.key===module?context:current.personalReports?.get(module);
    const name=record?.figures?.[id]?.name||id;
    const labels={
      estimate:'两组样本的基质评分、免疫评分和 ESTIMATE 综合评分。三项检验采用 BH 校正。',
      'immune-xCell':'按检验 P 值排列的 xCell 特征得分组间差异，星号表示达到 BH 校正阈值。',
      'immune-MCP':'MCP-counter 标志基因表达均值的组间差异。星号表示在该方法内通过 BH 校正。',
      'immune-ssGSEA':'ssGSEA 特征得分的组间差异。星号表示在该方法内通过 BH 校正。',
      'TF-activity':'DoRothEA 靶基因推断的全局转录因子活性差异。星号表示达到 BH 校正阈值。',
      'CollecTRI-activity':'CollecTRI 靶基因推断的全局转录因子活性差异。星号表示达到 BH 校正阈值。',
      DGIdb:'DGIdb 中与各候选基因关联的不同药物名称数。互作记录仅供候选筛选。',
      TIDE:'按预测免疫逃逸评分升序排列的肿瘤样本。颜色区分细胞毒性 T 细胞标志状态，虚线表示预设界值。',
      CMap:'按有符号余弦相似度升序排列的化合物。负值表示表达变化方向相反，星号同时要求通过 BH 校正。',
      ceRNA:'候选 lncRNA–miRNA–mRNA 路径。连边表示数据库注释支持的预测关系。',
      CCP:'按层次聚类顺序排列的样本共识矩阵。颜色越深，样本共同分入同一簇的频率越高。',
      'CCP-metrics':'不同聚类数的平均轮廓系数和模糊聚类比例（PAC），阴影表示选定的聚类数。',
      'immune-correlations':'候选基因与 LM22 细胞比例的偏 Spearman 相关。星号表示相关系数绝对值与校正 P 同时通过设定阈值。',
      Docking:'候选构象的探索性对接得分。实心点标记达到预设界值的记录。'+(record?.tables?.some(item=>item.name==='docking-scores'&&item.rows.length>15)?'展示得分最低的 14 条记录。':''),
      'Binding-site':'首位构象与 4.5 Å 内邻近残基的最小重原子距离。'+(record?.response?.renderer?.startsWith('PyMOL')?record.response.renderer+' 渲染。':'浏览器坐标投影。'),
      'Docking-overlay':'最低得分构象的原子投影与邻近残基距离。配体连线来自输入 SDF 文件中的重原子连接关系。',
      'metal-coordination':/^No compatible/.test(caption)?'在本次检索的结构中未找到符合几何条件的位置。':'金属中心及近邻蛋白供体的接触示意图。标注为模型距离（Å），图中的角度仅作示意。'
    };
    return labels[name]||(/^Docking-pose-/.test(name)?labels['Docking-overlay']:null);
  }
  if(key==='pathways') {
    for(const entry of current.enrichments?.values()||[]) {
      const library=libraries[entry.library][0];
      if(caption?.startsWith(library+' overrepresentation for '+oraSourceLabel(entry,true)+'.')) {
        return oraSourceZh(entry)+'的 '+library+' 过度富集分析。横轴表示 −log₁₀（校正 P 值），点大小表示重叠基因数。';
      }
    }
  }
  const advanced=current.advancedReports||{};
  const captions={
    pathways:'候选基因集的过度富集分析。横轴表示 −log₁₀（校正 P 值），点大小表示重叠基因数。',
    sampleQCPlot:'样本两两相关系数热图，颜色条标注样本组别。',
    gseaAdvancedPlot:'预排序 GSEA 的累积富集得分曲线及集合成员在全基因序列中的位置。',
    gsvaAdvancedPlot:'两组 GSVA 平均得分之差。按差值绝对值选取通路，星号表示达到 BH 校正阈值。',
    gsvaHeatmap:'按组排列的样本 GSVA 得分热图。各通路按行标准化，色阶限定在 ±2。',
    gsvaBoxplots:'两组均值差绝对值居前的通路原始 GSVA 得分。散点表示样本，箱体表示四分位距。',
    immuneAdvancedPlot:advanced.immune?.figureData?.fractions?'LM22 免疫细胞相对比例的组间均值差。':'免疫与基质标志评分的组间均值差。',
    immuneHeatmap:'按行标准化的免疫特征热图。色阶限定在 ±2，灰色表示缺失。',
    immuneBoxplots:'组间均值差绝对值居前的免疫特征。散点表示样本，箱体表示四分位距。',
    pathwayScoresAdvancedPlot:'样本通路评分分布。箱体表示四分位距，横线表示中位数，散点表示样本。',
    predictionAdvancedPlot:'合并各折留出样本预测得到的 ROC 曲线。圆点表示指定分类阈值，虚线表示随机判别。',
    deletionAdvancedPlot:'移除目标节点后损失连接权重最多的基因，颜色表示原始相关方向。',
    deletionEnrichmentPlot:'按损失连接权重选取的高排名基因的通路富集结果。',
    ppiAdvancedPlot:'STRING 蛋白关联网络。连边表示达到指定置信阈值的关联。',
    hubRanking:'各候选基因在六项网络拓扑指标中的入选情况。入选次数为 6 表示该基因位于六项指标高排名列表的严格交集中。',
    tfAdvancedPlot:'TRRUST 预测调控网络。红色箭头表示激活，蓝色端线表示抑制，灰色虚线表示调控方向未知或证据冲突。靶基因的颜色表示表达变化方向。',
    networkPowerPlot:'各软阈值下的有符号无标度拟合度和平均连接度，标出实际使用的 β。',
    networkTree:'共表达特征聚类树及对应模块颜色。灰色表示未分配特征。',
    networkTrait:'模块特征基因与分组的相关性。P 值采用双侧检验，并在受检模块间进行 BH 校正。',
    networkHeat:'各样本的模块特征基因得分，按模块进行标准化。',
    venn:'两个去重基因列表及其共有基因的示意图。',
    expressionCorrelation:'两个表达特征的样本散点图，颜色表示组别。'+(current.expressionResult?.fit?'直线表示合并样本的最小二乘拟合。':''),
    mrPlot:'遗传效应估计值及其 95% 置信区间。',
    mrScatter:'工具变量对暴露及结局的效应估计。',
    mrFunnel:'单个工具变量效应估计值的漏斗图。',
    mrLeaveOneOut:'依次去除一个工具变量的逆方差加权敏感性分析。',
    colocPlot:'各共定位假设的后验概率。',
    colocRegionPlot:'区域关联的曼哈顿图。横轴表示染色体位置，纵轴表示两个性状的 −log₁₀ P 值。'
  };
  return captions[key]||null;
}
