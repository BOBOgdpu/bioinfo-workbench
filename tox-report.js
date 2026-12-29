'use strict';

function toxScopeLabel(scope,zh){
  const labels={
    all:['全部可映射到人类基因的记录','all records mappable to human genes'],
    human:['人源记录','human records only'],
    retained:['人源记录或高置信一对一同源证据','human records or high-confidence one-to-one orthologs']
  };
  return labels[scope]?.[zh?0:1];
}

function toxChemicalName(d,zh){
  if(!zh)return d.chemical;
  return d.scope==='experiment'?'聚苯乙烯微塑料':d.chemicalZh||d.chemical;
}

function toxScopeName(scope,zh){
  const names={
    all:['全部可映射','All mapped'],
    retained:['人源及同源','Human + orthologs'],
    human:['仅人源','Human only']
  };
  return names[scope][zh?0:1];
}

function toxSensitivityTable(d,zh){
  const header=zh?['证据与筛选规则','受检靶基因','交集 / 差异','单侧 P 值']:
    ['Evidence and screen','Measured targets','Shared / DE','One-sided P'];
  return [header,...d.screens.map(row=>{
    const method=row.screen==='BH'?'BH':zh?'原始 P':'nominal P';
    const label=toxScopeName(row.scope,zh)+' · '+method+(row.primary?' †':'');
    return [label,String(row.measured),row.shared+' / '+row.hits,row.p===null?'—':reportP(row.p)];
  })];
}

function toxSelectionText(s,zh){
  if(!s)return '';
  if(!zh)return s.result;
  if(!s.estimated)return '互补选样的敏感性分析无法估计，差异基因仅作探索性解释。';
  if(!s.total)return '主分析未检出差异基因，无法计算互补选样保留率。';
  return '每人保留一份标本，互补选择 A 和 B 的参照组与比较组样本数分别为 '+
    s.sizes.map(pair=>pair.join('/')).join(' 和 ')+'。两次与主分析同向且仍满足阈值的差异基因分别有 '+
    s.first+' 和 '+s.swapped+' 个，共同保留 '+s.both+'/'+s.total+'（'+percent(s.both,s.total)+'）。'+
    (s.exploratory?'共同保留率低于预设的 80%，该基因列表仅作探索性解释。':'');
}

function toxSummary(d){
  const node=$('toxResult');
  node.replaceChildren();
  const add=(line,tag='p')=>{
    const child=document.createElement(tag);
    child.textContent=line;
    node.append(child);
  };
  add(d.source+' · '+lng(toxChemicalName(d,true),d.chemical),'strong');
  const [ref,test]=lng(d.cohort.groupLabelsZh,d.cohort.groupLabels);
  add(test+' (n = '+d.nTest+') vs '+ref+' (n = '+d.nRef+')'+
    (d.cohort.repeated?lng(' · '+d.cohort.paired+' 名参与者提供配对样本',' · '+d.cohort.paired+' paired participants'):''));
  if(d.chemicalId){
    const link=document.createElement('a');
    link.href=toxCTDLink(d.chemicalId);
    link.target='_blank';
    link.rel='noopener';
    link.textContent='CTD · '+d.chemicalId;
    node.append(link,' · '+lng(toxScopeLabel(d.scope,true),toxScopeLabel(d.scope,false)));
    if(d.reportDate)add(lng('数据表版本 ','Report version ')+d.reportDate,'small');
  }
  add(lng(d.background+' 个可比基因中，'+d.degCount+' 个达到差异阈值，'+d.targetCount+' 个有化学物关联，交集为 '+d.overlap.length+' 个。',
    'Among '+d.background+' comparable genes, '+d.degCount+' passed the expression cutoffs and '+d.targetCount+' had chemical evidence. The sets share '+d.overlap.length+' genes.'));
  if(d.p!=null)add(lng('随机期望 '+d.expected.toFixed(1)+' 个，单侧 P '+reportP(d.p)+'。'+(d.p<.05?'交集高于随机期望。':'未检出超出随机期望的富集，后续网络仅作探索。'),
    'Expected '+d.expected.toFixed(1)+' under random overlap. One-sided P '+reportP(d.p)+'. '+(d.p<.05?'The overlap exceeded chance expectation.':'Enrichment was not detected. Network findings are descriptive.')));
  else if(!d.targetCount)add(lng('未匹配到该证据范围的靶基因，无法检验富集。请核对物种和基因标识。','No targets from this evidence scope were measured. Check species and gene identifiers before interpreting overlap.'));
  else add(d.degCount?lng('受检背景太小，未做交集富集检验。','Background too small for an overlap test.'):
    lng('没有基因达到主差异阈值，无法进行交集富集检验。','No genes passed the primary cutoffs, precluding an overlap test.'));
  if(d.chemicalId){
    add(lng('同一队列的交集数 · BH 校正 / 原始 P','Same-cohort overlap · BH / nominal P'),'strong');
    const counts=d.screens.filter(row=>row.screen==='BH').map(row=>{
      const nominal=d.screens.find(other=>other.scope===row.scope&&other.screen==='nominal');
      return toxScopeName(row.scope,lng(true,false))+' '+row.shared+' / '+nominal.shared;
    });
    add(counts.join(' · '));
    add(lng('后续分析使用所选证据范围下的 BH 交集。','Downstream analyses use the BH overlap in the chosen evidence scope.'),'small');
  }
  if(d.hubs.length)add(lng('网络候选基因 · ','Network candidates · ')+d.hubs.map(x=>displaySymbols(x.gene)).join(', '));
  if(d.edges.length&&!d.hubs.length&&!d.missing.includes('STRING and hub selection')){
    add(lng('Degree 与 MCC 前 '+d.cuts.top+' 名没有共同基因，已跳过依赖枢纽基因的分析。','No shared genes in the top '+d.cuts.top+' for degree and MCC. Hub-dependent analyses were skipped.'));
  }
  if(d.missing.includes('STRING and hub selection'))add(lng('未能完成网络筛选。请在运行记录中查看原因。','Network prioritization was incomplete. See the run log for details.'));
  const {runs,skip,cid,failures}=d.structures;
  if(d.structures.separate)add(lng('补充配体 · 苯乙烯二聚体（2,4-二苯基-1-丁烯）。评分仅适用于二聚体，不能外推至聚苯乙烯颗粒。','Supplementary ligand · 2,4-diphenyl-1-butene. Scores apply only to the dimer and cannot be extrapolated to polystyrene particles.'),'strong');
  if(skip)add(lng('已跳过对接。','Docking skipped. ')+lng(...skip));
  if(runs.length){
    add(lng('探索性对接 · ','Exploratory docking · ')+runs.length+'/'+d.hubs.length+' · PubChem CID '+cid,'strong');
    for(const {record:r,gene,best} of runs){
      const row=document.createElement('div'),score=document.createElement('b');
      row.className='tox-dock-row';
      score.textContent=best.toFixed(3)+' kcal/mol';
      row.append(gene+' · '+r.pdb+' '+r.chain,score);
      node.append(row);
      if(r.review.length)add(lng('需复核 · ','Review · ')+toxDockReview(r,lng(true,false)),'small');
    }
    if(runs.some(x=>x.record.prediction))add(lng('P2Rank 预测口袋置信度低，缺少重对接验证。','Low-confidence P2Rank sites have no redocking validation.'));
    if(runs.some(x=>x.record.blind))add(lng('盲对接未进行共晶配体重对接验证。评分仅供结构探索，位置偏移超过 5 Å 的结果需重点复核。','Blind searches lack native ligand redocking. Review shifts above 5 Å. Scores support structural exploration only.'));
  }
  for(const item of failures){
    const why=/^No eligible experimental PDB/.test(item.reason)?lng('未找到符合条件的实验结构。','No eligible experimental structure.'):item.reason;
    add(item.gene+' · '+why);
  }
  if(!failures.length&&d.missing.includes('Hub–pollutant docking'))add(lng('对接依赖加载失败，详见运行记录。','Docking resources unavailable. See the run log.'));
  if(d.degCount&&d.overlap.length<2)add(lng('交集不足 2 个基因，无法构建互作网络。','Fewer than two shared genes preclude a network.'));
  add(lng('本次结果来自一个队列。基因重叠无法确定个体暴露。','The analysis used a single cohort. Gene overlap cannot establish individual exposure.'));
}

function toxManuscript(d,r,composites,zh){
  const t=(cn,en)=>zh?cn:en;
  const {cohort}=d;
  const [reference,comparison]=t(cohort.groupLabelsZh,cohort.groupLabels);
  const sections=[];
  const section=(title,...lines)=>sections.push([title,...lines.filter(Boolean)]);
  const n=d.overlap.length,experiment=d.scope==='experiment',ctd=!['custom','experiment'].includes(d.scope);
  const chem=toxChemicalName(d,zh);
  const dock=d.structures;
  const {runs}=dock;
  const blind=runs.filter(x=>x.record.blind);
  const pockets=runs.filter(x=>!x.record.blind&&!x.record.prediction);
  const predicted=runs.filter(x=>x.record.prediction);
  const nmr=runs.filter(x=>x.record.experimentalMethod==='SOLUTION NMR');
  const ligand=dock.separate?t('苯乙烯二聚体 2,4-二苯基-1-丁烯','the styrene dimer 2,4-diphenyl-1-butene'):chem;
  const figRef=key=>{
    const i=composites.findIndex(g=>g.keys.includes(key));
    if(i<0)return '';
    const letter=figurePanelLetter(composites[i].keys.indexOf(key));
    return t('（图 '+(i+1)+letter+'）',' (Figure '+(i+1)+letter+')');
  };
  const networkIncomplete=d.missing.includes('STRING and hub selection');
  const ranked=d.edges.length>0&&!networkIncomplete;
  const names=d.hubs.map(h=>displaySymbols(h.gene)).join(t('、',', '));
  const significant=d.p!=null&&d.p<.05;
  const pText=x=>{
    if(x===0)return 'P '+reportP(x);
    const formatted=reportP(x);
    return x<.05&&formatted==='0.05'?'P < 0.05':'P = '+formatted;
  };
  const genes=count=>count===1?'1 gene':count+' genes';
  const result=!d.targetCount?t('未测得该证据范围中的靶基因，无法评估富集。','No target in the selected evidence scope was measured, precluding enrichment analysis.'):
    d.p==null?t(d.degCount?'受检背景不足，未进行富集检验。':'没有基因达到主差异阈值，未进行交集富集检验。',
    d.degCount?'The measured background was too small for an enrichment test.':'No gene met the primary thresholds, precluding an overlap test.'):
    t('随机期望为 '+d.expected.toFixed(2)+' 个，单侧检验 '+pText(d.p)+'。','The expected overlap was '+d.expected.toFixed(2)+' genes (one-sided '+pText(d.p)+').');
  const interpretation=d.p==null?'':significant?t('交集超过随机期望，为检验共同生物过程提供了候选基因。','The excess overlap identifies candidates for testing shared biological processes.'):
    t('当前数据不足以支持该基因集在比较中的特异富集。','The comparison provided insufficient evidence of enrichment for this signature.');
  const sensitivity=r.cohort.sensitivity;
  const retention=sensitivity?.estimated&&sensitivity.total?
    t('两种互补选样同向保留率为 '+percent(sensitivity.both,sensitivity.total)+'。','Both complementary selections retained '+percent(sensitivity.both,sensitivity.total)+' of differential genes in the same direction.'):'';
  const lm=d.immune.filter(x=>x.method==='LM22'),mcp=d.immune.filter(x=>x.method==='MCP-counter');
  const hits=rows=>rows.filter(x=>Number.isFinite(x.q)&&x.q<.05).sort((a,b)=>a.q-b.q);
  const lead=hits(lm)[0]||hits(mcp)[0],top=hits(d.terms)[0];
  const pairedEffect=d.immuneTest==='Paired t';
  const clustered=d.immuneTest==='Participant CR2';
  const effect=pairedEffect?lead?.within:clustered?lead?.delta:lead?.effect;
  const effectLabel=pairedEffect?t('配对均值差','paired mean difference'):
    clustered?t('按参与者计算的组间均值差','difference in group means across participants'):t('秩二列相关系数','rank-biserial effect');
  const effects=lead?t(lead.name+' 的'+(lead.method==='LM22'?'相对比例':'标记评分')+'在比较组'+(effect>0?'较高':'较低')+'（'+effectLabel+' '+fmt(effect)+'，BH 校正 '+pText(lead.q)+'）。',
    'The '+lead.name+' '+(lead.method==='LM22'?'fraction':'marker score')+' was '+(effect>0?'higher':'lower')+' in '+comparison+' ('+effectLabel+' '+fmt(effect)+', BH-adjusted '+pText(lead.q)+').'):'';
  const ref=reference+' (n = '+r.nA+')',test=comparison+' (n = '+r.nB+')';
  const scope=toxScopeLabel(d.scope,zh);
  const title=t(d.source+' 中'+comparison+'与'+reference+'的表达差异及其与'+chem+'相关基因的重叠',
    'Overlap between genes associated with '+chem+' and genes differentially expressed in '+comparison+' versus '+reference+' in '+d.source);
  section(title);
  const overlapCount=d.degCount?t(d.degCount+' 个差异基因中有 '+n+' 个与参考集重叠。',
    'We detected differential expression for '+genes(d.degCount)+' and found '+genes(n)+' in common with the reference set.'):'';
  section(t('摘要','Abstract'),[
    t('本研究在单个队列 '+d.source+' 中以 '+ref+' 为参照，检验 '+test+' 的差异基因与'+chem+'相关基因的重叠情况。',
      'In a single-cohort analysis of '+d.source+', we compared '+test+' with '+ref+' to test enrichment of genes associated with '+chem+'.'),
    cohort.paired?t('其中 '+cohort.paired+' 名参与者提供配对样本。',cohort.paired+' participants contributed specimens to both groups.'):'',
    overlapCount,result,retention,effects,interpretation,
    t('基因重叠本身不能确定个体暴露。','Gene overlap alone cannot establish individual exposure.')
  ].filter(Boolean).join(t('',' ')));
  section(t('引言','Introduction'),t('组织表达谱同时反映细胞组成和细胞内状态。将化学物相关基因与临床或实验分组的差异表达结果进行比较，可用于提出共同通路假设。由于热门基因的文献记录较多，单纯列出共有基因难以判断关联强度。','Tissue expression profiles reflect both cell composition and cell state. A comparison with chemical-associated genes can suggest shared processes, but extensively studied genes are more likely to have annotations. The length of a shared gene list alone is therefore difficult to interpret.'),
    t('借鉴 Zhang 等的网络毒理学研究设计，本研究检验'+chem+'相关基因与差异基因的交集是否超过随机期望。预设的次要分析包括共有基因的网络排序和样本免疫组成评估。','Adapting the network toxicology design of Zhang et al., we asked whether genes associated with '+chem+' overlapped the differential gene set more often than expected by chance. We prespecified network prioritization and immune profiling as secondary analyses.'));
  const model=modelLabel(r.method,zh);
  const fixed=r.method==='DESeq2'||/Fixed participant/i.test(r.fitInfo);
  const blockMethod=pythonPlan()
    ?'在 Python 中采用参与者分块的广义最小二乘模型，通过限制性最大似然估计个体内相关性，保留单次及重复取样。'
    :'limma 以参与者为区组估计组内相关性，保留单次及重复取样。';
  const pair=r.design.repeated?t('共有 '+r.design.paired+' 名参与者贡献两组样本。'+(fixed?'模型纳入参与者固定效应，以同一参与者内的组间差异估计对比。':blockMethod),
    r.design.paired+' participants contributed samples to both groups. '+(fixed?'The model included participant fixed effects and estimated the contrast within participants.':r.fitInfo)):
    t('按独立样本建模。'+(r.design.known?'':'缺少参与者编号，无法核查配对关系。'),'We modeled samples as independent.'+(r.design.known?'':' Participant identifiers were unavailable for checking repeated sampling.'));
  const preprocessing=r.method==='limma'?cohort.tcga?t('采用 log₂(TPM + 1) 表达值。','Expression was supplied as log₂(TPM + 1).'):geoMethodNote(state.geoImport,zh)||t('采用输入矩阵的对数表达值。','We analyzed the supplied log expression values.'):
    t('去除总计数小于 10 的特征。'+(r.method==='voom'?'以过滤前文库总量为基准，根据均值与方差的关系估计精度权重。':'使用 DESeq2 大小因子归一化。'),countProtocol(r));
  const reportVersion=d.reportDate||t('未标注日期','undated');
  const source=ctd?t('以化学物编号精确匹配比较毒理基因组数据库（CTD）中'+chem+'的条目（'+d.chemical+'，'+d.chemicalId+'）。数据来自'+(d.automatic?'自动载入的 CTD 化学物与基因互作索引':'用户提供的 CTD 化学物与基因互作表')+'，源表版本为 '+reportVersion+'。按 NCBI Gene ID 映射至 HGNC 批准符号。主分析纳入'+scope+'。高置信一对一同源映射涵盖小鼠、大鼠、斑马鱼和鸡（Ensembl 116）。',
    'We matched the exact identifier for '+chem+' ('+d.chemicalId+') in the Comparative Toxicogenomics Database (CTD). We used '+(d.automatic?'an automatically retrieved index derived from the CTD chemical–gene interaction report':'a supplied CTD chemical–gene interaction report')+' (report version '+reportVersion+'). We mapped NCBI Gene IDs to approved HGNC symbols. The primary analysis used '+scope+'. High-confidence one-to-one orthologs covered mouse, rat, zebrafish and chicken (Ensembl 116).'):
    experiment?t('独立参考来自 GSE307179 中聚苯乙烯微塑料处理 48 小时与未处理的 A549 细胞培养样本，每组 3 份。对蛋白编码基因使用 edgeR 表达过滤与 TMM 归一化、limma–voom 和经验贝叶斯检验，以 BH 校正 P < 0.05 定义应答。背景取两个实验受检符号的交集。','The independent reference comprised three polystyrene microplastic-treated and three untreated A549 cultures (48 h, GSE307179). We used edgeR expression filtering and TMM normalization, followed by limma–voom with empirical Bayes moderation. Reference genes passed BH-adjusted P < 0.05. The universe was restricted to symbols tested in both experiments.'):
    t('用户指定的化学物基因集来自 '+d.origin+'。合并重复的人类基因符号。','The prespecified chemical gene list was supplied from '+d.origin+'. Duplicate human symbols were collapsed.');
  const immuneMethods=d.immune.length?t((lm.length?'将 '+d.matched+' 个匹配标记以线性尺度输入 LM22 ν-SVR，分别以 ν 为 0.25、0.50、0.75 拟合，选用归一化后误差最小的非负系数估计相对组成。':'')+(mcp.length?'对至少覆盖 5 个标记且覆盖率达到 20% 的 MCP-counter 集合计算平均表达。':'')+'组间检验采用 '+({'Wilcoxon rank sum':'Wilcoxon 秩和检验','Participant CR2':'参与者聚类稳健检验（CR2）','Paired t':'配对 t 检验'}[d.immuneTest]||d.immuneTest)+'，每种方法单独做 BH 校正。'+(pairedEffect?'配对均值差为同一参与者比较组与参照组的差值均值，另列配对符号秩效应。':'另以秩二列相关系数描述组间秩差。')+(d.quality?'另用外部 CIBERSORT 置换 P < 0.05 的样本复算 LM22 对比。':''),
    (lm.length?'A CIBERSORT-style linear ν-SVR used '+d.matched+' matched LM22 genes on the linear scale. We retained the lowest-error normalized nonnegative estimate across ν values of 0.25, 0.50 and 0.75. ':'')+(mcp.length?'We averaged expression for MCP-counter signatures with at least five measured markers and 20% coverage. ':'')+'We used '+d.immuneTest+' tests with separate BH adjustment by method.'+(pairedEffect?' We report mean within-participant differences and tabulate signed-rank effects.':' Rank-biserial effects summarize group ranks descriptively.')+(d.quality?' We repeated LM22 contrasts in samples with externally supplied CIBERSORT permutation P < 0.05.':'')):'';
  const provider=cohort.sourceType==='gdc'?'NCI Genomic Data Commons':'UCSC Xena GDC Hub';
  const inputSource=cohort.tcga?
    t('从 '+provider+' 获取 '+d.source+' 的 STAR TPM 数据，保留蛋白编码基因。样本条码的 01 和 11 分别标记原发肿瘤与正常组织。按条码前 12 位识别同一参与者。',
      'We used protein-coding genes from the '+d.source+' STAR TPM matrix distributed by '+provider+'. TCGA specimen codes 01 and 11 denote primary tumor and solid normal tissue. The first 12 barcode characters identify the participant.'):
    cohort.sourceType==='upload'?t('使用用户提供的表达矩阵与本次确认的样本分组。','We used a supplied expression matrix and the confirmed specimen assignments.'):'';
  const sampling=cohort.sourceType==='gdc'?
    t('下载时优先选择完整配对，每组至多 '+cohort.groupCap+' 份，实际载入 '+cohort.loaded+' 份样本。'+(cohort.failedDownloads?cohort.failedDownloads+' 份样本文件下载失败。':''),
      'The GDC query prioritized complete pairs with a cap of '+cohort.groupCap+' specimens per group. We loaded '+cohort.loaded+' samples.'+(cohort.failedDownloads?' Failed downloads accounted for '+cohort.failedDownloads+' exclusions.':'')):'';
  const repeatedScores=clustered||pairedEffect?t('先按参与者和分组分别平均重复测量。'+(clustered?'组间均值差采用参与者聚类稳健标准误及 Satterthwaite 自由度。':'')+
    (clustered&&cohort.paired>1?'另以完整配对为子集进行配对 t 检验，单独做 BH 校正。':''),
    'We averaged replicate measurements within each participant and group.'+(clustered?' For mean differences we used participant-clustered CR2 standard errors and Satterthwaite degrees of freedom.':'')+
    (clustered&&cohort.paired>1?' Paired t tests in the complete-pair subset were adjusted separately by BH.':'')):'';
  section(t('方法','Methods'),
    [inputSource,sampling].filter(Boolean).join(t('',' ')),
    t('从 '+d.source+' 的 '+cohort.eligible+(cohort.sourceType==='gdc'?' 份可选样本':' 份输入样本')+'中纳入 '+cohort.specimens+' 份，比较 '+test+' 与 '+ref+'。较小组占 '+r.cohort.minorityPercentage+'。'+preprocessing+pair+'采用 '+model+' '+r.version+' 进行差异分析。','We included '+cohort.specimens+' of '+cohort.eligible+(cohort.sourceType==='gdc'?' eligible':' input')+' specimens from '+d.source+' and compared '+test+' with '+ref+'. The smaller group accounted for '+r.cohort.minorityPercentage+'. '+preprocessing+' '+pair+' We fitted differential expression models using '+model+' '+r.version+'.'),
    sensitivity?t('互补选样分析每次每人保留一份标本，第二次切换配对组织或组内重复样本。以两次均达阈值且方向与主分析一致的基因比例评价稳健性，预设阈值为 80%。',
      'Two complementary sensitivity analyses retained one specimen per participant, switching paired tissues or same-group replicates between selections. We prespecified 80% retention in both analyses with concordant directions as a stability criterion.'):'',
    d.profile.grouping?.startsWith('GEO · ')?t('根据 GEO 的“'+d.profile.grouping.slice(6)+'”字段自动识别两组，对照样本作为参照。','Groups were identified from the GEO field “'+d.profile.grouping.slice(6)+'”, with controls as the reference.'):
      d.profile.grouping==='Bundled primary vs normal contrast'?t('按预设比较原发黑色素瘤和正常皮肤，排除转移灶。','The preset contrast compared primary melanoma with normal skin and excluded metastases.'):'',
    t('在受检特征中使用 Benjamini–Hochberg（BH）校正。去除无符号及多义映射，每个基因以原始 P 值最小的特征代表。以 BH 校正 P < '+r.alpha+' 且 |log₂FC| ≥ '+r.effect+' 筛选表达变化，另列原始 P 值筛选结果。','We controlled multiplicity across tested features using the Benjamini–Hochberg (BH) procedure. We excluded ambiguous and unmapped features and represented each gene with the feature having the smallest nominal P value. The primary screen required BH-adjusted P < '+r.alpha+' and |log₂FC| ≥ '+r.effect+'. A sensitivity analysis used nominal P at the same cutoff.'),
    source+' '+(d.p==null?t('本次比较可评估 '+d.background+' 个唯一基因。','The eligible universe comprised '+d.background+' unique genes.'):t('以 '+d.background+' 个唯一基因为背景，采用单侧超几何检验。','We used a one-sided hypergeometric test against '+d.background+' unique eligible symbols.')),
    ctd?t('在同一受检背景内，分别按全部可映射、人源及高置信同源、仅人源三种证据范围，交叉比较 BH 和原始 P 值筛选结果。仅主分析的交集用于下游筛选。其余单侧检验用于描述结果对筛选条件的敏感性。',
      'Within the same cohort and measured universe, we compared BH and nominal screens for all mapped records, human plus high-confidence orthologous records, and human records alone. Only the primary intersection entered downstream selection. Additional one-sided tests were descriptive sensitivity analyses.'):'',
    d.terms.length?t('在同一背景中检验交集基因的 GO（2023 年）与 KEGG（2021 年）过度代表性，各库分别做 BH 校正。','We tested shared genes for overrepresentation in GO (2023) and KEGG (2021) using the same universe and adjusted P values separately within each library.'):'',
    d.networkSource?t('采用 '+d.networkSource+'，保留联合评分 ≥ '+d.cuts.score+' 的边。','We retained links with combined score ≥ '+d.cuts.score+' in '+d.networkSource+'.'):'',
    ranked?t('取度和最大团中心性（MCC）各前 '+d.cuts.top+' 名的交集，同分按基因符号排序。按名次和、度排名依次优选至多 8 个候选基因，便于展示。','We intersected the top '+d.cuts.top+' genes by degree and maximal clique centrality (MCC), breaking metric ties alphabetically. We prioritized up to eight by rank sum and then degree rank for display.'):'',
    d.hubs.length?t('检索人类 TRRUST v2 的对应靶基因记录。','We queried human TRRUST v2 for target annotations.'):'',
    [immuneMethods,repeatedScores].filter(Boolean).join(t('',' ')),
    d.correlations.length?t((r.design.repeated?'先对每名参与者的重复测量取均值。':'')+'计算基因表达与 LM22 相对比例的 Spearman 相关，以双侧 t 近似检验并在全部可估计组合中做 BH 校正。',(r.design.repeated?'We averaged repeated samples within participant. ':'')+'We computed Spearman correlations between hub expression and LM22 fractions and applied a two-sided t approximation with BH adjustment across estimable pairs.'):'',
    t('统计计算使用 '+r.runtime+'。次要分析中的多重检验以 BH 校正 P < 0.05 为判据。','Statistical analyses used '+r.runtime+'. Secondary test families used BH-adjusted P < 0.05.'),
    runs.length?{heading:t('分子对接方法','Molecular docking')}:null,
    runs.length&&dock.separate?t('聚苯乙烯相关基因用于网络筛选。该聚合物缺少唯一的小分子结构，因此另行选用曾在聚苯乙烯制品中检出的苯乙烯二聚体进行补充结构探索。','The network retained the polystyrene gene set. As the polymer lacks a unique small-molecule structure, we examined a styrene dimer identified in polystyrene products in a separate structural analysis.'):'',
    runs.length?t('将优选基因映射至人类 UniProt 条目，按 PDB 链核对实验结构。去除水和异源分子后，用 Open Babel 3.1.1 在名义 pH 7.4 下处理刚性受体和'+ligand+'的 PubChem 三维构象（CID '+dock.cid+'），赋予 Gasteiger 电荷。AutoDock Vina 1.2.7 的主分析种子为 2026，搜索强度为 8，评估预算为 100,000，最多保留 9 个构象。',
      'We mapped prioritized genes to human UniProt entries and verified experimental PDB chains. After removing waters and heteroatoms, we prepared rigid receptors and the PubChem conformer of '+ligand+' (CID '+dock.cid+') with Open Babel 3.1.1 at nominal pH 7.4 using Gasteiger charges. AutoDock Vina 1.2.7 used seed 2026, exhaustiveness 8, an evaluation budget of 100,000 and up to nine poses.'):'',
    blind.length?t('盲搜框覆盖所选结构各轴并向两侧各扩展 6 Å。','Blind search boxes covered the receptor coordinates with a 6 Å margin on each side.'):'',
    predicted.length?t('实验结构超出全蛋白搜索范围时，若有匹配同一受体坐标的 P2Rank 2.5.1 预测，则以排名第一的预测口袋为中心设置边长 24 Å 的立方搜索框。','For oversized structures with matching P2Rank 2.5.1 predictions, we centered a 24 Å cube on the first-ranked pocket in the verified receptor coordinate frame.'):'',
    nmr.length?t(nmr.map(x=>x.gene).join('、')+' 仅取溶液核磁共振结构集合的第一个模型。','We used only the first model of the solution NMR ensemble for '+nmr.map(x=>x.gene).join(', ')+'.'):'',
    blind.length||predicted.length?t('对无共晶配体的结构，以种子 4319 复算并比较两次首位构象的重原子质心。距离超过 5 Å 标记为需复核，主评分始终取第一次结果。','For receptors without an eligible native ligand we attempted a second search with seed 4319. Shifts above 5 Å between top-pose heavy-atom centroids prompted review. The first seed defined the primary score.'):'',
    pockets.length?t('有合适共晶配体时，以其重原子质心为搜索中心，在同一框中重对接共晶配体，按受体坐标系中的重原子 RMSD 评价一致性。','For eligible co-complexes, we centered the box on the native ligand heavy-atom centroid and redocked that ligand to determine heavy-atom RMSD in the receptor frame.'):'',
    d.dock.length?t('根据转录因子符号匹配外部对接结果，每个转录因子和配体保留一个代表构象。','We matched supplied docking results to linked factors by gene symbol, using one representative pose per factor and ligand.'):'' );
  const groups=[];
  for(const key of new Set(d.terms.map(x=>x.library))){
    const terms=d.terms.filter(x=>x.library===key);
    groups.push(key+' '+hits(terms).length+'/'+terms.length);
  }
  const link=hits(d.correlations)[0],tfCount=new Set(d.tf.map(x=>x.tf)).size;
  const flagCount=r.pcaFlags.filter(Boolean).length;
  const flagNote=flagCount===0?'Principal component analysis flagged no samples for review.':
    flagCount===1?'We retained the one sample flagged by principal component analysis.':
    'We retained all '+flagCount+' samples flagged by principal component analysis.';
  section(t('结果','Results'),
    t('从 '+r.rows.length+' 个受检特征得到 '+advancedGenes(r).length+' 个唯一基因符号，其中 '+r.mapping.up+' 个上调、'+r.mapping.down+' 个下调。'+(flagCount?'PCA 标记 '+flagCount+' 份需复核的样本，主分析保留了这些样本。':'PCA 未标记离群样本。'),
      'The '+r.rows.length+' tested features mapped to '+advancedGenes(r).length+' unique symbols. Expression increased for '+genes(r.mapping.up)+' and decreased for '+genes(r.mapping.down)+'. '+flagNote),
    toxSelectionText(sensitivity,zh),
    t('参考集中的 '+d.targetCount+'/'+d.sourceCount+' 个基因可在本次比较中检验。'+overlapCount+(n>1?'其中 '+d.overlap.filter(x=>x.fc>0).length+' 个在比较组表达较高。':'')+result,
      'We measured '+d.targetCount+' of '+d.sourceCount+' reference genes. '+overlapCount+(n>1?' Higher expression in the comparison group accounted for '+d.overlap.filter(x=>x.fc>0).length+' of these overlaps.':'')+' '+result),
    n===1?t('唯一的交集基因为 ','The sole shared gene was ')+displaySymbols(d.overlap[0].gene)+' (log₂FC = '+fmt(d.overlap[0].fc)+t('，BH 校正 ',', BH-adjusted ')+pText(d.overlap[0].q)+t(')。',').'):'',
    ctd?'':t('以原始 P 值筛选时交集为 '+d.nominal+' 个。','The nominal screen yielded an overlap of '+genes(d.nominal)+'.'));
  if(ctd)section(t('单队列敏感性分析','Single-cohort sensitivity analyses'),
    {table:toxSensitivityTable(d,zh)},
    t('† 为预设主分析。分母为达到该行表达筛选阈值的基因数。横线表示无法检验。',
      '† Prespecified primary screen. The denominator counts genes passing each expression threshold. A dash denotes an inestimable test.'));
  section(t('下游分析','Downstream analyses'),
    experiment&&n?t('其中 '+d.concordant+'/'+n+' 个交集基因在本次对比与体外处理相对对照的变化方向相同。',d.concordant+' of '+n+' shared genes changed in the same direction as in the treated versus untreated cultures.'):'',
    groups.length?t('各库达到显著性阈值的条目数与检验总数分别为 '+groups.join('、')+'。'+(top?'校正 P 值最小的条目为 '+top.term+'（'+top.count+' 个交集基因，BH 校正 '+pText(top.q)+'）。':'未检出符合预设阈值的条目。'),
      'Counts of terms meeting the adjusted threshold relative to terms tested were '+groups.join(', ')+'. '+(top?'The leading term was '+top.term+' ('+genes(top.count)+' in common, BH-adjusted '+pText(top.q)+').':'No term met the adjusted threshold.')):'',
    n<2?t('主交集不足 2 个基因，未构建互作网络。','The primary intersection contained fewer than two genes, precluding a network analysis.'):
    networkIncomplete?t('网络优选未完成，无法判断两种中心性排名的交集。','Network prioritization was incomplete, so the intersection of the two centrality rankings could not be assessed.'):
    d.networkSource&&!d.edges.length?t('在设定的 STRING 评分阈值下未检出符合条件的关联。','No STRING associations met the selected score cutoff.'):
    ranked?t('网络中有 '+d.edges.length+' 条关联，两个排名共有 '+d.candidates.length+' 个候选。'+(names?'优选基因为 '+names+'。':'未选出共同枢纽。')+(d.candidates.length>8?'其余基因因展示上限而列入完整排名表。':''),
      'The network contained '+d.edges.length+' links. The two rankings shared '+genes(d.candidates.length)+'. '+(names?'We prioritized '+names+'.':'No shared hub was selected.')+(d.candidates.length>8?' Additional genes exceeding the display cap are retained in the complete ranking table.':'')):'',
    d.immune.length?t('免疫组间差异通过校正的数量为 '+[lm.length?'LM22 '+hits(lm).length+'/'+lm.length:'',mcp.length?'MCP-counter '+hits(mcp).length+'/'+mcp.length:''].filter(Boolean).join('、')+'。'+effects,
      'Immune differences meeting the adjusted threshold comprised '+[lm.length?hits(lm).length+' of '+lm.length+' LM22 fractions':'',mcp.length?hits(mcp).length+' of '+mcp.length+' MCP-counter signatures':''].filter(Boolean).join(' and ')+'. '+effects):'',
    d.quality?t('在通过外部质控的 '+d.quality.n+' 份样本中，'+d.quality.count+' 类细胞仍达到显著性阈值。','In the '+d.quality.n+' samples passing external quality control, '+d.quality.count+' cell types met the significance criterion.'):'',
    d.correlations.length?t('基因与免疫细胞相关性有 '+hits(d.correlations).length+'/'+d.correlations.length+' 对通过校正。'+(link?'其中 '+link.gene+' 与 '+link.name+' 的 ρ = '+fmt(link.rho)+'，BH 校正 '+pText(link.q)+'。':''),
      hits(d.correlations).length+' of '+d.correlations.length+' gene–cell correlations passed correction. '+(link?'For '+link.gene+' and '+link.name+', ρ = '+fmt(link.rho)+' (BH-adjusted '+pText(link.q)+').':'')):'',
    d.hubs.length&&!d.missing.includes('TF–hub annotations')?t('TRRUST 中共有 '+tfCount+' 个转录因子涉及 '+d.tf.length+' 条与优选基因的注释关系，'+d.tf.filter(x=>x.mode==='Unknown').length+' 条方向未确定。','TRRUST linked '+tfCount+' transcription factors to the selected genes through '+d.tf.length+' annotations, including '+d.tf.filter(x=>x.mode==='Unknown').length+' with unresolved direction.'):'',
    d.dock.length?t('外部对接记录中与当前转录因子匹配的代表构象如下。','Imported representative poses for the linked transcription factors are listed below.'):'',
    ...d.dock.map(x=>[x.tf,x.pdb,x.ligand,x.method,x.score+' kcal/mol'].join(' · ')));
  if(runs.length){
    const repeated=runs.filter(x=>x.record.repeat);
    const displaced=repeated.filter(x=>x.record.repeat.centroidShift_A>5);
    section(t('结构探索','Exploratory docking'),
      t('对 '+d.hubs.length+' 个候选中的 '+runs.length+' 个受体完成了'+ligand+'对接'+figRef('tox-dock-scores')+'。表中列出首位构象的 Vina 评分（kcal/mol）和复算结果。',
        'Docking of '+ligand+' yielded poses for '+runs.length+' of '+d.hubs.length+' prioritized proteins'+figRef('tox-dock-scores')+'. The table reports top-pose Vina scores in kcal/mol and repeat checks.'),
      {table:[t(['蛋白 · PDB（链）','主评分','复算','质心偏移 / 重对接'],['Target · PDB (chain)','Primary','Repeat','Shift or redocking']),
        ...runs.map(({record:r,gene,best,validation})=>[gene+' · '+r.pdb+' ('+r.chain+')',best.toFixed(3),r.repeat?.score.toFixed(3)??'—',
          r.repeat?t('偏移 ','Shift ')+r.repeat.centroidShift_A.toFixed(2)+' Å':validation.rmsd.length?'RMSD '+validation.rmsd[0].toFixed(2)+' Å':t('未验证','Unverified')])]},
      repeated.length?t('在 '+repeated.length+' 个完成复算的受体中，'+(displaced.length?displaced.map(x=>x.gene).join('、')+' 的质心偏移超过复核阈值，预测位置对种子敏感。':'均未超过预设的位置偏移复核阈值。'),
        'We repeated the search for '+repeated.length+' receptor'+(repeated.length===1?'':'s')+'. '+(displaced.length?'The top pose shifted beyond the review threshold for '+displaced.map(x=>x.gene).join(' and ')+', indicating seed-sensitive localization.':'All centroid shifts fell within the review threshold.')):'',
      predicted.length?t('预测口袋置信度低，未完成共晶配体重对接。以下为 P2Rank 输出的位点概率。','The predicted sites had low confidence and lacked native-ligand redocking. P2Rank site probabilities were as follows.')+' '+predicted.map(x=>x.gene+' ('+x.record.prediction.probability+')').join(', ')+'.':'',
      ...runs.filter(x=>x.record.deletions).map(({gene,record:v})=>gene+t(' 使用缺失构建体，缺失的 UniProt 残基为 ',' used a deletion construct lacking UniProt residues ')+v.deletions[0]+'–'+v.deletions.at(-1)+'.'),
      ...runs.filter(x=>x.record.warning||x.record.repeatError||x.validation.rmsd[0]>2).map(x=>x.gene+' · '+toxDockReview(x.record,zh)));
  }
  if(dock.error)section(t('结构可用性','Structure availability'),t('对接依赖加载或核验失败，未生成评分。','Docking resources could not be loaded or verified. No scores were generated.'));
  if(dock.skip)section(t('结构适用性','Structural eligibility'),t('已跳过自动对接。','We omitted automated docking. ')+t(...dock.skip));
  const human=d.screens.find(row=>row.scope==='human'&&row.screen==='BH');
  const all=d.screens.find(row=>row.scope==='all'&&row.screen==='BH');
  section(t('讨论','Discussion'),
    !d.degCount?t('校正后未检出差异基因。样本量和效应阈值限制了检出能力，原始 P 值筛选结果仅供探索。',
      'No genes passed the adjusted screen. Sample size and the effect threshold limit detection. The nominal screen serves only to explore threshold sensitivity.'):
    d.p==null?t('受检基因范围限制了对背景重叠程度的判断。','Limited gene coverage precluded inference about enrichment.'):
    t('化学物注释覆盖可比背景的 '+percent(d.targetCount,d.background)+'。交集为随机期望的 '+(n/d.expected).toFixed(2)+' 倍。'+
      (significant?'这一信号提示两类基因可能涉及共同过程。':'尚未检出显著富集，次要分析仅用于提出假设。'),
      'Chemical annotations covered '+percent(d.targetCount,d.background)+' of the measured universe. The overlap was '+(n/d.expected).toFixed(2)+' times its expectation. '+
      (significant?'This excess suggests shared processes.':'Evidence of enrichment was limited, so secondary analyses are exploratory.')),
    human&&all&&human.shared<all.shared?t('全部映射记录中的 '+(all.shared-human.shared)+' 个交集基因缺少直接人源注释，跨物种证据影响了候选范围。',
      'Direct human evidence was absent for '+(all.shared-human.shared)+' of the '+all.shared+' shared genes in the all-species BH screen. Species coverage therefore affected the candidate set.'):'',
    top?t('交集基因中的 '+top.term+' 注释提示可进一步核对该过程的表达方向与细胞来源。','The annotation of shared genes to '+top.term+' motivates evaluation of the direction and cellular origin of this signal.'):'',
    names?t('网络优选的 '+names+' 在相互关联的基因中居于相对中心位置。研究较多的蛋白往往连接更多，因而应结合组织特异表达和实验数据评价这一排序。','The network prioritization of '+names+' reflects connectivity among proteins in the overlap. Well-studied proteins tend to have more annotated interactions, making tissue-specific expression and experimental evidence important for interpreting these rankings.'):'',
    lead?t(lead.name+' 的变化提示样本的细胞组成可能影响整体表达信号。可在分选细胞或单细胞参考中检验对应基因是否仍有差异。','The difference involving '+lead.name+' suggests that sample composition may contribute to the bulk expression signal. Cell-resolved measurements could distinguish changes in cell abundance from changes within a cell type.'):'');
  section(t('局限性','Limitations'),
    t('本次比较来自单一队列。基因集重叠无法确定个体暴露、直接结合或疾病因果关系。结果依赖注释覆盖率与筛选阈值。','This single-cohort analysis cannot determine individual exposure, direct binding or disease causation. Results depend on annotation coverage and thresholds.'),
    cohort.tcga||cohort.hasClinicalAnnotations?t((cohort.hasClinicalAnnotations?'组织学或亚型信息仅做描述性统计。':'缺乏组织学或亚型信息。')+'未校正潜在亚型差异，合并结果不能确定各亚型的共同机制。',
      (cohort.hasClinicalAnnotations?'Histology or subtype annotations were summarized descriptively.':'Histology and subtype annotations were unavailable.')+' The pooled contrast did not adjust for subtype and cannot establish a shared mechanism across subtypes.'):'',
    r.cohort.minor/r.indices.length<.1?t('较小组占比低于 10%，检验功效和估计精度有限。','The smaller group represented less than 10% of samples, limiting power and precision.'):'',
    cohort.sourceType==='geo'&&d.source===toxDemo?t('该队列的正常肝组织与病例活检来自不同渠道，样本来源可能与疾病状态混杂。','Control liver tissue and case biopsies came from different sources, so procurement may be confounded with disease status.'):'',
    ctd?t('CTD 注释可涉及不同实验模型、共同暴露和剂量。'+chem+'相关基因的记录未必反映目标组织在特定剂量下的应答，文献覆盖差异也会影响交集。','CTD annotations may span different experimental models, co-exposures and doses. Associations for '+chem+' may not transfer to the tissue and exposure conditions of interest. Uneven literature coverage can also influence the overlap.'):'',
    experiment?t('参考选自具有可检出应答的公开实验。A549 细胞系的体外应答及处理条件限制了向其他组织的外推。','We selected an experiment with a detectable response among public studies. Transferability is limited by the A549 cell model and exposure conditions.'):'',
    lm.length?t('LM22 为相对组成估计，采用独立 ν-SVR 实现。'+(d.quality?'质控来自另行提供的文件。':'缺少外部置换检验质控子集。'),'LM22 estimates are relative and use an independent ν-SVR implementation. '+(d.quality?'Quality scores were supplied separately.':'No external permutation-filtered subset was available.')):'',
    runs.length?t('对接评分用于提出结构假设，无法据此确定实验亲和力、受体特异性或毒性。结构仅代表所选链的已解析区域，未建模的残基和构象变化会影响结果。','Docking scores generate structural hypotheses. They cannot establish measured affinity, selectivity or toxicity. The models cover only resolved regions of selected chains and omit receptor flexibility.'):'',
    runs.length&&dock.separate?t('二聚体的预测构象仅适用于该小分子，不能据此推断聚苯乙烯颗粒与蛋白的结合。','The dimer poses apply only to the modeled small molecule and cannot establish particle–protein binding.'):'',
    blind.length?t('盲搜覆盖较大的空间，采样可能不充分。'+blind.map(x=>x.gene).join('、')+' 缺少合适的共晶配体，未做重对接验证。','Large blind search boxes may be undersampled. No redocking validation was available for '+blind.map(x=>x.gene).join(', ')+' because the structures lacked a suitable native ligand.'):'',
    ...dock.failures.map(x=>x.gene+(/^No eligible experimental PDB/.test(x.reason)?
      t(' 未检索到符合条件的实验结构，未计算评分。',' lacked an eligible experimental structure in the search and was not scored.'):
      t(' 未获得可用的对接构象。',' yielded no usable docking pose.'))),
    d.dock.length?t('对接分数为外部计算结果，仅用于提出结构假设。','Externally supplied docking scores support structural hypotheses only.'):'',
    d.background<MIN_ORA_BACKGROUND?t('可比背景小于 '+MIN_ORA_BACKGROUND+' 个基因，省略交集显著性与通路富集检验。','The eligible universe was smaller than '+MIN_ORA_BACKGROUND+' genes. We omitted overlap and pathway tests.'):'',
    d.missing.length?t('缺少可解释输出的步骤包括 ','Unavailable analyses included ')+d.missing.join(', ')+'.':'');
  section(t('结论','Conclusion'),d.p==null?
    t('在预设条件下，'+d.source+' 中的'+chem+'相关基因富集问题仍待回答。','Enrichment of '+chem+' annotations in '+d.source+' remains unresolved under the prespecified criteria.'):
    t(d.source+' 中有 '+n+' 个差异基因与'+chem+'参考集重叠。'+interpretation+(names?'网络分析优先筛出 '+names+'。':''),
      'In '+d.source+', '+genes(n)+' overlapped the '+chem+' reference set after differential screening. '+interpretation+(names?' Network screening prioritized '+names+'.':'')));
  const ctdAttribution=ctd?t('CTD 化学物与基因互作数据来自美国缅因州索尔兹伯里湾 MDI 生物实验室及北卡罗来纳州罗利市北卡罗来纳州立大学。','Curated chemical–gene interactions came from the Comparative Toxicogenomics Database (CTD), MDI Biological Laboratory, Salisbury Cove, Maine, and NC State University, Raleigh, North Carolina. ')+
    'https://ctdbase.org/ '+t('本地分析日期为 ','Local analysis date: ')+new Date().toLocaleDateString(zh?'zh-CN':'en-GB',{year:'numeric',month:'long',day:'numeric'})+t('。','. '):'';
  section(t('数据与代码','Data and code'),cohort.url||d.source,
    ctd?chem+' · CTD '+d.chemicalId+' · '+toxCTDLink(d.chemicalId):d.origin,ctdAttribution,
    runs.length?'PubChem CID '+dock.cid+' · https://pubchem.ncbi.nlm.nih.gov/compound/'+dock.cid:'',
    runs.length&&dock.separate?dock.reference:'',
    predicted.length?'P2Rank 2.5.1 · https://github.com/rdk/p2rank/releases/tag/2.5.1 · doi:10.1186/s13321-018-0285-8':'',
    ...runs.map(x=>x.gene+' · UniProt '+x.record.accession+' · '+(x.record.experimentalMethod==='SOLUTION NMR'?'NMR, model 1':x.record.resolution_A+' Å')+' · https://www.rcsb.org/structure/'+x.record.pdb),
    'https://github.com/BOBOgdpu/bioinfo-workbench/tree/pages-v63');
  section(t('图注','Figure Legends'),...composites.map((g,i)=>t('图 '+(i+1)+'。'+g.zh,'Figure '+(i+1)+'. '+g.en)));
  const keys=[cohort.sourceType==='geo'&&'geo',r.method,'bh',d.terms.length&&'go',d.terms.length&&'kegg',d.networkSource&&'ppi',
    d.hubs.length&&'hub',lm.length&&'cibersort',mcp.length&&'immune',d.tf.length&&'tf',runs.length&&'vina'];
  section(t('参考文献','References'),'Zhang L, Wu J, Ren Y, et al. Integration of network toxicology and transcriptomic data: exploring molecular associations between polystyrene microplastics exposure and metabolic dysfunction-associated steatohepatitis. Environ Pollut. 413, 129582. '+toxPaper,ctd?toxCitation+' CTD, MDI Biological Laboratory and NC State University. MeSH/PMID records from MEDLINE/PubMed, US National Library of Medicine.':'',...keys.map(k=>papers[k]).filter(Boolean));
  return sections;
}

function toxDockReview(record,zh){
  if(!zh)return record.review.join(', ');
  return [record.prediction&&'P2Rank 低置信预测位点（'+record.prediction.probability+'）',
    record.experimentalMethod==='SOLUTION NMR'&&'仅使用首个 NMR 模型',record.deletions&&'缺失构建体',
    record.warning&&'受体芳香性识别警告',record.repeatError&&'复算失败',
    record.repeat?.centroidShift_A>5&&'质心偏移 '+record.repeat.centroidShift_A.toFixed(2)+' Å',
    record.redocking.rmsd[0]>2&&'重对接 RMSD 超过 2 Å'].filter(Boolean).join('，');
}
