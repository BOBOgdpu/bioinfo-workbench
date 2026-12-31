'use strict';

function protocolAbstractMethods({completed,hasModule,repeated,fullyPaired,stars,primary,trrust,drugs}){
  const immune=completed('Immune composition');
  const network=completed('STRING and topology intersection');
  const steps=[];
  if(immune)steps.push('estimated relative immune cell fractions using LM22');
  if(hasModule)steps.push('identified phenotype-associated co-expression modules');
  if(network)steps.push('ranked overlapping genes by their centrality in the STRING network');
  const sentences=[];
  const describe=items=>{
    const verbs=items.filter(Boolean);
    if(verbs.length)sentences.push('We '+new Intl.ListFormat('en').format(verbs)+'.');
  };
  describe(steps);
  if(repeated&&immune&&completed('WGCNA module ∩ DEG'))
    sentences.push('Tests of immune fractions and module associations used '+(fullyPaired?'paired contrasts.':'participant-clustered inference.'));
  if(stars===1)describe([trrust&&'tested enrichment of TRRUST targets',drugs&&'queried DGIdb for drug interactions']);
  if(stars===2){
    describe([completed('Internal bootstrap stability')&&'resampled the cohort to assess expression differences for fixed hubs',
      completed('Full-pipeline bootstrap feature selection')&&'repeated the screening procedure to estimate selection frequencies']);
    if(completed('Hub-stratified GSVA'))sentences.push('GSVA scores were compared between high and low hub expression groups.');
  }
  if(stars===3&&primary)sentences.push('Stratified five-fold cross-validation of the ridge logistic model included feature selection within each training fold.');
  return sentences.length?' '+sentences.join(' '):'';
}

// Paragraphs follow the scientific argument. Never combine references, figure
// captions, declarations or material belonging to different subheadings.
function englishParagraphs(sections){
  return sections.map(([title,...lines])=>{
    if(title==='Abstract')return [title,lines.join(' ').replace(
      /Full cohort \(n = (\d+)\): (\d+) of (\d+) contrasts met BH-adjusted P /g,
      'Across the full cohort (n = $1), $2 of $3 hub-stratified GSVA contrasts met BH-adjusted P '
    )];
    if(!['Methods','Results','Discussion','Supplementary analyses'].includes(title))return [title,...lines];
    const out=[title];
    let paragraphs=[],words=0;
    function flush(){
      if(!paragraphs.length)return;
      const prior=out.at(-1);
      const shortTail=words<35&&out.length>1&&typeof prior==='string'&&prior.split(/\s+/).length+words<=185;
      if(shortTail)out[out.length-1]+=' '+paragraphs.join(' ');
      else out.push(paragraphs.join(' '));
      paragraphs=[];
      words=0;
    }
    // Adjacent ORA records use the same test and background. Keep every
    // citation, but state the shared procedure only once.
    const prose=[];
    const ora=/^We tested ([\d,]+) differential genes against ([\d,]+) measured symbols using one-sided hypergeometric tests with BH correction across eligible (.+?) terms\. Enrichment provided functional context only\.? ((?:\[\d+\]\s*)+)\.?$/;
    for(const line of lines){
      const current=typeof line==='string'&&line.match(ora);
      const previous=current&&typeof prose.at(-1)==='string'&&prose.at(-1).match(ora);
      if(previous&&previous[1]===current[1]&&previous[2]===current[2]){
        const cites=[...new Set((previous[4]+current[4]).match(/\[\d+\]/g))].join(' ');
        prose[prose.length-1]='We tested '+current[1]+' differentially expressed genes against a background of '+current[2]+' measured genes using one-sided hypergeometric tests. We applied the Benjamini–Hochberg correction separately within '+previous[3]+' and '+current[3]+' and used enrichment to interpret the functional context '+cites+'.';
      }else prose.push(line);
    }
    for(const entry of prose){
      if(entry?.heading||entry?.table){
        flush();
        out.push(entry);
        continue;
      }
      if(!entry)continue;
      const text=entry.trim()
        .replace(/\. See (Figure S?\d+(?: and Figure S?\d+)*)\.$/,' ($1).')
        .replace(/\. ((?:\[\d+\] *)+)$/,(_,citations)=>' '+citations.trim()+'.')
        .replace(/^(.{1,55}) GSEA\. Of (\d+) tested gene sets, (\d+) met /,'In the $1 collection, $3 of $2 gene sets met ')
        .replace(/^Global inferred TF activity differences \(DoRothEA\)\. /,'In the DoRothEA analysis, ')
        .replace(/\. The volcano plot summarizes the comparison \((Figure \d+)\)\./,' ($1).');
      if(!text)continue;
      const length=text.split(/\s+/).length;
      const nextTopic=/^(?:For sensitivity analysis|Principal component analysis|We tested [\d,]+ differential(?:ly expressed)? genes|The first two principal|GO Biological Process|We ranked [\d,]+ mapped genes|We filtered human STRING|The strict intersection|At low or zero TPM|The differential model accounted)/.test(text);
      if((nextTopic&&words>=55)||(words>=75&&words+length>160))flush();
      paragraphs.push(text);
      words+=length;
    }
    flush();
    return out;
  });
}

// Read only those exported tables needed by the article. The exact strings
// written to the archive are the source for both thresholds and statistics.
function manuscriptTables(tables){
  const cache=new Map();
  return name=>{
    if(!tables.has(name))return [];
    if(!cache.has(name)){
      const [header,...lines]=tables.get(name).split(/\r?\n/);
      const keys=header.split('\t');
      cache.set(name,lines.filter(Boolean).map(line=>{
        const values=line.split('\t');
        return Object.fromEntries(keys.map((key,i)=>[key,values[i]??'']));
      }));
    }
    return cache.get(name);
  };
}

function chineseGroups(source,ref,test){
  const tissue={
    ACC:'肾上腺皮质',BLCA:'膀胱',BRCA:'乳腺',CESC:'宫颈',CHOL:'胆管',COAD:'结肠',
    DLBC:'淋巴',ESCA:'食管',GBM:'脑',HNSC:'头颈部',KICH:'肾',KIRC:'肾',KIRP:'肾',
    LGG:'脑',LIHC:'肝',LUAD:'肺',LUSC:'肺',MESO:'间皮',OV:'卵巢',PAAD:'胰腺',
    PCPG:'肾上腺或副神经节',PRAD:'前列腺',READ:'直肠',SARC:'软组织',SKCM:'皮肤',
    STAD:'胃',TGCT:'睾丸',THCA:'甲状腺',THYM:'胸腺',UCEC:'子宫内膜',UCS:'子宫',UVM:'葡萄膜'
  }[source.replace(/^TCGA-/,'')]||'';
  const labels={'Solid Tissue Normal':'正常'+tissue+'组织','Primary Solid Tumor':'原发'+tissue+'肿瘤',
    'Normal skin':'正常皮肤','Primary melanoma':'原发性黑色素瘤',Control:'对照组',Case:'病例组',
    Normal:'正常组',Tumor:'肿瘤组',Treated:'处理组'};
  const names=[ref,test].map(name=>Object.hasOwn(labels,name)?labels[name]:name);
  return names[0]===names[1]?[ref,test]:names;
}

function chinesePageLabel(label){
  return label.replace(/^Figure /,'图 ').replace(' (continued)','（续）');
}

function chineseFigureLegends(figures,context){
  return figurePages(figures).map(({label,panels,offset})=>{
    const captions=panels.map(({key,legend},i)=>{
      const caption=String(key).startsWith('personal-')?chinesePersonalLegend(key,legend,context):
        chineseLegend(key,legend,context)||chinesePersonalLegend(key,legend,context);
      const letter=panels.length>1||offset?'（'+figurePanelLetter(offset+i)+'）':'';
      return letter+(caption||legend);
    });
    return chinesePageLabel(label)+'　'+captions.join(' ');
  });
}

function chineseDesign(r,cite){
  const fit=r.fitInfo||'';
  const model=pythonPlan()?(r.method==='voom'?
    '在 Python 中对总计数至少为 10 的特征拟合加权线性模型，采用经验贝叶斯方差收缩。使用过滤前文库总量，未另行实施 TMM 缩放。根据均值与方差的关系估计各观测的精度权重'+cite('voom')+'。':
    '在 Python 中对归一化的 log₂ 表达值拟合线性模型，以经验贝叶斯法调整方差估计'+cite('limma')+'。'):
    r.method==='voom'?
    '对总计数至少为 10 的特征采用 limma-voom '+r.version+' 拟合。分析使用过滤前的文库总量，未另行实施 TMM 缩放，voom 根据均值与方差的关系估计各观测的精度权重'+cite('voom')+'。':
    r.method==='DESeq2'?
      '采用 DESeq2 '+r.version+' 对原始计数进行大小因子归一化，以负二项模型分析总计数至少为 10 的特征'+cite('DESeq2')+'。':
      '采用 limma '+r.version+' 对归一化的 log₂ 表达值拟合线性模型，以经验贝叶斯法调整方差估计'+cite('limma')+'。';
  if(!r.cohort.repeated)return model+'按独立样本比较两组。';
  if(/Fixed participant/i.test(fit)||r.method==='DESeq2')return model+'模型纳入受试者固定效应，以同一受试者内的组间差异估计对比效应。';
  const match=fit.match(/consensus r = ([-\d.]+) on (\d+)/);
  return model+'以受试者为分块单位，保留重复测量及单次采样的组织。'+
    (match?'从表达矩阵中等距选取 '+match[2]+' 个有变异的特征，估计受试者内共识相关系数为 '+Number(match[1]).toFixed(4)+'。':'')+
    (r.method==='voom'?'随后，结合受试者内相关性重新估计 voom 权重。':'');
}

function chineseManuscript({r,settings,rows,selected,figures,mapping,clinical,plan,sourceType,geoFiles,geoImport,customReference}){
  // Cite only methods used in this language version, in order of appearance.
  const refs=new Map();
  const cite=(...keys)=>keys.filter(key=>papers[key]).map(key=>'\u001e'+key+'\u001f').join('');
  const numberCitations=line=>line.replace(/\u001e([^\u001f]+)\u001f/g,(_,key)=>{
    const paper=papers[key];
    if(!refs.has(paper))refs.set(paper,refs.size+1);
    return '['+refs.get(paper)+']';
  });
  const source=settings.source;
  const [ref,test]=chineseGroups(source,r.ref,r.test);
  const c=r.cohort;
  const publicData=sourceType!=='upload';
  const geo=sourceType==='geo';
  const title=(publicData?source+' 队列中':'')+test+'与'+ref+'的转录组差异'+(plan?'及相关分子特征':'');
  const cohort='共纳入 '+c.n+' 份样本，其中'+ref+' '+c.referenceN+' 份，'+test+' '+c.comparisonN+' 份。'+
    (c.identified?'两组均有样本的受试者共 '+c.paired+' 名。':'缺少受试者编号，无法识别配对关系。')+
    (c.referenceN!==c.comparisonN?'样本较少的'+(c.referenceN<c.comparisonN?ref:test)+'占 '+c.minorityPercentage+'。':'两组样本量相同。');
  const threshold='以 BH 校正后 P '+(r.operator||'≤')+' '+r.alpha+' 且 |log₂FC| ≥ '+r.effect+' 为差异阈值。';
  const de='共检出 '+size(mapping.n)+' 个差异表达基因，其中'+test+'相对'+ref+'上调 '+size(mapping.up)+' 个，下调 '+size(mapping.down)+' 个。';
  const s=c.sensitivity;
  const sensitivity=!s?'':!s.estimated?'互补选样的敏感性分析无法估计。':!s.total?'主分析未检出差异基因，无法计算保留率。':
    '两次互补选样均保持原方向并达到阈值的基因有 '+size(s.both)+' 个（'+(100*s.both/s.total).toFixed(1)+'%）。'+(s.exploratory?'保留率低于预设的 80%，该基因列表仅作探索性解释。':'');
  const pca=selected.has('pca');
  const flags=r.pcaFlags||[];
  const flagged=pca&&flags.length?'PCA 在'+ref+'和'+test+'中分别标记 '+flags.slice(0,r.nA).filter(Boolean).length+' 份和 '+flags.slice(r.nA).filter(Boolean).length+' 份样本，主分析保留全部入组样本。':'';
  const methods=[{heading:'数据来源与比较设计'}];
  const origin=geo?'从基因表达综合数据库（GEO）获取 '+source+' 的表达矩阵和样本注释'+cite('geo')+'。'+(geoFiles?.length?'数据文件为 '+geoFiles.join('、')+'。':''):
    sourceType==='upload'?'使用研究者提供的表达矩阵和已核对的组别信息。':
      '从 '+(sourceType==='gdc'?'NCI GDC':'UCSC Xena GDC Hub')+' 获取 '+source+' 的 STAR TPM 数据，保留蛋白编码基因。根据样本条码区分原发肿瘤组织和正常组织，并按受试者编号识别配对样本。表达值按 log₂(TPM + 1) 转换。'+(sourceType==='gdc'?'下载时优先纳入完整配对，每组至多 '+(c.groupCap||20)+' 份样本。':'');
  methods.push(origin+geoMethodNote(geoImport,true)+'原始样本共 '+c.sourceN+' 份，依据本次比较设置排除 '+c.excluded+' 份。'+cohort+
    (c.identified&&c.identified<c.n?'缺少受试者编号的样本视为独立观测。':''));
  methods.push(chineseDesign(r,cite)+'各特征的 P 值采用 Benjamini–Hochberg（BH）法校正'+cite('bh')+'。'+threshold+
    '计算基因层面的结果时剔除未映射或对应多个基因的特征。同一基因有多个特征时，先保留原始 P 值最小者，再应用差异阈值。');
  if(s)methods.push('为评估重复采样的影响，每次为每位受试者保留一份样本，构建两套互补样本集。第二次选样时，配对受试者改用另一组组织。分别重新拟合独立样本模型，并按主分析的方向和阈值计算差异基因保留率。');
  const qc=[];
  if(pca)qc.push('将方差最高的至多 500 个特征中心化后进行主成分分析（PCA）'+cite('pca')+'。在各组内，以前两个主成分中任一轴的稳健标准分数绝对值大于 3.5 标记待复核样本。');
  if(selected.has('heat'))qc.push('按校正 P 值排序，分别选取上调和下调特征，按行标准化后绘制热图'+cite('heat')+'。');
  if(qc.length)methods.push(qc.join(''));
  if(r.runtime)methods.push('分析环境为 '+r.runtime.split(' (')[0]+(r.software?'，所用软件包包括 '+r.software:'')+'。');
  const results=[{heading:'差异表达与样本特征'}];
  const top=r.rows[0];
  const topText=selected.has('volcano')&&top?'原始 P 值最小的特征为 '+(top.gene||top.id)+'（log₂FC = '+fmt(top.fc)+'，校正后 P '+(/^[<>]/.test(reportP(top.q))?'':'= ')+reportP(top.q)+'）。':'';
  results.push((plan?'研究流程见图 1。':'')+'共检验 '+size(r.rows.length)+' 个特征。'+
    (mapping.oneToOne?'':'其中 '+size(mapping.features)+' 个特征达到差异阈值，经注释和去重后，')+de+topText);
  if(sensitivity)results.push((s.estimated&&s.total?'两套样本集分别保留 '+size(s.first)+' 个和 '+size(s.swapped)+' 个与主分析方向一致的差异基因。':'')+sensitivity);
  if(pca)results.push('第一、第二主成分分别解释输入数据变异的 '+r.pct[0].toFixed(1)+'% 和 '+r.pct[1].toFixed(1)+'%。'+flagged);
  const annotated=clinical?.rows?.slice(1).filter(row=>row[2]!=='Missing')||[];
  for(const field of ['histology','subtype']){
    const labels=annotated.filter(row=>row[0]===field);
    if(labels.length)results.push((field==='histology'?'组织学类型':'分子亚型')+'的样本分布为'+labels.map(row=>(row[1]===r.ref?ref:test)+'中 '+row[2]+' '+row[3]+' 份').join('，')+'。');
  }
  const context={settings,rows,r,ref,test,cite,selected,figures};
  const analysis=plan?chinesePlan(context):chinesePersonal(context);
  const caution=r.modelCaution?'预设阈值下少数类的识别能力有限，模型的临床适用性仍需评估。':'';
  const limitations=(c.minor/c.n<.1?'少数类仅占 '+c.minorityPercentage+'，组间不平衡限制了估计精度。':'')+
    (r.method!=='limma'&&(c.n<20||c.minor<5)?'计数型数据样本量有限，差异估计需谨慎解释。':'')+
    (annotated.length?'组织学或亚型信息仅用于描述队列构成，未作为协变量纳入差异模型。':'缺少组织学或亚型资料，未评估不同亚型的构成及其影响。')+
    '队列层面的差异无法证明不同亚型具有共同机制。'+(sourceType==='xena'||sourceType==='gdc'?'低丰度基因的效应量可能受对数转换中伪计数的影响。':'');
  const discussion=[...analysis.discussion,limitations+'本研究未校正其他临床协变量和批次效应，仍需在独立队列中验证。'];
  if(customReference)discussion.push('可结合相关研究'+cite('custom')+'对照样本构成、组织来源及比较方向。');
  const abstract=['摘要','目的　比较'+test+'与'+ref+'的表达谱，评估两组转录组差异。',
    '方法　'+cohort+'采用 '+modelLabel(r.method,true)+(c.repeated?' 进行差异分析，并校正同一受试者内的相关性':' 进行差异分析')+'。'+threshold+analysis.abstractMethods,
    '结果　'+de+sensitivity+flagged+analysis.abstractResults,
    '结论　'+(mapping.n?'两组存在达到预设阈值的表达差异。':'在预设阈值下未检出差异表达基因。')+caution+'本研究为单队列探索性分析，尚缺乏外部验证。'];
  const declarations=['声明',{heading:'数据可用性'},publicData?'原始表达数据可通过 '+source+' 获取。':'[数据获取方式待作者补充]',
    {heading:'代码可用性'},'[代码仓库与版本待作者补充]',{heading:'伦理审批'},(publicData?'本研究为公开数据的二次分析。':'')+'[伦理审批或豁免情况待作者补充]',
    {heading:'利益冲突与经费'},'[利益冲突、资助项目及编号待作者补充]',{heading:'写作辅助说明'},'本稿根据本次分析结果和预设模板生成。[其他写作辅助工具的使用情况待作者补充]'];
  const sections=[[title],abstract,['研究方法',...methods,...analysis.methods],['结果',...results,...analysis.results],['讨论',...discussion],declarations];
  if(analysis.supplement.length)sections.push(['补充分析',...analysis.supplement]);
  if(figures.length)sections.push(['图注',...chineseFigureLegends(figures,context)]);
  const numbered=sections.map(([heading,...items])=>[displaySymbols(heading),...items.map(line=>
    typeof line==='string'?displaySymbols(numberCitations(line)):line)]);
  if(refs.size)numbered.push(['参考文献',...Array.from(refs,([paper,n])=>'['+n+'] '+paper)]);
  return numbered;
}
