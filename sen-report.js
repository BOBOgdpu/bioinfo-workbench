'use strict';

function senCandidateSummary(root,m){
  const details=document.createElement('details');
  const label=document.createElement('summary');
  label.textContent=lng('查看全部组合与拟合状态','All combinations and fit status');
  details.append(label);
  const scroll=document.createElement('div');
  scroll.style.cssText='max-height:23rem;overflow:auto;margin-top:8px';
  const table=document.createElement('table');
  table.style.cssText='font-size:13px;width:100%;font-variant-numeric:tabular-nums';
  const head=table.createTHead().insertRow();
  for(const name of [lng('组合','Model'),lng('折外 C','OOF C'),lng('入选折数','Wins'),lng('重拟合','Refit')]){
    const cell=document.createElement('th');
    cell.textContent=name;
    head.append(cell);
  }
  const body=table.createTBody();
  for(const candidate of m.candidates){
    const row=body.insertRow();
    const name=row.insertCell();
    name.textContent=candidate.name;
    if(candidate.failures.length){
      const reason=document.createElement('details');
      const heading=document.createElement('summary');
      heading.textContent=lng('未完成原因','Reason');
      reason.append(heading,document.createTextNode(candidate.failures.join(' | ')));
      name.append(reason);
    }
    row.insertCell().textContent=Number.isFinite(candidate.cIndex)?candidate.cIndex.toFixed(3):'—';
    row.insertCell().textContent=candidate.selected+' / '+m.outer;
    const final=candidate.name===m.model;
    row.insertCell().textContent=final?lng('选定','Selected'):candidate.finalFit==='fitted'?lng('成功','Fit'):lng('失败','Failed');
    if(final)row.style.fontWeight='700';
  }
  scroll.append(table);
  details.append(scroll);
  root.append(details);
}

function senPlatformNote(audit,t){
  if(!audit)return '';
  return audit.nested?t('每个表达簇的样本均来自同一平台。平台效应可能影响分簇，尚不能据此认定生物学亚型。',
    'Each expression cluster contained specimens from a single platform. Platform effects may contribute to this partition, limiting its interpretation as biological subtypes.'):
    t('样本来自多个平台，平台差异可能影响表达聚类和簇间比较。',
      'Platform differences may contribute to the clustering and the contrasts between expression clusters.');
}

function senCoverageReason(d,t){
  if(d.matched<5)return t('可变 CellAge 基因少于 5 个，请核对基因标识符、注释和测量范围。',
    'Fewer than five variable CellAge genes were available. Check gene identifiers, annotation and assay coverage.');
  if(d.n<15)return t('独立分析单位少于共识聚类要求的 15 份。','The sample count fell below the 15 units required for consensus clustering.');
  return t('共识聚类未返回可用分型。','Consensus clustering yielded no usable partition.');
}

function senSummary(d){
  const root=$('senResult');
  root.replaceChildren();
  const add=(tag,value)=>{
    const node=document.createElement(tag);
    node.textContent=value;
    root.append(node);
    return node;
  };
  const stat=(name,value)=>{
    const line=add('div',name);
    line.className='sen-stat';
    const b=document.createElement('b');
    b.textContent=value;
    line.append(b);
  };
  const m=d.model;
  const title=d.descriptive?lng('CellAge 覆盖与表达概览','CellAge coverage and expression'):
    m?lng('预后分析 · 内部验证','Survival · internal validation'):lng('表达聚类 · 未拟合预后模型','Expression clusters · no survival model');
  add('strong',d.source+' · '+title);
  stat(lng('纳入样本','Samples'),d.n+' / '+d.input);
  if(d.tcga){
    stat(lng('原发肿瘤 / 其他标本','Primary tumors / other specimens'),(d.input-d.tissueExcluded)+' / '+d.tissueExcluded);
    add('small',lng('按条形码 01 筛选原发肿瘤，每位患者保留一份标本。','We retained one primary tumor specimen (barcode 01) per participant.'));
    if(d.endpointResolved)add('small',lng('随访来源 · ','Outcome source · ')+d.endpoint);
    else if(d.reason)add('small',d.reason);
  }
  stat(lng('可用衰老基因','Variable CellAge genes'),d.matched+' / '+d.coverage.reference);
  if(d.descriptive){
    add('small',senCoverageReason(d,lng));
    stat(lng('可用随访 / 死亡','Follow-up / deaths'),d.usableEndpoints+' / '+d.observedDeaths);
    add('small',lng('仅报告实际覆盖和表达分布。预后建模要求至少 20 份有效随访、8 例死亡及 5 个可变衰老基因。',
      'Descriptive results only. Modeling requires ≥20 records with survival, ≥8 deaths and ≥5 variable CellAge genes.'));
    return;
  }
  if(d.k){
    const metric=d.pac.find(x=>x.k===d.k);
    stat(lng('共识聚类','Consensus clusters'),'K = '+d.k);
    stat(lng('轮廓系数 · 共识距离 / 表达距离','Silhouette · consensus / expression'),fmt(metric.silhouette)+' / '+fmt(metric.expression));
    if(d.platformAudit){
      add('small',lng('各平台样本数，按表达簇顺序排列','Specimens by platform in cluster order'));
      for(const row of d.platformAudit.rows)stat(row.label,row.counts.join(' / '));
      add('strong',senPlatformNote(d.platformAudit,lng));
    }
    if(d.specimenGroups.length){
      add('small',lng('各输入组在表达簇中的样本数，依次为 ','Specimens per input label in ')+Array.from({length:d.k},(_,i)=>'C'+(i+1)).join(' / '));
      for(const row of d.specimenGroups)stat(row.label,row.counts.join(' / '));
      add('small',lng('表达簇可能反映取材来源或样本组成。请结合图 1 和分组交叉表解读。','Clusters may reflect specimen composition. See Figure 1 and the source-by-cluster table.'));
    }
  }
  if(d.retainedWithId<d.n)add('small',lng((d.n-d.retainedWithId)+' 份样本缺少可核实的受试者编号，无法确认彼此独立。',(d.n-d.retainedWithId)+' specimens lack participant IDs. Sample independence is uncertain.'));
  if(d.selected)stat(lng('相关性最强模块','Leading module'),d.selected+' · r = '+fmt(d.modules[0].r));
  if(m){
    stat(lng('死亡 / 删失','Deaths / censored'),m.events+' / '+(d.n-m.events));
    stat(lng('完整折外预测组合','Complete OOF combinations'),m.completed+' / '+m.candidates.length);
    stat(lng('筛选流程折外 C 指数','Nested out-of-fold C'),fmt(m.cIndex));
    senCandidateSummary(root,m);
    stat(lng('全队列重拟合','Full-cohort refit'),m.model);
    if(m.weights.length)add('small',m.weights.map(x=>displaySymbols(x.gene)).join(' · '));
    if(m.clinical)stat(lng('临床 / 联合模型 C','Clinical / joint C'),fmt(m.clinical.clinical.cIndex)+' / '+fmt(m.clinical.combined.cIndex));
    const chosen=m.candidates.find(c=>c.name===m.model);
    add('small',lng('折外 C 指数评价整个筛选流程。'+m.outer+' 个外层训练集中有 '+chosen.selected+' 个选择了 '+m.model+'。最终权重需独立验证。','The out-of-fold C index evaluates the selection procedure. '+chosen.selected+' of '+m.outer+' outer training sets selected '+m.model+'. The final weights require independent testing.'));
    if(m.warnings.length)add('small',m.warnings.join(' '));
  }else{
    add('small',lng(/time unit/.test(d.reason)?'请展开随访设置，核对生存时间单位。':d.endpointResolved?
      '有效随访 '+d.usableEndpoints+' 份，死亡 '+d.observedDeaths+' 例，未达到建模门槛。':'本次输入未识别出可用的总生存时间和死亡状态配对字段。',d.reason));
    add('small',lng('未运行 117 种预后模型。可按样本编号补充真实随访表后重跑。','The 117 models were skipped. Supply a sample-matched survival table to run them.'));
    if(d.sensitivity){
      const {label,arms,scores,de}=d.sensitivity;
      add('small',lng('敏感性分析 · 保持原簇标签，仅比较 ','Sensitivity · original clusters within ')+label+' ('+arms.join(' / ')+')');
      if(de?.comparable)stat(lng('仍达标且同向的差异基因','Same-direction DE retained'),de.consistent+' / '+de.comparable);
      for(const {family,rows} of scores){
        const title=family==='Checkpoint'?lng('免疫检查点','Checkpoint'):family;
        stat(title+' · BH < 0.05',rows.filter(x=>x.q<.05).length+' / '+rows.length);
      }
    }
  }
  if(d.response)stat(lng('应答率','Response rates'),[d.response.a,d.response.b].map(x=>(100*x.hits/x.n).toFixed(1)+'%').join(' / '));
  else add('small',lng('免疫治疗结局不足。免疫基因表达仅用于描述微环境。','Insufficient ICI outcomes. Gene expression describes the immune environment.'));
  if(d.unavailable.length)add('small',lng('未完成 · ','Unavailable · ')+d.unavailable.join(', '));
}

function senFigureGroups(d){
  if(d.descriptive)return senFigures(d);
  const base=senFigures(d).flatMap(g=>g.panels);
  base.push(...senClinicalFigures(d));
  const map=new Map(base.map(p=>[p.name,p]));
  const pages=[];
  function panel(name,canvas,titleZh,titleEn,zh,en){
    if(!canvas)return;
    map.set(name,{name,canvas,titleZh,titleEn,zh,en});
  }
  function page(zh,en,...keys){
    const panels=keys.filter(k=>map.has(k)).map(k=>map.get(k));
    if(panels.length)pages.push({zh,en,panels});
    keys.forEach(k=>map.delete(k));
  }
  if(d.networkReady){
    panel('sen-power',$('networkPowerPlot'),'网络软阈值','Soft-threshold diagnostics','候选软阈值下的有符号拟合度和平均连接度。','Signed fit and mean connectivity across candidate soft powers.');
    panel('sen-tree',$('networkTree'),'基因聚类树','Gene dendrogram','平均连接法聚类及动态剪切得到的共表达模块。','Average-linkage clustering and module assignments from dynamic tree cutting.');
  }
  if(d.de){
    panel('sen-volcano',$('volcano'),'差异表达','Differential expression','虚线标示绝对 log₂ 倍数变化为 1 和 BH 校正 P = 0.05。','Dashed lines denote an absolute log₂ fold change of 1 and BH-adjusted P = 0.05.');
    panel('sen-pca',$('pca'),'样本主成分','Principal components','对方差最高的至多 500 个基因进行主成分分析。','Principal components used up to 500 genes with the greatest variance.');
    if(d.de.heat)panel('sen-de-heat',$('heat'),'差异基因表达谱','Differential gene profiles','选定差异基因按行标准化的表达量。','Row-standardized expression of selected differential genes.');
  }
  if(d.gsea)panel('sen-gsea',$('gseaAdvancedPlot'),'全基因富集','Preranked GSEA','Hallmark 排名前列的基因集及沿排序列表的富集曲线。','Running enrichment and gene positions for leading Hallmark sets.');
  panel('sen-gsva',d.gsvaPlot,'通路活性','Pathway activity','按 BH 校正 P 值排序的 Hallmark 通路 GSVA 得分。','Hallmark GSVA scores ranked by BH-adjusted P.');
  if(d.immune.length)panel('sen-lm22',$('lm22All'),'免疫组成','Immune composition','22 类细胞相对比例。星号对应 Wilcoxon 秩和检验的 BH 校正 P 值，* < 0.05，** < 0.01，*** < 0.001。',lm22Legend('Wilcoxon rank sum'));
  panel('sen-estimate',d.plots.estimate,'基质与免疫评分','Stromal and immune scores','ESTIMATE 评分。星号按三项检验的 BH 校正 P 值标注。','ESTIMATE scores. Stars indicate BH-adjusted P across the three contrasts.');
  panel('sen-mcp',d.mcp,'细胞标志物评分','MCP-counter marker scores','MCP-counter 标志基因平均表达量，按行标准化。','Mean MCP-counter marker expression standardized within each row.');
  const contrast=d.labels[1]+' − '+d.labels[0];
  panel('sen-xcell',d.plots['immune-xCell'],'细胞富集差异','xCell enrichment','按 P 值排序前 14 项 xCell 细胞或综合评分的均值差（'+contrast+'）。星号表示 BH 校正 P < 0.05。','Mean differences ('+contrast+') for the 14 xCell signatures or composite scores with the lowest P values. Stars mark BH-adjusted P < 0.05.');
  page(d.k?'研究设计与衰老相关表达聚类':'研究设计',d.k?'Study design and CellAge expression clusters':'Study design',
    'sen-workflow','sen-consensus','sen-pac','sen-cdf','sen-specimens');
  page('共表达模块与表达簇','Co-expression modules and expression clusters','sen-power','sen-tree','sen-modules');
  page('模型筛选、风险分层与总生存','Model selection, risk stratification and survival',
    'sen-models','sen-weights','sen-risk','sen-survival');
  page('折外预测性能','Out-of-fold performance','sen-roc','sen-calibration','sen-decision','sen-clinical');
  const pathways=d.gsea||d.gsva||d.terms.length;
  page(pathways?'转录差异、功能富集与通路活性':'组间转录差异',
    pathways?'Transcriptional differences, enrichment and pathway activity':'Transcriptional differences',
    'sen-pca','sen-volcano','sen-de-heat','sen-enrichment','sen-gsea','sen-gsva');
  if(map.has('sen-ici-response')&&map.has('sen-markers')){
    page('免疫细胞组成','Immune cell composition','sen-immune','sen-lm22');
    page('检查点表达与免疫治疗结局','Checkpoint expression and immunotherapy outcomes','sen-markers','sen-ici-response');
  }else if(map.has('sen-ici-response')){
    page('免疫组成与治疗应答','Immune composition and treatment response','sen-immune','sen-ici-response','sen-lm22');
  }else{
    page('免疫细胞组成与检查点表达','Immune cell fractions and checkpoint expression','sen-immune','sen-markers','sen-lm22');
  }
  page('免疫与基质微环境评分','Immune and stromal microenvironment scores','sen-mcp','sen-xcell','sen-estimate');
  page('临床特征与联合预测','Clinical features and joint prediction','sen-risk-clinical','sen-nomogram');
  if(map.size)throw Error('Unassigned figure panel: '+[...map.keys()].join(', '));

  // When optional analyses are absent, keep the remaining panel with its
  // closest available result. Form the labels only after this pass.
  for(const g of [...pages]){
    if(g.panels.length!==1||pages.length===1)continue;
    const p=g.panels[0];
    const related={
      'sen-workflow':['sen-models','sen-pca'],
      'sen-risk-clinical':['sen-clinical','sen-roc','sen-risk'],
      'sen-nomogram':['sen-clinical','sen-roc','sen-weights'],
      'sen-clinical':['sen-risk-clinical','sen-nomogram','sen-weights'],
      'sen-modules':['sen-consensus','sen-pca']
    }[p.name]||['sen-immune','sen-lm22','sen-estimate','sen-mcp','sen-markers'];
    const options=pages.filter(other=>other!==g);
    const target=related.map(key=>options.find(o=>o.panels.some(x=>x.name===key))).find(Boolean)
      ||options.reduce((best,o)=>o.panels.length<best.panels.length?o:best);
    if(target.panels.length===6&&target.panels.some(item=>item.name==='sen-enrichment')){
      // Leave space for a related result without compressing a six-panel sheet.
      const start=target.panels.findIndex(item=>item.name==='sen-enrichment');
      const pathways=target.panels.splice(start);
      target.zh='组间转录差异';
      target.en='Transcriptional differences';
      pages.splice(pages.indexOf(target)+1,0,{zh:'功能富集与通路活性',en:'Enrichment and pathway activity',panels:pathways});
    }
    if(p.name==='sen-workflow'){
      target.panels.unshift(p);
      target.zh='研究设计及'+target.zh;
      target.en='Study design and '+target.en;
    }else{
      target.panels.push(p);
      target.zh+='及'+p.titleZh;
      target.en+=' and '+p.titleEn;
    }
    pages.splice(pages.indexOf(g),1);
  }
  return pages;
}

function senCohortTable(d,zh){
  const t=(cn,en)=>zh?cn:en;
  const table=[[t('变量','Measure'),t('低风险组','Low risk'),t('高风险组','High risk'),t('全队列','Overall')]];
  const add=(name,values,stat)=>table.push([name,...[0,1,null].map(k=>{
    const v=values.filter((_,i)=>k===null||d.groups[i]===k);
    return v.length?String(stat(v)):'–';
  })]);
  const sum=values=>values.reduce((s,x)=>s+x,0);
  add(t('人数','Patients'),d.event,x=>x.length);
  add(t('死亡','Deaths'),d.event,sum);
  add(t('删失','Censored'),d.event,x=>x.length-sum(x));
  if(d.clinical.age)add(t('中位年龄（岁）','Median age, years'),d.clinical.age,medianFinite);
  if(d.clinical.sex)add(t('男性','Male'),d.clinical.sex,sum);
  if(d.clinical.grade){
    for(const grade of [...new Set(d.clinical.grade)].sort((a,b)=>a-b))add(t('分级 ','Grade ')+grade,d.clinical.grade,x=>x.filter(v=>v===grade).length);
  }
  return table;
}

async function senExport(d,groups,outputs,audit,tables,session,revision){
  const composites=groups.map(g=>{
    const caption=lang=>g.panels.map((p,j)=>(g.panels.length>1?'('+figurePanelLetter(j)+') ':'')+p[lang]).join(' ');
    const canvas=toxFigureCanvas(g.panels,g.panels.length>1);
    const plate={zh:{title:g.zh,caption:caption('zh')},en:{title:g.en,caption:caption('en')}};
    return {canvas,keys:g.panels.map(p=>p.name),plate};
  });
  const drafts=await docx(senManuscript(d,composites,false),composites.map(x=>({panels:[x]})),null,senManuscript(d,composites,true));
  const zip=new JSZip(),folder=$('exportFolderLabel').hidden?zip:zip.folder(state.exportPrefix);
  const index=[['type','number','file']];
  const formats=['png','pdf','svg','tiff'];
  for(const [i,{canvas,keys}] of composites.entries()){
    const n=String(i+1).padStart(2,'0'),stem='01_Figures/Figure-'+n;
    for(const ext of formats){
      const file=await figureFile(canvas,ext);
      folder.file(stem+'.'+ext,await file.arrayBuffer());
    }
    index.push(['Figure',n,stem+'.png']);
    canvas.width=0;
    for(const [j,key] of keys.entries()){
      const label=n+figurePanelLetter(j);
      const path='01_Figures/Panels/Figure-'+label+'-'+key;
      for(const ext of formats){
        const file=outputs.archive.file('figures/'+key+'.'+ext);
        folder.file(path+'.'+ext,file.async('uint8array'));
      }
      index.push(['Panel',label,path+'.png']);
    }
  }
  const main=d.descriptive?['participant-selection','CellAge-coverage','CellAge-expression']:
    ['cohort-characteristics','samples-and-OOF','source-by-cluster','consensus-diagnostics','module-subtype','candidate-models','OS-validation','final-coefficients','risk-or-subtype-expression','Hallmark-GSEA','LM22-groups','checkpoint-expression','ICI-response'];
  const write=(key,data,isMain,number)=>{
    const label=(isMain?'':'S')+String(number).padStart(2,'0');
    const fileKey=!d.model&&key==='samples-and-OOF'?'sample-clusters':key;
    const path=(isMain?'02_Tables/':'03_Supplement/')+'Table-'+label+'-'+fileKey+'.tsv';
    folder.file(path,'\uFEFF'+data);
    index.push([isMain?'Table':'Supplement',label,path]);
  };
  main.filter(k=>tables.has(k)).forEach((key,i)=>write(key,tables.get(key),true,i+1));
  [...tables.keys()].filter(k=>!main.includes(k)).forEach((key,i)=>write(key,tables.get(key),false,i+1));
  folder.file('00_Index.tsv',asTsv(index));
  folder.file('04_Audit/steps.tsv',asTsv([['step','status','input','criteria','version','output','role'],...audit]));
  folder.file('04_Audit/CellAge.json',JSON.stringify(d.panel,null,2));
  if(d.model){
    const {model,features,weights,cutoff,baseline,parameter,lambda,transform,state:estimator,link,seed}=d.model;
    folder.file('04_Audit/final-model.json',JSON.stringify({model,features,weights,cutoff,baseline,parameter,lambda,
      transform,estimator,link,seed,timeUnit:'months',scale:d.scale},null,2));
  }
  saveEngineAudit(folder,'04_Audit');
  folder.file('04_Audit/settings.json',JSON.stringify({protocol:'senescence',engine:bulkLanguage(),source:d.source,endpoint:d.endpoint,unit:d.unit,release:releaseQuery,packages:d.versions,
    design:'single cohort',input:d.input,included:d.n,expressionSource:d.provider||(d.custom?'upload':'geo'),
    groupCap:d.groupCap,tissueRule:d.tcga?'TCGA primary tumor 01 only':undefined,tissueExcluded:d.tissueExcluded,
    inputScale:d.scale,technology:d.technology,log2Converted:d.converted,attempted:d.model?.candidates.length??0,completeOOF:d.model?.completed??0,
    identifiedInInput:d.identified,retainedWithId:d.retainedWithId,duplicatesRemoved:d.duplicates,
    usableEndpoints:d.usableEndpoints,deaths:d.observedDeaths,survivalExclusion:d.reason,LM22:d.lmEstimator,
    specimenGroups:d.specimenGroups,sensitivity:d.sensitivity&&{label:d.sensitivity.label,arms:d.sensitivity.arms,selection:'Largest labeled stratum with at least 5 specimens per arm. Full-cohort labels and scores fixed.'},
    model:d.model?.methods,warnings:d.model?.warnings,logrank:d.model?.logrank,subtypeK:d.k,
    coverage:d.coverage,variableCellAge:d.matched,descriptiveOnly:!!d.descriptive,
    ...(d.k?{subsampling:.8,reps:100,clusteringSeed:2026}:{}),
    platformAudit:d.platformAudit,networkPower:d.beta,networkFallback:d.fallback,groupOrder:d.labels,panels:composites.map(x=>x.keys)},null,2));
  const stem=bulkLanguage()+'-'+(d.descriptive?'CellAge-coverage':d.model?'CellAge-ML-survival':'CellAge-subtypes');
  const name=datasetFilename(stem+'.docx');
  for(const [file,doc] of [[name,drafts.en],[chineseWordName(name),drafts.zh]]){
    const data=await doc.arrayBuffer(),check=await JSZip.loadAsync(data,{checkCRC32:true});
    const xml=await check.file('word/document.xml').async('string');
    if(new DOMParser().parseFromString(xml,'application/xml').querySelector('parsererror')||
       check.file(/^word\/media\/.+\.png$/).length!==composites.length)throw Error('Word layout validation failed.');
    folder.file(file,data);
  }
  const content=await zip.generateAsync({type:'blob',compression:'DEFLATE',compressionOptions:{level:2}});
  if(state.planExport!==session||session.revision!==revision)return;
  showManuscriptDownloads('researchWord',drafts,name);
  showDownload($('researchDownload'),new File([content],datasetFilename(stem+'.zip'),{type:'application/zip'}),lng,
    {manual:true,label:lng('下载全部图表与手稿','Download complete results')});
  message('researchRunStatus',lng('已生成 '+composites.length+' 张组合图、'+session.previews.length+' 个面板、'+tables.size+' 张表和中英文手稿。',
    'Generated '+composites.length+' figures, '+session.previews.length+' panels, '+tables.size+' tables and both manuscripts.')+
    (d.unavailable.length?lng(' 未完成 · ',' Unavailable · ')+d.unavailable.join(', '):''),!!d.unavailable.length);
}

function senManuscript(d,figures,zh){
  const t=(cn,en)=>zh?cn:en;
  const parts=[];
  const section=(title,...lines)=>parts.push([title,...lines.filter(Boolean)]);
  const heading=(cn,en)=>({heading:t(cn,en)});
  const m=d.model,lead=d.modules[0],de=d.de;
  const provider=d.provider==='gdc'?'NCI Genomic Data Commons':'UCSC Xena GDC Hub';
  const dataSource=d.tcga?(d.provider==='gdc'?'https://portal.gdc.cancer.gov/projects/'+d.source:tcgaHub+tcgaFile(d.source.slice(5))):
    /^GSE\d+$/.test(d.source)?geoUrl(d.source):d.source;
  const coverageSource='CellAge · '+d.panel.version+' · '+d.panel.attribution+' · '+d.panel.license+' · '+d.panel.url+' · '+d.panel.licenseUrl;
  if(d.descriptive){
    const top=d.dispersion[0];
    section(t(d.source+' 的 CellAge 基因覆盖与表达概览','CellAge gene coverage and expression in '+d.source));
    section(t('摘要','Abstract'),t('在 '+d.source+' 纳入的 '+d.n+' 份标本中，'+d.coverage.reference+' 个去重后的 CellAge 基因里有 '+d.coverage.measured+' 个具有完整表达记录，'+d.matched+' 个有个体间变异。',
      'Among '+d.n+' retained specimens from '+d.source+', '+d.coverage.measured+' of '+d.coverage.reference+' unique CellAge genes had complete measurements and '+d.matched+' varied across observations.'));
    section(t('方法','Methods'),
      t('输入矩阵包含 '+d.input+' 份标本及 '+d.features+' 个特征。','The input matrix comprised '+d.input+' specimens and '+d.features+' features. ')+
      (d.tcga?t('采用 '+provider+' 的 log₂(TPM + 1)，仅分析条形码 01 的原发肿瘤。','We used log₂(TPM + 1) from the '+provider+' and selected primary tumors with sample code 01. '):'')+
      t('对具有受试者编号的样本，每人优先保留首份具有效随访的标本，其余按输入顺序取首份。去除 '+d.duplicates+' 份重复记录。',
        'We retained one specimen per known participant, prioritizing the first with valid follow-up, and removed '+d.duplicates+' repeat records. ')+
      (d.time.length?t('剔除 '+d.invalid+' 份无有效随访的标本。','We excluded '+d.invalid+' specimens without valid follow-up. '):''),
      t('按 HGNC 历史符号统一基因名，去除多义映射和缺测值。','We reconciled historical HGNC symbols and excluded ambiguous mappings and incomplete measurements. ')+
      (d.assay==='voom'?t('按基因合并计数并使用 log₂(CPM + 1)。','Gene-level sums were transformed to log₂(CPM + 1). '):
        t('按基因计算输入表达值的均值。','Features mapping to one symbol were averaged. '))+
      (top?t('以四分位距对可变基因的表达离散程度排序。','We ranked variable genes by interquartile range.'):''));
    section(t('结果','Results'),
      t('有 '+d.usableEndpoints+' 份可用随访，记录到 '+d.observedDeaths+' 例死亡（图 1A）。',
        'We identified '+d.usableEndpoints+' eligible survival records and '+d.observedDeaths+' deaths (Figure 1A). ')+
      (top?t('四分位距最大的基因为 '+top.gene+'，中位数为 '+top.median.toPrecision(3)+'，四分位距为 '+top.iqr.toPrecision(3)+'（图 1B）。',
        top.gene+' led the dispersion ranking with a median of '+top.median.toPrecision(3)+' and an interquartile range of '+top.iqr.toPrecision(3)+' (Figure 1B).'):
        t('未检出同时满足完整性和表达变异要求的 CellAge 基因（图 1B）。','No CellAge gene met both completeness and variability requirements (Figure 1B).')));
    section(t('解释与限制','Interpretation and limitations'),senCoverageReason(d,t),
      t('预后比较要求至少 20 份可用随访、8 例死亡和 5 个可变 CellAge 基因。本次仅作描述性分析，未生成风险分组或预后评分。',
        'The prognostic comparison required at least 20 eligible survival records, eight deaths and five variable CellAge genes. This descriptive analysis generated no risk groups or prognostic scores.'),
      d.retainedWithId<d.n?t('部分标本缺乏受试者编号，无法确认样本独立性。','Missing participant identifiers prevented verification of independence for some observations.'):'');
    section(t('数据来源','Data sources'),dataSource,d.endpointResolved?d.endpoint:'',coverageSource);
    return parts;
  }
  const n=x=>Number.isFinite(x)?x.toFixed(3):'NA';
  const p=x=>x===0?'P < 1e-16':'P = '+reportP(x);
  const bh=x=>t('BH 校正 ','BH-adjusted ')+p(x);
  const join=xs=>xs.join(t('、',', '));
  const cite=(...names)=>{
    const refs=[];
    for(const [i,figure] of figures.entries()){
      const indices=figure.keys.flatMap((key,j)=>names.includes(key.slice(4))?[j]:[]);
      if(!indices.length)continue;
      const first=indices[0],last=indices.at(-1);
      const letters=indices.length>1&&last-first===indices.length-1
        ?figurePanelLetter(first)+'–'+figurePanelLetter(last)
        :indices.map(figurePanelLetter).join(t('、',', '));
      refs.push(String(i+1)+(figure.keys.length>1?letters:''));
    }
    return refs.length?t('（图 '+refs.join('、')+'）',' (Figure '+refs.join(' and ')+')'):'';
  };
  const labels=zh&&m?['低风险组','高风险组']:d.labels;
  const [a,b]=zh?labels:labels.map(x=>m?'the '+x.toLowerCase().replace(' ','-')+' group':x);
  const cls=d.k===2?'C2':'C2+';
  const risk=m?t('折外风险组','cross-fitted risk groups'):t('表达簇','expression clusters');
  const hits=rows=>(rows||[]).filter(x=>x.q<.05).sort((a,b)=>a.q-b.q);
  const topImmune=hits(d.immune)[0],topSet=hits(d.gsea)[0];
  const sig=m?.weights.map(w=>displaySymbols(w.gene))||[];
  const clinical=m?.clinical;
  const delta=clinical?clinical.combined.cIndex-clinical.clinical.cIndex:null;
  const clinicalNames=clinical?join(clinical.clinical.weights.map(x=>t(({age:'年龄',grade:'分级',sex:'性别'})[x.gene]||x.gene,x.gene))):'';
  const methodGuide=t('在训练折内完成单基因筛选、标准化和调参，以折外预测评估整个流程。','We screened genes, standardized features and tuned models within training folds, then evaluated the selection procedure on held-out samples.');
  const subtype=d.k?t('共识聚类得到 '+d.k+' 个表达簇','Consensus clustering yielded '+d.k+' expression clusters'):'';
  const immuneCount=t('LM22 估计的 '+d.immune.length+' 类细胞相对比例中，'+hits(d.immune).length+' 项组间比较达到 BH 校正 P < 0.05','Estimated relative fractions met the BH-adjusted P < 0.05 threshold for '+hits(d.immune).length+' of '+d.immune.length+' LM22 cell types');
  const label=x=>zh?(d.study?.labelsZh?.[x]||x):x;
  const metric=d.pac.find(x=>x.k===d.k);
  const strata=d.specimenGroups;
  const sens=d.sensitivity;
  const scores=family=>sens?.scores.find(x=>x.family===family)?.rows;
  const withinImmune=scores('LM22');
  const withinGSVA=scores('GSVA');
  const withinMarkers=scores('Checkpoint');
  const strongestGap=!m&&strata.length?strata.reduce((best,row)=>{
    const gap=Math.abs(row.arms[0]/d.counts[0]-row.arms[1]/d.counts[1]);
    return gap>best.gap?{row,gap}:best;
  },{gap:0}):null;
  const mainLabel=strongestGap?.row;
  const example=mainLabel?t(
    label(mainLabel.label)+'在 '+a+' 和 '+b+' 中分别占 '+mainLabel.arms[0]+'/'+d.counts[0]+' 和 '+mainLabel.arms[1]+'/'+d.counts[1]+'。',
    'Samples labeled “'+mainLabel.label+'” accounted for '+mainLabel.arms[0]+' of '+d.counts[0]+' in '+a+' and '+mainLabel.arms[1]+' of '+d.counts[1]+' in '+b+'.'):'';
  const scope=sens?t('仅纳入'+label(sens.label)+'后','Within the “'+label(sens.label)+'” group'):'';
  const sensitivitySummary=sens&&withinImmune?t(
    scope+'，保留原簇标签，'+hits(withinImmune).length+'/'+withinImmune.length+' 项 LM22 比较达到同一阈值。',
    scope+', '+hits(withinImmune).length+' of '+withinImmune.length+' LM22 comparisons met the same threshold with cluster labels held fixed.'):'';
  const mixedConclusion=mainLabel?t('解释表达簇之间的差异时，需要考虑输入样本的构成。','The distribution of input groups across clusters complicates the interpretation of these contrasts.'):
    t('这些表达簇描述了本研究标本中衰老相关基因的共变模式。','The clusters describe covariation among senescence-related transcripts in these samples.');
  const conclusion=clinical?t('临床模型加入基因表达后，折外 C 指数'+(Math.abs(delta)<.0005?'基本相同':(delta>0?'增加':'降低')+'了 '+n(Math.abs(delta)))+'。','Adding expression to clinical predictors '+(Math.abs(delta)<.0005?'left the out-of-fold C index essentially unchanged.':(delta>0?'increased':'decreased')+' the out-of-fold C index by '+n(Math.abs(delta))+'.')):
    m?t('衰老相关表达模型的内部验证 C 指数为 '+n(m.cIndex)+'。','The internally evaluated senescence model achieved a C index of '+n(m.cIndex)+'.'):
    mixedConclusion;
  const title=m?t(d.source+' 中细胞衰老相关表达特征、总生存与免疫微环境的关联',
    'Senescence-associated transcription, overall survival and the immune microenvironment in '+d.source):
    t(d.source+' 中衰老相关基因的表达聚类'+(strata.length?'、样本构成与':'与')+'免疫特征',
      'CellAge expression clusters'+(strata.length?', specimen composition':'')+' and immune profiles in '+d.source);
  section(title);
  section(t('摘要','Abstract'),[
    t('我们在 '+d.source+' 的 '+d.n+' 份标本中分析了 '+d.matched+' 个具有表达变异的 CellAge 基因。','We examined '+d.matched+' variable CellAge genes in '+d.n+' specimens from '+d.source+'.'),
    m?methodGuide:t('我们比较各表达簇的转录谱和推断的免疫组成。','We compared transcriptional programs and inferred immune composition across expression clusters.'),
    subtype?subtype+t('。','.'):'',
    d.platformAudit?.nested?senPlatformNote(d.platformAudit,t):'',
    m?t('死亡 '+m.events+' 例。117 种组合中，'+m.completed+' 种获得完整折外预测。嵌套筛选流程的折外 C 指数为 '+n(m.cIndex)+'。','We observed '+m.events+' deaths. Of 117 specifications, '+m.completed+' yielded complete out-of-fold predictions. The nested selection procedure achieved a pooled C index of '+n(m.cIndex)+'.'):'',
    example,
    d.immune.length?immuneCount+t('。','.'):'',
    sensitivitySummary,
    !m&&withinGSVA?t((withinImmune?'该组内':scope+'，')+hits(withinGSVA).length+'/'+withinGSVA.length+' 项 Hallmark GSVA 比较通过 BH 校正。',(withinImmune?'In that subset':scope)+', '+hits(withinGSVA).length+' of '+withinGSVA.length+' Hallmark GSVA comparisons passed BH correction.'):'',
    clinical?conclusion:'',
    m?t('上述结果来自单队列内部验证，临床应用前需在独立队列复核。','Independent evaluation is needed before clinical use.'):
      mixedConclusion+t('本次输入的生存资料不足以拟合预后模型。',' The supplied records did not support survival modeling.')
  ].filter(Boolean).join(t('',' ')));
  section(t('引言','Introduction'),
    t('衰老细胞的增殖状态、分泌谱和局部免疫环境彼此关联。在混合组织中，同一转录信号也可能源于不同细胞类型的比例变化。因此，在同一队列中考察表达分型、共表达网络和免疫组成，有助于提出更具体的细胞来源假设。',
      'Cellular senescence links altered proliferative capacity to secretory and immune programs. In bulk tissue, a shift in the abundance of a cell population can also change the apparent activity of these programs. Examining co-expression, transcriptional subtypes and immune composition in the same samples helps identify which signals warrant cellular localization.'),
    t('Xu 等在胶质瘤多队列中研究了衰老基因、预后和免疫治疗之间的联系 [1]。本研究将其思路应用于 '+d.source+'，'+(lead?'首先检验衰老基因的表达结构是否与更广泛的共表达模块相关。':'考察衰老相关转录模式的个体差异。'),'Xu and colleagues related senescence genes to prognosis and immunotherapy in multiple glioma cohorts [1]. We adapted this design to '+d.source+(lead?' and first asked whether structure in the senescence gene set coincided with broader co-expression modules.':' to characterize variation in senescence-associated expression across samples.'))+
      (m?t('随后独立评估衰老相关表达对生存排序的预测能力，避免把全队列分型信息带入模型选择。',' We separately assessed the ability of these transcripts to rank survival outcomes, keeping full-cohort subtyping outside model selection.'):''));
  const sourceInfo=d.tcga?t(
    d.source+' 的蛋白编码基因表达来自 '+provider+'，采用 STAR 定量的 log₂(TPM + 1)。',
    'We used STAR expression estimates for protein-coding genes from the '+provider+' ('+d.source+') on the log₂(TPM + 1) scale.')+
    (d.provider==='gdc'?t('下载时优先选择配对标本，每组至多 '+(d.groupCap||TCGA_GROUP_CAP)+' 份，分析范围限于已下载的子集。',
      ' The download prioritized pairs and sampled up to '+(d.groupCap||TCGA_GROUP_CAP)+' specimens per group. These estimates apply to the downloaded subset.'):''):
    d.custom?t('表达矩阵由研究者提供。','The investigators supplied the bulk expression matrix.'):d.study?t(
    '表达谱来自 '+d.study.platform+'。'+d.study.description.zh,
    'Expression was measured on the '+d.study.platform+' array. '+d.study.description.en):'';
  const selection=t('输入 '+d.input+' 份标本、'+d.features+' 个表达特征。','The input contained '+d.input+' specimens and '+d.features+' expression features. ')+
    (d.tcga?t('预后分析以患者为单位，选用条形码为 01 的原发肿瘤，排除其他标本 '+d.tissueExcluded+' 份。用条形码前 12 位标识患者。',
      'For patient-level analysis we selected primary tumors (sample code 01), excluding '+d.tissueExcluded+' other specimens. The first 12 barcode characters identified each participant. '):'')+
    (d.identified?t('在 '+d.identified+' 份有受试者编号的标本中，每人保留首份具备有效随访的标本，无有效随访者保留首份标本，去除 '+d.duplicates+' 份重复记录。',
      'Among '+d.identified+' specimens with participant IDs, we retained the first with usable follow-up per participant, or the first available specimen otherwise. This removed '+d.duplicates+' repeat records. '):'')+
    (d.retainedWithId<d.n?t('分析中有 '+(d.n-d.retainedWithId)+' 份标本缺乏明确的受试者编号，按标本计算，无法核实个体独立性。',
      'For '+(d.n-d.retainedWithId)+' analyzed specimens without explicit participant IDs, we used specimens as observations. Independence across donors could not be verified. '):'');
  const endpoint=m?t('总生存时间统一换算为月，死亡编码为 1，删失编码为 0。另排除 '+d.invalid+' 份缺少有效时间或结局的记录。随访来源为 ',
    'We converted overall survival to months, coded death as 1 and censoring as 0, and excluded '+d.invalid+' records with incomplete endpoints. Outcome fields were ')+d.endpoint:
    (d.endpointResolved?t('本次输入中有 '+d.usableEndpoints+' 份有效随访，记录到 '+d.observedDeaths+' 例死亡。未达到至少 20 份有效随访且至少 8 例死亡的预设门槛。',
      'There were '+d.usableEndpoints+' usable records with '+d.observedDeaths+' deaths, below the required 20 records and eight deaths. '):
      t('本次导入的记录中，无法确定每份标本对应的总生存时间、单位及死亡状态。','The imported records did not provide an unambiguous combination of overall survival time, units and vital status at the specimen level. '))+
    t('因此本次仅研究表达聚类及其相关特征，未拟合生存模型','We therefore restricted the analysis to expression clusters and their correlates');
  const mapping=t('使用 Xu 等补充数据 1 中的 CellAge '+d.panel.version+' 基因集（'+d.panel.genes.length+' 个基因）[1, 2]。按 HGNC 历史符号表统一名称，去除映射不唯一、表达不完整或合并后恒定的基因。',
      'We used the '+d.panel.genes.length+' genes in the CellAge '+d.panel.version+' panel listed in Supplementary Data 1 of Xu et al. [1, 2]. We reconciled historical HGNC symbols and excluded ambiguous mappings, incomplete measurements and invariant genes.')+
    (d.assay==='voom'?t('同一基因的计数相加，表达评分使用 log₂(CPM + 1)。组间差异分析对总计数至少为 10 的基因按文库大小校正，使用 voom 精度权重。',
      ' We summed counts by symbol and used log₂(CPM + 1) for expression profiles. For differential testing, we retained genes with at least 10 total counts and used library sizes and voom precision weights.'):
      (d.converted?t('线性归一化表达值先转换为 log₂(x + 1)。',' We transformed normalized linear expression as log₂(x + 1).'):'')+
      t('同一基因的多个特征在对数尺度取平均。',' We averaged multiple features per symbol on the log scale.'))+
    t('最终保留 '+d.total+' 个具有表达变异的基因，其中 '+d.matched+' 个属于该基因集。',
      ' This left '+d.total+' variable genes, including '+d.matched+' panel members.');
  const cluster=t('按基因标准化后，'+(pythonPlan()?'使用 Python 共识聚类':'ConsensusClusterPlus')+' 进行 100 次重采样，每次抽取 80% 的标本做欧氏距离 K 均值聚类。采用 Ward.D2 对共识距离（1 减共聚类频率）进行最终聚类。候选 K 为 2 至 '+Math.min(9,Math.floor(d.n/5))+'，每簇至少 3 份标本。选择共识距离平均轮廓系数最大的解，并列时依次选模糊配对比例（PAC，共识值在 0.1 和 0.9 之间）较低者和较小的 K。另用标准化表达谱的欧氏距离描述簇间分离程度。',
    'After standardizing each gene, we ran '+(pythonPlan()?'consensus clustering in Python':'ConsensusClusterPlus')+' with Euclidean k-means on 100 subsamples of 80% of specimens. Ward.D2 linkage on one minus the co-clustering frequency defined the final partitions. We examined K from 2 to '+Math.min(9,Math.floor(d.n/5))+' and required at least three specimens per cluster. We maximized mean silhouette on consensus distances, breaking ties by lower PAC (the proportion of sample pairs with consensus strictly between 0.1 and 0.9) and then smaller K. A second silhouette on Euclidean distances between standardized expression profiles described separation in expression space.');
  const network=d.networkReady?t(
    '用方差最高的 '+d.networkN+' 个基因构建有符号共表达网络。'+(d.fallback?'无候选软阈值达到 R² ≥ 0.85，使用备用值 6 和 deepSplit = 2，省略合并步骤。':'首个达到有符号拟合 R² ≥ 0.85 的软阈值为 '+d.beta+'，采用 deepSplit = 3，按特征向量相关距离在高度 0.25 迭代合并模块。')+'以 1 减拓扑重叠矩阵为距离，按平均连接法聚类、动态剪切，最小模块为 30 个基因。将 C1 编码为 0，其余表达簇编码为 1，按模块第一主成分与此指示变量的 Pearson 相关系数绝对值排序，统计首位模块与 CellAge 的重叠。',
    'We built a signed co-expression network from the '+d.networkN+' most variable genes. '+(d.fallback?'No power reached R² ≥ 0.85. We used the fallback power of 6, deepSplit = 2 and no module merging.':'The first power attaining a signed fit R² ≥ 0.85 was '+d.beta+'. We used deepSplit = 3 and iteratively merged modules at a height of 0.25 on eigengene correlation distance.')+' Average-linkage clustering on one minus topological overlap and dynamic tree cutting required at least 30 genes per module. We ranked modules by absolute Pearson correlation between the first principal component and cluster indicator (C1 = 0, all others = 1) and counted CellAge genes in the leading module.'):'';
  const survival=m?t(
    '按生存结局分层，设外层 '+m.outer+' 折、内层 '+m.inner+' 折，随机种子为 '+m.seed+'。在每个训练集内按单基因 Cox 得分统计量绝对值排序，保留至多 min(30, max(3, floor(死亡数/4))) 个可用基因，按训练集均值和标准差标准化。并列死亡时间采用 Breslow 法。'+
    '按 Xu 等补充数据 6 [1]，使用 '+bulkLanguage()+' 在单队列中拟合 117 种组合，其中 20 种直接建模，97 种增加特征筛选。逐步 Cox 按 AIC 前进、后退或双向搜索。岭回归 λ 取 4、1 或 0.25。弹性网 α 从 0.1 至 0.9，步长 0.1。弹性网和 Lasso 的 λ 取最大值的 75%、45% 或 20%，部分似然损失按死亡数取均值。'+
    'CoxBoost 最多更新 100 次，惩罚为死亡数的 9 倍。SuperPC 取 Cox 得分绝对值排名前半基因的第一主成分，偏最小二乘 Cox 最多取两个成分。随机生存森林使用 64 棵自助抽样树和对数秩分裂，梯度提升 Cox 使用 60 棵深度为 2 的树，学习率 0.05。线性生存支持向量机采用成对平方合页损失和 L2 正则化（C = 1）。'+
    '两阶段组合先取逐步 Cox、Lasso（最大 λ 的 45%）或 CoxBoost 的非零系数特征，或按森林分裂重要性保留正值且排名前半的特征。内层按可比样本对数加权的 Harrell C 选择组合和参数。记录拟合失败原因，只有折外预测完整的组合才计算汇总 C。'+
    (clinical?'相同折次独立比较临床和临床联合基因的岭 Cox 模型，临床变量为 '+clinicalNames+'。':'')+
    '以训练集评分中位数为高低风险分界，按训练分布标准化后汇总折外预测。Kaplan–Meier 曲线与对数秩检验用于描述风险组。森林及支持向量机评分在训练集内通过岭 Cox 校准（λ = 0.1）。用训练集 Breslow 基线风险估计死亡概率，以逆删失概率加权计算时间依赖性 AUC、Brier 分数和决策曲线。按预测风险分位比较预测与观察死亡率。最后在全队列重新调参和拟合，全队列单基因筛选采用 BH 校正。折外表现评价整个筛选流程。',
    m.methods+(clinical?' Complete clinical predictors were '+clinicalNames+'.':'')):'';
  const methods=[heading('数据来源与分析单位','Specimens and study design'),sourceInfo,
    selection+endpoint+cite('workflow')+t('。','.'),mapping,
    heading('聚类与共表达分析','Clustering and co-expression'),cluster,network];
  if(!d.networkReady)methods.push(t('网络分析需要至少 20 份样本、100 个可变基因和可用分型。本次未获得满足条件的网络。','The network step required at least 20 samples, 100 variable genes and an eligible partition. No network was available for this analysis.'));
  if(m)methods.push(heading('预后建模与验证','Prognostic modeling and validation'),survival,
    t('优先评估 12、36 和 60 个月。要求各时间点至少有 5 例死亡和 5 例随访超过该时间的样本，删失生存概率至少为 0.05，且处于各训练折随访范围内。若均不满足，尝试最接近死亡时间中位数的可评估时点。','We assessed 12, 36 and 60 months within the follow-up range of all training folds, requiring at least five deaths, five subjects followed beyond each horizon and censoring survival ≥0.05. If none qualified, we sought the supported event time nearest the median death time.'));
  methods.push(heading('次要分析与多重检验','Secondary comparisons and multiplicity'),
    (!m&&d.k>2?t('为进行预设二分类比较，将 C2 至 C'+d.k+' 合并记为 C2+。','For the binary contrast, we pooled C2 through C'+d.k+' as C2+. '):'')+
    t('以 '+a+' 为参照，比较 '+b+' 的表达与免疫特征。','We compared '+b+' with '+a+' as the reference group. ')+
    (de?t('差异分析使用 '+modelLabel(d.assay,true)+'，阈值为 |log₂FC| ≥ 1 且 BH 校正 P < 0.05。','Differential expression used '+modelLabel(d.assay,false)+' with |log₂FC| ≥ 1 and BH-adjusted P < 0.05. '):'')+
    (d.terms.length?t('以实际检验基因为背景，对差异基因做 GO 生物过程和 KEGG 单侧超几何检验。','We tested GO biological processes and KEGG pathways by one-sided hypergeometric tests against the genes tested for differential expression. '):'')+
    (d.gsea?t('Hallmark GSEA 按带方向的 −log₁₀ P 排序，纳入 15–500 个基因的集合。各集合大小随机抽样 999 次，正负富集分别标准化。','Hallmark GSEA ranked genes by signed −log₁₀ P and tested sets of 15–500 genes using 999 size-matched random gene sets and sign-specific normalization. '):'')+
    (d.gsva?t('GSVA 使用经验累积分布函数，纳入匹配 10–500 个基因的 Hallmark 集合。','GSVA used empirical cumulative distributions for Hallmark sets with 10–500 mapped genes.'):''),
    (d.immune.length?t('在原始线性尺度上对同一基因的特征取平均，使用 '+d.lmGenes+' 个 LM22 标志基因，按 CIBERSORT 思路拟合线性 ν 支持向量回归（ν = 0.25、0.50、0.75）。负权重置零并归一化，选择均方根误差最小者。该步骤未额外进行分位数标准化或反卷积置换检验。','We estimated relative immune composition by a CIBERSORT-style ν-support vector regression on '+d.lmGenes+' LM22 markers after averaging features on the linear scale. We fitted linear models at ν = 0.25, 0.50 and 0.75, clipped negative weights, normalized to unit sum and retained the lowest root mean squared error. This step omitted additional quantile normalization and deconvolution permutation testing. '):'')+
    (d.mcp?t('MCP-counter 标志基因取平均表达。','We averaged MCP-counter marker expression. '):'')+
    (d.plots.estimate?t('ESTIMATE 通过样本内加权排序计算免疫及基质评分。','ESTIMATE used within-sample weighted ranks for immune and stromal signatures. '):'')+
    (d.plots['immune-xCell']?t('按 xCell 参考集计算富集，经过平台校准和非负溢出补偿。','We calibrated xCell reference enrichment by assay and applied nonnegative spillover compensation. '):'')+
    t('免疫评分、检查点与 GSVA 使用双侧 Wilcoxon 秩和检验。分别在基因、模块、每个通路库和各免疫方法内采用 Benjamini–Hochberg（BH）校正。','We used two-sided Wilcoxon rank-sum tests for immune scores, checkpoints and GSVA. Benjamini–Hochberg (BH) adjustment was separate for genes, modules, each pathway library and each immune assay.')+
    (d.response?t('有免疫治疗记录者按组比较客观应答率，采用双侧 Fisher 精确检验。',' We compared recorded objective responses by two-sided Fisher exact test.'):''),
    sens?t('为检验样本构成的影响，选择两侧均有至少 5 份标本且总数最大的输入组。保留全队列的表达簇标签及样本评分，在该组内重新拟合可用的差异表达模型，并对可用的 LM22、Hallmark GSVA 与检查点表达分别重复秩和检验。各类检验在子集内重新进行 BH 校正。该比较与主分析共享样本。',
      'To assess sensitivity to sample composition, we used the largest input group with at least five specimens on each side. We held the original cluster assignments and per-sample scores fixed, repeated the available expression and rank tests within this group and reapplied BH correction separately for genes, LM22 fractions, Hallmark GSVA scores and checkpoint transcripts. This subset overlaps the primary analysis.'):'',
    heading('软件和复现','Software and reproducibility'),
    [de?.runtime,d.versions,d.k&&t('聚类随机种子 2026','Clustering seed 2026'),
      (d.gsea||d.gsva)&&libraries.hallmark[0],d.gsea&&'GSEA seed 2026',
      d.terms.some(x=>x.library==='GO BP')&&libraries.bp[0],d.terms.some(x=>x.library==='KEGG')&&libraries.kegg[0],
      m&&t('建模种子 ','Model seed ')+m.seed,releaseQuery.slice(3)].filter(Boolean).join(' · '));
  section(t('方法','Methods'),...methods);

  const results=[];
  if(d.k){
    const sizes=Array.from({length:d.k},(_,i)=>'C'+(i+1)+' (n = '+d.cluster.filter(k=>k===i+1).length+')');
    results.push(heading('表达聚类与样本来源','Expression clusters and sample composition'),
      subtype+t('，分别为 ', ' comprising ')+join(sizes)+
      t('。按共识距离计算的平均轮廓系数为 '+n(metric.silhouette)+'，PAC 为 '+n(metric.pac)+'。按标准化表达谱欧氏距离计算，轮廓系数为 '+n(metric.expression),
        '. The mean silhouette was '+n(metric.silhouette)+' on consensus distances (PAC '+n(metric.pac)+') and '+n(metric.expression)+' on Euclidean distances in standardized expression space')+cite('consensus','pac','cdf')+t('。','.'));
    if(d.platformAudit){
      const distribution=d.platformAudit.rows.map(x=>x.label+' ('+x.counts.join('/')+')').join(t('、',', '));
      results.push(t('按 C1 至 C'+d.k+' 顺序，各平台的样本数为 '+distribution+'。',
        'Sample counts across C1 to C'+d.k+' were '+distribution+'. ')+senPlatformNote(d.platformAudit,t));
    }
    if(strata.length){
      const distribution=strata.map(x=>label(x.label)+' ('+x.total+')').join(t('、',', '));
      results.push(t('标本来源包括'+distribution,'The cohort comprised '+distribution)+cite('specimens')+t('。','. ')+
        example+(!m&&d.k===2?t('各簇样本构成见表 1。',' Table 1 gives counts and within-cluster percentages.'):''));
    }
  }
  if(lead)results.push(heading('共表达模块与表达簇的关联','Co-expression modules associated with cluster membership'),
    t('在 '+d.modules.length+' 个共表达模块中，'+lead.name+' 与 '+cls+' 相对 C1 的分组指标相关系数绝对值最大（r = '+n(lead.r)+'，'+bh(lead.q)+'）。该模块的 '+lead.size+' 个基因中有 '+d.shared.length+' 个属于 CellAge',
      'Among '+d.modules.length+' co-expression modules, '+lead.name+' showed the largest absolute correlation with '+cls+' versus C1 (r = '+n(lead.r)+', '+bh(lead.q)+'). Of its '+lead.size+' genes, '+d.shared.length+' belonged to CellAge')+cite('power','tree','modules')+t('。','.')+
    (m?t('生存模型的特征由各训练折单独筛选。',' Survival features were selected separately within each training fold.'):''));
  if(m){
    const choices=m.candidates.filter(c=>c.selected).map(c=>c.name+' ('+c.selected+'/'+m.outer+')');
    results.push(heading('生存预测与风险分层','Survival prediction and risk stratification'),
      t('在 117 种预设组合中，'+m.completed+' 种有完整折外预测。各外层训练集选择的模型及入选折数为 ',
        'Complete held-out scores were available for '+m.completed+' of 117 specifications. Outer training sets selected ')+join(choices)+
      t('。筛选流程折外 C 指数为 '+n(m.cIndex)+'，共 '+m.pairs+' 个可比样本对。全队列重拟合选择了 '+m.model+'，有 '+sig.length+(m.featureImportance?' 个特征的重要性大于零':' 个非零系数'),
        '. Across '+m.pairs+' comparable pairs, the pooled C index was '+n(m.cIndex)+'. The final '+m.model+' refit yielded '+sig.length+(m.featureImportance?' positive feature importance estimates':' nonzero coefficients'))+
        (sig.length?t('，包括 ',' for ')+join(sig):'')+cite('models','weights')+t('。','.'),
      t('按各训练折中位数划分，低风险组 '+d.counts[0]+' 人，高风险组 '+d.counts[1]+' 人。','The training-fold medians assigned '+d.counts[0]+' patients to low risk and '+d.counts[1]+' to high risk. ')+
        (Number.isFinite(m.logrank.p)?t('两组的探索性对数秩检验 ','The exploratory log-rank test gave ')+p(m.logrank.p)+cite('risk','survival')+t('。','. '):'')+
        (m.horizons.length?t('各时点死亡风险的 AUC 与 Brier 分数分别为 ','Time-specific AUC and Brier estimates were ')+
          join(m.horizons.map(h=>t(Number(h.time.toFixed(1))+' 个月 ',Number(h.time.toFixed(1))+' months ')+n(h.auc)+' / '+n(h.brier)))+cite('roc','calibration','decision')+t('。','.'):t('可用随访长度不足以绘制时间依赖性 ROC 曲线。','Follow-up did not support time-specific discrimination estimates.')));
    if(clinical)results.push(t('临床模型（'+clinicalNames+'）和临床联合基因模型的折外 C 指数分别为 '+n(clinical.clinical.cIndex)+' 和 '+n(clinical.combined.cIndex)+'。','The clinical model ('+clinicalNames+') and the combined model achieved out-of-fold C indices of '+n(clinical.clinical.cIndex)+' and '+n(clinical.combined.cIndex)+'. ')+
      conclusion.slice(0,-1)+cite('clinical')+t('。','.'));
  }
  if(de){
    results.push(heading(m?'风险相关的转录程序':'表达簇之间的转录差异','Transcriptional programs across '+risk),
      t('在 '+de.rows.length+' 个受检基因中，'+b+' 相对 '+a+' 有 '+de.up+' 个表达较高、'+de.down+' 个表达较低','Of '+de.rows.length+' tested genes, '+de.up+' showed higher and '+de.down+' lower expression in '+b+' compared with '+a)+cite('pca','volcano','de-heat')+t('。','. ')+
      (!m&&de.up+de.down?t('这 '+(de.up+de.down)+' 个基因中有 '+de.overlap+' 个也参与了聚类。','Of these '+(de.up+de.down)+' genes, '+de.overlap+' also contributed to the clustering itself. '):'')+
      (d.oraSkipped?t('差异基因或受检背景不足，省略过度富集检验。','We omitted overrepresentation tests because the hit list or measured background was insufficient.'):
        [...new Set(d.terms.map(x=>x.library))].map((library,i,libraries)=>{
          const terms=d.terms.filter(x=>x.library===library),passed=hits(terms);
          const first=passed[0];
          return t(library+' 中 '+passed.length+'/'+terms.length+' 项通过校正',passed.length+' of '+terms.length+' '+library+' terms passed correction')+
            (first?t('，其中包括 ', ', including ')+first.name+' ('+bh(first.q)+')'+
              t('，其中 '+first.up+' 个重叠基因在'+b+'表达较高、'+first.down+' 个较低',
                ' with '+first.up+' overlapping genes higher and '+first.down+' lower in '+b):'')+
            (i===libraries.length-1?cite('enrichment'):'')+t('。','. ');
        }).join('')));
    if(d.gsea||d.gsva)results.push([d.gsea?t('Hallmark GSEA 中有 '+hits(d.gsea).length+'/'+d.gsea.length+' 个基因集达到显著性标准。',hits(d.gsea).length+' of '+d.gsea.length+' Hallmark sets met the GSEA criterion.'):'',
      topSet?t(topSet.name+' 的信号偏向'+(topSet.nes>0?b:a)+'（NES = '+n(topSet.nes)+'，'+bh(topSet.q)+'）。',topSet.name+' was enriched toward '+(topSet.nes>0?b:a)+' (NES = '+n(topSet.nes)+', '+bh(topSet.q)+').'):'',
      d.gsva?t('GSVA 在 '+hits(d.gsva).length+'/'+d.gsva.length+' 个通路中检出组间差异','GSVA detected group differences in '+hits(d.gsva).length+' of '+d.gsva.length+' pathways'):''
    ].filter(Boolean).join(t('',' ')).replace(/[.。]$/,'')+cite('gsea','gsva')+t('。','.'));
  }
  if(d.immune.length||d.markers.length||d.response){
    results.push(heading('免疫组成与检查点','Immune composition and checkpoints'));
    if(d.immune.length)results.push(immuneCount+cite('immune','lm22')+t('。','. ')+
      (topImmune?t('以 '+topImmune.name+' 为例，'+b+'与'+a+'的平均相对比例分别为 '+(100*topImmune.comparison).toFixed(2)+'% 和 '+(100*topImmune.reference).toFixed(2)+'%（'+bh(topImmune.q)+'）。','For '+topImmune.name+', the mean fractions were '+(100*topImmune.comparison).toFixed(2)+'% in '+b+' and '+(100*topImmune.reference).toFixed(2)+'% in '+a+' ('+bh(topImmune.q)+').'):''));
    if(d.markers.length)results.push(t('在 '+d.markers.length+' 个受检免疫检查点相关基因中，'+hits(d.markers).length+' 个达到 BH 校正 P < 0.05','Of '+d.markers.length+' measured checkpoint-related genes, '+hits(d.markers).length+' met the BH-adjusted P < 0.05 criterion')+
      (hits(d.markers).length?t('，分别为 ',': ')+join(hits(d.markers).map(x=>x.name+' ('+(x.effect>0?'+':'')+n(x.effect)+')'))+t('。括号内为组间平均表达差值（log₂）','. Values in parentheses are mean log₂ expression differences'):'')+cite('markers')+t('。','.'));
  }
  if(d.mcpStats||d.xcell||d.combined){
    const comparisons=[['MCP-counter',d.mcpStats],['xCell',d.xcell]].filter(([,x])=>x);
    results.push(comparisons.map(([name,x])=>t(name+' 的 '+x.passed+'/'+x.tested+' 项评分达到校正阈值。',x.passed+' of '+x.tested+' '+name+' scores met the adjusted threshold. ')+
      (x.composite?t('后者包括 '+(x.tested-x.composite)+' 项细胞特征和 '+x.composite+' 项综合评分。','The xCell family comprised '+(x.tested-x.composite)+' cell signatures and '+x.composite+' composite scores. '):'')).join('').trimEnd().replace(/[.。]$/,'')+
      (d.combined?t('。'+a+'和'+b+'的平均 ESTIMATE 综合评分分别为 ','. Mean composite ESTIMATE scores in '+a+' and '+b+' were ')+
        d.combined.low.toFixed(1)+t(' 和 ',' and ')+d.combined.high.toFixed(1)+' ('+bh(d.combined.q)+')':'')+
      cite('mcp','xcell','estimate')+t('。','.'));
  }
  const subsetPathway=withinGSVA?.find(x=>x.name===topSet?.name);
  const subsetCell=withinImmune?.find(x=>x.name===topImmune?.name);
  if(sens){
    const subset=sens.de;
    results.push(heading('同一输入组内的敏感性分析','Sensitivity to specimen composition'),
      t('限定为'+label(sens.label)+'后，原 '+a+' 和 '+b+' 分别有 '+sens.arms[0]+' 和 '+sens.arms[1]+' 份标本。',
        'Restricting the comparison to “'+sens.label+'” left '+sens.arms[0]+' specimens in '+a+' and '+sens.arms[1]+' in '+b+'. ')+
      (subset?t('重新拟合后，'+subset.tested+' 个受检基因中 '+subset.hits+' 个达到差异表达阈值。',
        'Refitting the expression model identified '+subset.hits+' of '+subset.tested+' genes at the same thresholds. '):'')+
      (subset?.comparable?t('主分析中可复核的 '+subset.comparable+' 个差异基因中，'+subset.consistent+' 个仍达标且方向一致（'+(100*subset.consistent/subset.comparable).toFixed(1)+'%）。',
        'Of the '+subset.comparable+' full-cohort differences that could be retested, '+subset.consistent+' ('+(100*subset.consistent/subset.comparable).toFixed(1)+'%) retained both their direction and threshold status.'):''));
    if(withinGSVA)results.push(t('在 '+withinGSVA.length+' 项 Hallmark GSVA 组间比较中，'+hits(withinGSVA).length+' 项通过 BH 校正。','Of '+withinGSVA.length+' Hallmark GSVA comparisons, '+hits(withinGSVA).length+' passed BH correction. ')+
      (subsetPathway?t(subsetPathway.name+' 的组间评分均值差为 '+n(subsetPathway.delta)+'（'+b+' 减 '+a+'，'+bh(subsetPathway.q)+'）。',
        'For '+subsetPathway.name+', the mean score difference ('+b+' minus '+a+') was '+n(subsetPathway.delta)+' ('+bh(subsetPathway.q)+').'):''));
    if(withinImmune)results.push(t('LM22 组间比较有 '+hits(withinImmune).length+'/'+withinImmune.length+' 项达到校正阈值。',
      'For LM22, '+hits(withinImmune).length+' of '+withinImmune.length+' comparisons met the adjusted threshold. ')+
      (subsetCell?t(subsetCell.name+' 的平均相对比例在 '+a+' 和 '+b+' 中分别为 '+(100*subsetCell.reference).toFixed(2)+'% 和 '+(100*subsetCell.comparison).toFixed(2)+'%（'+bh(subsetCell.q)+'）。',
        'For '+subsetCell.name+', the estimated fractions averaged '+(100*subsetCell.reference).toFixed(2)+'% in '+a+' and '+(100*subsetCell.comparison).toFixed(2)+'% in '+b+' ('+bh(subsetCell.q)+').'):''));
    if(withinMarkers){
      const markers=hits(withinMarkers);
      results.push(t('检查点相关基因中 '+markers.length+'/'+withinMarkers.length+' 个达到校正阈值','Among checkpoint transcripts, '+markers.length+' of '+withinMarkers.length+' met the threshold')+
        (markers.length?t('，包括 ', ', including ')+join(markers.map(x=>x.name+' (Δlog₂ = '+n(x.delta)+', '+bh(x.q)+')')):'')+t('。','.'));
    }
  }
  if(m){
    results.push(heading('风险组的临床特征','Clinical characteristics across risk groups'),
      t('表 1 按折外风险组汇总随访结局及可用的临床特征。','Table 1 summarizes follow-up outcomes and available clinical characteristics by out-of-fold risk. '));
    if(d.clinical.age&&d.counts.every(x=>x>0)){
      const medians=d.counts.map((_,g)=>medianFinite(d.clinical.age.filter((v,i)=>d.groups[i]===g)));
      results.push(t('低风险组和高风险组的中位年龄分别为 '+medians[0]+' 岁和 '+medians[1]+' 岁','Median age was '+medians[0]+' years in the low-risk group and '+medians[1]+' years in the high-risk group')+cite('risk-clinical')+t('。','.'));
    }else if(cite('risk-clinical')){
      results.push(t('按可用的临床变量分层展示折外风险评分','We examined out-of-fold scores across the available clinical strata')+cite('risk-clinical')+t('。','.'));
    }
    if(cite('nomogram'))results.push(t('列线图按全队列联合模型计算各时点生存概率','The nomogram translates the full-cohort combined model into survival probabilities')+cite('nomogram')+t('。','.'));
  }
  if(d.response){
    const x=d.response;
    results.push(heading('免疫治疗应答','Immunotherapy response'),
      t('在可核实应答的样本中，'+a+'和'+b+'分别有 '+x.a.hits+'/'+x.a.n+' 和 '+x.b.hits+'/'+x.b.n+' 例出现客观应答','Among patients with recorded outcomes, '+x.a.hits+'/'+x.a.n+' in '+a+' and '+x.b.hits+'/'+x.b.n+' in '+b+' had an objective response')+' (Fisher, '+p(x.p)+')'+cite('ici-response')+t('。','.'));
  }
  section(t('结果','Results'),...results);
  if(m){
    const table=senCohortTable(d,zh);
    section(t('表 1　折外风险组的队列特征','Table 1. Cohort characteristics by out-of-fold risk'),{table});
  }else if(d.k===2&&strata.length){
    const table=[[t('输入组别','Input group'),'C1 (n = '+d.counts[0]+')','C2 (n = '+d.counts[1]+')',t('总计','Total')],
      ...strata.map(x=>[label(x.label),...x.arms.map((v,i)=>v+' ('+(100*v/d.counts[i]).toFixed(1)+'%)'),String(x.total)])];
    section(t('表 1　各表达簇的标本构成（列百分比）','Table 1. Specimen counts and column percentages by cluster'),{table});
  }
  const refit=m?.candidates.find(x=>x.name===m.model);
  const concordant=hits(d.gsea).filter(set=>hits(d.gsva).some(x=>x.name===set.name&&x.effect*set.nes>0));
  const attenuated=withinImmune&&hits(withinImmune).length<hits(d.immune).length;
  const pathwayRetained=subsetPathway?.q<.05&&subsetPathway.delta*topSet.nes>0;
  const separation=metric&&Number.isFinite(metric.expression)&&metric.expression<metric.silhouette;
  const pathwayConclusion=pathwayRetained?t(
    '在'+label(sens.label)+'中，'+topSet.name+' 的 GSVA 评分以 '+(topSet.nes>0?b:a)+' 较高，方向与全队列 GSEA 一致。',
    'Within “'+sens.label+'”, '+topSet.name+' GSVA scores were higher in '+(topSet.nes>0?b:a)+', consistent with the direction of full-cohort enrichment.'):
    topSet?t('全队列中 '+topSet.name+' 富集于 '+(topSet.nes>0?b:a)+'。',topSet.name+' was enriched toward '+(topSet.nes>0?b:a)+' in the full cohort.'):'';
  const compositionDiscussion=mainLabel?t(
    '两个比较组中，'+label(mainLabel.label)+'所占比例相差 '+(100*strongestGap.gap).toFixed(1)+' 个百分点。转录差异可能部分来自标本构成差异。仅凭这些结果无法将表达簇解释为疾病内在亚型。',
    'The proportion of samples labeled “'+mainLabel.label+'” differed by '+(100*strongestGap.gap).toFixed(1)+' percentage points between the two comparison groups. Differences in sample composition could therefore contribute to the transcriptional contrast. The clusters cannot be interpreted as intrinsic disease subtypes on this evidence alone.'):'';
  section(t('讨论','Discussion'),
    m?t('本研究将“转录状态是否相似”和“这些状态能否预测随访结局”分开检验。前者基于全部样本的表达相似性，后者以患者为验证单位。'+(clinical?'临床变量提供了衡量基因表达增量信息的参照。联合模型与临床模型的差异需要结合样本量和事件数解释。':'本队列缺少完整的可用临床协变量，因而无法评估基因评分带来的额外信息。'),
      'The analysis separated transcriptional similarity from the ability to rank survival outcomes. Clusters summarize expression in the whole cohort, whereas the survival comparison holds out individual patients. '+(clinical?'The clinical model provided a benchmark for assessing the extra information in expression. The difference between the combined and clinical models must be interpreted in relation to the number of events.':'The lack of complete clinical predictors prevented assessment of incremental information.')):
      compositionDiscussion||t('表达谱聚类在本批标本中概括了衰老相关转录本的共同变化。需要结合独立的标本来源信息评估分组构成的影响。',
        'Clustering summarizes the joint variation of senescence-related transcripts. Additional specimen annotations would help assess how sampling influenced the partition.'),
    separation?t('在共识距离下，轮廓系数高于表达空间中的数值。重采样时倾向于同簇的标本，在原始标准化表达空间中仍可彼此接近或与其他簇重叠。',
      'The silhouette was higher for consensus distances than for expression distances. Repeated assignment to the same cluster can coexist with considerable overlap between expression profiles.'):'',
    refit?t('全队列重拟合所用的 '+refit.name+' 在 '+m.outer+' 个外层训练集中入选 '+refit.selected+' 次。',
      'The full-cohort algorithm, '+refit.name+', was selected in '+refit.selected+' of '+m.outer+' outer training sets.')+
      (Number.isFinite(refit.cIndex)?t('固定这一组合时的折外 C 指数为 '+n(refit.cIndex)+'。该指标仅用于描述单个组合的表现。',
        ' Holding this specification fixed gave a descriptive out-of-fold C index of '+n(refit.cIndex)+'.'):
        t('该组合未能在所有外层折完成预测，故省略其单独的汇总 C 指数。',' Incomplete outer predictions precluded a pooled C estimate for that specification.')):'',
    concordant.length?t('在全队列中，'+concordant.length+' 项 Hallmark 基因集同时通过 GSEA 与 GSVA 的校正阈值且方向一致，包括 '+join(concordant.slice(0,3).map(x=>x.name))+'。两种分析使用同一表达矩阵，反映同一信号在基因排序与样本评分中的表现。',
      'In the full cohort, GSEA and GSVA agreed in direction and met their respective thresholds for '+concordant.length+' Hallmark sets, including '+join(concordant.slice(0,3).map(x=>x.name))+'. These results link the gene-level ranking to per-sample scores derived from the same measurements.'):'',
    d.terms.some(x=>x.library==='KEGG'&&x.q<.05)?t('KEGG 通路名称反映数据库对重叠基因的归类，不能据此诊断感染或其他疾病。',
      'KEGG terms describe shared gene annotations. A disease name in this analysis provides no diagnostic evidence for that condition.'):'',
    attenuated?t('限定输入组别后，达到阈值的 LM22 项目减少。标本构成发生变化、样本量下降以及组间效应变化都可能影响检验结果。各类细胞的相对比例之和固定，判定绝对数量变化还需组织学计数。',
      'Fewer LM22 comparisons met the threshold in the restricted analysis. The change could reflect different specimen composition, smaller sample size or a change in effect size. The fractions sum to one, so absolute changes in cell abundance require direct measurement.'):
      topImmune?t('LM22 各类细胞的相对比例之和固定，'+topImmune.name+' 的相对比例变化也可能由其他细胞的变化引起。','Because LM22 fractions sum to one, changes in other cell populations can affect the estimated share of '+topImmune.name+'.'):'',
    heading('局限性','Limitations'),
    t('表达簇、共表达模块和组间检验使用了同一批表达数据。BH 校正仅处理各检验家族内的多重比较，无法消除先聚类再检验带来的选择偏差。衰老相关转录本丰度不能直接量化衰老细胞数。',
      'The same expression profiles informed clustering, network construction and testing. BH adjustment addresses multiplicity within each family but leaves selection from data-derived grouping uncorrected. The contrasts are descriptive. Transcript levels alone cannot quantify senescent cells.')+
      (sens?t('子集沿用全队列簇标签，仍需在独立样本中重新聚类并检验。',' The restricted analysis reused full-cohort labels. Independent specimens would be needed to assess whether the partition recurs.'):'')+
      (d.retainedWithId<d.n?t('未标识的重复取样可能使统计不确定性被低估。',' Unidentified repeat sampling could lead to underestimated uncertainty.'):'')+
      (m?t('单队列内部交叉验证无法替代独立人群验证。折外风险组共享训练信息，对数秩检验仅用于描述。',' Internal cross-validation leaves transportability to independent populations untested. Overlapping training sets make the log-rank comparison descriptive.'):'')+
      (d.response?t('免疫治疗应答的观察性比较仍受治疗选择和临床混杂影响。',' Observational response comparisons remain subject to treatment selection and clinical confounding.'):t('缺少充分的免疫治疗结局，因而无法判断治疗获益。',' The available data did not support an assessment of benefit from checkpoint blockade.')),
    m?.warnings.length?t('模型诊断见随附的参数记录。','Model diagnostics: '+m.warnings.join(' ')):'',
    d.unavailable.length?t('未取得有效结果的分析为 ','Unavailable analyses included ')+join(d.unavailable)+t('。','. '):'');
  const immuneConclusion=attenuated?t(
    '限定为'+label(sens.label)+'后，达到 BH 校正 P < 0.05 的 LM22 细胞类型由 '+hits(d.immune).length+' 类减少至 '+hits(withinImmune).length+' 类，免疫组成差异对分析样本的选择较敏感。',
    'Restriction to “'+sens.label+'” reduced the number of LM22 comparisons meeting BH-adjusted P < 0.05 from '+hits(d.immune).length+' to '+hits(withinImmune).length+', suggesting sensitivity to specimen selection.'):'';
  section(t('结论','Conclusion'),[conclusion,pathwayConclusion,immuneConclusion,
    !topSet&&lead?t(lead.name+' 与表达簇的相关系数为 '+n(lead.r)+'。',lead.name+' correlated with cluster membership at r = '+n(lead.r)+'.'):''
  ].filter(Boolean).join(t('',' ')));
  section(t('数据与代码','Data and code availability'),d.geoTitle||'',dataSource,
    d.tcga&&d.endpointResolved?d.endpoint:'',
    coverageSource,
    'https://github.com/BOBOgdpu/bioinfo-workbench/tree/pages-v63');
  const refs=['Xu T, Huang J, Liu Y, et al. A machine learning-defined cellular senescence signature systematically enhances prognostication and guides immunotherapy strategies for the treatment of gliomas. npj Precis Oncol. 2026;10:58. doi:10.1038/s41698-025-01260-6.',
    'Avelar RA, Ortega JG, Tacutu R, et al. A multidimensional systems biology analysis of cellular senescence in aging and disease. Genome Biol. 2020;21:91. doi:10.1186/s13059-020-01990-9.',
    ...[/^GSE/.test(d.source)&&'geo','consensus',d.networkReady&&'wgcna',d.networkReady&&'dynamicTree',m&&'cox',m&&'prediction',de&&'limma',d.assay==='voom'&&'voom','bh',d.terms.length&&'go',d.terms.length&&'kegg',d.gsea&&'gsea',d.gsva&&'gsva',d.immune.length&&'cibersort',d.mcp&&'immune',d.plots.estimate&&'estimate',d.plots['immune-xCell']&&'xcell'].map(key=>papers[key]).filter(Boolean)];
  const references={};
  if(d.study?.reference){
    const position=refs.indexOf(papers.geo)+1;
    refs.splice(position||2,0,d.study.reference);
    references.sourcePaper=refs.indexOf(d.study.reference)+1;
  }
  for(const [key,value] of Object.entries(papers)){
    const pos=refs.indexOf(value);
    if(pos>=0)references[key]=pos+1;
  }
  // Numbers follow the actual methods retained in this run.
  const matchers=[
    [sourceInfo||selection,['geo','sourcePaper']],
    [cluster,['consensus']],
    [network,['wgcna','dynamicTree']],
    [survival,['cox','prediction']],
    [t('以 '+a+' 为参照','We compared '+b+' with'),['limma','voom','bh','go','kegg','gsea','gsva']],
    [t('免疫评分、检查点与 GSVA','We used two-sided Wilcoxon rank-sum'),['cibersort','immune','estimate','xcell']]
  ];
  const body=parts.find(([title])=>title===t('方法','Methods'));
  matchers.forEach(([start,keys])=>{
    if(!start)return;
    const ids=keys.map(k=>references[k]).filter(Boolean);
    const i=body.findIndex(line=>typeof line==='string'&&line.includes(start));
    if(i>0&&ids.length)body[i]=body[i].trimEnd().replace(/[.。]$/,end=>' ['+ids.join(', ')+']'+end);
  });
  section(t('参考文献','References'),...refs.map((x,i)=>'['+(i+1)+'] '+x));
  return parts;
}
