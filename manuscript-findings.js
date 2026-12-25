'use strict';

// Link measured contrasts to pathway and cell signatures in the current run.
// These descriptive overlaps are computed after, and never enter, hub selection.
function manuscriptFindings({rows,settings,zh,ref,test,hubs,deg}){
  const {cuts={}}=settings;
  const say=(cn,en)=>zh?cn:en;
  const list=items=>zh?items.join('、'):new Intl.ListFormat('en').format(items);
  const pct=(n,total)=>(100*n/total).toFixed(1)+'%';
  const pass=(p,cut)=>p!=null&&p!==''&&Number.isFinite(+p)&&+p>=0&&+p<cut;
  const sign=value=>Math.sign(Number(value));
  const relative=value=>sign(value)>0?say('较高','higher'):say('较低','lower');
  const normalized=symbol=>symbol.trim().toUpperCase();
  const names=text=>new Set((text||'').split(';').filter(Boolean).map(normalized));
  const hitsIn=(symbols,text)=>{
    const members=names(text);
    return symbols.filter(symbol=>members.has(normalized(symbol)));
  };
  const discussion=[],conclusions=[];
  let de='',immune='',network='',functional='',model='',exploration='';
  const hallmark=rows('GSEA-hallmark');
  const sets=hallmark.filter(x=>pass(x.BH_FDR,cuts.gseaQ)&&sign(x.NES))
    .sort((a,b)=>a.BH_FDR-b.BH_FDR||Math.abs(b.NES)-Math.abs(a.NES));
  const e2f=sets.find(x=>/^E2F targets$/i.test(x.pathway));
  const checkpoint=sets.find(x=>/^G2[ -\/]M checkpoint$/i.test(x.pathway));
  const cycle=e2f&&checkpoint&&sign(e2f.NES)===sign(checkpoint.NES);
  const cycleGroup=cycle&&(+e2f.NES>0?test:ref);
  const cycleSets=cycle?[e2f,checkpoint]:[];
  const cellCycle=rows('DEG-kegg').find(x=>/^cell cycle$/i.test(x.term)&&pass(x.padj,cuts.oraQ));
  const sameScore=cycle&&cycleSets.every(set=>rows('GSVA-phenotype').some(x=>
    x.library==='Hallmark'&&x.pathway===set.pathway&&pass(x.padj,cuts.gsvaQ)&&sign(x.difference)===sign(set.NES)));
  if(cycle){
    de=say('E2F 靶基因和 G2/M 检查点基因均在'+cycleGroup+'一端富集，提示与细胞周期进程相关的转录信号增强。',
      'Enrichment of both E2F targets and G2/M checkpoint genes in '+cycleGroup+' suggests a coordinated increase in transcripts associated with cell cycle progression.');
    if(sameScore)de+=say('这两个基因集的样本级 GSVA 评分也呈相同方向的差异。',
      ' Sample-level GSVA scores for both gene sets differed in the same direction.');
  }else if(sets.length){
    const lead=sets[0];
    const group=+lead.NES>0?test:ref;
    de=say('全基因排序中，'+lead.pathway+' 的核心富集基因集中在'+group+'一端，提示这一表达特征具有方向性。',
      'The leading-edge genes for '+lead.pathway+' clustered toward the '+group+' end of the ranking, indicating a directional shift across the signature.');
  }else if(hallmark.length){
    de=say('在 Hallmark 基因集中，全基因排序未检出符合预设校正标准的协同表达变化。',
      'The ranked expression profile showed no coordinated Hallmark shift meeting the prespecified adjusted threshold.');
  }

  const composition=rows('LM22-groups');
  const significant=composition.filter(x=>pass(x.padj,cuts.immQ)&&sign(x.delta))
    .sort((a,b)=>Math.abs(b.delta)-Math.abs(a.delta));
  const cellNames={
    'Monocytes':['单核细胞','monocytes'],'Neutrophils':['中性粒细胞','neutrophils'],
    'Mast.cells.resting':['静息肥大细胞','resting mast cells'],'Mast.cells.activated':['活化肥大细胞','activated mast cells'],
    'T.cells.CD8':['CD8⁺ T 细胞','CD8⁺ T cells'],'T.cells.CD4.memory.activated':['活化记忆 CD4⁺ T 细胞','activated memory CD4⁺ T cells'],
    'Macrophages.M0':['M0 巨噬细胞','M0 macrophages'],'Macrophages.M1':['M1 巨噬细胞','M1 macrophages'],
    'Macrophages.M2':['M2 巨噬细胞','M2 macrophages']
  };
  const cell=id=>Object.hasOwn(cellNames,id)?say(...cellNames[id]):id.replace(/\.+/g,' ').trim();
  const changes=[];
  if(significant.length){
    const lead=significant[0];
    const opposite=significant.find(x=>sign(x.delta)!==sign(lead.delta));
    for(const entry of [lead,opposite].filter(Boolean)){
      const name=cell(entry.cell),direction=relative(entry.delta);
      changes.push(say(name+'的相对比例'+direction,'a '+direction+' estimated fraction of '+name));
    }
    immune=say('在通过校正的细胞类型中，'+test+'与'+ref+'之间相对比例差异最大的是'+cell(lead.cell)+'。'+
      (opposite?'与之方向相反的变化以'+cell(opposite.cell)+'最为突出。':''),
      'Among cell types meeting the adjusted threshold, the largest absolute shift in relative abundance involved '+cell(lead.cell)+'.'+
      (opposite?' The largest countervailing shift involved '+cell(opposite.cell)+'.':''));
    const account=[];
    const immuneScore=rows('ESTIMATE-groups').find(x=>x.score==='Immune');
    const xCell=rows('xCell-groups').find(x=>x.signature===lead.cell.replace(/\./g,' '));
    const monocytic=rows('MCP-groups').find(x=>x.signature==='Monocytic lineage');
    if(lead.cell==='Monocytes'){
      if(xCell&&pass(xCell.BH,cuts.immQ)&&sign(xCell.difference)===sign(lead.delta))
        account.push(say('xCell 单核细胞评分与 LM22 单核细胞比例变化方向一致。','The xCell monocyte score and the LM22 monocyte fraction shifted in the same direction.'));
      if(monocytic&&Number.isFinite(+monocytic.BH)&&+monocytic.BH>=cuts.immQ)
        account.push(say('但更宽泛的 MCP-counter 单核细胞谱系评分未达到校正阈值。','The broader MCP-counter monocytic lineage score did not meet the adjusted threshold.'));
      const macrophages=composition.filter(x=>x.cell.startsWith('Macrophages.'));
      if(macrophages.length&&macrophages.every(x=>Number.isFinite(+x.padj)&&+x.padj>=cuts.immQ))
        account.push(say('LM22 各巨噬细胞亚群也未达到校正阈值，因此单核细胞的变化不足以推断整个髓系细胞群发生同向改变。',
          'None of the LM22 macrophage subsets passed correction, limiting the scope of the monocyte finding to a subset of the myeloid compartment.'));
    }else if(lead.cell.startsWith('Macrophages.')&&opposite?.cell.startsWith('Macrophages.')){
      account.push(say('不同巨噬细胞特征呈相反变化，提示其在估计免疫组分中的权重发生改变。横断面表达谱无法追踪细胞状态之间的转变。',
        'Opposite shifts in macrophage signatures point to a redistribution within the inferred immune compartment. Cross-sectional expression profiles cannot establish transitions between macrophage states.'));
    }
    if(immuneScore&&pass(immuneScore.padj,cuts.immQ)&&sign(immuneScore.mean_comparison-immuneScore.mean_reference)){
      const delta=immuneScore.mean_comparison-immuneScore.mean_reference;
      account.push(say(test+'的 ESTIMATE 免疫评分'+relative(delta)+'。LM22 各组分之和固定，单个组分的变化还取决于其他细胞的相对贡献。',
        'The ESTIMATE immune score was '+relative(delta)+' in '+test+'. Because LM22 fractions sum to one, each fraction also depends on the relative contributions of the other cell types.'));
    }else account.push(say('LM22 各组分之和固定，某一组分的相对比例变化不能直接换算成单位组织内的细胞数量变化。',
      'LM22 fractions sum to one, so a change in relative abundance alone does not quantify a change in cell density.'));
    discussion.push(account.join(zh?'':' '));
  }else if(composition.length)immune=say('按预设校正标准，现有数据不足以区分两组的 LM22 相对组成。','The data provided insufficient evidence of differences in LM22 fractions at the prespecified adjusted threshold.');

  const expression=new Map(rows('Hub-expression').map(x=>[normalized(x.gene),+x.log2FC]));
  const overlap=sets.map(set=>({set,genes:hitsIn(hubs,set.leading_edge)}))
    .filter(x=>x.genes.length).sort((a,b)=>b.genes.length-a.genes.length);
  const related=cycleSets.map(set=>set.leading_edge);
  if(cycle&&cellCycle)related.push(cellCycle.genes);
  const cycleHubs=hitsIn(hubs,related.join(';')).filter(g=>sign(expression.get(normalized(g)))===sign(e2f.NES));
  const interferon=overlap.find(x=>/^interferon (alpha|gamma) response$/i.test(x.set.pathway));
  if(overlap.length){
    const {set,genes}=overlap[0];
    network=say('将枢纽基因与显著富集的 Hallmark 核心基因逐一比对，重叠数最多的基因集包括 '+set.pathway+'，其核心基因中有 '+list(genes)+'。',
      'The leading edge of '+set.pathway+' contained '+list(genes)+'. This was the largest observed overlap with a significant Hallmark set.');
  }else if(sets.length&&hubs.length){
    network=say('候选枢纽未出现在显著 Hallmark 基因集的核心富集基因中，网络优先级与基因集富集反映了不同层面的信号。',
      'The hubs lay outside the leading edges of significant Hallmark sets, separating network prioritization from the genes driving pathway enrichment.');
  }
  if(cycleHubs.length>=2){
    const sources=cellCycle?say('E2F 或 G2/M 核心富集基因、KEGG 细胞周期条目','the E2F or G2/M leading edges or the KEGG cell cycle term'):
      say('E2F 或 G2/M 核心富集基因','the E2F or G2/M leading edges');
    discussion.unshift(say(list(cycleHubs)+' 在'+cycleGroup+'中的表达均较高，且分别见于'+sources+'。这些基因既随同一模块共同变化，又在互作网络中居于中心位置，提示其共同捕捉了增殖相关信号。组织中处于细胞周期的细胞比例增加也能产生这种表达模式。',
      list(cycleHubs)+' had higher expression in '+cycleGroup+' and each mapped to '+sources+'. Their co-expression and network centrality suggest that the panel captures a shared proliferative signal. A larger fraction of cycling cells in the sampled tissue could produce this pattern.'));
    const covered=cycleHubs.length===hubs.length?say('全部 '+hubs.length+' 个候选枢纽','all '+hubs.length+' candidate hubs'):
      say(hubs.length+' 个候选枢纽中的 '+cycleHubs.length+' 个',cycleHubs.length+' of '+hubs.length+' candidate hubs');
    conclusions.push(say(cycleGroup+'的细胞周期转录信号较强，相关基因集覆盖'+covered+'。','The stronger cell cycle signature in '+cycleGroup+' extended to '+covered+'.'));
  }else if(interferon){
    const group=+interferon.set.NES>0?test:ref;
    const signature=interferon.set.pathway;
    const genes=list(interferon.genes);
    const distinct=cycle&&!cycleHubs.length&&cycleSets.every(set=>!hitsIn(hubs,set.leading_edge).length);
    discussion.unshift(say(genes+' 位于 '+signature+' 的核心富集基因中。'+(distinct?'尽管 E2F 和 G2/M 基因集也存在明显的组间差异，其核心富集基因均未进入最终网络名单。':'')+'共表达模块和互作网络因此提供了一个观察干扰素相关转录信号的切入点。',
      genes+' contributed to the leading edge of '+signature+'. '+(distinct?'Although E2F and G2/M signatures also differed between groups, neither leading edge contained a retained hub. ':'')+'The selected network thus highlights an interferon-associated component of the tissue contrast.'));
    conclusions.push(say(group+'中的干扰素应答富集与网络筛选共同指向 '+genes+'。','The interferon response enriched in '+group+' and the network screen converged on '+genes+'.'));
  }else if(sets.length||deg){
    conclusions.push(say('两组表达谱的比较'+(sets.length?'显示 '+sets[0].pathway+' 在'+(+sets[0].NES>0?test:ref)+'一端富集。':'检出 '+deg+' 个达到预设阈值的差异基因。'),
      sets.length?'The '+sets[0].pathway+' signature was enriched in '+(+sets[0].NES>0?test:ref)+'.':'The comparison identified '+deg+' differentially expressed genes at the prespecified thresholds.'));
  }else if(deg===0&&rows('selection-summary').length){
    conclusions.push(say('在预设的效应量与多重校正标准下，未检出差异表达基因。','No gene met both the prespecified effect size and adjusted significance thresholds.'));
  }
  if(changes.length)conclusions.push(say('相较于'+ref+'，'+test+'中'+changes.join('，')+'。','Relative to '+ref+', '+test+' showed '+list(changes)+'.'));
  else if(composition.length)conclusions.push(say('LM22 相对组成的组间差异均未通过多重校正。','No LM22 fraction differed significantly after multiple testing correction.'));

  const splitKey=x=>JSON.stringify([x.gene,x.library,x.pathway]);
  const within=new Map(rows('GSVA-case').map(x=>[splitKey(x),x]));
  const comparable=rows('GSVA-permutation').filter(x=>pass(x.padj,cuts.gsvaQ)&&within.has(splitKey(x)));
  if(comparable.length){
    const retained=comparable.filter(x=>{
      const y=within.get(splitKey(x));
      return pass(y.padj,cuts.gsvaQ)&&+y.high_minus_low*x.high_minus_low>0;
    }).length;
    const rate=pct(retained,comparable.length);
    functional=say('在全队列中显著且可限于'+test+'样本复核的枢纽基因与通路组合中，'+retained+'/'+comparable.length+'（'+rate+'）在组内仍达到校正阈值且方向一致。'+
      (retained?'这些关联在去除原始组别差异后仍可观察到。':'组内分析未能重现全队列的信号。'),
      'Of the significant full-cohort hub–pathway contrasts also tested within '+test+', '+retained+' of '+comparable.length+' ('+rate+') retained their direction and met the adjusted threshold.'+
      (retained?' These associations were also evident within a single phenotype.':' The within-group analysis did not recover the full-cohort signal.'));
  }

  const factors=rows('TF-activity').filter(x=>pass(x.padj,cuts.tfQ)&&sign(x.delta)).sort((a,b)=>a.padj-b.padj);
  if(factors.length){
    const lead=factors[0];
    const matching=rows('TF-Hub-annotations').filter(x=>x.TF===lead.TF&&hubs.includes(x.Hub));
    if(hubs.length)exploration=say('全局活性评分差异最显著的 '+lead.TF+' 在 DoRothEA 中'+(matching.length?'有 '+matching.length+' 个候选枢纽靶点。':'没有直接对应的枢纽靶点注释，其信号来自更广泛的靶基因表达。'),
      lead.TF+' had the smallest adjusted P value for inferred activity. '+(matching.length?'DoRothEA annotated '+matching.length+' of its targets in the hub panel.':'Its DoRothEA regulon contained none of the retained hubs.'));
    const positive=rows('TF-regulons').filter(x=>x.TF===lead.TF&&+x.direction===1).map(x=>x.gene);
    const shared=sets.filter(x=>sign(x.NES)===sign(lead.delta)).map(set=>({set,genes:hitsIn(positive,set.leading_edge)}))
      .sort((a,b)=>b.genes.length-a.genes.length)[0];
    if(shared?.genes.length>=2){
      discussion.push(say(test+'中 '+lead.TF+' 的推断活性评分'+relative(lead.delta)+'。其正向靶基因中有 '+shared.genes.length+' 个也属于同向富集的 '+shared.set.pathway+' 核心基因，包括 '+list(shared.genes.slice(0,3))+'。两种评分依赖部分相同的转录本，这一重叠有助于解释其一致性，仍需独立测量转录因子活性。',
        'The inferred '+lead.TF+' activity score was '+relative(lead.delta)+' in '+test+'. The leading edge of the concordant '+shared.set.pathway+' signature contained '+shared.genes.length+' targets annotated with positive regulation, including '+list(shared.genes.slice(0,3))+'. Shared transcripts can explain part of the agreement between these scores. Direct assessment of the transcription factor would require a separate assay.'));
    }
  }else{
    const links=rows('TRRUST-directed-links');
    const unknown=links.filter(x=>x.display_mode==='direction unannotated').length;
    if(unknown)exploration=say('其中 '+unknown+' 条联系缺少方向注释，只能据此确定待检验的调控因子与靶点组合。','For '+unknown+' links, the annotation identified candidate regulator–target pairs without specifying the direction of regulation.');
  }
  const cv=rows('CV-metrics')[0];
  if(cv&&Number.isFinite(+cv.sensitivity)&&Number.isFinite(+cv.specificity)){
    const same=+cv.sensitivity===+cv.specificity;
    const lessSpecific=+cv.sensitivity>+cv.specificity;
    const group=lessSpecific?ref:test;
    const error=+(lessSpecific?cv.FP:cv.FN);
    const n=error+Number(lessSpecific?cv.TN:cv.TP);
    model=same?say('该阈值下两组的正确分类比例相同。','At this cutoff the two groups had equal correct classification rates.'):
      say('该阈值下，模型对'+group+'的误判比例更高。整体准确率掩盖了这一组间差异。',
        'The error rate was higher for '+group+' at this cutoff. Overall accuracy obscured this asymmetry.');
    if(!same&&n>0)conclusions.push(say('内部验证中，采用 '+cv.cutoff+' 的阈值时，'+group+'有 '+error+'/'+n+' 份样本被误判。',
      'At a cutoff of '+cv.cutoff+', internal validation misclassified '+error+' of '+n+' samples from '+group+'.'));
  }else{
    const counts=rows('full-bootstrap-audit').filter(x=>x.status==='completed').map(x=>names(x.retained));
    if(counts.length&&hubs.length){
      const rates=hubs.map(g=>counts.filter(set=>set.has(normalized(g))).length);
      const lo=Math.min(...rates),hi=Math.max(...rates);
      const range=lo===hi?lo:lo+'–'+hi;
      conclusions.push(say('在 '+counts.length+' 次完整筛选中，各枢纽再次入选 '+range+' 次。','Individual hubs were reselected in '+range+' of '+counts.length+' complete screening runs.'));
    }
  }
  return {de,immune,network,functional,model,exploration,discussion,conclusions};
}
