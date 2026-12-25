'use strict';

// Literature comparators only. None of these genes or thresholds are inputs
// to the expression model, network, resampling or candidate selection.
const manuscriptStudies={
  lihcZhu:'Zhu Q, Sun Y, Zhou Q, He Q, Qian H. Identification of key genes and pathways by bioinformatics analysis with TCGA RNA sequencing data in hepatocellular carcinoma. Mol Clin Oncol. 2018;9(6):597–606. doi:10.3892/mco.2018.1728.',
  lihcLi:'Li Z, Lin Y, Cheng B, Zhang Q, Cai Y. Identification and analysis of potential key genes associated with hepatocellular carcinoma based on integrated bioinformatics methods. Front Genet. 2021;12:571231. doi:10.3389/fgene.2021.571231.',
  lihcHou:'Hou Y, Zhang G. Identification of immune-infiltrating cell-related biomarkers in hepatocellular carcinoma based on gene co-expression network analysis. Diagn Pathol. 2021;16:57. doi:10.1186/s13000-021-01118-y.'
};

function literatureComparison({source,ref,test,rows,hubs=[],deg,zh,cite,paired,hasSwap,hasReselection,cuts={}}){
  if(source!=='TCGA-LIHC'||ref!=='Solid Tissue Normal'||test!=='Primary Solid Tumor')return [];
  const paragraphs=[];
  const list=items=>zh?items.join('、'):new Intl.ListFormat('en').format(items);
  if(Number.isInteger(deg)&&deg>=0){
    const n=deg.toLocaleString('en-US');
    const zhu=cite('lihcZhu'),li=cite('lihcLi');
    const design=[];
    if(paired)design.push(zh?'在表达模型中考虑同一受试者内的相关性':'accounted for within-participant correlation in the expression model');
    if(hasSwap)design.push(zh?'交换配对组织后重新检验差异基因':'retested expression after switching the tissue retained from each pair');
    if(hasReselection)design.push(zh?'在重抽样中重新筛选枢纽基因':'repeated hub selection in resampled cohorts');
    const contribution=!design.length?'':zh?'本研究进一步'+design.join('，')+'。':
      ' To address sensitivity to sampling, we '+list(design)+'.';
    paragraphs.push((zh?
      '本研究检出 '+n+' 个差异表达基因。Zhu 等用 edgeR 分析 TCGA 肝癌数据，要求 logCPM > 1、|log₂FC| > 2 且假发现率低于 5%，检出 610 个基因'+zhu+'。Li 等在 TCGA 中采用 |log₂FC| > 1 和 P < 0.05，检出 2,898 个基因，其中 763 个也在 GSE121248 中达到该研究的筛选标准'+li+'。低表达过滤、效应量阈值及多重校正策略都会影响名单长度，因此总数相近并不代表基因名单一致。':
      'We identified '+n+' differentially expressed genes. In TCGA liver cancer data, Zhu et al. identified 610 genes using edgeR with logCPM > 1, |log₂FC| > 2 and a false discovery rate below 5% '+zhu+'. Li et al. reported 2,898 genes in TCGA at |log₂FC| > 1 and P < 0.05, of which 763 also met their criteria in GSE121248 '+li+'. Expression filters, effect thresholds and multiplicity criteria influence list size, so similar totals need not imply agreement on individual genes.')+contribution);
  }

  if(hubs.length){
    // Zhu, Fig. 5 (degree) and Li, Fig. 3D (MCC ∩ MNC ∩ DMNC).
    const degree=new Set(['CDK1','TOP2A','CCNB1','CDC20','PLK1','BIRC5','CCNB2','FOS','AURKA','AURKB']);
    const consensus=new Set(['CDC20','CDK1','MAD2L1','BUB1','BUB1B','CCNB1','CCNB2','CCNA2']);
    const overlap=hubs.filter(g=>degree.has(g)||consensus.has(g));
    const inZhu=hubs.filter(g=>degree.has(g)).length;
    const inLi=hubs.filter(g=>consensus.has(g)).length;
    const zhu=cite('lihcZhu'),li=cite('lihcLi');
    const comparison=zh?
      '在本研究的 '+hubs.length+' 个枢纽基因中，'+inZhu+' 个列入 Zhu 等按节点度筛选的前 10 名'+zhu+'，'+inLi+' 个列入 Li 等取 MCC、MNC 和 DMNC 三种排名交集得到的 8 个基因'+li+'。':
      'Of our '+hubs.length+' hubs, '+inZhu+' appeared in the ten highest-degree genes reported by Zhu et al. '+zhu+' and '+inLi+' in the eight genes common to the MCC, MNC and DMNC rankings of Li et al. '+li+'.';
    const matched=!overlap.length?'':zh?'在这两篇文献中至少出现过一次的枢纽基因包括 '+list(overlap)+'。':' The genes reported as hubs in at least one of these studies included '+list(overlap)+'.';
    const up=new Set(rows('Hub-expression').filter(x=>Number(x.log2FC)>0).map(x=>x.gene));
    const cellCycle=rows('DEG-kegg').find(x=>x.term==='Cell cycle'&&x.padj!==''&&Number(x.padj)<(cuts.oraQ??0.05));
    const members=new Set((cellCycle?.genes||'').split(';'));
    const recurring=overlap.filter(g=>up.has(g)&&members.has(g));
    const context=recurring.length<2?'':zh?
      '其中 '+recurring.length+' 个在肿瘤中上调，且属于本研究富集的 KEGG 细胞周期通路。检出已知的增殖信号为筛选流程提供了内部阳性参照。':
      ' Of these, '+recurring.length+' were upregulated in tumors and mapped to the enriched KEGG cell cycle pathway. Recovery of this established proliferation signal provides a biological check on the screening procedure.';
    paragraphs.push(comparison+matched+context+(zh?'各项分析共用部分 TCGA 样本，因而这种对照不能替代独立验证。':' These analyses draw on overlapping TCGA samples, so this comparison does not provide independent validation.'));
  }

  const immune=rows('LM22-groups');
  const cell=name=>immune.find(x=>x.cell===name&&x.delta!==''&&Number.isFinite(+x.delta)&&x.padj!==''&&Number.isFinite(+x.padj));
  const monocytes=cell('Monocytes');
  if(monocytes){
    const q=cuts.immQ??0.05;
    const hou=cite('lihcHou');
    const m0=cell('Macrophages.M0'),m2=cell('Macrophages.M2');
    const contrast=zh?
      'Hou 和 Zhang 用 CIBERSORT 分析 TCGA 肝癌样本，发现相较于癌旁组织，肿瘤中单核细胞和 M2 巨噬细胞相对比例较低，M0 巨噬细胞相对比例较高'+hou+'。':
      'Using CIBERSORT in TCGA, Hou and Zhang reported lower relative fractions of monocytes and M2 macrophages and a higher fraction of M0 macrophages in liver tumors than in adjacent tissue '+hou+'.';
    const direction=+monocytes.padj>=q||+monocytes.delta===0?
      (zh?'本研究中单核细胞的组间差异未达到校正阈值。':' The monocyte contrast did not meet our adjusted significance threshold.'):
      +monocytes.delta<0?(zh?'本研究中单核细胞的变化方向与之相符。':' The monocyte difference was concordant here.'):
      (zh?'本研究中单核细胞的相对比例则在肿瘤中较高。':' In our analysis the relative monocyte fraction was higher in tumors.');
    const discordance=m0&&m2&&+m0.padj>=q&&+m2.padj>=q?(zh?
      '但 M0 和 M2 巨噬细胞的差异均未通过本研究的多重校正。样本纳入标准、反卷积实现和组间检验方式可能影响这两项估计。':
      ' Neither macrophage contrast met our BH threshold. Sample eligibility, deconvolution implementation and the choice of group test could contribute to this discrepancy.'):'';
    paragraphs.push(contrast+direction+discordance);
  }
  return paragraphs;
}
