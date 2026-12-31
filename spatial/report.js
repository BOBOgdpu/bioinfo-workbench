'use strict';
function chinesePageLabel(text) { return text.replace(/^Figure /, '图 '); }

window.SpatialReport = (() => {
  const count = n => n.toLocaleString('en-US');
  const num = x => Math.abs(x) > 0 && Math.abs(x) < .001 ? x.toExponential(2) : String(+x.toPrecision(3));
  const significant = row => row.I > 0 && row.padj < .05;
  const comparisons = {
    Immune:'免疫', Vascular:'血管', Epithelial:'上皮', Matrix:'基质', 'Cell cycle':'细胞周期', Hypoxia:'缺氧相关'
  };

  function article(r, figures, zh) {
    const t = (a,b) => zh ? a : b;
    const {meta,section,qc:q,settings:s,repeat} = r;
    const cite = key => {
      const i = figures.findIndex(f => f.id === key);
      return i < 0 ? '' : t('（图 '+(i+1)+'）',' (Figure '+(i+1)+')');
    };
    const plan = repeat ? t('跨切片复核','a two-section comparison') : t('单切片分析','a section-level analysis');
    const heading = title => ({heading:title});
    const family = t('BH 校正 P','BH-adjusted P');
    const passed = r.moran.filter(significant);
    const first = r.moran[0];
    const residual = passed.filter(row => Number.isFinite(row.residualI));
    const retained = residual.filter(row => row.residualI > 0).length;
    const domains = [...r.domains].sort((a,b) => b.n - a.n);
    const large = domains[0];
    const byDelta = [...r.markers].sort((a,b) => b.delta - a.delta);
    const marker = byDelta[0];
    const between = r.adjacency.filter(row => row.a !== row.b);
    const enrich = between.filter(row => row.padj < .05 && row.observed > row.expected);
    const deficits = between.filter(row => row.padj < .05 && row.observed < row.expected);
    const pair = [...enrich,...deficits].sort((a,b) => Math.abs(b.z)-Math.abs(a.z))[0];
    const eligible = r.panels.filter(significant);
    const top = eligible[0];
    const regions = top ? r.activity.filter(a => a.name === top.name).sort((a,b) => b.mean - a.mean) : [];
    const repeated = r.comparison?.filter(x => x.bothPositive);
    const paired = r.comparison?.filter(x => x.repeatI != null);
    const overlap = r.comparison?.filter(x => x.primaryI > 0 && x.primaryBH < .05 && x.repeatI != null);
    const comparison = !repeat ? '' : paired.length ? t(
      '复核切片中有 '+paired.length+' 个基因可比较。主切片显著且可复测的 '+overlap.length+' 个基因中，'+repeated.length+' 个在两张切片中均呈显著正空间自相关。',
      'The second section yielded '+paired.length+' comparable genes. Of '+overlap.length+' primary hits that could be retested, '+repeated.length+' showed significant positive autocorrelation in both sections.'
    ) : t('第二张切片中没有可复测的同名基因。','No primary genes were eligible for retesting in the second section.');
    const signal = t(
      '受检的 '+r.moran.length+' 个高变基因中，'+passed.length+' 个呈显著正空间自相关。',
      'Among '+r.moran.length+' highly variable genes tested, '+passed.length+' showed significant positive spatial autocorrelation.'
    );
    const components = n => n+' connected component'+(n===1?'':'s');
    const testContext = r.moran.length < q.genes ? t(
      '这一比例的分母是按表达方差预选的基因，不能外推为全部检出基因的聚集比例。',
      'Variance-based selection restricted the denominator, so this fraction applies to the tested panel and cannot be extrapolated to all detected genes.'
    ) : '';
    const peak = top ? t(
      '显著聚集的表达程序中，'+comparisons[top.name]+'评分的 Moran’s I 最高（'+num(top.I)+'），平均评分在 '+regions[0].domain+' 最高。',
      'Among spatially clustered programs, the '+top.name.toLowerCase()+' score had the highest Moran’s I ('+num(top.I)+') and peaked in '+regions[0].domain+'.'
    ) : r.panels.length ? t('可评分的基因集均未检出显著的空间聚集。','None of the eligible program scores showed significant clustering.') :
      t('所有基因集的覆盖或变异均不足，未计算表达程序评分。','No gene set met the coverage and variation requirements for scoring.');
    const summary = t(
      '在 '+section.id+' 保留的 '+count(q.spots)+' 个点位中，'+large.domain+' 占比最高（'+num(large.fraction*100)+'%）。',
      'Of '+count(q.spots)+' retained spots in '+section.id+', '+large.domain+' represented the largest share ('+num(large.fraction*100)+'%).'
    );
    const leading = passed.length ? t(
      first.gene+' 在近邻点位之间呈相似表达（Moran’s I = '+num(first.I)+'，'+family+' = '+num(first.padj)+'）。',
      first.gene+' showed locally similar expression (Moran’s I = '+num(first.I)+', '+family+' = '+num(first.padj)+').'
    ) : t('当前数据支持描述区域表达差异，尚无通过校正的聚集基因。','The domain contrasts remain descriptive given the absence of spatial gene signals after correction.');
    const link = t('数据来自 GEO 的 ','Data were obtained from GEO series ')+meta.id+t('（'+meta.title+'）。',' ('+meta.title+').');
    const intro = t(
      '表达矩阵中相近的转录特征，可能集中在同一片组织，也可能分散在多个位置。保留空间坐标可以检验这种差异 [1,2]。本研究在 '+meta.id+' 中考察三个问题。哪些区域的表达模式不同，哪些基因在局部聚集，以及这些区域在切片上如何毗邻？',
      'Similar expression profiles can occupy a contiguous region or recur at distant sites. Spatially resolved counts allow these alternatives to be examined in the original tissue coordinates [1,2]. We asked which regions of '+meta.id+' differed in expression, which transcripts clustered locally and how often the resulting domains bordered one another.'
    );
    const aim = repeat ? t('另选切片复测同一批基因，评价空间聚集在两张切片间的重现程度。','We then examined whether the same genes also showed spatial structure in a second section.') :
      t('通过改变邻域大小并控制测序深度，检查技术因素对候选信号的影响。','We varied the neighborhood size and examined the contribution of sequencing depth to the observed patterns.');
    const qcText = t(
      '主分析使用 '+section.label+'（'+section.format+'）。按点位标识匹配表达矩阵与坐标表，保留有组织标识的点位或来源表中的选定位置。合并同名基因的计数。每个点位要求总计数大于 0、检出至少 '+s.minGenes+' 个基因。'+
      (q.mitoAvailable ? '带 MT- 前缀的基因计数占比不得超过 '+s.maxMito+'%。' : '未检出 MT- 前缀基因，跳过线粒体比例筛选。'),
      'The primary section was '+section.label+' ('+section.format+'). Counts and coordinates were matched by spot identifier using tissue flags or the supplied positions. Counts for identical gene names were summed. Spots required a positive library size and at least '+s.minGenes+' detected genes. '+
      (q.mitoAvailable ? 'The fraction attributable to MT-prefixed genes was capped at '+s.maxMito+'%.' : 'Mitochondrial filtering was omitted because MT-prefixed features were unavailable.')
    );
    const analysis = t(
      '将每个点位的基因计数除以该点总计数，乘以 10,000 后作自然对数 log1p 转换。基因需在至少 3 个保留点位检出。对方差最高的 '+q.hvg+' 个可变基因逐基因标准化，用子空间迭代近似求取前 '+q.pcs+' 个主成分。',
      'Counts were divided by spot totals, multiplied by 10,000 and transformed with the natural log1p function. Genes required detection in at least three retained spots. We standardized the '+q.hvg+' most variable genes and estimated '+q.pcs+' principal components by subspace iteration.'
    );
    const spatial = t(
      '在原坐标系中按欧氏距离连接 '+s.k+' 个最近邻，取双向边的并集，移除距离超过最近邻距离中位数 2.5 倍的连边。将每个点的主成分得分与其近邻均值按 7∶3 加权混合一次，孤立点保留原得分。使用 k-means++ 初始化 8 次，以最小簇内平方和确定预设的 '+q.domains+' 个空间域。每域按域内外平均对数归一化表达差降序，保留域内检出率至少 10% 且表达差为正的前 20 个标记。',
      'We symmetrized a Euclidean '+s.k+'-nearest-neighbor graph by edge union and removed edges longer than 2.5 times the median nearest-neighbor distance. One smoothing step combined each spot’s component scores with its neighbors’ mean in a 7:3 ratio. Isolates retained their scores. We specified '+q.domains+' domains and used the lowest within-cluster sum of squares over eight k-means++ starts. We ranked genes detected in at least 10% of a domain by the difference in mean log-normalized expression inside versus outside it and retained up to 20 positive markers per domain.'
    );
    const moranTest = t(
      '以未平滑的对数归一化表达为输入，对方差最高的至多 120 个基因计算全局 Moran’s I [3]。以无向边为二元权重，在全切片随机置换点位，按上尾检验正空间自相关。另以 k = '+q.altK+' 重算 I。对可估计的基因，去除各连通分量的均值及可辨识的 log1p 总计数和线粒体比例线性效应后，计算残差 I。两项敏感性分析只比较效应量。',
      'We computed global Moran’s I [3] for up to 120 genes ranked by variance of unsmoothed log-normalized expression. We used binary symmetric weights and upper-tail tests for positive autocorrelation by permuting spot values across the section. We recalculated I with k = '+q.altK+' and on residuals after removing component-specific means and estimable linear effects of log1p library size and mitochondrial percentage. These sensitivity checks compared effect sizes only.'
    );
    const tests = t(
      '对免疫、血管、上皮、基质、细胞周期和缺氧相关六组预设基因，按符号忽略大小写匹配。每组 8 个基因至少匹配 3 个，按点位计算基因标准分的均值，对可变评分同样检验 Moran’s I。固定图结构并打乱空间域标签，以域对边数偏离随机期望的绝对值进行双侧检验。每项使用 '+s.permutations+' 次置换，经验 P 值为达到或超过观测统计量的次数加 1 后除以 '+(s.permutations+1)+'。各检验家族独立作 Benjamini–Hochberg 校正 [4]，以校正 P < 0.05 为阈值。',
      'We matched six predefined eight-gene panels for immune, vascular, epithelial, matrix, cell-cycle and hypoxia-related expression by case-insensitive symbol. With at least three eligible genes, we averaged gene-wise z scores per spot and tested variable scores with Moran’s I. We shuffled domain labels on the fixed graph and tested the absolute deviation of each edge count from its random-label expectation. For each of '+s.permutations+' permutations we counted statistics at least as extreme as observed, adding one to both the count and denominator. We applied the Benjamini–Hochberg procedure [4] within each family at an adjusted P threshold of 0.05.'
    );
    const secondMethods = repeat ? [t(
      '复核切片为 '+repeat.section.label+'。单独质控和构图，在该切片中对主切片受检清单内可变且同名的基因复测。'+(repeat.qc.mitoAvailable ? '线粒体比例上限为 '+s.maxMito+'%。':'缺少线粒体前缀，跳过相应筛选。')+'两次检验均通过 BH 校正且 I 均为正时计为重现。',
      'The second section, '+repeat.section.label+', underwent separate quality control and graph construction. '+(repeat.qc.mitoAvailable ? 'The mitochondrial threshold was '+s.maxMito+'%. ' : 'Mitochondrial features were unavailable. ')+'We retested variable genes with exact name matches to the primary test list and counted genes with positive I and BH-adjusted P < 0.05 in both sections.'
    )] : [];
    const families = [
      [t('检验家族','Test family'), t('检验数','Tests'), t('校正','Method'),t('结果表','Output table')],
      [t('空间聚集基因','Spatial genes'),r.moran.length,'BH','Moran'],
      [t('空间域对（含自身）','Domain pairs incl. self'),r.adjacency.length,'BH','Adjacency'],
      [t('表达程序','Programs'),r.panels.length,r.panels.length?'BH':'—','Programs']
    ];
    if (repeat) families.push([t('切片复核','Second section'),paired.length,paired.length?'BH':'—','Comparison']);
    const qcResults = t(
      '在 '+count(q.inputSpots)+' 个有坐标的输入点位中，'+count(q.inputSpots-q.spots)+' 个未通过质控。保留点位的总计数中位数为 '+count(q.medianTotal)+'，检出基因数中位数为 '+count(q.medianGenes)+'。共有 '+count(q.genes)+' 个基因达到检出要求'+cite('qc')+'。近邻图包含 '+count(q.edges)+' 条连边、'+q.components+' 个连通分量和 '+q.isolates+' 个孤立点。',
      'Quality control excluded '+count(q.inputSpots-q.spots)+' of '+count(q.inputSpots)+' mapped spots. The retained spots had a median of '+count(q.medianTotal)+' counts and '+count(q.medianGenes)+' detected genes. In total, '+count(q.genes)+' genes met the detection criterion'+cite('qc')+'. The graph comprised '+count(q.edges)+' edges in '+components(q.components)+' with '+q.isolates+' isolated spots.'
    );
    const contrasts = marker ? t(
      '最大的域内外表达差见于 '+marker.domain+' 的 '+marker.gene+'（差值 '+num(marker.delta)+'，域内外检出率分别为 '+num(marker.pct)+'% 和 '+num(marker.otherPct)+'%）'+cite('markers')+'。',
      'The largest mean contrast was observed for '+marker.gene+' in '+marker.domain+' (difference '+num(marker.delta)+', detected in '+num(marker.pct)+'% inside and '+num(marker.otherPct)+'% outside)'+cite('markers')+'.'
    ) : t('没有标记满足筛选要求。','No marker met the inclusion criteria.');
    const markerInterpretation = !marker ? '' : marker.otherPct >= 50 ? t(
      '该基因在域外也较常见，差异主要体现为表达强度，单独用于界定区域需谨慎。',
      'Frequent detection outside the domain makes this an intensity contrast and limits its usefulness as a unique regional marker.'
    ) : t(
      '可将该标记与同域其他标记联合定位，并与相邻切片的组织学边界进行比对。',
      'Co-mapping this transcript with other markers from the same domain would allow comparison with boundaries on adjacent histological sections.'
    );
    const alt = q.altEdges === q.edges ? t('改变 k 后边集相同，无法据此评价敏感性。','The larger k produced the same edges, precluding a distinct sensitivity analysis.') :
      t('在 k = '+q.altK+' 时，'+first.gene+' 的 I 为 '+num(first.altI)+'。','With k = '+q.altK+', I for '+first.gene+' was '+num(first.altI)+'.');
    const sensitivity = residual.length ? t(
      '可计算残差的 '+residual.length+' 个显著基因中，'+retained+' 个的残差 I 仍为正。',
      'Residual I remained positive in '+retained+' of '+residual.length+' primary hits with estimable residual variation.'
    ) : '';
    const adjacency = t(
      '在 '+between.length+' 个不同空间域的组合中，'+enrich.length+' 对的连边多于随机期望，'+deficits.length+' 对少于随机期望，均通过多重校正'+cite('adjacency')+'。',
      'Of '+between.length+' distinct interdomain pairs, '+enrich.length+' showed an excess and '+deficits.length+' a deficit of edges after correction'+cite('adjacency')+'.'
    )+(pair ? t(
      '其中 '+pair.a+' 与 '+pair.b+' 之间观察到 '+count(pair.observed)+' 条边，随机期望为 '+num(pair.expected)+' 条（'+family+' = '+num(pair.padj)+'）。',
      ' For '+pair.a+' and '+pair.b+', we observed '+count(pair.observed)+' edges against an expectation of '+num(pair.expected)+' ('+family+' = '+num(pair.padj)+').'
    ) : '');
    const programs = r.panels.length ? t(
      '六组预设基因中有 '+r.panels.length+' 组可评分，'+eligible.length+' 组通过空间检验'+cite('programs')+'。'+peak,
      'Of six predefined panels, '+r.panels.length+' were eligible and '+eligible.length+' showed significant positive autocorrelation'+cite('programs')+'. '+peak
    ) : peak;
    const secondResults = repeat ? [heading(t('第二张切片的复核','Second-section assessment')),t(
      repeat.section.id+' 的 '+count(repeat.qc.inputSpots)+' 个点位中有 '+count(repeat.qc.spots)+' 个通过质控，形成 '+repeat.qc.components+' 个连通分量'+cite('repeat')+'。'+comparison,
      'In '+repeat.section.id+', '+count(repeat.qc.spots)+' of '+count(repeat.qc.inputSpots)+' spots passed quality control, forming '+components(repeat.qc.components)+cite('repeat')+'. '+comparison
    )] : [];
    const keyMarkers = domains.map(d => {
      const names = r.markers.filter(m => m.domain === d.domain).slice(0,3).map(m => m.gene);
      return [d.domain,d.n,num(d.fraction*100)+'%',names.join(', ') || '—'];
    });
    const illustration = top ? t(
      '在 '+regions[0].domain+' 与 '+regions.at(-1).domain+' 之间，'+comparisons[top.name]+'程序的均值从 '+num(regions[0].mean)+' 变为 '+num(regions.at(-1).mean)+'。该差异可能来自局部细胞构成或同类细胞的转录状态。可在相邻切片联合检测 '+top.genes.split(', ').slice(0,2).join(' 和 ')+'，并将信号与组织结构配准，区分这两种解释。',
      'The mean '+top.name.toLowerCase()+' score varied from '+num(regions[0].mean)+' in '+regions[0].domain+' to '+num(regions.at(-1).mean)+' in '+regions.at(-1).domain+'. Local cell composition and transcriptional state are competing explanations. Co-detection of '+top.genes.split(', ').slice(0,2).join(' and ')+' on adjacent sections with histological registration could help distinguish them.'
    ) : t('后续可在不同切片上以固定标记清单检查分区是否重现。','A fixed marker panel could be evaluated against independently identified regions in further sections.');
    const caution = t(
      '同一切片的点位具有空间依赖性，并可能混合不同细胞类型。全局置换要求点位在零假设下可交换。表达平滑参与了分区，因此域标记和邻接富集仅用于描述组织结构。预设基因集缺少组织特异性校准。'+
      (q.components>1 || repeat?.qc.components>1 ? '切片包含互不连通的区域，组织块间差异也可能带来全局聚集。':'')+
      (repeat ? '不同切片可能来自同一供者或不同条件，两者未经配准。两张切片中同时聚集不代表解剖位置相同。':'仅分析一张切片，尚需其他供者复核。')+
      '本设计无法估计人群层面的组间效应或证明细胞通讯。',
      'Spots are spatially dependent and may contain several cell types. Global permutations assume exchangeability under the null. Because spatial smoothing informed domain discovery, marker and adjacency analyses are descriptive. The predefined panels lack tissue-specific calibration. '+
      (q.components>1 || repeat?.qc.components>1 ? 'Disconnected tissue blocks may contribute to global clustering. ' : '')+
      (repeat ? 'Unregistered sections may share a donor or represent different conditions. Joint clustering does not establish anatomical correspondence. ' : 'One section was analyzed and additional donors are needed. ')+
      'Population-level group effects and cell communication cannot be inferred from these data.'
    );
    const title = t(meta.id+' 的空间表达分区与局部基因聚集研究（'+plan+'）',
      'Regional expression patterns and local transcript clustering in '+meta.id+' — '+plan);
    const abstract = t(
      '本研究通过'+plan+'评估组织内表达的空间异质性。利用空间近邻辅助分区，结合 Moran’s I 置换检验和多重校正识别局部聚集信号。',
      'We assessed tissue heterogeneity through '+plan+'. Neighborhood-informed clustering identified expression domains. Permutation tests of Moran’s I with multiple-testing correction assessed local expression structure.'
    );
    const conclusion = t(
      section.id+' 的 '+q.domains+' 个空间域中，'+large.domain+' 包含最多点位。',
      'Of the '+q.domains+' domains in '+section.id+', '+large.domain+' contained the most spots.'
    );
    const join = (...lines) => lines.filter(Boolean).join(zh?'':' ');
    const residualEffect = Number.isFinite(first.residualI) ? t(
      first.gene+' 的残差 Moran’s I 为 '+num(first.residualI)+'。',
      'For '+first.gene+', residual Moran’s I was '+num(first.residualI)+'.'
    ) : '';
    const strongest = repeated?.[0];
    const secondaryLead = strongest ? t(
      '以 '+strongest.gene+' 为例，两张切片的 I 分别为 '+num(strongest.primaryI)+' 和 '+num(strongest.repeatI)+'。',
      'For example, '+strongest.gene+' had I values of '+num(strongest.primaryI)+' and '+num(strongest.repeatI)+' in the primary and second sections, respectively.'
    ) : '';
    const lowRetention = [r,repeat].filter(a=>a && a.qc.spots/a.qc.inputSpots<.5).map(a=>t(
      a.section.id+' 的点位留存率仅为 '+num(100*a.qc.spots/a.qc.inputSpots)+'%，低深度区域代表性有限。',
      'Only '+num(100*a.qc.spots/a.qc.inputSpots)+'% of mapped spots in '+a.section.id+' passed filtering, potentially underrepresenting low-depth regions.'
    ));
    const interpretation = passed.length && Number.isFinite(first.residualI) ? t(
      '对 '+first.gene+' 而言，扣除可估计的技术因素与组织分块效应后，'+
      (first.residualI>0 ? '邻近点位的残差仍呈正相关。':'局部正相关方向未能保持。')+
      '进一步研究可对照原位杂交与相邻切片，检验该模式是否沿组织学边界分布。',
      'For '+first.gene+', the residual pattern '+(first.residualI>0?'retained':'lost')+
      ' positive spatial autocorrelation after accounting for tissue blocks and estimable technical effects. In situ hybridization on adjacent sections could establish whether the pattern follows histological boundaries.'
    ) : testContext;
    const finding = strongest ? t(
      strongest.gene+' 在两张切片中均表现出空间聚集，可优先复核其组织定位。',
      'The recurrence of spatial clustering for '+strongest.gene+' in both sections prioritizes this transcript for histological confirmation.'
    ) : leading;
    const references = [
      '1. Ståhl PL et al. Visualization and analysis of gene expression in tissue sections by spatial transcriptomics. Science. 2016, 353:78–82. doi:10.1126/science.aaf2403.',
      '2. Palla G et al. Squidpy: a scalable framework for spatial omics analysis. Nat Methods. 2022, 19:171–178. doi:10.1038/s41592-021-01358-2.',
      '3. Moran PAP. Notes on continuous stochastic phenomena. Biometrika. 1950, 37:17–23. doi:10.1093/biomet/37.1-2.17.',
      '4. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc B. 1995, 57:289–300. doi:10.1111/j.2517-6161.1995.tb02031.x.'
    ];
    if(meta.pmid) references.push('5. '+t('原数据关联论文','Publication linked by GEO')+'. https://pubmed.ncbi.nlm.nih.gov/'+meta.pmid+'/');
    return [
      [title],
      [t('摘要','Abstract'),join(abstract,summary,signal,repeat?comparison:peak)],
      [t('引言','Introduction'),join(intro,aim)],
      [t('材料与方法','Materials and methods'),
        heading(t('数据来源与质控','Data and quality control')),join(link,qcText),
        heading(t('空间分区与标记','Spatial domains and markers')),analysis,spatial,
        heading(t('空间统计与敏感性分析','Spatial tests and sensitivity analyses')),moranTest,tests,...secondMethods,
        {table:families},
        heading(t('软件与可复现性','Software and reproducibility')),
        t('采用转录组分析工作台空间模块 v','We used Spatial Workbench v')+meta.version+
        t(' 的浏览器端 JavaScript 实现，随机种子为 ',' implemented in browser JavaScript with seed ')+s.seed+
        t('。源文件、分析参数和评分基因清单见配套结果包。','. The results archive lists source files, parameters and panel genes.')],
      [t('结果','Results'),heading(t('切片覆盖与空间分区','Tissue coverage and domain structure')),
        qcResults,join(t('各空间域的点位数为 '+domains.at(-1).n+' 至 '+large.n+'，具体分布见下表'+cite('domains')+'。','Domain sizes ranged from '+domains.at(-1).n+' to '+large.n+' spots'+cite('domains')+'.'),contrasts,markerInterpretation),
        {table:[[t('空间域','Domain'),t('点位数','Spots'),t('占比','Share'),t('表达标记','Leading markers')],...keyMarkers]},
        heading(t('局部表达聚集','Spatial clustering of expression')+cite('moran')),
        join(signal,leading,alt,residualEffect,sensitivity),
        heading(t('区域邻接与表达程序','Regional adjacency and expression programs')),adjacency,programs,...secondResults],
      [t('讨论','Discussion'),join(secondaryLead,interpretation),illustration,heading(t('局限性','Limitations')),
        join(...lowRetention,interpretation===testContext?'':testContext,caution)],
      [t('结论','Conclusion'),join(conclusion,finding,peak)],
      [t('数据与代码','Data and code'),
        'GEO '+meta.id+' · https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+meta.id,
        'https://github.com/BOBOgdpu/bioinfo-workbench/tree/pages-v63/spatial'],
      [t('参考文献','References'),...references]
    ];
  }

  async function canvasFor(figure) {
    const uri = URL.createObjectURL(new Blob([figure.svg],{type:'image/svg+xml'}));
    try {
      const image = new Image();
      image.src = uri;
      await image.decode();
      const canvas = document.createElement('canvas');
      canvas.width = 2240;
      canvas.height = 1400;
      canvas.getContext('2d').drawImage(image, 0, 0, canvas.width, canvas.height);
      return canvas;
    } finally { URL.revokeObjectURL(uri); }
  }

  async function imageFile(figure, format) {
    if(format === 'svg') return new Blob([figure.svg],{type:'image/svg+xml'});
    const canvas = await canvasFor(figure);
    if(format === 'pdf') return pdf(canvas);
    if(format === 'tiff') return tiff(canvas, true);
    return new Promise((resolve,reject) => canvas.toBlob(
      blob => blob ? resolve(blob) : reject(Error('PNG 编码失败。')), 'image/png'));
  }

  async function manuscripts(result, figures) {
    const images = [];
    for (const [i,figure] of figures.entries()) {
      const plate = {zh:{title:figure.title,caption:figure.captionZh},en:{title:figure.en,caption:figure.captionEn}};
      const label = 'Figure '+(i+1);
      const canvas = await canvasFor(figure);
      const raster = wordRaster(canvas,label);
      const scale = Math.min(528*12700 / raster.width, plateHeight(plate) / raster.height);
      if (!(scale>0)) throw Error('图注长度超出页面范围。');
      images.push({label,plate,cx:Math.floor(scale*raster.width),cy:Math.floor(scale*raster.height),
        png:raster.toDataURL('image/png').split(',')[1]});
      canvas.width = raster.width = 0;
    }
    const zh = await wordFile(article(result,figures,true),images,true);
    const en = await wordFile(article(result,figures,false),images,false);
    return {zh,en};
  }
  return {article, manuscripts, imageFile};
})();
