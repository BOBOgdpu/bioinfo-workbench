'use strict';

// The archive has one row per tested feature/set, including non-significant
// results. Hub expression reuses the full DEG correction (no second family).
function familyRows({rows,zh}) {
  const say=(en,cn)=>zh?cn:en;
  const families=[];
  const immune=say('Immune context','免疫微环境');
  const pathways=say('Pathways','通路分析');
  const regulation=say('Regulation','转录调控');
  const supplement=say('Supplement','补充分析');
  const numeric=x=>x!==''&&x!=null&&Number.isFinite(+x);
  function add(key,label,section,adjusted='padj'){
    const table=rows(key);
    const n=table.filter(row=>numeric(row[adjusted])).length;
    if(!n)return;
    const pairs=table.filter(row=>row.test==='Participant CR2'&&numeric(row.pair_BH)).length;
    const correction=pairs?say('BH separately','单独 BH'):'BH';
    families.push([label,pairs?n+' / '+pairs:String(n),correction,section]);
  }
  add('DEG',say('Expression features','表达特征'),say('Expression','差异表达'));
  add('DEG-bp','GO BP · ORA',pathways);
  add('DEG-kegg','KEGG · ORA',pathways);
  for(const name of ['Hallmark','KEGG','Reactome']){
    add('GSEA-'+name.toLowerCase(),name+' · GSEA',pathways,'BH_FDR');
  }
  add('LM22-groups','LM22',immune);
  add('ESTIMATE-groups','ESTIMATE',immune);
  for(const name of ['MCP','ssGSEA','xCell']){
    add(name+'-groups',name==='MCP'?'MCP-counter':name,immune,'BH');
  }
  add('WGCNA-module-traits',say('Module–group tests','模块与组别'),say('Co-expression','共表达'));
  add('GSVA-phenotype',say('GSVA · phenotype','GSVA · 原始分组'),pathways);
  add('GSVA-permutation',say('GSVA · hub splits','GSVA · 枢纽分层'),pathways);
  add('GSVA-case',say('GSVA · within group','GSVA · 组内分层'),supplement);
  add('immune-associations',say('Hub–cell · partial','枢纽与细胞 · 偏相关'),immune);
  add('immune-associations',say('Hub–cell · crude','枢纽与细胞 · 简单相关'),immune,'unadjusted_BH');
  add('TRRUST-hub-enrichment','TRRUST',regulation);
  add('TF-activity','DoRothEA',regulation);
  add('CollecTRI-activity','CollecTRI',regulation,'BH');
  add('CMap-LINCS','LINCS',supplement,'BH');
  add('Focused-phenotype-test',say('Focused signature','单一表型评分'),supplement,'BH');
  if(!families.length)return [];
  const paired=families.some(row=>row[1].includes('/'));
  const count=paired?say('Main / paired','主检验 / 配对'):say('Tests','检验数');
  return [[say('Test family','检验家族'),count,say('Correction','校正方法'),say('Reported in','报告位置')],...families];
}

// Cache numerical summaries only. A new export constructs a fresh settings
// object. No large score matrices or identifier lists are retained here.
const manuscriptStatsCache=new WeakMap();

function manuscriptEstimates(rows,settings){
  if(manuscriptStatsCache.has(settings))return manuscriptStatsCache.get(settings);
  const out={};
  const finite=x=>x!=null&&x!==''&&Number.isFinite(+x);
  const close=(x,y)=>finite(x)&&finite(y)&&Math.abs(x-y)<1e-6;
  const mean=xs=>xs.reduce((sum,x)=>sum+x,0)/xs.length;
  const quantiles=xs=>{
    xs.sort((a,b)=>a-b);
    const at=p=>{
      const pos=p*(xs.length-1),lo=Math.floor(pos),hi=Math.ceil(pos);
      return xs[lo]+(pos-lo)*(xs[hi]-xs[lo]);
    };
    return [at(.025),at(.5),at(.975)];
  };
  const samples=rows('samples');
  const participants=new Map();
  const patternGroups=new Map();
  for(const [i,s] of samples.entries()){
    const id=s.participant||i;
    if(!participants.has(id))participants.set(id,[]);
    participants.get(id).push(i);
  }
  const blocks=[...participants.values()];
  const comparison=samples.map(s=>+(s.group===settings.comparison));
  for(const [j,block] of blocks.entries()){
    const pattern=block.map(i=>comparison[i]).join('');
    if(!patternGroups.has(pattern))patternGroups.set(pattern,[]);
    patternGroups.get(pattern).push(j);
  }
  const strata=[...patternGroups.values()];
  const repeated=participants.size<samples.length;

  // Match scoreDesign: one observation per participant and tissue. For
  // complete pairs use the participant-centered point-biserial correlation.
  function scoreStatistic(values,correlation){
    if(!values.every(finite))return null;
    const pairs=blocks.map(block=>[0,1].map(group=>{
      const groupValues=block.filter(i=>comparison[i]===group).map(i=>+values[i]);
      return groupValues.length?mean(groupValues):null;
    }));
    const paired=pairs.every(([a,b])=>a!==null&&b!==null);
    return draw=>{
      let nA=0,nB=0,a=0,b=0,squares=0;
      for(const i of draw){
        const [x,y]=pairs[i];
        if(x!==null){a+=x;nA++;}
        if(y!==null){b+=y;nB++;}
        if(correlation)squares+=paired?(y-x)**2:(x??0)**2+(y??0)**2;
      }
      const delta=b/nB-a/nA;
      if(!correlation)return delta;
      if(paired)return squares>0?delta/Math.sqrt(squares/nA):NaN;
      const total=squares-(a+b)**2/(nA+nB);
      return total>0?delta*Math.sqrt(nA*nB/((nA+nB)*total)):NaN;
    };
  }
  // All labels, modules and scores are fixed, unlike the independent
  // full-screen resampling run. Only publish intervals that reproduce the
  // actual point estimate for the matched sample IDs.
  const indexes=blocks.map((_,i)=>i);
  function interval(name,statistic,target){
    if(!statistic||!indexes.length||!close(statistic(indexes),target))return;
    if(!strata.some(ids=>ids.length>1))return;
    const random=cohortRandom(4301),values=[];
    const draw=new Int32Array(indexes.length);
    for(let b=0;b<1000;b++){
      let i=0;
      for(const ids of strata){
        for(let j=0;j<ids.length;j++)draw[i++]=ids[random(ids.length)];
      }
      const value=statistic(draw);
      if(Number.isFinite(value))values.push(value);
    }
    if(values.length<950)return;
    const [low,,high]=quantiles(values);
    if(high>low)out[name]={low,high,n:values.length};
  }

  const cell=rows('LM22-groups')[0];
  if(cell){
    const fractions=new Map(rows('LM22-fractions').filter(x=>x.cell_type===cell.cell)
      .map(x=>[x.sample,x.relative_fraction]));
    interval('immune',scoreStatistic(samples.map(s=>fractions.get(s.sample)),false),cell.delta);
  }
  const module=rows('WGCNA-module-traits').find(x=>x.selected==='TRUE');
  if(module){
    const values=new Map(rows('WGCNA-eigengenes').map(x=>[x.sample,x[module.module]]));
    interval('module',scoreStatistic(samples.map(s=>values.get(s.sample)),true),module.r);
  }
  const tests=rows('GSVA-permutation');
  if(tests.length&&samples.length){
    const lead=tests.slice().sort((a,b)=>a.p-b.p||Math.abs(b.high_minus_low)-Math.abs(a.high_minus_low))[0];
    const splits=new Map(rows('GSVA-groups').map(x=>[x.gene,samples.map(s=>x[s.sample])]));
    const binary=xs=>xs?.every(x=>x==='0'||x==='1');
    for(const [gene,labels] of splits)if(!binary(labels))splits.delete(gene);
    const allScores=new Map(rows('GSVA-scores').map(x=>[x.library+'\t'+x.pathway,x]));
    const pathways=new Map();
    function vector(test){
      const key=test.library+'\t'+test.pathway;
      if(!pathways.has(key)){
        const row=allScores.get(key);
        if(!row||!samples.every(s=>finite(row[s.sample])))return null;
        const values=Float64Array.from(samples,s=>+row[s.sample]);
        pathways.set(key,{values,total:values.reduce((sum,v)=>sum+v,0)});
      }
      return pathways.get(key);
    }
    const labels=splits.get(lead.gene);
    const score=vector(lead);
    if(score&&labels){
      interval('pathway',draw=>{
        let low=0,high=0,nLow=0,nHigh=0;
        for(const j of draw)for(const i of blocks[j]){
          if(+labels[i]){high+=score.values[i];nHigh++;}
          else{low+=score.values[i];nLow++;}
        }
        return high/nHigh-low/nLow;
      },lead.high_minus_low);
    }

    // One exchange per draw is shared by all hubs to preserve dependencies.
    // This descriptive null benchmark never replaces the primary P values.
    const exchange=repeated?strata:[indexes];
    const pools=new Map();
    const eligible=tests.every(t=>{
      if(!pools.has(t.gene))pools.set(t.gene,[]);
      const scores=vector(t);
      if(!scores||!splits.has(t.gene))return false;
      pools.get(t.gene).push(scores);
      return true;
    });
    if(eligible&&exchange.some(ids=>ids.length>1)){
      const random=cohortRandom(4302);
      const order=new Int32Array(samples.length);
      const positive=new Int32Array(samples.length);
      function meanAbsolute(){
        let sum=0;
        for(const [gene,sets] of pools){
          const flags=splits.get(gene);
          let high=0;
          for(let i=0;i<order.length;i++)if(+flags[order[i]])positive[high++]=i;
          for(const {values,total} of sets){
            let subtotal=0;
            for(let k=0;k<high;k++)subtotal+=values[positive[k]];
            sum+=Math.abs(subtotal/high-(total-subtotal)/(order.length-high));
          }
        }
        return sum/tests.length;
      }
      for(let i=0;i<order.length;i++)order[i]=i;
      const observed=mean(tests.map(t=>Math.abs(+t.high_minus_low)));
      if(close(meanAbsolute(),observed)){
        const shuffled=[];
        for(let b=0;b<99;b++){
          for(const ids of exchange){
            const permutation=ids.slice();
            cohortShuffle(permutation,random);
            ids.forEach((id,j)=>blocks[id].forEach((i,k)=>{order[i]=blocks[permutation[j]][k];}));
          }
          shuffled.push(meanAbsolute());
        }
        out.reference={observed,quantiles:quantiles(shuffled)};
      }
    }
  }

  // Random panels are matched to the original panel by network degree
  // quartile. Keep tied degrees together and count empty reselections.
  const audit=rows('full-bootstrap-audit').filter(x=>x.status==='completed');
  const ranking=rows('topology-rankings');
  const normalize=s=>s.trim().toUpperCase();
  const hubs=rows('final-hub').map(x=>normalize(x.gene));
  if(audit.length&&hubs.length&&ranking.length>hubs.length&&ranking.every(x=>finite(x.Degree))){
    const freq=new Map(ranking.map(row=>[normalize(row.Gene),0]));
    for(const draw of audit){
      for(const gene of new Set(draw.retained.split(';').map(normalize))){
        if(freq.has(gene))freq.set(gene,freq.get(gene)+1);
      }
    }
    const sorted=ranking.map(x=>+x.Degree).sort((a,b)=>a-b);
    const cutpoints=[1,2,3].map(q=>sorted[Math.ceil(q*sorted.length/4)-1]);
    const pools=Array.from({length:4},()=>({size:0,values:[]}));
    for(const row of ranking){
      const name=normalize(row.Gene);
      const pool=pools[cutpoints.filter(edge=>row.Degree>edge).length];
      pool.values.push(freq.get(name));
      if(hubs.includes(name))pool.size++;
    }
    if(hubs.every(x=>freq.has(x))&&pools.some(x=>x.size>0&&x.values.length>x.size)){
      const random=cohortRandom(4303),randomRates=[];
      for(let i=0;i<1000;i++){
        let count=0;
        for(const {size,values} of pools){
          if(!size)continue;
          cohortShuffle(values,random);
          for(let j=0;j<size;j++)count+=values[j];
        }
        randomRates.push(count/(hubs.length*audit.length));
      }
      const observed=mean(hubs.map(g=>freq.get(g)))/audit.length;
      out.panel={observed,quantiles:quantiles(randomRates)};
    }
  }
  manuscriptStatsCache.set(settings,out);
  return out;
}

function manuscriptStatistics({rows,settings,zh}){
  const stats=manuscriptEstimates(rows,settings);
  const say=(en,cn)=>zh?cn:en;
  const fixed=x=>Number(x).toFixed(3);
  const percent=x=>(x*100).toFixed(1)+'%';
  const methods=[],limitations=[],seeds=[];
  let immune='',module='',pathway='',stability='',control='';
  const estimates=[stats.immune,stats.module,stats.pathway].filter(Boolean);
  if(estimates.length){
    const paired=settings.cohort?.repeated>0;
    const sampling=say(paired?'participants within tissue-pattern strata, retaining each participant’s full set of observations':'samples within each group',
      paired?'按每位受试者在两组中的样本数分层，以受试者为单位抽取其全部标本':'在各组内重抽样本');
    methods.push(say('For selected contrasts we resampled '+sampling+'. The 2.5th and 97.5th percentiles of estimates from 1,000 bootstrap draws defined pointwise 95% confidence intervals (CIs). We kept the selected features, scores and strata fixed.',
      '对重点对比进行 1,000 次有放回重抽样，'+sampling+'。固定已选特征、评分及分组，用估计量的第 2.5 和 97.5 百分位数构建单项 95% 置信区间。'));
    limitations.push(say('These intervals condition on the selected features and omit uncertainty from choosing them.',
      '区间以已选特征为条件，未涵盖筛选过程带来的额外不确定性。'));
    seeds.push(say('interval estimation 4301','区间估计 4301'));
  }
  function ci(interval,format=fixed){
    const bounds=say(format(interval.low)+' to '+format(interval.high),format(interval.low)+' 至 '+format(interval.high));
    const valid=interval.n===1000?'':say(', '+interval.n+' estimable replicates','，有效重抽样 '+interval.n+' 次');
    return say('95% CI of '+bounds+valid,'95% 置信区间为 '+bounds+valid);
  }
  if(stats.immune){
    const lead=rows('LM22-groups')[0];
    const label=lead.cell.replaceAll('.',' ');
    const points=x=>(x*100).toFixed(2);
    immune=say('For '+label+', the mean difference was '+points(+lead.delta)+' percentage points ('+ci(stats.immune,points)+').',
      label+' 的平均相对比例差为 '+points(+lead.delta)+' 个百分点（'+ci(stats.immune,points)+' 个百分点）。');
  }
  if(stats.module){
    const lead=rows('WGCNA-module-traits').find(x=>x.selected==='TRUE');
    module=say('In the full cohort, the correlation for the fixed '+lead.module+' eigengene (r = '+fixed(lead.r)+') had a '+ci(stats.module)+'.',
      '全队列中固定 '+lead.module+' 模块特征向量后，相关系数（r = '+fixed(lead.r)+'）的 '+ci(stats.module)+'。');
  }
  const tests=rows('GSVA-permutation');
  if(tests.length){
    const rate=tests.filter(x=>+x.padj<settings.cuts.gsvaQ).length/tests.length;
    pathway=say('This represents '+percent(rate)+' of eligible full-cohort contrasts.',
      '达到阈值的比较占全队列合格比较总数的 '+percent(rate)+'。');
    if(stats.pathway){
      pathway+=say(' The leading high-minus-low score difference had a '+ci(stats.pathway)+'.',
        '上述首位通路评分差的 '+ci(stats.pathway)+'。');
    }
    if(stats.reference){
      methods.push(say('As a descriptive null reference, we jointly shuffled all hubs’ high/low labels 99 times under the same exchangeability constraints as the primary permutation test. In each draw we averaged the absolute score differences over the same eligible contrasts.',
        '为估计随机分层时的典型差异，在主置换检验的交换限制下，对全部枢纽基因的高低表达标签同步置换 99 次。每次计算原有全部合格比较的评分差绝对值，再取均值。'));
      const {observed,quantiles:[lo,median,hi]}=stats.reference;
      pathway+=say(' Across these contrasts, the mean absolute score difference was '+fixed(observed)+', compared with a median of '+fixed(median)+' after label permutation (central 95% range '+fixed(lo)+' to '+fixed(hi)+').',
        '全部合格比较的平均绝对评分差为 '+fixed(observed)+'，同步置换后该统计量的中位数为 '+fixed(median)+'（第 2.5 至 97.5 百分位数为 '+fixed(lo)+' 至 '+fixed(hi)+'）。');
      seeds.push(say('joint label permutation 4302','标签联合置换 4302'));
    }
  }
  const intervals=rows('bootstrap-stability').filter(x=>[x.delta,x.percentile_025,x.percentile_975].every(v=>v!==''&&Number.isFinite(+v)));
  if(intervals.length){
    const effects=intervals.map(x=>x.gene+' '+fixed(x.delta)+' ('+fixed(x.percentile_025)+say(' to ',' 至 ')+fixed(x.percentile_975)+')');
    stability=say('For fixed hubs, unadjusted mean differences on the log₂ scale (95% bootstrap intervals) were '+effects.join(', ')+'.',
      '固定枢纽基因的 log₂ 表达均值差（未调整，括号内为 95% 重抽样区间）分别为 '+effects.join('、')+'。');
  }
  if(stats.panel){
    methods.push(say('An internal reference used 1,000 random panels of the same size, sampled without replacement within each panel from all ranked STRING nodes. Panels matched the hub count in each degree quartile, with ties kept together. We compared mean retention across the same completed screening replicates, counting absent genes as zero.',
      '从已排名的全部 STRING 节点中抽取 1,000 组等规模随机基因，每组内不重复抽取。按节点度的四分位数分层，同度节点归入同一层，各层抽取数与原枢纽名单一致。对同一批已完成的全流程重抽样计算各名单的平均入选频率，未入选记为零。'));
    const {observed,quantiles:[lo,median,hi]}=stats.panel;
    control=say('Mean reselection frequency was '+percent(observed)+' for the original hubs and a median of '+percent(median)+' for degree-matched random panels (central 95% range '+percent(lo)+' to '+percent(hi)+').',
      '原枢纽基因的平均再入选频率为 '+percent(observed)+'，按节点度分层匹配的随机名单中位数为 '+percent(median)+'（第 2.5 至 97.5 百分位数为 '+percent(lo)+' 至 '+percent(hi)+'）。');
    if(observed>hi)control+=say(' The original panel exceeded the central reference range even after accounting for the connectivity of its members.',
      '按连接度匹配后，原名单的重选频率仍高于随机名单参考区间的上限。');
    else if(observed>=lo)control+=say(' The original panel fell within the central reference range, providing little evidence of exceptional selection stability.',
      '原名单的重选频率处于随机名单参考区间内，现有数据不足以支持这组基因具有突出的筛选稳定性。');
    else control+=say(' The original panel fell below the central reference range.','原名单的重选频率低于参考区间下限。');
    limitations.push(say('The random-panel benchmark shares the discovery network and therefore describes conditional stability.',
      '随机名单与原名单共用发现网络，比较结果仅反映这一条件下的稳定性。'));
    seeds.push(say('random panels 4303','随机基因名单 4303'));
  }
  return {methods,immune,module,pathway,stability,control,limitations:limitations.join(zh?'':' '),seeds:seeds.join(zh?'、':', ')};
}
