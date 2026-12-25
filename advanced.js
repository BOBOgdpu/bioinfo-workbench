'use strict';

const advancedNames={
  prediction:['机器学习预测','Group prediction'],
  deletion:['虚拟敲除（网络）','Network knockout'],
  gsea:['GSEA','GSEA'],
  gsva:['GSVA','GSVA'],
  ppi:['PPI 与枢纽基因','PPI and hub genes'],
  immune:['免疫浸润评分','Immune signature scores'],
  pathwayScores:['样本通路评分','Sample pathway scores'],
  tf:['TF–靶基因网络','TF–target network']
};
const advancedSettings={
  prediction:[['select','mlMode','预测模式','Prediction mode',[['single','单基因 / Single gene'],['multi','多基因联合 / Joint model']]],['text','mlGenes','输入基因或特征 ID','Genes or feature IDs','TP53, CDKN1A']],
  deletion:[['text','koGene','目标基因','Target gene','TP53'],['select','koLibrary','富集基因集','Enrichment library',[['bp','GO BP'],['kegg','KEGG'],['hallmark','Hallmark']]]],
  gsva:[['select','gsvaLibrary','基因集','Gene sets',[['hallmark','Hallmark'],['bp','GO BP'],['kegg','KEGG']]]],
  gsea:[['select','advLibrary','基因集','Gene sets',[['hallmark','Hallmark'],['bp','GO BP'],['kegg','KEGG']]]],
  ppi:[['number','ppiLimit','候选基因数（3–100）','Candidate genes (3–100)',50,3,100],['select','ppiType','STRING 网络','STRING network',[['functional','Functional'],['physical','Physical']]]],
  immune:[['select','immuneMethod','算法','Method',[['mcp','MCP-counter / mMCP-counter'],['svr','CIBERSORT · LM22 ν-SVR']]],['select','immuneSpecies','物种','Species',[['auto','Auto'],['human','Human'],['mouse','Mouse']]]],
  pathwayScores:[['select','scorePathway','Hallmark 通路','Hallmark pathway',[['','选择通路 / Select a pathway']]]],
  tf:[['number','tfLimit','候选靶基因数（10–1000）','Candidate targets (10–1000)',300,10,1000]]
};
advancedSettings.ppi.push(['number','ppiConfidence','STRING 最低置信分','Minimum STRING score',.4,.001,1,.001]);
advancedSettings.gsea.push(['select','rankMetric','排序依据','Rank by',[['signed','Signed −log₁₀(P)'],['fc','log₂FC']]],['number','gseaQ','GSEA FDR ≤','GSEA FDR ≤',.05,.000001,1]);
advancedSettings.gsva.push(['number','gsvaQ','GSVA FDR ≤','GSVA FDR ≤',.05,.000001,1]);
advancedSettings.immune.push(['number','immuneCoverage','MCP 最低覆盖率 (%)','MCP coverage (%)',30,0,100,1]);
advancedSettings.pathwayScores.push(['number','scoreCoverage','最低覆盖率 (%)','Minimum coverage (%)',20,0,100,1]);
advancedSettings.prediction.push(['number','mlThreshold','阳性概率阈值','Positive cutoff',.5,0,1]);
advancedSettings.deletion.push(['number','koTop','展示与富集 Top N','Top N for plot and enrichment',20,1,20,1]);

const advancedReports=state.advancedReports={};
function resetAdvancedReports(){
  for(const key of Object.keys(advancedNames)){
    delete advancedReports[key];
    $(key+'AdvancedResult').hidden=true;
    message(key+'AdvancedStatus','');
  }
}
for(const [kind,[zh,en]] of Object.entries(advancedNames)){
  const section=document.createElement('section');
  section.id=kind+'Advanced';section.hidden=true;
  const fields=advancedSettings[kind].map(([type,id,zh,en,value,min,max,step="any"])=>
    `<label><span data-zh="${zh}" data-en="${en}"></span>${type==='select'?
      `<select id="${id}">${value.map(([val,label])=>`<option value="${val}">${label}</option>`).join('')}</select>`:
      type==='text'?`<input id="${id}" placeholder="${value}" maxlength="3000" required>`:
      `<input type="number" id="${id}" value="${value}" min="${min}" max="${max}" step="${step}" required>`}</label>`).join('');
  section.innerHTML=`<h2 data-zh="${zh}" data-en="${en}"></h2>
  <p id="${kind}AdvancedHint"></p><form class="settings">${fields}<button data-zh="运行分析" data-en="Run analysis"></button></form>
  <p id="${kind}AdvancedStatus" role="status"></p><div id="${kind}AdvancedResult" hidden>
  ${kind==='ppi'?'<label><span data-zh="图表样式" data-en="Plot style"></span><select id="ppiLayout"><option value="circle">环形网络 / Circular</option><option value="force">力导向网络 / Force-directed</option><option value="degree">枢纽度数条形图 / Hub degree</option></select></label>':''}
  <div class="plot"><canvas id="${kind}AdvancedPlot" width="1440" height="1440"></canvas></div>
  <div class="actions" data-plot="${kind}AdvancedPlot"></div>
  ${['gsva','immune'].includes(kind)?['Heatmap','Boxplots'].map((suffix,index)=>`<div class="plot"><canvas id="${kind}${suffix}" width="1440" height="1440" aria-label="${index?'Group score distributions':'Sample score heatmap'}"></canvas></div><div class="actions" data-plot="${kind}${suffix}"></div>`).join(''):''}
  ${kind==='immune'?'<div id="lm22Panel" hidden><div class="plot"><canvas id="lm22All" width="1440" height="1440" aria-label="All 22 LM22 cell types and BH-adjusted P values"></canvas></div><div class="actions" data-plot="lm22All"></div></div>':''}
  ${kind==='deletion'?'<p id="deletionEnrichmentStatus" role="status"></p><div id="deletionEnrichment" hidden><div class="plot"><canvas id="deletionEnrichmentPlot" width="1440" height="1440"></canvas></div><div class="actions" data-plot="deletionEnrichmentPlot"></div></div>':''}
  <div class="table" id="${kind}AdvancedTable"></div>
  <button type="button" class="secondary" id="${kind}AdvancedDownload" data-zh="下载结果表（TSV）" data-en="Download results (TSV)"></button>
  <button type="button" class="secondary" id="${kind}AdvancedExtra" data-zh="下载详细数据（TSV）" data-en="Download detailed data (TSV)"></button>
  <section class="result-guidance"><h3 data-zh="结果解读" data-en="Interpretation"></h3><p id="${kind}AdvancedSummary"></p><h4 data-zh="建议下一步" data-en="Suggested next steps"></h4><ul class="next-analysis-list" id="${kind}AdvancedNext"></ul></section></div>`;
  $('history').after(section);
  const tab=document.createElement('button');
  tab.type='button';tab.dataset.view=kind;tab.dataset.zh=zh;tab.dataset.en=en;
  $('outputNav').querySelector('[data-view=word]').before(tab);
  for(const actions of section.querySelectorAll('[data-plot]'))bindFigureDownloads(actions);

  section.querySelector('form').onsubmit=event=>{
    event.preventDefault();
    if(!$('demo').disabled)action(kind,kind+'AdvancedStatus',()=>runAdvanced(kind));
  };
  $(kind+'AdvancedDownload').onclick=()=>saveTsv(kind+'AdvancedDownload',advancedReports[kind].rows,kind+'-results.tsv');
  $(kind+'AdvancedExtra').onclick=()=>saveTsv(kind+'AdvancedExtra',advancedReports[kind].extra,kind+'-details.tsv');
}
$('ppiLayout').onchange=()=>{
  const report=advancedReports.ppi;
  if(!report)return;
  report.caption=drawProteinNetwork(report.extra.slice(1),report.rows.slice(1),report.type);
  clearDownload(document.querySelector('[data-plot=ppiAdvancedPlot]').nextElementSibling);
  invalidateWord();
};
const advancedHints={
  prediction:['每组至少 5 个独立样本。输入预先指定的基因（空格、逗号或顿号分隔），比较组为阳性，阈值 0.5。多探针按样本取均值。','At least five independent samples per group. Enter prespecified genes separated by commas or spaces. Positive class: comparison. Threshold 0.5. Probes are averaged.'],
  deletion:['移除共表达网络中的目标节点，查看其他特征损失的连接权重。多探针按样本取均值。','Remove a coexpression node and measure lost edge weights. Probes are averaged.'],
  gsva:['用 GSVA 给每个样本和通路打分，比较两组均值并下载样本评分矩阵。','Score pathways per sample using GSVA, compare group means, and export the score matrix.'],
  gsea:['以差异分析的全基因排序运行预排序 GSEA。可按带方向的 −log₁₀(P) 或 log₂FC 排序，使用 999 次基因集置换。','Preranked GSEA using signed −log₁₀(P) and 999 gene-set permutations.'],
  ppi:['按差异 FDR 选候选基因，查询 STRING 交互并按 degree 排序。分析只向 STRING 发送候选基因符号，不发送表达矩阵。','Ranks candidates by adjusted P, queries STRING, and reports node degree. Only candidate symbols are sent to STRING.'],
  immune:['MCP-counter（人）或 mMCP-counter（小鼠）按标记表达打分。CIBERSORT 模式使用内置人类 LM22，估计免疫细胞相对比例。','MCP-counter (human) or mMCP-counter (mouse) computes marker scores. CIBERSORT mode uses bundled human LM22 and estimates relative immune fractions.'],
  pathwayScores:['选择一个 Hallmark 通路，查看每个样本中该通路的表达概况。若通路由同批数据筛出，此处用于查看样本分布。','Display sample-level expression for a Hallmark pathway. If selected in the same cohort, interpret the scores descriptively.'],
  tf:['用人类 TRRUST 整理的 TF–靶基因关系，筛查连接候选差异基因的转录因子。','Uses curated human TRRUST TF–target relationships to find factors connected to candidate differentially expressed genes.']
};
function advancedLanguage(){
  for(const kind of Object.keys(advancedNames)){
    const section=$(kind+'Advanced');
    for(const node of [...section.querySelectorAll('[data-zh]'),$('outputNav').querySelector(`[data-view=${kind}]`)])
      node.textContent=lng(node.dataset.zh,node.dataset.en);
    message(kind+'AdvancedHint',lng(...advancedHints[kind]));
    if(advancedReports[kind])renderAdvanced(kind,advancedReports[kind],false);
  }
}
$('language').addEventListener('click',advancedLanguage);
advancedLanguage();

function advancedGenes(r){
  const genes=new Map();
  for(const row of r.rows){
    if(row.gene&&Number.isFinite(row.p)&&row.p>=0&&row.p<=1&&Number.isFinite(row.fc)&&!genes.has(row.gene))genes.set(row.gene,row);
  }
  return [...genes.values()];
}
function advRank(rows){
  return rows.map(row=>({gene:row.gene,rank:Math.sign(row.fc)*Math.min(300,-Math.log10(Math.max(1e-300,row.p)))}))
    .sort((a,b)=>b.rank-a.rank||a.gene.localeCompare(b.gene));
}
function advancedGmt(text){
  return text.trim().split(/\r?\n/).map(line=>{
    const [name,,...genes]=line.split('\t');
    return [name,new Set(genes.filter(Boolean))];
  });
}
function enrichmentWalk(indices,weights){
  const n=weights.length, denom=indices.reduce((sum,i)=>sum+weights[i],0), miss=1/(n-indices.length);
  let score=0,previous=-1,high=0,low=0,peak=0,trough=0;
  for(const [offset,i] of indices.entries()){
    score-=(i-previous-1)*miss;
    if(score<low){low=score;trough=offset;}
    score+=denom?weights[i]/denom:1/indices.length;
    if(score>high){high=score;peak=offset;}
    previous=i;
  }
  return high>=-low?{es:high,leading:indices.slice(0,peak+1)}:{es:low,leading:indices.slice(trough)};
}
function advAdjust(rows){
  rows.sort((a,b)=>a.p-b.p);
  let fdr=1;
  for(let i=rows.length-1;i>=0;i--)rows[i].q=fdr=Math.min(fdr,rows[i].p*rows.length/(i+1));
}
async function runPreranked(r,genes,criteria=null){
  const lib=criteria?.library||$('advLibrary').value;
  const defs=advancedGmt(await response(libraries[lib][1]).then(x=>x.text()));
  const byEffect=criteria?.metric==='fc';
  const ranked=byEffect?genes.map(row=>({gene:row.gene,rank:row.fc}))
    .sort((a,b)=>b.rank-a.rank||a.gene.localeCompare(b.gene)):advRank(genes);
  const weights=ranked.map(g=>Math.abs(g.rank));
  if(ranked.length<50||!weights.some(Boolean))throw Error(lng('全基因排序至少需要 50 个有统计结果的基因。','At least 50 ranked genes with test statistics are required.'));
  const lookup=new Map(ranked.map(({gene},i)=>[gene,i]));
  const valid=defs.map(([name,members])=>[name,[...members].filter(g=>lookup.has(g)).map(g=>lookup.get(g)).sort((a,b)=>a-b)])
    .filter(([,hits])=>hits.length>=15&&hits.length<=500&&hits.length<ranked.length);
  if(!valid.length)throw Error(lng('没有 15–500 个可匹配基因的基因集。','No gene sets contained 15–500 mapped genes.'));
  let seed=2026;
  const rand=()=>((seed=Math.imul(seed,1664525)+1013904223>>>0)/4294967296);
  const nulls=new Map(), reports=[];
  for(const [index,[name,hits]] of valid.entries()){
    const k=hits.length,observed=enrichmentWalk(hits,weights);
    if(!nulls.has(k)){
      const positive=[],negative=[];
      for(let j=0;j<999;j++){
        const picked=new Set();
        for(let i=ranked.length-k;i<ranked.length;i++){
          const u=Math.floor(rand()*(i+1));
          picked.add(picked.has(u)?i:u);
        }
        const {es}=enrichmentWalk([...picked].sort((a,b)=>a-b),weights);
        (es>=0?positive:negative).push(Math.abs(es));
      }
      nulls.set(k,[positive,negative]);
    }
    const nullSet=nulls.get(k)[observed.es>=0?0:1];
    const magnitude=Math.abs(observed.es);
    const normal=nullSet.reduce((sum,value)=>sum+value,0)/(nullSet.length||1);
    reports.push({name,hits,k,...observed,nes:normal?observed.es/normal:null,
      p:(1+nullSet.filter(value=>value>=magnitude).length)/(1+nullSet.length)});
    if(index%6===0){
      message('gseaAdvancedStatus',lng(`正在计算基因集 ${index+1}/${valid.length}…`,`Testing gene set ${index+1}/${valid.length}…`));
      await new Promise(resolve=>setTimeout(resolve,0));
    }
  }
  advAdjust(reports);
  reports.sort((a,b)=>a.q-b.q||Math.abs(b.nes)-Math.abs(a.nes));
  const top=reports[0];
  const passes=criteria?.strict ? t=>t.q<r.alpha : t=>t.q<=r.alpha;
  const rule='BH FDR '+(criteria?.strict?'<':'≤')+' '+r.alpha;
  drawTopGsea(reports.slice(0,3),weights,libraries[lib][0],byEffect,passes,rule);
  const significant=reports.filter(passes);
  const towardsTest=significant.filter(t=>t.nes>0).length;
  const towardsRef=significant.length-towardsTest;
  const leading=significant.slice(0,2).map(t=>[t.name,fmt(t.nes),fmt(t.q)]);
  const leadingZh=leading.map(([name,nes,q])=>`${name}（NES ${nes}，FDR ${q}）`).join('、');
  const leadingEn=leading.map(([name,nes,q])=>`${name} (NES ${nes}, FDR ${q})`).join(' and ');
  return {fdr:r.alpha,flow:ranked.length+' ranked genes → '+reports.length+' gene sets',library:lib,method:`Preranked GSEA used ${libraries[lib][0]} and a ${byEffect?'log2 fold change':'signed −log10 nominal P'} ranking. Gene sets with 15–500 mapped genes were assessed using 999 same-size random sets, with sign-specific normalization and BH correction across eligible sets.`,caption:'Running enrichment scores and gene-hit positions for up to three top-ranked sets.',rows:[['pathway','size','ES','NES','p','BH_FDR','leading_edge'],...reports.map(o=>[o.name,o.k,o.es,o.nes??'',o.p,o.q,o.leading.map(i=>ranked[i].gene).join(';')])],
    extra:[['gene',byEffect?'log2fc':'signed_neg_log10_p'],...ranked.map(row=>[row.gene,row.rank])],
    summary:[`检验了 ${reports.length} 个基因集，${significant.length} 个通过 FDR ${criteria?.strict?'<':'≤'} ${r.alpha}。 `+
      (leading.length?`其中 ${towardsTest} 个偏向 ${r.test}、${towardsRef} 个偏向 ${r.ref}，排名靠前的包括 ${leadingZh}。`:`排名第一的 ${top.name} 未达到阈值（FDR ${fmt(top.q)}）。`),
      `Of ${reports.length} tested gene sets, ${significant.length} met FDR ${criteria?.strict?'<':'≤'} ${r.alpha}. `+
      (leading.length?`Enrichment favored ${r.test} for ${towardsTest} sets and ${r.ref} for ${towardsRef}. The leading sets included ${leadingEn}.`:`The top set, ${top.name}, had FDR ${fmt(top.q)}.`)],
    next:['导出核心富集基因，核对候选基因表达，或与 WGCNA 模块取交集。','Export leading-edge genes and inspect expression or intersect with WGCNA modules.']};
}
function drawTopGsea(pathways,weights,library,byEffect,passes,rule){
  const ctx=frame('gseaAdvancedPlot','Preranked GSEA · '+library,
    `Top ${pathways.length} pathways · BH FDR ascending, then absolute NES descending`);
  const left=165,right=1300,gap=366;
  const x=i=>left+(right-left)*i/Math.max(1,weights.length-1);
  const palette=['#176c83','#78519a','#b35345'];
  for(const [index,pathway] of pathways.entries()){
    const color=palette[index], top=190+index*gap;
    const hits=new Set(pathway.hits), miss=1/(weights.length-pathway.k);
    const denominator=pathway.hits.reduce((sum,i)=>sum+weights[i],0);
    let running=0;
    const points=weights.map((w,i)=>running+=hits.has(i)?(denominator?w/denominator:1/pathway.k):-miss);
    const y=value=>top+152-value*99;
    ctx.fillStyle='#182a47';ctx.textAlign='center';ctx.font='bold 29px Arial';
    ctx.fillText(`${index+1}. ${pathway.name}`,(left+right)/2,top-13,right-left);
    const pass=passes(pathway);
    ctx.font='23px Arial';
    ctx.fillText('NES '+fmt(pathway.nes)+'   ·   P '+fmt(pathway.p)+'   ·   BH FDR '+fmt(pathway.q)+(pass?'   ✓ ': '   × ')+rule,(left+right)/2,top+18,right-left);
    ctx.fillStyle='#f6f9fc';ctx.fillRect(left,top+43,right-left,215);
    ctx.strokeStyle='#c2cfde';ctx.lineWidth=2;ctx.beginPath();
    ctx.moveTo(left,y(0));ctx.lineTo(right,y(0));ctx.stroke();
    ctx.fillStyle='#576980';ctx.textAlign='right';ctx.font='21px Arial';
    for(const tick of [-1,0,1])ctx.fillText(String(tick),left-13,y(tick)+7);
    ctx.strokeStyle=color;ctx.lineWidth=4;ctx.beginPath();ctx.moveTo(left,y(0));
    points.forEach((v,i)=>ctx.lineTo(x(i),y(v)));ctx.stroke();
    ctx.fillStyle=color;
    for(const i of pathway.hits)ctx.fillRect(x(i),top+269,2,23);
  }
  ctx.fillStyle='#182a47';ctx.textAlign='center';ctx.font='27px Arial';
  ctx.fillText(byEffect?'Genes ranked by log₂FC  →':'Genes ranked by signed −log₁₀(P)  →',720,1330);
  ctx.save();
  ctx.translate(62,342+(pathways.length-1)*gap/2);
  ctx.rotate(-Math.PI/2);
  ctx.fillText('Running enrichment score',0,0);
  ctx.restore();
  ctx.textAlign='left';
}
function rankedCandidates(genes,limit){
  return genes.filter(row=>row.call).sort((a,b)=>a.q-b.q||a.p-b.p).slice(0,limit);
}
function advancedBars(id,title,subtitle,rows,axis){
  const ctx=frame(id,title,subtitle,['gsvaAdvancedPlot','immuneAdvancedPlot'].includes(id)&&Boolean(state.cleanFigures));
  const degree=id==='ppiAdvancedPlot';
  const showing=rows.slice(0,id==='immuneAdvancedPlot'?22:14);
  const height=Math.min(135,1040/Math.max(1,showing.length));
  const largest=Math.max(.001,...showing.map(row=>Math.abs(row[1])));
  const limit=degree?Math.max(4,4*Math.ceil(largest/4)):Number((largest*1.075).toPrecision(2));
  const x=value=>degree?474+value*720/limit:834+value*360/limit;
  ctx.font='24px Arial';
  ctx.textAlign='center';
  for(let i=0;i<5;i++){
    const tick=limit*(degree?i/4:(i-2)/2);
    ctx.fillStyle=tick?'#dfe8ef':'#8ba3b5';
    ctx.fillRect(x(tick),195,tick?1.5:3,1060);
    ctx.fillStyle='#3a5069';
    ctx.fillText(String(Number(tick.toPrecision(3))),x(tick),1299,148);
  }
  ctx.font='bold 24px Arial';
  ctx.textAlign='right';
  ctx.fillText(degree?'Degree':'Difference',1378,178);
  showing.forEach(([label,value,q],i)=>{
    const y=723+(i-(showing.length-1)/2)*height;
    ctx.fillStyle=degree?'#176a95':value<0?'#166f96':'#bf533b';
    ctx.fillRect(Math.min(x(0),x(value)),y-3,Math.max(1,Math.abs(x(value)-x(0))),6);
    ctx.beginPath();ctx.arc(x(value),y,11,0,Math.PI*2);ctx.fill();
    ctx.fillStyle='#1f3a51';
    ctx.font='25px Arial';
    const labelEnd=Number.isFinite(q)?376:440;
    ctx.fillText(label.replaceAll('.',' '),labelEnd,y+8,labelEnd-46);
    ctx.fillText(fmt(value),1378,y+8,140);
    const stars=boxStars(q);
    if(stars){
      ctx.font='bold 30px Arial';
      ctx.fillText(stars,439,y+13,51);
    }
  });
  ctx.textAlign='center';
  ctx.font='29px Arial';ctx.fillText(axis,834,1348,928);
  ctx.textAlign='left';
}
function degreeColor(degree,hubs){
  const max=hubs[0][1],min=hubs.at(-1)[1];
  const fraction=max===min?.6:(degree-min)/(max-min);
  return 'hsl(202,55%,'+(80-53*fraction)+'%)';
}
function drawProteinNetwork(edges,hubs,type){
  const layout=$('ppiLayout').value;
  if(layout==='degree'){
    advancedBars('ppiAdvancedPlot','STRING hub degree',type+' associations · degree in the full returned network',hubs,'Number of associations');
    return 'Top hub proteins ranked by degree in the full returned network.';
  }
  const shown=Math.min(hubs.length,20);
  const ctx=frame('ppiAdvancedPlot','STRING interaction network',type+' associations · '+shown+' of '+hubs.length+' connected proteins · darker nodes have higher degree');
  ctx.font='24px Arial';ctx.fillStyle='#28465a';ctx.fillText('Degree',85,182);
  for(let i=0;i<6;i++){const value=Math.round(hubs.at(-1)[1]+i*(hubs[0][1]-hubs.at(-1)[1])/5);ctx.fillStyle=degreeColor(value,hubs);ctx.fillRect(190+i*60,160,52,22);ctx.fillStyle='#28465a';ctx.fillText(String(value),190+i*60,210);}
  const nodes=hubs.slice(0,shown),positions=new Map(nodes.map(([name,degree],i)=>{
    const t=2*Math.PI*i/nodes.length-Math.PI/2;
    return [name,{x:720+470*Math.cos(t),y:735+470*Math.sin(t),degree}];
  }));
  if(layout==='force'){
    const points=[...positions.values()];
    for(let iteration=0;iteration<120;iteration++){
      const delta=new Map(points.map(point=>[point,{x:0,y:0}]));
      const shift=(from,to,strength)=>{
        const dx=to.x-from.x,dy=to.y-from.y,d=Math.max(1,Math.hypot(dx,dy));
        const x=dx/d*strength(d),y=dy/d*strength(d);
        delta.get(from).x+=x;delta.get(from).y+=y;delta.get(to).x-=x;delta.get(to).y-=y;
      };
      points.forEach((point,i)=>points.slice(i+1).forEach(other=>shift(point,other,d=>-450000/(d*d+100))));
      for(const [a,b] of edges){
        if(positions.has(a)&&positions.has(b))shift(positions.get(a),positions.get(b),d=>(d-150)*.06);
      }
      const step=1-iteration/125;
      for(const point of points){
        const move=delta.get(point);
        point.x=Math.max(155,Math.min(1285,point.x+step*(move.x+(720-point.x)*.025)));
        point.y=Math.max(255,Math.min(1260,point.y+step*(move.y+(735-point.y)*.025)));
      }
    }
  }
  for(const [a,b,score] of edges){
    const from=positions.get(a),to=positions.get(b);
    if(!from||!to)continue;
    ctx.strokeStyle='rgba(77,121,160,'+(.18+score*.45)+')';ctx.lineWidth=1+score*3;
    ctx.beginPath();ctx.moveTo(from.x,from.y);ctx.lineTo(to.x,to.y);ctx.stroke();
  }
  for(const [name,{x,y,degree}] of positions){
    const radius=Math.min(32,12+Math.sqrt(degree)*2);
    ctx.fillStyle=degreeColor(degree,hubs);
    ctx.beginPath();ctx.arc(x,y,radius,0,Math.PI*2);ctx.fill();
    ctx.strokeStyle='#ffffff';ctx.lineWidth=3;ctx.stroke();
    const outside=layout!=='force';
    const dx=outside?(x-720)/470:0,dy=outside?(y-735)/470:-1;
    const labelX=x+dx*(radius+17),labelY=y+dy*(radius+17)+8;
    ctx.textAlign=Math.abs(dx)<.28?'center':dx<0?'right':'left';
    ctx.font='bold 25px Arial';
    ctx.lineWidth=8;
    ctx.strokeText(name,labelX,labelY,165);
    ctx.fillStyle='#213950';
    ctx.fillText(name,labelX,labelY,165);
  }
  ctx.textAlign='left';
  return (layout==='force'?'Force-directed':'Circular')+' layout of '+shown+' of '+hubs.length+' connected proteins, ordered by degree. Node shading indicates degree in the full network. Only links between displayed proteins are shown.';
}
async function fetchPpiEdges(chosen,type,score,usePost){
  const params=new URLSearchParams({identifiers:chosen.map(r=>r.gene).join('\r'),species:'9606',network_type:type,required_score:String(score),add_nodes:'0',caller_identity:'transcriptome-workbench'});
  const endpoint='https://string-db.org/api/json/network';
  const request=usePost?{url:endpoint,init:{method:'POST',body:params}}:{url:endpoint+'?'+params,init:{}};
  const data=await fetch(request.url,{...request.init,signal:AbortSignal.timeout(35000)})
    .then(res=>{if(!res.ok)throw Error('STRING HTTP '+res.status);return res.json();});
  return uniquePpiEdges(data.map(({preferredName_A:a,preferredName_B:b,score})=>[a,b,score]));
}
function uniquePpiEdges(data){
  const unique=new Map();
  for(const [a,b,score] of data){
    if(!a||!b||a===b||!Number.isFinite(score)||score<0||score>1)continue;
    const pair=[a,b].sort(),id=pair.join('\t');
    if(!unique.has(id)||unique.get(id)[2]<score)unique.set(id,[...pair,score]);
  }
  return [...unique.values()];
}
async function runPpi(genes, settings={}){
  const limit=settings.limit??$('ppiLimit').valueAsNumber,type=settings.type??$('ppiType').value;
  const chosen=rankedCandidates(genes,limit);
  if(chosen.length<3)throw Error(lng('至少需要三个有基因符号的显著候选基因。','At least three significant mapped genes are required.'));
  const scoreCut=settings.score??Math.round(1000*$('ppiConfidence').valueAsNumber);
  const data=settings.edges??await fetchPpiEdges(chosen,type,scoreCut,settings.score!==undefined);
  const edges=data.filter(edge=>edge[2]>=scoreCut/1000).sort((a,b)=>b[2]-a[2]),degree=new Map();
  for(const [a,b] of edges){degree.set(a,(degree.get(a)||0)+1);degree.set(b,(degree.get(b)||0)+1);}
  const hubs=[...degree].sort((a,b)=>b[1]-a[1]||a[0].localeCompare(b[0]));
  if(!hubs.length)throw Error(lng('当前候选基因在 STRING 未返回符合阈值的连边。','STRING returned no edges above the selected cutoff.'));
  const caption=drawProteinNetwork(edges,hubs,type);
  return {flow:'FDR ranking → '+chosen.length+' genes → STRING',type,method:`The top ${chosen.length} significant mapped genes by FDR were submitted to human STRING (${type} associations, minimum score ${scoreCut/1000}). Connected nodes were ranked by degree.`,caption,rows:[['protein','degree'],...hubs],extra:[['protein_a','protein_b','STRING_score'],...edges],
    summary:[`提交 ${chosen.length} 个候选基因。STRING 返回 ${hubs.length} 个有连边的蛋白和 ${edges.length} 条关联。Degree 最高的是 ${hubs[0][0]}（${hubs[0][1]} 条边），排序会随输入范围和网络类型改变。`,`Submitted ${chosen.length} candidates. STRING returned ${hubs.length} connected proteins and ${edges.length} associations. ${hubs[0][0]} has the highest degree (${hubs[0][1]} edges), which depends on the query and network type.`],
    next:['查看枢纽候选在各组的表达，再用 TF–靶基因网络检查上游关系。','Inspect hub expression across groups and use the TF–target network to examine upstream relationships.']};
}
const regulatoryCaption='Computational prediction from human TRRUST target annotations. These links do not demonstrate direct regulation in this cohort. Red arrows denote annotated activation, blue end bars repression and dashed gray lines direction unannotated (unknown, conflicting or missing evidence). Target dots encode relative expression in the comparison group.';
async function regulatoryEvidence(selected){
  const records=await response('trrust-human.tsv.gz').then(unzip);
  const links=new Map();
  for(const [tf,gene,mode,pmids] of cells(records)){
    if(!selected.has(gene))continue;
    const key=tf+'|'+gene;
    if(!links.has(key))links.set(key,[]);
    links.get(key).push({mode,pmids});
  }
  return links;
}

function regulatoryMode(refs=[]){
  const modes=new Set(refs.map(row=>row.mode));
  if(modes.size===1&&modes.has('Activation'))return 'Activation';
  if(modes.size===1&&modes.has('Repression'))return 'Repression';
  return 'direction unannotated';
}

function regulatoryStroke(ctx,mode,x1,y1,x2,y2){
  const unknown=mode==='direction unannotated';
  const color=unknown?'#828d9d':mode==='Activation'?'#bc3d4c':'#2564ad';
  const span=(x2-x1)*.35;
  ctx.save();
  ctx.lineWidth=4;
  ctx.strokeStyle=ctx.fillStyle=color;
  ctx.setLineDash(unknown?[13,9]:[]);
  ctx.beginPath();ctx.moveTo(x1,y1);ctx.bezierCurveTo(x1+span,y1,x2-span,y2,x2,y2);ctx.stroke();
  if(mode==='Activation'){
    ctx.beginPath();ctx.moveTo(x2,y2);ctx.lineTo(x2-19,y2-9);ctx.lineTo(x2-19,y2+9);ctx.fill();
  }
  if(mode==='Repression')ctx.fillRect(x2-5,y2-11,6,22);
  ctx.restore();
}

async function runTf(genes){
  const requested=$('tfLimit').valueAsNumber;
  const eligible=genes.filter(row=>row.call).length;
  const candidates=rankedCandidates(genes,requested);
  const selected=new Map(candidates.map((row,index)=>[row.gene,{...row,rank:index}]));
  if(!selected.size)throw Error(lng('本次比较没有可用于 TF 分析的显著基因。','No significant genes are available for TF analysis.'));
  const defs=advancedGmt(await response('trrust-enrichr.gmt').then(res=>res.text()));
  const tf=new Map();
  for(const [name,targets] of defs){
    if(!name.endsWith(' human'))continue;
    const factor=name.slice(0,-6);
    if(!tf.has(factor))tf.set(factor,new Set());
    for(const target of targets)if(selected.has(target))tf.get(factor).add(target);
  }
  const ranked=[...tf].filter(([,targets])=>targets.size).sort((a,b)=>b[1].size-a[1].size||a[0].localeCompare(b[0]));
  if(!ranked.length)throw Error(lng('TRRUST 中未找到可匹配的候选靶基因。','No candidate targets were matched in TRRUST.'));
  const edges=ranked.flatMap(([regulator,targets])=>[...targets].sort().map(target=>[regulator,target]));
  const targetCount=new Set(edges.map(([,target])=>target)).size;
  const links=await regulatoryEvidence(selected);
  drawTfNetwork(ranked,selected,edges.length,links);
  return {flow:selected.size+' candidate genes → TRRUST',method:`Human TRRUST TF–target sets distributed by Enrichr were intersected with ${selected.size} significant candidate targets. Transcription factors were ranked by the number of matched targets.`,caption:regulatoryCaption+' Up to eight TFs and four priority targets per TF are displayed.',rows:[['TF','matched_targets','targets'],...ranked.map(([factor,targets])=>[factor,targets.size,[...targets].sort().join(';')])],extra:[['TF','target','raw_mode','PMID','display_mode','scope'],...edges.flatMap(([tf,gene])=>{
    const refs=links.get(tf+'|'+gene);
    return (refs||[{}]).map(x=>[tf,gene,x.mode||'Unmatched',x.pmids||'',regulatoryMode(refs),'computational prediction only']);
  })],
    summary:[`设定上限 ${requested}，本次有 ${eligible} 个可用的显著候选基因，实际使用 ${selected.size} 个；其中 ${targetCount} 个在 TRRUST 有匹配。图仅展示部分连边，完整结果见下载表。TRRUST 中找到 ${ranked.length} 个连接候选靶基因的 TF，共 ${edges.length} 条已整理关系。${ranked[0][0]} 匹配 ${ranked[0][1].size} 个候选靶基因。当前结果反映已知关系的重叠，TF 活性需独立验证。`,`Requested up to ${requested} targets, of which ${eligible} were eligible and ${selected.size} were used. TRRUST matched ${targetCount} distinct targets. The figure shows selected links; the TSV contains all links. TRRUST matched ${ranked.length} TFs and ${edges.length} curated relationships. ${ranked[0][0]} matched ${ranked[0][1].size} targets. These are known links; TF activity requires independent validation.`],
    next:['查看优先 TF 及其靶基因的表达与相关性，或与共表达模块交叉核对。','Inspect expression and correlation of priority TFs and targets, or compare them with co-expression modules.']};
}
function drawTfNetwork(ranked,selected,fullEdgeCount,links,canvas='tfAdvancedPlot',prediction=false,limit=8){
  const leads=ranked.slice(0,limit),palette=['#22768b','#6d50a0','#3d8163','#97601d','#395ca0','#a45172','#5b6d84','#674e48'];
  const edges=leads.flatMap(([factor,targets],i)=>[...targets].sort((a,b)=>selected.get(a).rank-selected.get(b).rank)
    .slice(0,4).map(target=>({i,factor,target})));
  const degree=new Map();
  for(const {i,target} of edges){
    const hits=degree.get(target)||[];
    hits.push(i);degree.set(target,hits);
  }
  const position=values=>values.reduce((sum,v)=>sum+v,0)/values.length;
  const targets=[...degree].sort((a,b)=>position(a[1])-position(b[1])||a[0].localeCompare(b[0]));
  const ctx=frame(canvas,prediction?'TF–Hub computational prediction':'TF–target regulatory network',`Human TRRUST · ${edges.length} of ${fullEdgeCount} curated links shown`);
  const loc=(i,n)=>n===1?730:260+i*(930/(n-1));
  const targetY=new Map(targets.map(([gene],i)=>[gene,loc(i,targets.length)]));
  // Give each incoming link a separate endpoint so an unannotated link cannot
  // inherit the arrowhead or repression bar of another regulator.
  const endSpan=Math.min(56,620/Math.max(1,targets.length-1));
  ctx.fillStyle='#f0f7fa';ctx.fillRect(85,228,360,1011);
  ctx.fillStyle='#f7f4fa';ctx.fillRect(995,228,360,1011);
  ctx.font='bold 31px Arial';ctx.fillStyle='#233853';
  ctx.fillText('Transcription factors',101,195);ctx.fillText('Candidate targets',1012,195);
  for(const {i,factor,target} of edges){
    const mode=regulatoryMode(links.get(factor+'|'+target));
    const incoming=degree.get(target);
    const step=Math.min(24,endSpan/Math.max(1,incoming.length-1));
    const offset=(incoming.indexOf(i)-(incoming.length-1)/2)*step;
    regulatoryStroke(ctx,mode,410,loc(i,leads.length),989,targetY.get(target)+offset);
  }
  leads.forEach(([factor,members],i)=>{
    const y=loc(i,leads.length);
    ctx.fillStyle=palette[i];ctx.beginPath();ctx.arc(404,y,13+Math.min(8,Math.sqrt(members.size)),0,2*Math.PI);ctx.fill();
    ctx.font='bold 28px Arial';ctx.fillStyle='#1b2f48';ctx.fillText(factor,108,y-2,263);
    ctx.font='22px Arial';ctx.fillStyle='#536579';ctx.fillText(members.size+(members.size===1?' matched target':' matched targets'),108,y+25,265);
  });
  targets.forEach(([target],i)=>{
    const y=loc(i,targets.length);
    ctx.fillStyle=selected.get(target).call==='up'?'#ad405c':'#266c9e';
    ctx.beginPath();ctx.arc(1015,y,8,0,2*Math.PI);ctx.fill();
    ctx.font='bold 24px Arial';ctx.fillStyle='#233853';ctx.fillText(target,1037,y+8,302);
  });
  ctx.font='bold 27px Arial';ctx.textAlign='left';
  ctx.fillStyle='#ad405c';ctx.fillText('● Higher target expression',105,1295,560);
  ctx.fillStyle='#266c9e';ctx.fillText('● Lower target expression',770,1295,560);
  ctx.fillStyle='#324459';
  for(const [x,mode] of [[105,'Activation'],[478,'Repression'],[858,'direction unannotated']]){
    regulatoryStroke(ctx,mode,x,1350,x+82,1350);
    ctx.fillText(mode,x+100,1359,365);
  }
}
async function runImmune(r){
  if($('immuneMethod').value==='svr')return runImmuneSvr(r);
  const selected=$('immuneSpecies').value;
  const mouseData=/Mus musculus/i.test(state.organism)||r.rows.some(row=>/^ENSMUSG/i.test(row.id));
  const mouse=selected==='mouse'||(selected==='auto'&&mouseData);
  const markerName=mouse?'Mouse mMCP-counter (GRCm39)':'Human MCP-counter';
  const signature=await response(mouse?'mmcpcounter-gcrm39.tsv':'mcpcounter-markers.tsv').then(res=>res.text());
  const marks=new Map(),features=new Map(state.matrix.rows.map(row=>[row.id,row]));
  const normalize=id=>String(id||'').trim().replace(/^(ENS[A-Z]*G[0-9]+)\.\d+$/i,'$1').toUpperCase();
  const mapped=new Map();
  for(const row of r.rows){
    const feature=features.get(row.id);
    if(!feature)continue;
    for(const id of [row.gene,row.id]){
      const key=normalize(id);
      if(key&&!mapped.has(key))mapped.set(key,feature);
    }
  }
  for(const [symbol,population,ensembl,probe] of cells(signature.replace(/"/g,'')).slice(1)){
    if(!symbol||!population)continue;
    if(!marks.has(population))marks.set(population,new Map());
    const members=marks.get(population),key=normalize(symbol);
    const feature=[symbol,mouse?ensembl:probe,mouse?probe:null].map(normalize).map(id=>mapped.get(id)).find(Boolean);
    if(!members.has(key)||(!members.get(key)&&feature))members.set(key,feature);
  }
  const totals=r.method==='limma'?null:sampleTotals(r.indices);
  const detailed=[],stats=[],scoresByName=new Map();
  const coverage=$('immuneCoverage').valueAsNumber;
  for(const [population,symbols] of marks){
    const matches=[...new Set([...symbols.values()].filter(Boolean))];
    const minimum=Math.max(2,Math.ceil(symbols.size*coverage/100));
    if(matches.length<minimum)continue;
    const expression=matches.map(row=>normalizedValues(row.values,r.indices,totals));
    const scores=r.indices.map((_,j)=>{
      const values=expression.map(row=>row[j]).filter(Number.isFinite);
      return values.length>=minimum?values.reduce((sum,value)=>sum+value,0)/values.length:NaN;
    });
    const first=scores.slice(0,r.nA).filter(Number.isFinite),second=scores.slice(r.nA).filter(Number.isFinite);
    if(first.length<2||second.length<2)continue;
    const a=first.reduce((x,y)=>x+y,0)/first.length,b=second.reduce((x,y)=>x+y,0)/second.length;
    scoresByName.set(population,scores);
    stats.push([population,matches.length,symbols.size,first.length,second.length,a,b,b-a,...scoreQuartiles(first),...scoreQuartiles(second)]);
    detailed.push(...scores.flatMap((score,j)=>Number.isFinite(score)?[[population,state.samples[r.indices[j]].id,j<r.nA?r.ref:r.test,score]]:[]));
  }
  if(!stats.length)throw Error(lng('没有标记覆盖率足够的细胞类型。','No signatures met the marker coverage threshold.'));
  stats.sort((a,b)=>Math.abs(b[7])-Math.abs(a[7]));
  const figureData={rows:stats.map(row=>({name:row[0],delta:row[7],values:scoresByName.get(row[0])})),nA:r.nA,reference:r.ref,comparison:r.test};
  const participantTest=await testParticipantScores(figureData.rows,r,true);
  figureData.testName=participantTest.method;
  const tested=stats.map((row,i)=>[...row,figureData.rows[i].p,figureData.rows[i].q,...participantTest.fields(figureData.rows[i])]);
  drawImmuneScores(figureData);
  const summary=immuneInterpretation(r,stats,markerName,marks.size,participantTest.method,figureData.rows);
  return {flow:markerName+' → '+stats.length+' signatures',figureData,reference:mouse?'mmcp':'immune',method:markerName+' marker sets were scored as the mean expression of available markers in each sample. Signatures required at least two mapped markers and '+coverage+'% coverage. We compared groups with '+participantTest.method+' and BH adjustment across eligible signatures. '+participantTest.detail+'',caption:'Differences in mean marker scores between comparison and reference groups.',rows:[['signature','matched_markers','total_markers','n_reference','n_comparison','mean_reference','mean_comparison','difference','reference_q1','reference_median','reference_q3','comparison_q1','comparison_median','comparison_q3','P','BH_FDR',...participantTest.header],...tested],
    extra:[['signature','sample','group','score'],...detailed],summary};
}
function drawImmuneScores({rows,nA,reference,comparison,fractions=false,testName}){
  $('lm22Panel').hidden=!fractions;
  if(fractions){
    rows=rows.map(row=>({...row,name:row.name.replace(/\.+/g,' ').trim()}));
    drawAllLm22(rows,nA,reference,comparison,testName);
  }
  const unit=fractions?'Relative immune fraction':'Marker expression score';
  advancedBars('immuneAdvancedPlot',fractions?'LM22 immune cell fractions':'Cell marker expression scores','Comparison − reference   ·   '+boxStarRule,
    rows.map(row=>[row.name,row.delta,row.q]),'Difference in mean '+unit.toLowerCase());
  drawScoreHeatmap('immuneHeatmap',fractions?'Relative immune composition':'Immune and stromal signatures',unit+' · row Z-scores',
    rows,nA,reference,comparison);
  drawScoreBoxplots('immuneBoxplots',fractions?'Relative immune fractions':'Immune signature distributions','Top signatures by absolute mean difference',unit,
    rows.slice(0,3),nA,reference,comparison);
}
function scoreQuartiles(values){
  const sorted=[...values].sort((a,b)=>a-b);
  return [.25,.5,.75].map(p=>{
    const i=p*(sorted.length-1),lo=Math.floor(i),hi=Math.ceil(i);
    return sorted[lo]+(i-lo)*(sorted[hi]-sorted[lo]);
  });
}
function immuneInterpretation(r,stats,method,total,testName,tests){
  const up=stats.filter(row=>row[7]>0),down=stats.filter(row=>row[7]<0);
  const fmtRow=([name,mapped,size,nRef,nTest,ref,test,delta,q1,,q3,t1,,t3])=>[
    `${name}：${r.test} 均值 ${fmt(test)}（n=${nTest}，中间 50% ${fmt(t1)} 至 ${fmt(t3)}），${r.ref} 均值 ${fmt(ref)}（n=${nRef}，中间 50% ${fmt(q1)} 至 ${fmt(q3)}），差值 ${fmt(delta)}，匹配标记 ${mapped}/${size}。`,
    `${name}: mean ${fmt(test)} in ${r.test} (n=${nTest}, IQR ${fmt(t1)} to ${fmt(t3)}) and ${fmt(ref)} in ${r.ref} (n=${nRef}, IQR ${fmt(q1)} to ${fmt(q3)}), a difference of ${fmt(delta)} with ${mapped}/${size} markers mapped.`
  ];
  const ranked=[...new Set([stats[0],up[0],down[0],...stats])].filter(Boolean).slice(0,3);
  const leading=ranked.map(fmtRow);
  return [
    `${method} 得到 ${stats.length}/${total} 类可比较评分。在 ${r.test} 中，${up.length} 类平均评分较高，${down.length} 类较低，${stats.length-up.length-down.length} 类相同。 `+leading.map(x=>x[0]).join(' ')+
      ' '+tests.filter(row=>row.q<.05).length+'/'+tests.length+' 类达到 BH < 0.05（'+testName+'）。这些差值由标记表达计算，细胞组成与细胞内表达变化均可能影响评分。',
    `${method} yielded comparable scores for ${stats.length} of ${total} signatures. Mean scores in ${r.test} were higher for ${up.length}, lower for ${down.length}, and unchanged for ${stats.length-up.length-down.length}. `+leading.map(x=>x[1]).join(' ')+
      ' '+tests.filter(row=>row.q<.05).length+'/'+tests.length+' signatures passed BH < 0.05 ('+testName+'). Marker scores reflect cell composition and marker expression per cell and do not estimate cell fractions.'
  ];
}
let hallmarkSets;
async function loadPathwayScores(preferred){
  const sets=await (hallmarkSets??=response(libraries.hallmark[1]).then(res=>res.text()).then(advancedGmt).catch(error=>{hallmarkSets=null;throw error;}));
  const select=$('scorePathway');
  options('scorePathway',[[ '',lng('请选择通路','Select a pathway')],...sets.map(([name])=>[name,name])],preferred||select.value);
  return sets;
}
async function runPathwayScores(r){
  const pathway=$('scorePathway').value;
  const genes=(await loadPathwayScores()).find(([name])=>name===pathway)?.[1];
  if(!genes)throw Error(lng('请选择一个 Hallmark 通路。','Select a Hallmark pathway.'));
  const features=new Map(state.matrix.rows.map(row=>[row.id,row]));
  const totals=r.method==='limma'?null:sampleTotals(r.indices),scaled=[];
  for(const row of advancedGenes(r)){
    if(!genes.has(row.gene)||!features.has(row.id))continue;
    const values=normalizedValues(features.get(row.id).values,r.indices,totals);
    if(!values.every(Number.isFinite))continue;
    const mean=values.reduce((sum,value)=>sum+value,0)/values.length;
    const sd=Math.sqrt(values.reduce((sum,value)=>sum+(value-mean)**2,0)/(values.length-1));
    if(sd>0)scaled.push(values.map(value=>(value-mean)/sd));
  }
  const coverage=$('scoreCoverage').valueAsNumber;
  const minimum=Math.max(5,Math.ceil(genes.size*coverage/100));
  if(scaled.length<minimum)throw Error(lng(`只有 ${scaled.length}/${genes.size} 个基因可用，至少需要 ${minimum} 个。`,`Only ${scaled.length}/${genes.size} genes were usable; at least ${minimum} are required.`));
  const scores=r.indices.map((_,j)=>scaled.reduce((sum,row)=>sum+row[j],0)/scaled.length);
  const rows=scores.map((value,i)=>[state.samples[r.indices[i]].id,i<r.nA?r.ref:r.test,value]);
  const groups=[scores.slice(0,r.nA),scores.slice(r.nA)];
  const dist=groups.map(scoreQuartiles);
  const scoreRow={values:scores};
  const participantTest=await testParticipantScores([scoreRow],r,true);
  const p=scoreRow.p;
  const ctx=frame('pathwayScoresAdvancedPlot','Sample pathway scores',pathway+' · mean gene-wise Z score');
  const min=Math.min(...scores),max=Math.max(...scores),pad=(max-min||1)*.08;
  const low=min-pad,high=max+pad,y=value=>1120-820*(value-low)/(high-low);
  const colors=['#247789','#aa5c39'];
  for(let i=0;i<6;i++){
    const v=low+(high-low)*i/5;
    ctx.fillStyle='#d9e3ed';ctx.fillRect(220,y(v),1050,2);
    ctx.font='25px Arial';ctx.fillStyle='#283c51';ctx.fillText(fmt(v),75,y(v)+8);
  }
  for(const [i,[q1,median,q3]] of dist.entries()){
    const x=500+i*500;
    ctx.fillStyle=colors[i];ctx.globalAlpha=.16;ctx.fillRect(x-115,y(q3),230,y(q1)-y(q3));ctx.globalAlpha=1;
    ctx.fillRect(x-115,y(median)-3,230,6);
    ctx.font='bold 30px Arial';ctx.textAlign='center';ctx.fillText(i?r.test:r.ref,x,1250,440);
  }
  rows.forEach((row,i)=>{
    const g=Number(i>=r.nA);
    ctx.fillStyle=colors[g];ctx.globalAlpha=.65;ctx.beginPath();
    ctx.arc(500+g*500+(i*61%175)-87,y(row[2]),9,0,Math.PI*2);ctx.fill();
  });
  ctx.globalAlpha=1;
  ctx.strokeStyle='#263a50';ctx.lineWidth=3;ctx.beginPath();
  ctx.moveTo(500,255);ctx.lineTo(500,235);ctx.lineTo(1000,235);ctx.lineTo(1000,255);ctx.stroke();
  ctx.fillStyle='#192e46';ctx.font='bold 31px Arial';ctx.textAlign='center';
  ctx.fillText(participantTest.method+' P '+(p===0?'':'= ')+plotPValue(p)+'   '+boxStars(p),750,212);
  ctx.textAlign='left';
  return {flow:pathway+' · '+scaled.length+'/'+genes.size+' genes → '+scores.length+' sample scores',reference:'hallmark',pathway,method:`Sample scores for ${pathway} were computed as the mean of gene-wise Z scores across the selected contrast. Genes with incomplete or invariant measurements were omitted, and at least five genes and ${coverage}% coverage were required. Group scores were compared using ${participantTest.method} (P = ${plotPValue(p)}). ${participantTest.detail}`,
    caption:`${pathway} scores by group. Points are samples, boxes span the interquartile range, and lines show medians.`,
    rows:[['sample','group','score'],...rows],extra:[['pathway','p','BH',...participantTest.header],[pathway,p,scoreRow.q,...participantTest.fields(scoreRow)]],summary:[
      `${pathway} 使用 ${scaled.length}/${genes.size} 个基因。${r.test} 的评分中位数为 ${fmt(dist[1][1])}（IQR ${fmt(dist[1][0])} 至 ${fmt(dist[1][2])}），${r.ref} 为 ${fmt(dist[0][1])}（IQR ${fmt(dist[0][0])} 至 ${fmt(dist[0][2])}）。图中每点为一个样本，评分仅描述本批样本的通路表达模式。`,
      `${pathway} used ${scaled.length} of ${genes.size} genes. The median was ${fmt(dist[1][1])} in ${r.test} (IQR ${fmt(dist[1][0])} to ${fmt(dist[1][2])}) and ${fmt(dist[0][1])} in ${r.ref} (IQR ${fmt(dist[0][0])} to ${fmt(dist[0][2])}). The scores describe expression patterns within the analyzed cohort.`
    ]};
}

function renderAdvanced(kind,report,includeTable=true){
  if(includeTable)table(kind+'AdvancedTable',report.rows[0].filter(h=>h!=='leading_edge'&&h!=='targets'),
    report.rows.slice(1,31).map(row=>row.filter((_,i)=>!['leading_edge','targets'].includes(report.rows[0][i])).map(x=>typeof x==='number'?fmt(x):x)));
  $(kind+'AdvancedExtra').hidden=!report.extra;
  message(kind+'AdvancedSummary',lng(...report.summary));
  renderNextAnalyses($(kind+'AdvancedNext'),kind);
  $(kind+'AdvancedResult').hidden=false;
}
async function runAdvanced(kind){
  const r=state.result, result=$(kind+'AdvancedResult');
  result.hidden=true;
  delete advancedReports[kind];
  if(!r)throw Error(lng('请先运行差异分析。','Run differential analysis first.'));
  if(!['immune','prediction','deletion'].includes(kind)&&state.organism&&!/Homo sapiens/i.test(state.organism))throw Error(lng('此模块当前使用人类数据或人类基因集。','This module currently uses human data or human gene sets.'));
  const genes=['prediction','deletion','immune'].includes(kind)?null:advancedGenes(r);
  message(kind+'AdvancedStatus',lng('正在运行分析…','Running analysis…'));
  const report=await ({prediction:()=>runPrediction(r),deletion:()=>runDeletion(r),gsea:()=>runPreranked({...r,alpha:$('gseaQ').valueAsNumber},genes,{metric:$('rankMetric').value,fdr:$('gseaQ').valueAsNumber}),gsva:()=>runGsva(r,genes),ppi:()=>runPpi(genes),immune:()=>runImmune(r),pathwayScores:()=>runPathwayScores(r),tf:()=>runTf(genes)})[kind]();
  if(state.result!==r)return;
  advancedReports[kind]=report;
  addFlow(advancedNames[kind],report.flow);
  renderAdvanced(kind,report);
  refreshResultGuides();
  refreshAdvancedGuides();
  renderWordChoices();
  invalidateWord();
  message(kind+'AdvancedStatus',lng('分析完成。','Analysis complete.'));
}

function refreshAdvancedGuides(){
  for(const key of Object.keys(advancedReports))renderNextAnalyses($(key+'AdvancedNext'),key);
}
