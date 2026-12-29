'use strict';

const geneticResults={};
const geneticsMarkup=`
<h2 data-zh="遗传流行病学" data-en="Genetic epidemiology"></h2>
<p data-zh="使用 OpenGWAS 在线分析，也可导入本地 SNP 汇总统计。" data-en="Analyze online with OpenGWAS or use local SNP summary statistics."></p>
${['mr','coloc'].map(kind=>{
  const isMr=kind==='mr';
  return `<details id="${kind}Panel"><summary>${isMr?'Mendelian randomization · MR':'Bayesian colocalization · Coloc'}</summary>
<p data-zh="${isMr?'两样本 MR：上传事先按暴露选取并完成 LD clumping 的独立工具 SNP。支持 Wald ratio 和固定效应 IVW。':'共定位使用同一基因组版本、同一区域内两项研究的密集 SNP 数据。每个性状假设至多一个因果变异。'}" data-en="${isMr?'Upload independent exposure instruments selected and LD-clumped in advance. Supports Wald ratio and fixed-effect IVW.':'Use dense SNP data from both studies for the same region and genome build. The model assumes at most one causal variant per trait.'}"></p>
${isMr?'<p><code>snp · effect_allele · other_allele · beta · se</code></p>':''}
<form id="${kind}Form" class="settings">
<label><span data-zh="${isMr?'暴露工具 SNP（TSV）':'基因表达 eQTL 区域（TSV）'}" data-en="${isMr?'Exposure instruments (TSV)':'Gene expression eQTL region (TSV)'}"></span><input id="${kind}First" type="file" accept=".tsv,.txt" required></label>
<label><span data-zh="${isMr?'结局汇总统计（TSV）':'疾病 GWAS 区域（TSV）'}" data-en="${isMr?'Outcome summary statistics (TSV)':'Disease GWAS region (TSV)'}"></span><input id="${kind}Second" type="file" accept=".tsv,.txt" required></label>
${isMr?'<label>Minimum F <input id="mrF" type="number" min="0" step="any" value="10" required></label>':
[['P1','p₁','0.0001'],['P2','p₂','0.0001'],['P12','p₁₂','0.00001'],['SD1','Prior effect SD 1','0.15'],['SD2','Prior effect SD 2','0.15']].map(([id,label,value])=>`<label>${label}<input id="coloc${id}" type="number" min="0.000000000001" step="any" value="${value}" required></label>`).join('')}
<label class="gen-confirm"><input id="${kind}Check" type="checkbox" required> <span data-zh="${isMr?'我已确认工具变量已按暴露筛选并完成 LD clumping':'我已确认两个文件为同一位点、同一基因组版本'}" data-en="${isMr?'I confirm exposure selection and LD clumping are complete':'I confirm both files use the same locus and genome build'}"></span></label>
<button type="submit" data-zh="${isMr?'运行 MR':'运行共定位'}" data-en="${isMr?'Run MR':'Run colocalization'}"></button>
</form>
<p id="${kind}Status" role="status"></p><div id="${kind}Result" hidden>
<div class="plot"><canvas width="1440" height="1440" id="${kind}Plot" aria-label="${isMr?'MR forest plot':'Colocalization posterior probabilities'}"></canvas></div>
<div class="actions" data-plot="${kind}Plot"></div>
<div id="${kind}Table" class="table"></div>
<div class="actions"><button id="${kind}Main" class="secondary" data-zh="下载结果表" data-en="Export results"></button><button id="${kind}SNP" class="secondary" data-zh="下载 SNP 表" data-en="Export SNP table"></button></div>
</div></details>`;
}).join('')}`;
$('genetics').innerHTML=geneticsMarkup;
function geneticsLanguage(){
  for(const node of $('genetics').querySelectorAll('[data-zh]'))node.textContent=lng(node.dataset.zh,node.dataset.en);
}
geneticsLanguage();
$('language').addEventListener('click',geneticsLanguage);

function drawMrEffectAxis(ctx,x,low,high){
  const y=1190;
  ctx.save();
  ctx.strokeStyle='#40516a';ctx.lineWidth=2;
  ctx.fillStyle='#182a47';ctx.textAlign='center';ctx.font='25px Arial';
  ctx.beginPath();ctx.moveTo(x(low),y);ctx.lineTo(x(high),y);
  for(let i=0;i<=5;i++){
    const value=low+(high-low)*i/5;
    const px=x(value);
    ctx.moveTo(px,y);ctx.lineTo(px,y+10);
    ctx.fillText(Number(value.toPrecision(3)).toString(),px,y+41,155);
  }
  ctx.stroke();ctx.restore();
}

function forestMR(result){
  const ctx=frame('mrPlot','Mendelian randomization',result.method+' · '+result.instruments.length+' instruments · effect on outcome scale');
  const variants=result.instruments.slice(0,12).map(r=>{
    const beta=r.by/r.bx,se=Math.sqrt((r.sy/r.bx)**2+(beta*r.sx/r.bx)**2);
    return [r.snp,beta,beta-1.96*se,beta+1.96*se];
  });
  const points=[...variants,['Overall',result.beta,result.low,result.high]];
  const low=Math.min(0,...points.map(d=>d[2])), high=Math.max(0,...points.map(d=>d[3]));
  const padding=(high-low||1)*.08;
  const x=v=>355+920*(v-low+padding)/(high-low+2*padding);
  ctx.strokeStyle='#c8d3e6';ctx.lineWidth=3;ctx.beginPath();ctx.moveTo(x(0),200);ctx.lineTo(x(0),1190);ctx.stroke();
  points.forEach(([label,beta,l,h],i)=>{
    const y=245+i*Math.min(87,880/points.length),overall=i===points.length-1;
    ctx.fillStyle=overall?'#88477f':'#3e5fb8';ctx.strokeStyle=ctx.fillStyle;ctx.lineWidth=5;
    ctx.beginPath();ctx.moveTo(x(l),y);ctx.lineTo(x(h),y);ctx.stroke();
    ctx.beginPath();ctx.arc(x(beta),y,overall?16:10,0,Math.PI*2);ctx.fill();
    ctx.font=(overall?'bold ':'')+'30px Arial';ctx.textAlign='left';ctx.fillText(label,76,y+10,250);
  });
  drawMrEffectAxis(ctx,x,low,high);
  ctx.fillStyle='#182a47';ctx.textAlign='center';ctx.font='27px Arial';
  ctx.fillText('Estimate and 95% confidence interval',815,1280);
  ctx.font='25px Arial';ctx.fillText(`Overall: ${fmt(result.beta)} [${fmt(result.low)}, ${fmt(result.high)}]`,815,1330);
}
const hypotheses=['No association','Trait 1 only','Trait 2 only','Distinct variants','Shared variant'];
function plotColoc(result){
  const ctx=frame('colocPlot','Bayesian colocalization',`${result.variants.length} matched variants · posterior support for H0–H4`);
  ctx.font='29px Arial';
  result.posteriors.forEach((value,i)=>{
    const y=278+i*180,x=485+715*value;
    ctx.fillStyle='#182a47';ctx.textAlign='right';ctx.fillText(`H${i} · ${hypotheses[i]}`,449,y+8,370);
    ctx.strokeStyle='#e3eaf5';ctx.lineWidth=6;ctx.beginPath();ctx.moveTo(485,y);ctx.lineTo(1200,y);ctx.stroke();
    ctx.strokeStyle=i===4?'#a24e83':'#5a71bc';ctx.beginPath();ctx.moveTo(485,y);ctx.lineTo(x,y);ctx.stroke();
    ctx.fillStyle=ctx.strokeStyle;ctx.beginPath();ctx.arc(x,y,16,0,Math.PI*2);ctx.fill();
    ctx.textAlign='left';ctx.fillText(value>0&&value<.001?'<0.001':value.toFixed(3),1234,y+9);
  });
  ctx.textAlign='center';ctx.fillStyle='#182a47';ctx.fillText('Posterior probability (0–1)',850,1260);
}
const colocRegionBox=document.createElement('div');
colocRegionBox.innerHTML='<div class="plot"><canvas width="1440" height="1440" id="colocRegionPlot" aria-label="Regional Manhattan plot"></canvas></div><div class="actions" data-plot="colocRegionPlot"></div>';
$('colocTable').before(colocRegionBox);
bindFigureDownloads(colocRegionBox.querySelector('[data-plot]'));

function plotRegionalManhattan(result){
  const variants=result.variants;
  const chr=variants[0].chr;
  const low=Math.min(...variants.map(row=>row.pos)),high=Math.max(...variants.map(row=>row.pos));
  const padding=Math.max(1,(high-low)*.04);
  const x=pos=>180+1100*(pos-low+padding)/(high-low+2*padding);
  const lead=result.region?.lead&&variants.find(row=>row.snp===result.region.lead);
  const focal=lead||variants[0];
  const clean=Boolean(state.cleanFigures);
  const labels=result.region?.labels||['Trait 1','Trait 2'];
  const ctx=frame('colocRegionPlot','Regional Manhattan plot',
    `Chr ${chr} · ${size(variants.length)} shared SNPs · ${lead?'MR lead instrument':'Top SNP conditional on H4'}: ${focal.snp}`,clean);
  const colors=['#236c8b','#9c4a62'];
  for(const [panel,[effect,se,pvalue]] of [['bx','sx','px'],['by','sy','py']].entries()){
    const top=210+panel*500,bottom=top+390;
    const points=variants.map(row=>[row,-Math.log10(Math.max(1e-300,row[pvalue]??twoSidedP(row[effect]/row[se])))]);
    const max=Math.max(1,...points.map(([,p])=>p));
    const y=p=>bottom-p/max*(bottom-top-25);
    ctx.textAlign='center';ctx.font='bold 27px Arial';ctx.fillStyle='#192e46';ctx.fillText(labels[panel],710,top-12,1060);
    for(let i=0;i<=4;i++){
      const value=max*i/4,height=y(value);
      ctx.strokeStyle=clean?'#202020':'#e0e9f1';ctx.lineWidth=1.5;ctx.beginPath();
      ctx.moveTo(clean?168:180,height);ctx.lineTo(clean?180:1280,height);ctx.stroke();
      ctx.textAlign='right';ctx.fillStyle='#273d53';ctx.font='22px Arial';ctx.fillText(value.toFixed(1),156,height+8);
    }
    ctx.lineWidth=2;ctx.strokeStyle='#293c4c';
    ctx.beginPath();ctx.moveTo(180,top);ctx.lineTo(180,bottom);ctx.lineTo(1280,bottom);ctx.stroke();
    ctx.strokeStyle='#68788b';ctx.setLineDash([6,7]);ctx.beginPath();
    ctx.moveTo(x(focal.pos),top);ctx.lineTo(x(focal.pos),bottom);ctx.stroke();ctx.setLineDash([]);
    for(const [row,p] of points){
      ctx.globalAlpha=row===focal?1:.55;ctx.fillStyle=colors[panel];ctx.beginPath();
      ctx.arc(x(row.pos),y(p),row===focal?9:4,0,Math.PI*2);ctx.fill();
    }
    ctx.globalAlpha=1;
  }
  ctx.textAlign='center';ctx.font='24px Arial';ctx.fillStyle='#142738';
  const ticks=low===high?[low]:Array.from({length:5},(_,i)=>low+(high-low)*i/4);
  for(const pos of ticks)ctx.fillText((pos/1e6).toFixed(3),x(pos),1140);
  ctx.fillText(`Chromosome ${chr} position (Mb)`,730,1215);
  ctx.save();ctx.translate(81,660);ctx.rotate(-Math.PI/2);ctx.fillText('−log₁₀(P)',0,0);ctx.restore();
}
function reportGenetics(kind,result,matched,params,source='local'){
  $(kind+'Result').dataset.source=source;
  queueMicrotask(()=>{renderWordChoices();invalidateWord();});
  if(kind==='mr'){
    const {method,beta,se,p,low,high,q,instruments}=result;
    forestMR(result);
    renderMrDiagnostics(result);
    table('mrTable',['Method','SNPs','Beta','SE','95% CI','P','Q'],
      [[method,instruments.length,fmt(beta),fmt(se),`${fmt(low)} to ${fmt(high)}`,fmt(p),instruments.length>1?fmt(q):'–']]);
    geneticResults.mr={
      summary:[['method','instruments','beta','se','ci_low','ci_high','p','Q','matched','min_F'],[method,instruments.length,beta,se,low,high,p,q,matched,params[0]]],
      variants:[['snp','effect_allele','other_allele','beta_exposure','se_exposure','beta_outcome','se_outcome','F'],...instruments.map(r=>[r.snp,r.a,r.b,r.bx,r.sx,r.by,r.sy,r.f])]
    };
  }else{
    plotColoc(result);
    plotRegionalManhattan(result);
    table('colocTable',['Hypothesis','Description','Posterior'],result.posteriors.map((p,i)=>['H'+i,hypotheses[i],fmt(p)]));
    geneticResults.coloc={
      plot:result,
      summary:[['hypothesis','description','posterior','n_snps','p1','p2','p12','prior_sd1','prior_sd2'],...result.posteriors.map((p,i)=>['H'+i,hypotheses[i],p,matched,...params])],
      variants:[['snp','chr','pos','p_trait1','p_trait2','logABF_trait1','logABF_trait2','SNP_PP_H4'],...result.variants.map(r=>[r.snp,r.chr,r.pos,r.px??twoSidedP(r.bx/r.sx),r.py??twoSidedP(r.by/r.sy),r.l1,r.l2,r.shared])]
    };
  }
}
function getColocPriors(){
  const fields=['P1','P2','P12','SD1','SD2'].map(key=>$('coloc'+key));
  if(fields.some(field=>!field.checkValidity()))throw Error(lng('请核对共定位先验参数。','Check the colocalization priors.'));
  return fields.map(field=>field.valueAsNumber);
}
for(const kind of ['mr','coloc']){
  const form=$(kind+'Form'),isMr=kind==='mr';
  form.onsubmit=async event=>{
    event.preventDefault();
    const first=$(kind+'First').files[0],second=$(kind+'Second').files[0];
    const matrix=state.matrix;
    const controls=[...form.elements];
    controls.forEach(control=>control.disabled=true);
    $(kind+'Result').hidden=true;
    for(const panel of $(kind+'Result').querySelectorAll('.file-ready'))clearDownload(panel);
    message(kind+'Status',lng('正在匹配 SNP 并计算…','Matching SNPs and calculating…'));
    try{
      const params=isMr?[Number($('mrF').value)]:getColocPriors();
      if(first.size>20e6||second.size>20e6)throw Error(lng('请上传小于 20 MB 的工具 SNP 或区域汇总表。','Use instrument or regional files smaller than 20 MB.'));
      const [x,y]=await Promise.all([first.text(),second.text()]);
      if(state.matrix!==matrix)return;
      const rows=sharedVariants(summaryTable(x,!isMr),summaryTable(y,!isMr),!isMr);
      const result=isMr?mrEstimate(rows,params[0]):colocEstimate(rows,...params);
      reportGenetics(kind,result,rows.length,params);
      $(kind+'Result').hidden=false;
      if(personalWorkspace)addFlow(isMr?['孟德尔随机化','Mendelian randomization']:['共定位','Colocalization'],rows.length+' shared variants → '+(isMr?result.method:'Coloc'));
      message(kind+'Status',lng(`已匹配 ${rows.length} 个 SNP。`,`Matched ${rows.length} SNPs.`));
    }catch(error){if(state.matrix===matrix)message(kind+'Status',error.message,true);}
    finally{controls.forEach(control=>control.disabled=false);}
  };
  $(kind+'Main').onclick=()=>saveTsv(kind+'Main',geneticResults[kind].summary,kind+'-results.tsv');
  $(kind+'SNP').onclick=()=>saveTsv(kind+'SNP',geneticResults[kind].variants,kind+'-snps.tsv');
  const actions=$('genetics').querySelector(`[data-plot=${kind}Plot]`);
  bindFigureDownloads(actions);
}
