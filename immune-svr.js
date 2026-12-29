'use strict';

const immuneForm=$('immuneAdvanced').querySelector('form');
const svrInputs=document.createElement('div');
svrInputs.innerHTML=`
  <label><span data-zh="自选 LM22（默认使用内置矩阵）" data-en="Optional LM22 override">自选 LM22（默认使用内置矩阵）</span>
  <input id="immuneLm22" type="file" accept=".txt,.tsv"></label>
  <label><span data-zh="表达矩阵尺度" data-en="Expression scale">表达矩阵尺度</span>
  <select id="immuneScale"><option value="">选择 / Select</option><option value="log">log₂(x)</option><option value="log1">log₂(x + 1)</option><option value="linear">线性表达 / Linear expression</option></select></label>`;
immuneForm.querySelector('button').before(svrInputs);
const svrHelp=document.createElement('p');
svrHelp.append(
  'LM22 · Newman et al. (2015) · CRAN ADAPTS · 547 genes × 22 cell types · ',
  Object.assign(document.createElement('a'),{href:'https://cibersortx.stanford.edu/',target:'_blank',rel:'noopener',textContent:'Stanford CIBERSORTx'})
);
svrInputs.append(svrHelp);
function updateImmuneMethod(){
  const svr=$('immuneMethod').value==='svr';
  svrInputs.hidden=!svr;
  $('immuneSpecies').closest('label').hidden=svr;
  $('immuneCoverage').closest('label').hidden=svr;
  $('immuneCoverage').disabled=svr;
  $('immuneScale').required=svr;
}
$('immuneMethod').addEventListener('change',updateImmuneMethod);
updateImmuneMethod();

function personalExpressionScale(method=$('method').value){
  if(state.geoCounts||method!=='limma')return 'linear';
  if(state.tcga||state.geoImport?.converted)return 'log1';
  if(state.bundledGeo||state.geoImport?.kind==='log')return 'log';
  return '';
}
if(personalWorkspace){
  // Source metadata is attached immediately after setData dispatches this event.
  document.addEventListener('workbenchdatachange',()=>queueMicrotask(()=>{
    $('immuneLm22').value='';
    $('immuneScale').value=personalExpressionScale();
  }));
  $('method').addEventListener('change',()=>{$('immuneScale').value=personalExpressionScale();});
}

async function runImmuneSvr(r,planScale=null,draw=true){
  if((state.organism&&!/Homo sapiens/i.test(state.organism))||r.rows.some(row=>/^ENSMUSG/i.test(row.id)))
    throw Error(lng('LM22 用于人类数据。','LM22 requires human data.'));
  const file=planScale?null:$('immuneLm22').files[0];
  const scale=planScale||$('immuneScale').value;
  if(!scale||file?.size>2e6)throw Error(lng('请选择表达尺度。自选矩阵须小于 2 MB。','Select the expression scale. Optional matrices must be at most 2 MB.'));
  const [header,...body]=cells(file?await file.text():await response('LM22.tsv').then(r=>r.text()));
  const names=header?.slice(1).map(name=>name.trim().replace(/^"|"$/g,''));
  if(names?.length!==22||names.some(name=>!name)||new Set(names).size!==22)
    throw Error(lng('LM22 应包含 22 个不同的细胞类型列。','LM22 must contain 22 distinct cell-type columns.'));
  const expression=new Map(state.matrix.rows.map(row=>[row.id,row.values]));
  const genes=new Map();
  for(const row of r.rows){
    const symbol=row.gene?.toUpperCase();
    const values=expression.get(row.id);
    if(!symbol||!values)continue;
    const linear=r.indices.map(i=>scale==='linear'?values[i]:2**values[i]-(scale==='log1'?1:0));
    if(linear.some(x=>!Number.isFinite(x)||x<0))continue;
    if(!genes.has(symbol))genes.set(symbol,{values:linear,n:1});
    else{
      const group=genes.get(symbol);
      linear.forEach((value,i)=>{group.values[i]+=value;});
      group.n++;
    }
  }
  const seen=new Set(),matched=[];
  for(const [label,...values] of body){
    const gene=label.trim().replace(/^"|"$/g,'').toUpperCase();
    const record=genes.get(gene);
    if(!record||seen.has(gene)||values.length!==22||values.some(x=>!x.trim()||!Number.isFinite(Number(x))))continue;
    seen.add(gene);
    matched.push([...values.map(Number),...record.values.map(x=>x/record.n)]);
  }
  if(matched.length<100)throw Error(lng(`仅匹配 ${matched.length} 个 LM22 基因，至少需要 100 个。`,`Only ${matched.length} LM22 genes matched; at least 100 are required.`));
  if(draw)message('immuneAdvancedStatus',lng('正在运行 LM22 ν-SVR…','Running LM22 ν-SVR …'));
  // The key covers every reference and expression value, including row and sample order.
  let saved;
  if(!pythonPlan()&&!file&&globalThis.crypto?.subtle){
    const digest=await crypto.subtle.digest('SHA-256',new TextEncoder().encode(JSON.stringify(matched)));
    const key=Array.from(new Uint8Array(digest),n=>n.toString(16).padStart(2,'0')).join('');
    const cache=await response('lm22-cache.json').then(res=>res.json()).catch(()=>null);
    if(cache?.model==='e1071-lm22-v1'){
      const rows=cache.estimates?.[key];
      if(rows?.length===r.indices.length&&rows.every(row=>row.length===23&&row.every(Number.isFinite)))saved=rows;
    }
  }
  const {immuneSvr}=await analysisEngine();
  if(saved)recordBulkCache('immuneSvr');
  const results=saved??await immuneSvr(matched,22);
  const detailed=[],stats=[];
  for(const [i,name] of names.entries()){
    const scores=results.map(row=>row[i]);
    const reference=avg(scores.slice(0,r.nA)),comparison=avg(scores.slice(r.nA));
    stats.push({name,values:scores,reference,comparison,delta:comparison-reference});
    detailed.push(...scores.map((fraction,j)=>[name,state.samples[r.indices[j]].id,j<r.nA?r.ref:r.test,fraction,results[j][22]]));
  }
  const test=await testParticipantScores(stats,r,true);
  stats.sort((a,b)=>Math.abs(b.delta)-Math.abs(a.delta));
  const figureData={rows:stats,nA:r.nA,reference:r.ref,comparison:r.test,fractions:true,testName:test.method};
  if(draw)drawImmuneScores(figureData);
  const hits=stats.filter(row=>row.q<.05);
  const lead=stats[0];
  const elevated=hits.filter(row=>row.delta>0).length;
  const detailZh=hits.slice(0,3).map(row=>row.name+'（差值 '+fmt(row.delta)+'，BH '+reportP(row.q)+'）').join('、');
  const detailEn=hits.slice(0,3).map(row=>row.name+' (difference '+fmt(row.delta)+', BH '+reportP(row.q)+')').join(', ');
  const estimator=pythonPlan()?'CIBERSORT-style LM22 nu-SVR / scikit-learn':saved?'CIBERSORT-style LM22 nu-SVR / e1071 (exact-input estimates, original package version unrecorded)':'CIBERSORT-style LM22 nu-SVR / e1071';
  return {estimator,test,flow:matched.length+' LM22 genes → 22 cell types',figureData,reference:'cibersort',method:`Relative CIBERSORT-style deconvolution used ${matched.length} shared human LM22 genes. Linear ν-SVR was fitted at ν = 0.25, 0.50 and 0.75. Negative weights were clipped and the normalized fit with minimum RMSE was retained. We used an independent ν-SVR implementation with ${pythonPlan()?'scikit-learn':'e1071'}. Quantile normalization and the original CIBERSORT deconvolution permutation test were omitted. Multiple unambiguous features for the same LM22 marker were averaged on the linear scale. ${test.detail.trim()||"We compared fractions using two-sided Wilcoxon rank-sum tests."} We applied BH correction across all 22 cell types.`,
    scale,signature:file?.name||'Bundled LM22',
    caption:'Between-group differences in mean relative fractions within the LM22 immune compartment.',
    rows:[['cell_type','mean_reference','mean_comparison','fraction_difference','P','BH_adjusted_P',...test.header],...stats.map(row=>[row.name,row.reference,row.comparison,row.delta,row.p,row.q,...test.fields(row)])],
    extra:[['cell_type','sample','group','relative_fraction','fit_RMSE_standardized'],...detailed],
    summary:[`使用 ${matched.length} 个 LM22 基因估计 22 类免疫细胞的相对组成。采用 ${test.method} 检验，${hits.length}/22 类达到 BH < 0.05（${elevated} 类较高、${hits.length-elevated} 类非升高）。差值最大的是 ${lead.name}，${r.ref} 均值 ${fmt(lead.reference)}、${r.test} 均值 ${fmt(lead.comparison)}，BH ${reportP(lead.q)}。${detailZh?'主要显著差异：'+detailZh+'。':'预设阈值下未检出显著差异，可能受统计功效限制。'} 比例的分母为 LM22 估计的免疫细胞组成，不能直接代表绝对细胞丰度。`,`Relative fractions for 22 LM22 cell types were estimated from ${matched.length} shared genes. ${hits.length}/22 passed BH < 0.05 using ${test.method} (${elevated} higher in ${r.test}). The largest difference was ${lead.name}: means ${fmt(lead.reference)} in ${r.ref} and ${fmt(lead.comparison)} in ${r.test}, BH ${reportP(lead.q)}. ${detailEn?'Leading significant differences: '+detailEn+'.':'No differences were detected under the prespecified threshold; power may be limited.'} Fractions sum to one within the estimated LM22 immune compartment.`]};
}


const lm22Legend=testName=>'Vertical boxplots for all 22 LM22 relative fractions in two rows of 11. Mφ denotes macrophages and DCs denote dendritic cells. Boxes span the interquartile range. Whiskers extend to observations within 1.5 interquartile ranges and points indicate more extreme values. Two-sided '+testName+' tests were BH-adjusted across cell types (* P < 0.05, ** P < 0.01, *** P < 0.001).';

function fractionLabel(name){
  const label=name.replace(/[._]+/g,' ').trim();
  const compact=label.replace(/^T cells CD4 memory /i,'CD4 T memory ')
    .replace(/^Macrophages (M[012])$/i,'$1 Mφ')
    .replace(/^Dendritic cells /i,'DCs ')
    .replace(/^T cells regulatory Tregs/i,'Regulatory T (Tregs)')
    .replace(/^T cells follicular helper/i,'Follicular helper T')
    .replace(/^T cells gamma delta/i,'γδ T cells')
    .replace(/^T cells (CD[48])/i,'$1 T cells');
  const lines=[];
  for(const word of compact.split(/\s+/)){
    const last=lines.length-1;
    if(last<0||(last<2&&lines[last].length+word.length>9))lines.push(word);
    else lines[last]+=' '+word;
  }
  return lines;
}

function drawImmuneBox(ctx,group,x,y,color){
  const [q1,median,q3]=scoreQuartiles(group);
  const spread=1.5*(q3-q1);
  const inside=group.filter(value=>value>=q1-spread&&value<=q3+spread);
  const low=y(Math.min(...inside)),high=y(Math.max(...inside));
  ctx.strokeStyle=ctx.fillStyle=color;
  ctx.lineWidth=2.5;
  ctx.beginPath();
  ctx.moveTo(x,low);
  ctx.lineTo(x,high);
  for(const end of [low,high]){
    ctx.moveTo(x-10,end);
    ctx.lineTo(x+10,end);
  }
  ctx.stroke();
  const h=Math.max(2,y(q1)-y(q3));
  ctx.fillRect(x-16,y(q3),32,h);
  if(h>4){
    ctx.fillStyle='white';
    ctx.fillRect(x-15,y(median)-1.5,30,3);
  }
  ctx.fillStyle=color;
  ctx.globalAlpha=.55;
  for(const value of group){
    if(value>=q1-spread&&value<=q3+spread)continue;
    ctx.beginPath();
    ctx.arc(x,y(value),3.6,0,Math.PI*2);
    ctx.fill();
  }
  ctx.globalAlpha=1;
}

function drawAllLm22(rows,nA,reference,comparison,testName){
  const ctx=frame('lm22All','Immune composition across 22 cell types',
    testName+'   ·   '+boxStarRule,state.cleanFigures);
  const colors=[scoreReferenceColor,scoreComparisonColor];
  ctx.font='bold 26px Arial';
  ctx.textAlign='left';
  [reference,comparison].forEach((label,i)=>{
    const start=110+i*652;
    ctx.fillStyle=colors[i];
    ctx.fillRect(start,169,28,21);
    ctx.fillStyle='#19394f';
    ctx.fillText(label+' (n = '+(i?rows[0].values.length-nA:nA)+')',start+42,189,584);
  });

  // Eleven paired boxes per strip keep cell labels legible at manuscript width.
  const left=124,right=1390,pitch=(right-left)/11;
  const peak=Math.max(...rows.map(row=>Math.max(...row.values)));
  const tick=[1,2,5,10,15,20].find(step=>step*5>=peak*100)||20;
  const ticks=Math.max(2,Math.ceil(peak*100/tick));
  for(let strip=0;strip<2;strip++){
    const top=336+strip*606,bottom=top+350;
    const y=v=>bottom-v*100*(bottom-top)/(ticks*tick);
    ctx.textAlign='right';
    ctx.fillStyle='#40566b';
    ctx.font='bold 25px Arial';
    ctx.fillText('BH P',left-12,top-77);
    ctx.font='23px Arial';
    for(let i=0;i<=ticks;i++){
      const level=y(i*tick/100);
      ctx.fillStyle=i?'#dce4ec':'#94adbc';
      ctx.fillRect(left,level,right-left,2);
      ctx.fillStyle='#334d64';
      ctx.fillText(i*tick+'%',left-12,level+8);
    }
    ctx.textAlign='center';
    rows.slice(strip*11,strip*11+11).forEach(({name,values,q},column)=>{
      const x=left+(column+.5)*pitch;
      ctx.fillStyle='#40566b';
      ctx.font='25px Arial';
      ctx.fillText(reportP(q),x,top-77,pitch-10);
      drawBoxComparison(ctx,x,23,y(Math.max(...values))-23,q);
      drawImmuneBox(ctx,values.slice(0,nA),x-22,y,colors[0]);
      drawImmuneBox(ctx,values.slice(nA),x+22,y,colors[1]);
      ctx.fillStyle='#203c53';
      for(const [i,line] of fractionLabel(name).entries()){
        ctx.font='bold 24px Arial';
        const scale=Math.min(1,(pitch-16)/Math.max(ctx.measureText(line).width,1));
        ctx.font='bold '+Math.floor(24*scale)+'px Arial';
        ctx.fillText(line,x,bottom+35+28*i,pitch-16);
      }
    });
  }
}
