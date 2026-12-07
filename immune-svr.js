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
  $('immuneScale').required=svr;
}
$('immuneMethod').addEventListener('change',updateImmuneMethod);
updateImmuneMethod();

async function runImmuneSvr(r){
  if((state.organism&&!/Homo sapiens/i.test(state.organism))||r.rows.some(row=>/^ENSMUSG/i.test(row.id)))
    throw Error(lng('LM22 用于人类数据。','LM22 requires human data.'));
  const file=$('immuneLm22').files[0];
  const scale=$('immuneScale').value;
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
  message('immuneAdvancedStatus',lng('正在用站点内置的 e1071 运行 LM22 ν-SVR…','Running LM22 ν-SVR with bundled e1071…'));
  const {immuneSvr}=await import('./webr-engine.mjs');
  const results=await immuneSvr(matched,22);
  const detailed=[],stats=[];
  for(const [i,name] of names.entries()){
    const scores=results.map(row=>row[i]);
    const reference=avg(scores.slice(0,r.nA)),comparison=avg(scores.slice(r.nA));
    stats.push({name,values:scores,reference,comparison,delta:comparison-reference});
    detailed.push(...scores.map((fraction,j)=>[name,state.samples[r.indices[j]].id,j<r.nA?r.ref:r.test,fraction,results[j][22]]));
  }
  stats.sort((a,b)=>Math.abs(b.delta)-Math.abs(a.delta));
  const figureData={rows:stats,nA:r.nA,reference:r.ref,comparison:r.test,fractions:true};
  drawImmuneScores(figureData);
  return {flow:matched.length+' LM22 genes → 22 cell types',figureData,reference:'cibersort',method:`Relative CIBERSORT-style deconvolution used ${matched.length} shared human LM22 genes. Linear ν-SVR was fitted at ν = 0.25, 0.50 and 0.75. Negative weights were clipped and the normalized fit with minimum RMSE was retained. Quantile normalization and permutation tests were omitted.`,
    caption:'Between-group differences in mean relative fractions within the LM22 immune compartment.',
    rows:[['cell_type','mean_reference','mean_comparison','fraction_difference'],...stats.map(row=>[row.name,row.reference,row.comparison,row.delta])],
    extra:[['cell_type','sample','group','relative_fraction','fit_RMSE_standardized'],...detailed],
    summary:[`使用 ${matched.length} 个 LM22 基因估计 22 类免疫细胞的相对组成。组间均值差最大的细胞类型为 ${stats[0].name}。比例的分母为 LM22 估计的免疫细胞组成。`,`Relative fractions for 22 LM22 cell types were estimated from ${matched.length} shared genes. ${stats[0].name} had the largest mean difference. Fractions sum to one within the estimated LM22 immune compartment.`]};
}
