'use strict';

const optionalStudies={
  tide:['TIDE 免疫逃逸评分','TIDE immune evasion'],
  cmap:['CMap 药物反向匹配','CMap signature reversal'],
  ceRNA:['ceRNA 调控网络','ceRNA regulatory network'],
  consensus:['共识聚类','Consensus clustering'],
  docking:['分子对接','Molecular docking'],
  phenotype:['聚焦表型评分','Focused phenotype score']
};

function optionalPanel(){
  const section=$('rpOptional');
  section.innerHTML='<summary id="optionalTitle"></summary><div class="extra-actions"><button type="button" class="secondary" id="extraAll"></button><button type="button" class="secondary" id="extraNone"></button></div>';
  for(const key of Object.keys(optionalStudies)){
    const row=document.createElement('div');
    row.className='extra-choice';
    row.innerHTML='<label><input type="checkbox" id="use-'+key+'"><span id="label-'+key+'"></span></label><small id="hint-'+key+'"></small>';
    if(key==='tide')row.insertAdjacentHTML('beforeend','<select id="extraCancer" aria-label="TIDE model"><option>Other</option><option>Melanoma</option><option>NSCLC</option></select>');
    if(key==='consensus')row.insertAdjacentHTML('beforeend','<select id="clusterScope" aria-label="Consensus clustering samples"><option value="case"></option><option value="all"></option></select>');
    if(key==='phenotype')row.insertAdjacentHTML('beforeend','<select id="focusedPhenotype" aria-label="Focused Hallmark signature"><option value="HYPOXIA">Hypoxia / 缺氧</option><option value="EPITHELIAL_MESENCHYMAL_TRANSITION">EMT / 上皮间质转化</option><option value="E2F_TARGETS">Proliferation / 增殖</option></select>');
    if(key==='docking')row.insertAdjacentHTML('beforeend',[
      '<div id="dockAuto"><label><span id="pairCountLabel"></span><select id="dockPairs"><option>1</option><option>2</option><option>3</option></select></label>',
      '<label><span id="targetFilterLabel"></span><input id="targetFilter" maxlength="35"></label>',
      '<label><span id="ligandFilterLabel"></span><input id="ligandFilter" maxlength="95"></label>',
      '<label><input id="dockFull" type="checkbox"><span id="fullLabel"></span></label></div>',
      '<details id="dockInput" ><summary id="dockLabel"></summary><p id="dockFormat"></p>',
      '<label>Vina PDBQT / TSV<input id="dockFile" type="file" accept=".pdbqt,.tsv,.txt"></label>',
      '<label><span id="drugLabel"></span><input id="dockDrug" maxlength="80" placeholder="Dinaciclib"></label>',
      '<label><span id="targetLabel"></span><input id="dockTarget" maxlength="35" placeholder="CDK1"></label>',
      '<label><span id="pdbLabel"></span><input id="dockSource" maxlength="90" placeholder="PDB 6GU6"></label>',
      '<a id="dockTemplate" href="docking-template.tsv" download></a></details>'].join(''));
    section.append(row);
  }
  for(const [id,value] of [['extraAll',true],['extraNone',false]])$(id).onclick=()=>{
    for(const key of Object.keys(optionalStudies))if(!$('use-'+key).disabled)$('use-'+key).checked=value;
    section.dispatchEvent(new Event('change',{bubbles:true}));
  };
  $('dockFile').onchange=()=>{if($('dockFile').files.length)$('use-docking').checked=true;};
}

function resetOptions(){
  for(const key of Object.keys(optionalStudies))$('use-'+key).checked=false;
  for(const field of ['dockFile','dockDrug','dockTarget','dockSource','targetFilter','ligandFilter'])$(field).value='';
  $('extraCancer').value=/SKCM|melanoma|GSE15605/i.test(state.source+' '+state.geoTitle)?'Melanoma':
    /TCGA-LUAD|TCGA-LUSC|NSCLC/i.test(state.source+' '+state.geoTitle)?'NSCLC':'Other';
  $('clusterScope').value='case';
  $('focusedPhenotype').value='HYPOXIA';
  $('dockFull').checked=false;
  $('dockPairs').value='1';
}

function getOptions(){
  return {
    ...Object.fromEntries(Object.keys(optionalStudies).map(k=>[k,$('use-'+k).checked])),
    signature:$('focusedPhenotype').value,cancer:$('extraCancer').value,clusterScope:$('clusterScope').value,
    pairLimit:Number($('dockPairs').value),dockFull:$('dockFull').checked,
    targetFilter:$('targetFilter').value.trim().toUpperCase(),ligandFilter:$('ligandFilter').value.trim().toUpperCase(),
    dockTarget:$('dockTarget').value.trim().toUpperCase(),dockDrug:$('dockDrug').value.trim(),dockSource:$('dockSource').value.trim()
  };
}
function showOptions(profile){
  const opts=profile.extras;
  const n=opts.clusterScope==='case'?profile.comparisonN:profile.comparisonN+profile.referenceN;
  const file=$('dockFile').files[0];
  const count=Object.keys(optionalStudies).filter(k=>opts[k]).length;
  $('optionalTitle').textContent=lng('可选分析','Optional analyses')+' · '+count+'/'+Object.keys(optionalStudies).length;
  $('extraAll').textContent=lng('全选','Select all');
  $('extraNone').textContent=lng('清空选择','Clear selection');
  for(const [key,name] of Object.entries(optionalStudies))$('label-'+key).textContent=lng(...name);
  $('clusterScope').options[0].textContent=lng('仅比较组','Comparison group only');
  $('clusterScope').options[1].textContent=lng('两组全部样本','All samples');
  $('clusterScope').hidden=!opts.consensus;
  $('focusedPhenotype').hidden=!opts.phenotype;
  $('extraCancer').hidden=!opts.tide;
  $('dockAuto').hidden=!opts.docking||!!file;
  $('pairCountLabel').textContent=lng('最多对接几种靶蛋白（每种一个配体）','Maximum targets, one ligand each');
  $('targetFilterLabel').textContent=lng('指定本次 Hub（留空自动匹配）','Restrict to a selected hub (optional)');
  $('ligandFilterLabel').textContent=lng('指定 DGIdb 药名（留空自动匹配）','Exact DGIdb drug name (optional)');
  $('fullLabel').textContent=lng('标准搜索预算（耗时较长）','Standard search budget (slower)');
  $('dockInput').hidden=!opts.docking;
  $('dockLabel').textContent=lng('导入自己的对接结果','Import your docking results');
  $('drugLabel').textContent=lng('配体名称（PDBQT）','Ligand (PDBQT)');
  $('targetLabel').textContent=lng('靶基因（PDBQT）','Target gene (PDBQT)');
  $('pdbLabel').textContent=lng('结构来源（PDBQT）','Structure source (PDBQT)');
  $('dockFormat').textContent=lng('上传文件后优先使用你的结果。PDBQT 须含 VINA RESULT 并填写下列三项。','Uploads override automatic docking. For PDBQT, include VINA RESULT lines and specify all three fields.');
  $('dockTemplate').textContent=lng('下载 TSV 表头模板','Download TSV header');
  const help=(key,condition,text)=>{
    const hint=$('hint-'+key);
    hint.textContent=text;
    hint.classList.toggle('needs-input',!condition);
  };
  const tumor=profile.tumor&&profile.comparisonN>=5;
  help('tide',tumor,tumor?
    lng('仅计算比较组肿瘤样本，按免疫检查点治疗前模型评分。请核对癌种，其他癌种选 Other。','Pretreatment model for comparison tumors. Check the cancer type or use Other.'):
    lng('请在「表达尺度与可选补充」确认比较组为肿瘤组织，至少 5 例，并保留 CD8A、CD8B、GZMA、GZMB、PRF1。','Confirm ≥5 comparison tumors and all five CTL markers (CD8A/B, GZMA/B, PRF1).'));
  help('cmap',true,lng('从上调、下调基因分别取前 N 名，与 LINCS 共识签名匹配。','Compare top up- and downregulated genes with LINCS consensus signatures.'));
  help('ceRNA',true,lng('用本次 Hub 和公共互作库构建预测网络。验证需同批样本的 miRNA 与 lncRNA 表达。','Predict from hubs and interaction databases. Validation requires matched miRNA and lncRNA expression.'));
  help('consensus',n>=15,n<15?lng('当前 '+n+' 例，至少需 15 例。可切换到两组全部样本。','Only '+n+' samples. Requires ≥15. Try all samples.'):
    lng(n+' 例 · 仅用高变基因聚类，组别用于结果对照。',n+' samples · variable genes only. Group labels annotate the result.'));
  help('phenotype',true,lng('预设 Hallmark 缺氧、EMT 或 E2F 增殖评分。','Prespecified Hallmark hypoxia, EMT or E2F proliferation score.'));
  const ready=file&&(!/\.pdbqt$/i.test(file.name)||opts.dockTarget&&opts.dockDrug&&opts.dockSource);
  help('docking',!file||ready,file?(ready?lng('核对上传文件与本次 Hub。','Match uploaded results to this run.'):lng('请补全配体、靶基因和结构来源。','Supply ligand, target and receptor source.')):
    lng('自动匹配 Hub 与 DGIdb 小分子，优先使用已收录的结构。按需向 PDBe、PDB 和 PubChem 查询蛋白编号或药名，在浏览器去水并运行 Vina（exhaustiveness 8），重对接共晶配体检查 RMSD。需有共晶口袋和 3D 配体。','Match hubs to DGIdb molecules. Prefer archived structures, otherwise request IDs or names from PDBe, PDB and PubChem. Remove waters and run Vina (exhaustiveness 8) and native ligand redocking locally. Requires a co-crystal pocket and a 3D conformer.'));

}

function extraFigure(title,subtitle){
  const {canvas,ctx}=planCanvas(title,subtitle);
  ctx.lineJoin='round';
  ctx.textAlign='center';
  return {canvas,ctx};
}

async function tideScores(r,genes,profile,outputs){
  const model=JSON.parse(await response('tide-reference.json.gz').then(unzip));
  const map=new Map();
  const vectors=planExpression(r,r.indices.slice(r.nA),genes.map(x=>x.gene).filter(g=>Object.hasOwn(model.symbols,g)));
  for(const {name,values} of vectors){
    if(!values.every(Number.isFinite))continue;
    const id=model.symbols[name];
    if(!map.has(id))map.set(id,[]);
    const ctr=avg(values);
    map.get(id).push(values.map(v=>v-ctr));
  }
  const ctl=[925,926,3001,3002,5551];
  const missing=['CD8A','CD8B','GZMA','GZMB','PRF1'].filter((_,j)=>!map.has(ctl[j]));
  if(missing.length)throw Error(lng('TIDE 缺少必需标记基因 ','TIDE requires ')+missing.join(', '));
  const expr=new Map([...map].map(([id,rows])=>[id,rows.length===1?rows[0]:rows[0].map((_,j)=>avg(rows.map(v=>v[j])))]));
  const cancer=profile.extras.cancer;
  const scale=model.scales[cancer==='NSCLC'?'NSCLC':'Other'];
  const terms=['Dysfunction','Exclusion'].map(label=>{
    const ids=[...expr.keys()].filter(id=>Number.isFinite(model.weights[id]?.[label]));
    if(ids.length<1000)throw Error(lng('TIDE 基因覆盖不足，请使用完整人类表达矩阵。','Insufficient TIDE gene coverage. Supply the complete human matrix.'));
    return {weights:ids.map(id=>model.weights[id][label]),values:ids.map(id=>expr.get(id))};
  });
  const samples=r.indices.slice(r.nA).map((id,j)=>{
    const high=ctl.every(g=>expr.get(g)[j]>0);
    const [d,e]=terms.map(({weights,values},i)=>pearson(values.map(row=>row[j]),weights)/scale[i]);
    if(!Number.isFinite(d)||!Number.isFinite(e))throw Error(lng('TIDE 相关系数无法计算，请检查恒定表达样本。','Check for constant samples in TIDE.'));
    return {name:state.samples[id].id,high,d,e,value:high?d:e};
  }).sort((a,b)=>a.value-b.value);
  const threshold=outputs.cuts.tideCut;
  outputs.tsv('TIDE-scores',[['sample','CTL_high','dysfunction','exclusion','TIDE','below_cutoff'],...samples.map(x=>[x.name,x.high,x.d,x.e,x.value,x.value<threshold])]);
  const {canvas,ctx}=extraFigure('Tumor immune evasion','TIDE   ·   '+cancer+'   ·   '+samples.length+' tumors ranked by score');
  const max=Math.max(.1,Math.abs(threshold),...samples.map(x=>Math.abs(x.value)))*1.08;
  const y=v=>697-470*v/max,dx=1090/samples.length;
  ctx.font='25px Arial';
  for(let i=-2;i<=2;i++){
    const v=max*i/2;
    ctx.fillStyle=i?'#e1e9ee':'#7893aa';ctx.fillRect(196,y(v),1090,2);
    ctx.fillStyle='#31465c';ctx.fillText(v.toFixed(2),135,y(v)+8);
  }
  samples.forEach(({value,high},i)=>{
    ctx.fillStyle=high?'#a8486d':'#147e89';
    ctx.fillRect(196+i*dx,Math.min(y(value),y(0)),Math.max(.7,dx*.9),Math.abs(y(value)-y(0)));
  });
  ctx.strokeStyle='#29384e';ctx.setLineDash([12,8]);ctx.lineWidth=3;
  ctx.beginPath();ctx.moveTo(196,y(threshold));ctx.lineTo(1286,y(threshold));ctx.stroke();ctx.setLineDash([]);
  ctx.font='28px Arial';ctx.fillStyle='#31465c';ctx.fillText('Samples in ascending order',741,1230);
  ctx.save();ctx.translate(48,697);ctx.rotate(-Math.PI/2);ctx.fillText('TIDE score',0,0);ctx.restore();
  for(const [x,color,label] of [[342,'#a8486d','CTL high'],[714,'#147e89','Other tumors'],[1090,'#29384e','Cutoff = '+threshold]]){
    ctx.fillStyle=color;ctx.fillRect(x-132,1300,24,24);ctx.fillText(label,x+14,1323);
  }
  await outputs.figure(canvas,'TIDE','Tumor TIDE scores colored by the cytotoxic T lymphocyte (CTL) marker rule. The dashed line is the specified cutoff.');
  const below=samples.filter(x=>x.value<threshold).length;
  const summary=below+' of '+samples.length+' tumors had a predicted immune escape score below '+threshold+' (median TIDE '+cohortMedian(samples.map(x=>x.value)).toFixed(3)+').';
  outputs.notes.push({supplement:true,label:'Predicted immune escape',references:['tide'],methods:'Using TIDEpy reference coefficients ('+cancer+' setting), we centered log-scale expression across comparison tumors by gene. We correlated tumor profiles with the dysfunction and exclusion signatures over '+terms[0].values.length+' and '+terms[1].values.length+' matched genes, respectively, and divided by reference standard deviations. For the untreated setting, tumors with positive centered CD8A, CD8B, GZMA, GZMB and PRF1 used the dysfunction score. Other tumors used exclusion.',
    results:summary+' The CTL-high rule applied to '+samples.filter(x=>x.high).length+' tumors.',
    discussion:'TIDE summarizes predicted immune escape scores. These exploratory scores require independent assessment in the selected tumor type.'});
  return {summary,brief:below+' / '+samples.length+' below score '+threshold};
}
function cohortMedian(values){
  const sorted=[...values].sort((a,b)=>a-b);
  return (sorted[Math.floor((sorted.length-1)/2)]+sorted[Math.floor(sorted.length/2)])/2;
}

async function cmapReversal(genes,outputs){
  const res=await response('lincs.bin.gz');
  const buf=await new Response(res.body.pipeThrough(new DecompressionStream('gzip'))).arrayBuffer();
  const bytes=new Uint8Array(buf),view=new DataView(buf);
  const boundary=bytes.indexOf(10),end=bytes.indexOf(10,boundary+1);
  const decode=(a,b)=>new TextDecoder().decode(bytes.subarray(a,b)).split('\t');
  const symbols=decode(0,boundary),names=decode(boundary+1,end);
  let offset=end+1;
  const word=()=>{
    const v=view.getUint16(offset,true);
    offset+=2;
    return v;
  };
  const lookup=new Map(symbols.map((g,i)=>[g,i]));
  const measured=genes.filter(row=>lookup.has(row.gene));
  const signature=new Int8Array(symbols.length).fill(2);
  for(const row of measured)signature[lookup.get(row.gene)]=0;
  const {cmapN,cmapQ}=outputs.cuts;
  const [up,dn]=['up','down'].map(direction=>{
    const top=measured.filter(row=>row.call===direction)
      .sort((a,b)=>a.q-b.q||a.p-b.p||a.gene.localeCompare(b.gene)).slice(0,cmapN);
    for(const row of top)signature[lookup.get(row.gene)]=direction==='up'?1:-1;
    return top;
  });
  outputs.tsv('CMap-query',[['gene','direction','log2FC','FDR'],...up.concat(dn).map(x=>[x.gene,x.call,x.fc,x.q])]);
  if(Math.min(up.length,dn.length)<5)throw Error(lng('LINCS 共有上调 '+up.length+' 个、下调 '+dn.length+' 个基因。每个方向至少需 5 个。',
    'Only '+up.length+' up and '+dn.length+' down genes mapped to LINCS. Each direction requires at least five.'));
  const test=upperOverlapTest(measured.length);
  const rows=[];
  for(const [index,drug] of names.entries()){
    if(outputs.progress&&index%100===0){outputs.progress(lng('正在匹配 LINCS 药物 ','Matching LINCS compounds ')+index+' / '+names.length);await new Promise(resolve=>setTimeout(resolve,0));}
    const a=word(),b=word();
    let induced=0,repressed=0,reverseUp=0,reverseDown=0,same=0;
    for(let i=0;i<a+b;i++){
      const call=signature[word()];
      if(call===2)continue;
      if(i<a){
        induced++;
        if(call===-1)reverseDown++;
        if(call===1)same++;
      }else{
        repressed++;
        if(call===1)reverseUp++;
        if(call===-1)same++;
      }
    }
    if(!induced||!repressed)continue;
    const value=(same-reverseUp-reverseDown)/Math.sqrt((up.length+dn.length)*(induced+repressed));
    const pUp=test(repressed,up.length,reverseUp),pDown=test(induced,dn.length,reverseDown);
    rows.push({drug,value,induced,repressed,reverseUp,reverseDown,same,pUp,pDown,p:Math.max(pUp,pDown)});
  }
  if(!rows.length||offset!==buf.byteLength)throw Error('Check LINCS data coverage or reload the signature library.');
  advAdjust(rows);
  rows.sort((a,b)=>a.value-b.value||a.q-b.q||a.drug.localeCompare(b.drug));
  const hit=x=>x.q<cmapQ&&x.value<0;
  outputs.tsv('CMap-LINCS',[['drug','signed_cosine','measured_drug_up','measured_drug_down','reversed_query_up','reversed_query_down','concordant','p_up','p_down','joint_p','BH','hit','cell_line'],
    ...rows.map(x=>[x.drug,x.value,x.induced,x.repressed,x.reverseUp,x.reverseDown,x.same,x.pUp,x.pDown,x.p,x.q,hit(x),'consensus'])]);
  if(!outputs.planStars||rows.some(hit)){
  const chart=effectPlot('CMap signature reversal','LINCS L1000   ·   '+up.length+' up / '+dn.length+' down   ·   '+rows.length.toLocaleString('en-US')+' compounds',
    (outputs.planStars?rows.filter(hit):rows).slice(0,14).map(x=>({label:x.drug,value:x.value,pass:hit(x)})),'Signed cosine similarity');
  await outputs.figure(chart,'CMap','Compounds ranked by increasing signed cosine similarity. Negative values indicate opposing changes. Asterisks mark negative scores with joint BH < '+cmapQ+'.');
  }
  const summary=rows.filter(hit).length+' of '+rows.length+' compounds passed the CMap reversal test. The lowest score was '+rows[0].value.toFixed(3)+' for '+rows[0].drug+' (BH '+reportP(rows[0].q)+').';
  outputs.notes.push({supplement:!rows.some(hit),label:'LINCS signature reversal',references:['cmap','harmonizome'],methods:'For local Connectivity Map (CMap) signature reversal, we used '+measured.length+' measured genes shared with the Harmonizome LINCS L1000 chemical perturbation consensus collection. We ranked each DEG direction by adjusted P and then nominal P, retaining up to '+cmapN+' per direction. Signed cosine compared ternary profiles. The larger one-sided hypergeometric P value from the two opposing overlaps was BH-adjusted across compounds. We required a negative score and BH < '+cmapQ+'.',
    results:summary+(rows.some(hit)?'':' No reversal was detected under the prespecified criteria. Power and reference coverage may be limited.'),discussion:'These exploratory local Harmonizome LINCS consensus matches combine cellular contexts. Their signed cosine differs from the CLUE tau statistic. A reversal suggests a hypothesis for testing in the relevant tissue.'});
  return {summary,brief:rows.filter(hit).length+' / '+size(rows.length)+' reversals'};
}

function ceNetworkFigure(links){
  const {canvas,ctx}=extraFigure('Candidate ceRNA interactions','Computationally predicted   ·   '+links.length+' triplets   ·   hypothesis-generating');
  const paths=[];
  const queues=[...new Set(links.map(x=>x.hub))].map(hub=>links.filter(x=>x.hub===hub));
  for(let i=0;paths.length<Math.min(links.length,12);i++){
    for(const queue of queues)if(queue[i]&&paths.length<12)paths.push(queue[i]);
  }
  const axes=[['lnc','lncRNA','#147d80'],['mir','miRNA','#815597'],['hub','Hub mRNA','#25558e']];
  const positions=axes.map(([key,title,color],i)=>{
    const x=260+i*460,labels=[...new Set(paths.map(x=>x[key]))];
    ctx.fillStyle=color;ctx.font='bold 31px Arial';ctx.fillText(title,x,212);
    const gap=Math.min(172,1050/labels.length);
    return new Map(labels.map((label,j)=>[label,{x,y:755+(j-(labels.length-1)/2)*gap,color}]));
  });
  const drawn=new Set();
  for(const path of paths){
    for(let i=0;i<2;i++){
      const a=positions[i].get(path[axes[i][0]]),b=positions[i+1].get(path[axes[i+1][0]]);
      const edge=[i,a.y,b.y].join('/');
      if(drawn.has(edge))continue;
      drawn.add(edge);
      ctx.strokeStyle='#9eafbf';ctx.lineWidth=4;
      ctx.beginPath();ctx.moveTo(a.x+161,a.y);
      ctx.bezierCurveTo(a.x+240,a.y,b.x-240,b.y,b.x-161,b.y);ctx.stroke();
    }
  }
  for(const column of positions)for(const [label,{x,y,color}] of column){
    ctx.fillStyle=color;ctx.beginPath();ctx.roundRect(x-165,y-31,330,62,15);ctx.fill();
    ctx.fillStyle='#ffffff';ctx.font='bold 26px Arial';ctx.fillText(label,x,y+9,300);
  }
  ctx.fillStyle='#415971';ctx.font='25px Arial';ctx.fillText(paths.length+' representative paths shown   ·   full evidence in ceRNA-triplets.tsv',720,1370);
  return canvas;
}

async function ceRnaPrediction(genes,hubs,outputs){
  const refs=JSON.parse(await response('cerna-edges.json.gz').then(unzip));
  const min=outputs.cuts.ceSources;
  const measured=new Set(genes.map(row=>row.gene));
  const byMir=new Map();
  for(const [lnc,rows] of Object.entries(refs.lncTargets))for(const [mir,sources] of rows){
    if(sources.split(',').length<min)continue;
    if(!byMir.has(mir))byMir.set(mir,[]);
    byMir.get(mir).push({lnc,sources});
  }
  const links=[];
  for(const hub of hubs)for(const [mir,evidence] of refs.pcTargets[hub]||[]){
    if(evidence.split(',').length<min)continue;
    for(const {lnc,sources} of byMir.get(mir)||[])links.push({hub,mir,lnc,evidence,sources});
  }
  links.sort((a,b)=>(b.sources+b.evidence).split(',').length-(a.sources+a.evidence).split(',').length||
    Number(measured.has(b.lnc))-Number(measured.has(a.lnc))||a.lnc.localeCompare(b.lnc));
  outputs.tsv('ceRNA-triplets',[['hub','miRNA','lncRNA','hub_sources','lncRNA_sources','lncRNA_measured','interpretation'],
    ...links.map(x=>[x.hub,x.mir,x.lnc,x.evidence,x.sources,measured.has(x.lnc),'computationally predicted / hypothesis-generating'])]);
  if(links.length)await outputs.figure(ceNetworkFigure(links),'ceRNA','Candidate lncRNA–miRNA–Hub paths. Edges indicate shared database annotations. Up to 12 paths are displayed across hubs.');
  const summary=links.length+' predicted ceRNA triplets linked '+new Set(links.map(x=>x.hub)).size+' of '+hubs.length+' hubs to '+new Set(links.map(x=>x.mir)).size+' miRNAs and '+new Set(links.map(x=>x.lnc)).size+' lncRNAs.';
  outputs.notes.push({supplement:true,label:'Predicted ceRNA links',references:['cerna'],methods:'We used GDCRNATools annotations to join mRNAs (miRTarBase, starBase, miRcode) and lncRNAs (miRcode, starBase, spongeScan) via a shared miRNA. Each edge required at least '+min+' database annotations.',
    results:summary+(links.length?' One example was '+links[0].lnc+' / '+links[0].mir+' / '+links[0].hub+'.':' No triplets were detected under the prespecified criteria. Database coverage may be limited.')+' Matching lncRNA measurements were available for '+links.filter(x=>measured.has(x.lnc)).length+' paths.',
    discussion:'The ceRNA paths are computationally predicted / hypothesis-generating. Annotation overlap alone cannot demonstrate competition. Matched miRNA and lncRNA measurements and experimental validation would be needed.'});
  return {summary,brief:links.length+' predicted triplets',status:links.length?'completed':'empty'};
}


function consensusHeatmap(matrix,order,groups,k){
  const n=order.length;
  const {canvas,ctx}=extraFigure('Consensus matrix',n+' samples   ·   k = '+k+'   ·   hierarchical order');
  const colors=['#267f85','#cb6b45','#7858a6','#a14573','#4470ae','#719947','#af880b','#5b6282'];
  const ramp=Array.from({length:101},(_,i)=>'rgb('+[246-2.21*i,249-1.74*i,252-1.32*i].map(Math.round).join(',')+')');
  const start=216,span=1040;
  const cell=i=>start+Math.floor(span*i/n);
  for(let i=0;i<n;i++){
    const a=order[i],x=cell(i),w=cell(i+1)-x;
    ctx.fillStyle=colors[groups[a]-1];
    ctx.fillRect(x,177,w,30);ctx.fillRect(177,x,30,w);
    for(let j=0;j<n;j++){
      ctx.fillStyle=ramp[Math.round(matrix[a][order[j]]*100)];
      ctx.fillRect(x,cell(j),w,cell(j+1)-cell(j));
    }
  }
  ctx.font='25px Arial';
  for(let i=0;i<k;i++){
    const x=720+(i-(k-1)/2)*145;
    ctx.fillStyle=colors[i];ctx.fillRect(x-49,1286,24,24);
    ctx.fillStyle='#213950';ctx.fillText('C'+(i+1),x+14,1307);
  }
  for(let i=0;i<=100;i++){ctx.fillStyle=ramp[i];ctx.fillRect(696+4*i,1354,4,22);}
  ctx.fillStyle='#213950';ctx.fillText('Co-clustering frequency',430,1375);
  ctx.fillText('0',670,1375);ctx.fillText('1',1125,1375);
  return canvas;
}

function clusterMetrics(metrics,k){
  const {canvas,ctx}=extraFigure('Cluster stability','Selected k = '+k+'   ·   higher silhouette and lower PAC favor stable partitions');
  const x=i=>metrics.length===1?720:212+i*1050/(metrics.length-1);
  const low=Math.min(-.2,...metrics.map(x=>Number.isFinite(x[1])?Math.floor(x[1]*5)/5:0));
  const y=v=>1250-960*(v-low)/(1-low);
  ctx.font='26px Arial';
  for(let i=low*5;i<=5;i++){
    ctx.fillStyle=i?'#dce6ef':'#8fa2b2';ctx.fillRect(180,y(i/5),1120,2);
    ctx.fillStyle='#213950';ctx.fillText((i/5).toFixed(1),122,y(i/5)+9);
  }
  const picked=metrics.findIndex(row=>row[0]===k);
  ctx.fillStyle='#587f9930';ctx.fillRect(x(picked)-31,240,62,1010);
  metrics.forEach(([key],i)=>{ctx.fillStyle='#213950';ctx.fillText(key,x(i),1294);});
  ctx.fillText('Number of clusters (k)',730,1365);
  for(const [col,color,label,legend] of [[1,'#13767b','Mean silhouette',465],[2,'#aa4b6a','PAC (0.1–0.9)',1000]]){
    ctx.fillStyle=ctx.strokeStyle=color;ctx.lineWidth=5;ctx.fillText(label,legend,202);
    ctx.beginPath();
    metrics.forEach((row,i)=>{
      if(!Number.isFinite(row[col]))return;
      if(Number.isFinite(metrics[i-1]?.[col]))ctx.lineTo(x(i),y(row[col]));
      else ctx.moveTo(x(i),y(row[col]));
    });
    ctx.stroke();
    metrics.forEach((row,i)=>{
      if(!Number.isFinite(row[col]))return;
      ctx.beginPath();ctx.arc(x(i),y(row[col]),11,0,Math.PI*2);ctx.fill();
    });
  }
  return canvas;
}

async function clusterSamples(r,indices,outputs){
  const {clusterGenes,clusterReps,clusterK}=outputs.cuts;
  const totals=r.method==='limma'?null:sampleTotals(indices);
  const symbols=new Map(r.rows.map(x=>[x.id,x.gene]));
  const unique=new Map();
  // Choose representative probes by variance in the clustering subset alone.
  for(const row of state.matrix.rows){
    const symbol=symbols.get(row.id);
    if(!symbol)continue;
    const values=normalizedValues(row.values,indices,totals);
    if(!values.every(Number.isFinite))continue;
    const mean=avg(values);
    const variance=avg(values.map(x=>(x-mean)**2));
    if(variance>1e-10&&variance>(unique.get(symbol)?.variance||0))unique.set(symbol,{symbol,variance,values});
  }
  const features=[...unique.values()].sort((a,b)=>b.variance-a.variance||a.symbol.localeCompare(b.symbol)).slice(0,clusterGenes);
  if(features.length<5)throw Error(lng('至少需要 5 个有表达变异的已注释基因。','At least five variable annotated genes are required.'));
  const samples=indices.map(i=>state.samples[i]);
  const ids=samples.map(x=>x.id);
  const {planConsensus}=await analysisEngine();
  const input=asTsv([['gene',...ids.map((_,i)=>'S'+i)],...features.map(x=>[x.symbol,...x.values])]);
  const [clusters,stats,spread,consensus,ordering]=await planConsensus(input,clusterReps,clusterK);
  const order=ordering.trim().split(/\s+/).map(x=>Number(x)-1);
  const groups=cells(clusters).slice(1).map(row=>Number(row[1]));
  const matrix=cells(consensus).map(row=>row.map(Number));
  const metrics=cells(stats).slice(1).map(([k,s,pac,selected])=>[Number(k),Number(s),Number(pac),selected==='TRUE']);
  const [k,s,pac]=metrics.find(x=>x[3]);
  const sizes=Array.from({length:k},(_,i)=>groups.filter(g=>g===i+1).length);
  outputs.tsv('CCP-samples',[['sample','group','cluster','heatmap_position'],...samples.map((sample,i)=>[sample.id,sample.group,groups[i],order.indexOf(i)+1])]);
  outputs.tsv('CCP-matrix',[['sample',...ids],...matrix.map((row,i)=>[ids[i],...row])]);
  outputs.tsv('CCP-metrics',cells(stats));
  outputs.tsv('CCP-features',cells(spread));
  await outputs.figure(consensusHeatmap(matrix,order,groups,k),'CCP','Rows and columns are samples in dendrogram order. Color bars denote exploratory subtypes. Darker matrix cells indicate more frequent co-clustering.');
  await outputs.figure(clusterMetrics(metrics,k),'CCP-metrics','Mean silhouette on consensus distances and proportion of ambiguous clustering (PAC). Shading indicates the chosen k. Silhouette was omitted for partitions with fewer than three members per cluster.');
  const summary='Consensus clustering of '+ids.length+' samples identified '+k+' clusters (n = '+sizes.join(', ')+'). Mean silhouette was '+s.toFixed(3)+' and PAC was '+pac.toFixed(3)+'.';
  outputs.notes.push({supplement:true,label:'Exploratory consensus clustering',references:['consensus'],methods:'ConsensusClusterPlus clustered '+(indices.length===r.indices.length?'both groups':r.test+' samples')+' on the '+features.length+' most variable annotated genes (highest-variance feature per symbol within the clustering subset) after row standardization (Ward.D2, Euclidean distance, seed 2026). Each of '+clusterReps+' iterations sampled 80% of individuals and all selected genes. Among k = 2 to '+metrics.at(-1)[0]+' with at least three members per cluster, we maximized mean silhouette on consensus distances and broke ties by lower PAC (0.1–0.9).',
    results:summary+' The fraction of ambiguous sample pairs was '+(pac*100).toFixed(1)+'%.'+(pac>.2?' This exceeded the descriptive 20% ambiguity flag.':''),discussion:'These within-cohort clusters may reflect batch effects or differences in cell composition. Their reproducibility requires testing in an independent cohort.'});
  return {summary,brief:k+' clusters, PAC '+pac.toFixed(3)};
}

function parseVinaPoses(text,opts){
  if(!opts.dockDrug||!opts.dockTarget||!opts.dockSource)throw Error(lng('请填写配体名称、靶基因和受体结构来源。','Supply a ligand, target and receptor source.'));
  const matches=[...text.matchAll(/^REMARK\s+VINA RESULT:\s+([+-]?\d+(?:\.\d+)?)\s+/gm)];
  if(!matches.length)throw Error(lng('请上传含 REMARK VINA RESULT 的 Vina 输出 PDBQT。','Use a Vina output PDBQT containing REMARK VINA RESULT.'));
  return matches.map((m,i)=>({target:opts.dockTarget,drug:opts.dockDrug,structure:opts.dockSource,method:'AutoDock Vina',pose:i+1,energy:Number(m[1])}));
}

function parseDockTable(text){
  const rows=cells(text.replace(/^\uFEFF/,''));
  const keys=rows.shift().map(x=>x.trim().toLowerCase());
  const required=['drug','target','energy','method'];
  if(!rows.length||!required.every(k=>keys.includes(k)))throw Error(lng('请按模板填写 drug、target、energy 和 method。','Use drug, target, energy and method columns.'));
  return rows.map((row,i)=>{
    const get=k=>row[keys.indexOf(k)]?.trim()||'';
    const energy=Number(get('energy'));
    if(required.some(k=>!get(k))||!Number.isFinite(energy))throw Error(lng('请检查对接表第 '+(i+2)+' 行的必填项与能量值。','Invalid docking result at row '+(i+2)+'.'));
    return {drug:get('drug'),target:get('target').toUpperCase(),structure:get('structure'),method:get('method'),pose:get('pose'),energy};
  });
}

async function dockingEvidence(hubs,profile,file,outputs){
  let rows,simulation;
  if(file){
    if(file.size>20e6)throw Error(lng('对接结果限 20 MB，请拆分后重试。','Docking upload exceeds 20 MB. Split the file first.'));
    const text=await file.text();
    rows=/\.pdbqt$/i.test(file.name)?parseVinaPoses(text,profile.extras):parseDockTable(text);
  }else{
    simulation=await autoDock(hubs,profile.extras,outputs);
    if(simulation.empty){
      outputs.notes.push({supplement:true,label:'Exploratory molecular docking eligibility',references:['dgidb'],methods:'DGIdb records were screened for small-molecule interaction types consistent with direct target engagement.',results:simulation.description,discussion:'No eligible pair was identified under this rule; this does not establish that the targets lack ligands.'});
      return {status:'empty',summary:simulation.description};
    }
    rows=simulation.rows;
  }
  const hits=rows.filter(x=>hubs.includes(x.target)).sort((a,b)=>a.energy-b.energy);
  if(!hits.length)throw Error(lng('对接靶点须匹配本次 Hub 中的基因。','No docking targets match this run. Expected ')+hubs.join(', '));
  const cut=outputs.cuts.dockCut;
  outputs.tsv('docking-scores',[['target','ligand','score_kcal_mol','method','structure','pose','below_or_equal','source'],
    ...hits.map(x=>[x.target,x.drug,x.energy,x.method,x.structure,x.pose,x.energy<=cut,file?'user':'browser Vina 1.2.7'])]);
  const chart=effectPlot('Molecular docking scores',file?'User-supplied results   ·   matched targets only':'AutoDock Vina 1.2.7   ·   selected Hub–DGIdb pairs',
    (simulation&&simulation.charts.length>1?hits.filter(x=>x.pose<=4):hits).slice(0,14).map(x=>({label:x.target+' / '+x.drug+(x.pose?' · '+x.pose:''),value:x.energy,highlight:x.energy<=cut})),'Docking score (kcal/mol)');
  await outputs.figure(chart,'Docking','Exploratory docking scores for retained targets. Color highlights scores ≤ '+cut+' kcal/mol, a descriptive guide. For multi-target runs, up to four poses per pair are shown. The full score table accompanies the figure.');
  for(const [index,view] of (simulation?.charts||[]).entries()){
    const name=index?'Docking-pose-'+(index+1):'Docking-overlay';
    await outputs.figure(view.canvas,name,view.label+'. Lowest-scoring predicted pose. Lines join projected heavy atoms separated by ≤1.92 Å in three dimensions. Bars give nearest-residue distances, without assigning bond types.');
  }
  const best=hits[0];
  const summary=simulation?'Exploratory docking. '+simulation.description:hits.length+' of '+rows.length+' docking records matched the hubs. The lowest recorded score was '+best.energy.toFixed(3)+' kcal/mol ('+best.drug+' and '+best.target+'). No redocking validation was performed for imported scores.';
  outputs.notes.push({supplement:true,label:'Exploratory molecular docking',references:simulation?['vina','obabel','pdb','pubchem']:hits.some(x=>/vina/i.test(x.method))?['vina']:[],methods:simulation?simulation.methods:
    'We restricted submitted docking records to selected hub symbols. Reported methods were '+[...new Set(hits.map(x=>x.method))].slice(0,5).join(', ')+'.',
    results:summary,discussion:'These structure-dependent docking scores are exploratory. Pocket selection, ligand preparation, missing cofactors, partner chains and receptor flexibility may affect the poses. Scores cannot establish affinity, rank efficacy across targets or demonstrate treatment benefit.'});
  return {summary,brief:best.target+'   ·   '+best.energy.toFixed(2)+' kcal/mol (exploratory)'};
}

async function runOptionalStudies({r,genes,hubs,profile,files,outputs,step,mark}){
  const o=profile.extras,c=outputs.cuts;
  if(!Object.keys(optionalStudies).some(k=>o[k]))return;
  outputs.archive.file('optional-sources.txt',optionalSources);
  const report=async(name,input,cut,version,purpose,missing,fn)=>{
    if(missing)mark(name,'dependency',input,cut,version,missing,purpose);
    else await step(name,input,cut,version,purpose,fn);
  };
  if(o.tide)await report('TIDE',r.nB+' tumors',o.cancer+' · score < '+c.tideCut,'TIDEpy reference','Immune escape',
    (!profile.tumor||r.nB<5)&&lng('需要至少 5 份比较组肿瘤样本，勾选确认肿瘤组织。','Confirm at least five comparison tumors.')||
    (r.method==='limma'&&profile.scale==='linear'&&lng('TIDE 需要归一化的 log₂ 表达矩阵或经 counts 流程处理的数据。','TIDE requires normalized log expression or count-based processing.')),
    ()=>tideScores(r,genes,profile,outputs));
  if(o.cmap)await step('CMap / LINCS',genes.filter(row=>row.call).length,'Top '+c.cmapN+' per direction · BH < '+c.cmapQ,'Harmonizome L1000 consensus','Drug hypothesis',()=>cmapReversal(genes,outputs));
  const missingHubs=!hubs.length&&lng('本次未筛出 Hub，需共表达模块和互作网络支持的候选基因。','Requires at least one selected network hub.');
  if(o.ceRNA)await report('ceRNA',hubs.length,'≥ '+c.ceSources+' sources per edge','GDCRNATools 1.11.1','Regulatory hypothesis',missingHubs,()=>ceRnaPrediction(genes,hubs,outputs));
  if(o.consensus){
    const subset=o.clusterScope==='case'?r.indices.slice(r.nA):r.indices;
    await report('ConsensusClusterPlus',subset.length+' samples','Top '+c.clusterGenes+' · '+c.clusterReps+' repetitions · max k '+c.clusterK,'ConsensusClusterPlus','Exploratory subtypes',
      subset.length<15&&lng('聚类至少需要 15 例，可切换至两组全部样本。','At least 15 samples required. Try all samples.'),
      ()=>clusterSamples(r,subset,outputs));
  }
  if(o.phenotype)await step('Focused phenotype score',r.indices.length+' samples',o.signature+' · empirical GSVA','Hallmark 2020','Exploratory phenotype',()=>cohortFocusedPhenotype(r,o.signature,outputs));
  if(o.docking){
    const missing=missingHubs||(!files.dock&&!outputs.drugs?.length&&lng('本次 Hub 缺少 DGIdb 药物互作记录。可提供 DGIdb 互作表或上传对接结果。','No DGIdb records for these hubs. Supply the interaction table or docking results.'));
    await report('Molecular docking',hubs.length,'Score ≤ '+c.dockCut+' kcal/mol',files.dock?'Imported scores':'Vina 1.2.7 / Open Babel 3.1.1','Structural hypothesis',missing,
      ()=>dockingEvidence(hubs,profile,files.dock,outputs));
  }
}


function extraSteps(profile){
  const details={
    tide:'TIDE · '+profile.extras.cancer+' · score < {tideCut}',
    cmap:'LINCS · Top {cmapN} ↑ / ↓ · BH < {cmapQ}',
    ceRNA:'GDCRNATools · ≥ {ceSources} '+lng('个数据库支持每条边','sources per edge'),
    consensus:'ConsensusClusterPlus · Top {clusterGenes} · {clusterReps} × 80% · k ≤ {clusterK}',
    phenotype:profile.extras.signature+' · Hallmark GSVA',
    docking:lng('参考线','Guide')+' ≤ {dockCut} kcal/mol'
  };
  return Object.keys(optionalStudies).filter(k=>profile.extras[k]).map(k=>[...optionalStudies[k],details[k]]);
}

const optionalSources=[
  'References for optional studies. See research-step-audit.tsv for the analyses performed.',
  'TIDEpy. Jingxin Fu et al. Reference weights, gene aliases and scaling factors converted from tidepy/data/model.pkl and Gene_Ref.pkl. Reimplemented score calculation for pretreat=false. Other uses the melanoma scale. https://github.com/jingxinfu/TIDEpy/tree/594d483cc847fc17975c1bf2224fdf175f906f87',
  'CMap. Harmonizome LINCS L1000 chemical perturbation consensus signatures. Local bidirectional signed cosine and overlap tests. Compound identifiers and coverage reflect this release. https://maayanlab.cloud/static/hdfs/harmonizome/data/l1000chempert/gene_set_library_up_crisp.gmt.gz and https://maayanlab.cloud/static/hdfs/harmonizome/data/l1000chempert/gene_set_library_dn_crisp.gmt.gz',
  'ceRNA. GDCRNATools 1.11.1. Filtered to miRNA interactions supported by at least two annotation sources per edge. https://github.com/Jialab-UCR/GDCRNATools/blob/master/R/sysdata.rda',
  'Clustering. ConsensusClusterPlus in WebR. https://bioconductor.org/packages/ConsensusClusterPlus/',
  'PDBe best structures by human UniProt accession. RCSB PDB structures and PubChem SDF conformers. See docking/*/parameters.json for source URLs and search settings. https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/ https://www.rcsb.org/ https://pubchem.ncbi.nlm.nih.gov/',
  'Open Babel 3.1.1 and AutoDock Vina 1.2.7. Browser-mode inputs and poses are archived per pair. Uploaded results use their stated provenance.'
].join('\n');
