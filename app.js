'use strict';

const $ = id => document.getElementById(id);
const lng = (zh,en) => document.documentElement.lang === 'en' ? en : zh;
const fmt = x => Math.abs(x) < .001 ? x.toExponential(2) : x.toFixed(3);
const size = n => n.toLocaleString();
const cells = text => text.trim().split(/\r?\n/).map(line => line.split('\t'));
const state = {};

const geoUrl = id => 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+id;
const papers = {
  cibersort:'Newman AM, et al. Robust enumeration of cell subsets from tissue expression profiles. Nat Methods. 2015;12:453–457. doi:10.1038/nmeth.3337.',
  prediction:'Stone M. Cross-validatory choice and assessment of statistical predictions. J R Stat Soc B. 1974;36:111–133. doi:10.1111/j.2517-6161.1974.tb00994.x.',
  pca:'Jolliffe IT, Cadima J. Principal component analysis: a review and recent developments. Philos Trans A Math Phys Eng Sci. 2016;374:20150202. doi:10.1098/rsta.2015.0202.',
  heat:'Eisen MB, et al. Cluster analysis and display of genome-wide expression patterns. Proc Natl Acad Sci U S A. 1998;95:14863–14868. doi:10.1073/pnas.95.25.14863.',
  dynamicTree:'Langfelder P, Zhang B, Horvath S. Defining clusters from a hierarchical cluster tree: the Dynamic Tree Cut package for R. Bioinformatics. 2008;24:719–720. doi:10.1093/bioinformatics/btm563.',
  spearman:'Spearman C. The proof and measurement of association between two things. Am J Psychol. 1904;15:72–101. doi:10.2307/1412159.',
  go:'Ashburner M, et al. Gene ontology: tool for the unification of biology. Nat Genet. 2000;25:25–29. doi:10.1038/75556.',
  kegg:'Kanehisa M, Goto S. KEGG: Kyoto Encyclopedia of Genes and Genomes. Nucleic Acids Res. 2000;28:27–30. doi:10.1093/nar/28.1.27.',
  mr:'Hemani G, et al. The MR-Base platform supports systematic causal inference across the human phenome. Elife. 2018;7:e34408. doi:10.7554/eLife.34408.',
  coloc:'Giambartolomei C, et al. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. PLoS Genet. 2014;10:e1004383. doi:10.1371/journal.pgen.1004383.',

  mmcp:'Petitprez F, et al. The murine Microenvironment Cell Population counter method to estimate abundance of tissue-infiltrating immune and stromal cell populations in murine samples using gene expression. Genome Med. 2020;12:86. doi:10.1186/s13073-020-00783-w.',
  gsva:'Hänzelmann S, Castelo R, Guinney J. GSVA: gene set variation analysis for microarray and RNA-seq data. BMC Bioinformatics. 2013;14:7. doi:10.1186/1471-2105-14-7.',
  gsea:'Subramanian A, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. Proc Natl Acad Sci U S A. 2005;102:15545–15550. doi:10.1073/pnas.0506580102.',
  ppi:'Szklarczyk D, et al. The STRING database in 2023: protein–protein association networks and functional enrichment analyses for any sequenced genome of interest. Nucleic Acids Res. 2023;51:D638–D646. doi:10.1093/nar/gkac1000.',
  immune:'Becht E, et al. Estimating the population abundance of tissue-infiltrating immune and stromal cell populations using gene expression. Genome Biol. 2016;17:218. doi:10.1186/s13059-016-1070-5.',
  tf:'Han H, et al. TRRUST v2: an expanded reference database of human and mouse transcriptional regulatory interactions. Nucleic Acids Res. 2018;46:D380–D386. doi:10.1093/nar/gkx1013.',

  geo:'The Gene Expression Omnibus. PMID: 11752295. https://pubmed.ncbi.nlm.nih.gov/11752295/',
  deletion:'Newman MEJ. Analysis of weighted networks. Phys Rev E. 2004;70:056131. doi:10.1103/PhysRevE.70.056131.',
  wgcna:'Langfelder P, Horvath S. WGCNA: an R package for weighted correlation network analysis. BMC Bioinformatics. 2008. https://doi.org/10.1186/1471-2105-9-559',
  voom:'Law CW et al. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. Genome Biol. 2014. https://doi.org/10.1186/gb-2014-15-2-r29',
  limma:'Ritchie ME et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 2015. https://doi.org/10.1093/nar/gkv007',
  DESeq2:'Love MI et al. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol. 2014. https://doi.org/10.1186/s13059-014-0550-8',
  bh:'Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc B. 1995. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x',
  enrichr:'Chen EY et al. Enrichr: interactive and collaborative HTML5 gene list enrichment analysis tool. BMC Bioinformatics. 2013. https://doi.org/10.1186/1471-2105-14-128',
  hallmark:'Liberzon A et al. The Molecular Signatures Database Hallmark Gene Set Collection. Cell Syst. 2015. https://doi.org/10.1016/j.cels.2015.12.004',
  source:'Transcriptome profiling identifies HMGA2 as a biomarker of melanoma progression and prognosis. PMID: 23633021. https://pubmed.ncbi.nlm.nih.gov/23633021/',
  blca:'Robertson AG et al. Comprehensive molecular characterization of muscle-invasive bladder cancer. Cell. 2017;171:540–556.e25. https://doi.org/10.1016/j.cell.2017.09.007',
  context:'Cancer Genome Atlas Network. Genomic classification of cutaneous melanoma. Cell. 2015. PMID: 26091043. https://pubmed.ncbi.nlm.nih.gov/26091043/'
};

function message(id,text,error=false) {
  $(id).textContent=text;
  $(id).classList.toggle('error',error);
}
async function response(url) {
  const res = await fetch(url);
  if (!res.ok) throw Error(`${res.status} — ${url}`);
  return res;
}
async function unzip(res) {
  return new Response(res.body.pipeThrough(new DecompressionStream('gzip'))).text();
}
function table(container, headers, rows) {
  const table = document.createElement('table');
  for (const [part, data, tag] of [['thead',[headers],'th'],['tbody',rows,'td']]) {
    const section = table.createTHead && (part==='thead' ? table.createTHead() : table.createTBody());
    for (const row of data) {
      const tr = section.insertRow();
      for (const val of row) {
        const node = document.createElement(tag);
        if (val instanceof Node) node.append(val);
        else node.textContent=val;
        tr.append(node);
      }
    }
  }
  $(container).replaceChildren(table);
}
function options(id, values, preferred) {
  $(id).replaceChildren(...values.map(([value,label])=>new Option(label,value)));
  if (values.some(([value]) => value===preferred)) $(id).value=preferred;
}
function resetResults() {
  resetFlow();
  state.result=null;
  if(typeof resetSampleQC==='function')resetSampleQC();
  if(typeof resetAdvancedReports==='function')resetAdvancedReports();
  state.networkResult=null;
  state.overlap=null;
  state.overlapInfo=null;
  $('vennPanel').hidden=$('overlapDownload').hidden=true;
  message('overlapResult','');
  for(const option of $('direction').querySelectorAll('[value^="module:"]'))option.remove();
  state.expressionResult=null;
  if($('networkFigures'))$('networkFigures').hidden=true;
  if($('networkResults'))$('networkResults').replaceChildren();
  if($('networkTable'))$('networkTable').replaceChildren();
  if($('networkDownloads'))$('networkDownloads').hidden=true;
  document.getElementById('expressionOutput')?.replaceChildren();
  if($('expressionFigure'))$('expressionFigure').hidden=true;
  document.getElementById('networkOutput')?.replaceChildren();
  state.volcanoLabels=[];
  state.ora=null;
  state.enrichments=new Map();
  $('oraHistoryLabel').hidden=true;
  $('wordOptions').hidden=true;
  $('wordChoices').replaceChildren();
  $('resultBody').hidden=true;
  $('resultEmpty').hidden=false;
  $('oraBody').hidden=true;
  $('word').disabled=true;
  for (const panel of document.querySelectorAll('.file-ready')) clearDownload(panel);
  for (const id of ['runStatus','oraStatus','wordStatus']) message(id,'');
}
function eligibleGroups() {
  const counts = new Map();
  for (const {group} of state.samples ?? []) {
    if (group) counts.set(group, (counts.get(group) ?? 0) + 1);
  }
  return counts;
}
function updateContrast(reset = false) {
  const groups = [...eligibleGroups()].filter(([,n]) => n >= 2);
  const items = groups.map(([group,n]) => [group, `${group} (n=${n})`]);
  const ref = reset ? '' : $('reference').value;
  const test = reset ? '' : $('case').value;
  options('reference', items, ref);
  options('case', items.filter(([group]) => group !== $('reference').value), test);
  const ready = groups.length >= 2;
  for (const id of ['reference','case','confirmGroups']) $(id).disabled = !ready;
  $('run').disabled = !ready || !$('confirmGroups').checked;
  const labeled=eligibleGroups().size;
  message('groupStatus',ready?($('confirmGroups').checked?'':lng('请确认样本分组和比较方向，再运行差异分析。','Confirm sample groups and contrast direction before running differential analysis.')):
    (labeled?lng('差异分析需要两个不同的组，每组至少两个样本。请核对下方样本表。','Differential analysis requires two groups with at least two samples each. Check the sample table.'):
    lng('无法从原始列名可靠获取分组。请选择 GEO 分组字段或在下方样本表手动填写组别。确认后才可以进行差异分析。','Groups could not be inferred reliably from the original sample names. Choose a GEO metadata field or assign groups in the table, then confirm the design.')));
  if (!ready) $('sampleDetails').open = true;
}
function sampleGroups(render = false, reset = false) {
  const counts = eligibleGroups();
  updateContrast(reset);
  $('summary').textContent = lng(
    `${state.samples.length} 个样本 · ${size(state.matrix.rows.length)} 个表达特征 · ${counts.size} 个已标记组别`,
    `${state.samples.length} samples · ${size(state.matrix.rows.length)} expression features · ${counts.size} labeled groups`);
  if (render) table('samples',[lng('样本 ID','Sample ID'),lng('样本标题','Sample title'),lng('组别','Group')],state.samples.map(s=>{
    const field = document.createElement('input');
    field.value=s.group;
    field.setAttribute('aria-label',s.id+' group');
    field.addEventListener('input',()=>{s.group=field.value.trim();$('confirmGroups').checked=false;resetResults();sampleGroups();});
    return [s.id,s.title||'–',field];
  }));
}
function setData(matrix,samples,source,annotation=null,metadata=[]) {
  resetResults();
  $('confirmGroups').checked=false;
  Object.assign(state,{matrix,samples,source,annotation,metadata,geoCounts:false,tcga:false,geoFiles:[],geoTitle:'',organism:source==='GSE15605'?'Homo sapiens':''});
  $('geoGroupLabel').hidden=!metadata.length;
  options('geoGroup', [['',lng('请选分组字段','Choose a metadata field')],...metadata.map((m,i)=>[String(i),m.label])]);
  sampleGroups(true, true);
  $('designFields').hidden=false;
  $('method').value='limma';
  $('refLabel').hidden=source==='GSE15605';

}
function clearImportStatus(){
  delete $('geoAnswer').dataset.request;
  $('geoFiles').replaceChildren();
  for(const id of ['geoStatus','tcgaStatus','localStatus','geoAnswer'])message(id,'');
}
$('accession').addEventListener('input',()=>{
  if(!$('geo').disabled)clearImportStatus();
});
$('tcgaAccession').addEventListener('input',()=>{
  if(!$('demo').disabled)clearImportStatus();
});
async function action(button,status,work) {
  if(['demo','upload','tcgaDemo','tcgaImport','tcgaDirectForm'].includes(button))clearImportStatus();
  $('run').disabled = true;
  for (const id of ['demo','geo','upload','enrich','word']) $(id).disabled=true;
  for (const id of ['method','reference','case','alpha','effect','geoGroup','direction','library','oraHistory']) $(id).disabled=true;
  $('samples').inert=true;
  $('wordOptions').disabled=true;
  $('customRef').disabled=true;
  try {await work();}
  catch(error) {message(status,error.message,true);}
  finally {
    for (const id of ['demo','geo','upload','enrich']) $(id).disabled=false;
    for (const id of ['method','reference','case','alpha','effect','geoGroup','direction','library','oraHistory']) $(id).disabled=false;
    $('samples').inert=false;
    $('wordOptions').disabled=false;
    $('customRef').disabled=false;
    if (state.samples) updateContrast();
    $('word').disabled=!state.result;
  }
}
async function demo() {
  message('geoStatus',lng('正在读取 GEO 示例表达矩阵…','Loading the GEO example matrix…'));
  const [raw,samples,annotation] = await Promise.all([
    response('example.tsv.gz').then(unzip), response('samples.json').then(r=>r.json()), response('gpl570.json').then(r=>r.json())
  ]);
  setData(parseMatrix(raw),samples,'GSE15605',annotation);
  message('geoStatus',lng('GSE15605 已导入。请核对分组与比较方向。','GSE15605 loaded. Confirm groups and contrast direction.'));
}
$('demo').onclick=()=>action('demo','geoStatus',demo);
$('geo').onclick=()=>action('geo','geoStatus',async()=>{
  clearImportStatus();
  const id=$('accession').value.trim().toUpperCase();
  if (!/^GSE[1-9]\d{0,8}$/.test(id)) throw Error(lng('请输入有效的 GSE 编号。','Enter a valid GSE accession.'));
  await importGeo(id);
});
$('geoGroup').onchange=()=>{
  const field=state.metadata[$('geoGroup').value];
  if (!field) return;
  state.samples.forEach((s,i)=>s.group=field.values[i]);
  $('confirmGroups').checked=false;
  resetResults(); sampleGroups(true);
};
$('upload').onclick=()=>action('upload','localStatus',async()=>{
  const file=$('matrix').files[0];
  if (!file) throw Error(lng('请选择表达矩阵。','Select an expression matrix.'));
  const matrix=parseMatrix(await file.text());
  const sampleTable=$('metadata').files[0];
  const map=new Map();
  if (sampleTable) {
    const [header,...data]=cells(await sampleTable.text());
    if (header[0]?.trim().toLowerCase()!=='sample' || header[1]?.trim().toLowerCase()!=='group') throw Error(lng('样本表前两列须为 sample、group。','The metadata columns must begin with sample and group.'));
    for (const [id,group] of data) {
      if (map.has(id.trim())) throw Error(lng('样本表有重复样本。','Duplicate sample in metadata.'));
      map.set(id.trim(),group?.trim()||'');
    }
    if (!matrix.ids.some(id=>map.has(id))) throw Error(lng('样本表没有与矩阵匹配的样本名。','No metadata sample matches the expression matrix.'));
  }
  const inferred=matrix.ids.map(id=>id.match(/^(.+?)[_.-](?:rep[_.-]?)?\d+$/i)?.[1]||'');
  const counts=new Map();
  inferred.forEach(x=>counts.set(x,(counts.get(x)||0)+1));
  setData(matrix,matrix.ids.map((id,i)=>({id,group:sampleTable?map.get(id)||'':counts.get(inferred[i])>=2?inferred[i]:''})),file.name);
  message('localStatus',lng('矩阵已导入。请核对分组与比较方向。','Matrix loaded. Confirm groups and contrast direction.'));
});
$('confirmGroups').onchange=()=>{if(!$('confirmGroups').checked)resetResults();updateContrast();};
for(const id of ['reference','case']) $(id).onchange=()=>{
  $('confirmGroups').checked=false;resetResults();updateContrast();
};
for (const id of ['method','alpha','effect']) $(id).onchange=resetResults;

function geneSymbols(value,organism,renames){
  const parts=String(value??'').split(/\s*\/{2,}\s*|\s*;\s*/);
  return [...new Set(parts.filter(symbol=>/^[A-Za-z][A-Za-z0-9.-]*$/.test(symbol)&&
    !/^(?:ENS[A-Z]*G[0-9]+|AFFX[-.]|ILMN[-.]|NM[.-]\d|NR[.-]\d)/i.test(symbol))
    .map(symbol=>/Homo sapiens/i.test(organism)?(renames[symbol.toUpperCase()]||symbol.toUpperCase()):symbol))];
}
$('run').onclick=()=>action('run','runStatus',async()=>{
  resetResults();
  if(!$('confirmGroups').checked) throw Error(lng('请先确认样本分组。','Confirm sample groups first.'));
  const ref=$('reference').value, test=$('case').value, method=$('method').value;
  const alpha=$('alpha').valueAsNumber, effect=$('effect').valueAsNumber;
  const a=[],b=[];
  state.samples.forEach((s,i)=>{if(s.group===ref) a.push(i);if(s.group===test) b.push(i);});
  if (!ref || !test || ref===test || a.length<2 || b.length<2) throw Error(lng('请选择两个不同组，每组至少两个样本。','Select two distinct groups with at least two samples each.'));
  if (!(alpha>0 && alpha<=1 && effect>=0 && Number.isFinite(effect))) throw Error(lng('请输入有效阈值。','Enter valid thresholds.'));
  if (state.tcga && method!=='limma') throw Error(lng('TCGA STAR TPM 已按 log₂(TPM + 1) 导入，请选择 limma。','Choose limma for the TCGA STAR log₂(TPM + 1) matrix.'));
  if (state.geoCounts && method==='limma') throw Error(lng('该数据为原始 counts，请选择 limma/voom 或 DESeq2。','Use limma/voom or DESeq2 for these raw counts.'));
  if (state.source==='GSE15605' && method!=='limma') throw Error(lng('示例为 log₂ 微阵列数据，请使用 limma。','This is a log₂ microarray dataset. Use limma.'));
  message('runStatus',lng(`正在加载并运行 R / ${method}。首次下载依赖可能需要几分钟…`,`Loading and running R / ${method}. The first package download may take a few minutes…`));
  const indices=[...a,...b], labels=[...a.map(()=>0),...b.map(()=>1)];
  const renames=/Homo sapiens/i.test(state.organism)?await response('hgnc-previous-symbols.json').then(res=>res.json()).catch(()=>({})):{};
  const annotation=new Map(state.matrix.rows.map(({id})=>[id,geneSymbols(state.annotation?state.annotation[id]:id,state.organism,renames)]));
  const lines=[['feature',...indices.map(i=>state.matrix.ids[i])].join('\t')];
  for (const row of state.matrix.rows) lines.push([row.id,...indices.map(i=>Number.isFinite(row.values[i])?row.values[i]:'NA')].join('\t'));
  const keys=asTsv([['feature','key'],...[...annotation].map(([id,symbols])=>[id,symbols.length===1?'gene:'+symbols[0]:'feature:'+id])]);
  const {runR} = await import('./webr-engine.mjs');
  const r = await runR(lines.join('\n'),labels,method,alpha,effect,keys);
  const rows=cells(r.results).slice(1).map(([id,f,p,q])=>{
    const fc=+f, adj=+q;
    const symbols=annotation.get(id)||[];
    return {id,gene:symbols.length===1?symbols[0]:'',symbols,fc,p:+p,q:adj,call:adj<=alpha && Math.abs(fc)>=effect ? fc>0?'up':fc<0?'down':'' : ''};
  }).sort((a,b)=>a.p-b.p);
  const up=rows.filter(row=>row.call==='up').length, down=rows.filter(row=>row.call==='down').length;
  state.result={ref,test,nA:a.length,nB:b.length,alpha,effect,method,version:r.version,rows,up,down,indices,
    pca:cells(r.pca).slice(1).map(row=>row.map(Number)),pct:r.pct.split('\n').map(Number),heat:cells(r.heat).slice(1)};
  resetFlow();
  const calledGenes=new Set(rows.filter(row=>row.call&&row.gene).map(row=>row.gene));
  addFlow(['差异分析','Differential expression'],[method,ref+' → '+test,a.length+' / '+b.length+' samples','FDR ≤ '+alpha+' · |log₂FC| ≥ '+effect,rows.length+' '+lng('个检验特征','tested features')+' → '+calledGenes.size+' '+lng('个已注释差异基因','annotated DE genes')].join(' · '));
  remember();
  renderResults();
  renderWordChoices();
  message('runStatus',lng(`R / ${method} ${r.version} 已完成。`,`R / ${method} ${r.version} completed.`));
  goToView('charts');
});

function frame(id,title,subtitle,clean=false) {
  const ctx=(typeof id==='string'?$(id):id).getContext('2d');
  ctx.textAlign='left';
  ctx.fillStyle='#fff';ctx.fillRect(0,0,ctx.canvas.width,ctx.canvas.height);
  ctx.fillStyle=clean?'#000':'#142738';ctx.font='bold 43px Arial';
  if(clean)ctx.textAlign='center';
  ctx.fillText(title,clean?ctx.canvas.width/2:76,83);
  ctx.textAlign='left';
  ctx.fillStyle='#4e6476';ctx.font='25px Arial';ctx.fillText(subtitle,76,127,ctx.canvas.width-152);
  return ctx;
}
function scatter(id,title,subtitle,points,xLabel,yLabel,legend,thresholds=[],ellipses=[]) {
  const square=id==='volcano',clean=square&&state.cleanFigures;
  const ctx=frame(id,title,subtitle,clean);
  const left=170,right=1230,top=175,bottom=1235;
  let xMin=0,xMax=0,yMin=0,yMax=0;
  for (const {x,y} of points.concat(ellipses.flatMap(e=>e.points))) {
    xMin=Math.min(xMin,x);xMax=Math.max(xMax,x);
    yMin=Math.min(yMin,y);yMax=Math.max(yMax,y);
  }
  if (square) {
    xMax=Math.max(Math.abs(xMin),xMax, ...thresholds.filter(([axis])=>axis==='x').map(([,value])=>Math.abs(value)), 0.1);
    xMin=-xMax;
    yMax=Math.max(yMax,...thresholds.filter(([axis])=>axis==='y').map(([,value])=>value),0.1);
  }
  ctx.fillStyle='#f8fbfd';ctx.fillRect(left,top,right-left,bottom-top);
  const xPad=(xMax-xMin||1)*.04,yPad=(yMax-yMin||1)*.05;
  const xp=x=>left+(x-xMin+xPad)/(xMax-xMin+2*xPad)*(right-left);
  const yp=y=>bottom-(y-yMin+yPad)/(yMax-yMin+2*yPad)*(bottom-top);
  ctx.font='23px Arial';
  for(let i=0;i<=5;i++){
    const x=xMin+(xMax-xMin)*i/5,y=yMin+(yMax-yMin)*i/5;
    ctx.strokeStyle='#e2ebf1';ctx.beginPath();
    if(clean){
      ctx.strokeStyle='#202020';ctx.moveTo(xp(x),bottom);ctx.lineTo(xp(x),bottom+10);
      ctx.moveTo(left-10,yp(y));ctx.lineTo(left,yp(y));
    }else{
      ctx.moveTo(xp(x),top);ctx.lineTo(xp(x),bottom);ctx.moveTo(left,yp(y));ctx.lineTo(right,yp(y));
    }
    ctx.stroke();
    ctx.fillStyle='#40566a';ctx.textAlign='center';ctx.fillText(x.toFixed(1),xp(x),bottom+34);
    ctx.textAlign='right';ctx.fillText(y.toFixed(1),left-12,yp(y)+8);
  }
  ctx.save();ctx.beginPath();ctx.rect(left,top,right-left,bottom-top);ctx.clip();
  ctx.setLineDash([12,10]);ctx.lineWidth=2;ctx.strokeStyle='#7d91a2';
  for (const [axis,k] of thresholds) {
    ctx.beginPath();
    if(axis==='x'){ctx.moveTo(xp(k),top);ctx.lineTo(xp(k),bottom);}
    else {ctx.moveTo(left,yp(k));ctx.lineTo(right,yp(k));}
    ctx.stroke();
  }
  ctx.setLineDash([]);
  for (const {color,points,line} of ellipses) {
    ctx.beginPath();
    points.forEach(({x,y},i)=>i ? ctx.lineTo(xp(x),yp(y)) : ctx.moveTo(xp(x),yp(y)));
    if(!line){ctx.closePath();ctx.fillStyle=color+'24';ctx.fill();}
    ctx.strokeStyle=color;ctx.lineWidth=3;ctx.stroke();
  }
  for(const p of points){
    ctx.globalAlpha=p.r===3?.35:.78;ctx.fillStyle=p.color;
    ctx.beginPath();ctx.arc(xp(p.x),yp(p.y),p.r,0,2*Math.PI);ctx.fill();
  }
  const renderedLabels=square?drawPointLabels(ctx,points.filter(p=>p.label),xp,yp,{left,right,top,bottom}):[];
  ctx.restore();ctx.strokeStyle=clean?'#202020':'#486076';
  if(clean){
    ctx.beginPath();ctx.moveTo(left,top);ctx.lineTo(left,bottom);ctx.lineTo(right,bottom);ctx.stroke();
  }else ctx.strokeRect(left,top,right-left,bottom-top);
  ctx.fillStyle='#142738';ctx.font='28px Arial';ctx.textAlign='center';ctx.fillText(xLabel,(left+right)/2,bottom+78);
  ctx.save();ctx.translate(55,(top+bottom)/2);ctx.rotate(-Math.PI/2);ctx.fillText(yLabel,0,0);ctx.restore();
  ctx.textAlign='left';ctx.font='23px Arial';
  let lx=left;
  for (const [name,color] of legend) {
    ctx.fillStyle=color;ctx.fillRect(lx,bottom+113,16,16);ctx.fillStyle='#142738';ctx.fillText(name,lx+26,bottom+128);
    lx+=56+ctx.measureText(name).width;
  }
  return renderedLabels;
}
function drawPointLabels(ctx,points,xp,yp,bounds){
  const boxes=[],applied=[];
  ctx.globalAlpha=1;
  ctx.font='bold 22px Arial';
  ctx.textAlign='left';
  for(const p of points){
    const x=xp(p.x),y=yp(p.y),w=ctx.measureText(p.label).width+28,h=37;
    ctx.beginPath();ctx.arc(x,y,10,0,Math.PI*2);ctx.strokeStyle='#142738';ctx.lineWidth=2;ctx.stroke();
    const candidates=[-44,18,-81,55,-118,92,-155,129].flatMap(dy=>[17,-w-17,60,-w-60].map(dx=>[x+dx,y+dy]));
    const fit=candidates.find(([a,b])=>a>=bounds.left && a+w<=bounds.right && b>=bounds.top && b+h<=bounds.bottom &&
      boxes.every(([c,d,cw,ch])=>a+w+3<c || c+cw+3<a || b+h+3<d || d+ch+3<b));
    if(!fit) continue;
    const [a,b]=fit;
    boxes.push([a,b,w,h]);
    applied.push(p.id);
    ctx.strokeStyle=p.color;ctx.lineWidth=2;
    ctx.beginPath();ctx.moveTo(x,y);ctx.lineTo(a<x?a+w:a,b+h/2);ctx.stroke();
    ctx.beginPath();ctx.roundRect(a,b,w,h,7);
    ctx.fillStyle='#fff';ctx.fill();ctx.stroke();
    ctx.fillStyle='#142738';ctx.fillText(p.label,a+14,b+26);
  }
  return applied;
}
const colors={up:'#bc4036',down:'#1675a4','':'#8196a6'};
function drawHeat(r) {
  const status=heatText(r);
  message('heatNote',r.heat.length?lng(`上调 ${status.up} 个 · 下调 ${status.down} 个（每组最多 10 个）`,`Upregulated: ${status.up} · Downregulated: ${status.down} (up to 10 each)`):lng('当前阈值下没有显著差异基因。','No genes passed the current thresholds.'));
  const ctx=frame('heat','Differential expression heatmap',`Top significant features by FDR · up ${status.up} · down ${status.down}`);
  const actions=document.querySelector('[data-plot=heat]');
  actions.hidden=!r.heat.length;
  if(!r.heat.length){
    ctx.font='34px Arial';ctx.fillText('No genes passed the current thresholds.',76,265);
    return;
  }
  const byID=new Map(r.rows.map(row=>[row.id,row]));
  const left=230,top=204,width=1120,height=1050;
  const dx=width/r.indices.length,dy=height/r.heat.length;
  ctx.font='21px Arial';
  r.heat.forEach(([id,...vals],i)=>{
    const row=byID.get(id);
    ctx.fillStyle=colors[row?.call]||colors[''];ctx.fillRect(205,top+i*dy+3,12,Math.max(1,dy-6));
    ctx.fillStyle='#142738';ctx.fillText(row?.gene||id,76,top+(i+.72)*dy,122);
    vals.forEach((v,j)=>{
      const x=Math.max(-2,Math.min(2,+v))/2;
      ctx.fillStyle=x>=0?`rgb(${Math.round(250-60*x)},${Math.round(249-190*x)},${Math.round(245-179*x)})`:
        `rgb(${Math.round(250+209*x)},${Math.round(249+123*x)},${Math.round(245+56*x)})`;
      ctx.fillRect(left+j*dx,top+i*dy,dx+.5,dy+.5);
    });
  });
  ctx.fillStyle=colors.down;ctx.fillRect(left,164,dx*r.nA,22);
  ctx.fillStyle=colors.up;ctx.fillRect(left+dx*r.nA,164,dx*r.nB,22);
  ctx.fillStyle='#142738';ctx.fillText(r.ref+' (blue bar)   ·   '+r.test+' (red bar)',left,1300,1120);
  ctx.fillText('Row z score −2 to +2 · left strip: red up, blue down',left,1350,1120);
}
function heatText(r){
  const directions=new Map(r.rows.map(row=>[row.id,row.call]));
  const up=r.heat.filter(([id])=>directions.get(id)==='up').length;
  return {up,down:r.heat.length-up};
}
// Both modes use the sample covariance of the observed PC scores.
function pcaEllipse(scores,color,mode) {
  const n=scores.length;
  if (n<3) return [];
  const [mx,my]=scores.reduce(([x,y],[a,b])=>[x+a/n,y+b/n],[0,0]);
  let xx=0,yy=0,xy=0;
  for (const [x,y] of scores) {xx+=(x-mx)**2;yy+=(y-my)**2;xy+=(x-mx)*(y-my);}
  if (!(xx>0 && yy>0 && 1-xy*xy/(xx*yy)>1e-12)) return [];
  const f=(n-2)/2*Math.expm1(-2*Math.log(.05)/(n-2));
  const scale=Math.sqrt(mode==='mean'?2*f/(n*(n-2)):-2*Math.log(.05)/(n-1));
  const points=Array.from({length:120},(_,i)=>{
    const t=i*Math.PI/60,c=Math.cos(t),d=Math.sin(t);
    return {x:mx+scale*Math.sqrt(xx)*c,y:my+scale*(xy/Math.sqrt(xx)*c+Math.sqrt(yy-xy*xy/xx)*d)};
  });
  return [{color,points}];
}
function renderResults() {
  const r=state.result;
  $('resultBody').hidden=false;$('resultEmpty').hidden=true;
  const metrics=[[lng('已检验特征','Tested features'),r.rows.length],[lng('上调','Higher'),r.up],[lng('下调','Lower'),r.down]];
  $('metrics').replaceChildren(...metrics.map(([label,count])=>{
    const d=document.createElement('div'),n=document.createElement('strong'),caption=document.createElement('span');
    n.textContent=size(count);caption.textContent=label;d.append(n,caption);return d;
  }));
  table('geneTable',[lng('特征','Feature'),lng('基因符号','Gene symbol'),'log₂FC','P','FDR'],r.rows.slice(0,30).map(row=>[row.id,row.symbols?.join(' / ')||'–',fmt(row.fc),fmt(row.p),fmt(row.q)]));
  const subtitle=`${r.test} (n=${r.nB}) vs ${r.ref} (n=${r.nA}) · ${r.method} ${r.version}`;
  const labels=new Map((state.volcanoLabels||[]).map(row=>[row.id,row.label]));
  const volcanoColors={up:"#E47161",down:"#477CB8",'':"#C4CDD5"};
  const dots=r.rows.map(row=>({x:row.fc,y:-Math.log10(Math.max(1e-300,row.q)),id:row.id,r:row.call?5:3,color:volcanoColors[row.call],label:labels.get(row.id)})).sort((a,b)=>a.r-b.r);
  state.renderedVolcanoLabels=scatter('volcano','Differential expression volcano plot',subtitle,dots,'log₂ fold change','−log₁₀ adjusted P',
    [[`Higher (${size(r.up)})`,volcanoColors.up],[`Lower (${size(r.down)})`,volcanoColors.down],['Other',volcanoColors['']]], [['x',-r.effect],['x',r.effect],['y',-Math.log10(r.alpha)]]);
  drawPca(r,subtitle);
  drawHeat(r);
}
function ellipseDescription(mode){
  return mode==='mean'?'95% confidence region for group means':mode==='samples'?'95% normal-theory sample distribution ellipse':'';
}
function drawPca(r,subtitle=`${r.test} (n=${r.nB}) vs ${r.ref} (n=${r.nA}) · ${r.method} ${r.version}`){
  const mode=$('ellipseMode').value;
  const ellipses=mode==='off'?[]:[...pcaEllipse(r.pca.slice(0,r.nA),colors.down,mode),...pcaEllipse(r.pca.slice(r.nA),colors.up,mode)];
  const description=ellipseDescription(mode);
  const note=mode==='mean'?lng('表示组中心的不确定性，样本越多通常越小。','Uncertainty in each group mean typically shrinks with sample size.'):
    mode==='samples'?lng('根据组内协方差绘制的模型分布范围，用于查看样本分散程度。','Normal-theory contours describe within-group sample dispersion.'):'';
  message('ellipseNote',note+(mode!=='off'&&ellipses.length<2?lng(' 部分组样本少于 3 个或协方差退化，未绘制椭圆。',' Groups with fewer than three samples or singular covariance have no ellipse.'):''));
  scatter('pca','Sample principal component analysis',subtitle+(ellipses.length?' · '+description:''),r.pca.map(([x,y],i)=>({x,y,r:9,color:i<r.nA?colors.down:colors.up})),
    `PC1 (${r.pct[0].toFixed(1)}%)`,`PC2 (${r.pct[1].toFixed(1)}%)`,[[r.ref,colors.down],[r.test,colors.up]],[],ellipses);
}
$('ellipseMode').onchange=()=>{
  if(!state.result)return;
  clearDownload(document.querySelector('[data-plot=pca]').nextElementSibling);
  invalidateWord();drawPca(state.result);
};
function bindFigureDownloads(actions){
  const panel=document.createElement('div');
  panel.className='file-ready';
  panel.setAttribute('aria-live','polite');
  actions.after(panel);
  for (const kind of ['pdf','png','tiff']) {
    const button=document.createElement('button');
    button.className='secondary';
    button.textContent=kind.toUpperCase();
    button.onclick=async()=>{
      for (const control of actions.querySelectorAll('button')) control.disabled=true;
      const generation = clearDownload(panel);
      panel.textContent=lng('正在生成文件…','Preparing file…');
      try {
        const file=await figureFile($(actions.dataset.plot),kind);
        if (panel.dataset.generation===generation) showDownload(panel,file,lng);
      } catch (error) {
        if (panel.dataset.generation===generation) panel.textContent=lng('生成失败：','Export failed: ')+error.message;
      } finally {
        for (const control of actions.querySelectorAll('button')) control.disabled=false;
      }
    };
    actions.append(button);
  }
}
for(const actions of document.querySelectorAll('[data-plot]'))bindFigureDownloads(actions);
const asTsv = rows=>rows.map(row=>row.map(v=>String(v).replace(/[\r\n\t]/g,' ')).join('\t')).join('\n')+'\n';
function saveTsv(button, rows, name) {
  const control=$(button);
  let panel=$(button+'Feedback');
  if(!panel){
    panel=document.createElement('span');
    panel.id=button+'Feedback';
    panel.className='file-ready download-feedback';
    panel.setAttribute('role','status');
    control.after(panel);
  }
  showDownload(panel,new File([asTsv(rows)],name,{type:'text/tab-separated-values'}),lng);
}
$('genes').onclick=()=>saveTsv('genes',[['feature','gene_symbol','log2FC','p_value','FDR','direction'],...state.result.rows.map(r=>[r.id,r.symbols.join(' / '),r.fc,r.p,r.q,r.call])],'differential.tsv');
function splitGeneList(raw){
  return raw.normalize('NFKC').split(/[\s,;、，；]+/u).filter(Boolean);
}
function drawVenn(inputSize,degSize,overlapSize){
  const ctx=frame('venn','Gene list overlap','Unique gene symbols · schematic Venn diagram');
  const radius=370,y=745;
  for(const [x,fill,stroke] of [[505,'#6a84ec4d','#5369c4'],[935,'#ed937f4d','#bb6557']]){
    ctx.beginPath();ctx.arc(x,y,radius,0,Math.PI*2);ctx.fillStyle=fill;ctx.fill();
    ctx.strokeStyle=stroke;ctx.lineWidth=5;ctx.stroke();
  }
  ctx.textAlign='center';ctx.fillStyle='#182a47';ctx.font='bold 34px Arial';
  ctx.fillText('Gene list A',395,300);
  ctx.fillText('Gene list B',1045,300);
  ctx.font='bold 67px Arial';
  ctx.fillText(size(inputSize-overlapSize),390,y+23);
  ctx.fillText(size(overlapSize),720,y+23);
  ctx.fillText(size(degSize-overlapSize),1050,y+23);
  ctx.font='29px Arial';ctx.fillStyle='#465675';
  ctx.fillText('A only',390,y+74);ctx.fillText('Shared',720,y+74);ctx.fillText('B only',1050,y+74);
}
$('overlap').onclick=()=>calculateOverlap();
function calculateOverlap(module=''){
  const first=new Map(splitGeneList($('overlapInput').value).map(g=>[g.toUpperCase(),g]));
  const second=new Set(splitGeneList($('overlapOther').value).map(g=>g.toUpperCase()));
  clearDownload(document.querySelector('[data-plot=venn]').nextElementSibling);
  state.overlap=null;
  state.overlapInfo=null;
  $('vennPanel').hidden=true;
  $('overlapDownload').hidden=true;
  invalidateWord();
  if(!first.size||!second.size){
    message('overlapResult',lng('请在两个框中各输入至少一个基因。','Enter at least one gene in each list.'));
    renderWordChoices();
    return;
  }
  state.overlap=[...first.keys()].filter(g=>second.has(g)).map(g=>first.get(g)).sort();
    addFlow(['基因交集','Gene overlap'],first.size+' ∩ '+second.size+' → '+state.overlap.length+' genes');
  state.overlapInfo={module,a:first.size,b:second.size};
  const n=state.overlap.length;
  message('overlapResult',lng(
    `列表 A ${size(first.size)} 个 · 列表 B ${size(second.size)} 个 · 交集 ${size(n)} 个`,
    `List A ${size(first.size)} · List B ${size(second.size)} · Shared ${size(n)}`)+(n?' · '+state.overlap.slice(0,18).join(', '):''));
  drawVenn(first.size,second.size,n);
  $('vennPanel').hidden=false;
  $('overlapDownload').hidden=false;
  renderWordChoices();
  refreshAdvancedGuides();
}
$('overlapDownload').onclick=()=>saveTsv('overlapDownload',[['gene'],...state.overlap.map(g=>[g])],'overlap.tsv');
const libraries={
  hallmark:['MSigDB Hallmark 2020','hallmark.gmt'],
  bp:['GO Biological Process 2023','GO_Biological_Process_2023.gmt'],
  mf:['GO Molecular Function 2023','GO_Molecular_Function_2023.gmt'],
  cc:['GO Cellular Component 2023','GO_Cellular_Component_2023.gmt'],
  kegg:['KEGG Human 2021','KEGG_2021_Human.gmt']
};
const directionLabel=direction=>({
  all:lng('全部差异基因','All significant genes'),
  up:lng('上调基因','Higher expression'),
  down:lng('下调基因','Lower expression')
})[direction];
function enrichmentSources(){
  const rows=state.result?.rows||[];
  const measured=new Map();
  for(const row of rows)if(row.gene&&!measured.has(row.gene))measured.set(row.gene,row.call);
  const sources=new Map();
  const add=(id,zh,en,whyZh,whyEn,count,input=0,genes=null)=>{
    sources.set(id,{label:lng(zh,en),labels:[zh,en],english:en,why:lng(whyZh,whyEn),count,input,genes});
  };
  const totals={up:0,down:0};
  for(const call of measured.values())if(call==='up'||call==='down')totals[call]++;
  add('all','全部差异基因','All significant genes','找两组之间共同受影响的功能主题。','Find functional themes among genes that differ between groups.',totals.up+totals.down);
  add('up','上调基因','Higher expression','聚焦比较组表达升高的基因。','Focus on genes with higher expression in the comparison group.',totals.up);
  add('down','下调基因','Lower expression','聚焦比较组表达降低的基因。','Focus on genes with lower expression in the comparison group.',totals.down);
  const network=state.networkResult;
  if(network){
    const members=new Map();
    for(const [,name,gene] of cells(network.files.modules).slice(1)){
      if(!gene)continue;
      if(!members.has(name))members.set(name,new Set());
      members.get(name).add(gene);
    }
    for(const [name] of network.modules){
      add('module:'+name,'WGCNA 模块 '+name,'WGCNA module '+name,'解读选定模块的功能。背景为本次构建网络时纳入的已注释基因。','Interpret the selected module against mapped genes used to build the network.',members.get(name)?.size||0);
    }
  }
  const picked=(id,zh,en,whyZh,whyEn,list)=>{
    if(!list?.length)return;
    const canonical=new Map([...measured.keys()].map(g=>[g.toUpperCase(),g]));
    const input=new Set(list.map(g=>String(g).trim().toUpperCase()).filter(Boolean));
    const matched=new Set([...input].map(g=>canonical.get(g)).filter(Boolean));
    add(id,zh,en,whyZh,whyEn,matched.size,input.size,matched);
  };
  const reports=state.advancedReports||{};
  picked('overlap','韦恩图交集基因','Venn overlap genes','解读两份基因列表共有的功能。','Interpret the function of genes shared by both lists.',state.overlap);
  picked('ppi','PPI 枢纽基因（前 20）','Top 20 PPI hubs by degree','查看网络高连接候选基因的功能。','Inspect functions of the most connected candidate genes.',reports.ppi?.rows.slice(1,21).map(row=>row[0]));
  const tf=reports.tf?.rows[1];
  if(tf)picked('tf','首位 TF 的匹配靶基因 · '+tf[0],'Matched targets of top TF '+tf[0],'查看首位 TF 的候选靶基因集中在哪些功能。','Inspect functional themes among candidate targets of the top TF.',tf[2].split(';'));
  const gsea=reports.gsea?.rows[1];
  if(gsea&&gsea[5]<=state.result.alpha)picked('gsea','GSEA 核心基因 · '+gsea[0],'Leading-edge genes from '+gsea[0],'可用不同基因集库探索相关功能，结果基于同一批样本。','Explore related functions using a different library. Results use the same samples.',gsea[6].split(';'));
  return sources;
}
function updateEnrichmentSources(recommended=''){
  const sources=enrichmentSources();
  const current=$('direction').value;
  const preferred=sources.get(recommended)?.count?recommended:sources.has(current)?current:'all';
  options('direction',[...sources].map(([id,item])=>[id,item.label+' ('+size(item.count)+')']),preferred);
  for(const option of $('direction').options)option.disabled=!sources.get(option.value).count;
  if(!sources.get(preferred)?.count){
    const first=[...sources].find(([,item])=>item.count);
    if(first)$('direction').value=first[0];
  }
  describeEnrichmentSource(sources);
}
function describeEnrichmentSource(sources=enrichmentSources()){
  const blocked=$('direction').value==='gsea'?state.advancedReports?.gsea?.library:null;
  for(const option of $('library').options)option.disabled=option.value===blocked;
  if($('library').value===blocked)$('library').selectedIndex=[...$('library').options].findIndex(option=>!option.disabled);
  const source=sources.get($('direction').value);
  if(!source?.count){
    message('oraSourceHint',lng('当前没有可用于富集的已注释基因。','No annotated genes are available for enrichment.'));
    return;
  }
  message('oraSourceHint',source.why+(source.input?lng(
    ` 已匹配当前表达背景中的 ${size(source.count)} / ${size(source.input)} 个基因。`,
    ` ${size(source.count)} / ${size(source.input)} genes match the measured background.`):''));
}
$('direction').addEventListener('change',()=>describeEnrichmentSource());
function oraSourceLabel(o,english=false){
  if(o.sourceLabels)return english?o.sourceLabels[1]:lng(...o.sourceLabels);
  if(o.module)return (english?'WGCNA module ':lng('WGCNA 模块 ','WGCNA module '))+o.module;
  return english?({all:'all significant genes',up:'higher-expression genes',down:'lower-expression genes'})[o.direction]:directionLabel(o.direction);
}
const enrichmentLabel=o=>libraries[o.library][0]+' · '+oraSourceLabel(o);
function invalidateWord(){
  clearDownload($('wordDownload'));
  message('wordStatus','');
}
function renderWordChoices(){
  if(!state.result) return;
  const previous=new Map([...$('wordChoices').querySelectorAll('input')].map(i=>[i.value,i.checked]));
  const choices=[
    ['volcano',lng('差异表达摘要与火山图','Differential expression summary and volcano plot')],
    ['pca',lng('PCA 与椭圆','PCA and ellipses')],
    ...(state.result.heat.length?[['heat',lng('表达热图','Expression heatmap')]]:[]),
    ...(typeof hasSampleQC==='function'&&hasSampleQC()?[['qc',lng('样本相关性质控','Sample correlation QC')]]:[]),
    ...['mr','coloc'].filter(key=>$(key+'Result')&&!$(key+'Result').hidden).map(key=>[key,key==='mr'?'MR':'Coloc']),
    ...(state.networkResult?[['wgcna',lng('WGCNA 模块结果','WGCNA module results')]]:[]),
    ...(state.expressionResult?[['expression',lng('基因表达与相关性','Gene expression and correlation')]]:[]),
    ...Object.keys(state.advancedReports||{}).map(key=>['advanced:'+key,lng(...advancedNames[key])]),
    ...(state.overlap?[['overlap',lng('基因列表交集','Gene list overlap')]]:[]),
    ...[...state.enrichments].map(([key,o])=>[key,enrichmentLabel(o)])
  ];
  $('wordChoices').replaceChildren(...choices.map(([value,name])=>{
    const label=document.createElement('label'), input=document.createElement('input');
    input.type='checkbox';input.value=value;input.checked=previous.get(value)??!['gsea','ppi','tf'].includes(state.enrichments.get(value)?.direction);
    label.append(input,document.createTextNode(name));return label;
  }));
  $('wordOptions').hidden=false;
}
$('wordChoices').onchange=invalidateWord;
$('customRef').oninput=invalidateWord;
function selectOra(key){
  state.ora=state.enrichments.get(key);
  if ($('downloadOraFile')) clearDownload($('downloadOraFile'));
  clearDownload(document.querySelector('[data-plot=pathways]').nextElementSibling);
  renderOra();
}
$('oraHistory').onchange=()=>selectOra($('oraHistory').value);
$('enrich').onclick=()=>action('enrich','oraStatus',async()=>{
  message('oraStatus',lng('正在运行富集…','Running enrichment…'));
  const library=$('library').value,direction=$('direction').value;
  const source=enrichmentSources().get(direction);
  if(!source?.count)throw Error(lng('请选择一个有可匹配基因的基因集。','Select a gene set with matched genes.'));
  if(direction==='gsea'&&library===state.advancedReports?.gsea?.library)throw Error(lng('请选择与 GSEA 不同的基因集库。','Choose a different gene-set library from the original GSEA.'));
  const gmt=await response(libraries[library][1]).then(res=>res.text());
  const module=direction.startsWith('module:')?direction.slice(7):'';
  const networkRows=module&&state.networkResult?cells(state.networkResult.files.modules).slice(1):null;
  if(module&&(!networkRows||!state.networkResult.modules.some(([name])=>name===module)))
    throw Error(lng('请先运行 WGCNA，再选择有效的模块。','Run WGCNA and select an available module.'));
  const rows=networkRows?networkRows.map(([,name,gene])=>({gene,call:name===module?'up':''})).sort((a,b)=>Number(Boolean(b.call))-Number(Boolean(a.call))):source.genes?state.result.rows.map(row=>({gene:row.gene,call:source.genes.has(row.gene)?'up':''})):state.result.rows;
  const ora=overrepresentation(rows,gmt,module||source.genes?'all':direction);
  if (!ora.terms.length) throw Error(lng('没有可用于富集的基因或可匹配的通路。自有数据请使用人类基因符号。','No selected genes or matching terms. Use human gene symbols for uploaded data.'));
  addFlow(['通路富集','Pathway enrichment'],source.label+' → '+ora.count+' '+lng('个输入基因','input genes')+' → '+libraries[library][0]+' · '+ora.terms.filter(t=>t.q<=state.result.alpha).length+' '+lng('条通路通过 FDR','terms passing FDR')+' ≤ '+state.result.alpha);
  const baseKey=library+'-'+direction;
  const fingerprint=source.genes?[...source.genes].sort().join('\t'):'';
  const existing=[...state.enrichments.values()].find(o=>o.library===library&&o.direction===direction&&o.fingerprint===fingerprint);
  const key=existing?.key||(source.genes?baseKey+'-'+(state.enrichments.size+1):baseKey);
  state.enrichments.set(key,{...ora,library,key,module,sourceLabels:source.genes?source.labels:null,direction,fingerprint});
  refreshAdvancedGuides();
  $('oraHistoryLabel').hidden=false;
  options('oraHistory',[...state.enrichments].map(([k,o])=>[k,enrichmentLabel(o)]),key);
  selectOra(key);
  invalidateWord();
  renderWordChoices();
});
function renderOra(){
  const o=state.ora,r=state.result;
  $('oraBody').hidden=false;
  const n=o.terms.filter(t=>t.q<=r.alpha).length;
  message('oraStatus',enrichmentLabel(o)+' · '+lng(
    `输入 ${o.count} 个基因，背景 ${o.size} 个，${n} 个条目 FDR ≤ ${r.alpha}。`,
    `${o.count} input genes, ${o.size} background genes, ${n} terms with FDR ≤ ${r.alpha}.`));
  table('oraTable',[lng('条目','Term'),lng('重叠','Overlap'),lng('背景条目大小','Term size'),'P','FDR'],o.terms.slice(0,15).map(t=>[t.name,t.overlap.length,t.size,fmt(t.p),fmt(t.q)]));
  drawOra(o,$('pathways'),r.alpha);
}
function drawOra(o,canvas,alpha){
  const ctx=frame(canvas,libraries[o.library][0]+' enrichment',`${o.count} selected genes · ${o.size} measured gene symbols · ${oraSourceLabel(o,true)}`);
  const terms=o.terms.filter(t=>t.overlap.length).slice(0,10);
  const score=q=>-Math.log10(Math.max(q,1e-300));
  const max=Math.max(1,...terms.map(t=>score(t.q)));
  const maxHits=Math.max(1,...terms.map(t=>t.overlap.length));
  const left=610,right=1290,top=235,bottom=1210;
  const x=value=>left+(right-left)*value/max;
  ctx.font='26px Arial';
  for(let i=0;i<=4;i++){
    const v=max*i/4,px=x(v);
    ctx.strokeStyle='#e3eaf5';ctx.lineWidth=2;ctx.beginPath();ctx.moveTo(px,top-30);ctx.lineTo(px,bottom);ctx.stroke();
    ctx.textAlign='center';ctx.fillStyle='#51607a';ctx.fillText(v.toFixed(1),px,bottom+42);
  }
  terms.forEach((t,i)=>{
    const y=top+44+i*91,point=x(score(t.q));
    const color=t.q<=alpha?`hsl(${262-63*score(t.q)/max}, 63%, 49%)`:'#94a4bd';
    ctx.fillStyle='#182a47';ctx.textAlign='right';ctx.fillText(t.name,left-26,y+8,left-95);
    ctx.strokeStyle=color;ctx.globalAlpha=.52;ctx.lineWidth=5;ctx.beginPath();ctx.moveTo(left,y);ctx.lineTo(point,y);ctx.stroke();
    ctx.globalAlpha=1;ctx.beginPath();ctx.arc(point,y,8+14*Math.sqrt(t.overlap.length/maxHits),0,Math.PI*2);
    ctx.fillStyle=color;ctx.fill();ctx.strokeStyle='#fff';ctx.lineWidth=3;ctx.stroke();
  });
  ctx.fillStyle='#182a47';ctx.textAlign='center';ctx.font='bold 27px Arial';ctx.fillText('−log₁₀(FDR)',(left+right)/2,1303);
  ctx.font='23px Arial';ctx.fillText('Dot size: overlapping genes   ·   Grey: FDR above cutoff',(left+right)/2,1350);
}
$('downloadOra').onclick=()=>saveTsv('downloadOra',[['term','size','overlap','p_value','FDR','genes'],...state.ora.terms.map(t=>[t.name,t.size,t.overlap.length,t.p,t.q,t.overlap.join(';')])],state.ora.key+'.tsv');

const historyKey='transcriptomeHistory';
let sessionHistory=[];
function saveHistory(rows){
  sessionHistory=rows;
  try {localStorage.setItem(historyKey,JSON.stringify(rows));}
  catch { /* Keep history for the current page if storage is unavailable. */ }
}
function readHistory(){
  return sessionHistory;
}
function trimHistory(rows){
  const beginning=Date.now()-30*86400000;
  return [...rows.filter(row=>row.pinned),...rows.filter(row=>!row.pinned && Date.parse(row.at)>=beginning).slice(0,50)];
}
try {
  const saved=JSON.parse(localStorage.getItem(historyKey)||'[]');
  if(Array.isArray(saved)) saveHistory(trimHistory(saved.filter(row=>row && Number.isFinite(Date.parse(row.at))).map(row=>({...row,id:row.id||crypto.randomUUID()}))));
} catch { /* Unavailable storage does not prevent analysis. */ }
function remember(){
  const {ref,test,method,version,rows,up,down,alpha,effect}=state.result;
  const latest={id:crypto.randomUUID(),source:state.source,at:new Date().toISOString(),ref,test,method,version,tested:rows.length,up,down,alpha,effect};
  saveHistory(trimHistory([latest,...readHistory()]));
  renderHistory();
}
function renderHistory(){
  const history=readHistory();
  $('historyTable').replaceChildren();
  if(!history.length)return;
  table('historyTable',[lng('时间','Time'),lng('来源','Source'),lng('比较组 / 参照组','Contrast'),lng('方法','Method'),'FDR','|log₂FC|',lng('通过阈值','Passing'),lng('保留','Keep')],history.map(h=>{
    const button=document.createElement('button');
    button.className='secondary';
    button.textContent=h.pinned?lng('取消置顶','Unpin'):lng('置顶','Pin');
    button.setAttribute('aria-pressed',String(Boolean(h.pinned)));
    button.onclick=()=>{
      const next=history.map(row=>row.id===h.id?{...row,pinned:!row.pinned}:row);
      saveHistory(trimHistory(next.sort((a,b)=>Date.parse(b.at)-Date.parse(a.at))));
      renderHistory();
    };
    return [new Date(h.at).toLocaleString(),h.source,h.test+' / '+h.ref,h.method+' '+h.version,h.alpha,h.effect,h.up+h.down,button];
  }));
}

async function lookupReference(input) {
  const match=input.match(/^(?:https?:\/\/pubmed\.ncbi\.nlm\.nih\.gov\/)?(\d{1,9})\/?$/i);
  if (match) {
    const data=await response('https://www.ebi.ac.uk/EuropePMC/webservices/rest/search?format=json&query='+encodeURIComponent('EXT_ID:'+match[1]+' AND SRC:MED')).then(r=>r.json());
    const ref=data.resultList.result[0];
    if(ref?.pmid===match[1]) return `${ref.authorString||''} ${ref.title} ${ref.journalTitle||''}. ${ref.pubYear||''}. PMID: ${ref.pmid}. https://pubmed.ncbi.nlm.nih.gov/${ref.pmid}/`;
  } else {
    const doi=input.replace(/^https?:\/\/(?:dx\.)?doi\.org\//i,'');
    if (/^10\.\d{4,9}\/\S+$/.test(doi)) {
      const item=(await response('https://api.crossref.org/works/'+encodeURIComponent(doi)).then(r=>r.json())).message;
      if(item?.DOI) return `${item.title?.[0]||item.DOI}. https://doi.org/${item.DOI}`;
    }
  }
  throw Error(lng('未能核验文献，请检查 DOI 或 PubMed 编号。','Reference verification failed. Check the DOI or PMID.'));
}
$('word').onclick=()=>action('word','wordStatus',async()=>{
  clearDownload($('wordDownload'));
  message('wordStatus',lng('正在编排英文手稿…','Preparing the English manuscript…'));
  const r=state.result,example=state.source==='GSE15605',isGeo=/^GSE\d+$/.test(state.source);
  const papersList=[];
  const cite=key=>{if(!papersList.includes(papers[key])) papersList.push(papers[key]);return '['+(papersList.indexOf(papers[key])+1)+']';};
  const source=state.tcga?`Public STAR TPM expression for ${state.source} was obtained from ${state.tcgaProvider==='gdc'?'the NCI Genomic Data Commons STAR quantification files (https://api.gdc.cancer.gov)':'the UCSC Xena GDC Hub (https://gdc.xenahubs.net)'}. Protein-coding genes were retained. Primary Solid Tumor (01) and Solid Tissue Normal (11) were assigned using TCGA sample codes. One sample per participant was retained, giving priority to normal tissue when both were present.`:isGeo?`The processed series matrix was obtained from the Gene Expression Omnibus (${state.source}; ${geoUrl(state.source)}) ${cite('geo')}.`:
    'A user-provided tab-separated expression matrix and confirmed sample labels were used.';
  const supplement=state.tcga?' Expression was supplied as log2(TPM + 1). The coefficient estimates the difference on that transformed scale.'+(state.tcgaProvider==='gdc'?' Up to 20 participants per group were selected evenly across sorted participant barcodes.'+(state.tcgaFailed?` ${state.tcgaFailed} sample files failed to load and were excluded.`:''):''):state.geoFiles.length?' GEO input files: '+state.geoFiles.join(', ')+'.':'';
  const design=`The comparison included ${r.nB} ${r.test} samples and ${r.nA} ${r.ref} samples. The log2 fold change was defined as the comparison group relative to the reference group.`;
  const method=r.method==='voom'?`Raw integer counts were analyzed using limma ${r.version} with voom precision weights ${cite('voom')}. Genes with total counts below 10 were removed. Library sizes were calculated before filtering, and PCA and heatmaps used voom log2 counts per million.`:
    r.method==='limma'?`Differential expression was tested using limma ${r.version} linear models and empirical Bayes moderation ${cite('limma')}. The input consisted of normalized log2 expression.`:
    `DESeq2 ${r.version} was applied to raw integer counts with a group-only negative binomial model ${cite('DESeq2')}. Features with total counts below 10 were excluded before fitting. PCA and heatmaps used log2 normalized counts plus one.`;
  const stats=`Benjamini–Hochberg correction was applied ${cite('bh')}. Features met the analysis threshold when adjusted P ≤ ${r.alpha} and absolute log2 fold change ≥ ${r.effect}. Rows missing finite measurements in selected samples or finite test statistics were excluded from the reported table.`;
  const selected=new Set([...$('wordChoices').querySelectorAll('input:checked')].map(i=>i.value));
  if(!selected.size) throw Error(lng('请至少选择一项结果。','Select at least one result.'));
  const figures=[],figureGroups=new Map(),result=[];
  const heading=(section,title)=>section.push({heading:title});
  const figure=(canvas,legend,group)=>{
    let entry=group?figureGroups.get(group):null;
    if(!entry){
      entry={number:figures.length+1,panels:[]};
      figures.push(entry);
      if(group)figureGroups.set(group,entry);
    }
    entry.panels.push({canvas,legend});
    return `Figure ${entry.number}`;
  };
  const methods=[];
  heading(methods,'Data source and differential expression');
  methods.push(source+supplement,design,method,stats);
  heading(result,'Differential expression and sample structure');
  const mainResult=`Among ${size(r.rows.length)} tested features, ${size(r.up)} had higher expression and ${size(r.down)} had lower expression in ${r.test} at the selected thresholds.`;
  if(selected.has('volcano')){
    const labelRows=state.volcanoLabels.filter(label=>state.renderedVolcanoLabels.includes(label.id))
      .map(label=>({...r.rows.find(row=>row.id===label.id),label:label.label}));
    const labeled=labelRows.length?' User-selected labels: '+labelRows.map(row=>row.label).join(', ')+'.':'';
    const name=figure($('volcano'),`Volcano plot for ${r.test} versus ${r.ref}. Dashed lines indicate the selected effect-size and adjusted P thresholds.`+labeled,'differential');
    const top=r.rows[0];
    result.push(mainResult+` The volcano plot summarizes the comparison (${name}). The feature with the smallest nominal P value was ${top.id}${top.gene && top.gene!==top.id?' ('+top.gene+')':''} (log2 fold change ${fmt(top.fc)}, FDR ${fmt(top.q)}).`);
    if(labelRows.length) {
      methods.push('Selected features were labeled for visual inspection. When multiple probes matched a gene symbol, the probe with the lowest nominal P value was used.');
      result.push(`The user-selected features annotated in ${name} were ${labelRows.map(row=>`${row.label}${row.label===row.id?'':' ['+row.id+']'} (log2FC ${fmt(row.fc)}, adjusted P ${fmt(row.q)}; ${row.call==='up'?'higher expression':row.call==='down'?'lower expression':'below the combined significance threshold'})`).join('; ')}.`);
    }
  }
  if(!selected.has('volcano'))result.push(mainResult);
  if(selected.has('pca')){
    methods.push('Principal component analysis was used to summarize between-sample variation '+cite('pca')+'.');
    const mode=$('ellipseMode').value,description=ellipseDescription(mode);
    const ellipseMethod=mode==='mean'?' Hotelling T² confidence regions used sample covariance and the F distribution.':mode==='samples'?' Sample distribution ellipses used sample covariance and the 95th percentile of χ² with two degrees of freedom.':'';
    methods.push('Principal component analysis used unscaled, centered expression for up to 500 features selected by variance.'+ellipseMethod);
    const name=figure($('pca'),'Sample PCA.'+(description?' The '+description+' is shown where estimable.':''),'differential');
    result.push(`The first two principal components accounted for ${r.pct[0].toFixed(1)}% and ${r.pct[1].toFixed(1)}% of PCA input variance, respectively (${name}).`);
  }
  if(selected.has('heat')){
    const counts=heatText(r);
    methods.push('Row-standardized expression was displayed as a heatmap '+cite('heat')+'. Up to ten significant features in each direction were selected by adjusted P value, breaking ties by nominal P value and retaining the best-ranked feature per unambiguous gene symbol.');
    const name=figure($('heat'),'Row-standardized expression of the top significant upregulated and downregulated features. Colors are limited to −2 to +2.','differential');
    result.push(`The heatmap shows ${counts.up} upregulated and ${counts.down} downregulated features passing the current significance and effect-size thresholds (${name}).`);
  }
  const included=[...state.enrichments].filter(([key])=>selected.has(key)).map(([,value])=>value);
  if(included.length){
    heading(methods,'Gene-set overrepresentation');
    methods.push(`One-sided hypergeometric tests used the selected gene-set libraries distributed by Enrichr ${cite('enrichr')}. P values were BH adjusted within each library and gene-list run.`);
  }
  if(included.some(o=>!o.module))methods.push('For enrichment outside WGCNA modules, the background consisted of tested features with mapped gene symbols. Differential lists retained the probe with the lowest nominal P per gene. Lists from prior results were restricted to measured gene symbols.');
  if(included.some(o=>o.module))methods.push('For module enrichment, unique mapped symbols in the selected module were tested against all mapped genes used to construct that co-expression network.');
  const oraReferences=new Set(included.map(o=>o.library));
  for(const [keys,description,reference] of [
    [['kegg'],'KEGG pathway definitions','kegg'],
    [['bp','mf','cc'],'Gene Ontology annotations','go'],
    [['hallmark'],'Gene sets from the MSigDB Hallmark 2020 collection','hallmark']
  ])if(keys.some(key=>oraReferences.has(key)))methods.push(description+' were used '+cite(reference)+'.');
  const writeOra=(phase,title,grouper)=>{
    const entries=included.filter(phase);
    if(!entries.length)return;
    heading(result,title);
    for(const o of entries){
      const library=libraries[o.library][0],list=oraSourceLabel(o,true);
      const canvas=document.createElement('canvas');
      canvas.width=canvas.height=1440;
      drawOra(o,canvas,r.alpha);
      const name=figure(canvas,`${library} overrepresentation for ${list}. Dots show −log10 adjusted P values and their sizes indicate overlap counts.`,grouper(o));
      const significant=o.terms.filter(t=>t.q<=r.alpha).sort((a,b)=>a.q-b.q);
      const leads=significant.slice(0,2).map(t=>`${t.name} (${t.overlap.length} shared genes, FDR ${fmt(t.q)})`).join(' and ');
      result.push(`${library} overrepresentation tested ${o.count} genes from ${list} against ${o.size} background genes. `+
        (significant.length?`${significant.length} terms met FDR ≤ ${r.alpha}; the leading terms were ${leads}`:`No terms met FDR ≤ ${r.alpha}`)+
        (['gsea','ppi','tf','overlap'].includes(o.direction)?'. This analysis characterizes a derived list from the same cohort':'')+` (${name}).`);
    }
  };
  const advanced=Object.fromEntries(Object.entries(state.advancedReports||{}).filter(([key])=>selected.has('advanced:'+key)));
  const writeAdvanced=(key,title,transition='')=>{
    const report=advanced[key];
    if(!report)return;
    heading(methods,title);
    methods.push(report.method+' '+cite(report.reference||key));
    heading(result,title);
    const label=figure($(key+'AdvancedPlot'),advancedNames[key][1]+'. '+report.caption,['gsva','immune'].includes(key)?key:undefined);
    if(key==='deletion'&&report.extra)figure($('deletionEnrichmentPlot'),'Overrepresentation among the top 20 genes by lost network weight.');
    if(key==='gsva'){
      figure($('gsvaHeatmap'),'Row-standardized GSVA scores for up to 15 pathways, with samples arranged by group. The color scale is clipped at ±2.','gsva');
      figure($('gsvaBoxplots'),'Raw GSVA scores for up to three pathways with the largest absolute mean differences. Points are samples, boxes show the interquartile range and whiskers extend to observations within 1.5 interquartile ranges.','gsva');
    }
    if(key==='immune'){
      figure($('immuneHeatmap'),'Row-standardized sample-level scores for immune and stromal signatures. Missing values are shown in gray, and scores are clipped at ±2.','immune');
      figure($('immuneBoxplots'),'Raw scores for up to three signatures with the largest absolute mean differences. Points are samples, boxes show IQR and whiskers extend to observations within 1.5 IQRs.','immune');
    }
    result.push((transition?transition+' ':'')+report.summary[1].replace(/\.$/,'')+` (${label}).`);
  };
  if(selected.has('qc')&&hasSampleQC()){
    methods.push(`Sample correlation quality control used pairwise Spearman correlations ${cite('spearman')} over ${qcReport.features} variable complete features. Group-level summaries used within- and between-group medians.`);
    const name=figure($('sampleQCPlot'),'Pairwise Spearman sample correlations, annotated by group.');
    result.push(`Sample correlations were reviewed across ${qcReport.rows.length} samples (${name}).`);
  }
  writeOra(o=>['all','up','down'].includes(o.direction),'Functional themes in the differential gene lists',()=>'de-ora');
  writeAdvanced('gsea','Pathway enrichment across the full ranked contrast',
    'To assess whether coordinated expression changes extended beyond the differential gene cutoff, we tested the full ranked list of mapped genes.');
  writeAdvanced('gsva','Sample-wise gene set variation analysis');
  writeAdvanced('pathwayScores','Pathway scores across individual samples',
    'Sample-level scores were used to examine the distribution underlying the group comparison.');
  writeAdvanced('immune','Immune and stromal signatures',
    'We examined immune and stromal marker programs as potential contributors to the bulk expression contrast.');
  if(selected.has('wgcna')&&state.networkResult){
    const net=state.networkResult;
    heading(methods,'Co-expression analysis');
    heading(result,'Co-expression modules and their relationship to the contrast');
    methods.push(`A signed weighted co-expression network ${cite('wgcna')} was constructed in browser-based R from ${net.total} variable features on the ${net.scale} scale. Pearson correlations were converted to signed adjacency using soft power β = ${net.power}. Average-linkage clustering of topological-overlap dissimilarity was followed by hybrid dynamic tree cutting ${cite('dynamicTree')} (minimum module size ${net.minSize}, deepSplit = 2). Module eigengenes were the first principal components of standardized module expression.`);
    const networkFigure=figure($('networkPowerPlot'),'Signed scale-free fit and mean connectivity across tested powers. The chosen power is highlighted.','wgcna');
    figure($('networkTree'),'Gene clustering dendrogram and aligned module colors. Gray denotes unassigned features.','wgcna');
    if(!$('networkTraitPanel').hidden)figure($('networkTrait'),'Pearson correlations of module eigengenes with the selected binary comparison.','wgcna');
    if(!$('networkHeatPanel').hidden)figure($('networkHeat'),'Module eigengene scores by sample, standardized within each displayed module.','wgcna');
    const modules=net.modules.map(([name,count])=>`${name} (n = ${count})`).join(', ');
    const trait=net.trait?.[0];
    if(trait)methods.push('Module eigengenes were related to the binary group indicator by Pearson correlation.');
    result.push(`WGCNA assigned ${net.total-net.unassigned} of ${net.total} features to ${net.modules.length} co-expression modules${net.samples?` across ${net.samples} samples represented in the eigengene matrix`:''}. ${net.unassigned} features were unassigned (grey). ${modules?'Module sizes were '+modules+'.':''}`+
      (trait?` ${trait[0]} had the largest absolute eigengene–group correlation (r = ${fmt(trait[1])}, n = ${trait[2]}).`:'')+
      ` (${networkFigure})`);
  }
  writeOra(o=>Boolean(o.module),'Functional annotation of co-expression modules',o=>'ora-module:'+o.module);
  if(selected.has('overlap')&&state.overlap){
    const info=state.overlapInfo;
    const source=info?.module?`the significant differential genes and WGCNA module ${info.module}`:'the two submitted gene lists';
    heading(result,'Gene-list overlap');
    methods.push(`Case-insensitive symbol matching was used to intersect ${source} after deduplication.`);
    const name=figure($('venn'),`Schematic Venn diagram of unique gene symbols in ${source}.`);
    result.push(`The intersection of ${source} comprised ${state.overlap.length} unique gene symbols${info?` from lists containing ${info.a} and ${info.b} entries, respectively`:''} (${name}).`);
  }
  writeOra(o=>o.direction==='overlap','Functional annotation of the shared genes',()=>'ora-overlap');
  writeAdvanced('ppi','Interaction network and hub prioritization',
    'We used the significant differential genes as an entry point to prioritize candidates supported by known protein associations.');
  writeOra(o=>o.direction==='ppi','Functional annotation of PPI hubs',o=>'ora:'+o.sourceLabels?.[1]);
  writeAdvanced('prediction','Internal validation of group classifiers');
  writeAdvanced('deletion','Co-expression network node deletion');
  writeAdvanced('tf','Curated transcription factor–target relationships',
    'To explore possible upstream regulation, we screened the candidate differential genes for curated TF–target links.');
  writeOra(o=>o.direction==='tf','Functional annotation of matched TF targets',o=>'ora:'+o.sourceLabels?.[1]);
  if(selected.has('expression')&&state.expressionResult){
    const e=state.expressionResult;
    heading(result,'Expression of candidate genes');
    methods.push(`Expression was summarized within the selected contrast on the ${e.scale} scale. Where two features were selected, Pearson correlation was calculated across the contrast samples.`);
    result.push(e.summary+(e.plot?' ('+figure($('expressionCorrelation'),'Paired sample expression, colored by group. '+(e.fit?'The line is a pooled ordinary least-squares fit.':''))+').':''));
  }
  writeOra(o=>o.direction==='gsea','Exploratory annotation of GSEA leading-edge genes',o=>'ora:'+o.sourceLabels?.[1]);
  if(selected.has('mr')&&!$('mrResult').hidden&&geneticResults.mr){
    heading(result,'Genetic association from Mendelian randomization');
    const row=geneticResults.mr.summary[1],method=row[0];
    methods.push(`Aligned SNP associations were analyzed using ${method}, with an F cutoff of ${row[9]} ${cite('mr')}.`);
    const name=figure($('mrPlot'),'Genetic effect estimates and 95% confidence intervals.','mr');
    for(const [suffix,caption] of [['Scatter','Instrument effects for exposure and outcome.'],['Funnel','Funnel plot of individual instrument estimates.'],['LeaveOneOut','Leave-one-out IVW sensitivity analysis.']])
      if(!$('mr'+suffix+'Box').hidden)figure($('mr'+suffix),caption,'mr');
    result.push(`MR included ${row[1]} instruments with an estimate of ${fmt(row[2])} (95% CI ${fmt(row[4])} to ${fmt(row[5])}, P = ${fmt(row[6])}; ${name}).`);
  }
  if(selected.has('coloc')&&!$('colocResult').hidden&&geneticResults.coloc){
    heading(result,'Regional genetic colocalization');
    const row=geneticResults.coloc.summary[5];
    methods.push(`Bayesian single-causal-variant colocalization was performed with priors p1 = ${row[4]}, p2 = ${row[5]}, and p12 = ${row[6]} ${cite('coloc')}.`);
    const name=figure($('colocPlot'),'Posterior probability for each colocalization hypothesis.','coloc');
    figure($('colocRegionPlot'),'Regional Manhattan plot showing association P values by chromosomal position in both traits for matched variants.','coloc');
    result.push(`The posterior probability for a shared signal was ${fmt(row[2])} across ${row[3]} matched variants (${name}).`);
  }
  const figs=figures.map(({number,panels})=>'Figure '+number+'. '+(panels.length===1?panels[0].legend:
    panels.map(({legend},i)=>'('+figurePanelLetter(i)+') '+legend).join(' ')));
  const discussion=[];
  if(example){
    discussion.push(`The original GSE15605 study reported higher HMGA2 expression in primary melanoma and metastases than in normal skin ${cite('source')}. This comparison reuses GSE15605 samples, so agreement with that report would reflect reanalysis of the same cohort. Independent genomic profiling has shown transcriptomic heterogeneity among cutaneous melanomas, including immune-enriched profiles linked to lymphocyte infiltration ${cite('context')}.`);
    const hmga=r.rows.find(g=>g.gene==='HMGA2');
    if(hmga && selected.has('volcano')) discussion.push(`The most significant annotated HMGA2 probe in this comparison was ${hmga.id} (log2 fold change ${fmt(hmga.fc)}, FDR ${fmt(hmga.q)}). Bulk tissue expression can reflect differences in tumor purity and cell composition.`);
  } else if($('customRef').value.trim()) {
    papers.custom=await lookupReference($('customRef').value.trim());
    discussion.push(`The user-supplied study ${cite('custom')} provides a starting point for contextual comparison. Review its design and reported findings before drawing conclusions about agreement.`);
  }
  const gsea=advanced.gsea;
  const gseaTop=gsea?.rows.slice(1).find(row=>row[5]<=r.alpha);
  const oraTop=included.filter(o=>['all','up','down'].includes(o.direction)).flatMap(o=>o.terms).filter(t=>t.q<=r.alpha).sort((a,b)=>a.q-b.q)[0];
  const lead=gseaTop?`${gseaTop[0]} was enriched toward the ${gseaTop[3]>0?r.test:r.ref} end of the gene ranking (NES ${fmt(gseaTop[3])})`:oraTop?`${oraTop.name} was a leading theme in the differential gene lists`:'';
  discussion.unshift(`In this comparison, ${size(r.up+r.down)} of ${size(r.rows.length)} tested features met both thresholds. `+
    (lead?lead+'. The pathway signal summarizes coordinated expression differences within the cohort.':'The analysis characterizes expression differences under the specified group-only model.'));
  if(state.source==='TCGA-BLCA'){
    discussion.push(`Prior TCGA profiling identified expression subtypes in muscle-invasive bladder cancer ${cite('blca')}. The tumor–normal contrast pools tumors without stratifying by subtype. This published TCGA analysis provides disease context and may overlap with the present samples.`);
  }
  if(included.some(o=>['gsea','ppi','tf','overlap'].includes(o.direction))){
    discussion.push(`Enrichment of derived gene lists was used for functional annotation. These lists were selected from the current data or their network results; repeated terms across such analyses should be interpreted as related observations from the same cohort.`);
  }
  if(advanced.immune){
    const row=advanced.immune.rows[1];
    discussion.push(`${row[0]} showed the largest absolute mean signature difference (comparison − reference = ${fmt(row[7])}). Bulk marker profiles ${cite(advanced.immune.reference)} can reflect either shifts in tissue composition or altered transcription within cell populations. Measurements that resolve cell types could distinguish these explanations.`);
  }
  if(advanced.ppi||advanced.tf||selected.has('wgcna')){
    const context=[];
    if(selected.has('wgcna'))context.push('co-expression modules '+cite('wgcna'));
    if(advanced.ppi)context.push('STRING hubs such as '+advanced.ppi.rows[1][0]+' '+cite('ppi'));
    if(advanced.tf)context.push('curated targets of '+advanced.tf.rows[1][0]+' '+cite('tf'));
    discussion.push(`We prioritized candidates using ${context.join(', ')}. These analyses are exploratory and can inform targeted follow-up in the study tissue.`);
  }
  if(selected.has('mr')||selected.has('coloc'))discussion.push('Genetic estimates address a separate question about inherited variation and depend on tissue relevance, instrument validity, and locus coverage. Their interpretation should account for differences between the genetic study populations and the expression cohort.');
  discussion.push(`This exploratory group-only analysis did not adjust for covariates, pairing, or batch effects.`+
    (state.tcga&&state.tcgaProvider==='gdc'?' The GDC import sampled at most 20 participants per group; the estimates describe this subset.':'')+
    ' A separate cohort with comparable tissue and sampling is needed to assess reproducibility.');
  const title=`Differential transcriptomic profiles of ${r.test} and ${r.ref}${state.tcga?' in '+state.source:''}`;
  const abstractResults=mainResult+(lead?' '+lead+'.':'');
  const doc=await docx([[title],['Abstract',`Objective. To characterize transcriptomic differences between ${r.test} and ${r.ref}.`,`Methods. We compared ${r.nB} comparison samples with ${r.nA} reference samples using ${r.method}. The analysis used an adjusted P cutoff of ${r.alpha} and an absolute log2 fold-change cutoff of ${r.effect}.`,`Results. ${abstractResults}`,'Conclusion. The observed patterns motivate follow-up in independently collected data.'],
    ['Methods',...methods],['Results',...result],['Discussion',...discussion],...(figs.length?[['Figure Legends',...figs]]:[]),
    ['References',...papersList.map((p,i)=>`[${i+1}] ${p}`)]],figures);
  showDownload($('wordDownload'),new File([doc],`${isGeo||state.tcga?state.source:'transcriptome'}_manuscript.docx`,{type:doc.type}),lng);
  message('wordStatus',lng('Word 初稿已生成。','The Word draft is ready.'));
});

const translations = new Map([
 ['PCA 椭圆类型','PCA ellipse type'],['95% 样本分布','95% sample distribution'],['95% 组均值置信区间','95% confidence region for group means'],['不显示椭圆','Hide ellipses'],

 ['TCGA 肿瘤转录组','TCGA cancer transcriptomics'],['GEO 转录组','GEO transcriptomics'],
 ['TCGA 项目编号','TCGA project ID'],['加载项目','Load project'],['更多导入方式','More import options'],
 ['LIHC 和 ESCA 使用站点内置的公开表达矩阵。其他项目从 GDC 获取，每组最多 20 个样本。','LIHC and ESCA use bundled public expression matrices. Other projects load up to 20 samples per group from GDC.'],
 ['公开来源：UCSC Xena GDC Hub 的 STAR TPM 矩阵。加载肝癌队列，或下载其他癌种的原始 Xena 文件后导入。','Public STAR TPM matrices from the UCSC Xena GDC Hub. Load the liver cancer cohort or download and import another project’s Xena file.'],
 ['加载 TCGA-LIHC 肝癌','Load TCGA-LIHC liver cancer'],['其他 TCGA 项目','Other TCGA projects'],
 ['下载所选项目的 Xena 矩阵','Download the selected Xena matrix'],
 ['导入 Xena STAR TPM 文件','Import Xena STAR TPM file'],['导入 TCGA','Import TCGA'],

 ['差异分析图表','Differential expression figures and table'],['基因列表 A','Gene list A'],['基因列表 B','Gene list B'],['基因交并集（韦恩图）','Gene sets (Venn diagram)'],['通路富集','Pathway enrichment'],['基因表达与相关性','Expression and correlation'],['历史','History'],

 ['从样本分组、差异分析到图件与英文手稿。','From sample grouping and differential analysis to figures and an English manuscript.'],
 ['GEO 数据类型查询','GEO data type lookup'],['输入或询问一个 GSE 编号，判断数据类型和分析范围。','Ask about a GEO accession to check its data type and analysis compatibility.'],
 ['你的问题','Your question'],['查询','Check'],
 ['等待分析结果','Waiting for results'],['在左侧导入数据、确认样本分组后运行差异分析。火山图、PCA 和热图会显示在这里。','Import data, confirm groups, and run differential analysis. The volcano plot, PCA, and heatmap will appear here.'],
 ['前往数据导入','Go to data import'],

 ['我已核对样本分组和比较方向','I checked the sample groups and contrast direction'],
 ['通路富集设置','Pathway enrichment settings'],

 ['分析助手','Analysis assistant'],['用一句话设置图件或准备下一步分析。助手在当前浏览器执行内置指令。','Describe how to customize a figure or prepare the next analysis. The assistant runs built-in commands in this browser.'],
 ['你想调整什么？','What would you like to adjust?'],['发送','Send'],
 ['未置顶记录保留最近 30 天、最多 50 条。置顶记录保留到你取消置顶。只保存运行摘要与参数。','Keeps up to 50 unpinned runs from the past 30 days. Pinned runs stay until unpinned. Stores summaries and settings only.'],

 ['下一步想做什么？','What would you like to do next?'],
 ['选择要用于富集的基因集与数据库。','Choose a gene set and enrichment library.'],
 ['用于富集的基因','Genes for enrichment'],['富集数据库','Enrichment library'],
 ['前往英文手稿','Go to manuscript'],['查看已完成的富集','View completed enrichment runs'],
 ['选择写入初稿的结果','Choose results to include'],
 ['转录组分析工作台','Transcriptome Workbench'],['从表达矩阵到论文初稿','From expression matrix to manuscript'],
 ['确认样本与比较方向，计算差异表达，探索通路并导出可编辑的英文 Word 初稿。','Confirm samples and contrast direction, test for differential expression, explore pathways, and export an editable Word draft.'],
 ['数据导入','Import data'],['比较设置','Comparison setup'],['分析结果','Results'],['英文手稿','Manuscript'],
 ['载入 GEO 示例','Load GEO example'],['查看数据来源','View dataset'],['或输入 GEO 编号','Or enter a GEO accession'],['从 GEO 下载','Download from GEO'],['分组元数据字段','Grouping metadata field'],
 ['导入自己的矩阵','Import your matrix'],['TSV，首列为基因或探针 ID，其余列为样本。支持已归一化 log₂ 表达值或原始整数 counts。','TSV with feature IDs in the first column and sample IDs in the remaining columns. Use normalized log₂ expression or raw integer counts.'],
 ['表达矩阵','Expression matrix'],['样本表','Sample metadata'],['可选 · sample / group 两列','Optional · sample and group columns'],['读取文件','Read files'],
 ['导入数据后可核对样本组别。','Import data to review sample groups.'],['分析方法','Analysis method'],['参照组','Reference'],['比较组','Comparison'],
 ['FDR 阈值','FDR cutoff'],['最小 |log₂FC|','Minimum |log₂FC|'],['核对或修改样本组别','Review and edit sample groups'],
 ['使用真实 R 包进行独立样本比较，采用 Benjamini–Hochberg 校正。','Independent-group comparisons use R packages with Benjamini–Hochberg correction.'],['运行差异分析','Run differential analysis'],
 ['完成两组比较后在这里查看图表并选择下一步。','Complete a two-group comparison to view figures and choose the next analysis.'],['样本 PCA 与表达热图','Sample PCA and heatmap'],['差异分析表','Differential expression table'],
 ['下载全部差异结果（TSV）','Download all differential results (TSV)'],['基因列表交集','Gene list intersection'],['粘贴基因符号','Paste gene symbols'],['比较交集','Find intersection'],['下载交集（TSV）','Download overlap (TSV)'],
 ['Hallmark 通路富集','Hallmark pathway enrichment'],['基于基因符号与通过差异阈值的基因，进行单侧过度代表性分析。可选全部、上调或下调。','One-sided overrepresentation analysis based on significant genes with symbols. Select all, higher, or lower expression.'],
 ['全部差异基因','All significant genes'],['上调基因','Higher expression'],['下调基因','Lower expression'],['运行富集','Run enrichment'],['下载全部通路结果（TSV）','Download all pathway results (TSV)'],
 ['英文 Word 初稿','English Word draft'],['含 Abstract、Methods、Results、Discussion、Figure Legends 和 References。根据本次运行写入阈值、样本数、分析结果和图件。','Includes Abstract, Methods, Results, Discussion, Figure Legends, and References with settings, sample counts, results, and figures from this run.'],
 ['自有数据的 Discussion 参考文献（可选）','Discussion reference for your dataset (optional)'],['生成 Word 文件','Generate Word file'],
 ['本浏览器的分析记录','Analysis history in this browser'],['仅保留运行摘要与参数。','Stores run summaries and parameters.'],['基于浏览器计算 · 上传文件在当前页面处理','Browser-based computing · uploaded files are processed on this page']
]);
const textTranslations=[];
const walker=document.createTreeWalker(document.body,NodeFilter.SHOW_TEXT);
while(walker.nextNode()){
  const node=walker.currentNode,zh=node.nodeValue.trim();
  if(translations.has(zh)) textTranslations.push([node,node.nodeValue,node.nodeValue.replace(zh,translations.get(zh))]);
}
$('language').onclick=()=>{
  const english=document.documentElement.lang!=='en';
  document.documentElement.lang=english?'en':'zh-CN';
  document.title=english?'Transcriptome Workbench':'转录组分析工作台';
  for(const [node,zh,en] of textTranslations) node.nodeValue=english?en:zh;
  $('language').textContent=english?'中文':'English';
  if(state.samples){sampleGroups(true);$('geoGroup').options[0].textContent=lng('请选分组字段','Choose a metadata field');}
  if(state.result)renderResults();
  if($('enrichmentPanel').open)updateEnrichmentSources();
  if(state.ora){options('oraHistory',[...state.enrichments].map(([k,o])=>[k,enrichmentLabel(o)]),state.ora.key);renderOra();}
  renderWordChoices();
  renderHistory();
};
renderHistory();
