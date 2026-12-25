'use strict';
// This available-in-browser check never substitutes for the fitted Python/R analyses.
async function* textLines(file){
  let bytes=file.stream();
  if(file.name.endsWith('.gz'))bytes=bytes.pipeThrough(new DecompressionStream('gzip'));
  const text=bytes.pipeThrough(new TextDecoderStream('utf-8',{fatal:true})).getReader();
  let remainder='';
  try{
    while(true){
      const {value,done}=await text.read();
      if(done)break;
      const lines=(remainder+value).split('\n');
      remainder=lines.pop();
      for(const row of lines)if(row.length)yield row.replace(/\r$/,'');
    }
    if(remainder)yield remainder.replace(/\r$/,'');
  }finally{await text.cancel()}
}
async function inspectCounts(files,meta,limits){
  const stats=[], observed=new Set(), symbols=new Set();
  const isMito=id=>/^MT[-.]/i.test(id);
  let rows=0, lastPause=performance.now();
  function addCells(names){
    for(const id of names){
      if(!id||observed.has(id)||!meta.has(id))throw Error('重复条码或细胞表中找不到 '+id);
      observed.add(id);stats.push({group:meta.get(id),counts:0,genes:0,mt:0});
    }
    if(stats.length!==meta.size)throw Error('计数矩阵与细胞表的条码数量不同。');
  }
  function count(cell,n,mt){
    if(!cell||!Number.isSafeInteger(n)||n<0)throw Error('请检查细胞索引和非负整数计数。');
    if(n){cell.counts+=n;cell.genes++;if(mt)cell.mt+=n}
  }
  const pause=async()=>{
    el('qcResult').textContent='已读入 '+fmt(rows)+' 行…';
    await new Promise(resolve=>setTimeout(resolve,1));
    lastPause=performance.now();
  };
  if(files.length===1&&/\.tsv(\.gz)?$/i.test(files[0].name)){
    for await(const row of textLines(files[0])){
      const values=row.split('\t');
      if(!stats.length){addCells(values.slice(1));continue}
      const gene=values[0];
      if(!gene||symbols.has(gene))throw Error('重复或空的基因 ID '+gene);
      if(values.length!==stats.length+1)throw Error('列数不一致，请检查 '+gene);
      symbols.add(gene);rows++;
      const mt=isMito(gene);
      for(let j=1;j<values.length;j++)count(stats[j-1],values[j].trim()?Number(values[j]):NaN,mt);
      if(performance.now()-lastPause>130)await pause();
    }
  }else{
    const source=Object.fromEntries(files.map(f=>[f.name.replace(/\.gz$/,''),f]));
    const barcodes=source['barcodes.tsv'], features=source['features.tsv']||source['genes.tsv'], matrix=source['matrix.mtx'];
    if(!barcodes||!features||!matrix)throw Error('请同时选择 10x 目录的三个文件。');
    const names=[],genes=[];
    for await(const row of textLines(barcodes))names.push(row.split('\t')[0]);
    addCells(names);
    for await(const row of textLines(features)){
      const [id,symbol,type]=row.split('\t');
      const include=!type||type==='Gene Expression';
      if(include)symbols.add(id);
      genes.push(include?isMito(symbol||id):null);
    }
    let dims;
    for await(const row of textLines(matrix)){
      if(row.startsWith('%'))continue;
      const [i,j,n]=row.trim().split(/\s+/).map(Number);
      if(!dims){
        if(i!==genes.length||j!==stats.length)throw Error('10x 矩阵维度与基因表或条码表不符。');
        dims=[i,j,n];continue;
      }
      if(!(i>=1&&i<=dims[0]))throw Error('无效的 10x 基因索引。');
      if(genes[i-1]!==null)count(stats[j-1],n,genes[i-1]);
      rows++;
      if(rows%20000===0&&performance.now()-lastPause>130)await pause();
    }
    if(rows!==dims?.[2])throw Error('10x 文件行数与声明值不符。');
  }
  if(!stats.length||!symbols.size)throw Error('未读取到有效的表达数据。');
  const useMt=stats.some(r=>r.mt>0), accepted=new Map();
  for(const item of stats){
    if(item.genes>limits.min_genes&&item.counts>=limits.min_counts&&item.counts<=limits.max_counts&&
       (!useMt||100*item.mt/item.counts<limits.max_mito)){
      accepted.set(item.group,(accepted.get(item.group)||0)+1);
    }
  }
  const groups=unique([...meta.values()]);
  return fmt(symbols.size)+' 个基因 × '+fmt(stats.length)+' 个细胞。按当前质控阈值初筛后，'+
    groups.map(g=>g+' 保留 '+fmt(accepted.get(g)||0)+' 个').join('，')+'。'+
    (useMt?'':'线粒体计数不可用，跳过该项。')+'双细胞和环境 RNA 在计算阶段处理。';
}
let previewToken=0;
form.addEventListener('change',()=>{previewToken++;el('qcResult').textContent=''});
el('checkInput').onclick=async()=>{
  const ticket=++previewToken;
  const out=el('qcResult');
  el('checkInput').disabled=true;
  try{
    const files=[...el('matrix').files], meta=el('meta').files[0];
    if(!files.length)throw Error('先选择计数矩阵。');
    if(meta)await inspectMetadata();
    if(files[0].name.endsWith('.h5ad'))throw Error('h5ad 的 counts 层与 obs 在 Scanpy 计算时核对。浏览器预检支持 TSV 和 10x MTX。');
    if(!meta)throw Error('先提供细胞表。');
    const limits=Object.fromEntries(['min_counts','max_counts','min_genes','max_mito'].map(k=>[k,fields[k].valueAsNumber]));
    const result=await inspectCounts(files,new Map(tsv(await meta.text()).map(r=>[r.cell,r.group])),limits);
    out.textContent=ticket===previewToken?result:'参数或文件已变更，请重新预检。';
  }catch(e){out.textContent=e.message}
  finally{el('checkInput').disabled=false}
};
