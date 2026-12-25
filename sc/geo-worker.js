'use strict';
const progress=status=>postMessage({status});
async function* lines(url){
  let stream;
  if(url.includes('/suppl/')){
    // Buffer each compressed segment before decompression so a retry never
    // feeds a partial block into the gzip decoder twice.
    let start=0,total=Infinity,version;
    const block=12*1024*1024;
    stream=new ReadableStream({
      async pull(controller){
        const end=Math.min(start+block,total)-1;
        for(let attempt=1;attempt<=3;attempt++){
          try{
            const res=await fetch(url,{headers:{Range:'bytes='+start+'-'+end},signal:AbortSignal.timeout(90000)});
            if(!res.ok)throw Error('NCBI HTTP '+res.status);
            const bytes=new Uint8Array(await res.arrayBuffer());
            if(!bytes.length)throw Error('文件为空');
            if(res.status===200&&start===0){
              controller.enqueue(bytes);controller.close();return;
            }
            const m=res.headers.get('Content-Range')?.match(/^bytes (\d+)-(\d+)\/(\d+)$/);
            if(!m||+m[1]!==start||+m[2]+1!==start+bytes.length||
                (start&&(total!==+m[3]||version!==res.headers.get('Last-Modified'))))throw Error('文件分段不一致');
            total=+m[3];version=res.headers.get('Last-Modified');
            start+=bytes.length;
            progress('下载矩阵 '+Math.round(start/total*100)+'%');
            controller.enqueue(bytes);
            if(start===total)controller.close();
            return;
          }catch(error){
            if(attempt===3)throw error;
            progress('正在重新获取分段 · '+attempt);
          }
        }
      }
    });
  }else{
    const res=await fetch(url);
    if(!res.ok)throw Error('NCBI HTTP '+res.status+' · '+url.split('/').pop());
    stream=res.body;
  }
  if(url.endsWith('.gz'))stream=stream.pipeThrough(new DecompressionStream('gzip'));
  const reader=stream.pipeThrough(new TextDecoderStream()).getReader();
  let remainder='';
  try{
    while(true){
      const {value,done}=await reader.read();
      if(done)break;
      const batch=(remainder+value).split('\n');
      remainder=batch.pop();
      for(const row of batch)yield row.replace(/\r$/,'');
    }
    if(remainder)yield remainder;
  }finally{await reader.cancel()}
}
function clean(s){return s.trim().replace(/^"|"$/g,'')}
async function metadata(id,root){
  let samples=[];
  const files=[];
  for await(const row of lines(root+'matrix/'+id+'_series_matrix.txt.gz')){
    if(row.startsWith('!series_matrix_table_begin'))break;
    const [field,...values]=row.split('\t').map(clean);
    if(field==='!Series_supplementary_file')files.push(values[0].split('/').pop());
    if(!field.startsWith('!Sample_'))continue;
    if(field==='!Sample_title')samples=values.map(title=>({title}));
    values.forEach((v,i)=>{
      if(!samples[i])return;
      if(field==='!Sample_characteristics_ch1'){
        const m=v.match(/^([^:]+):\s*(.+)$/);
        if(m)samples[i][m[1].toLowerCase()]=m[2];
      }else samples[i][field.slice(8)]=v;
    });
  }
  if(!samples.length)throw Error('未找到样本元数据');
  const keys=['disease state','disease status','disease','condition','group','treatment','phenotype','diagnosis','genotype'];
  const candidates=keys.filter(k=>samples.every(s=>s[k])&&new Set(samples.map(s=>s[k])).size===2);
  if(!candidates.length)throw Error('未识别到明确的二分类字段，请核对 GEO 元数据。');
  const key=candidates[0];
  const groups=[...new Set(samples.map(s=>s[key]))].sort((a,b)=>Number(/^(healthy|normal|control|non[- ]|ctrl|wild|untreated)/i.test(b))-Number(/^(healthy|normal|control|non[- ]|ctrl|wild|untreated)/i.test(a)));
  const donorKey=['donor id','donor','patient id','patient','subject id','islet unos id','individual'].find(k=>samples.every(s=>s[k]));
  const species={'Homo sapiens':'Human','Mus musculus':'Mouse'}[samples[0].organism_ch1];
  if(!species||samples.some(s=>s.organism_ch1!==samples[0].organism_ch1))throw Error('仅支持单一人源或鼠源数据');
  const tissue=samples[0].tissue||samples[0].source_name_ch1;
  const file=files.find(n=>/counts?/i.test(n)&&!/(normalized|cpm|tpm|bulk|pseudo|^https?:)/i.test(n)&&/\.(csv|tab|txt|tsv)(\.gz)?$/i.test(n));
  if(!file)throw Error('需要基因 × 细胞的 counts 文本矩阵。该项目未识别到此格式，请用新建分析导入。');
  const markerFile=files.find(n=>/marker/i.test(n)&&/\.(csv|tab|txt|tsv)(\.gz)?$/i.test(n));
  return {key,groups,donorKey,species,tissue,file,samples,markerFile};
}
function align(names,meta){
  const {samples,key,donorKey}=meta;
  const aliases=new Map();
  function add(alias,s){
    if(!alias)return;
    const a=alias.toLowerCase();
    aliases.set(a,aliases.has(a)&&aliases.get(a)!==s?null:s);
  }
  for(const s of samples){
    add(s.title,s);add(s.geo_accession,s);add(s.source_name_ch1,s);
    add(s.source_name_ch1?.replace(/^control/i,'ctrl').replace(/^psoriasis/i,'psor'),s);
  }
  const buckets=new Map();
  names.forEach((cell,j)=>{
    const name=cell.toLowerCase();
    const s=aliases.get(name)||aliases.get(name.split(/[_:.-]/)[0]);
    if(!s)throw Error('无法唯一对应 GEO 样本 · '+cell);
    const donor=s[donorKey]||s.geo_accession,group=s[key],sample=donor+' / '+group;
    if(!buckets.has(sample))buckets.set(sample,[]);
    buckets.get(sample).push({j,cell,sample,group,donor,author:s['cell type']||s.celltype||'',gsm:s.geo_accession,counts:0,genes:0,mt:0});
  });
  if(!donorKey&&buckets.size===names.length)throw Error('逐细胞记录缺少生物学样本标识');
  if(buckets.size>60)throw Error('超过浏览器版的 60 个样本上限，请使用完整任务。');
  const cap=Math.floor(1800/buckets.size);
  return [...buckets.values()].flatMap(rows=>rows.length<=cap?rows:
    Array.from({length:cap},(_,i)=>rows[Math.floor((i+.5)*rows.length/cap)]));
}
async function mapping(species){
  progress('读取 NCBI 基因符号映射');
  const map=new Map();
  const genome=species==='Human'?'Human.GRCh38.p13':'Mouse.GRCm39';
  for await(const line of lines('https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/annot/'+genome+'.annot.tsv.gz')){
    const parts=line.split('\t',6);
    for(const id of (parts[5]||'').split(/[;,| ]+/))if(id)map.set(id,parts[1]);
  }
  return map;
}
async function matrix(root,meta){
  const genes=[];
  let columns,cells,symbols,rows=0,mito=false;
  const sep=/\.csv/i.test(meta.file)?',':'\t';
  for await(const line of lines(root+'suppl/'+meta.file)){
    if(!line||line.startsWith('#'))continue;
    const parts=line.split(sep);
    if(!columns){columns=parts.map(clean);continue}
    const delta=parts.length-columns.length;
    if(!cells){
      if(delta!==0&&delta!==1)throw Error('矩阵列数与表头不符');
      const names=columns.slice(1-delta);
      if(new Set(names).size!==names.length)throw Error('重复细胞 ID');
      cells=align(names,meta);
      meta.total=names.length;
      if(/^ENS\w*G\d+/.test(clean(parts[0])))symbols=await mapping(meta.species);
    }
    if(parts.length!==meta.total+1)throw Error('矩阵行宽不一致');
    const id=clean(parts[0]),gene=symbols?.get(id.split('.')[0])||id;
    const mt=/^MT-/i.test(gene);
    mito||=mt;
    const v=new Float32Array(cells.length);
    let expressed=0;
    for(let i=0;i<cells.length;i++){
      const c=cells[i],raw=parts[c.j+1];
      if(raw==='0')continue;
      const count=Number(raw.startsWith('"')?clean(raw):raw);
      if(!raw||!Number.isFinite(count)||count<0)throw Error('存在缺失或非法计数');
      if(!count)continue;
      v[i]=count;c.counts+=count;c.genes++;expressed++;
      if(mt)c.mt+=count;
    }
    if(expressed>=3&&!mt)genes.push({gene,v});
    if(++rows%3000===0)progress('已读取 '+rows+' 行 · 选取 '+cells.length+' / '+meta.total+' 个细胞');
  }
  if(!cells)throw Error('矩阵为空');
  const kept=cells.filter(c=>c.genes>200&&c.mt/c.counts<.15);
  if(kept.length<20||meta.groups.some(g=>!kept.some(c=>c.group===g)))throw Error('质控后细胞不足或分组缺失');
  Object.assign(meta,{mito,selected:cells.length,rows});
  const index=kept.map(c=>cells.indexOf(c));
  for(const g of genes){
    const x=Float32Array.from(index,i=>Math.log1p(10000*g.v[i]/cells[i].counts));
    g.v=x;
    g.mean=x.reduce((s,n)=>s+n,0)/x.length;
    g.var=x.reduce((s,n)=>s+(n-g.mean)**2,0)/x.length;
  }
  return {cells:kept,genes:genes.filter(g=>g.var>0).sort((a,b)=>b.var-a.var)};
}
function pca(genes,n){
  const basis=[];
  const vectors=genes.slice(0,600).map(g=>g.v.map(x=>x-g.mean));
  const dot=(a,b)=>{let sum=0;for(let i=0;i<n;i++)sum+=a[i]*b[i];return sum};
  for(let k=0;k<10;k++){
    let axis=Float64Array.from({length:n},(_,i)=>Math.sin((i+1)*(k+1)));
    let norm;
    for(let t=0;t<22;t++){
      const y=new Float64Array(n);
      for(const x of vectors){
        const w=dot(x,axis);
        for(let i=0;i<n;i++)y[i]+=w*x[i];
      }
      for(const prev of basis){
        const w=dot(prev,y);
        for(let i=0;i<n;i++)y[i]-=w*prev[i];
      }
      norm=Math.sqrt(dot(y,y));
      if(norm<1e-8)throw Error('矩阵秩不足');
      axis=y.map(x=>x/norm);
    }
    basis.push(axis);
    axis.scale=Math.sqrt(norm);
  }
  return Array.from({length:n},(_,i)=>basis.map(a=>a[i]*a.scale));
}
function cluster(points){
  const k=Math.min(12,Math.ceil(Math.sqrt(points.length/12)));
  const dist=(x,y)=>x.reduce((s,a,i)=>s+(a-y[i])**2,0);
  let centers=[points[0]],labels=[];
  while(centers.length<k){
    const distances=points.map(p=>Math.min(...centers.map(c=>dist(c,p))));
    centers.push(points[distances.indexOf(Math.max(...distances))]);
  }
  for(let iter=0;iter<60;iter++){
    const next=points.map(p=>{
      const d=centers.map(c=>dist(c,p));
      return d.indexOf(Math.min(...d));
    });
    if(next.every((v,i)=>v===labels[i]))break;
    labels=next;
    centers=centers.map((center,j)=>{
      const part=points.filter((p,i)=>labels[i]===j);
      return part.length?center.map((_,i)=>part.reduce((s,p)=>s+p[i],0)/part.length):center;
    });
  }
  return labels;
}
async function authorPanel(root,meta){
  if(!meta.markerFile)return {};
  const types=new Map();
  let type,gene;
  for await(const line of lines(root+'suppl/'+meta.markerFile)){
    const row=line.split(/\.csv/i.test(meta.markerFile)?',':'\t').map(clean);
    if(type===undefined){
      type=row.findIndex(v=>/^cell[ _-]?type$/i.test(v));
      gene=row.findIndex(v=>/^(marker[ _-]?)?(gene([ _-]?symbol)?|symbol|marker)$/i.test(v));
      if(type<0||gene<0)return {};
      continue;
    }
    const label=row[type],symbol=row[gene]?.toUpperCase();
    if(!label||!/^[A-Z0-9._-]+$/.test(symbol))continue;
    if(!types.has(label))types.set(label,new Set());
    types.get(label).add(symbol);
  }
  return Object.fromEntries([...types].map(([key,set])=>[key,[...set]]));
}
async function run(id){
  const root='https://ftp.ncbi.nlm.nih.gov/geo/series/'+id.slice(0,-3)+'nnn/'+id+'/';
  progress('读取 GEO 样本与分组');
  const meta=await metadata(id,root);
  progress('下载 '+meta.file);
  const {cells,genes}=await matrix(root,meta);
  const panelByType=await authorPanel(root,meta).catch(()=>({}));
  meta.authorTypes=Object.keys(panelByType).length;
  progress('计算主成分、聚类和簇特异性');
  const axes=pca(genes,cells.length),labels=cluster(axes);
  const size=Array(Math.max(...labels)+1).fill(0);
  cells.forEach((c,i)=>{
    size[labels[i]]++;
    Object.assign(c,{cluster:String(labels[i]),PC1:axes[i][0],PC2:axes[i][1]});
  });
  const stats=size.map(()=>[]);
  for(const {gene,v} of genes){
    if(/^(ENS\w*G\d+|RP[SL]\d|MT-|MALAT1$)/i.test(gene))continue;
    const sums=size.map(()=>0),positive=size.map(()=>0);
    let sum=0,total=0;
    for(let i=0;i<v.length;i++){
      sums[labels[i]]+=v[i];sum+=v[i];
      if(v[i]){positive[labels[i]]++;total++}
    }
    for(let j=0;j<size.length;j++){
      const mean=sums[j]/size[j],rest=(sum-sums[j])/(cells.length-size[j]);
      const pct=positive[j]/size[j],pct_rest=(total-positive[j])/(cells.length-size[j]);
      const log2FC=Math.log2((mean+.01)/(rest+.01));
      stats[j].push({cluster:String(j),gene,pct,pct_rest,mean,log2FC,rank:(pct-pct_rest)*Math.max(0,log2FC)});
    }
  }
  const markers=stats.flatMap(rows=>rows.filter(r=>r.pct>=.25&&r.rank>0).sort((a,b)=>b.rank-a.rank).slice(0,100));
  const authorMatches={};
  const panel=new Set();
  for(let i=0;i<size.length;i++){
    const top=markers.filter(m=>+m.cluster===i).map(m=>m.gene);
    const matches=Object.entries(panelByType).map(([label,genes])=>{
      const hits=top.filter(g=>genes.includes(g.toUpperCase()));
      return {label,hits,score:hits.length/Math.sqrt(genes.length)};
    }).sort((a,b)=>b.score-a.score);
    const best=matches[0];
    if(best&&best.hits.length>=2&&best.score>1.1*(matches[1]?.score||0)){
      authorMatches[i]={label:best.label,genes:best.hits.join(',')};
      best.hits.slice(0,2).forEach(g=>panel.add(g));
    }else top.slice(0,2).forEach(g=>panel.add(g));
  }
  const marker_expression=stats.flatMap(rows=>rows.filter(r=>panel.has(r.gene)).sort((a,b)=>[...panel].indexOf(a.gene)-[...panel].indexOf(b.gene)));
  const sampleMarkers=[];
  for(const [sample,part] of Object.entries(Object.groupBy(cells,c=>c.sample))){
    const indices=part.map(c=>cells.indexOf(c));
    for(const g of genes.filter(g=>panel.has(g.gene))){
      sampleMarkers.push({sample,gene:g.gene,mean:indices.reduce((s,i)=>s+g.v[i],0)/indices.length});
    }
  }
  delete meta.samples;
  postMessage({meta,cells,markers,marker_expression,sampleMarkers,authorMatches});
}
onmessage=e=>run(e.data).catch(err=>postMessage({error:err.message}));
