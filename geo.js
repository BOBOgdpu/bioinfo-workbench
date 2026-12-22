'use strict';

const geoBase='https://ftp.ncbi.nlm.nih.gov/geo/series/';
const geoFields=line=>line.split('\t').slice(1).map(s=>s.trim().replace(/^"|"$/g,''));
const cleanSample=value=>String(value??'').trim().toUpperCase().replace(/[-. ]/g,'_');
const matrixExtensions=/\.(?:txt|tsv|csv|xls|xlsx)(?:\.gz)?$/i;
const filename=url=>decodeURIComponent(url.split('/').pop());
const fileKind=value=>/(?:^|[_ .-])(?:raw[_ .-]*)?counts?(?:[_ .-]|$)/i.test(value)&&!/(?:norm|fpkm|rpkm|tpm|cpm)/i.test(value)?'counts':'unknown';

function geoDirectory(id){
  return geoBase+(id.length<=6?'GSEnnn':id.slice(0,-3)+'nnn')+'/'+id+'/';
}
async function geoList(dir){
  try {
    const html=new DOMParser().parseFromString(await response(dir).then(r=>r.text()),'text/html');
    return [...html.querySelectorAll('a[href]')].map(a=>a.getAttribute('href'))
      .filter(path=>/^[\w.%-]+$/.test(path)).map(path=>dir+path);
  } catch {return [];}
}
async function readGeoSeries(url,preview=false){
  const res=await response(url);
  const reader=res.body.pipeThrough(new DecompressionStream('gzip')).getReader();
  const decoder=new TextDecoder();
  let text='',length=0;
  try {
    for(;;){
      const {done,value}=await reader.read();
      if(done)return text+decoder.decode();
      length+=value.byteLength;
      text+=decoder.decode(value,{stream:true});
      if(!text.includes('!series_matrix_table_begin') || length===value.byteLength){
        const header=text.slice(0,text.lastIndexOf('\n')+1);
        if(geoAssay(seriesMetadata(header)))return header;
      }
      if(preview){
        const marker=text.indexOf('!series_matrix_table_begin');
        if(marker>=0){
          let end=marker;
          for(let i=0;i<3 && end>=0;i++)end=text.indexOf('\n',end+1);
          if(end>=0)return text.slice(0,end+1)+'!series_matrix_table_end';
        }
        if(length>8*1024*1024)return text.slice(0,text.lastIndexOf('\n')+1);
      }
      if(length>100*1024*1024)throw Error('Series Matrix exceeds the browser import limit');
    }
  } finally {await reader.cancel().catch(()=>{});}
}
function seriesMetadata(raw){
  const lines=raw.split(/\r?\n/);
  const fields=key=>geoFields(lines.find(line=>line.startsWith(key+'\t'))||'');
  const ids=fields('!Sample_geo_accession'),titles=fields('!Sample_title');
  const metadata=new Map();
  for(const line of lines.filter(l=>/^!Sample_(characteristics_ch[12]|source_name_ch[12]|title)\t/.test(l))){
    const prefix=line.split('\t')[0].replace(/^!Sample_/,'');
    geoFields(line).forEach((value,i)=>{
      if(!value)return;
      const colon=value.indexOf(': ');
      const field=prefix.startsWith('characteristics')&&colon>=0?value.slice(0,colon).toLowerCase():prefix;
      if(!metadata.has(field))metadata.set(field,Array(ids.length).fill(''));
      metadata.get(field)[i]=field===prefix?value:value.slice(colon+2);
    });
  }
  const cell=metadata.get('cell type'),pd=metadata.get('population doublings');
  if(cell&&pd)metadata.set('Cell type × population doublings',ids.map((_,i)=>cell[i]&&pd[i]?cell[i].replace(/ fibroblasts$/i,'')+' PD'+pd[i]:''));
  const start=lines.findIndex(l=>l==='!series_matrix_table_begin');
  const end=lines.findIndex(l=>l==='!series_matrix_table_end');
  const supplements=lines.filter(l=>l.startsWith('!Series_supplementary_file\t'))
    .flatMap(geoFields).map(url=>url.replace(/^ftp:/,'https:'));
  return {ids,titles,metadata,supplements,platforms:[...new Set(fields('!Sample_platform_id').length?fields('!Sample_platform_id'):fields('!Series_platform_id'))],organism:[...new Set(fields('!Sample_organism_ch1'))].join(', '),title:fields('!Series_title')[0]||'',types:lines.filter(l=>l.startsWith('!Series_type\t')).flatMap(geoFields),strategies:fields('!Sample_library_strategy'),matrix:end>start+2&&start>=0?lines.slice(start+1,end).join('\n'):''};
}

let spreadsheetLoader;
function spreadsheet(){
  if(window.XLSX)return Promise.resolve(window.XLSX);
  if(!spreadsheetLoader)spreadsheetLoader=new Promise((resolve,reject)=>{
    const script=document.createElement('script');
    script.src='xlsx.full.min.js';
    script.onload=()=>resolve(window.XLSX);
    script.onerror=()=>{spreadsheetLoader=null;reject(Error('Spreadsheet reader unavailable'));};
    document.head.append(script);
  });
  return spreadsheetLoader;
}
async function tableSheets(url){
  const res=await response(url);
  if(Number(res.headers.get('content-length'))>45*1024*1024)throw Error('File exceeds the browser import limit');
  const content=/\.gz$/i.test(url)?res.body.pipeThrough(new DecompressionStream('gzip')):res.body;
  const read=new Response(content);
  if(/\.xlsx?(?:\.gz)?$/i.test(url)){
    const xlsx=await spreadsheet();
    const workbook=xlsx.read(await read.arrayBuffer(),{type:'array',dense:true,cellFormula:false,cellHTML:false});
    return workbook.SheetNames.map(name=>({name,rows:xlsx.utils.sheet_to_json(workbook.Sheets[name],{header:1,raw:true,defval:''})}));
  }
  const input=(await read.text()).trim();
  if(input.split(/\r?\n/,1)[0].includes('\t'))return [{name:filename(url),rows:input.split(/\r?\n/).map(line=>line.split('\t').map(s=>s.replace(/^"|"$/g,'')))}];
  const xlsx=await spreadsheet();
  const workbook=xlsx.read(input,{type:'string',raw:true,dense:true});
  return workbook.SheetNames.map(name=>({name:filename(url),rows:xlsx.utils.sheet_to_json(workbook.Sheets[name],{header:1,raw:true,defval:''})}));
}
function matchedTable(rows,metadata,kind,url){
  const known=new Map();
  const ambiguous=new Set();
  metadata.ids.forEach((id,i)=>{
    for(const alias of [id,metadata.titles[i]]){
      const key=cleanSample(alias);
      if(!key)continue;
      if(known.has(key)&&known.get(key)!==id)ambiguous.add(key);
      else known.set(key,id);
    }
  });
  for(const key of ambiguous)known.delete(key);
  for(let i=0;i<Math.min(rows.length,20);i++){
    const header=rows[i];
    const cols=header.flatMap((cell,j)=>known.has(cleanSample(cell))?[[known.get(cleanSample(cell)),j]]:[]);
    if(!cols.length||new Set(cols.map(([id])=>id)).size!==cols.length)continue;
    const geneCol=header.findIndex(x=>/^(?:id_ref|ensembl_gene_id|gene(?:[_. ]?id)?|geneid|entrez_gene_id|feature(?:_id)?|probe(?:_id)?)$/i.test(String(x).trim()));
    const symbolCol=header.findIndex(x=>/^(?:external_gene_id|gene[_. ]?symbol|symbol)$/i.test(String(x).trim()));
    const idCol=geneCol>=0?geneCol:0;
    if(cols.some(([,j])=>j===idCol))continue;
    const data=new Map(),symbols={};
    for(const row of rows.slice(i+1)){
      const id=String(row[idCol]??'').trim();
      if(!id)continue;
      if(data.has(id))return null;
      const values=cols.map(([,j])=>row[j]===''||row[j]==null?NaN:Number(row[j]));
      if(values.every(v=>!Number.isFinite(v)))continue;
      if(kind==='counts'&&values.some(v=>!Number.isInteger(v)||v<0))return null;
      data.set(id,values);
      if(symbolCol>=0&&row[symbolCol])symbols[id]=String(row[symbolCol]).trim();
    }
    if(data.size>=2)return {data,symbols,ids:cols.map(([id])=>id),kind,files:[url]};
  }
  return null;
}
function mergeGeoTables(a,b){
  if(a.kind!=='counts'||b.kind!=='counts'||a.ids.some(id=>b.ids.includes(id))||a.data.size!==b.data.size||
     [...a.data.keys()].some(id=>!b.data.has(id)))return null;
  const data=new Map([...a.data].map(([id,values])=>[id,values.concat(b.data.get(id))]));
  return {data,symbols:{...a.symbols,...b.symbols},ids:a.ids.concat(b.ids),kind:'counts',files:a.files.concat(b.files)};
}
function geoAssay(meta){
  const title=meta.title;
  const types=meta.types.join(' ');
  const strategy=meta.strategies.join(' ');
  if(/16s\s*(?:r\s*rna|rdna|amplicon)|\bmetagenom|microbiome profil/i.test(title)||/AMPLICON|METAGENOMIC/.test(strategy))return ['微生物组（如 16S rRNA）','microbiome profiling (such as 16S rRNA)'];
  if(/\bsingle[- ](?:cell|nucleus|nuclei)|\bscRNA[- ]?seq|\bsnRNA[- ]?seq|\bSMART[- ]?seq/i.test(title))return ['单细胞／单核测序','single-cell or single-nucleus sequencing','single'];
  if(/spatial transcriptom|spatially resolved transcript|\bVisium\b|\bMERFISH\b/i.test(title))return ['空间转录组','spatial transcriptomics'];
  if(/methylation|bisulfite/i.test(types)||/Bisulfite-Seq|WGBS|RRBS/i.test(strategy))return ['DNA 甲基化组','DNA methylation profiling'];
  if(/genome binding\/occupancy|chromatin accessibility|chromatin conformation/i.test(types)||/ChIP-Seq|ATAC-Seq|DNase-Hypersensitivity|Hi-C/i.test(strategy))return ['染色质／表观组','chromatin or epigenomic profiling'];
  if(/protein profil|proteom|mass spectrometry/i.test(types+' '+title))return ['蛋白组','proteomics'];
  if(/metabolom/i.test(types+' '+title))return ['代谢组','metabolomics'];
  if(/genome variation|genotyping|SNP|copy number/i.test(types)||/WGS|WXS/i.test(strategy))return ['基因组变异／分型','genomic variant or genotype profiling'];
  if(/non-coding RNA profil|miRNA profil/i.test(types)||/miRNA-Seq/i.test(strategy))return ['小 RNA／非编码 RNA 专项组学','small or non-coding RNA profiling'];
  return null;
}
function rejectGeoAssay(id,meta){
  const assay=geoAssay(meta);
  if(!assay)return false;
  message('geoStatus',lng(
    `${id} 属于${assay[0]}。本网站当前支持 bulk 转录组，因此无法用当前流程分析此数据。${assay[2]?' 单细胞分析考虑纳入 2.0 版本。':''}`,
    `${id} is ${assay[1]}. This version analyzes bulk transcriptomes.${assay[2]?' Single-cell analysis is being considered for version 2.0.':''}`),true);
  const a=document.createElement('a');a.href=geoUrl(id);a.target='_blank';a.rel='noopener';a.textContent=meta.title||id;
  $('geoStatus').append(document.createElement('br'),a);
  return true;
}
async function platformSymbols(metadata){
  const [platform]=metadata.platforms;
  if(metadata.platforms.length!==1||!/^GPL[1-9]\d*$/.test(platform))return null;
  try {
    if(platform==='GPL570')return await response('gpl570.json').then(r=>r.json());
    const family=platform.length<=6?'GPLnnn':platform.slice(0,-3)+'nnn';
    const raw=await response(`https://ftp.ncbi.nlm.nih.gov/geo/platforms/${family}/${platform}/annot/${platform}.annot.gz`).then(unzip);
    const lines=raw.split(/\r?\n/);
    const header=lines.findIndex(line=>/^ID\t/i.test(line));
    if(header<0)return null;
    const column=lines[header].split('\t').findIndex(v=>/^gene[ _]symbol$/i.test(v.trim()));
    if(column<0)return null;
    const symbols=Object.create(null);
    for(const line of lines.slice(header+1)){
      const fields=line.split('\t');
      if(fields[0]&&fields[column])symbols[fields[0]]=fields[column];
    }
    return symbols;
  }catch{return null;}
}
async function mountGeoMatrix(id,metadata,matrix,kind,annotation,files){
  const order=matrix.ids.map(sample=>metadata.ids.indexOf(sample));
  const options=[...metadata.metadata].map(([label,values])=>({label,values:order.map(i=>values[i]||'')}));
  const groups=options.find(m=>m.label==='Cell type × population doublings')?.values??[];
  if(!annotation&&/^GPL/.test(metadata.platforms[0]||'')&&(matrix.rows.slice(0,20).some(row=>/_at$|^ILMN_|^A_\d+_P/i.test(row.id)||/^\d+$/.test(row.id)))) annotation=await platformSymbols(metadata);
  setData(matrix,matrix.ids.map((sample,i)=>({id:sample,title:metadata.titles[order[i]],group:groups[i]||''})),id,annotation,options);
  state.geoTitle=metadata.title;
  state.organism=metadata.organism;
  state.geoFiles=files.map(filename);
  state.geoCounts=kind==='counts';
  state.geoTechnology=metadata.types.some(t=>/expression profiling by array/i.test(t))?'array':metadata.types.some(t=>/expression profiling by high throughput sequencing/i.test(t))||metadata.strategies.some(t=>/^RNA-Seq$/i.test(t))?'rna':'unknown';
  if(state.geoCounts)$('method').value='voom';
  message('geoStatus',lng(
    `已从 ${files.length} 个 GEO 文件导入 ${matrix.ids.length}/${metadata.ids.length||matrix.ids.length} 个样本。请核对分组、数据类型和比较方向。`,
    `Imported ${matrix.ids.length}/${metadata.ids.length||matrix.ids.length} samples from ${files.length} GEO file(s). Verify groups, expression scale, and contrast.`));
  $('geoStatus').append(document.createElement('br'),state.geoFiles.join(' · '));
}
async function readGeoTables(url,metadata){
  const found=[];
  for(const sheet of await tableSheets(url)){
    const kind=/^raw[ _-]*counts?$|^counts?$/i.test(sheet.name)?'counts':fileKind(sheet.name);
    const match=matchedTable(sheet.rows,metadata,kind,url);
    if(match)found.push(match);
  }
  return found;
}
async function mountSupplement(id,metadata,best){
  const columns=new Map(best.ids.map((sample,i)=>[sample,i]));
  const ids=metadata.ids.filter(sample=>columns.has(sample));
  const indices=ids.map(sample=>columns.get(sample));
  const rows=[...best.data].map(([id,values])=>({id,values:Float64Array.from(indices,i=>values[i])}));
  await mountGeoMatrix(id,metadata,{ids,rows},best.kind,Object.keys(best.symbols).length?best.symbols:null,best.files);
}
async function importGeo(id){
  const dir=geoDirectory(id),matrixDir=dir+'matrix/',suppDir=dir+'suppl/';
  $('geoFiles').replaceChildren();
  message('geoStatus',lng('正在检查 GEO 表达矩阵和补充文件…','Checking GEO matrices and supplementary files…'));
  const canonical=matrixDir+id+'_series_matrix.txt.gz';
  const [main,suppFiles]=await Promise.all([readGeoSeries(canonical).catch(()=>null),geoList(suppDir)]);
  let matrixFiles=main?[[canonical,main]]:[];
  let listed=[];
  if(!main){
    listed=(await geoList(matrixDir)).filter(url=>/_series_matrix\.txt\.gz$/i.test(url));
    if(listed.length===1){
      const raw=await readGeoSeries(listed[0]).catch(()=>null);
      if(raw)matrixFiles=[[listed[0],raw]];
    }
  }
  const [matrixUrl,raw]=matrixFiles[0]??[];
  const metadata=raw?seriesMetadata(raw):null;
  if(metadata&&rejectGeoAssay(id,metadata))return;
  if(metadata?.matrix){
    await mountGeoMatrix(id,metadata,parseMatrix(metadata.matrix),'unknown',null,[matrixUrl]);
    return;
  }
  const supplements=[...new Set([...suppFiles,...(metadata?.supplements??[])])].filter(url=>url.startsWith(suppDir));
  const candidates=supplements.filter(url=>matrixExtensions.test(url));
  const ready=[];
  if(metadata?.ids.length){
    for(const url of candidates.slice(0,8)){
      try {
        ready.push(...await readGeoTables(url,metadata));
        if(ready.some(x=>x.kind==='counts'&&x.ids.length===metadata.ids.length))break;
      }catch{ /* Continue with other files in the same GEO record. */ }
    }
  }
  const counts=ready.filter(x=>x.kind==='counts');
  const merged=[];
  for(const table of counts){
    const compatible=merged.findIndex(other=>mergeGeoTables(other,table));
    if(compatible<0)merged.push(table);
    else merged[compatible]=mergeGeoTables(merged[compatible],table);
  }
  const best=merged.find(x=>x.ids.length===metadata.ids.length)??ready.find(x=>x.ids.length===metadata?.ids.length);
  if(best){
    await mountSupplement(id,metadata,best);
    return;
  }
  message('geoStatus',lng(
    '未找到能与样本完整匹配的表达矩阵。请查看下方文件，选择正确平台或补充矩阵。FASTQ、BAM 或 CEL 需要先定量或预处理。',
    'No expression matrix could be matched to all samples. Choose the correct platform or supplementary matrix below. FASTQ, BAM, and CEL files require quantification or preprocessing first.'),true);
  const files=$('geoFiles');
  for(const url of [...listed,...supplements]){
    const link=document.createElement('a');
    link.href=url;link.target='_blank';link.rel='noopener';link.textContent=filename(url);
    const item=document.createElement('li');item.append(link);
    if(listed.includes(url)){
      const button=document.createElement('button');
      button.type='button';button.className='secondary';button.textContent=lng('导入该平台','Import this platform');
      button.onclick=()=>action('geo','geoStatus',async()=>{
        const series=seriesMetadata(await readGeoSeries(url));
        if(rejectGeoAssay(id,series))return;
        if(!series.matrix)throw Error(lng('该平台的 Series Matrix 只有样本信息。','This platform’s Series Matrix contains sample metadata only.'));
        await mountGeoMatrix(id,series,parseMatrix(series.matrix),'unknown',null,[url]);files.replaceChildren();
      });
      item.append(' ',button);
    } else if(metadata?.ids.length && matrixExtensions.test(url)){
      const button=document.createElement('button');
      button.type='button';button.className='secondary';button.textContent=lng('尝试导入此文件','Try importing this file');
      button.onclick=()=>action('geo','geoStatus',async()=>{
        message('geoStatus',lng('正在匹配此文件的样本列…','Matching sample columns in this file…'));
        const tables=(await readGeoTables(url,metadata)).filter(x=>x.ids.length>=4);
        const chosen=tables.find(x=>x.kind==='counts')??tables[0];
        if(!chosen)throw Error(lng('该文件未匹配到至少 4 个 GEO 样本，请核对文件内容后整理为 TSV 上传。','This file did not match at least four GEO samples. Check its contents and upload a TSV.'));
        await mountSupplement(id,metadata,chosen);
        files.replaceChildren();
      });
      item.append(' ',button);
    }
    files.append(item);
  }
  const entry=document.createElement('a');
  entry.href=geoUrl(id);entry.target='_blank';entry.rel='noopener';
  entry.textContent=lng('查看 GEO 原始记录及所有文件','View the GEO record and all files');
  const item=document.createElement('li');item.append(entry);files.append(item);
}

async function inspectGeo(id){
  const matrixDir=geoDirectory(id)+'matrix/';
  const canonical=matrixDir+id+'_series_matrix.txt.gz';
  const first=await readGeoSeries(canonical,true).catch(()=>null);
  const links=first?[]:(await geoList(matrixDir)).filter(url=>/_series_matrix\.txt\.gz$/i.test(url));
  const sources=first?[first]:await Promise.all(links.slice(0,4).map(url=>readGeoSeries(url,true).catch(()=>null)));
  return {records:sources.filter(Boolean).map(seriesMetadata),platforms:links.length};
}
function explainGeo(records,platforms){
  if(!records.length)return {text:lng('暂时无法从 GEO 的 Series Matrix 读取实验类型。请核对编号，或查看 GEO 原始记录。','The experiment type could not be read from GEO Series Matrix metadata. Verify the accession or inspect the GEO record.')};
  const known=records.map(record=>geoAssay(record));
  if(known.every(Boolean)&&known.every(assay=>assay[1]===known[0][1])&&records.length>=platforms){
    const assay=known[0];
    return {title:records[0].title,text:lng(
      `识别为${assay[0]}。当前网站支持 bulk 转录组，不能使用现有流程分析这一类型。${assay[2]?' 单细胞分析考虑纳入 2.0。':''}`,
      `Identified as ${assay[1]}. The current workflow supports bulk transcriptomes.${assay[2]?' Single-cell analysis is being considered for version 2.0.':''}`)};
  }
  if(known.some(Boolean)||records.length<platforms)return {title:records[0].title,text:lng(
    '这个编号可能包含多种数据或平台。请打开 GEO 记录核对，只有 bulk RNA 表达矩阵能进入当前分析流程。',
    'This accession may include multiple assay types or platforms. Review the GEO record. Only a bulk RNA expression matrix is compatible with this workflow.')};
  const bulk=records.some(record=>record.types.some(type=>/expression profiling by (?:array|high throughput sequencing)/i.test(type)));
  const immediate=records.some(record=>record.matrix);
  return {title:records[0].title,text:bulk?lng(
    immediate?'GEO 元数据显示为表达谱，并找到 Series Matrix 中的表达值。若它是 bulk 转录组，可导入后核对分组与表达尺度。':
      'GEO 元数据显示为表达谱。Series Matrix 中尚未确认表达值；如果有可匹配的 bulk 表达矩阵或补充 counts，就可以分析。',
    immediate?'GEO lists expression profiling and the Series Matrix contains expression values. If the study is bulk transcriptomics, import it and verify sample groups and expression scale.':
      'GEO lists expression profiling. Expression values were not confirmed in the Series Matrix. Analysis requires a matchable bulk expression matrix or supplementary counts.'):
    lng('仅凭现有元数据无法可靠判断数据类型。请查看 GEO 实验说明，确认是否提供 bulk RNA 表达矩阵。','The available metadata do not establish the assay type. Check the GEO experiment description for a bulk RNA expression matrix.')};
}
$('geoAssistForm').onsubmit=async event=>{
  event.preventDefault();
  const question=$('geoQuestion').value;
  const id=(question.match(/\bGSE[1-9]\d{0,8}\b/i)?.[0]||$('accession').value.trim()).toUpperCase();
  const answer=$('geoAnswer');
  if(!/^GSE[1-9]\d{0,8}$/.test(id)){
    answer.textContent=lng('先在上方填 GEO 编号，或直接问「GSE15605 是什么数据？」','Enter an accession above, or ask “What type of data is GSE15605?”');
    return;
  }
  const button=event.currentTarget.querySelector('button');
  button.disabled=true;
  const request=answer.dataset.request=crypto.randomUUID();
  answer.textContent=lng(`正在查看 ${id} 的 GEO 实验信息…`,`Checking GEO metadata for ${id}…`);
  try{
    const {records,platforms}=await inspectGeo(id);
    if(answer.dataset.request!==request)return;
    const info=explainGeo(records,platforms);
    const title=document.createElement('strong');
    title.textContent=id+(info.title?' · '+info.title:'');
    const text=document.createElement('p');text.textContent=info.text;
    const link=document.createElement('a');link.href=geoUrl(id);link.target='_blank';link.rel='noopener';
    link.textContent=lng('查看 GEO 原始记录','View GEO record');
    answer.replaceChildren(title,text,link);
  }catch(error){
    if(answer.dataset.request===request)message('geoAnswer',error.message,true);
  }finally{button.disabled=false;}
};
