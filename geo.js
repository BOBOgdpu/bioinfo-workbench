'use strict';

const geoBase='https://ftp.ncbi.nlm.nih.gov/geo/series/';
const geoFields=line=>line.split('\t').slice(1).map(s=>s.trim().replace(/^"|"$/g,''));
const matrixExtensions=/\.(?:txt|tsv|csv|xls|xlsx)(?:\.gz)?$/i;
const filename=url=>decodeURIComponent(url.split('/').pop());
const geoCountsBase='https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/';

async function geoFetch(url) {
  try {
    return await response(url);
  } catch (error) {
    if (/^4\d\d\b/.test(error.message)) throw error;
    return response(url);
  }
}

function geoDirectory(id){
  return geoBase+(id.length<=6?'GSEnnn':id.slice(0,-3)+'nnn')+'/'+id+'/';
}
async function geoList(dir){
  try {
    const html=new DOMParser().parseFromString(await geoFetch(dir).then(r=>r.text()),'text/html');
    return [...html.querySelectorAll('a[href]')].map(a=>a.getAttribute('href'))
      .filter(path=>/^[\w.%-]+$/.test(path)).map(path=>dir+path);
  } catch {return [];}
}
async function readGeoSeries(url,preview=false){
  const res=await geoFetch(url);
  const reader=res.body.pipeThrough(new DecompressionStream('gzip')).getReader();
  const decoder=new TextDecoder();
  let text='',length=0,readingTable=false;
  try {
    for(;;){
      const {done,value}=await reader.read();
      if(done)return text+decoder.decode();
      length+=value.byteLength;
      text+=decoder.decode(value,{stream:true});
      if(length>100*1024*1024)throw Error('Series Matrix exceeds the browser import limit');
      // Once the header is complete, avoid flattening and rescanning the entire
      // growing matrix on every decompression chunk.
      if(readingTable&&!preview)continue;
      readingTable=text.includes('!series_matrix_table_begin');
      if(!readingTable || length===value.byteLength){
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
  // Parse identifiers from every description row (there may be several).
  const aliases=ids.map(()=>[]);
  const crosswalk=[];
  for(const line of lines){
    if(line.startsWith('!Series_overall_design\t')){
      for(const value of geoFields(line)){
        const pair=value.trim().match(/^([A-Za-z0-9][\w.-]*)[\s:=,]+(GSM\d+)(?:\s+(?:SAM[NED]\w+|[SED]R[RX]\d+))*\s*$/i);
        if(pair && !/^GSM\d+$/i.test(pair[1]))crosswalk.push([pair[1],pair[2].toUpperCase()]);
      }
    }
    if(!/^!Sample_(?:description|relation|supplementary_file(?:_\d+)?|characteristics_ch[12])\t/.test(line))continue;
    geoFields(line).forEach((value,i)=>{
      if(!value||!aliases[i])return;
      if(line.startsWith('!Sample_characteristics')){
        const pair=value.match(/^(?:sample|specimen|library|aliquot|barcode|run)(?:[ _-]?(?:id|number|name|code))?:\s*(.+)$/i);
        if(pair)aliases[i].push(pair[1]);
      }else if(line.startsWith('!Sample_relation')){
        aliases[i].push(...(value.match(/\b(?:SAM[NED]\w+|[SED]R[RX]\d+)\b/gi)||[]));
      }else if(line.startsWith('!Sample_supplementary_file')){
        aliases[i].push(value.split('/').pop().replace(/\.gz$/i,'').replace(/\.[^.]+$/,''));
      }else if(value.length<=128){
        aliases[i].push(value);
      }
    });
  }
  const cell=metadata.get('cell type'),pd=metadata.get('population doublings');
  if(cell&&pd)metadata.set('Cell type × population doublings',ids.map((_,i)=>cell[i]&&pd[i]?cell[i].replace(/ fibroblasts$/i,'')+' PD'+pd[i]:''));
  const start=lines.findIndex(l=>l==='!series_matrix_table_begin');
  const end=lines.findIndex(l=>l==='!series_matrix_table_end');
  const supplements=lines.filter(l=>l.startsWith('!Series_supplementary_file\t'))
    .flatMap(geoFields).map(url=>url.replace(/^ftp:/,'https:'));
  const processing=[...new Set(lines.filter(l=>l.startsWith('!Sample_data_processing\t')).flatMap(geoFields))];
  return {ids,titles,metadata,supplements,aliases,crosswalk,processing,samplePlatforms:fields('!Sample_platform_id'),platforms:[...new Set(fields('!Sample_platform_id').length?fields('!Sample_platform_id'):fields('!Series_platform_id'))],organism:[...new Set(fields('!Sample_organism_ch1'))].join(', '),title:fields('!Series_title')[0]||'',types:lines.filter(l=>l.startsWith('!Series_type\t')).flatMap(geoFields),strategies:fields('!Sample_library_strategy'),matrix:end>start+2&&start>=0?lines.slice(start+1,end).join('\n'):''};
}

// Only Series Matrix files from expression arrays are eligible. Require
// broad high intensities in every sample, not a few extreme probe values.
function geoSeriesScale(series,matrix){
  if(!series.types.length || !series.types.every(type=>/^expression profiling by array$/i.test(type)) ||
     series.strategies.some(s=>/seq/i.test(s)))return 'unknown';
  const observed=new Uint32Array(matrix.ids.length);
  const high=new Uint32Array(matrix.ids.length);
  let minimum=Infinity,maximum=-Infinity;
  for(const {values} of matrix.rows){
    for(let i=0;i<values.length;i++){
      const value=values[i];
      if(!Number.isFinite(value))continue;
      minimum=Math.min(minimum,value);
      maximum=Math.max(maximum,value);
      observed[i]++;
      if(value>100)high[i]++;
    }
  }
  // A survival log-rank test describes the endpoint, not the expression scale.
  const logged=series.processing.some(s=>/\blog(?:\s*[-_]?\s*2|₂|arithm(?:ic)?)?\b/i.test(
    s.replace(/\blog[\s‐‑–—-]*rank\b/gi,'')
  ));
  const rma=series.processing.some(s=>/\b(?:gcrma|rma|robust multi[- ]?array average)\b/i.test(s));
  if(logged)return maximum<50&&minimum>-50?'log':'unknown';
  if(rma&&observed.every(n=>n>=100)&&minimum>-50&&maximum<50)return 'log';
  if(minimum<0 || series.processing.some(s=>/\bratios?\b/i.test(s)))return 'unknown';
  if(!observed.every((count,i)=>count>=100 && high[i]>count*.01))return 'unknown';
  for(const {values} of matrix.rows){
    for(let i=0;i<values.length;i++)values[i]=Math.log2(values[i]+1);
  }
  return 'normalized';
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
  const res=await geoFetch(url);
  if(Number(res.headers.get('content-length'))>100*1024*1024)throw Error(lng('压缩文件超过 100 MB','File exceeds 100 MB'));
  const content=/\.gz$/i.test(url)?res.body.pipeThrough(new DecompressionStream('gzip')):res.body;
  const read=new Response(content);
  const excel=/\.xlsx?(?:\.gz)?$/i.test(url);
  // Preserve the leading tab in an empty first header cell.
  const input=excel?await read.arrayBuffer():(await read.text()).replace(/^\uFEFF/,'');
  if(!excel && input.slice(0,8192).includes('\t'))return [{name:filename(url),rows:input}];
  if(!excel && !/[,;]/.test(input.slice(0,8192)))return [];
  const xlsx=await spreadsheet();
  const workbook=xlsx.read(input,{type:excel?'array':'string',raw:true,dense:true,cellFormula:false,cellHTML:false,cellText:false});
  return workbook.SheetNames.map(name=>({name:excel?name:filename(url),
    rows:xlsx.utils.sheet_to_json(workbook.Sheets[name],{header:1,raw:true,defval:'',blankrows:false})}));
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
    `${id} 属于${assay[0]}。这里的导入口适用于 bulk 表达矩阵。${assay[2]?' 请使用单细胞工作区。':''}`,
    `${id} is ${assay[1]}. This version analyzes bulk transcriptomes.${assay[2]?' Use the single-cell workspace.':''}`),true);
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
async function geoGeneSymbols(metadata,matrix){
  if(metadata.organism==='Homo sapiens' && matrix.rows.slice(0,20).every(row=>/^\d+$/.test(row.id)) &&
      metadata.strategies.some(s=>/^RNA-Seq$/i.test(s))){
    try{
      const data=await geoFetch(geoCountsBase+'annot/Human.GRCh38.p13.annot.tsv.gz').then(unzip);
      const symbols=Object.create(null);
      for(const line of data.split('\n')){
        const [gene,symbol]=line.split('\t',2);
        if(gene && symbol && /^\d+$/.test(gene))symbols[gene]=symbol;
      }
      if(Object.keys(symbols).length)return symbols;
    }catch{ /* Keep the original feature IDs if no annotation can be retrieved. */ }
  }
  if(matrix.rows.slice(0,20).some(row=>/_at$|^ILMN_|^A_\d+_P|^\d+$/i.test(row.id)))return platformSymbols(metadata);
  return null;
}

function geoMethodNote(info,zh){
  if(!info)return '';
  const lines=[];
  if(info.converted)lines.push(zh?'归一化表达值经 log₂(x + 1) 转换后进入线性模型。':
    'Normalized expression was transformed as log₂(x + 1) before linear modeling.');
  if(info.quantile)lines.push(zh?'剔除存在缺失值的探针后，对各样本的对数表达值做分位数标准化。':'Probes with missing values were excluded and log intensities were quantile normalized across samples.');
  if(info.kind==='log')lines.push(zh?'直接使用作者提供的对数表达值。':'We used the submitted log-scale expression values.');
  if(info.platforms.length>1)lines.push(zh?'样本来自多个平台（'+info.platforms.join('、')+'），可能存在平台效应。':
    'Samples spanned multiple platforms ('+info.platforms.join(', ')+'), a potential source of technical variation.');
  if(info.external)lines.push(zh?'导入矩阵包含研究设计中明确列出的 '+info.external+' 个外部样本，队列来源与组织部位可能混杂组间差异。':
    'The input matrix included '+info.external+' external samples identified by GSM accession in the study design. Cohort and tissue source may confound the group contrast.');
  return lines.length && !zh?' '+lines.join(' '):lines.join('');
}

function geoAuditButton(matrix,samples,metadata,order){
  const button=document.createElement('button');
  button.type='button';
  button.className='secondary';
  button.textContent=lng('下载样本匹配表','Download sample mapping');
  button.onclick=()=>{
    const columns=['GSM','matrix_column','GEO_title','group','source','platform'];
    const platforms=metadata.metadata.get('platform');
    const rows=samples.map((sample,i)=>[
      sample.id,matrix.names?.[i]||sample.id,sample.title,sample.group,
      metadata.local.has(sample.id)?'series':'external (study design)',
      platforms?.[order[i]] || (metadata.local.has(sample.id)?metadata.platforms[0]:'')
    ]);
    const tsv=[columns,...rows].map(row=>row.map(v=>String(v??'').replace(/[\t\r\n]/g,' ').replace(/^[=+@-]/,"'$&")).join('\t')).join('\n');
    showDownload(null,new File(['\uFEFF'+tsv],datasetFilename('GEO-samples.tsv'),{type:'text/tab-separated-values;charset=utf-8'}),lng);
  };
  $('geoStatus').append(document.createElement('br'),button);
}

async function mountGeoMatrix(id,metadata,matrix,kind,annotation,files,extra=[]){
  const order=matrix.ids.map(sample=>metadata.ids.indexOf(sample));
  if(order.includes(-1))throw Error(lng('样本编号与 GEO 注释不一致。','GSMs do not match GEO metadata.'));
  const options=[...metadata.metadata].map(([label,values])=>({label,values:order.map(i=>values[i]||'')}));
  const titles=order.map(i=>metadata.titles[i]);
  const grouping=GeoMatrix.suggestGroup(options,matrix.names||titles);
  const samples=matrix.ids.map((sample,i)=>({id:sample,title:titles[i],group:grouping?.values[i]||''}));
  if(!annotation)annotation=await geoGeneSymbols(metadata,matrix);
  const external=matrix.ids.filter(sample=>!metadata.local.has(sample)).length;
  const converted=kind==='normalized'||kind==='abundance';
  const imported={kind,external,converted,platforms:metadata.platforms,groupField:grouping?.label||''};
  setData(matrix,samples,id,annotation,options);
  state.geoImport=imported;
  state.geoTitle=metadata.title;
  state.organism=metadata.organism;
  state.geoFiles=files.map(filename);
  state.geoCounts=kind==='counts';
  state.geoTechnology=metadata.types.some(t=>/expression profiling by array/i.test(t))?'array':
    metadata.types.some(t=>/expression profiling by high throughput sequencing/i.test(t))||
    metadata.strategies.some(t=>/^RNA-Seq$/i.test(t))?'rna':'unknown';
  if(state.geoCounts)$('method').value='voom';
  if(grouping){
    $('geoGroup').value=String(options.indexOf(grouping));
    const groups=[...new Set(grouping.values)];
    const ref=groups.find(g=>GeoMatrix.control.test(g));
    if(ref && groups.length===2 && ref!==$('reference').value){
      $('reference').value=ref;
      updateContrast();
    }
  }
  const scale=state.geoCounts?lng('原始 counts · limma/voom','Raw counts · limma/voom'):
    converted?lng('已转换为 log₂(x + 1) · limma','Converted to log₂(x + 1) · limma'):
    kind==='log'?lng('已归一化对数值 · limma','Log-normalized · limma'):lng('请核对表达尺度','Check the input scale');
  const groupCounts=new Map();
  for(const sample of samples)if(sample.group)groupCounts.set(sample.group,(groupCounts.get(sample.group)||0)+1);
  const labels=[...groupCounts].map(([group,n])=>group+' n='+n).join(' / ');
  const info=[
    id+' · '+matrix.ids.length+'/'+metadata.ids.length+lng(' 个样本 · ',' samples · ')+matrix.rows.length.toLocaleString('en-US')+lng(' 个表达特征。',' features.'),
    scale+'。',labels?lng('请核对分组与比较方向。','Verify groups and direction.')+' '+labels:
      lng('请选择分组字段并核对比较方向。','Select a grouping field and verify the contrast.'),
    external?lng('其中 '+external+' 个样本来自研究设计列明的外部队列。请核对来源与取材部位，组别差异可能混入批次或组织差异。',
      external+' external samples were identified in the study design. Cohort or tissue source may confound this contrast.'):'',
    metadata.platforms.length>1?lng('涉及多个平台，请检查批次效应。','Check platform effects across contributing platforms.'):'',
    extra.length?lng('未使用的附加列','Unused columns')+' · '+extra.slice(0,4).join(', '):'',
    state.geoFiles.join(' · ')
  ];
  message('geoStatus',info.filter(Boolean).join(' '));
  geoAuditButton(matrix,samples,metadata,order);
}

async function readGeoTables(url,metadata){
  const found=[];
  let problem;
  for(const sheet of await tableSheets(url)){
    try{
      const table=GeoMatrix.read(sheet,metadata,url);
      if(table)found.push(table);
    }catch(error){problem=error;}
  }
  if(!found.length && problem)throw problem;
  return found;
}

function assembleGeoTables(tables){
  const merged=[];
  for(const table of tables){
    let combined=false;
    for(let i=0;i<merged.length;i++){
      const joined=GeoMatrix.merge(merged[i],table);
      if(!joined)continue;
      merged[i]=joined;
      combined=true;
      break;
    }
    if(!combined)merged.push(table);
  }
  return merged.sort((a,b)=>b.columns.length-a.columns.length ||
    Number(b.kind==='counts')-Number(a.kind==='counts') || a.extra.length-b.extra.length);
}

async function mountSupplement(id,metadata,table){
  const matrix=GeoMatrix.matrix(table,metadata);
  const annotation=Object.keys(table.symbols).length?table.symbols:null;
  await mountGeoMatrix(id,metadata,matrix,table.kind,annotation,table.files,table.extra);
}

// Consult NCBI's independent recount only when the submitted matrices did not
// cover the study. An NCBI count column must still match a series GSM.
async function geoRecounts(id,metadata){
  if(!metadata||!metadata.strategies.some(s=>/^RNA-Seq$/i.test(s)))return [];
  const assembly={'Homo sapiens':'GRCh38.p13','Mus musculus':'GRCm39'}[metadata.organism];
  if(!assembly)return [];
  const folder=geoCountsBase+geoDirectory(id).slice(geoBase.length).split('/')[0]+'/';
  const files=(await geoList(folder)).filter(url=>filename(url).startsWith(id+'_raw_counts_') && /_NCBI\.tsv\.gz$/i.test(url));
  return files.length?files:[folder+id+'_raw_counts_'+assembly+'_NCBI.tsv.gz'];
}

// GEO RAW archives sometimes contain one gene-count table per GSM.
async function geoCountArchive(url,meta){
  const res=await geoFetch(url);
  const limit=100*1024*1024;
  if(+res.headers.get('content-length')>limit)throw Error('TAR > 100 MB');
  const bytes=new Uint8Array(await res.arrayBuffer());
  if(bytes.length>limit)throw Error('TAR > 100 MB');
  const decoder=new TextDecoder();
  const members=new Map();
  for(let offset=0;offset+512<=bytes.length;){
    const field=(start,n)=>decoder.decode(bytes.subarray(offset+start,offset+start+n)).split('\0')[0].trim();
    const name=field(0,100).split('/').pop();
    const length=parseInt(field(124,12),8);
    if(!name||!Number.isSafeInteger(length)||length<0||offset+512+length>bytes.length)break;
    const start=offset+512;
    offset=start+Math.ceil(length/512)*512;
    const id=name.match(/^(GSM\d+)[_.-]/)?.[1];
    if(!meta.local.has(id)||!/counts?/i.test(name)||!/\.(txt|tsv)(\.gz)?$/i.test(name))continue;
    if(members.has(id))throw Error('Multiple count files for '+id);
    members.set(id,{name,buffer:bytes.subarray(start,start+length)});
  }
  if(members.size!==meta.ids.length||meta.ids.length>500)return null;
  const data=new Map(),symbols=Object.create(null),columns=[];
  for(const [id,{name,buffer}] of members){
    message('geoStatus',lng('正在合并样本计数','Combining counts')+' · '+(columns.length+1)+' / '+members.size);
    const stream=new Blob([buffer]).stream();
    const input=await new Response(/\.gz$/i.test(name)?stream.pipeThrough(new DecompressionStream('gzip')):stream).text();
    const lines=input.trim().split(/\r?\n/);
    const fields=lines.shift().trim().split(/\s+/);
    const gene=fields.findIndex(s=>/^gene(_?id)?$/i.test(s));
    const symbol=fields.findIndex(s=>/^gene_?(name|symbol)$/i.test(s));
    const last=fields.length-1;
    if(gene<0||gene===last||fields.slice(0,last).some(s=>!/^(gene|gene_?(id|type|name|symbol|biotype)|length)$/i.test(s)))return null;
    const match=meta.resolve(fields[last]);
    if(match&&match!==id)return null;
    const seen=new Set();
    for(const line of lines){
      const parts=line.trim().split(/\s+/);
      const key=parts[gene], value=Number(parts[last]);
      if(parts.length!==fields.length||!key||seen.has(key)||!Number.isSafeInteger(value)||value<0)return null;
      seen.add(key);
      if(!columns.length){
        data.set(key,new Float64Array(members.size));
        if(symbol>=0)symbols[key]=parts[symbol];
      }
      if(!data.has(key)||(symbol>=0&&parts[symbol]!==symbols[key]))return null;
      data.get(key)[columns.length]=value;
    }
    if(!seen.size||seen.size!==data.size)return null;
    columns.push({id,name});
  }
  return {kind:'counts',data,symbols,columns,files:[url],extra:[]};
}

async function importGeo(id){
  if(id==='GSE24807'){
    message('geoStatus',lng('正在读取 GSE24807 和 GPL2895 注释…','Loading GSE24807 and GPL2895…'));
    const [raw,samples,annotation]=await Promise.all([
      response('GSE24807-log.tsv.gz').then(unzip),
      response('GSE24807-samples.json').then(res=>res.json()),
      response('GPL2895.json.gz').then(unzip).then(JSON.parse)
    ]);
    const matrix=parseMatrix(raw);
    if(matrix.ids.length!==samples.length||matrix.ids.some((id,i)=>id!==samples[i].id))throw Error('GSE24807 sample alignment failed.');
    setData(matrix,samples,id,annotation);
    Object.assign(state,{geoTechnology:'array',organism:'Homo sapiens',geoTitle:'NASH vs normal liver',
      geoFiles:['GSE24807_series_matrix.txt.gz','GPL2895.annot.gz'],
      geoImport:{kind:'normalized',converted:true,platforms:['GPL2895'],external:0,groupField:'disease state',quantile:true}});
    message('geoStatus',lng('已导入 GSE24807 · CodeLink 肝组织芯片。对照与病例的样本来源不同，请核对比较方向。','Loaded GSE24807 · CodeLink liver array. Controls and cases differ in tissue sourcing. Check the contrast.'));
    return;
  }
  const dir=geoDirectory(id),matrixDir=dir+'matrix/',suppDir=dir+'suppl/';
  const files=$('geoFiles');
  files.replaceChildren();
  message('geoStatus',lng('正在检查 GEO 平台、样本信息和表达矩阵…','Checking GEO platforms, sample metadata and matrices…'));
  const canonical=matrixDir+id+'_series_matrix.txt.gz';
  const [main,suppFiles]=await Promise.all([readGeoSeries(canonical).catch(()=>null),geoList(suppDir)]);
  const listed=main?[canonical]:(await geoList(matrixDir)).filter(url=>/_series_matrix\.txt\.gz$/i.test(url));
  const records=new Map(), failures=new Map();
  for(const url of listed){
    try{
      const meta=seriesMetadata(main||await readGeoSeries(url));
      if(!meta.ids.length)throw Error(lng('没有样本注释','Missing sample metadata'));
      records.set(url,meta);
    }catch(error){failures.set(url,error.message);}
  }
  const eligible=[...records].filter(([,record])=>!geoAssay(record));
  if(!eligible.length && records.size && records.size===listed.length){
    rejectGeoAssay(id,records.values().next().value);
    return;
  }
  // Platforms may share a submitted gene matrix, but array probes or
  // different species must never be concatenated just because the GSE matches.
  const sameSpecies=new Set(eligible.map(([,r])=>r.organism)).size===1;
  const compatible=sameSpecies && (eligible.length===1 || eligible.every(([,r])=>
    r.types.some(t=>/expression profiling by high throughput sequencing/i.test(t))));
  const metadata=compatible?GeoMatrix.combine(eligible.map(([,r])=>r)):null;
  const complete=records.size===listed.length && eligible.length===listed.length;
  const supplements=[...new Set([...suppFiles,...eligible.flatMap(([,r])=>r.supplements)])]
    .filter(url=>url.startsWith(suppDir)&&!url.slice(suppDir.length).includes('/'));
  if(complete && eligible.length===1 && eligible[0][1].matrix && metadata.ids.length===metadata.local.size){
    const [url,series]=eligible[0];
    try{
      const matrix=parseMatrix(series.matrix);
      if(matrix.ids.length===metadata.ids.length && matrix.ids.every(x=>metadata.local.has(x))){
        await mountGeoMatrix(id,metadata,matrix,geoSeriesScale(series,matrix),null,[url]);
        return;
      }
    }catch(error){failures.set(url,error.message);}
  }

  const candidates=supplements.filter(url=>matrixExtensions.test(url))
    .sort((a,b)=>GeoMatrix.priority(b)-GeoMatrix.priority(a));
  const coverage=new Map();
  let ready=[];
  async function findTable(url){
    message('geoStatus',lng('正在下载并匹配样本列 · ','Matching sample columns · ')+filename(url));
    try{
      const tables=await readGeoTables(url,metadata);
      coverage.set(url,Math.max(0,...tables.map(t=>t.columns.length)));
      ready=assembleGeoTables([...ready,...tables]);
      return ready.find(t=>t.columns.length===metadata.ids.length);
    }catch(error){
      failures.set(url,error.message);
      return null;
    }
  }

  if(metadata && complete){
    for(const url of candidates){
      const best=await findTable(url);
      if(best)return mountSupplement(id,metadata,best);
    }
    const perSample=eligible.some(([,r])=>r.aliases.some(list=>list.some(v=>/GSM\d+.*count/i.test(v)))) &&
      metadata.ids.every(id=>metadata.local.has(id)) &&
      eligible.every(([,r])=>r.strategies.some(s=>/^RNA-Seq$/i.test(s)));
    if(perSample){
      for(const url of supplements.filter(s=>/_RAW\.tar$/i.test(s))){
        try{
          const table=await geoCountArchive(url,metadata);
          if(table)return mountSupplement(id,metadata,table);
        }catch(error){failures.set(url,error.message);}
      }
    }
    for(const url of await geoRecounts(id,metadata)){
      const best=await findTable(url);
      if(best)return mountSupplement(id,metadata,best);
      if(coverage.get(url))supplements.push(url);
    }
  }
  const matched=ready[0]?.columns.length||0;
  let reason;
  if(!records.size)reason=lng('未能读取 GEO 样本信息，请检查编号或稍后重试。','Unable to retrieve GEO sample metadata. Check the accession or retry.');
  else if(!complete||!compatible)reason=lng('平台数据不完整或涉及不同实验类型。请在下方核对并选择单个平台。','Missing or incompatible platforms. Select an individual platform below.');
  else if(matched)reason=lng('最佳矩阵可靠匹配 '+matched+'/'+metadata.ids.length+' 个样本。请核对覆盖范围后选择导入。','The best matrix matched '+matched+'/'+metadata.ids.length+' samples. Review coverage before importing.');
  else if(candidates.length)reason=lng('已检查表达文件，未能唯一匹配样本列。请查看下方文件及原因。','Could not uniquely align the expression columns. See the file details below.');
  else reason=lng('未找到可直接读取的表达矩阵。仅有 FASTQ、BAM 或 CEL 的研究需先定量或预处理。','No readable expression matrix was located. FASTQ, BAM or CEL files require quantification or preprocessing.');
  message('geoStatus',reason,true);
  for(const url of [...new Set([...listed,...supplements])]){
    const link=document.createElement('a');
    link.href=url;link.target='_blank';link.rel='noopener';link.textContent=filename(url);
    const item=document.createElement('li');item.append(link);
    if(failures.has(url))item.append(' · '+failures.get(url));
    if(coverage.has(url))item.append(lng(' · 匹配 ',' · matched ')+coverage.get(url)+'/'+metadata.ids.length);
    const series=records.get(url);
    if(series || metadata && matrixExtensions.test(url) && !listed.includes(url)){
      const button=document.createElement('button');
      button.type='button';button.className='secondary';
      button.textContent=series?lng('导入该平台','Import this platform'):lng('导入此文件','Import this file');
      button.onclick=()=>action('geo','geoStatus',async()=>{
        if(series && rejectGeoAssay(id,series))return;
        const scope=series?GeoMatrix.combine([series]):metadata;
        if(series?.matrix){
          const matrix=parseMatrix(series.matrix);
          await mountGeoMatrix(id,scope,matrix,geoSeriesScale(series,matrix),null,[url]);
        }else{
          const matches=[];
          for(const candidate of series?candidates:[url]){
            message('geoStatus',lng('正在匹配样本列 · ','Matching columns · ')+filename(candidate));
            try{matches.push(...await readGeoTables(candidate,scope));}
            catch(error){if(!series)throw error;}
            if(assembleGeoTables(matches).some(x=>x.columns.length===scope.ids.length))break;
          }
          const chosen=assembleGeoTables(matches).find(x=>x.columns.length>=4);
          if(!chosen)throw Error(lng('可唯一匹配的样本不足 4 个。请查看 GEO 实验说明。','Fewer than four unique matches. Check the original experiment.'));
          await mountSupplement(id,scope,chosen);
        }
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
      `识别为${assay[0]}。此入口适用于 bulk 表达矩阵。${assay[2]?' 请使用单细胞工作区。':''}`,
      `Identified as ${assay[1]}. The current workflow supports bulk transcriptomes.${assay[2]?' Use the single-cell workspace.':''}`)};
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
