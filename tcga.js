'use strict';

const tcgaProjects='ACC BLCA BRCA CESC CHOL COAD DLBC ESCA GBM HNSC KICH KIRC KIRP LAML LGG LIHC LUAD LUSC MESO OV PAAD PCPG PRAD READ SARC SKCM STAD TGCT THCA THYM UCEC UCS UVM'.split(' ');
const tcgaHub='https://gdc.xenahubs.net/download/';
const tcgaFile=code=>`TCGA-${code}.star_tpm.tsv.gz`;
const normal='Solid Tissue Normal',tumor='Primary Solid Tumor';
let tcgaAnnotations;
function tcgaSymbols(){
  if(!tcgaAnnotations)tcgaAnnotations=response('tcga-symbols.json').then(r=>r.json()).catch(error=>{tcgaAnnotations=null;throw error;});
  return tcgaAnnotations;
}
function mountTcga(matrix,samples,genes,code){
  setData(matrix,samples,'TCGA-'+code,genes);
  state.organism='Homo sapiens';
  state.tcga=true;
  state.tcgaProvider='xena';
  state.tcgaFailed=0;
  const n=samples.filter(sample=>sample.group===normal).length,t=samples.length-n;
  const design=participantDesign(samples);
  message('tcgaStatus',lng(
    'TCGA-'+code+' · '+t+' 个原发肿瘤、'+n+' 个正常组织，'+size(matrix.rows.length)+' 个蛋白编码基因。'+design.paired+' 位患者提供两组组织，全部纳入。',
    'TCGA-'+code+' · '+t+' primary tumors, '+n+' normal samples and '+size(matrix.rows.length)+' protein-coding genes. Both tissues retained for '+design.paired+' participants.'));
}
const bundledTcga=new Set(['LIHC','ESCA']);

// OS is a patient-level endpoint. Never align a clinical file by column position.
async function tcgaFollowUp(samples){
  const project=state.source;
  const code=project.slice(5);
  if(!state.tcga||!tcgaProjects.includes(code))throw Error('Unknown TCGA project.');
  const primary=samples.filter(s=>/-01[A-Z]?$/.test(s.id));
  const patients=new Map(primary.map(s=>[s.id.slice(0,12),s]));
  const records=new Map();
  let source;
  if(bundledTcga.has(code)){
    const raw=await response('tcga-'+code.toLowerCase()+'-survival.tsv'+releaseQuery).then(res=>res.text());
    const [header,...rows]=cells(raw);
    if(header.join('|')!=='sample|OS.time|OS|_PATIENT')throw Error('Unexpected Xena survival fields.');
    for(const [sample,time,event,id] of rows){
      if(!patients.has(id)||sample.slice(0,12)!==id||!/-01[A-Z]?$/.test(sample))continue;
      if(!Number.isFinite(+time)||!(+time>0)||!/^[01]$/.test(event))continue;
      const previous=records.get(id);
      if(previous&&(previous[0]!==+time||previous[1]!==+event))throw Error('Conflicting patient endpoints in Xena.');
      records.set(id,[+time,+event]);
    }
    source='UCSC Xena GDC Hub · '+project+'.survival.tsv.gz · OS.time / OS';
  }else{
    const result=await planTcgaSurvival([...patients.values()],project);
    for(const [sample,pair] of result.survival)records.set(sample.slice(0,12),pair);
    source=result.source;
  }
  const aligned=samples.map(s=>/-01[A-Z]?$/.test(s.id)?records.get(s.id.slice(0,12)):null);
  return {source,metadata:[
    {label:'overall survival days',values:aligned.map(pair=>pair?.[0]??'')},
    {label:'os event',values:aligned.map(pair=>pair?.[1]??'')}
  ]};
}

async function loadBundledTcga(code){
  message('tcgaStatus',lng(`正在读取站点内置的 TCGA-${code} 表达矩阵…`,`Loading the bundled TCGA-${code} expression matrix…`));
  const prefix='tcga-'+code.toLowerCase();
  const [genes,samples,first,second,paired]=await Promise.all([
    tcgaSymbols(),
    response(prefix+'-samples.json').then(r=>r.json()),
    response(prefix+'-1.tsv.gz').then(unzip).then(parseMatrix),
    response(prefix+'-2.tsv.gz').then(unzip).then(parseMatrix),
    response(prefix+'-paired.tsv.gz').then(unzip).then(parseMatrix)
  ]);
  if(second.ids.join('\t')!==first.ids.join('\t')||samples.map(s=>s.id).join('\t')!==first.ids.join('\t'))
    throw Error('TCGA sample IDs do not match.');
  first.rows.push(...second.rows);
  if(first.rows.length!==paired.rows.length||first.rows.some((row,j)=>row.id!==paired.rows[j].id))
    throw Error('Paired TCGA expression features do not match.');
  const columns=tcgaSampleColumns(['feature',...first.ids,...paired.ids]);
  const split=first.ids.length;
  const merged=first.rows.map((row,j)=>({
    id:row.id,
    values:Float64Array.from(columns,({i})=>i<=split?row.values[i-1]:paired.rows[j].values[i-split-1])
  }));
  mountTcga({ids:columns.map(s=>s.id),rows:merged},columns,genes,code);
  state.bundledTcga=true;
}

// Multiple files for one sample barcode are technical duplicates, not additional tissues.
function tcgaTissues(candidates){
  const unique=new Map();
  for(const item of candidates){
    if(!unique.has(item.id))unique.set(item.id,{...item,participant:item.id.slice(0,12)});
  }
  return [...unique.values()].sort((a,b)=>a.group===b.group?a.id.localeCompare(b.id):a.group===normal?-1:1);
}

function tcgaSampleColumns(fields){
  const candidates=[];
  fields.slice(1).forEach((id,j)=>{
    const matched=id.match(/^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-(01|11)[A-Z]?$/);
    if(matched)candidates.push({id,i:j+1,group:matched[1]==='11'?normal:tumor});
  });
  return tcgaTissues(candidates.sort((a,b)=>a.id.localeCompare(b.id)));
}
async function parseTcgaDownload(file,genes){
  const stream=/\.gz$/i.test(file.name)?file.stream().pipeThrough(new DecompressionStream('gzip')):file.stream();
  const reader=stream.pipeThrough(new TextDecoderStream()).getReader();
  let selected,carry='',used=0;
  const rows=[],seen=new Set();
  function line(text){
    const fields=text.replace(/\r$/,'').split('\t');
    if(!selected){
      if(!/^\uFEFF?Ensembl_ID$/i.test(fields[0])&&fields[0]!=='Ensembl_ID')throw Error('Expected the Xena GDC STAR TPM Ensembl_ID matrix.');
      selected=tcgaSampleColumns(fields);
      if(selected.length<4)throw Error('Fewer than four eligible TCGA samples were found.');
      if(selected.length>1500)throw Error('This cohort exceeds the browser sample limit (1,500).');
      return;
    }
    const id=fields[0].split('.')[0];
    if(!Object.hasOwn(genes,id)||seen.has(id))return;
    seen.add(id);
    rows.push({id,values:Float64Array.from(selected,({i})=>{
      const cell=fields[i];return cell?.trim()?Number(cell):NaN;
    })});
  }
  try{
    for(;;){
      const {value,done}=await reader.read();
      if(done)break;
      used+=value.length;
      if(used>1e9)throw Error('The decompressed file exceeds the browser import limit.');
      const lines=(carry+value).split('\n');
      carry=lines.pop();
      for(const row of lines)line(row);
    }
    if(carry)line(carry);
  }finally{await reader.cancel().catch(()=>{});}
  if(!selected||!rows.length)throw Error('No matching protein-coding expression rows were found.');
  return {matrix:{ids:selected.map(row=>row.id),rows},samples:selected};
}
options('tcgaProject',tcgaProjects.map(code=>[code,'TCGA-'+code]),'LIHC');
function linkTcga(){
  $('tcgaSource').href=tcgaHub+tcgaFile($('tcgaProject').value);
}
$('tcgaProject').onchange=linkTcga;
linkTcga();
$('tcgaDemo').onclick=()=>{if(!$('demo').disabled)action('tcgaDemo','tcgaStatus',()=>loadBundledTcga('LIHC'));};
$('tcgaImport').onclick=()=>{
  if($('demo').disabled)return;
  action('tcgaImport','tcgaStatus',async()=>{
    const file=$('tcgaLocal').files[0],code=$('tcgaProject').value;
    if(!file||!new RegExp('^TCGA-'+code+'\\.star_tpm\\.tsv(?:\\.gz)?$','i').test(file.name))
      throw Error(lng('请选择与所选项目同名的 Xena STAR TPM 文件。','Choose the Xena STAR TPM file for the selected project.'));
    message('tcgaStatus',lng('正在读取并匹配样本…','Reading the matrix and matching samples…'));
    const genes=await tcgaSymbols();
    const {matrix,samples}=await parseTcgaDownload(file,genes);
    mountTcga(matrix,samples,genes,code);
  });
};

function tcgaProjectCode(value){
  const code=value.trim().toUpperCase().replace(/^TCGA[ -]?/,'');
  return tcgaProjects.includes(code)?code:'';
}
async function importTcgaProject(code){
  $('tcgaAccession').value='TCGA-'+code;
  $('tcgaProject').value=code;
  linkTcga();
  await action('tcgaDirectForm','tcgaStatus',()=>bundledTcga.has(code)?loadBundledTcga(code):loadGdcProject(code));
}
options('tcgaCodes',tcgaProjects.map(code=>['TCGA-'+code,'TCGA-'+code]));
$('tcgaDirectForm').onsubmit=event=>{
  event.preventDefault();
  if($('demo').disabled)return;
  const code=tcgaProjectCode($('tcgaAccession').value);
  if(!code){
    clearImportStatus();
    message('tcgaStatus',lng('请输入可用的 TCGA 项目编号，例如 TCGA-LIHC 或 TCGA-BRCA。','Enter a TCGA project ID, such as TCGA-LIHC or TCGA-BRCA.'),true);
    return;
  }
  const button=event.currentTarget.querySelector('button');
  button.disabled=true;
  importTcgaProject(code)
    .finally(()=>{button.disabled=false;});
};
