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
  message('tcgaStatus',lng(
    `TCGA-${code}：${t} 个原发肿瘤、${n} 个正常组织，${size(matrix.rows.length)} 个蛋白编码基因。每位参与者保留一个样本；同时有两类样本时优先保留正常组织。`,
    `TCGA-${code}: ${t} primary tumors, ${n} solid tissue normals, and ${size(matrix.rows.length)} protein-coding genes. One sample per participant; normal tissue takes precedence for participants with both types.`));
}
const bundledTcga=new Set(['LIHC','ESCA']);
async function loadBundledTcga(code){
  message('tcgaStatus',lng(`正在读取站点内置的 TCGA-${code} 表达矩阵…`,`Loading the bundled TCGA-${code} expression matrix…`));
  const prefix='tcga-'+code.toLowerCase();
  const [genes,samples,first,second]=await Promise.all([
    tcgaSymbols(),
    response(prefix+'-samples.json').then(r=>r.json()),
    response(prefix+'-1.tsv.gz').then(unzip).then(parseMatrix),
    response(prefix+'-2.tsv.gz').then(unzip).then(parseMatrix)
  ]);
  if(second.ids.join('\t')!==first.ids.join('\t')||samples.map(s=>s.id).join('\t')!==first.ids.join('\t'))
    throw Error('TCGA sample IDs do not match.');
  first.rows.push(...second.rows);
  mountTcga(first,samples,genes,code);
}
function tcgaSampleColumns(fields){
  const keep=new Map();
  const columns=fields.slice(1).map((id,i)=>({
    id,i:i+1,matched:id.match(/^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})-(01|11)[A-Z]?$/)
  })).filter(item=>item.matched).sort((a,b)=>a.id.localeCompare(b.id));
  for(const [code,group] of [['11',normal],['01',tumor]]){
    for(const {id,i,matched} of columns){
      if(matched[2]===code&&!keep.has(matched[1]))keep.set(matched[1],{id,i,group});
    }
  }
  return [...keep.values()];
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
  return {matrix:{ids:selected.map(row=>row.id),rows},samples:selected.map(({id,group})=>({id,group}))};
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

options('tcgaCodes',tcgaProjects.map(code=>['TCGA-'+code,'TCGA-'+code]));
$('tcgaDirectForm').onsubmit=event=>{
  event.preventDefault();
  if($('demo').disabled)return;
  const code=$('tcgaAccession').value.trim().toUpperCase().replace(/^TCGA[ -]?/,'');
  if(!tcgaProjects.includes(code)){
    clearImportStatus();
    message('tcgaStatus',lng('请输入可用的 TCGA 项目编号，例如 TCGA-LIHC 或 TCGA-BRCA。','Enter a TCGA project ID, such as TCGA-LIHC or TCGA-BRCA.'),true);
    return;
  }
  const button=event.currentTarget.querySelector('button');
  button.disabled=true;
  action('tcgaDirectForm','tcgaStatus',()=>bundledTcga.has(code)?loadBundledTcga(code):loadGdcProject(code))
    .finally(()=>{button.disabled=false;});
};
