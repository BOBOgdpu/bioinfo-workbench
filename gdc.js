'use strict';

const gdcBase='https://api.gdc.cancer.gov';
const TCGA_GROUP_CAP=20;
async function gdcResponse(path){
  const transient=new Set([408,425,429,500,502,503,504]);
  for(let attempt=0;;attempt++){
    let failure,delay=750*2**attempt;
    try{
      const res=await fetch(gdcBase+path,{signal:AbortSignal.timeout(25000)});
      if(res.ok)return res;
      failure=Error('GDC HTTP '+res.status);
      failure.retryable=transient.has(res.status);
      const retryAfter=res.headers.get('Retry-After');
      if(/^\d+$/.test(retryAfter||''))delay=Math.min(10000,Math.max(delay,Number(retryAfter)*1000));
    }catch(error){
      failure=Error(error.name==='TimeoutError'?'GDC timeout':'GDC network or browser access');
      failure.retryable=true;
    }
    if(!failure.retryable||attempt>=2)throw failure;
    await new Promise(resolve=>setTimeout(resolve,delay));
  }
}
function gdcFailureSummary(failures){
  const counts=new Map();
  for(const {reason} of failures)counts.set(reason,(counts.get(reason)||0)+1);
  return [...counts].map(([reason,n])=>`${reason} × ${n}`).join(', ');
}

function selectGdcSamples(hits,cap=TCGA_GROUP_CAP){
  const candidates=[];
  for(const hit of hits){
    if(!/^[a-f0-9-]{36}$/i.test(hit.file_id||''))continue;
    const entity=hit.associated_entities?.find(item=>item.entity_type==='aliquot');
    const barcode=entity?.entity_submitter_id?.match(/^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})-(01|11)[A-Z]/);
    if(!barcode)continue;
    const group=barcode[2]==='11'?normal:tumor;
    candidates.push({id:barcode[0],participant:barcode[1],group,file:hit.file_id,aliquot:entity.entity_submitter_id});
  }
  candidates.sort((a,b)=>a.aliquot.localeCompare(b.aliquot)||a.file.localeCompare(b.file));
  const eligible=tcgaTissues(candidates);
  const groups=new Map([normal,tumor].map(group=>[group,eligible.filter(s=>s.group===group)]));
  const byPatient=participantDesign(eligible).blocks;
  const pairs=[...byPatient.values()].filter(items=>new Set(items.map(i=>eligible[i].group)).size===2);
  const picked=[];
  function spread(items,n){
    return Array.from({length:n},(_,i)=>items[Math.floor((i+.5)*items.length/n)]);
  }
  for(const pair of spread(pairs,Math.min(pairs.length,cap))){
    for(const group of groups.keys())picked.push(eligible[pair.find(i=>eligible[i].group===group)]);
  }
  for(const [group,list] of groups){
    const rest=list.filter(item=>!picked.includes(item));
    const slots=cap-picked.filter(s=>s.group===group).length;
    picked.push(...spread(rest,Math.min(rest.length,slots)));
  }
  return {picked,counts:[...groups.values()].map(list=>list.length)};
}
async function findGdcSamples(code,cap=TCGA_GROUP_CAP){
  const fields={
    'cases.project.project_id':['TCGA-'+code],
    'files.analysis.workflow_type':['STAR - Counts'],
    'files.access':['open'],
    'files.data_type':['Gene Expression Quantification'],
    'cases.samples.sample_type':['Solid Tissue Normal','Primary Tumor']
  };
  const filter={op:'and',content:Object.entries(fields).map(([field,value])=>({op:'in',content:{field,value}}))};
  const query=new URLSearchParams({
    filters:JSON.stringify(filter),size:'1500',sort:'file_id:asc',
    fields:'file_id,associated_entities.entity_submitter_id,associated_entities.entity_type'
  });
  const hits=[];
  for(let from=0;;from+=1500){
    query.set('from',String(from));
    const {data}=await gdcResponse('/files?'+query).then(r=>r.json());
    hits.push(...data.hits);
    if(from+data.hits.length>=data.pagination.total||!data.hits.length)break;
  }
  return selectGdcSamples(hits,cap);
}
function starTpm(text){
  const lines=text.split(/\r?\n/);
  const model=lines.find(line=>line.startsWith('# gene-model:'))||'';
  const header=lines.findIndex(line=>line.startsWith('gene_id\t'));
  const keys=(lines[header]||'').split('\t');
  const geneType=keys.indexOf('gene_type'),symbol=keys.indexOf('gene_name'),tpm=keys.indexOf('tpm_unstranded');
  if(Math.min(geneType,symbol,tpm)<0)throw Error('The GDC file does not contain STAR TPM.');
  const genes=new Map();
  for(let i=header+1;i<lines.length;i++){
    const row=lines[i].split('\t');
    if(row[geneType]!=='protein_coding'||!/^ENSG\d+(?:\.\d+)?$/.test(row[0]))continue;
    const id=row[0].split('.')[0],cell=row[tpm],value=Number(cell);
    if(cell?.trim()&&Number.isFinite(value)&&value>=0)genes.set(id,{name:row[symbol],value:Math.log2(value+1)});
  }
  if(!genes.size)throw Error('No protein-coding TPM rows found in a GDC sample.');
  return {genes,model};
}
async function loadGdcProject(code){
  message('tcgaStatus',lng(`正在查询 TCGA-${code} 的 GDC 样本…`,`Finding GDC samples for TCGA-${code}…`));
  const chosen=Number($('gdcCap').value);
  const cap=[20,50,100].includes(chosen)?chosen:TCGA_GROUP_CAP;
  const {picked,counts}=await findGdcSamples(code,cap);
  if(picked.length<4||counts[1]<2)throw Error(lng(
    `TCGA-${code} 可用样本为原发肿瘤 ${counts[1]} 个、正常组织 ${counts[0]} 个，无法完成当前肿瘤与正常组织的两组比较（每组至少 2 个）。`,
    `TCGA-${code} has ${counts[1]} eligible primary tumors and ${counts[0]} normal tissues. This contrast requires at least two samples per group.`));
  const downloaded=new Array(picked.length), failed=[];
  $('tcgaProject').value=code;
  linkTcga();
  let progress=0;
  for(let start=0;start<picked.length;start+=3){
    await Promise.all(picked.slice(start,start+3).map(async (sample,offset)=>{
      try{
        const text=await gdcResponse('/data/'+sample.file).then(r=>r.text());
        downloaded[start+offset]={sample,...starTpm(text)};
      }catch(error){failed.push({id:sample.id,reason:error.message});}
      progress++;
      message('tcgaStatus',lng(
        `正在获取 TCGA-${code}：${progress}/${picked.length} 个样本已处理，${failed.length} 个失败…`,
        `Loading TCGA-${code}: ${progress}/${picked.length} samples processed, ${failed.length} failed…`));
    }));
  }
  const values=downloaded.filter(Boolean);
  const loadedNormal=values.filter(result=>result.sample.group===normal).length;
  const loadedTumor=values.length-loadedNormal;
  if(values.length<4||loadedTumor<2)throw Error(lng(
    `仅成功加载 ${loadedTumor} 个肿瘤、${loadedNormal} 个正常样本，${failed.length} 个文件失败（${gdcFailureSummary(failed)}）。可在「更多导入方式」下载并导入同项目的 Xena 矩阵。`,
    `Only ${loadedTumor} tumors and ${loadedNormal} normals loaded; ${failed.length} files failed (${gdcFailureSummary(failed)}). Download and import the project’s Xena matrix under More import options.`));
  const model=values[0].model;
  if(values.some(result=>result.model!==model))throw Error(lng('这些文件采用不同基因注释版本。','These files use multiple gene annotation versions.'));
  const symbols=Object.create(null),rows=[];
  for(const [id,gene] of values[0].genes){
    if(!values.every(result=>result.genes.has(id)))continue;
    symbols[id]=gene.name;
    rows.push({id,values:Float64Array.from(values,result=>result.genes.get(id).value)});
  }
  if(!rows.length)throw Error(lng('在这些样本之间未匹配到共同表达特征。','No shared expression features were found.'));
  const mounted=values.map(({sample})=>({...sample,model}));
  mountTcga({ids:mounted.map(row=>row.id),rows},mounted,symbols,code);
  state.tcgaProvider='gdc';
  state.tcgaFailed=failed.length;
  state.gdcEligible=counts;
  state.gdcCap=cap;
  const suffix=document.createElement('p');
  suffix.textContent=lng(
    `GDC 可选样本：肿瘤 ${counts[1]}、正常 ${counts[0]}。本次优先成对纳入，每组最多 ${cap} 例。`,
    `Eligible GDC samples: ${counts[1]} tumor and ${counts[0]} normal. This import prioritizes complete pairs, with a cap of ${cap} per group.`);
  $('tcgaStatus').append(suffix);
  if(loadedNormal<2){
    const note=document.createElement('p');
    note.textContent=lng('正常组织不足两例，可运行细胞衰老方案。前四套方案需要补充对照或指定两个有效组别。','Fewer than two normal specimens. Senescence analysis is available. The first four plans require two eligible groups.');
    $('tcgaStatus').append(note);
  }
  if(failed.length){
    const note=document.createElement('p');
    note.textContent=lng('以下样本下载失败，未纳入：','Download failed for these excluded samples: ')+failed.map(f=>f.id).sort().join(', ')+' ('+gdcFailureSummary(failed)+')';
    $('tcgaStatus').append(note);
  }
}
