'use strict';
const form = el('jobForm'), fields = form.elements;
const codeFiles = ['core.py','run.py','example.py','regulation.py','requirements.txt','requirements-scenic.txt',
  'communication.R','clinical.R','advanced.R','annotate.R','cleanup.R','setup.R','README.md','workbench.ipynb'];
const mtxName = /^(matrix\.mtx|barcodes\.tsv|features\.tsv|genes\.tsv)(\.gz)?$/;
const resourceName = /^(marker_genes\.txt|cellmarker\.tsv|reference\.tsv|labels\.txt|allTFs\.txt|motifs\.tbl|gene_order\.tsv|normal_types\.txt|go_bp\.gmt|kegg\.gmt|.+\.genes_vs_motifs\.rankings\.feather)$/;
const jobMessage = message => el('jobStatus').textContent = message;
function sampleSheet(){
  let s='cell\tsample\tdonor\tgroup\tcell_type\tlibrary\tclinical\n';
  for(let n=1;n<=4;n++) for(const group of ['CTRL','STIM']){
    const sample='D'+n+'-'+group;
    s+=sample+'-AAAC\t'+sample+'\tD'+n+'\t'+group+'\tB cells\t'+sample+'\t\n';
  }
  saveFile(new Blob([s],{type:'text/tab-separated-values;charset=utf-8'}),'meta-template.tsv');
}
el('template').onclick=el('template2').onclick=sampleSheet;
el('newJob').onclick=()=>{
  fields.plan.value=String(plan);
  el('job').showModal();
};
el('close').onclick=()=>el('job').close();
el('inputMode').onchange=()=>{
  const example=el('inputMode').value==='example';
  el('own').disabled=el('own').hidden=example;
  fields.focus.value=example?'CD14+ Monocytes':'';
  fields.root.value='';
  jobMessage(example?'重算将从 NCBI 下载原始计数与作者提供的单细胞标注。':'');
};

async function inspectMetadata(fill=false){
  const file=el('meta').files[0];
  if(!file) return;
  const rows=tsv(await file.text());
  if(!rows.length||['cell','sample','donor','group'].some(k=>!(k in rows[0])))
    throw Error('请核对制表符分隔的表头 cell、sample、donor、group。');
  const ids=new Set(), groups=new Map(), samples=new Map(), types=new Set();
  for(const row of rows){
    if(!row.cell||!row.sample||!row.donor||!row.group||ids.has(row.cell)) throw Error('发现空字段或重复的细胞 ID。');
    ids.add(row.cell);
    const key=JSON.stringify([row.donor,row.group]);
    if(samples.has(row.sample)&&samples.get(row.sample)!==key) throw Error('同一个 sample 对应多个供者或组别，请核对 '+row.sample);
    samples.set(row.sample,key);
    if(!groups.has(row.group)) groups.set(row.group,new Set());
    groups.get(row.group).add(row.donor);
    if(row.cell_type) types.add(row.cell_type);
  }
  if(groups.size!==2) throw Error('当前仅支持两组，细胞表中检测到 '+groups.size+' 组。');
  const [a,b]=groups.keys(), paired=[...groups.get(a)].filter(id=>groups.get(b).has(id)).length;
  el('inspect').textContent=fmt(ids.size)+' 个条码 · '+samples.size+' 个样本 · '+a+' / '+b+' 各有 '+
    groups.get(a).size+' / '+groups.get(b).size+' 名供者 · '+paired+' 对。'+
    ((paired||Math.min(groups.get(a).size,groups.get(b).size))<3?'生物学重复不足，差异检验将跳过。':'请核对比较方向。');
  el('labels').replaceChildren(new Option(a,a),new Option(b,b));
  el('types').replaceChildren(...Array.from(types,x=>new Option(x,x)));
  if(fill){fields.reference.value=a;fields.test.value=b;}
  if(!groups.has(fields.reference.value)||!groups.has(fields.test.value))throw Error('组名与细胞表不一致。');
}
el('meta').onchange=async()=>{
  el('inspect').textContent='';
  try{await inspectMetadata(true)}catch(e){el('inspect').textContent=e.message}
};
async function downloadCode(event){
  const button=event.currentTarget;
  button.disabled=true;
  const zip=new JSZip();
  try{
    await Promise.all(codeFiles.map(async file=>{
      const response=await fetch('sc/'+file);
      if(!response.ok)throw Error('读取代码失败 '+file);
      zip.file('sc/'+file,await response.blob());
    }));
    saveFile(await zip.generateAsync({type:'blob'}),'SingleCell-code.zip');
  }catch(e){if(el('job').open)jobMessage(e.message);else el('status').textContent=e.message}
  finally{button.disabled=false}
}
el('local').onclick=el('getCode').onclick=downloadCode;
form.onsubmit=async event=>{
  event.preventDefault();
  el('make').disabled=true;
  try{
    const example=el('inputMode').value==='example';
    const cfg={example};
    for(const input of form.querySelectorAll('[name]')){
      if(!input.matches(':disabled')) cfg[input.name]=input.type==='number'?input.valueAsNumber:input.value.trim();
    }
    cfg.plan=Number(cfg.plan);
    if(cfg.min_counts>cfg.max_counts)throw Error('最少 counts 不能超过最多 counts。');
    if(example)Object.assign(cfg,{name:'GSE96583',species:'human',tissue:'PBMC',reference:'CTRL',test:'STIM',doublets:'none'});
    const zip=new JSZip();
    let bytes=0;
    function put(path,file){
      if(zip.file(path)||path.split('/').some(v=>!v||v==='..'||v==='.'||v.includes('\\')))throw Error('文件名重复或无法识别 '+path);
      bytes+=file.size;
      if(bytes>1.3e9) throw Error('数据较大。请下载本地运行包，直接把数据放在任务目录中。');
      zip.file(path,file);
    }
    if(!example){
      await inspectMetadata();
      if(cfg.reference===cfg.test||!cfg.reference||!cfg.test) throw Error('请设置两个不同的组名。');
      const files=[...el('matrix').files], meta=el('meta').files[0];
      if(files.length===1&&/\.(h5ad|tsv|tsv\.gz)$/i.test(files[0].name)){
        const suffix=files[0].name.match(/\.(h5ad|tsv|tsv\.gz)$/i)[0].toLowerCase();
        put('counts'+suffix,files[0]);
      }else{
        const names=files.map(f=>f.name.replace(/\.gz$/,''));
        if(files.length!==3||!names.includes('matrix.mtx')||!names.includes('barcodes.tsv')||
           !names.some(n=>['features.tsv','genes.tsv'].includes(n)))throw Error('请提供一个 h5ad、计数 TSV 或三个完整的 10x 文件。');
        for(const f of files)put(f.name,f);
      }
      if(meta)put('meta.tsv',meta);
      else if(!zip.file('counts.h5ad'))throw Error('请提供细胞表。');
      cfg.name=files.length===1?files[0].name.replace(/\.(h5ad|tsv|tsv\.gz)$/i,''):'10x';
      for(const f of el('soup').files){
        if(mtxName.test(f.name))put('soup/'+f.webkitRelativePath.split('/').slice(1).join('/'),f);
      }
      if(el('soup').files.length&&!Object.keys(zip.files).some(p=>p.startsWith('soup/')))throw Error('未找到 SoupX 所需的 10x 文件。');
    }
    for(const f of el('resources').files){
      if(!resourceName.test(f.name))throw Error('资源文件名不匹配 '+f.name);
      put('resources/'+f.name,f);
    }
    zip.file('config.json',JSON.stringify(cfg,null,2));
    jobMessage('正在本机生成任务包…');
    const blob=await zip.generateAsync({type:'blob',streamFiles:true});
    saveFile(blob,'job.zip');
    jobMessage('任务包已生成。请在 Colab 上传 job.zip，或解压后运行本地脚本。计算完成后载入 results.zip。');
  }catch(e){jobMessage(e.message)}
  finally{el('make').disabled=false}
};
