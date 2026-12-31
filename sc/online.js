'use strict';
const liveTitles=['','细胞组成差异','标记共表达','组成稳健性'];
const liveNames=['','Cell fraction change (pp)','Sample-level marker correlation','Leave-one-out direction agreement (%)'];
const liveKeys=['','fraction_change','coexpression','stability'];
const liveDetails=['','按样本等权比较细胞比例，单位为百分点。','对样本平均表达计算 Pearson 相关，不能推断调控方向。','逐一剔除供者或样本，统计差异方向保持一致的比例。'];
const originalPlanText=[...document.querySelectorAll('[data-plan]')].map(b=>b.querySelector('span').textContent);
function onlinePlan(id){
  const key=liveKeys[id];
  const d=study.data;
  const mean=v=>v.reduce((a,b)=>a+b,0)/v.length;
  const groups=study.meta.groups;
  const result=[];
  if(id===2){
    const sets=Object.entries(Object.groupBy(d.sampleMarkers,r=>r.gene));
    for(let i=0;i<sets.length;i++)for(let j=0;j<i;j++){
      const [a,x]=sets[i],[b,y]=sets[j];
      if(x.length<4||x.length!==y.length||x.some((r,k)=>r.sample!==y[k].sample))continue;
      const center=rows=>{const m=mean(rows.map(r=>+r.mean));return rows.map(r=>r.mean-m)};
      const u=center(x),v=center(y);
      const dot=(p,q)=>p.reduce((s,n,k)=>s+n*q[k],0);
      const r=dot(u,v)/Math.sqrt(dot(u,u)*dot(v,v));
      if(Number.isFinite(r))result.push({label:a+' / '+b,value:+r.toFixed(3),samples:x.length});
    }
  }else{
    for(const [label,rows] of Object.entries(Object.groupBy(d.composition,r=>r.cell_type))){
      const difference=data=>{
        const values=groups.map(g=>mean(data.filter(r=>r.group===g).map(r=>+r.fraction)));
        return 100*(values[1]-values[0]);
      };
      const change=difference(rows);
      if(id===1)result.push({label,value:+change.toFixed(2),samples:rows.length});
      else{
        const loo=unique(rows.map(r=>r.donor)).map(donor=>difference(rows.filter(r=>r.donor!==donor)));
        if(loo.every(Number.isFinite)&&Math.abs(change)>1e-8)result.push({label,value:+(100*loo.filter(x=>x*change>0).length/loo.length).toFixed(1),difference_pp:+change.toFixed(2),omissions:loo.length});
      }
    }
  }
  result.sort((a,b)=>Math.abs(b.value)-Math.abs(a.value));
  for(const name of liveKeys.slice(1)){
    delete d[name];
    study.zip.remove(name+'.tsv');
  }
  d[key]=result;
  study.zip.file(key+'.tsv',toTSV(result));
  plotNames[key]=liveNames[id];
  tables[key]=figureNames[key]=liveTitles[id];
}
function onlineArticle(zh){
  const {meta:m,core:c,data:d,config}=study;
  const t=(a,b)=>zh?a:b;
  const first=d[liveKeys[plan]][0];
  const n=d.cells.filter(r=>r.author).length;
  const candidates=d.cellmarker_matches.filter(r=>r.candidate!=='Unresolved').length;
  const detail=first?[null,
    t(first.label+' 的平均比例变化为 '+first.value+' 个百分点。','The largest absolute shift was observed for '+first.label+' ('+first.value+' percentage points).'),
    t(first.label+' 的样本均值相关系数为 '+first.value+'。','The strongest sample-level correlation was observed for '+first.label+' (r = '+first.value+').'),
    t(first.label+' 的比例变化为 '+first.difference_pp+' 个百分点，在 '+first.omissions+' 次剔除中有 '+first.value+'% 方向一致。','For '+first.label+' the shift was '+first.difference_pp+' percentage points. Direction was retained in '+first.value+'% of '+first.omissions+' omissions.')][plan]:t('样本信息不足以进行此比较。','Insufficient data for this contrast.');
  return [[config.name+' · '+t(liveTitles[plan],liveNames[plan])],
    [t('研究设计','Study design'),m.tissue+' · '+c.comparison+' vs '+c.reference+' ('+m.key+'). '+t('原始 '+m.total+' 个细胞，按样本等距选取 '+m.selected+' 个，质控后 '+c.cells+' 个，来自 '+c.samples+' 个样本。','Of '+m.total+' cells, '+m.selected+' were selected at regular intervals within samples and '+c.cells+' from '+c.samples+' samples passed QC.')],
    [t('方法','Methods'),t('保留检出基因超过 200 的细胞。','Cells with more than 200 detected genes were retained. ')+
      (m.mito?t('线粒体比例低于 15%。','Mitochondrial fraction was below 15%. '):t('未检出线粒体基因，跳过该过滤。','Mitochondrial features were unavailable. '))+
      t('按每万计数 log1p 转换，取方差最大的至多 600 个特征，以 10 个主成分进行 K 均值聚类。优先保留 GEO 作者逐细胞标签，其次匹配作者标记表，再参考数据库。各簇最多 100 个正向标记与同组织同物种 CellMarker 2024 基因集进行二元余弦匹配。','Counts were log1p transformed after scaling to 10,000 per cell. Ten PCs from up to 600 high-variance features were used for k-means. GEO cell labels and then author marker tables took precedence over binary cosine matches of up to 100 positive cluster markers against tissue- and species-specific CellMarker 2024 sets. ')+
      t(liveDetails[plan],['','Sample fractions were averaged with equal weights and the reference mean was subtracted.','Pearson correlations were calculated across sample means of cluster markers.','Each biological unit was omitted in turn to assess directional agreement of fraction shifts.'][plan])],
    [t('结果','Results'),t(c.clusters+' 个簇中 '+candidates+' 个有数据库候选，'+n+' 个细胞保留作者标签。','Database candidates were available for '+candidates+' of '+c.clusters+' clusters. Author labels were retained for '+n+' cells. ')+detail],
    [t('局限','Limitations'),t('浏览器快速探索。未校正批次或双细胞，候选身份需核对。样本构成可影响相关性，结果为描述性比较。','This descriptive browser analysis did not correct for batch effects or doublets. Cell identities require review and composition may influence correlations.')+
      (m.donorKey?'':t('使用 GSM 作为样本单位，供者独立性未知。',' GSM identifiers were used as sampling units. Donor independence is unknown.'))],
    [t('数据来源','Data sources'),m.file,...(m.authorTypes?[m.markerFile]:[]),'GEO '+config.name+' · Enrichr CellMarker_2024']];
}
function presentOnline(raw,id){
  const {meta,cells,markers,marker_expression,matches,sampleMarkers}=raw;
  for(const row of matches){
    const original=raw.authorMatches?.[row.cluster];
    row.author_marker_type=original?.label||row.author_marker_type||'';
    row.author_marker_genes=original?.genes||row.author_marker_genes||'';
  }
  const labels=new Map(matches.map(r=>[r.cluster,r.author_marker_type||r.candidate]));
  for(const c of cells){
    const type=labels.get(c.cluster);
    c.cell_type=c.author||(type&&type!=='Unresolved'?type+' ?':'Cluster '+c.cluster);
  }
  const types=unique(cells.map(c=>c.cell_type));
  const composition=Object.values(Object.groupBy(cells,c=>c.sample)).flatMap(part=>{
    const {sample,donor,group}=part[0];
    return types.map(cell_type=>({sample,donor,group,cell_type,fraction:part.filter(c=>c.cell_type===cell_type).length/part.length}));
  });
  const units=unique(cells.map(c=>c.donor)).length;
  const samples=unique(cells.map(c=>c.sample)).length;
  const core={cells:cells.length,clusters:unique(cells.map(c=>c.cluster)).length,donors:units,samples,paired_donors:samples-units,reference:meta.groups[0],comparison:meta.groups[1],mito_available:meta.mito};
  const data={cells,composition,markers,marker_expression,cellmarker_matches:matches,sampleMarkers,de_audit:[]};
  const zip=new JSZip();
  for(const [name,rows] of Object.entries(data))if(rows.length)zip.file(name+'.tsv',toTSV(rows));
  zip.file('core.json',JSON.stringify(core));
  zip.file('online.json',JSON.stringify(meta));
  study={config:{name:id,online:true},data,core,zip,online:true,meta,source:{},markerMap:{}};
  el('workspace').hidden=el('summaryCard').hidden=false;
  el('status').textContent='';
  setPlan(1);
}

const publishedStudies = ['GSE96583','GSE86469','GSE162183'];
const apiInput = document.getElementById('computeServer');
const useNode = document.getElementById('useNode');
const geoForm = document.getElementById('geoLive');
let currentRequest;
try { apiInput.value = localStorage.getItem('sc.compute') || '' } catch {}
useNode.checked=false;
function setEngine(){
  el('engineName').textContent=useNode.checked?'计算服务':'浏览器直接分析';
  el('recompute').disabled=!useNode.checked;
  if(!useNode.checked)el('recompute').checked=false;
}
useNode.onchange=setEngine;

async function loadCohort(accession, ticket, signal){
  const report = text => { if(ticket === generation) el('status').textContent = accession+' · '+text };
  const options = {signal, credentials:'omit', referrerPolicy:'no-referrer'};
  async function get(url, init){
    const res = await fetch(url,{...options,...init});
    if(!res.ok) throw Error(res.status===429 ? '计算队列已满，请稍后重试。' : '资源读取失败，HTTP '+res.status);
    return res;
  }
  async function read(url){
    const archive=await get(url);
    return readArchive(await archive.arrayBuffer());
  }
  const sets = [1,2,3].map(()=>({data:{},files:{}}));
  const remote = useNode.checked ? apiInput.value.trim() : '';
  if(useNode.checked&&!remote)throw Error('请填写计算服务地址，或切换到浏览器直接分析。');
  let base;
  if(publishedStudies.includes(accession) && !(remote && el('recompute').checked)){
    report('载入三套方案的实测结果，正在核对数据…');
    const prefix = 'sc/cohorts/'+accession+'/';
    const layers = await (await get(prefix+'layers.json?v=full1')).json();
    if(!layers.includes('123') || !layers.every(key=>/^[123]{1,3}$/.test(key)))throw Error('结果清单不完整。');
    const loaded=await Promise.all(layers.map(key=>read(prefix+key+'.zip?v=full1')));
    base=loaded[layers.indexOf('123')];
    layers.forEach((key,i)=>{
      if(key==='123')return;
      for(const digit of key){
        const layer=loaded[i], item=sets[Number(digit)-1];
        Object.assign(item.data,layer.data);
        Object.assign(item.files,layer.zip.files);
        if(layer.config.name)item.config=layer.config;
      }
    });
  }else{
    if(!remote)return loadBrowserStudy(accession,report,signal);
    const api=new URL(remote);
    if(!(api.protocol==='https:' || (api.protocol==='http:' && ['localhost','127.0.0.1','[::1]'].includes(api.hostname))) ||
       api.username || api.password || api.search || api.hash)throw Error('请填写 HTTPS 服务地址，或本机 http://127.0.0.1:8787');
    const path=api.href.replace(/\/$/,'')+'/v1/'+accession;
    try{localStorage.setItem('sc.compute',remote)}catch{}
    report('正在提交三套方案…');
    let state=await (await get(path,{method:'POST',headers:{'X-Study-Request':'1'}})).json();
    while(['queued','running'].includes(state.status)){
      report(state.status==='queued'?'任务排队中…':'正在计算 · '+(state.step||'处理矩阵'));
      await new Promise(resolve=>setTimeout(resolve,5000));
      state=await (await get(path)).json();
    }
    if(state.status!=='ready')throw Error('计算服务未完成任务。'+(state.step||'请检查节点及运行日志。'));
    report('校验分析结果…');
    for(const [i,set] of sets.entries()){
      const layer=await read(path+'/'+(i+1)+'.zip');
      if(!base)base=layer;
      if(layer.core.cells!==base.core.cells || layer.core.reference!==base.core.reference ||
          layer.core.comparison!==base.core.comparison || layer.data.cells?.length!==base.core.cells)throw Error('三套方案的样本或分组不一致。');
      Object.assign(set,{config:layer.config,data:layer.data,files:layer.zip.files});
    }
    return combine(base,{}, {},false);
  }
  return combine(base,base.data,{...base.zip.files},true);
  function combine(archive,baseData,baseFiles,cached){
    if(sets.some((item,i)=>item.config?.name!==accession || item.config.plan!==i+1 || item.config.engine!=='full')){
      throw Error('结果与所选队列或方案不匹配。');
    }
    return {...archive,sets,baseData,baseFiles,cached,demo:true,config:sets[0].config};
  }
}
geoForm.onsubmit=event=>{
  event.preventDefault();
  const id=el('geoId').value.trim().toUpperCase();
  if(!/^GSE[1-9]\d{2,8}$/.test(id)){el('status').textContent='请输入有效的 GSE 编号。';return}
  loadStudy(null,id);
};
document.querySelectorAll('[data-study]').forEach(button=>{
  button.onclick=()=>{
    el('recompute').checked=false;
    loadStudy(null,button.dataset.study);
  };
});
apiInput.onchange=()=>{
  useNode.checked=!!apiInput.value.trim();
  setEngine();
  if(!useNode.checked){
    try{localStorage.removeItem('sc.compute')}catch{}
  }
};
document.getElementById('retryBrowser').onclick=()=>{
  useNode.checked=false;
  setEngine();
  geoForm.requestSubmit();
};
window.addEventListener('DOMContentLoaded',setEngine);

const scRelease=new URL(document.currentScript.src).search;
function chooseMetadata(kind,values,reply) {
  const panel=el('geoResolve');
  panel.replaceChildren();
  panel.hidden=false;
  function select(title,items) {
    const label=document.createElement('label');
    label.textContent=title;
    const input=document.createElement('select');
    for(const [key,text] of items)input.add(new Option(text,key));
    label.append(input);
    panel.append(label);
    return input;
  }
  const done=document.createElement('button');
  done.className='primary';
  done.textContent='确认并继续';
  if(kind==='species'){
    const species=select('选择物种',Object.entries(values).map(([name,n])=>[name,name+' · '+n+' 份文库']));
    done.onclick=()=>reply(species.value);
  }else if(kind==='groups'||kind==='libraries'){
    const field=select('分组依据',Object.keys(values).map(k=>[k,k]));
    const modes=document.createElement('div');
    modes.className='scope-switch';
    modes.setAttribute('role','group');
    modes.setAttribute('aria-label','研究范围');
    for(const [id,title] of [['pair','指定两组'],['all','全部组别']]){
      const option=document.createElement('button');
      option.type='button';
      option.dataset.scope=id;
      option.textContent=title;
      option.onclick=()=>{
        setScope(id);
        panel.scrollIntoView({block:'nearest'});
      };
      modes.append(option);
    }
    panel.append(modes);
    const ref=select('对照组',[]),test=select('研究组',[]);
    const included=document.createElement('ul');
    included.className='included-groups';
    const note=document.createElement('p');
    note.setAttribute('aria-live','polite');
    panel.append(included,note);
    let all=false;
    function selected(){
      return all?[ref.value,...Object.keys(values[field.value]).filter(name=>name!==ref.value)]:[ref.value,test.value];
    }
    function setScope(mode){
      all=mode==='all'&&!modes.hidden;
      for(const button of modes.children)button.setAttribute('aria-pressed',String((button.dataset.scope==='all')===all));
      test.parentElement.hidden=all;
      included.hidden=!all;
      included.replaceChildren();
      if(all){
        for(const name of selected().slice(1)){
          const item=document.createElement('li');
          item.textContent=Array.from(test.options).find(option=>option.value===name).text;
          included.append(item);
        }
      }
      done.disabled=!all&&ref.value===test.value;
      const groups=selected();
      const files=kind==='libraries'?groups.reduce((n,g)=>n+values[field.value][g].libraries,0):0;
      const scope=all?'先检验全部 '+groups.length+' 组的总体差异，再将其余各组分别与对照组比较。':'差值方向为研究组减去对照组。';
      note.textContent=done.disabled?'请为研究组选择不同的组别。':scope+(files?'将下载 '+files+' 份文库。':'');
      done.textContent=all?'分析全部 '+groups.length+' 组':kind==='libraries'?'下载这两组并分析':'确认并继续';
    }
    function refresh(){
      for(const node of [ref,test]){
        node.replaceChildren();
        for(const [name,n] of Object.entries(values[field.value])){
          const count=kind==='groups'?n+' 个细胞':n.libraries+' 份文库'+(n.donors?' / '+n.donors+' 名供者':'');
          node.add(new Option(name+' · '+count,name));
        }
      }
      test.selectedIndex=1;
      modes.hidden=ref.options.length<3;
      setScope('pair');
    }
    ref.onchange=test.onchange=()=>setScope(all?'all':'pair');
    field.onchange=refresh;
    refresh();
    done.onclick=()=>reply([field.value,selected()]);
  }else{
    const scale=select('表达矩阵标度',[['normalized','已标准化，未经对数转换'],['log','已做对数转换'],['counts','计数或期望计数']]);
    done.onclick=()=>reply(scale.value);
  }
  panel.append(done);
  el('status').setAttribute('aria-busy','false');
  panel.querySelector('select').focus({preventScroll:true});
  panel.scrollIntoView({block:'nearest'});
}

function loadBrowserStudy(accession,report,signal){
  return new Promise((resolve,reject)=>{
    const worker=new Worker('sc/compute-worker.js'+scRelease);
    const chunks=new Map();
    const panel=el('geoResolve');
    function close(){
      worker.terminate();
      panel.hidden=true;
      panel.replaceChildren();
      signal.removeEventListener('abort',cancel);
    }
    function fail(reason){close(); reject(reason)}
    function cancel(){fail(new DOMException('已取消','AbortError'))}
    function reply(value){
      if(signal.aborted)return;
      panel.hidden=true;
      el('status').setAttribute('aria-busy','true');
      worker.postMessage({reply:value});
    }
    signal.addEventListener('abort',cancel,{once:true});
    worker.onerror=e=>fail(Error(e.message||'计算线程中断，请检查浏览器剩余内存或连接计算服务。'));
    worker.onmessage=async({data})=>{
      if(signal.aborted)return;
      try{
        if(data.progress)return report(data.progress);
        if(data.table){
          if(!chunks.has(data.table))chunks.set(data.table,[]);
          chunks.get(data.table).push(data);
          return;
        }
        if(data.error){
          console.warn(data.detail);
          throw Error(data.error);
        }
        const {kind,payload}=data;
        if(kind==='markers'){
          const {rows,tissue,species,keys,tissues}=payload;
          const matches=await cellReference.match(rows,tissue,species,{keys,tissues}).catch(()=>keys.map(cluster=>({
            cluster,candidate:'Unresolved',status:'library unavailable',sets:0,genes:'',library:'Enrichr CellMarker_2024'
          })));
          return reply(matches);
        }
        if(kind==='symbols')return reply(await resolveSymbols(payload.ids,payload.species));
        if(kind){
          const prompt={scale:'请确认表达矩阵的标度',species:'检测到多个物种，请先选择一个物种'};
          report(prompt[kind]||'检测到多个可选分组，请在数据导入区选择研究范围');
          return chooseMetadata(kind,payload,reply);
        }
        // Release the Python heap before allocating the JS tables and the export.
        close();
        report('整理结果表与下载文件');
        await new Promise(resolve=>setTimeout(resolve,0));
        if(signal.aborted)return reject(signal.reason);
        const result=JSON.parse(data.output);
        result.data=Object.create(null);
        const zip=new JSZip();
        const names=result.tableNames;
        delete result.tableNames;
        // Unpack one batch at a time after the worker has released its matrix.
        // Skipped tests still have a named empty array for plots and exports.
        for(const name of [...names,'markerMap']){
          const rows=[];
          const parts=chunks.get(name)||[];
          if(parts.length>20){
            const contrast=/^contrast(\d+)_de$/.exec(name);
            const label=contrast?'群内表达 · 对照比较 '+contrast[1]+' / '+(result.core.groups.length-1)
              :name==='markerMap'?'标记基因表达':tables[name]||name;
            report('整理结果表 · '+label);
          }
          for(const part of parts){
            if(signal.aborted)return reject(signal.reason);
            const body=part.compressed
              ?new Blob([part.chunk]).stream().pipeThrough(new DecompressionStream('deflate'))
              :part.chunk;
            rows.push(...await new Response(body).json());
            part.chunk=null;
          }
          chunks.delete(name);
          if(name==='markerMap')result.markerMap=Object.fromEntries(rows);
          else result.data[name]=rows;
        }
        for(const name of ['core','source','config','markerMap']){
          zip.file((name==='markerMap'?'marker_map':name)+'.json',JSON.stringify(result[name]));
        }
        resolve({...result,zip});
      }catch(error){fail(error)}
    };
    worker.postMessage({accession});
  });
}

// Keep the permutation unit at the donor level when both groups were sampled.
function addDiversity(cohort) {
  const {data,core,zip}=cohort;
  if(!data.composition?.length||cohort.online)return;
  const samples=new Map();
  for(const row of data.composition){
    const sample=row.sample||row.donor;
    const donor=row.donor||sample;
    const id=JSON.stringify([donor,row.group]);
    if(!samples.has(id))samples.set(id,{sample,donor,group:row.group,counts:new Map()});
    const group=samples.get(id).counts;
    const amount=Number(row.cells??row.n??0);
    group.set(row.cell_type,(group.get(row.cell_type)||0)+(amount>0?amount:+row.fraction));
  }
  const arms=[new Map(),new Map()];
  data.diversity=[];
  for(const {sample,donor,group,counts} of samples.values()){
    const positive=[...counts.values()].filter(x=>x>0);
    const total=positive.reduce((a,b)=>a+b,0);
    if(!total)continue;
    const shannon=positive.reduce((s,n)=>s-(n/total)*Math.log(n/total),0);
    const richness=positive.length;
    data.diversity.push({sample,donor,group,richness,shannon});
    arms[group===core.reference?0:1].set(donor,[shannon,richness]);
  }
  data.diversity_tests=diversityTest(...arms);
  if(core.groups?.length>2||!zip)return;
  for(const key of ['diversity','diversity_tests'])zip.file(key+'.tsv',toTSV(data[key]));
}

function diversityTest(a,b){
  const shared=[...a.keys()].filter(k=>b.has(k));
  const paired=shared.length>0;
  const first=paired?shared.map(k=>a.get(k)):[...a.values()];
  const second=paired?shared.map(k=>b.get(k)):[...b.values()];
  const n=first.length,m=second.length,all=first.concat(second);
  if(!n||!m)return [];
  const sum=(arr,j)=>arr.reduce((s,v)=>s+v[j],0);
  const observed=[0,1].map(j=>sum(second,j)/m-sum(first,j)/n);
  const extreme=[0,0],limit=9999;
  let possible=paired?2**n:1;
  if(!paired){
    for(let i=1;i<=Math.min(m,n)&&possible<=limit;i++)possible*=((m+n-i+1)/i);
  }
  const exact=Math.round(possible)<=limit;
  const index=Array.from(all.keys());
  const totals=[sum(all,0),sum(all,1)];
  let trials=0,seed=3401;
  function uniform(){
    seed=(Math.imul(seed,1664525)+1013904223)>>>0;
    return seed/4294967296;
  }
  function count(){
    for(let j=0;j<2;j++){
      let total=0;
      for(let i=0;i<n;i++)total+=all[index[i]][j];
      const delta=(totals[j]-total)/m-total/n;
      if(Math.abs(delta)+1e-10>=Math.abs(observed[j]))extreme[j]++;
    }
    trials++;
  }
  if(Math.min(m,n)>=2){
    if(paired){
      for(let t=0;t<Math.min(limit,possible);t++){
        for(let i=0;i<n;i++){
          const swap=exact?((t>>i)&1):uniform()<.5;
          index[i]=swap?i+n:i;
        }
        count();
      }
    }else if(exact){
      // Enumerate each subset of n reference labels once.
      while(true){
        count();
        let k=n-1;
        while(k>=0&&index[k]===m+k)k--;
        if(k<0)break;
        index[k]++;
        for(let i=k+1;i<n;i++)index[i]=index[i-1]+1;
      }
    }else{
      for(let t=0;t<limit;t++){
        for(let i=0;i<n;i++){
          const j=i+Math.floor(uniform()*(m+n-i));
          [index[i],index[j]]=[index[j],index[i]];
        }
        count();
      }
    }
  }
  const p=extreme.map(x=>trials?(exact?x/trials:(x+1)/(trials+1)):'');
  return ['Shannon','Richness'].map((metric,j)=>({
    metric,difference:observed[j],reference_n:n,test_n:m,p:p[j],
    padj:trials?Math.min(2*p[j],Math.max(...p)):'',
    method:(paired?'paired ':'unpaired ')+(exact?'exact':'Monte Carlo')+' permutation',
    permutations:trials
  }));
}
