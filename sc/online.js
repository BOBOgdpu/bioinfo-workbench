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
const geoForm = document.getElementById('geoLive');
let currentRequest;
try { apiInput.value = localStorage.getItem('sc.compute') || '' } catch {}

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
  const remote = apiInput.value.trim();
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
    if(!remote){
      el('nodeSettings').open=true;
      throw Error('本站已发布三个示例的实测结果。计算其他 GSE 需要连接自部署服务，可在下方下载后端。');
    }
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
  if(!apiInput.value.trim()){
    el('recompute').checked=false;
    try{localStorage.removeItem('sc.compute')}catch{}
  }
};
