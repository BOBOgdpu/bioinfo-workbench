'use strict';

function planSsGsea(expression,pathways){
  const genes=expression.slice(1),ids=expression[0].slice(1);
  const position=new Map(genes.map(([gene],index)=>[gene,index]));
  const sets=new Map();
  for(const [name,gene] of pathways){
    if(!position.has(gene))continue;
    if(!sets.has(name))sets.set(name,new Set());
    sets.get(name).add(position.get(gene));
  }
  const eligible=[...sets].filter(([,members])=>members.size>=5&&members.size<genes.length&&members.size<=500);
  if(!eligible.length)throw Error('No immune marker set had sufficient measured genes.');
  const scores=eligible.map(([name])=>[name]);
  const n=genes.length;
  for(let sample=0;sample<ids.length;sample++){
    const order=genes.map((_,i)=>i).sort((a,b)=>genes[b][sample+1]-genes[a][sample+1]||genes[a][0].localeCompare(genes[b][0]));
    const rank=new Int32Array(n),weight=new Float64Array(n);
    for(let i=0;i<n;){
      let end=i+1;
      while(end<n&&genes[order[end]][sample+1]===genes[order[i]][sample+1])end++;
      const w=(n-(i+end-1)/2)**.25;
      for(;i<end;i++){rank[order[i]]=i;weight[order[i]]=w;}
    }
    for(const [i,[,members]] of eligible.entries()){
      let inside=0,norm=0,memberArea=0;
      for(const gene of members){
        const area=n-rank[gene];
        inside+=area*weight[gene];norm+=weight[gene];memberArea+=area;
      }
      scores[i].push(inside/norm-(n*(n+1)/2-memberArea)/(n-members.size));
    }
  }
  const [lo,hi]=scores.reduce(([lo,hi],row)=>row.slice(1).reduce(([a,b],v)=>[Math.min(a,v),Math.max(b,v)],[lo,hi]),[Infinity,-Infinity]);
  if(!(hi>lo))throw Error('All ssGSEA scores are constant.');
  return [['signature',...ids],...scores.map(([name,...v])=>[name,...v.map(x=>x/(hi-lo))])];
}

function planCanFetchTcga(){
  return Boolean(state.tcga&&/^TCGA-[A-Z0-9]+$/i.test(state.source)&&state.samples?.some(s=>/^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01/i.test(s.id)));
}

async function planTcgaSurvival(samples,project){
  const tissue=samples.filter(s=>/^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01/i.test(s.id));
  const map=new Map();
  for(const s of tissue){
    const patient=s.id.slice(0,12).toUpperCase();
    if(map.has(patient))throw Error('A TCGA participant has multiple primary tumor samples. Resolve duplicates before survival modeling.');
    map.set(patient,s.id);
  }
  if(!map.size)throw Error('No TCGA primary tumor sample barcodes are available for the survival query.');
  const cases=[...map.keys()],survival=new Map();
  for(let i=0;i<cases.length;i+=75){
    const batch=cases.slice(i,i+75);
    const filters={op:'and',content:[
      {op:'in',content:{field:'submitter_id',value:batch}},
      {op:'in',content:{field:'project.project_id',value:[project]}}
    ]};
    const params=new URLSearchParams({filters:JSON.stringify(filters),fields:'submitter_id,demographic.vital_status,demographic.days_to_death,diagnoses.days_to_last_follow_up,follow_ups.days_to_follow_up',size:String(batch.length)});
    const res=await fetch('https://api.gdc.cancer.gov/cases?'+params,{signal:AbortSignal.timeout(25000)});
    if(!res.ok)throw Error('GDC clinical API HTTP '+res.status);
    const payload=await res.json();
    if(!Array.isArray(payload.data?.hits))throw Error('GDC did not return case records.');
    for(const row of payload.data.hits){
      const id=map.get(row.submitter_id);
      const status=row.demographic?.vital_status;
      const follow=[
        ...(row.diagnoses||[]).map(d=>d.days_to_last_follow_up),
        ...(row.follow_ups||[]).map(f=>f.days_to_follow_up)
      ].filter(v=>Number.isFinite(v)&&v>0);
      const days=status==='Dead'?row.demographic?.days_to_death:status==='Alive'&&follow.length?Math.max(...follow):null;
      if(id&&Number.isFinite(days)&&days>0)survival.set(id,[days,Number(status==='Dead')]);
    }
  }
  return {survival,eligible:map.size,source:'NCI GDC Cases API (vital status, death or latest positive follow-up in diagnoses and follow_ups), '+project+', '+new Date().toISOString().slice(0,10)};
}

function planDataChecklist(plan,inputs,tcga){
  const specs=[];
  if(plan.survival)specs.push(['生存建模（训练和内部验证）','Survival model (training and internal validation)',inputs.survival?'file':inputs.geoTime&&inputs.geoStatus||tcga&&inputs.tcgaOs?'auto':'missing','sample / time / status（0 删失，1 事件）','sample / time / status (0 censored, 1 event)']);
  if(plan.validateCox)specs.push(['独立队列预后验证','External prognostic validation',inputs.extMatrix&&inputs.extSurvival?'file':'missing',
    [!inputs.extMatrix?'独立表达矩阵':null,!inputs.extSurvival?'独立生存表':null].filter(Boolean).join('、')||'表达矩阵和同单位生存表',
    [!inputs.extMatrix?'independent expression matrix':null,!inputs.extSurvival?'independent survival TSV':null].filter(Boolean).join(', ')||'expression and survival in the same time units']);
  if(plan.five)specs.push(['独立 ROC、方向和免疫验证','External ROC, direction and immune validation',inputs.extMatrix&&inputs.extBinary?'file':'missing',
    [!inputs.extMatrix?'独立表达矩阵':null,!inputs.extBinary?'独立结局表（sample / status）':null].filter(Boolean).join('、')||'表达矩阵和独立结局表',
    [!inputs.extMatrix?'independent expression matrix':null,!inputs.extBinary?'independent outcome TSV (sample / status)':null].filter(Boolean).join(', ')||'expression and independent outcomes']);
  if(plan.five)specs.push(['五算法交集','Five-method intersection',inputs.xgb?'file':'missing',
    '本地 XGBoost 的 gene / gain 表，训练矩阵和 R 脚本会在结果包内生成','Local XGBoost gene / gain TSV. Training matrix and R script are generated in the ZIP.']);
  if(plan.drugs)specs.push(['DGIdb 互作','DGIdb interactions',inputs.dgidb?'file':'auto','Hub 基因；在线查询失败可上传官方 TSV','Hub genes; official TSV is an alternative to the API']);
  for(const [key,zh,en] of [['response','治疗响应','Treatment response'],['tide','TIDE','TIDE'],['gdsc','GDSC IC50','GDSC IC50'],['cmap','CMap/L1000FWD','CMap/L1000FWD'],['dock','分子对接','Docking']]){
    if((key==='response'&&!plan.five)||(['tide','gdsc'].includes(key)&&!plan.therapy)||(['cmap','dock'].includes(key)&&!plan.cmap))continue;
    const cols={response:'sample / feature / value (0/1)',tide:'sample / feature / value',gdsc:'sample / feature / value',cmap:'drug / connectivity / p / cell_line',dock:'drug / target / energy / method'};
    specs.push([zh,en,inputs[key]?'file':'missing',cols[key],cols[key]]);
  }
  return specs;
}

function planMappedSurvival(timeField,statusField){
  const time=state.metadata?.[timeField],event=state.metadata?.[statusField];
  if(!time||!event||timeField===statusField)throw Error('Choose separate time and event fields.');
  const survival=new Map();
  for(const [index,sample] of state.samples.entries()){
    if(survival.has(sample.id))throw Error('Duplicate survival sample: '+sample.id);
    const raw=String(time.values[index]??'').trim(),status=String(event.values[index]??'').trim().toLowerCase();
    const days=Number(raw);
    const code=new Map([['0',0],['alive',0],['censored',0],['1',1],['dead',1],['deceased',1]]).get(status);
    if(raw&&Number.isFinite(days)&&days>0&&code!==undefined)survival.set(sample.id,[days,code]);
  }
  if(!survival.size)throw Error('The selected fields did not yield any valid paired time and event records.');
  return {survival,source:'Imported metadata fields '+time.label+' and '+event.label};
}
