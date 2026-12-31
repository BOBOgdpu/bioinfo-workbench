'use strict';

// An automatic run fetches only the aggregate for the selected CTD accession.
// Local releases and web aggregates use the same HGNC and species checks.
async function toxPanelRows(item){
  const res=await response('ctd-panel/'+item.id+'.tsv.gz?v='+item.sha256.slice(0,12));
  const compressed=await res.arrayBuffer();
  const hash=await crypto.subtle.digest('SHA-256',compressed);
  const digest=Array.from(new Uint8Array(hash),v=>v.toString(16).padStart(2,'0')).join('');
  if(digest!==item.sha256)throw Error(lng('CTD 参考表与目录版本不同，请刷新后重试。','CTD version mismatch. Reload and retry.'));
  const [header,...rows]=cells(await unzip(new Response(compressed)));
  if(header.join('\t')!=='gene\tgeneId\ttaxa\tpmids\thumanPMIDs\trecords'||rows.length!==item.rows||
     rows.reduce((sum,row)=>sum+Number(row[5]),0)!==item.records){
    throw Error(lng('CTD 条目数量校验失败。','CTD record count check failed.'));
  }
  return rows;
}

async function toxCTDRecords(item,file){
  const mapping=cells(await response('tox-gene-map.tsv.gz').then(unzip));
  const ids=new Map(mapping.map(([id,symbol,taxa])=>[id,{symbol,taxa:new Set((taxa||'').split('|').filter(Boolean))}]));
  const records=new Map();
  function add(gene,geneId,taxa,pmids,humanPMIDs,count){
    const match=ids.get(geneId);
    if(!match)return;
    const symbol=match.symbol.toUpperCase();
    if(!records.has(symbol)){
      records.set(symbol,{gene,geneId,humanSymbol:match.symbol,pmids:new Set(),humanPMIDs:new Set(),taxa:new Set(),human:'0',retained:'0',records:0});
    }
    const entry=records.get(symbol);
    entry.records+=Number(count);
    for(const taxon of taxa.split('|')){
      entry.taxa.add(taxon||'unknown');
      if(taxon==='9606')entry.human='1';
      if(taxon==='9606'||match.taxa.has(taxon))entry.retained='1';
    }
    for(const paper of pmids.split('|'))if(paper)entry.pmids.add(paper);
    for(const paper of humanPMIDs.split('|'))if(paper)entry.humanPMIDs.add(paper);
  }
  let version;
  if(file){
    version=await readToxLocal(item.id,file,add);
  }else{
    message('researchRunStatus',lng('正在自动读取 CTD · '+item.zh,'Loading CTD · '+item.en)+' ('+item.id+')');
    for(const row of await toxPanelRows(item))add(...row);
    version=toxCatalog.version;
  }
  for(const entry of records.values()){
    for(const field of ['pmids','humanPMIDs','taxa'])entry[field]=[...entry[field]].sort().join('|');
  }
  if(!records.size)throw Error(lng('未找到可映射的 CTD 记录，请核对数据版本和条目 ','No mappable CTD annotations for ')+item.id);
  return {all:records,version};
}

async function readToxLocal(id,file,add){
  if(file.size>950e6)throw Error('Select the official CTD interactions TSV or TSV.gz.');
  const data=/\.gz$/i.test(file.name)?file.stream().pipeThrough(new DecompressionStream('gzip')):file.stream();
  const stream=data.pipeThrough(new TextDecoderStream()).getReader();
  let remainder='',version='',total=0;
  const marker='\t'+id+'\t';
  try{
    while(true){
      const {value,done}=await stream.read();
      total+=value?.length||0;
      if(total>1400e6)throw Error('CTD decompression limit exceeded.');
      const lines=(remainder+(value||'')).split(/\r?\n/);
      remainder=done?'':lines.pop();
      for(const line of lines){
        if(line.startsWith('# Report created:'))version=line.slice(17).trim().slice(0,60);
        if(!line.includes(marker))continue;
        const fields=line.split('\t');
        if(fields.length!==11||fields[1]!==id)continue;
        const [,,,gene,geneId,,,taxon,,,papers]=fields;
        add(gene,geneId,taxon,papers,taxon==='9606'?papers:'',1);
      }
      if(done)break;
    }
  }finally{await stream.cancel();}
  return version||file.name;
}

// Evidence enters by gene symbol, never by the disease diagnosis or article hit list.
async function toxEvidence(scope){
  if(scope==='experiment'){
    if(state.source==='GSE307179'||state.samples.some(s=>/^GSM92177(?:1[789]|2[012])$/.test(s.id)))throw Error(lng('查询队列包含参考实验样本，请换用其他基因集。','The query includes reference samples. Change the gene set.'));
    const [signature,tested]=await Promise.all(['signature','background'].map(file=>
      response('GSE307179-'+file+'.tsv.gz').then(unzip).then(cells)));
    const [header,...rows]=signature;
    const records=new Map(rows.map(row=>[row[0].toUpperCase(),Object.fromEntries(header.map((k,i)=>['A549_'+k,row[i]]))]));
    const background=new Set(tested.slice(1).map(row=>row[0].toUpperCase()));
    return {chemical:'Polystyrene microplastics',origin:'GSE307179 · human A549 · '+geoUrl('GSE307179'),records,background,scopes:{experiment:records}};
  }
  if(scope==='custom'){
    const file=$('toxTargets').files[0];
    if(!file||file.size>10e6)throw Error(lng('请上传小于 10 MB 的基因表。','Supply a gene list under 10 MB.'));
    const lines=(await file.text()).trim().split(/\r?\n/);
    const renames=await response('hgnc-previous-symbols.json').then(res=>res.json());
    const records=new Map();
    for(const [index,line] of lines.entries()){
      const first=line.split(/[,\t]/)[0].trim().replace(/^"|"$/g,'');
      if(!first||first.startsWith('#')||(!index&&/^(gene|gene[ _]?symbol|symbol|基因符号)$/i.test(first)))continue;
      const symbols=geneSymbols(first,'Homo sapiens',renames);
      if(symbols.length!==1)throw Error(lng('请核对基因表第 ','Check gene list line ')+(index+1));
      records.set(symbols[0],{gene:first,humanSymbol:symbols[0]});
    }
    if(!records.size)throw Error(lng('基因表为空。','Empty gene list.'));
    return {chemical:$('toxName').value.trim(),origin:$('toxOrigin').value.trim(),records,scopes:{custom:records}};
  }
  const item=toxChemical();
  const manual=$('toxLocal').checked;
  const file=manual?$('toxCTDFile').files[0]:null;
  if(!item||manual&&!file)throw Error(lng('请核对 CTD 数据来源。','Check the CTD source.'));
  const {all,version}=await toxCTDRecords(item,file);
  const filter=check=>new Map([...all].filter(([,row])=>check(row)));
  const scopes={all,retained:filter(x=>x.retained==='1'),human:filter(x=>x.human==='1'),
    multiple:filter(x=>x.pmids.split('|').filter(Boolean).length>=2)};
  if(!scopes[scope].size)throw Error(lng('此条目在所选范围内无可用基因，请调整证据范围。','No genes in this evidence scope. Review the scope.'));
  return {chemical:item.en,chemicalZh:item.zh,chemicalId:item.id,automatic:!manual,
    origin:'CTD '+item.id+' · '+item.en+' · '+version+' · '+toxCTDLink(item.id),version,records:scopes[scope],scopes};
}

async function toxOverlap(d,genes,degs,r,evidence,outputs){
  const {overlapTests}=await analysisEngine();
  const nominal=genes.filter(x=>x.fc!==0&&Math.abs(x.fc)>=r.effect&&x.p<r.alpha);
  // Use one measured background across the primary and secondary screens.
  d.screens=[];
  const rows=[['scope','screen','source_symbols','tested_symbols','measured_targets','DEG','shared','expected','upper_tail_P','primary','genes']];
  for(const [scope,map] of Object.entries(evidence.scopes)){
    const measured=genes.filter(x=>map.has(x.gene)).length;
    for(const [screen,hits] of [['BH',degs],['nominal',nominal]]){
      const shared=hits.filter(x=>map.has(x.gene));
      const expected=measured*hits.length/genes.length;
      const p=expected>0&&genes.length>=MIN_ORA_BACKGROUND?(await overlapTests([[genes.length,measured,hits.length,shared.length]]))[0]:null;
      const primary=scope===d.scope&&screen==='BH';
      rows.push([scope,screen,map.size,genes.length,measured,hits.length,shared.length,expected,p??'NA',primary,shared.map(x=>x.gene).join(';')]);
      if(primary)Object.assign(d,{targetCount:measured,overlap:shared,expected,p,sourceCount:map.size});
      if(scope===d.scope&&screen==='nominal')d.nominal=shared.length;
      if(scope!=='multiple')d.screens.push({scope,screen,measured,hits:hits.length,shared:shared.length,p,primary});
    }
  }
  outputs.tsv('overlap-analysis',rows);
  if(d.scope==='experiment')d.concordant=d.overlap.filter(x=>Math.sign(x.fc)===Math.sign(+evidence.records.get(x.gene).A549_log2fc)).length;
  const fields=Object.keys(evidence.records.values().next().value||{});
  const bySymbol=new Map(genes.map(x=>[x.gene,x]));
  outputs.tsv('chemical-evidence',[['symbol','measured','DEG',...fields],...[...evidence.records].map(([key,v])=>[key,bySymbol.has(key),!!bySymbol.get(key)?.call,...fields.map(k=>v[k])])]);
  outputs.tsv('shared-genes',[['symbol','feature','log2FC','p','BH','direction',...fields],...d.overlap.map(x=>[x.gene,x.id,x.fc,x.p,x.q,x.call,...fields.map(k=>evidence.records.get(x.gene)[k])])]);
}

async function toxNetwork(d,outputs){
  const graph=await planNetworkEdges(d.overlap,Math.round(d.cuts.score*1000));
  const edges=graph.edges.filter(e=>e[2]>=d.cuts.score);
  d.networkSource=graph.source;
  d.edges=edges.map(([a,b,score])=>({a,b,score}));
  outputs.tsv('STRING',[['protein_a','protein_b','score'],...edges]);
  if(!edges.length)return {status:'empty',summary:'No edges at the selected cutoff.'};
  const stats=new Map(d.overlap.map(g=>[g.gene,g]));
  const [header,...ranks]=(await planRankHubs(edges,d.cuts.top,2,1000000)).table;
  const eligible=ranks.filter(row=>row[1]===2).sort((x,y)=>(x[4]+x[5])-(y[4]+y[5])||x[4]-y[4]);
  d.candidates=eligible.map(row=>row[0]);
  d.hubs=eligible.slice(0,8).map(([gene,,degree])=>({...stats.get(gene),degree}));
  const order=new Map(eligible.map((row,i)=>[row[0],i+1]));
  outputs.tsv('hub-ranking',[[...header,'consensus_rank','selected'],...ranks.map(row=>[...row,order.get(row[0])??'NA',order.get(row[0])<=8])]);
  return {summary:ranks.length+' nodes, '+edges.length+' edges, '+eligible.length+' shared, '+d.hubs.length+' prioritized',version:graph.source};
}

async function toxMcp(r,genes,outputs){
  const [,...markers]=cells(await response('mcpcounter-markers.tsv').then(res=>res.text()));
  const byName=new Map();
  for(const [symbol,cell] of markers){
    const name=cell.replaceAll('"','');
    if(!byName.has(name))byName.set(name,new Set());
    byName.get(name).add(symbol.replaceAll('"','').toUpperCase());
  }
  const all=new Set([...byName.values()].flatMap(s=>[...s]));
  const values=planExpression(r,r.indices,genes.map(g=>g.gene).filter(g=>all.has(g)));
  const measured=values.filter(x=>x.values.every(Number.isFinite));
  const lookup=new Map(measured.map((x,i)=>[x.name,i]));
  const stats=[];
  for(const [name,set] of byName){
    const found=[...set].filter(g=>lookup.has(g));
    if(found.length<5||found.length<set.size*.2)continue;
    stats.push({name,genes:found});
  }
  if(!stats.length)throw Error('Insufficient MCP-counter marker coverage.');
  const scores=await (await analysisEngine()).signatureScores(measured.map(x=>x.values),
    stats.map(row=>row.genes.map(g=>lookup.get(g))),'mean');
  stats.forEach((row,i)=>row.values=scores[i]);
  const test=await testParticipantScores(stats,r,true);
  outputs.tsv('MCP-scores',[['signature','genes',...r.indices.map(i=>state.samples[i].id)],...stats.map(x=>[x.name,x.genes.join(';'),...x.values])]);
  return {value:stats,summary:stats.length+' marker scores · '+test.method};
}

// Match effect directions to the contrast. In partially paired data the marginal
// effect is descriptive. Its group P value comes from the participant-aware model.
async function toxEffects(rows,r){
  const subjects=[];
  const groups=[];
  scoreDesign(r).blocks.forEach((pair,subject)=>pair.forEach((indices,group)=>{
    for(const index of indices){
      subjects[index]=subject;
      groups[index]=group;
    }
  }));
  const matrix=[subjects,groups,...rows.map(row=>row.values)];
  const effects=await (await analysisEngine()).rankDiagnostics(matrix,'effects');
  return effects.map(([value])=>value);
}

async function toxSupplement(id,fields){
  const file=$(id).files[0];
  if(!file||file.size>10e6)throw Error('Use a TSV file under 10 MB.');
  const [head,...rows]=cells(await file.text());
  if(!rows.length||fields.join('|')!==head.map(s=>s.trim().toLowerCase()).join('|')||
      rows.some(row=>row.length!==fields.length||row.some(v=>!v.trim())))throw Error('Required TSV: '+fields.join(', '));
  return rows.map(row=>row.map(v=>v.trim()));
}

async function toxQuality(d,r,rows,outputs){
  const data=await toxSupplement('toxQuality',['sample','p']);
  const lookup=new Map(data.map(([s,p])=>[s,+p]));
  const samples=r.indices.map(i=>state.samples[i]);
  if(data.length!==lookup.size||data.length!==samples.length||!samples.every(s=>lookup.get(s.id)>=0&&lookup.get(s.id)<=1))throw Error('Need one valid P per analyzed sample, with exact IDs.');
  const ix=samples.flatMap((s,i)=>lookup.get(s.id)<.05?[i]:[]);
  const sub={nA:ix.filter(i=>i<r.nA).length,indices:ix.map(i=>r.indices[i]),design:participantDesign(ix.map(i=>samples[i]))};
  scoreDesign(sub);
  const subset=rows.map(({name,values})=>({name,values:ix.map(i=>values[i])}));
  const test=await testParticipantScores(subset,sub,true);
  const effects=await toxEffects(subset,sub);
  effects.forEach((effect,i)=>rows[i].sensitivity=effect);
  outputs.tsv('LM22-quality-filtered',[['cell','effect','p','BH',...test.header],...subset.map((x,i)=>[x.name,rows[i].sensitivity,x.p,x.q,...test.fields(x)])]);
  outputs.tsv('sample-quality',[['sample','permutation_P'],...data]);
  d.quality={n:ix.length,count:subset.filter(x=>x.q<.05).length};
  return {summary:ix.length+' eligible samples, '+d.quality.count+' significant cell types'};
}

async function toxCorrelations(d,r,lm22,outputs){
  const rows=[];
  const blocks=[...r.design.blocks.values()];
  if(blocks.length<4)throw Error('Spearman requires at least four independent participants.');
  const matrix=[...d.expression,...lm22].map(row=>blocks.map(ix=>avg(ix.map(i=>row.values[i]))));
  const correlations=await (await analysisEngine()).rankDiagnostics(matrix,'spearman');
  for(const [i,hub] of d.expression.entries()){
    for(const [j,cell] of lm22.entries()){
      const rho=correlations[i][d.expression.length+j];
      rows.push({gene:hub.name,name:cell.name,rho:Number.isFinite(rho)?rho:'NA'});
    }
  }
  const df=blocks.length-2;
  const tests=rows.filter(x=>Number.isFinite(x.rho));
  if(tests.length){
    const {contrastTails}=await analysisEngine();
    const p=await contrastTails(tests.map(({rho})=>[rho*Math.sqrt(df/Math.max(1e-14,1-rho*rho)),df]));
    tests.forEach((x,i)=>x.p=p[i]);
    adjust(tests);
  }
  d.correlations=tests;
  outputs.tsv('hub-LM22',[['gene','cell','independent_units','rho','p','BH'],...rows.map(x=>[x.gene,x.name,blocks.length,x.rho,x.p??'NA',x.q??'NA'])]);
  return {summary:tests.length+' estimable pairs, '+tests.filter(x=>x.q<.05).length+' at BH < 0.05'};
}

async function toxRegulators(d,outputs){
  const records=await regulatoryEvidence(new Set(d.hubs.map(x=>x.gene)));
  const raw=[];
  for(const [key,refs] of records){
    const [tf,gene]=key.split('|');
    const mode=regulatoryMode(refs);
    d.tf.push({tf,gene,mode:mode==='direction unannotated'?'Unknown':mode,pmid:refs.map(x=>x.pmids).join(';')});
    for(const ref of refs)raw.push([tf,gene,ref.mode,ref.pmids,mode]);
  }
  outputs.tsv('TF-hub-evidence',[['TF','gene','original_direction','PMID','display_direction'],...raw]);
  return {status:raw.length?'completed':'empty',summary:records.size+' TF–hub links'};
}

async function toxDocking(d,outputs){
  const raw=await toxSupplement('toxDock',['tf','pdb','ligand','score','method']);
  const eligible=new Set(d.tf.map(x=>x.tf));
  const distinct=new Set();
  const valid=[];
  for(const [tf,pdb,ligand,score,method] of raw){
    const gene=tf.toUpperCase();
    if(!eligible.has(gene))continue;
    const key=gene+'|'+ligand.toLowerCase();
    if(!/^[0-9][A-Z0-9]{3}$/i.test(pdb)||!Number.isFinite(+score)||distinct.has(key))throw Error('Check PDB ID, score and duplicate TF/ligand rows.');
    distinct.add(key);
    valid.push({tf:gene,pdb:pdb.toUpperCase(),ligand,score:+score,method});
  }
  if(!valid.length)throw Error('No current TF matches in docking results.');
  d.dock=valid;
  outputs.tsv('docking',[['TF','PDB','ligand','score_kcal_mol','method'],...valid.map(x=>[x.tf,x.pdb,x.ligand,x.score,x.method])]);
  return {summary:valid.length+' imported, '+(raw.length-valid.length)+' unmatched records omitted'};
}

function toxInputCohort(r){
  const sourceType=state.tcga?state.tcgaProvider:state.bundledGeo||state.geoImport?'geo':'upload';
  const url=sourceType==='gdc'?'https://portal.gdc.cancer.gov/projects/'+state.source:
    sourceType==='xena'?tcgaHub+tcgaFile(state.source.replace(/^TCGA-/,'')):
    sourceType==='geo'?geoUrl(state.source):'';
  return {
    sourceType,url,tcga:state.tcga,
    groupLabels:[reportText(r.ref),reportText(r.test)],
    groupLabelsZh:chineseGroups(state.source,r.ref,r.test),
    specimens:r.indices.length,units:r.design.blocks.size,paired:r.design.paired,repeated:r.design.repeated,
    eligible:r.cohort.sourceN,loaded:r.cohort.loaded,excluded:r.cohort.excluded,
    hasClinicalAnnotations:r.indices.some(i=>state.samples[i].histology||state.samples[i].subtype),
    ...(sourceType==='gdc'?{groupCap:state.gdcCap||TCGA_GROUP_CAP,failedDownloads:state.tcgaFailed}:{})
  };
}

async function runToxicology({r,genes,degs,profile,outputs,audit,mark,step,previews,savePlot,tables}){
  if(!genes.length)throw Error(lng('未识别到唯一的人类基因符号，请核对平台注释。','No unambiguous human symbols. Check platform annotation.'));
  const cohort=toxInputCohort(r);
  const [ref,test]=cohort.groupLabels;
  const d={source:state.source,cohort,ref,test,nRef:r.nA,nTest:r.nB,scope:$('toxSource').value,
    background:genes.length,degCount:degs.length,cuts:outputs.cuts,terms:[],edges:[],candidates:[],hubs:[],
    immune:[],correlations:[],tf:[],dock:[],structures:{runs:[],failures:[]},expression:[],profile:toxSettings(profile)};
  message('researchRunStatus',lng('正在匹配化学物证据与基因符号…','Matching chemical evidence and gene symbols…'));
  const evidence=await toxEvidence(d.scope);
  d.chemical=evidence.chemical;
  d.chemicalId=evidence.chemicalId;
  d.chemicalZh=evidence.chemicalZh;
  d.automatic=evidence.automatic;
  if(d.chemicalId){
    mark('CTD · '+d.chemicalId,'completed',evidence.scopes.all.size,d.scope,evidence.version,
      d.chemical+' · '+evidence.records.size+' symbols · '+(d.automatic?'automatic':'user release'),'Chemical reference');
  }
  d.origin=evidence.origin;
  d.reportDate=evidence.version;
  const universe=evidence.background?genes.filter(g=>evidence.background.has(g.gene)):genes;
  d.background=universe.length;
  const hits=universe.filter(g=>g.call);
  d.degCount=hits.length;
  if(!universe.length)throw Error(lng('当前队列与参考集没有共同受检基因，请检查 ID 和物种。','No shared tested symbols. Check IDs and species.'));
  await toxOverlap(d,universe,hits,r,evidence,outputs);
  mark('Chemical gene overlap',d.p==null?'empty':'completed',d.background,'BH < '+r.alpha+' · |log₂FC| ≥ '+r.effect,d.origin,
    d.overlap.length+' shared, '+d.targetCount+' measured targets, '+(d.p==null?'enrichment not estimable':'P '+reportP(d.p)),'Primary');
  if(d.overlap.length&&d.background>=MIN_ORA_BACKGROUND){
    const shared=new Set(d.overlap.map(g=>g.gene));
    const input=universe.map(g=>({gene:g.gene,call:shared.has(g.gene)?'up':''}));
    for(const key of ['bp','cc','mf','kegg']){
      const [name,file]=libraries[key];
      await step(name,d.overlap.length,'Upper tail · BH < 0.05',file,'Shared genes',async()=>{
        const {terms}=await bulkOra(input,await response(file).then(res=>res.text()),'all');
        if(!terms.length)throw Error('No terms matched the measured background.');
        const library=key.toUpperCase();
        outputs.tsv(library,[['term','measured_in_term','shared','P','BH','genes'],...terms.map(t=>[t.name,t.size,t.overlap.length,t.p,t.q,t.overlap.join(';')])]);
        d.terms.push(...terms.map(t=>({library,term:t.name,p:t.p,q:t.q,count:t.overlap.length,ratio:t.overlap.length/d.overlap.length})));
        return {summary:terms.filter(t=>t.q<.05).length+'/'+terms.length+' terms at BH < 0.05'};
      });
    }
  }else mark('GO / KEGG','empty',d.background,'≥ '+MIN_ORA_BACKGROUND+' background','ORA',d.overlap.length?'Background too small for ORA.':'No shared genes.','Pathways');
  if(d.overlap.length>1){
    await step('STRING and hub selection',d.overlap.length,'STRING ≥ '+d.cuts.score+' · Degree ∩ MCC Top '+d.cuts.top,
      'STRING','Topology',()=>toxNetwork(d,outputs));
  }else mark('STRING','empty',d.overlap.length,'≥ 2 genes','STRING','Fewer than two shared genes.','Topology');
  if(d.hubs.length){
    const vectors=planExpression(r,r.indices,d.hubs.map(h=>h.gene));
    d.expression=vectors.map((v,i)=>({...v,...d.hubs[i]}));
    outputs.tsv('hub-expression',[['gene','feature','log2FC','p','BH',...r.indices.map(i=>state.samples[i].id)],
      ...d.expression.map(x=>[x.name,x.id,x.fc,x.p,x.q,...x.values])]);
  }
  const lm=await step('LM22',r.indices.length,'ν-SVR · BH < 0.05','e1071','Relative composition',async()=>{
    const result=await runImmuneSvr(r,profile.scale);
    outputs.tsv('LM22-fractions',result.extra);
    d.immuneTest=result.test.method;
    d.matched=parseInt(result.flow,10);
    for(const row of result.figureData.rows)row.name=row.name.replace(/\.+/g,' ').trim();
    return {value:result.figureData.rows,summary:result.flow,version:result.estimator};
  });
  const mcp=await step('MCP-counter',genes.length,'≥5 markers and ≥20% coverage','Marker means','Immune signatures',()=>toxMcp(r,genes,outputs));
  if(lm&&$('toxQuality').files.length)await step('LM22 quality sensitivity',lm.length,'Permutation P < 0.05','Supplied QC','Secondary analysis',()=>toxQuality(d,r,lm,outputs));
  for(const [method,rows] of [['LM22',lm],['MCP-counter',mcp]]){
    if(!rows)continue;
    const effects=await toxEffects(rows,r);
    rows.forEach((row,i)=>d.immune.push({...row,method,effect:effects[i]}));
  }
  if(d.immune.length){
    d.immuneTest??=r.design.repeated?scoreDesign(r).label:'Wilcoxon rank sum';
    const optional=value=>Number.isFinite(value)?value:'NA';
    outputs.tsv('immune-contrasts',[['method','cell','rank_biserial','P','BH','test','within_pair_change','within_P','within_BH',
      'independent_units','paired_participants','participant_mean_change','SE_delta','df'],
      ...d.immune.map(x=>[x.method,x.name,x.effect,x.p,x.q,d.immuneTest,optional(x.within),optional(x.withinP),optional(x.withinQ),
        cohort.units,cohort.paired,cohort.repeated?optional(x.delta):'NA',optional(x.se),optional(x.df)])]);
  }
  if(d.hubs.length){
    if(lm)await step('Hub–LM22',d.hubs.length*lm.length,'BH < 0.05','Spearman','Association',()=>toxCorrelations(d,r,lm,outputs));
    await step('TF–hub annotations',d.hubs.length,'Exact targets','TRRUST human v2','Regulation',()=>toxRegulators(d,outputs));
  }
  if(d.profile.docking&&d.hubs.length){
    // Vina needs its own WASM heap. Release the Python worker after the last statistical test.
    bulkSession?.releasePython?.();
    await step('Hub–pollutant docking',d.hubs.length,'Human receptors · PubChem CID','AutoDock Vina 1.2.7','Exploratory',()=>toxScreenHubs(d,outputs));
  }else{
    const ps=d.chemicalId===toxPolystyrene||d.scope==='experiment';
    const reason=!d.hubs.length?['本次网络筛选未获得符合条件的 Hub。','Network screening yielded no eligible hubs.']:
      ps?['聚苯乙烯颗粒缺少单一配体结构，未选择二聚体补充分析。','The polymer has no unique small-molecule structure. Separate dimer docking was not selected.']:
      ['本次未启用自动对接。','Automatic docking was disabled.'];
    d.structures.skip=reason;
    outputs.tsv('hub-docking-audit',[['gene','stage','detail'],['all','skipped',reason[1]]]);
    mark('Hub–pollutant docking','empty',d.hubs.length,'Human receptors','AutoDock Vina 1.2.7',lng(...reason),'Exploratory');
  }
  const dockingStatus=audit.find(row=>row[0]==='Hub–pollutant docking');
  d.structures.status=dockingStatus[1];
  if(dockingStatus[1]==='unavailable'&&!d.structures.failures.length)d.structures.error=dockingStatus[5];
  if($('toxDock').files.length)await step('Imported TF docking',d.tf.length,'Matched TF only','Imported scores','Exploratory',()=>toxDocking(d,outputs));
  d.missing=audit.filter(row=>row[1]==='unavailable').map(row=>row[0]);
  const partial=audit.filter(row=>row[1]==='partial').map(row=>row[0]);
  const titles={
    workflow:['研究流程','Workflow'],overlap:['化学物关联基因交集','Gene overlap'],enrichment:['交集基因功能富集','Overlap enrichment'],
    network:['互作网络与枢纽基因','Network and hubs'],immune:['免疫组成差异','Immune contrasts'],
    correlations:['枢纽基因与免疫组成','Hub–immune associations'],regulators:['转录调控证据','Regulatory annotations']
  };
  const labels={
    pca:['前两个主成分展示样本间差异，颜色表示组别。','The first two principal components summarize sample variation. Color indicates group.'],
    volcano:['每个点代表一个受检表达特征。虚线表示效应量与 BH 校正 P 值阈值。'+
      (r.rows.length!==genes.length?'图例按原始特征计数，正文基因交集仅纳入可映射的唯一基因符号。':''),
      'Each point represents a tested expression feature. Lines mark effect and BH-adjusted P thresholds.'+
      (r.rows.length!==genes.length?' Legend counts refer to features. Gene overlap uses unique mapped symbols.':'')],
    heat:['按行标准化的差异特征表达水平。','Row-standardized expression of selected differential features.']
  };
  const figures=toxFigures(d).concat(toxDockFigures(d));
  if(d.expression.length){
    const box=planCanvas('Hub expression','').canvas;
    drawScoreBoxplots(box,'Hub gene expression','Original group contrast   ·   feature-wide BH adjustment',r.method==='limma'?'Expression (log₂)':'log₂ CPM',d.expression,r.nA,d.ref,d.test);
    const pos=figures.findIndex(x=>x.key==='network');
    figures.splice(pos+1,0,{key:'Hub-expression',canvas:box,zh:'相同队列中枢纽基因的表达分布，星号依据原差异分析的 BH 校正 P 值。',en:'Expression of prioritized genes in the discovery samples. Stars reflect the original feature-wide BH adjustment.'});
  }
  if(lm){
    if(d.ref!==r.ref||d.test!==r.test)drawAllLm22(lm,r.nA,d.ref,d.test,d.immuneTest);
    figures.splice(figures.findIndex(x=>x.key==='immune')+1,0,{key:'immune-all-boxes',canvas:$('lm22All'),zh:'LM22 的 22 类免疫细胞相对比例。各组箱体显示四分位距，显著性在全部细胞类型中校正。',en:'Distributions of the 22 LM22 fractions. Boxes span the interquartile range. BH correction covers all cell types.'});
  }
  for(const f of figures){
    const key=f.key==='workflow'?'Study-workflow':titles[f.key]?'tox-'+f.key:f.key;
    if(titles[f.key]&&!figureNames[key])figureNames[key]=titles[f.key];
    labels[key]=[f.zh,f.en];
    message('researchRunStatus',lng('正在生成图件 · ','Rendering · ')+lng(...figureNames[key]));
    await outputs.figure(f.canvas,key,f.en,false);
  }
  const workflow=previews.findIndex(x=>x.name==='Study-workflow');
  if(workflow>=0)previews.unshift(...previews.splice(workflow,1));
  d.labels=labels;
  toxSummary(d,outputs.archive);
  const session=installPlanGallery(previews,async(changes,revision)=>{
    for(const {canvas,name} of changes)await savePlot(canvas,name);
    message('researchRunStatus',lng('正在核对中英文手稿和图件…','Checking both manuscripts and figures…'));
    const release=new URLSearchParams(releaseQuery).get('v');
    const settings={workflow:'bulk-2.8',release,engine:bulkLanguage(),protocol:'toxicology',source:d.source,cohort,profile:d.profile,reference:r.ref,comparison:r.test,
      method:r.method,estimator:engineMethod(r.method),version:r.version,runtime:r.runtime,design:r.fitInfo,cuts:d.cuts,alpha:r.alpha,effect:r.effect,
      origin:d.origin,chemical:d.chemical,chemicalId:d.chemicalId,reportDate:d.reportDate,overlapScreens:d.screens,ellipse:$('ellipseMode').value,cleanFigures:state.cleanFigures,
      plots:Object.fromEntries(previews.map(({canvas,name})=>[name,plotOptions(canvas.id||canvas.dataset.figureKey)]))};
    const composites=await toxCompositeFigures(d,previews);
    settings.figurePanels=composites.map(x=>x.keys);
    settings.docking={status:d.structures.status,cid:d.structures.cid,ligand:d.structures.ligand,separateLigand:d.structures.separate,
      runs:d.structures.runs.map(x=>x.record),failures:d.structures.failures,skipped:d.structures.skip,error:d.structures.error};
    const drafts=await docx(toxManuscript(d,r,composites,false),composites.map(x=>({panels:[x]})),null,toxManuscript(d,r,composites,true));
    const zip=new JSZip(),folder=$('exportFolderLabel').hidden?zip:zip.folder(state.exportPrefix);
    const index=[['type','number','file']];
    for(const [i,{canvas,keys}] of composites.entries()){
      const number=String(i+1).padStart(2,'0');
      const stem='01_Figures/Figure-'+number;
      for(const ext of ['png','tiff','pdf','svg']){
        const file=await figureFile(canvas,ext);
        folder.file(stem+'.'+ext,await file.arrayBuffer());
      }
      index.push(['Figure',i+1,stem+'.png']);
      canvas.width=0;
      for(const [j,key] of keys.entries()){
        const label=number+figurePanelLetter(j);
        const path='01_Figures/Panels/Figure-'+label+'-'+key;
        for(const ext of ['png','tiff','pdf','svg']){
          const file=outputs.archive.file('figures/'+key+'.'+ext);
          if(!file)throw Error('Missing figure '+key);
          folder.file(path+'.'+ext,file.async('uint8array'));
        }
        index.push(['Panel',label,path+'.png']);
      }
    }
    for(const file of outputs.archive.file(/^docking\//)){
      const path=file.name.replace(/^docking\//,'05_Docking/');
      folder.file(path,file.async('uint8array'));
      if(path.endsWith('/parameters.json'))index.push(['Docking',path.split('/')[1],path]);
    }
    const main=['gene-level-DEG','overlap-analysis','shared-genes','BP','CC','MF','KEGG','hub-ranking','immune-contrasts','hub-LM22','TF-hub-evidence','hub-docking','docking'];
    let n=0,s=0;
    for(const [key,data] of tables){
      const primary=main.includes(key),number=primary?++n:++s;
      const path=(primary?'02_Tables/Table-':'03_Supplement/Table-S')+String(number).padStart(2,'0')+'-'+key+'.tsv';
      folder.file(path,'\uFEFF'+data);
      index.push([primary?'Table':'Supplement',number,path]);
    }
    folder.file('00_Index.tsv',resultTable(index));
    folder.file('04_Audit/research-step-audit.tsv',resultTable([['step','status','input','criteria','version','output','role'],...audit]));
    saveEngineAudit(folder,'04_Audit');
    folder.file('04_Audit/run-settings.json',JSON.stringify(settings,null,2));
    const stem=bulkLanguage()+'-'+(d.chemicalId?'CTD-'+d.chemicalId+'-'+d.scope+'-Network-toxicology':'Network-toxicology')+
      (d.profile.separateLigandCID?'-dimer-CID'+d.profile.separateLigandCID:'');
    const name=datasetFilename(stem+'.docx');
    for(const [filename,doc] of [[name,drafts.en],[chineseWordName(name),drafts.zh]]){
      const data=await doc.arrayBuffer(),check=await JSZip.loadAsync(data,{checkCRC32:true});
      const xml=await check.file('word/document.xml').async('string');
      if(new DOMParser().parseFromString(xml,'application/xml').querySelector('parsererror')||
         check.file(/^word\/media\/.+\.png$/).length!==composites.length)throw Error('Word layout validation failed.');
      folder.file(filename,data);
    }
    const content=await zip.generateAsync({type:'blob',compression:'DEFLATE',compressionOptions:{level:2}});
    if(state.planExport!==session||session.revision!==revision)return;
    showManuscriptDownloads('researchWord',drafts,name);
    showDownload($('researchDownload'),new File([content],datasetFilename(stem+'.zip'),{type:'application/zip'}),lng,
      {manual:true,label:lng('下载全部图表与手稿','Download complete results')});
    message('researchRunStatus',lng('已生成 '+composites.length+' 张组合图（'+previews.length+' 个面板）、'+tables.size+' 张表和中英文手稿。','Generated '+composites.length+' figures ('+previews.length+' panels), '+tables.size+' tables and both manuscripts.')+
      (d.structures.skip?lng(' 对接已跳过 · ',' Docking skipped · ')+lng(...d.structures.skip):
        lng(' 对接获得构象 ',' Receptors with poses ')+d.structures.runs.length+'/'+d.hubs.length+' · CID '+(d.structures.cid||'—'))+
      (partial.length?lng(' 部分完成 · ',' Partially completed · ')+partial.join(', '):'')+
      (d.missing.length?lng(' 未完成步骤 · ',' Unavailable · ')+d.missing.join(', '):''),!!d.missing.length);
  },'toxicology',d.cuts);
  await session.save();
}
