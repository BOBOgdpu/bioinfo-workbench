'use strict';

// The TCGA project supplies tissue context. Keep original specimen codes in the data tables.
const tcgaSites={
  ACC:'adrenocortical',BLCA:'bladder',BRCA:'breast',CESC:'cervical',CHOL:'bile duct',
  COAD:'colon',DLBC:'lymphoid',ESCA:'esophageal',GBM:'brain',HNSC:'head and neck',
  KICH:'kidney',KIRC:'kidney',KIRP:'kidney',LGG:'brain',LIHC:'liver',LUAD:'lung',
  LUSC:'lung',MESO:'mesothelial',OV:'ovarian',PAAD:'pancreatic',PCPG:'adrenal or paraganglionic',
  PRAD:'prostate',READ:'rectal',SARC:'soft tissue',SKCM:'skin',STAD:'gastric',
  TGCT:'testicular',THCA:'thyroid',THYM:'thymic',UCEC:'endometrial',UCS:'uterine',UVM:'uveal'
};
// Keep case-folded lookup keys for reference joins, restore human ORF nomenclature on display.
function displaySymbols(value){
  return typeof value==='string'?value.replace(/\bC(\d+|X|Y)ORF(\d+)\b/g,'C$1orf$2'):value;
}

function resultTable(rows){
  if(!rows.length)return '';
  const geneColumns=rows[0].map(name=>/^(gene|gene_name|gene_symbol|TF|hub|symbols?|targets?|protein_[ab]|genes|members|hubs|overlap_genes)$/i.test(name));
  return asTsv(rows.map(row=>row.map((cell,j)=>geneColumns[j]?displaySymbols(cell):cell)));
}
function reportText(value){
  value=displaySymbols(value);
  if(typeof value!=='string')return value;
  const r=state.result;
  if(r){
    const labels=mappedGroups(r);
    const pairs=[r.ref,r.test].map((s,i)=>[s,labels[i]]).filter(([s,name])=>s&&s!==name);
    for(const [s,name] of pairs.sort((a,b)=>b[0].length-a[0].length))value=value.replaceAll(s,()=>name);
  }
  if(!state.tcga)return value;
  const site=tcgaSites[state.source.replace(/^TCGA-/,'')];
  const tissue=site?site+' ':'';
  return value.replace(/\bPrimary Solid Tumor\b/g,'primary '+tissue+'tumor')
    .replace(/\bSolid Tissue Normal\b/g,'normal '+tissue+'tissue')
    .replace(/(^|\. )(primary|normal) /g,(_,start,word)=>start+word[0].toUpperCase()+word.slice(1)+' ');
}

function reportP(value){
  if(!Number.isFinite(value)||value<0||value>1)return 'NA';
  if(value===0)return '< 1e-16';
  return value<0.001?value.toExponential(2):String(Number(value.toPrecision(3)));
}

function symbolAudit(r,outputs){
  const retained=advancedGenes(r);
  const representatives=new Map(retained.map(row=>[row.gene,row]));
  const significant=retained.filter(row=>row.call);
  const nUp=significant.filter(row=>row.call==='up').length;
  const counts={unmapped:0,ambiguous:0,redundant:0,representative:0};
  const rows=r.rows.map(row=>{
    const chosen=representatives.get(row.gene);
    const reason=row.symbols.length>1?'ambiguous':!chosen?'unmapped':chosen===row?'representative':'redundant';
    if(row.call)counts[reason]++;
    return [row.id,row.symbols.join('|'),row.p,row.q,row.call,reason,chosen?.id||'',chosen?.call||''];
  });
  const called=r.up+r.down;
  const oneToOne=called===significant.length&&counts.representative===called;
  const sentence=oneToOne?
    size(significant.length)+' unique DEG symbols were identified ('+size(nUp)+' higher and '+size(significant.length-nUp)+' lower in '+r.test+').':
    size(called)+' threshold-passing features mapped to '+size(significant.length)+' unique differentially expressed gene symbols after filtering and deduplication. Subsequent gene-level candidate analyses used these '+size(significant.length)+' symbols ('+size(nUp)+' higher and '+size(significant.length-nUp)+' lower in '+r.test+').';
  const rules='We excluded unmapped and ambiguous features from gene-level tests. For each symbol we kept the feature with the smallest nominal P among all tested features (ties in input order), then applied both thresholds to that representative. The measured background comprised '+size(retained.length)+' unique symbols. Full-matrix analyses used their stated background.';
  outputs?.tsv('feature-to-symbol',[['feature','symbols','p','padj','feature_direction','mapping','representative','representative_direction'],...rows]);
  return {sentence,rules,oneToOne,counts,features:called,n:significant.length,up:nUp,down:significant.length-nUp};
}

function topologyName(count){
  const names=['Degree','MCC','MNC','EPC','Betweenness','Closeness'].slice(0,count);
  return ({2:'two',3:'three',6:'six'})[count]+' topological centrality algorithms ('+names.join(', ')+')';
}

function reportIntersection(ranking,protocol,outputs){
  const {table,intersection,selected}=ranking;
  const ranks=new Map(table.slice(1).map(row=>[row[0],row.slice(-protocol.algorithms)]));
  const others=intersection.slice(protocol.max);
  const count=protocol.max;
  const order='ascending rank sum with alphabetical tie-breaking';
  const cap=protocol.stars===3?'display and model feature cap':'hub selection cap';
  const summary='The strict intersection of the Top '+protocol.top+' lists from '+topologyName(protocol.algorithms)+' contained '+intersection.length+' genes. The '+cap+' was '+count+' per selection. '+
    (selected.length?'We retained '+selected.join(', ')+' by '+order+'. ':'')+
    (others.length?'The cap excluded '+others.join(', ')+' after rank-sum ordering.':'The cap excluded no genes.');
  outputs.tsv('topology-intersection',[['gene',...table[0].slice(-protocol.algorithms),'rank_sum','position','retained','reason'],
    ...intersection.map((gene,i)=>{
      const values=ranks.get(gene);
      return [gene,...values,values.reduce((a,b)=>a+b,0),i+1,i<count,i<count?'retained':'beyond cap '+count+' by '+order];
    })]);
  outputs.strictSummary=summary;
  return summary;
}

async function markerAudit(hubs,outputs){
  if(!hubs.length)return;
  const table=cells(await response('mcpcounter-markers.tsv').then(res=>res.text()));
  const markers=new Map();
  for(const [gene,cell] of table.slice(1)){
    const name=gene.replaceAll('"','');
    if(!markers.has(name))markers.set(name,new Set());
    markers.get(name).add(cell.replaceAll('"',''));
  }
  const matches=hubs.filter(g=>markers.has(g));
  outputs.tsv('Hub-lineage-markers',[['gene','human_MCP_counter_markers','scope'],...hubs.map(g=>[g,[...markers.get(g)||[]].join('|'),'immune and stromal populations only'])]);
  outputs.compositionSignal||=matches.length>0;
  outputs.notes.push({references:['immune'],supplement:true,label:'Immune and stromal marker overlap',methods:'We checked the selected hubs against human MCP-counter immune and stromal marker sets.',
    results:matches.length+' of '+hubs.length+' hubs matched these markers'+(matches.length?' ('+matches.join(', ')+')':'')+'. This limited marker panel can omit functional immune genes. Zero matches cannot exclude immune or cytotoxic function, lineage differences or effects of cell composition.'});
}

function addProtocolResults(notes,methods,results,figure,cite){
  const groups=new Map();
  const supplemental=[];
  const plots=new Set(notes.map(note=>note.plotName));
  const exploration=plots.has('TF-activity')||plots.has('CollecTRI-activity')?'Global TF activity and hub associations':
    plots.has('immune-correlations')?'Immune associations and hub annotations':'TF–hub annotations and drug interactions';
  const names={
    de:'Differential expression and pathway context',immune:'Immune microenvironment',
    network:'WGCNA and hub selection',functional:notes.some(entry=>entry.plotName==='bootstrap')?'Internal stability and pathway associations':'Pathway associations',
    model:'Model performance',exploration,optional:'Exploratory analyses'
  };
  // Number figures in manuscript order, even when annotation runs before validation.
  const sections=Object.keys(names);
  const order=entry=>sections.indexOf(entry.section||'de');
  const links=new Set();
  const design=state.result?.design.repeated?scoreDesign(state.result):null;
  let described=false;
  let currentSection;
  for(const entry of [...notes].sort((a,b)=>order(a)-order(b))){
    if(entry.overview||entry.plotName==='Study-workflow')continue;
    if(entry.plotName==='CV-weights'&&!notes.some(note=>note.plotName==='CV-ROC'))continue;
    const section=entry.section||'de';
    if(section!==currentSection)links.clear();
    currentSection=section;
    if(entry.figure)links.add(figure(entry.figure,entry.caption,entry.group));
    const citations=(entry.references||[]).map(cite).join(' ');
    let text=entry.methods||'';
    if(design&&text.includes(design.detail)){
      if(described)text=text.replace(design.detail,'').replace(/ {2,}/g,' ').trim();
      else if(!entry.supplement)described=true;
    }
    const method=text?text+(citations?' '+citations:''):'';
    const result=entry.results?entry.results+(links.size?' See '+[...links].join(' and ')+'.':''):'';
    if(entry.results)links.clear();
    if(entry.supplement){
      if(entry.label)supplemental.push({heading:entry.label});
      if(method)supplemental.push(method);
      if(result)supplemental.push(result);
      if(entry.discussion)supplemental.push(entry.discussion);
      continue;
    }
    if(!groups.has(section))groups.set(section,{methods:[],results:[]});
    const group=groups.get(section);
    if(method)group.methods.push(method);
    if(result)group.results.push(result);
  }
  for(const [key,title] of Object.entries(names)){
    const group=groups.get(key);
    if(!group)continue;
    if(group.methods.length)methods.push(...(key==='de'?[]:[{heading:title}]),...group.methods);
    if(group.results.length)results.push(...(key==='de'?[]:[{heading:title}]),...group.results);
  }
  return supplemental;
}

function declarationSections(r,publicId,plan){
  const availability=publicId?'The source expression data are available under accession '+state.source+'.':'[Data repository, accession or access conditions to be completed by authors]';
  return [['Declarations',
    {heading:'Data availability'},availability+(plan?' The analysis archive contains group assignments, mapping decisions, numerical results and an analysis log.':''),
    {heading:'Code availability'},(plan?'The accompanying archive contains the analysis settings and software versions. ':'')+'[Repository and revision to be completed by authors]',
    {heading:'Ethics'},(publicId?'This secondary analysis used public expression data. ':'')+'[Ethics review, exemption and consent information to be completed by authors]',
    {heading:'Conflicts of interest'},'[To be completed by authors]',
    {heading:'Funding'},'[To be completed by authors]',
    {heading:'AI-assisted writing disclosure'},'This draft was assembled from computational results using a reporting template. [Additional AI-assisted writing or editing to be declared by authors]']];
}

function citationRecord(record){
  const authors=record.authorString||record.author?.map(person=>[person.family,person.given].filter(Boolean).join(' ')||person.name).join(', ');
  const title=Array.isArray(record.title)?record.title[0]:record.title;
  const journal=record.journalTitle||record['container-title']?.[0];
  const year=record.pubYear||record['published-print']?.['date-parts']?.[0]?.[0]||record.issued?.['date-parts']?.[0]?.[0];
  const volume=record.journalVolume||record.volume;
  const pages=record.pageInfo||record.page||record['article-number'];
  const identifier=record.pmid?'PMID: '+record.pmid:'doi:'+record.DOI;
  if(!authors||!title||!journal||!year)throw Error(lng('文献元数据不完整，请核对 DOI 或 PMID。','Incomplete bibliographic metadata. Check the DOI or PMID.'));
  const location=[volume,pages].filter(Boolean).join(':');
  return [authors,title,journal,year+(location?';'+location:''),identifier].map(value=>String(value).trim().replace(/\.$/,'')+'.').join(' ');
}
