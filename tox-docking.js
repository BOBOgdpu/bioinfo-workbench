'use strict';

// Standard HIS/TRP ring bond orders from the wwPDB Chemical Component
// Dictionary. Supply these only for complete rings in ATOM-only receptors.
function receptorRingBonds(pdb){
  if(/^CONECT/m.test(pdb))return pdb;
  const templates={
    HIS:{atoms:['CG','CD2','NE2','CE1','ND1'],pairs:[['CG','CD2'],['ND1','CE1']]},
    TRP:{atoms:['CG','CD1','NE1','CD2','CE2','CE3','CZ3','CH2','CZ2'],
         pairs:[['CG','CD1'],['CD2','CE2'],['CE3','CZ3'],['CH2','CZ2']]}
  };
  const residues=new Map();
  for(const line of pdb.split(/\r?\n/)){
    if(!line.startsWith('ATOM  '))continue;
    const key=line.slice(17,27);
    if(!Object.hasOwn(templates,key.slice(0,3)))continue;
    if(!residues.has(key))residues.set(key,new Map());
    residues.get(key).set(line.slice(12,16).trim(),line.slice(6,11));
  }
  const records=[];
  for(const [key,atoms] of residues){
    const template=templates[key.slice(0,3)];
    if(!template.atoms.every(atom=>atoms.has(atom)))continue;
    for(const [left,right] of template.pairs){
      const a=atoms.get(left),b=atoms.get(right);
      records.push('CONECT'+a+b+b,'CONECT'+b+a+a);
    }
  }
  if(!records.length)return pdb;
  return pdb.replace(/\s*END\s*$/,'')+'\n'+records.join('\n')+'\nEND\n';
}

// Resolve the exact CTD parent compound independently of the expression study.
// No substitution by a monomer, metabolite or similarly named chemical.
function toxStructureFile(name){
  return response('docking/'+name+'.json.gz'+releaseQuery).then(unzip).then(JSON.parse);
}

let toxLigandLibrary;
function loadToxLigands(){
  if(!toxLigandLibrary)toxLigandLibrary=toxStructureFile('tox-ligands').catch(error=>{
    toxLigandLibrary=null;
    throw error;
  });
  return toxLigandLibrary;
}

async function toxLigand(d){
  if(d.scope==='experiment')return {reason:'No single small-molecule structure for a polymer particle.',reasonZh:'聚合物颗粒缺少唯一的小分子结构。'};
  const entries=await loadToxLigands();
  let entry=entries[d.chemicalId];
  if(d.scope==='custom'){
    const cid=d.profile.customCID;
    if(!cid)return {reason:'No PubChem CID supplied for this custom exposure.',reasonZh:'自定义污染物缺少 PubChem CID。'};
    entry=Object.values(entries).find(l=>l.cid===cid);
    if(!entry){
      const ligand=await resolveLigand(cid,{drugs:{}});
      if(ligand.cid!==cid)throw Error('PubChem CID mismatch');
      return {...ligand,name:d.chemical,retrieved:new Date().toISOString().slice(0,10)};
    }
  }else if(!entry||entry.name.toLowerCase()!==d.chemical.toLowerCase())throw Error('CTD / PubChem mapping mismatch');
  if(entry.reason)return entry;
  const conformer=validateConformer(entry.sdf);
  if(conformer.cid!==entry.cid)throw Error('Incorrect conformer for CID '+entry.cid);
  return {...entry,...conformer,cached:true};
}

// Bounds cover the selected experimental chains. Decline oversized jobs rather
// than silently clipping the structure or substituting an arbitrary pocket.
function toxBlindReceptor(record,accession){
  const {text,chains,pdb_id:pdb}=record;
  const references=text.split('\n').filter(l=>l.startsWith('DBREF ')).map(l=>l.split(/\s+/));
  const atoms=structureAtoms(text.split('ENDMDL')[0]).filter(a=>a.line.startsWith('ATOM  ')&&chains.includes(a.chain));
  for(const id of chains){
    if(!references.some(r=>r[1]===pdb&&r[2]===id&&r[5]==='UNP'&&r[6]===accession))throw Error('UniProt chain mismatch');
    if(atoms.filter(a=>a.chain===id&&a.atom==='CA').length<50)throw Error('Insufficient resolved residues');
  }
  const axes=[0,1,2].map(j=>atoms.map(a=>a.xyz[j]));
  const center=axes.map(v=>Number(((Math.min(...v)+Math.max(...v))/2).toFixed(4)));
  const box=axes.map(v=>Math.ceil(Math.max(...v)-Math.min(...v)+12));
  if(Math.max(...box)>88||box[0]*box[1]*box[2]>240000)throw Error('Search box exceeds the browser limit');
  const protein=chains.map(id=>atoms.filter(a=>a.chain===id).map(a=>a.line).join('\n')).join('\nTER\n')+'\nTER\nEND\n';
  const missing=record.missing||text.split('\n').filter(l=>/^REMARK 465\s+(?:\d+\s+)?\w{3}\s+\S\s*-?\d/.test(l)&&chains.includes(l[19]))
    .map(l=>l.slice(15,27).trim().replace(/\s+/g,' '));
  return {protein,center,box,pdb,accession,raw:text,blind:true,chain:chains.join('+'),residue:'blind search',
    local:!!record.preparedSHA256,url:record.source,retrieved:record.retrieved,resolution:record.resolution,notes:record.notes,missing};
}

async function toxStructure(identity,curated,pockets,report){
  const {accession,symbol,structures}=identity;
  const local=curated.proteins[accession];
  if(local&&local.symbol===symbol&&local.accession===accession&&local.taxon===9606)return toxBlindReceptor(local,accession);
  if(structures||pockets.proteins[accession])return resolvePocket(identity,pockets,report,9606);
  let blind;
  const seen=new Map();
  for(const item of await structureChoices(accession,9606,report)){
    const pdb=item.pdb_id.toUpperCase();
    try{
      if(!seen.has(pdb))seen.set(pdb,downloadStructure(pdb,report));
      const {text,url}=await seen.get(pdb);
      const retrieved=new Date().toISOString().slice(0,10);
      if(/^SEQADV .*ENGINEERED MUTATION/m.test(text))throw Error('Engineered mutation');
      const refs=text.split('\n').filter(l=>l.startsWith('DBREF ')&&l[12]===item.chain_id);
      if(refs.some(l=>l.split(/\s+/)[6]!==accession))throw Error('Ambiguous chain');
      try{
        const site=pocketFromPdb(text,item.chain_id,accession);
        if(/^(Z9N|UAP|SGN|GNS)\b/.test(site.residue))throw Error('Glycan ligand');
        return {...site,accession,pdb,url,raw:text,retrieved};
      }catch(error){report(pdb+' · '+error.message);}
      if(!blind)blind=toxBlindReceptor({text,chains:[item.chain_id],pdb_id:pdb,resolution:item.resolution,source:url,retrieved,
        notes:'Resolved coordinates of one matching chain.'},accession);
    }catch(error){report(pdb+' · '+error.message);}
  }
  if(blind)return blind;
  throw Error('No suitable experimental structure or search box for '+accession);
}

async function toxDockPair(d,gene,identity,structure,ligand,outputs){
  const {center,blind,pdb}=structure;
  const config={center,box:structure.box|| (ligand.heavy>55?28:24),exhaustiveness:8,seed:2026,poses:9,budget:100000};
  structure.protein=receptorRingBonds(structure.protein);
  structure.screened=true;
  const run=await dockStructure({structure,ligand,config,gene,symbol:identity.symbol,drug:d.chemical,taxon:9606,dataset:d.source,outputs});
  const {record,folder,validation,result,scores,pose}=run;
  record.chemicalId=d.chemicalId;
  record.scope=d.scope;
  record.blind=!!blind;
  record.warning=/failed to kekulize/i.test(result.log);
  record.engine='AutoDock Vina 1.2.7 / Open Babel 3.1.1';
  record.ringTemplates='wwPDB CCD HIS, TRP';
  const review=[];
  if(record.warning)review.push('Review receptor aromaticity');
  if(validation.rmsd[0]>2)review.push('Redocking RMSD > 2 Å');
  if(blind){
    // Retain the first seed as primary, even when the repeat scores better.
    outputs.progress(gene+' · '+pdb+lng(' · 更换种子复核盲对接',' · Checking a second blind-search seed'));
    const repeatSeed=4319;
    try{
      const repeat=await runVina({...config,protein:structure.protein,sdf:ligand.sdf,seed:repeatSeed});
      const repeatAtoms=structureAtoms(repeat.poses.split('ENDMDL')[0]);
      if(repeatAtoms.length!==pose.length)throw Error('Repeat atom count mismatch');
      const repeatScores=parseVinaPoses(repeat.poses,{dockDrug:d.chemical,dockTarget:gene,dockSource:run.label});
      const centroid=atoms=>[0,1,2].map(j=>avg(atoms.map(a=>a.xyz[j])));
      const a=centroid(pose),b=centroid(repeatAtoms);
      const shift=Math.hypot(...a.map((v,j)=>v-b[j]));
      record.repeat={seed:repeatSeed,score:repeatScores[0].energy,centroidShift_A:shift};
      folder.file('repeat-poses.pdbqt',repeat.poses);
      folder.file('repeat.log',repeat.log);
      if(shift>5)review.push('Top-pose centroid shift > 5 Å');
    }catch(error){
      review.push('Repeat unavailable');
      record.repeatError=error.message;
    }
  }
  record.review=review;
  folder.file('parameters.json',JSON.stringify(record,null,2));
  return {gene,record,validation,scores,pose,contacts:run.contacts,best:run.best,protein:structure.protein};
}

async function toxScreenHubs(d,outputs){
  const screen=d.structures;
  const {runs,failures}=screen;
  const audit=[['gene','stage','detail']];
  const ligand=await toxLigand(d);
  if(ligand.reason){
    screen.skip=[ligand.reasonZh,ligand.reason];
    outputs.tsv('hub-docking-audit',[...audit,...d.hubs.map(h=>[h.gene,'ineligible ligand',ligand.reason])]);
    return {status:'empty',summary:ligand.reason};
  }
  screen.cid=ligand.cid;
  const [uniprot,curated,pockets]=await Promise.all([
    response('uniprot-pdb.json').then(r=>r.json()).catch(()=>({})),
    toxStructureFile('tox-receptors').catch(()=>({proteins:{}})),
    toxStructureFile('structures').catch(()=>({proteins:{}}))
  ]);
  for(const [i,{gene}] of d.hubs.entries()){
    const progress=line=>outputs.progress(lng('自动对接 ','Docking ')+(i+1)+'/'+d.hubs.length+' · '+line);
    const report=msg=>audit.push([gene,'lookup',msg]);
    try{
      progress('UniProt / PDB · '+gene);
      if(!/^[A-Z0-9._-]+$/i.test(gene))throw Error('Unsupported gene identifier');
      const identity=await receptorIdentity(gene,9606,uniprot);
      const structure=await toxStructure(identity,curated,pockets,report);
      audit.push([gene,'structure',identity.accession+' · '+structure.pdb+' · '+structure.chain]);
      const run=await toxDockPair(d,gene,identity,structure,ligand,{...outputs,progress});
      runs.push(run);
      audit.push([gene,'completed',run.validation.detail+' '+run.record.review.join(', ')]);
    }catch(error){
      const reason=String(error.message||error).replace(/\s+/g,' ');
      failures.push({gene,reason});
      audit.push([gene,'unavailable',reason]);
    }
  }
  outputs.tsv('hub-docking-audit',audit);
  if(runs.length){
    outputs.tsv('hub-docking',[['gene','UniProt','PDB','chains','resolution_A','pollutant','CTD','CID','search','primary_kcal_mol','repeat_kcal_mol','centroid_shift_A','redocking_RMSD_A','review'],
      ...runs.map(({gene,record:r,best,validation})=>[gene,r.accession,r.pdb,r.chain,r.resolution_A,d.chemical,d.chemicalId||'NA',r.cid,
        r.residue,best,r.repeat?.score??'NA',r.repeat?.centroidShift_A??'NA',validation.rmsd[0]??'NA',r.review.join(', ')||'exploratory'])]);
    outputs.tsv('hub-docking-poses',[['gene','PDB','CID','seed','mode','score_kcal_mol'],
      ...runs.flatMap(({gene,scores,record:r})=>scores.map(s=>[gene,r.pdb,r.cid,r.config.seed,s.pose,s.energy]))]);
    outputs.tsv('hub-docking-structures',[['gene','PDB','UniProt','chains','source','retrieved','missing_residues','notes','CID','ligand_URL','ligand_retrieved','center_A','box_A','exhaustiveness','seed','budget','validation'],
      ...runs.map(({gene,record:r,validation})=>[gene,r.pdb,r.accession,r.chain,r.structureURL,r.pdbRetrieval,r.missing_residues_REMARK465.join(', ')||'none reported',
        r.structureNotes||'',r.cid,r.sdfURL,r.ligandRetrieval,r.config.center.join(', '),[r.config.box].flat().join(' × '),r.config.exhaustiveness,r.config.seed,r.config.budget,validation.detail])]);
  }
  const status=!runs.length?'unavailable':failures.length||runs.some(run=>run.record.repeatError)?'partial':'completed';
  return {status,summary:runs.length+'/'+d.hubs.length+' receptors · PubChem CID '+ligand.cid+' · '+runs.reduce((sum,r)=>sum+r.scores.length,0)+' primary poses'};
}
