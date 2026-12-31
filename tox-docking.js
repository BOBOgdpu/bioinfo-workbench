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

// Some mirrors transparently decompress .gz responses.
async function toxStructureFile(name){
  const res=await response('docking/'+name+'.json.gz'+releaseQuery);
  const bytes=new Uint8Array(await res.arrayBuffer());
  const json=bytes[0]===31&&bytes[1]===139?await unzip(new Response(bytes)):new TextDecoder().decode(bytes);
  return JSON.parse(json);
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
  // Only an explicit second hypothesis can introduce a distinct ligand.
  if(d.profile.separateLigandCID){
    if((d.scope!=='experiment'&&d.chemicalId!==toxPolystyrene)||d.profile.separateLigandCID!==toxDimerCID)
      throw Error('Incompatible exposure and supplementary ligand.');
    const entry=await response('docking/tox-ps-dimer.json'+releaseQuery).then(r=>r.json());
    const checked=validateConformer(entry.sdf);
    if(entry.cid!==toxDimerCID||checked.cid!==entry.cid||checked.heavy!==16||
        entry.key!=='PWSZACWUDDFZMQ-UHFFFAOYSA-N')throw Error('Incorrect styrene dimer conformer');
    return {...entry,...checked,separate:true,cached:true};
  }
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

// A site prediction is valid only for the checked receptor in its original frame.
function toxBlindReceptor(record,accession,prediction){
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
  if(!prediction&&(Math.max(...box)>88||box[0]*box[1]*box[2]>250000))throw Error('Search box exceeds the browser limit');
  const protein=chains.map(id=>atoms.filter(a=>a.chain===id).map(a=>a.line).join('\n')).join('\nTER\n')+'\nTER\nEND\n';
  const missing=record.missing||text.split('\n').filter(l=>/^REMARK 465\s+(?:\d+\s+)?\w{3}\s+\S\s*-?\d/.test(l)&&chains.includes(l[19]))
    .map(l=>l.slice(15,27).trim().replace(/\s+/g,' '));
  return {protein,center:prediction?.center||center,box:prediction?24:box,pdb,accession,raw:text,blind:!prediction,
    prediction,method:record.method,chain:chains.join('+'),residue:prediction?'P2Rank #1':'blind search',
    local:!!record.preparedSHA256,url:record.source,retrieved:record.retrieved,resolution:record.resolution,notes:record.notes,missing};
}

async function toxModelStructure(model,metadata){
  const pocket=model.pockets.find(p=>p.rank===1);
  const prediction=pocket?{...pocket,engine:metadata.generator,model:metadata.model,
    inputSHA256:model.preparedSHA256,source:metadata.source,command:metadata.command}:undefined;
  const receptor=toxBlindReceptor(model,model.accession,prediction);
  const input=new TextEncoder().encode(receptor.protein);
  const hash=new Uint8Array(await crypto.subtle.digest('SHA-256',input));
  if(Array.from(hash,x=>x.toString(16).padStart(2,'0')).join('')!==model.preparedSHA256)
    throw Error('Receptor coordinate checksum mismatch');
  const notes=[model.method+' · model '+model.model];
  if(model.deletionsUniProt.length){
    receptor.deletions=model.deletionsUniProt;
    notes.push('Construct deletion (UniProt): '+receptor.deletions.join(', '));
  }
  if(prediction)notes.push(prediction.engine+' rank 1, probability '+prediction.probability);
  receptor.notes=notes.join('. ');
  return receptor;
}

async function toxStructure(identity,curated,pockets,report,models){
  const {accession,symbol,structures}=identity;
  const local=curated.proteins[accession];
  try{
    if(local&&local.symbol===symbol&&local.accession===accession&&local.taxon===9606)return toxBlindReceptor(local,accession);
    if(structures||pockets.proteins[accession])return await resolvePocket(identity,pockets,report,9606);
    const model=models?.proteins[accession];
    if(model&&model.symbol===symbol&&model.accession===accession&&model.taxon===9606)
      return await toxModelStructure(model,models.prediction);
  }catch(error){report('Cached receptor rejected: '+error.message);}
  let blind;
  const seen=new Map();
  const choices=await structureChoices(accession,9606,report,true);
  if(!choices.length)throw Error('No eligible experimental PDB entry for '+accession);
  for(const item of choices){
    const pdb=item.pdb_id.toUpperCase();
    try{
      if(!seen.has(pdb))seen.set(pdb,downloadStructure(pdb,report));
      const {text,url}=await seen.get(pdb);
      const retrieved=new Date().toISOString().slice(0,10);
      const mutants=new Set(text.split('\n').filter(l=>/^SEQADV .*ENGINEERED MUTATION/.test(l)).map(l=>l[16]));
      if(mutants.has(item.chain_id))throw Error('Engineered mutation in target chain');
      const refs=text.split('\n').filter(l=>l.startsWith('DBREF ')&&l[12]===item.chain_id);
      if(refs.some(l=>l.split(/\s+/)[6]!==accession))throw Error('Ambiguous chain');
      try{
        const site=pocketFromPdb(text,item.chain_id,accession);
        if(site.chain.split('+').some(chain=>mutants.has(chain)))throw Error('Engineered mutation near the pocket');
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
  const run=await dockStructure({structure,ligand,config,gene,symbol:identity.symbol,drug:ligand.name,taxon:9606,dataset:d.source,outputs});
  const {record,folder,validation,scores,pose}=run;
  record.exposure=d.chemical;
  record.exposureCTD=d.chemicalId;
  record.separateLigand=!!ligand.separate;
  if(!ligand.separate)record.chemicalId=d.chemicalId;
  record.prediction=structure.prediction;
  record.experimentalMethod=structure.method;
  record.deletions=structure.deletions;
  record.scope=d.scope;
  record.blind=!!blind;
  record.engine='AutoDock Vina 1.2.7 / Open Babel 3.1.1';
  const review=[];
  if(structure.prediction)review.push('Predicted pocket, P2Rank probability '+structure.prediction.probability);
  if(structure.deletions)review.push('Deletion construct');
  if(structure.method==='SOLUTION NMR')review.push('NMR ensemble: first model only');
  if(record.warning)review.push('Review receptor aromaticity');
  if(validation.rmsd[0]>2)review.push('Redocking RMSD > 2 Å');
  if(blind||structure.prediction){
    // Retain the first seed as primary, even when the repeat scores better.
    outputs.progress(gene+' · '+pdb+lng(' · 更换种子复算',' · Checking a second seed'));
    const repeatSeed=4319;
    try{
      const repeat=await runVina({...config,protein:structure.protein,sdf:ligand.sdf,seed:repeatSeed});
      const repeatAtoms=structureAtoms(repeat.poses.split('ENDMDL')[0]);
      if(repeatAtoms.length!==pose.length)throw Error('Repeat atom count mismatch');
      receptorChainAudit(structure.protein,repeat.receptor,structure.chain);
      DockScene.matchPose(ligand.sdf,repeat.ligand,repeatAtoms);
      const repeatScores=parseVinaPoses(repeat.poses,{dockDrug:ligand.name,dockTarget:gene,dockSource:run.label});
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
  return {gene,record,validation,scores,pose,view:run.view,contacts:run.contacts,best:run.best,protein:structure.protein};
}

async function toxScreenHubs(d,outputs){
  const screen=d.structures;
  const {runs,failures}=screen;
  const audit=[['gene','stage','detail']];
  let ligand;
  try{
    ligand=await toxLigand(d);
  }catch(error){
    screen.error=error.message;
    outputs.tsv('hub-docking-audit',[...audit,...d.hubs.map(h=>[h.gene,'ligand unavailable',screen.error])]);
    throw error;
  }
  if(ligand.reason){
    screen.skip=[ligand.reasonZh,ligand.reason];
    outputs.tsv('hub-docking-audit',[...audit,...d.hubs.map(h=>[h.gene,'ineligible ligand',ligand.reason])]);
    return {status:'empty',summary:ligand.reason};
  }
  screen.cid=ligand.cid;
  screen.ligand=ligand.name;
  screen.separate=!!ligand.separate;
  screen.reference=ligand.reference;
  audit.push(['all','exposure',d.chemical+' · '+(d.chemicalId||d.scope)],
    ['all',screen.separate?'separate ligand':'ligand',ligand.name+' · PubChem CID '+ligand.cid]);
  function unavailable(source,error){
    audit.push(['all',source+' unavailable',error.message]);
    return {proteins:{}};
  }
  const [uniprot,curated,pockets,models]=await Promise.all([
    response('uniprot-pdb.json').then(r=>r.json()).catch(e=>{
      audit.push(['all','UniProt index unavailable',e.message]);
      return {};
    }),
    toxStructureFile('tox-receptors').catch(e=>unavailable('receptor cache',e)),
    toxStructureFile('structures').catch(e=>unavailable('pocket cache',e)),
    toxStructureFile('tox-models').catch(e=>unavailable('experimental model cache',e))
  ]);
  for(const entry of [...Object.values(curated.proteins),...Object.values(models.proteins)]){
    if(entry.taxon===9606&&entry.symbol&&entry.accession)uniprot[entry.symbol]??=entry.accession;
  }
  for(const [i,{gene}] of d.hubs.entries()){
    const progress=line=>outputs.progress(lng('自动对接 ','Docking ')+(i+1)+'/'+d.hubs.length+' · '+line);
    const report=msg=>audit.push([gene,'lookup',msg]);
    try{
      progress('UniProt / PDB · '+gene);
      if(!/^[A-Z0-9._-]+$/i.test(gene))throw Error('Unsupported gene identifier');
      const identity=await receptorIdentity(gene,9606,uniprot);
      const structure=await toxStructure(identity,curated,pockets,report,models);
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
    outputs.tsv('hub-docking',[['gene','UniProt','PDB','chains','resolution_A','pollutant','CTD','CID','search','primary_kcal_mol','repeat_kcal_mol','centroid_shift_A','redocking_RMSD_A','review','actual_ligand','ligand_role','P2Rank_probability'],
      ...runs.map(({gene,record:r,best,validation})=>[gene,r.accession,r.pdb,r.chain,r.resolution_A,d.chemical,d.chemicalId||'NA',r.cid,
        r.residue,best,r.repeat?.score??'NA',r.repeat?.centroidShift_A??'NA',validation.rmsd[0]??'NA',r.review.join(', ')||'exploratory',
        r.ligandName,screen.separate?'supplementary dimer only':'selected small molecule',r.prediction?.probability??'NA'])]);
    outputs.tsv('hub-docking-poses',[['gene','PDB','CID','seed','mode','score_kcal_mol'],
      ...runs.flatMap(({gene,scores,record:r})=>scores.map(s=>[gene,r.pdb,r.cid,r.config.seed,s.pose,s.energy]))]);
    outputs.tsv('hub-docking-structures',[['gene','PDB','UniProt','chains','source','retrieved','missing_residues','notes','CID','ligand_URL','ligand_retrieved','center_A','box_A','exhaustiveness','seed','budget','validation'],
      ...runs.map(({gene,record:r,validation})=>[gene,r.pdb,r.accession,r.chain,r.structureURL,r.pdbRetrieval,r.missing_residues_REMARK465.join(', ')||'none reported',
        r.structureNotes||'',r.cid,r.sdfURL,r.ligandRetrieval,r.config.center.join(', '),[r.config.box].flat().join(' × '),r.config.exhaustiveness,r.config.seed,r.config.budget,validation.detail])]);
  }
  const status=!runs.length?'unavailable':failures.length||runs.some(run=>run.record.repeatError)?'partial':'completed';
  return {status,summary:runs.length+'/'+d.hubs.length+' receptors · PubChem CID '+ligand.cid+' · '+runs.reduce((sum,r)=>sum+r.scores.length,0)+' primary poses'};
}
