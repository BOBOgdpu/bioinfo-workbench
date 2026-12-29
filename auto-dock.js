'use strict';

// Structure lookups use identifiers only, never expression profiles.
async function structureRequest(url,kind='text'){
  const controller=new AbortController();
  const timer=setTimeout(()=>controller.abort(),25000);
  try{
    const reply=await fetch(url,{signal:controller.signal,credentials:'omit'});
    if(!reply.ok)throw Error(new URL(url).hostname+' HTTP '+reply.status);
    return await reply[kind]();
  }finally{clearTimeout(timer);}
}

function structureAtoms(pdb){
  return pdb.split(/\r?\n/).filter(line=>/^(ATOM  |HETATM)/.test(line)&&' A'.includes(line[16])).map(line=>({
    line,chain:line[21],name:line.slice(17,20).trim(),residue:line.slice(17,27).trim().replace(/\s+/g,' '),
    atom:line.slice(12,16).trim().replace(/^\d+/,''),
    xyz:[30,38,46].map(i=>Number(line.slice(i,i+8)))
  })).filter(a=>a.xyz.every(Number.isFinite)&&!/^H/.test(a.atom));
}

function residueContacts(atoms,ligand){
  const distances=new Map();
  for(const a of atoms){
    const [x,y,z]=a.xyz;
    let min=distances.get(a.residue)??Infinity;
    for(const b of ligand){
      const [u,v,w]=b.xyz;
      min=Math.min(min,(x-u)**2+(y-v)**2+(z-w)**2);
    }
    distances.set(a.residue,min);
  }
  return [...distances].map(([key,d])=>[key,Math.sqrt(d)]).sort((a,b)=>a[1]-b[1]);
}

// UniProt species-specific primary names and reviewed synonyms.
// Only use the known inter-chain pocket when both subunits are present.
const receptorReferences=[
  {taxon:9606,symbol:'STING1',aliases:['STING','TMEM173','MITA','ERIS'],accession:'Q86WV6',
   structures:[{pdb_id:'6DXL',chain_id:'A',ligand:'HG4'},{pdb_id:'4LOH',chain_id:'A',ligand:'1SY'}]}
];

async function receptorIdentity(input,taxon,local){
  const known=receptorReferences.find(r=>r.taxon===taxon&&[r.symbol,r.accession,...r.aliases].includes(input));
  if(known)return known;
  if(taxon===9606&&Object.hasOwn(local,input)&&local[input])return {symbol:input,accession:local[input]};
  const query=new URLSearchParams({query:'(gene_exact:'+input+') AND (organism_id:'+taxon+') AND (reviewed:true)',fields:'accession,gene_names,organism_id',format:'json',size:'100'});
  const data=await structureRequest('https://rest.uniprot.org/uniprotkb/search?'+query,'json');
  const hits=new Map();
  for(const entry of data.results){
    if(entry.organism?.taxonId!==taxon)continue;
    for(const g of entry.genes||[]){
      const symbol=g.geneName?.value?.toUpperCase();
      if(!symbol)continue;
      if(symbol===input||g.synonyms?.some(x=>x.value.toUpperCase()===input)){
        hits.set(entry.primaryAccession,{symbol,accession:entry.primaryAccession});
      }
    }
  }
  const exact=[...hits.values()].filter(x=>x.symbol===input);
  if(exact.length===1)return exact[0];
  if(hits.size===1)return [...hits.values()][0];
  const options=[...hits.values()].map(x=>x.symbol).join(', ');
  throw Error('UniProt · '+input+' · '+taxon+' · '+(options?
    lng('别名对应多个蛋白，请用标准基因符号：','Ambiguous alias. Use a primary symbol: ')+options:
    lng('未匹配到已审核蛋白，请核对物种和基因符号。','No reviewed match. Check species and gene symbol.')));
}

function pocketFromPdb(pdb,chain,accession,pocketCode,requireDimer=false){
  const references=pdb.split('\n').filter(line=>line.startsWith('DBREF ')).map(line=>line.split(/\s+/));
  const chains=new Set(references.filter(ref=>ref[5]==='UNP'&&ref[6]===accession).map(ref=>ref[2]));
  if(!chains.has(chain))throw Error('Missing matching UniProt chain reference');
  const atoms=structureAtoms(pdb.split('ENDMDL')[0]);
  const proteinAtoms=atoms.filter(a=>a.line.startsWith('ATOM')&&chains.has(a.chain));
  const target=proteinAtoms.filter(a=>a.chain===chain);
  if(new Set(target.map(a=>a.residue)).size<50)throw Error('Insufficient receptor coverage');
  const exclude=new Set('BOG BNG BHG LDA LMT DDM DMU OG NG NGC C8E C10 C12 CHS P6G 1PE PE4 PE5 12P HEM HEC HEA HEB HEO FAD FMN NAD NAP NAI NDP COA PLP SAM SAH GSH GSS ATP ADP AMP GDP GTP HOH WAT DOD GOL SO4 PEG EDO NAG BMA MAN FUC GLC GAL PGE PG4 FME MSE HEP MES TRS ACT PO4 MPD EPE BME DMS'.split(' '));
  const bound=new Map();
  for(const atom of atoms){
    if((!pocketCode&&atom.chain!==chain)||!atom.line.startsWith('HETATM')||exclude.has(atom.name)||(pocketCode&&atom.name!==pocketCode))continue;
    if(!bound.has(atom.residue))bound.set(atom.residue,[]);
    bound.get(atom.residue).push(atom);
  }
  for(const [residue,group] of [...bound].sort((a,b)=>b[1].length-a[1].length)){
    if(group.length<10||group.length>70||group.filter(a=>a.atom.startsWith('C')).length<5)continue;
    const primaryContacts=residueContacts(target,group).filter(([,d])=>d<5);
    if(!primaryContacts.length)continue;
    // Keep other chains of the same accession that actually line this pocket.
    const retained=[chain];
    for(const other of chains){
      if(other===chain)continue;
      const subunit=proteinAtoms.filter(a=>a.chain===other);
      if(residueContacts(subunit,group).filter(([,d])=>d<5).length>=2)retained.push(other);
    }
    if(requireDimer&&retained.length!==2)continue;
    const receptor=proteinAtoms.filter(a=>retained.includes(a.chain));
    const contacts=residueContacts(receptor,group).filter(([,d])=>d<5);
    if(contacts.length<4||contacts[0][1]<1.8)continue;
    const center=[0,1,2].map(j=>Number(avg(group.map(a=>a.xyz[j])).toFixed(3)));
    const serials=new Set(group.map(a=>Number(a.line.slice(6,11))));
    const bonds=[];
    for(const line of pdb.split('\n')){
      if(!line.startsWith('CONECT'))continue;
      const [from,...to]=line.slice(6).match(/.{1,5}/g).map(Number);
      if(!serials.has(from))continue;
      const partners=to.filter(id=>serials.has(id));
      if(partners.length)bonds.push('CONECT'+[from,...partners].map(id=>String(id).padStart(5)).join(''));
    }
    const nativeLigand=[...group.map(a=>a.line),...bonds,'END',''].join('\n');
    const resolution=pdb.match(/^REMARK   2 RESOLUTION\.\s+([\d.]+)\s+ANGSTROMS/m)?.[1]||'unreported';
    const missing=pdb.split('\n').filter(l=>/^REMARK 465\s+(?:\d+\s+)?\w{3}\s+\S\s*-?\d/.test(l)&&retained.includes(l[19]))
      .map(l=>l.slice(15,27).trim().replace(/\s+/g,' '));
    return {nativeLigand,resolution,missing,protein:retained.map(id=>receptor.filter(a=>a.chain===id).map(a=>a.line).join('\n')).join('\nTER\n')+'\nTER\nEND\n',center,residue,chain:retained.join('+')};
  }
  throw Error('No eligible co-crystal pocket');
}

async function structureChoices(accession,taxon,report,uniqueEntries=false){
  const choices=[];
  let result;
  try{result=await structureRequest('https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/'+accession,'json');}
  catch(error){
    report('PDBe unavailable: '+error.message+'; trying UniProt PDB cross-references');
    const entry=await structureRequest('https://rest.uniprot.org/uniprotkb/'+accession+'.json','json');
    const refs=(entry.uniProtKBCrossReferences||[]).filter(x=>x.database==='PDB');
    result={[accession]:refs.flatMap(x=>{const props=Object.fromEntries(x.properties.map(p=>[p.key,p.value]));return (props.Chains||'').split(',').flatMap(v=>v.split('=')[0].trim().split('/').filter(Boolean).map(chain_id=>({pdb_id:x.id,chain_id,tax_id:taxon,experimental_method:props.Method==='X-ray'?'X-ray diffraction':props.Method,resolution:parseFloat(props.Resolution)})));})};
  }
  const seen=new Set();
  const entries=new Set();
  // PDBe's coverage-first list may contain only one domain. Also try
  // high-resolution structures of other domains before exhausting the limit.
  const all=result[accession]||[];
  const sharp=all.slice().sort((a,b)=>(a.resolution||99)-(b.resolution||99));
  for(const item of sharp.flatMap((entry,i)=>[entry,all[i]])){
    if((item.tax_id!=null&&Number(item.tax_id)!==taxon)||item.experimental_method!=='X-ray diffraction'||!(item.resolution>0&&item.resolution<=3.2))continue;
    const key=item.pdb_id+':'+item.chain_id;
    if(seen.has(key)||!/^[a-z0-9]{4}$/i.test(item.pdb_id))continue;
    if(uniqueEntries&&!entries.has(item.pdb_id)&&entries.size>=8)continue;
    choices.push(item);
    seen.add(key);
    entries.add(item.pdb_id);
    if(choices.length===(uniqueEntries?32:8))break;
  }
  return choices;
}

async function downloadStructure(pdb,report){
  const primary='https://files.rcsb.org/download/'+pdb+'.pdb';
  try{return {text:await structureRequest(primary),url:primary};}
  catch(error){
    report('RCSB file unavailable: '+error.message+'; trying PDBe archive');
    const mirror='https://www.ebi.ac.uk/pdbe/entry-files/download/pdb'+pdb.toLowerCase()+'.ent';
    return {text:await structureRequest(mirror),url:mirror};
  }
}

async function resolvePocket(identity,cache,report,taxon,pocketCode){
  const {accession,structures}=identity;
  const preferred=structures?.filter(x=>!pocketCode||x.ligand===pocketCode)||[];
  const local=pocketCode?null:cache.proteins[accession];
  const choices=preferred.length?preferred:local?[local]:[];
  if(!choices.length)choices.push(...await structureChoices(accession,taxon,report));
  for(const record of choices){
    const pdb=record.pdb_id.toUpperCase();
    try{
      const text=record.text||(await downloadStructure(pdb,report)).text;
      return {...pocketFromPdb(text,record.chain_id,accession,pocketCode||record.ligand,!!structures),pdb,accession,raw:text,local:!!record.text,retrieved:record.text?sourceDate(record.retrieved):new Date().toISOString().slice(0,10)};
    }catch(error){report(pdb+' '+record.chain_id+' · '+error.message);}
  }
  throw Error('No eligible co-crystal pocket among the screened structures');
}

// PubChem lacks a calculated 3D conformer for some large compounds.
// Curated CCD links are stereospecific, not name-similarity substitutions.
const ligandReferences=[
  {aliases:['ABT263','NAVITOCLAX','24978538','CCD:1XJ'],cid:'24978538',name:'Navitoclax',
    ccd:'1XJ',key:'JLYAXFNOILIKPP-KXQOOQHDSA-N',formula:{C:47,Cl:1,F:3,N:5,O:6,S:3}}
];

function validateConformer(sdf,reference){
  const lines=sdf.split(/\r?\n/);
  if(!lines[3]?.includes('V2000'))throw Error('Missing V2000 ligand coordinates');
  if(!reference&&(!/^\d+$/.test(lines[0])||!lines[1].includes('3D')))throw Error('Missing PubChem 3D conformer');
  const n=Number(lines[3].slice(0,3)),m=Number(lines[3].slice(3,6));
  if(!Number.isInteger(n)||!Number.isInteger(m)||n<6||n>300||m<n-1||lines.length<n+m+4)throw Error('Incomplete ligand file');
  const atoms=lines.slice(4,4+n);
  const elements=[];
  const coordinates=[];
  for(const [index,line] of atoms.entries()){
    const match=line.match(/^\s*(-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)\s+([A-Za-z]{1,3})(\s.*)?$/);
    if(!match)throw Error('Malformed SDF atom '+(index+1));
    const raw=match[4];
    const element=raw[0].toUpperCase()+raw.slice(1).toLowerCase();
    elements.push(element);
    const xyz=match.slice(1,4).map(Number);
    if(!xyz.every(Number.isFinite))throw Error('Invalid ligand coordinates');
    coordinates.push(xyz);
    // CCD exports may use CL/BR. Keep V2000 spacing and stereochemical flags.
    lines[index+4]=line.replace(/([A-Za-z]{1,3})(?=\s|$)/,element);
  }
  const heavy=elements.filter(e=>e!=='H').length;
  const unsupported=elements.filter(e=>!['C','H','N','O','S','P','F','Cl','Br','I'].includes(e));
  if(unsupported.length)throw Error('Unsupported elements: '+[...new Set(unsupported)].join(', '));
  if(!elements.includes('C')||heavy<6||heavy>80)throw Error('Expected an organic ligand with 6–80 heavy atoms. Count: '+heavy);
  if(reference){
    const z=coordinates.map(x=>x[2]);
    if(Math.max(...z)-Math.min(...z)<0.001)throw Error('Missing 3D geometry');
    const formula=reference.formula;
    if(heavy!==Object.values(formula).reduce((a,b)=>a+b,0)||Object.entries(formula).some(([e,count])=>elements.filter(x=>x===e).length!==count))throw Error('CCD formula mismatch');
  }
  const graph=Array.from({length:n+1},()=>[]);
  for(const line of lines.slice(4+n,4+n+m)){
    const a=Number(line.slice(0,3)),b=Number(line.slice(3,6));
    if(!graph[a]||!graph[b]||!a||!b)throw Error('Invalid ligand bond');
    graph[a].push(b);
    graph[b].push(a);
  }
  const seen=new Set([1]);
  for(const i of seen)for(const j of graph[i])seen.add(j);
  if(seen.size!==n)throw Error('Multiple components');
  return {cid:reference?.cid||lines[0],heavy,sdf:lines.join('\n')};
}

async function resolveLigand(drug,cache){
  const key=drug.replace(/[\s‐‑–-]/g,'');
  const ref=ligandReferences.find(item=>item.aliases.includes(key));
  if(ref){
    const errors=[];
    for(const mode of ['download','view']){
      const url='https://files.rcsb.org/ligands/'+mode+'/'+ref.ccd+'_ideal.sdf';
      try{
        const sdf=await structureRequest(url);
        return {...validateConformer(sdf,ref),url,source:'RCSB CCD '+ref.ccd+' ideal coordinates',name:ref.name,key:ref.key};
      }catch(error){errors.push(error.message);}
    }
    throw Error('RCSB CCD '+ref.ccd+' · '+errors.join(' / '));
  }
  const route=/^\d+$/.test(drug)?'cid/':'name/';
  const base='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/';
  const cached=Object.hasOwn(cache.drugs,drug);
  const sdf=cached?cache.drugs[drug]:await structureRequest(base+route+encodeURIComponent(drug)+'/SDF?record_type=3d');
  const checked=validateConformer(sdf);
  return {...checked,cached,source:'PubChem 3D conformer',url:base+'cid/'+checked.cid+'/SDF?record_type=3d',name:drug};
}

function runVina(config){
  return new Promise((resolve,reject)=>{
    const worker=new Worker('docking/worker.js'+releaseQuery);
    function end(result){
      clearTimeout(timer);
      worker.terminate();
      if(result.error)reject(Error(result.error));
      else resolve(result);
    }
    const timer=setTimeout(()=>end({error:'Docking timed out'}),480000);
    worker.onerror=event=>end({error:event.message||'WASM worker unavailable'});
    worker.onmessage=event=>end(event.data);
    worker.postMessage(config);
  });
}

// Direct receptor-frame RMSD. Anchor the atom correspondence to the prepared
// ligand (Open Babel can reorder atoms) and use Vina's output serials.
function poseRmsd(nativeLigand,prepared,poses){
  const original=structureAtoms(nativeLigand);
  const input=structureAtoms(prepared);
  if(!input.length||original.length!==input.length)throw Error('Incomplete heavy-atom correspondence');
  const unmatched=new Set(original);
  for(const a of input){
    const same=[...unmatched].find(b=>a.xyz.every((v,j)=>Math.abs(v-b.xyz[j])<.002));
    if(!same)throw Error('Preparation changed native heavy-atom coordinates');
    unmatched.delete(same);
  }
  const key=a=>a.line.slice(6,11).trim();
  return poses.split('ENDMDL').filter(m=>/^REMARK VINA RESULT:/m.test(m)).map(model=>{
    const atoms=new Map(structureAtoms(model).map(a=>[key(a),a]));
    if(atoms.size!==input.length)throw Error('Incomplete predicted pose');
    let square=0;
    for(const a of input){
      const b=atoms.get(key(a));
      if(!b||a.atom!==b.atom)throw Error('Heavy-atom numbering mismatch');
      square+=a.xyz.reduce((sum,v,j)=>sum+(v-b.xyz[j])**2,0);
    }
    return Math.sqrt(square/input.length);
  });
}

async function redockPocket(structure,config,folder){
  const {nativeLigand,protein}=structure;
  folder.file('native.pdb',nativeLigand);
  try{
    const fit=await runVina({...config,protein,nativeLigand});
    folder.file('redock-ligand.pdbqt',fit.ligand);
    folder.file('redock-poses.pdbqt',fit.poses);
    folder.file('redock.log',fit.log);
    const rmsd=poseRmsd(nativeLigand,fit.ligand,fit.poses);
    if(!rmsd.length||!rmsd.every(Number.isFinite))throw Error('No comparable poses');
    folder.file('redocking.tsv',asTsv([['pose','heavy_atom_RMSD_A'],...rmsd.map((v,i)=>[i+1,v])]));
    return {rmsd,detail:'Native ligand redocking gave a top-pose RMSD of '+rmsd[0].toFixed(2)+' Å (minimum '+Math.min(...rmsd).toFixed(2)+' Å).'+(rmsd[0]>2?' The top pose exceeded the 2 Å review threshold.':'')};
  }catch(err){
    folder.file('redock-error.txt',String(err.message));
    return {rmsd:[],detail:'No redocking validation was available because the native ligand could not be prepared or matched reliably.'};
  }
}

async function autoDock(hubs,opts,outputs){
  const [uniprot,cache]=await Promise.all([
    response('uniprot-pdb.json').then(r=>r.json()),
    response('docking/structures.json.gz').then(unzip).then(JSON.parse)
  ]);
  const audit=[['gene','ligand','status','detail']];
  const taxon=opts.taxon;
  if(![9606,10090].includes(taxon))throw Error('Choose a human or mouse receptor.');
  const gene=hubs[0];
  outputs.progress('UniProt · '+gene);
  const identity=await receptorIdentity(gene,taxon,uniprot);
  const {symbol,accession}=identity;
  audit.push([gene,'','resolved',symbol+' · '+accession+' · '+taxon]);
  outputs.resources?.('UniProt',symbol+' · '+accession);
  const budget=opts.dockFull?0:100000;
  const drug=opts.manualLigand;
  outputs.progress(lng('匹配结构和共晶口袋 · ','Matching structure and pocket · ')+symbol+' / '+accession);
  let structure,ligand;
  try{
    structure=await resolvePocket(identity,cache,detail=>audit.push([gene,'','skip',detail]),taxon,opts.pocketCode);
  }catch(error){
    throw Error(symbol+' · '+accession+' · '+error.message+' · '+audit.slice(1).reverse().slice(0,2).map(row=>row[3]).join(' · '));
  }
  outputs.progress(lng('准备配体 · ','Preparing ligand · ')+drug);
  try{
    ligand=await resolveLigand(drug,cache);
    if(ligand.cached)ligand.retrieved=cache.drugRetrieved?.[drug];
  }catch(error){
    throw Error(drug+' · '+error.message+' · '+lng('请检查配体名称或 CID、三维结构可用性和数据库连接。','Check the name or CID, 3D availability and database connection.'));
  }
  const config={center:structure.center,box:ligand.heavy>55?28:24,exhaustiveness:8,seed:2026,poses:9,budget};
  const run=await dockStructure({structure,ligand,config,gene,symbol,drug,taxon,dataset:gene+'-'+taxon,outputs});
  audit.push([gene,drug,'completed',run.label]);
  return personalDockingOutput(run,ligand,audit,outputs);
}

// Open Babel may renumber residues and relabel PDB chains. Compare the actual
// heavy atoms in the unchanged receptor frame before accepting a new label.
function receptorChainAudit(protein,receptor,chain){
  const expected=new Map(),chains=chain.split('+'),mapping=new Map();
  const key=(line,element)=>{
    const xyz=[30,38,46].map(i=>line.slice(i,i+8).trim());
    if(!element||xyz.some(v=>!v||!Number.isFinite(+v)))throw Error('Invalid receptor atom');
    return element+' '+xyz.join(' ');
  };
  for(const line of protein.split('\n')){
    if(!line.startsWith('ATOM  '))continue;
    const atom=key(line,line.slice(76,78).trim());
    if(!chains.includes(line[21])||expected.has(atom))throw Error('Ambiguous source receptor atom');
    expected.set(atom,line[21]);
  }
  const count=expected.size;
  const types={A:'C',OA:'O',NA:'N',SA:'S'};
  for(const line of receptor.split('\n')){
    if(!/^(ATOM  |HETATM)/.test(line))continue;
    const type=line.slice(77).trim();
    if(['H','HD','HS'].includes(type))continue;
    const atom=key(line,types[type]||type);
    const original=expected.get(atom),prepared=line[21];
    if(!original)throw Error('Receptor element or coordinate mismatch after preparation');
    expected.delete(atom);
    // Unresolved sequence gaps can split one source chain into several
    // fragments. Each prepared fragment must still belong to one source chain.
    if(!prepared?.trim()||mapping.has(prepared)&&mapping.get(prepared)!==original)
      throw Error('Inconsistent receptor chain after preparation');
    mapping.set(prepared,original);
  }
  if(expected.size||new Set(mapping.values()).size!==chains.length)
    throw Error('Incomplete or merged receptor chains after preparation');
  const labels=[...mapping].map(([prepared,original])=>original+'→'+prepared).join(', ');
  return 'PDB to PDBQT chains '+labels+'. All '+count+' heavy atoms matched by element and coordinates.';
}

async function dockStructure({structure,ligand,config,gene,symbol,drug,taxon,dataset,outputs}){
  const {protein,pdb,chain,residue,center,accession}=structure;
  const {sdf,cid,heavy}=ligand;
  outputs.progress('AutoDock Vina · '+symbol+' / '+ligand.name+' · '+pdb+' · '+ligand.source);
  const result=await runVina({protein,sdf,...config});
  const label='PDB '+pdb+' · '+chain+' / '+residue+' / CID '+cid;
  const scores=parseVinaPoses(result.poses,{dockDrug:drug,dockTarget:gene,dockSource:label});
  const pose=structureAtoms(result.poses.split('ENDMDL')[0]);
  if(!pose.length)throw Error('No ligand coordinates');
  let chainAudit;
  if(structure.screened){
    if(pose.length!==heavy)throw Error('Ligand heavy atom count mismatch');
    chainAudit=receptorChainAudit(protein,result.receptor,chain);
  }
  const contacts=residueContacts(structureAtoms(protein),pose).slice(0,12);
  const path='docking/'+gene+'-'+pdb+'-'+cid+'/';
  const record={dataset,taxon,gene,symbol,drug,ligandName:ligand.name,ligandSource:ligand.source,inchiKey:ligand.key,heavy,torsions:result.torsions,pdb,chain,residue,accession,cid,config,
    resolution_A:structure.resolution,missing_residues_REMARK465:structure.missing,
    pocket:structure.prediction?'P2Rank predicted site (rank 1)':structure.blind?'Blind search over retained heavy atoms with 6 Å margin on each side':'Centroid of co-crystal ligand heavy atoms with ≥4 contacting residues within 5 Å',
    pdbRetrieval:structure.retrieved,pdbRead:new Date().toISOString(),
    structureURL:structure.url||'https://files.rcsb.org/download/'+pdb+'.pdb',
    sdfURL:ligand.url,ligandRetrieval:ligand.retrieved,structureNotes:[structure.notes,chainAudit].filter(Boolean).join(' '),
    cachedStructure:structure.local,cachedLigand:!!ligand.cached};
  outputs.resources?.('PDB',pdb+' chain '+chain,structure.retrieved);
  outputs.resources?.(ligand.source,'CID '+cid,ligand.retrieved||new Date().toISOString());
  const folder=outputs.archive.folder(path);
  folder.file('source.pdb',structure.raw);
  folder.file('clean.pdb',protein);
  folder.file('input.sdf',sdf);
  folder.file('receptor.pdbqt',result.receptor);
  folder.file('ligand.pdbqt',result.ligand);
  folder.file('poses.pdbqt',result.poses);
  const coordinates=pose.map(a=>'HETATM'+a.line.slice(6,66).padEnd(70)+({CL:'Cl',BR:'Br'}[a.atom.toUpperCase()]||a.atom[0]).padStart(2));
  folder.file('pose.pdb',coordinates.join('\n')+'\nEND\n');
  folder.file('view.pml',`load clean.pdb, receptor
load pose.pdb, ligand
hide everything
show cartoon, receptor
color lightblue, receptor
select pocket, byres (receptor within 4.5 of ligand)
show sticks, pocket or ligand
color orange, ligand and elem C
color red, elem O
color marine, elem N
set cartoon_transparency, 0.4
bg_color white
orient ligand
zoom ligand, 6
png pocket.png, 2400, 1800, dpi=300, ray=1
`);
  if(structure.nativeLigand)outputs.progress(lng('共晶配体重对接质控 · ','Native ligand redocking · ')+pdb);
  const validation=structure.nativeLigand?await redockPocket(structure,config,folder):
    {rmsd:[],detail:(structure.prediction?'Predicted site. ':'Blind search. ')+'No redocking validation.'};
  record.redocking=validation;
  folder.file('parameters.json',JSON.stringify(record,null,2));
  folder.file('preparation.log',result.log);
  folder.file('nearest-residues.tsv',asTsv([['residue','min_heavy_atom_distance_angstrom'],...contacts]));
  return {protein,gene,drug,record,validation,label,contacts,pose,best:scores[0].energy,center,result,scores,folder};
}

function personalDockingOutput(run,ligand,audit,outputs){
  const runs=[run],{scores:rows,result,record}=run;
  const {heavy,symbol,accession,taxon,config}=record;
  const {budget}=config;
  outputs.tsv('docking-audit',audit);
  outputs.tsv('docking-QC',[['dataset','target','primary_symbol','UniProt','drug','ligand_source','heavy_atoms','torsions','PDB','chain','resolution_A','missing_REMARK465','CID','pocket_ligand','center_A','box_A','exhaustiveness','seed','budget','retrieved','read_at','top_pose_RMSD_A','min_RMSD_A','validation'],
    ...runs.map(({record:v,validation:t})=>[v.dataset,v.gene,v.symbol,v.accession,v.drug,v.ligandSource,v.heavy,v.torsions,v.pdb,v.chain,v.resolution_A,v.missing_residues_REMARK465.join(', ')||'none reported',v.cid,v.residue,v.config.center.join(', '),v.config.box,v.config.exhaustiveness,v.config.seed,v.config.budget||'standard',v.pdbRetrieval,v.pdbRead,t.rmsd[0]??'NA',t.rmsd.length?Math.min(...t.rmsd):'NA',t.detail])]);
  const charts=runs.map(run=>({label:run.gene+' / '+run.drug,canvas:dockingContacts(run),pocket:pocketView(run)}));
  const samplingWarning=heavy>55||result.torsions>15?' Large or flexible ligand ('+heavy+' heavy atoms, '+result.torsions+' torsions). Sampling may be incomplete.':'';
  const description=runs.map(x=>(x.validation.rmsd[0]==null?'Unvalidated pocket. ':x.validation.rmsd[0]>2?'Pocket QC failed (top-pose RMSD > 2 Å). Exclude this score from interpretation. ':'')+symbol+' ['+accession+'] with '+ligand.name+' ('+ligand.source+', '+x.label+', resolution '+x.record.resolution_A+' Å, '+x.record.missing_residues_REMARK465.length+' missing residues reported for the chain, center '+x.center.join(', ')+' Å, best score '+x.best.toFixed(3)+' kcal/mol). '+x.validation.detail).join(' ')+samplingWarning;
  return {rows,charts,description,methods:'We investigated the user-selected '+(taxon===9606?'human':'mouse')+' receptor and ligand. Reviewed UniProt accessions were checked against the PDB chain. We centered a '+config.box+' Å cube on a bound organic ligand selected after excluding common additives and cofactors, contacting at least four chain residues within 5 Å. We retained the receptor chain and same-accession chains with at least two residues within 5 Å of the bound ligand, excluding waters and heteroatoms. Open Babel 3.1.1 prepared the rigid receptor and the ligand from '+ligand.source+' at nominal pH 7.4 with Gasteiger charges. Single-threaded AutoDock Vina 1.2.7 used seed 2026, exhaustiveness 8, up to nine modes and '+(budget?'100,000 evaluations per search.':'its standard search budget.')+' We redocked the native co-crystal ligand in the same box and evaluated heavy-atom RMSD by atom identity in the receptor frame without superposition or symmetry correction. All scores were exploratory.'};
}

function dockingContacts({gene,drug,label,contacts,pose,best}){
  const {canvas,ctx}=extraFigure(gene+'  /  '+drug,label);
  // Project the pose on the two axes with the largest coordinate ranges.
  const extent=[0,1,2].map(j=>{
    const coordinates=pose.map(a=>a.xyz[j]);
    const lo=Math.min(...coordinates),hi=Math.max(...coordinates);
    return {j,mid:(lo+hi)/2,range:hi-lo};
  }).sort((a,b)=>b.range-a.range);
  const [x,y]=extent;
  const scale=Math.min(858/x.range,429/y.range);
  const px=a=>720+(a.xyz[x.j]-x.mid)*scale,py=a=>462-(a.xyz[y.j]-y.mid)*scale;
  ctx.strokeStyle='#688399';ctx.lineWidth=7;
  pose.forEach((a,i)=>{
    for(const b of pose.slice(i+1)){
      if(Math.hypot(...a.xyz.map((v,k)=>v-b.xyz[k]))>1.92)continue;
      ctx.beginPath();ctx.moveTo(px(a),py(a));ctx.lineTo(px(b),py(b));ctx.stroke();
    }
  });
  for(const a of pose){
    ctx.fillStyle=({O:'#c55740',N:'#3364b1',C:'#284455',S:'#c39630'})[a.atom[0]]||'#198377';
    ctx.beginPath();ctx.arc(px(a),py(a),16,0,Math.PI*2);ctx.fill();
  }
  ctx.font='bold 30px Arial';ctx.fillStyle='#21384d';ctx.fillText('Top pose   ·   '+best.toFixed(3)+' kcal/mol   ·   heavy-atom projection',720,767);
  ctx.font='26px Arial';ctx.fillStyle='#47627a';ctx.fillText('Nearest protein residues    /    minimum three-dimensional separation (Å)',720,845);
  const max=Math.max(5,...contacts.slice(0,8).map(c=>c[1]));
  contacts.slice(0,8).forEach(([name,d],i)=>{
    const row=907+i*59,w=d/max*785;
    ctx.fillStyle='#25394c';ctx.textAlign='right';ctx.fillText(name,340,row+9);
    ctx.fillStyle='#e2ebef';ctx.fillRect(375,row-9,785,18);
    ctx.fillStyle='#167b82';ctx.fillRect(375,row-9,w,18);
    ctx.textAlign='left';ctx.fillStyle='#25394c';ctx.fillText(d.toFixed(2),404+w,row+9);
  });
  return canvas;
}

// Orthographic projection of the top pose and its local environment.
function pocketView({protein,pose,contacts,label,best,validation}){
  const {canvas,ctx}=extraFigure('Predicted binding site',label);
  const residues=new Set(contacts.filter(([,d])=>d<5).map(([id])=>id));
  const neighbors=structureAtoms(protein).filter(a=>residues.has(a.residue));
  const center=[0,1,2].map(j=>pose.reduce((sum,a)=>sum+a.xyz[j],0)/pose.length);
  const radius=Math.max(6,...pose.concat(neighbors).map(a=>Math.hypot(...a.xyz.map((v,j)=>v-center[j]))));
  const scale=500/radius;
  function project(atom){
    const [x,y,z]=atom.xyz.map((v,j)=>(v-center[j])*scale);
    return {...atom,x:720+0.8*x-0.6*z,y:710-y,z:0.6*x+0.8*z};
  }
  ctx.lineCap='round';
  function draw(atoms,ligand){
    const projected=atoms.map(project).sort((a,b)=>a.z-b.z);
    const color=a=>({O:'#c83f39',N:'#306bb6',S:'#c19718',P:'#9359a7'}[a.atom[0]]||(ligand?'#e79231':'#7da7ae'));
    for(const [i,a] of projected.entries()){
      for(const b of projected.slice(i+1)){
        if(!ligand&&a.residue!==b.residue)continue;
        if(Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z)>1.94*scale)continue;
        for(const end of [a,b]){
          ctx.beginPath();ctx.moveTo(end.x,end.y);ctx.lineTo((a.x+b.x)/2,(a.y+b.y)/2);
          ctx.strokeStyle=color(end);ctx.lineWidth=ligand?17:8;ctx.stroke();
        }
      }
    }
    for(const a of projected){
      const size=ligand?15:7;
      ctx.fillStyle=color(a);ctx.beginPath();ctx.arc(a.x,a.y,size,0,Math.PI*2);ctx.fill();
      ctx.fillStyle='#ffffff99';ctx.beginPath();ctx.arc(a.x-size/3,a.y-size/3,size/4,0,Math.PI*2);ctx.fill();
    }
  }
  draw(neighbors,false);draw(pose,true);
  ctx.fillStyle='#16354b';ctx.font='bold 34px Arial';ctx.textAlign='center';
  const qc=validation.rmsd[0];
  const quality=qc==null?'no redocking validation':qc>2?'failed redocking QC':'exploratory';
  ctx.fillText('Vina score   '+best.toFixed(2)+' kcal/mol   ·   '+quality,720,1290);
  ctx.font='27px Arial';
  ctx.fillText('Ligand carbon: orange    /    Pocket carbon: teal    /    O: red    /    N: blue',720,1350);
  return canvas;
}
