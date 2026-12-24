'use strict';

// Retrieve only target identifiers and DGIdb molecule names, never expression profiles.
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

function pocketFromPdb(pdb,chain,accession,pocketCode){
  const valid=pdb.split('\n').some(line=>{
    const ref=line.split(/\s+/);
    return ref[0]==='DBREF'&&ref[2]===chain&&ref[5]==='UNP'&&ref[6]===accession;
  });
  if(!valid)throw Error('Missing matching UniProt chain reference');
  const atoms=structureAtoms(pdb.split('ENDMDL')[0]).filter(a=>a.chain===chain);
  const target=atoms.filter(a=>a.line.startsWith('ATOM'));
  if(new Set(target.map(a=>a.residue)).size<50)throw Error('Insufficient receptor coverage');
  const exclude=new Set('BOG BNG BHG LDA LMT DDM DMU OG NG NGC C8E C10 C12 CHS P6G 1PE PE4 PE5 12P HEM HEC HEA HEB HEO FAD FMN NAD NAP NAI NDP COA PLP SAM SAH GSH GSS ATP ADP AMP GDP GTP HOH WAT DOD GOL SO4 PEG EDO NAG BMA MAN FUC GLC GAL PGE PG4 FME MSE HEP MES TRS ACT PO4 MPD EPE BME DMS'.split(' '));
  const bound=new Map();
  for(const atom of atoms){
    if(!atom.line.startsWith('HETATM')||exclude.has(atom.name)||(pocketCode&&atom.name!==pocketCode))continue;
    if(!bound.has(atom.residue))bound.set(atom.residue,[]);
    bound.get(atom.residue).push(atom);
  }
  for(const [residue,group] of [...bound].sort((a,b)=>b[1].length-a[1].length)){
    if(group.length<10||group.length>70||group.filter(a=>a.atom.startsWith('C')).length<5)continue;
    const contacts=residueContacts(target,group).filter(([,d])=>d<5);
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
    const missing=pdb.split('\n').filter(l=>/^REMARK 465\s+(?:\d+\s+)?\w{3}\s+\S\s*-?\d/.test(l)&&l[19]===chain)
      .map(l=>l.slice(15,27).trim().replace(/\s+/g,' '));
    return {nativeLigand,resolution,missing,protein:target.map(a=>a.line).join('\n')+'\nTER\nEND\n',center,residue,chain};
  }
  throw Error('No eligible co-crystal pocket');
}

async function resolvePocket(accession,cache,report,taxon,pocketCode){
  const local=pocketCode?null:cache.proteins[accession];
  let choices=local?[local]:[];
  if(!local){
    let result;
    try{result=await structureRequest('https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/'+accession,'json');}
    catch(error){
      report('PDBe unavailable: '+error.message+'; trying UniProt PDB cross-references');
      const entry=await structureRequest('https://rest.uniprot.org/uniprotkb/'+accession+'.json','json');
      const refs=(entry.uniProtKBCrossReferences||[]).filter(x=>x.database==='PDB');
      result={[accession]:refs.flatMap(x=>{const props=Object.fromEntries(x.properties.map(p=>[p.key,p.value]));return (props.Chains||'').split(',').flatMap(v=>v.split('=')[0].trim().split('/').filter(Boolean).map(chain_id=>({pdb_id:x.id,chain_id,tax_id:taxon,experimental_method:props.Method==='X-ray'?'X-ray diffraction':props.Method,resolution:parseFloat(props.Resolution)})));})};
    }
    const seen=new Set();
    // PDBe's coverage-first list may contain only one domain. Also try
    // high-resolution structures of other domains before exhausting the limit.
    const all=result[accession]||[];
    const sharp=all.slice().sort((a,b)=>(a.resolution||99)-(b.resolution||99));
    for(const item of sharp.flatMap((entry,i)=>[entry,all[i]])){
      if((item.tax_id!=null&&Number(item.tax_id)!==taxon)||item.experimental_method!=='X-ray diffraction'||!(item.resolution>0&&item.resolution<=3.2))continue;
      const key=item.pdb_id+':'+item.chain_id;
      if(seen.has(key)||!/^[a-z0-9]{4}$/i.test(item.pdb_id))continue;
      choices.push(item);
      seen.add(key);
      if(choices.length===8)break;
    }
  }
  for(const record of choices){
    const pdb=record.pdb_id.toUpperCase();
    try{
      let text=record.text;
      if(!text){try{text=await structureRequest('https://files.rcsb.org/download/'+pdb+'.pdb');}
      catch(error){report('RCSB file unavailable: '+error.message+'; trying PDBe archive');text=await structureRequest('https://www.ebi.ac.uk/pdbe/entry-files/download/pdb'+pdb.toLowerCase()+'.ent');}}
      return {...pocketFromPdb(text,record.chain_id,accession,pocketCode),pdb,accession,raw:text,local:!!record.text,retrieved:record.text?sourceDate(record.retrieved):new Date().toISOString().slice(0,10)};
    }catch(error){report(pdb+' '+record.chain_id+' · '+error.message);}
  }
  throw Error('No eligible co-crystal pocket among the screened structures');
}

function validateConformer(sdf){
  const lines=sdf.split(/\r?\n/);
  if(!/^\d+$/.test(lines[0])||!lines[1]?.includes('3D')||!lines[3]?.includes('V2000'))throw Error('Missing PubChem 3D conformer');
  const n=Number(lines[3].slice(0,3)),m=Number(lines[3].slice(3,6));
  const elements=lines.slice(4,4+n).map(line=>line.slice(31,34).trim());
  const heavy=elements.filter(e=>e!=='H').length;
  if(!elements.includes('C')||heavy<6||heavy>55||elements.some(e=>!['C','H','N','O','S','P','F','Cl','Br','I'].includes(e)))throw Error('Unsupported size or elements');
  const graph=Array.from({length:n+1},()=>[]);
  for(const line of lines.slice(4+n,4+n+m)){
    const a=Number(line.slice(0,3)),b=Number(line.slice(3,6));
    graph[a].push(b);
    graph[b].push(a);
  }
  const seen=new Set([1]);
  for(const i of seen)for(const j of graph[i])seen.add(j);
  if(seen.size!==n)throw Error('Multiple components');
  return lines[0];
}

function runVina(config){
  return new Promise((resolve,reject)=>{
    const worker=new Worker('docking/worker.js');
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
  const rows=[],runs=[];
  const taxon=opts.taxon;
  if(![9606,10090].includes(taxon))throw Error('Choose a human or mouse receptor.');
  const gene=hubs[0];
  let accession=taxon===9606?uniprot[gene]:null;
  if(!accession){
    outputs.progress('UniProt · '+gene);
    const query=new URLSearchParams({query:'(gene_exact:'+gene+') AND (organism_id:'+taxon+') AND (reviewed:true)',fields:'accession,gene_names,organism_id',format:'json',size:'10'});
    const responseData=await structureRequest('https://rest.uniprot.org/uniprotkb/search?'+query,'json');
    const exact=responseData.results.filter(x=>x.organism.taxonId===taxon&&x.genes?.some(g=>g.geneName?.value.toUpperCase()===gene));
    if(exact.length!==1)throw Error('UniProt · '+gene+' · '+taxon+' · '+exact.length+' reviewed matches. Check the primary symbol and species.');
    accession=exact[0].primaryAccession;
  }
  const byTarget=[{gene,accession,drugs:[opts.manualLigand]}];
  const budget=opts.dockFull?0:100000;
  const start=Date.now();
  for(const {gene,accession,drugs} of byTarget){
    if(runs.length>=opts.pairLimit)break;
    outputs.progress(lng('匹配结构和共晶口袋 · ','Matching structure and pocket · ')+gene);
    let structure;
    try{
      structure=await resolvePocket(accession,cache,detail=>audit.push([gene,'','skip',detail]),taxon,opts.pocketCode);
    }catch(error){
      audit.push([gene,'','skip',error.message]);
      continue;
    }
    const {protein,pdb,chain,residue,center}=structure;
    for(const drug of drugs.slice(0,6)){
      outputs.progress(lng('准备配体 · ','Preparing ligand · ')+gene+' / '+drug);
      try{
        const sdf=cache.drugs[drug]||await structureRequest('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/'+(/^\d+$/.test(drug)?'cid/':'name/')+encodeURIComponent(drug)+'/SDF?record_type=3d');
        const cid=validateConformer(sdf);
        const config={center,box:24,exhaustiveness:8,seed:2026,poses:9,budget};
        outputs.progress('AutoDock Vina · '+gene+' / '+drug+' · '+pdb);
        const result=await runVina({protein,sdf,...config});
        const label='PDB '+pdb+' chain '+chain+' / '+residue+' / PubChem CID '+cid;
        const scores=parseVinaPoses(result.poses,{dockDrug:drug,dockTarget:gene,dockSource:label});
        const pose=structureAtoms(result.poses.split('ENDMDL')[0]);
        if(!pose.length)throw Error('No ligand coordinates');
        const contacts=residueContacts(structureAtoms(protein),pose).slice(0,12);
        const path='docking/'+gene+'-'+pdb+'-'+cid+'/';
        const record={dataset:gene+"-"+taxon,taxon,gene,drug,pdb,chain,residue,accession,cid,config,
          resolution_A:structure.resolution,missing_residues_REMARK465:structure.missing,
          pocket:'Centroid of co-crystal ligand heavy atoms with ≥4 contacting residues within 5 Å',
          pdbRetrieval:structure.retrieved,pdbRead:new Date().toISOString(),
          structureURL:'https://files.rcsb.org/download/'+pdb+'.pdb',
          sdfURL:'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/'+cid+'/SDF?record_type=3d',
          cachedStructure:structure.local,cachedLigand:!!cache.drugs[drug]};
        outputs.resources?.('PDB',pdb+' chain '+chain,structure.retrieved);
        outputs.resources?.('PubChem','CID '+cid,cache.drugs[drug]?cache.drugRetrieved?.[drug]:new Date().toISOString());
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
        outputs.progress(lng('共晶配体重对接质控 · ','Native ligand redocking · ')+pdb);
        const validation=await redockPocket(structure,config,folder);
        record.redocking=validation;
        folder.file('parameters.json',JSON.stringify(record,null,2));
        folder.file('preparation.log',result.log);
        folder.file('nearest-residues.tsv',asTsv([['residue','min_heavy_atom_distance_angstrom'],...contacts]));
        runs.push({protein,gene,drug,record,validation,label,contacts,pose,best:scores[0].energy,center});
        rows.push(...scores);
        audit.push([gene,drug,'completed',label]);
        break;
      }catch(error){
        audit.push([gene,drug,'skip',error.message]);
        if(/worker|wasm/i.test(error.message))break;
      }
    }
  }
  outputs.tsv('docking-audit',audit);
  if(!rows.length){
    throw Error(audit.slice(1).reverse().slice(0,3).map(row=>row[3]).join(' · ')||'No eligible pocket or 3D ligand');
  }
  outputs.tsv('docking-QC',[['dataset','target','drug','PDB','chain','resolution_A','missing_REMARK465','CID','pocket_ligand','center_A','box_A','exhaustiveness','seed','budget','retrieved','read_at','top_pose_RMSD_A','min_RMSD_A','validation'],
    ...runs.map(({record:v,validation:t})=>[v.dataset,v.gene,v.drug,v.pdb,v.chain,v.resolution_A,v.missing_residues_REMARK465.join(', ')||'none reported',v.cid,v.residue,v.config.center.join(', '),v.config.box,v.config.exhaustiveness,v.config.seed,v.config.budget||'standard',v.pdbRetrieval,v.pdbRead,t.rmsd[0]??'NA',t.rmsd.length?Math.min(...t.rmsd):'NA',t.detail])]);
  const charts=runs.map(run=>({label:run.gene+' / '+run.drug,canvas:dockingContacts(run),pocket:pocketView(run)}));
  const description=runs.map(x=>(x.validation.rmsd[0]==null?'Unvalidated pocket. ':x.validation.rmsd[0]>2?'Pocket QC failed (top-pose RMSD > 2 Å). Exclude this score from interpretation. ':'')+x.gene+' with '+x.drug+' ('+x.label+', resolution '+x.record.resolution_A+' Å, '+x.record.missing_residues_REMARK465.length+' missing residues reported for the chain, center '+x.center.join(', ')+' Å, best score '+x.best.toFixed(3)+' kcal/mol). '+x.validation.detail).join(' ');
  return {rows,charts,description,methods:'We investigated the user-selected '+(taxon===9606?'human':'mouse')+' receptor and ligand. Reviewed UniProt accessions were checked against the PDB chain. We centered a 24 Å cube on a bound organic ligand selected after excluding common additives and cofactors, contacting at least four chain residues within 5 Å. We removed waters, other chains and heteroatoms. Open Babel 3.1.1 prepared the rigid chain and a PubChem 3D conformer at nominal pH 7.4 with Gasteiger charges. Single-threaded AutoDock Vina 1.2.7 used seed 2026, exhaustiveness 8, up to nine modes and '+(budget?'100,000 evaluations per search.':'its standard search budget.')+' We redocked the native co-crystal ligand in the same box and evaluated heavy-atom RMSD by atom identity in the receptor frame without superposition or symmetry correction. All scores were exploratory.'};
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
