'use strict';

// Recognize free ions before any organic-ligand lookup. Never infer copper valence.
function metalInput(raw, valence) {
  const name = raw.normalize('NFKC').toUpperCase().replace(/[\s\[\]\^]/g,'').replace(/(?:离子|ION)$/,'');
  const ids = {'104815':'Cu+', '27099':'Cu2+', '32051':'Zn2+'};
  const cid = name.replace(/^CID:?/,'');
  if (Object.hasOwn(ids,cid)) return {ion:ids[cid]};
  if (['CU','COPPER','铜'].includes(name)) {
    return {choose:true, ion:['Cu+','Cu2+'].includes(valence) ? valence : ''};
  }
  if (/^(?:亚铜|一价铜|CUPROUS|(?:CU|COPPER|铜)(?:\+|1\+|\+1|\(I\)|\(1\+?\)))$/.test(name)) return {ion:'Cu+'};
  if (/^(?:二价铜|CUPRIC|(?:CU|COPPER|铜)(?:2\+|\+2|\+\+|\(II\)|\(2\+?\)))$/.test(name)) return {ion:'Cu2+'};
  if (/^(?:二价锌|(?:ZN|ZINC|锌)(?:2\+|\+2|\+\+|\(II\)|\(2\+?\))?)$/.test(name)) return {ion:'Zn2+'};
  if (/^(CU|ZN|FE|MG|MN|CD|CO|AG|AU|NI|AL|HG|PT|PB|CR|CA|NA|K|LI|BA|SR|PD|MO|V|RU|IR|RH|TI|OS|W|SE|AS|CS|RB|BE|Y|LA|GD|铝|铜|锌|钴|钙|钠|铁|镍|锰|镁|钾|银|金|COBALT|COPPER|ZINC|SODIUM|POTASSIUM|MAGNESIUM|CALCIUM|IRON|MANGANESE|NICKEL|SILVER|GOLD)(?:\([IVX0-9+]+\)|[0-9+-]*)$/.test(name)
      || /^(?:CU|ZN|COPPER|ZINC)(CL2?|SO4|SULFATE|CHLORIDE|O|NO3|ACETATE)$/.test(name)) return {unsupported:true};
  return null;
}

function bindMetalInputs(box) {
  const get = name => box.querySelector('[name="'+name+'"]');
  const guide = document.createElement('p');
  guide.className = 'subtle';
  guide.style.gridColumn = '1 / -1';
  guide.setAttribute('aria-live','polite');
  box.append(guide);
  function visible(name,show) {
    const input = get(name);
    input.disabled = !show;
    input.parentElement.hidden = !show;
  }
  function update() {
    const metal = metalInput(get('dockDrug').value,get('valence').value);
    for (const k of ['dockCut','pocketCode','full','dockFile','dockSource']) visible(k,!metal);
    visible('valence',!!metal?.choose);
    visible('metalPdb',!!metal && !metal.unsupported);
    guide.hidden = !metal;
    guide.textContent = !metal ? '' : metal.unsupported ?
      lng('当前金属搜索支持游离 Cu⁺、Cu²⁺、Zn²⁺。请核对元素、价态和配体形式。','Only free Cu+, Cu2+ and Zn2+ are supported. Verify the ion and oxidation state.') :
      !metal.ion ? lng('请选择铜的氧化态。两种价态使用不同的配位几何。','Select the oxidation state. The geometry depends on the copper ion.') :
      metal.ion+' · '+lng('金属配位搜索，按距离与夹角筛选。输出候选坐标、邻近残基和 PyMOL 文件，不计算 Vina 结合能。','Metal placement by distance and angle. Returns coordinates, neighboring residues and a PyMOL script. No Vina energy.');
  }
  get('dockDrug').oninput = update;
  get('valence').onchange = update;
  update();
}

async function metalStructure(identity, taxon, ion, selected, outputs) {
  const {symbol,accession} = identity;
  const audit = [['PDB','detail']];
  const report = detail => audit.push(['',detail]);
  if (selected && !/^[0-9][A-Z0-9]{3}$/.test(selected)) throw Error(lng('请核对四位 PDB ID。','Check the four-character PDB ID.'));
  const records = selected ? [{pdb_id:selected}] : identity.structures || await structureChoices(accession,taxon,report);
  const ids = new Set(records.map(x=>x.pdb_id.toUpperCase()));
  for (const pdb of ids) {
    outputs.progress(lng('核对受体并搜索配位位置 · ','Matching receptor and placing ions · ')+symbol+' / '+pdb+' / '+ion);
    try {
      const {text,url} = await downloadStructure(pdb,report);
      const screen = predictMetalSites(text,accession,ion);
      const resolution = text.match(/^REMARK\s+2 RESOLUTION\.\s+([\d.]+)\s+ANGSTROMS/m)?.[1];
      audit.push([pdb,'UniProt '+accession+' · chains '+screen.chains.join(', ')]);
      outputs.tsv('metal-structure-audit',audit);
      outputs.archive.file('metal/source.pdb',text);
      outputs.resources('PDB',pdb,url,new Date().toISOString());
      // Selection uses chain identity and availability, never a positive prediction.
      return {...screen,pdb,url,resolution:resolution||null};
    } catch (error) {
      audit.push([pdb,error.message]);
    }
  }
  throw Error(symbol+' / '+accession+' · '+lng('未取得与受体匹配的结构。可指定含该蛋白 UniProt DBREF 的 PDB ID。','No matching structure. Supply a PDB ID with a matching UniProt DBREF.')+' '+audit.slice(1).map(row=>row.join(' ')).join(' · '));
}

function metalPlot(symbol,ion,screen) {
  const {pdb,chains,sites,observed,donorCount} = screen;
  const shown = sites[0] || observed[0];
  const {canvas,ctx} = extraFigure('Metal coordination  ·  '+symbol+' / '+ion,
    'PDB '+pdb+'    ·    Chains '+chains.join(', ')+'    ·    '+donorCount+' eligible atoms    ·    Predictions: '+sites.length+'    ·    Deposited ions: '+observed.length);
  function label(value,x,y,size,color='#20354e',width=1260) {
    ctx.fillStyle=color;
    ctx.font=(size>32?'bold ':'')+size+'px Arial';
    ctx.fillText(value,x,y,width);
  }
  if (!shown) {
    label('No compatible site detected',720,525,50);
    label('No placement met the distance, angle and clash filters.',720,630,33);
    label('No deposited ion of this element was found within 2.8 Å of N, O or S.',720,700,31);
    label('A single conformation cannot exclude metal coordination.',720,890,30,'#47667b');
    return canvas;
  }
  const predicted = !!sites.length;
  label(predicted ? 'Candidate 1  ·  '+(shown.complete?'complete':'partial')+' '+shown.geometry+' geometry' : 'Deposited ion 1  ·  oxidation state unassigned',720,233,38);
  const contacts = shown.donors.slice().sort((a,b)=>a.distance-b.distance).slice(0,6);
  const n = contacts.length;
  // Contact schematic. Angles are listed in the tables.
  const cx=720, cy=722;
  function circle(x,y,r,fill) {
    ctx.fillStyle=fill;
    ctx.beginPath();ctx.arc(x,y,r,0,Math.PI*2);ctx.fill();
  }
  for (const [i,c] of contacts.entries()) {
    const angle = 2*Math.PI*i/n+(n===4?Math.PI/4:0);
    const dx=Math.cos(angle),dy=Math.sin(angle);
    const x=cx+350*dx,y=cy+320*dy;
    ctx.beginPath();ctx.setLineDash([12,10]);ctx.strokeStyle='#6990a6';ctx.lineWidth=4;
    ctx.moveTo(cx,cy);ctx.lineTo(x,y);ctx.stroke();ctx.setLineDash([]);
    circle(x,y,50,({N:'#2a6094',S:'#906313',O:'#ac4657'})[c.atom.atom[0]]);
    label(c.atom.atom,x,y+11,31,'#fff',90);
    label(c.atom.residue,cx+505*dx,cy+435*dy+13,34,'#1c3548',284);
    const tx=cx+202*dx,ty=cy+190*dy;
    ctx.fillStyle='#fff';ctx.fillRect(tx-62,ty-22,124,44);
    label(c.distance.toFixed(2)+' Å',tx,ty+10,29);
  }
  circle(cx,cy,85,ion.startsWith('Cu')?'#995126':'#44527a');
  label(predicted?ion:shown.element,cx,cy+14,43,'#fff',140);
  label(predicted?'Distance RMSD '+shown.distanceRmsd.toFixed(3)+' Å     ·     Angle RMSD '+shown.angleRmsd.toFixed(1)+'°':'Nearest protein contacts within 2.8 Å (up to six shown)',720,1280,32);
  label('Schematic contacts   ·   Distances in Å   ·   Angles are not to scale',720,1350,28,'#49647b');
  return canvas;
}

function exportMetalSites(screen,ion,outputs) {
  const {pdb,sites,observed,parameters,protein} = screen;
  const folder=outputs.archive.folder('metal');
  folder.file('clean.pdb',protein);
  folder.file('parameters.json',JSON.stringify({pdb,url:screen.url,resolution_A:screen.resolution,chains:screen.chains,
    ...parameters,method:screen.methods,references:screen.references},null,2));
  const table=[['id','origin','ion','geometry','shell','donors','distance_RMSD_A','angle_RMSD_deg','x_A','y_A','z_A']];
  const contacts=[['id','chain','residue','atom','distance_A']];
  const view=['load clean.pdb, receptor','hide everything','show cartoon, receptor','color lightblue, receptor','bg_color white','set cartoon_transparency, 0.3'];
  const centers=[];
  for (const [prefix,list] of [['candidate',sites],['deposited',observed]]) {
    for (const [i,site] of list.entries()) {
      const id=prefix+'_'+(i+1), predicted=prefix==='candidate';
      const xyz=site.xyz.map(v=>v.toFixed(3));
      const atomIds=[];
      for (const {atom,distance} of site.donors) {
        contacts.push([id,atom.chain,atom.residue,atom.atom,distance.toFixed(3)]);
        atomIds.push(Number(atom.line.slice(6,11)));
      }
      table.push([id,predicted?'predicted':site.residue,predicted?ion:site.element,site.geometry||'unassigned',
        predicted?(site.complete?'complete':'partial'):'observed',site.donors.length,
        predicted?site.distanceRmsd.toFixed(3):'',predicted?site.angleRmsd.toFixed(2):'',...xyz]);
      centers.push(id);
      view.push('pseudoatom '+id+', pos=['+xyz.join(',')+'], elem='+parameters.ion.slice(0,2),
        'show spheres, '+id,'set sphere_scale, 0.45, '+id,'color '+(predicted?'orange':'forest')+', '+id,
        'select '+id+'_shell, receptor and id '+atomIds.join('+'),
        'show sticks, byres '+id+'_shell','distance '+id+'_contacts, '+id+', '+id+'_shell, 3',
        'group site_'+id+', '+id+' '+id+'_contacts');
      if(centers.length>1)view.push('disable site_'+id);
    }
  }
  view.push('set dash_color, gray50','set label_color, black','zoom '+(centers.length?centers[0]+', 8':'receptor'));
  folder.file('view.pml',view.join('\n')+'\n');
  outputs.tsv('metal-sites',table);
  outputs.tsv('metal-contacts',contacts);
}

async function metalEvidence(input,ion,taxon,pdb,outputs) {
  if (![9606,10090].includes(taxon)) throw Error('Unsupported species');
  outputs.progress('UniProt · '+input);
  const local=await response('uniprot-pdb.json').then(r=>r.json()).catch(()=>({}));
  const identity=await receptorIdentity(input,taxon,local);
  const {symbol,accession}=identity;
  outputs.resources('UniProt',symbol+' · '+accession);
  const screen=await metalStructure(identity,taxon,ion,pdb,outputs);
  const {sites,observed,donorCount,chains,resolution}=screen;
  const n=sites.filter(s=>s.complete).length;
  exportMetalSites(screen,ion,outputs);
  const caption=sites.length?'First predicted center with protein contacts. The contact diagram shows measured model distances and schematic angles.':
    observed.length?'Contacts of the first deposited ion (up to six nearest atoms). The oxidation state was not inferred.':'No compatible placement in the screened structure.';
  await outputs.figure(metalPlot(symbol,ion,screen),'metal-coordination',caption);
  const source=symbol+' ('+accession+', taxon '+taxon+'), PDB '+screen.pdb+', chains '+chains.join(', ')+(resolution?', '+resolution+' Å':'');
  const first=sites[0]||observed[0];
  const contacts=first?.donors.slice(0,6).map(d=>d.atom.residue+' '+d.atom.atom+' ('+d.distance.toFixed(2)+' Å)').join(', ');
  const results=source+'. Eligible donor atoms: '+donorCount+'. Candidate positions for '+ion+': '+sites.length+
    ' ('+n+' complete, '+(sites.length-n)+' partial). Deposited ions of this element near protein donors: '+observed.length+'.'+
    (first?' Contacts for '+(sites.length?'candidate 1':'deposited ion 1')+': '+contacts+'.':'');
  const summary=lng(source+'。共 '+sites.length+' 个候选位置，其中 '+n+' 个符合完整几何，'+(sites.length-n)+' 个仅有部分配位。结构中另有 '+observed.length+' 个靠近蛋白供体的同元素离子。',results);
  const model=ion==='Cu+'?'linear, trigonal planar or tetrahedral':ion==='Cu2+'?'square-planar equatorial':'tetrahedral';
  const cites=screen.references.map((_,i)=>'['+(i+1)+']').join(' ');
  outputs.notes.push({references:screen.references,
    methods:'We searched a rigid, water-stripped PDB model for '+ion+' centers near pairs of side-chain donors on UniProt-matched chains. The heuristic screen required '+model+' geometry (distance tolerance 0.30 Å, angle tolerance 25°) and excluded steric clashes. Deposited ions were assessed separately. See the accompanying parameters.json for the complete rules and the following references for coordination chemistry '+cites+'.',
    results,discussion:'A single structure and partial contacts cannot establish binding or affinity. Solvation, redox chemistry and receptor relaxation remain unresolved.'});
  return {summary,parameters:screen.parameters};
}
