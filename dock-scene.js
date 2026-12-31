'use strict';

// Recover the input SDF graph before applying Vina coordinates. Open Babel
// may reorder atoms, but Vina preserves the prepared heavy-atom serials.
const DockScene = (() => {
  const script = `# Run from this directory with @view.pml
load clean.pdb, rec
load pose.pdb, lig
hide everything
bg_color white
set opaque_background, on
set orthoscopic, on
set depth_cue, off
set antialias, 1
set ray_shadows, off
set specular, 0.22
set ambient, 0.50
set_color pale_blue, [0.66, 0.80, 0.87]
set_color sea_green, [0.21, 0.59, 0.60]
set_color amber_ligand, [0.97, 0.55, 0.07]
set cartoon_fancy_helices, on
set cartoon_smooth_loops, on
dss rec
show cartoon, rec
color pale_blue, rec
select site_res, byres (rec within 4.5 of lig)
show sticks, lig
color amber_ligand, lig and elem C
color red, lig and elem O
color marine, lig and elem N
color yelloworange, lig and elem S
color violet, lig and elem P
color green, lig and elem F+Cl+Br+I
set stick_radius, 0.26, lig
deselect
orient rec
zoom rec or lig, 3
png overview.png, 2400, 1800, dpi=300, ray=1
set cartoon_color, pale_blue, rec
set cartoon_transparency, 0.70, rec
show sticks, site_res
set stick_radius, 0.15, site_res
color sea_green, site_res and elem C
color marine, site_res and elem N
color red, site_res and elem O
color yelloworange, site_res and elem S
orient lig
turn x, -38
zoom lig, 5
clip slab, 32, lig
deselect
png pocket.png, 2400, 1800, dpi=300, ray=1
`;
  function atomicSymbol(atom) {
    const type = atom.line.slice(77).trim();
    return ({A:'C',OA:'O',NA:'N',SA:'S',Br:'Br',Cl:'Cl',BR:'Br',CL:'Cl'})[type] || type;
  }

  function matchPose(sdf, prepared, pose) {
    const lines = sdf.split(/\r?\n/);
    const count = +lines[3].slice(0,3);
    const nBonds = +lines[3].slice(3,6);
    const original = lines.slice(4,4+count).map(line => ({
      element:line.slice(31,34).trim(),
      xyz:[0,10,20].map(j=>Number(line.slice(j,j+10)))
    }));
    const byId = new Map(pose.map(a=>[+a.line.slice(6,11), a]));
    const atoms = structureAtoms(prepared);
    const idMap = new Map();
    if (atoms.length !== pose.length || byId.size !== pose.length) throw Error('Inconsistent pose atom count');
    for (const atom of atoms) {
      const id = +atom.line.slice(6,11);
      const docked = byId.get(id);
      const element = atomicSymbol(atom);
      if (!docked || atomicSymbol(docked)!==element || docked.atom!==atom.atom) throw Error('Ligand atom identity mismatch');
      const j = original.findIndex(a=>a.element===element && a.xyz.every((x,k)=>Math.abs(x-atom.xyz[k])<.002));
      if (j<0 || idMap.has(j+1)) throw Error('Ligand could not be matched to the input SDF');
      idMap.set(j+1,id);
      docked.element=element;
    }
    const bonds=[];
    for (const line of lines.slice(4+count,4+count+nBonds)) {
      const a=idMap.get(+line.slice(0,3)), b=idMap.get(+line.slice(3,6));
      if (a && b) bonds.push([a,b]);
    }
    if (bonds.length < pose.length-1) throw Error('Incomplete ligand connectivity');
    const serial = n=>String(n).padStart(5);
    const rows = pose.map(a=>'HETATM'+a.line.slice(6,16)+' LIG L   1    '+a.line.slice(30,54)+'  1.00  0.00          '+a.element.padStart(2));
    for (const [a,b] of bonds) rows.push('CONECT'+serial(a)+serial(b));
    return {pdb:rows.join('\n')+'\nEND\n',bonds};
  }

  async function fingerprint(protein, pdb) {
    const input=new TextEncoder().encode([protein,pdb,script].join('\n'));
    const bytes=await crypto.subtle.digest('SHA-256',input);
    return Array.from(new Uint8Array(bytes),b=>b.toString(16).padStart(2,'0')).join('');
  }
  // Match a PyMOL render only to the same receptor, pose, graph and script.
  async function prepare(protein, matched, folder) {
    folder.file('pose.pdb',matched.pdb);
    folder.file('view.pml',script);
    const key=await fingerprint(protein,matched.pdb);
    const view={key,bonds:matched.bonds,source:'Browser projection'};
    if (!rendered[key]) return view;
    try {
      const file=await fetch('docking/portraits/'+key+'.png',{signal:AbortSignal.timeout(12000)});
      if (!file.ok) return view;
      const bytes=await file.arrayBuffer();
      const digest=await crypto.subtle.digest('SHA-256',bytes);
      if (Array.from(new Uint8Array(digest),b=>b.toString(16).padStart(2,'0')).join('')!==rendered[key]) return view;
      const blob=new Blob([bytes],{type:'image/png'});
      view.image=await createImageBitmap(blob);
      view.source='PyMOL 3.2.0a';
      folder.file('pocket.png',bytes);
    } catch { /* The same coordinates are available for the offline viewer. */ }
    return view;
  }
  const rendered = {
    '9f18403f79f8178aaf3db0b4eb09cc01fab71303cbe428c4072181283d849e71':'4251a90647c70dcc64b93196c81cc5f7606ed3cf9325903845882c5b94f419c0',
    'f75807f839c448526535c299f268c3de06c22f578bb9f9eafd3bcb43f355e638':'98219b3cc9bdf1ac5ece8023c3ef4e924ab7074717f27bf004dfc1f44b4b207f',
    '768db29eebbb6dbcce318fde6408f58a147e98070076bc3b5ceb0ed119c4092c':'039d7690fdb685f0968588cd5ce9bc7e70b645f48b3ce946e5632772c8aab9bf',
    '41442271bd0c6f24952f731cbe80c960e3abc41e44b6831da4fbfd827788f95b':'e5b39a33921b28a571e0d12e08bdd5b4256e95ed1128fd31eae04d0da7759ca6'
  };

  function projection(ctx,run) {
    const {pose,contacts}=run;
    const ids=new Set(contacts.filter(([,d])=>d<=4.5).map(([id])=>id));
    const neighbors=structureAtoms(run.protein).filter(a=>ids.has(a.residue));
    // Select an orthographic view with little superposition between ligand atoms.
    const center=[0,1,2].map(j=>avg(pose.map(a=>a.xyz[j])));
    let best=-Infinity,project;
    for(let i=0;i<48;i++){
      const a=i*2.399963,b=Math.acos(1-2*(i+.5)/48);
      const view=atom=>{
        const [x,y,z]=atom.xyz.map((v,k)=>v-center[k]);
        const u=x*Math.cos(a)-y*Math.sin(a),v=x*Math.sin(a)+y*Math.cos(a);
        return {...atom,x:u,y:v*Math.cos(b)-z*Math.sin(b),z:v*Math.sin(b)+z*Math.cos(b)};
      };
      const points=pose.map(view);
      let score=0;
      for(const [j,p] of points.entries())for(const q of points.slice(j+1)){
        score+=Math.min(1.7,Math.hypot(p.x-q.x,p.y-q.y));
      }
      if(score>best){best=score;project=view;}
    }
    const atoms=[...neighbors,...pose].map(project);
    const scale=Math.min(502/Math.max(1,...atoms.map(a=>Math.abs(a.x))),385/Math.max(1,...atoms.map(a=>Math.abs(a.y))));
    const colors={O:'#dc4937',N:'#2a68cb',S:'#ddb230',P:'#9265a8',F:'#459350',Cl:'#489251',Br:'#9e4c40',I:'#854aa2'};
    for(const a of atoms){
      a.x=560+a.x*scale;
      a.y=632-a.y*scale;
      a.color=colors[a.element||a.atom[0]]||(a.element?'#f49918':'#499da3');
      a.size=a.element?16:9;
    }
    const marks=[];
    function cylinder(a,b) {
      const middle={x:(a.x+b.x)/2,y:(a.y+b.y)/2};
      for (const p of [a,b]) {
        const size=p.size*.9;
        const angle=Math.atan2(p.y-middle.y,p.x-middle.x);
        const dx=size*Math.sin(angle),dy=-size*Math.cos(angle);
        marks.push({z:(3*p.z+a.z+b.z)/5,draw(){
          const g=ctx.createLinearGradient(p.x-dx,p.y-dy,p.x+dx,p.y+dy);
          g.addColorStop(0,'#2d4253');
          g.addColorStop(.35,p.color);
          g.addColorStop(.68,p.color);
          g.addColorStop(1,'#eeeef1');
          ctx.strokeStyle=g;
          ctx.lineWidth=size*2;
          ctx.lineCap='round';
          ctx.beginPath();ctx.moveTo(p.x,p.y);ctx.lineTo(middle.x,middle.y);ctx.stroke();
        }});
      }
    }
    const byId=new Map(atoms.slice(neighbors.length).map(p=>[+p.line.slice(6,11),p]));
    for (const [a,b] of run.view.bonds) cylinder(byId.get(a),byId.get(b));
    // Receptor segments are a geometric guide within a residue only.
    const residues=atoms.slice(0,neighbors.length);
    for(const [i,p] of residues.entries()) for(const q of residues.slice(i+1)){
      if (p.residue!==q.residue) continue;
      const d=Math.hypot(...p.xyz.map((x,j)=>x-q.xyz[j]));
      if (d>=1.1 && d<=(p.atom[0]==='S'||q.atom[0]==='S'?1.93:1.75)) cylinder(p,q);
    }
    for (const p of atoms) marks.push({z:p.z,draw(){
      const g=ctx.createLinearGradient(p.x,p.y-p.size,p.x,p.y+p.size);
      g.addColorStop(0,'#f8fbff');
      g.addColorStop(.36,p.color);
      g.addColorStop(.71,p.color);
      g.addColorStop(1,'#263f52');
      ctx.fillStyle=g;
      ctx.beginPath();ctx.arc(p.x,p.y,p.size,0,Math.PI*2);ctx.fill();
    }});
    for(const mark of marks.sort((a,b)=>a.z-b.z))mark.draw();
  }

  function panel(run) {
    const {view,record,contacts,best,gene}=run;
    const canvas=document.createElement('canvas');
    canvas.width=1664;
    canvas.height=1220;
    canvas.setAttribute('aria-label',gene+' · '+record.ligandName+' · '+view.source);
    const ctx=figureContext(canvas);
    vectorScenes.get(canvas).fixedColors=true;
    const ink='#203547',muted='#526978',teal='#146a70';
    function text(value,x,y,size,color=ink,bold=false,max=1540,align='left'){
      ctx.fillStyle=color;
      ctx.font=(bold?'bold ':'')+size+'px Arial';
      ctx.textAlign=align;
      ctx.fillText(value,x,y,max);
    }
    ctx.fillStyle='white';
    ctx.fillRect(0,0,canvas.width,canvas.height);
    text(gene+'  /  '+record.ligandName,50,73,53,ink,true,1090);
    text(best.toFixed(3)+' kcal/mol',1610,73,45,teal,true,432,'right');
    text('PDB '+record.pdb+' · '+record.chain+'     /     CID '+record.cid+'     /     '+view.source,50,138,36,muted);
    if (view.image) {
      ctx.drawImage(view.image,0,207,1120,840);
      const copy=document.createElement('canvas');
      copy.width=view.image.width;copy.height=view.image.height;
      copy.getContext('2d').drawImage(view.image,0,0);
      vectorScenes.get(canvas).nodes.push('<image x="0" y="207" width="1120" height="840" href="'+copy.toDataURL('image/png')+'"/>');
      copy.width=0;
    } else projection(ctx,run);
    text('Closest residues',1130,284,44,ink,true,488);
    text('Min. distance (Å)',1130,339,35,muted);
    const nearby=contacts.filter(([,d])=>d<=4.5).slice(0,7);
    if(!nearby.length) text('None within 4.5 Å',1130,422,34,muted);
    nearby.forEach(([residue,d],i)=>{
      const y=431+81*i;
      text(residue,1130,y,36,ink,true,336);
      text(d.toFixed(2),1610,y,37,teal,true,138,'right');
      ctx.fillStyle='#d5e0e6';
      ctx.fillRect(1130,y+23,480,2);
    });
    text('Carbon atoms    ·    Ligand in amber    /    Receptor in teal',50,1108,33,ink,true);
    text('Top pose  ·  '+DockTables.review(run,false),50,1176,35,muted,true,1550);
    return canvas;
  }

  return {script,matchPose,fingerprint,prepare,panel};
})();
