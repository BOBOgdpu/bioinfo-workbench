// Exploratory placement against a rigid PDB asymmetric unit. Uses structureAtoms from auto-dock.js.
function predictMetalSites(pdbText, accession, ion) {
  const profiles = {
    'Cu+': {element: 'CU', lengths: {HIS: 2.00, CYS: 2.25, MET: 2.35}},
    'Cu2+': {element: 'CU', lengths: {HIS: 2.00, CYS: 2.20, ASP: 1.98, GLU: 1.98}},
    'Zn2+': {element: 'ZN', lengths: {HIS: 2.05, CYS: 2.32, ASP: 2.05, GLU: 2.05}}
  };
  if (!Object.hasOwn(profiles, ion)) throw Error('Specify Cu+, Cu2+ or Zn2+ explicitly.');
  const {element, lengths} = profiles[ion];
  const parameters = {
    ion, donorDistances_A: lengths, distanceTolerance_A: 0.30,
    maxAngleError_deg: 25, minAttachmentAngle_deg: 85,
    minNonDonor_A: 2.45, minCarbon_A: 2.75, minSiteSeparation_A: 1.5,
    observedContact_A: 2.8, samplingStep_deg: 10, disulfideCutoff_A: 2.3
  };
  const methods = 'Exploratory rigid-receptor metal-site geometry search (' + ion + '). ' +
    'Candidate centers were sampled around side-chain donor pairs on UniProt-matched chains in the first PDB model (alternate locations blank/A). ' +
    'Water and donors contacting a deposited ion of the requested element were excluded from placement. Steric checks included all chains and non-water heteroatoms. ' +
    'The search used one donor per residue, heuristic target distances (±0.30 Å), and pairwise angles within 25° of ' +
    ({'Cu+': 'linear, trigonal planar or tetrahedral', 'Cu2+': 'square-planar equatorial', 'Zn2+': 'tetrahedral'})[ion] +
    ' geometry. Sites were ordered by shell completeness, donor count and normalized distance/angular deviations. ' +
    'Partial shells are underdetermined. Inter-chain contacts may reflect crystal packing. Deposited ions are listed separately without inferring oxidation state. ' +
    'The screen does not model protonation, solvation, redox chemistry, relaxation or binding free energies.';
  const references = ['A database overview of metal-coordination distances in metalloproteins. Acta Cryst D (2024). doi:10.1107/S2059798324003152.'];
  if (ion.startsWith('Cu')) references.push('Redox processes in Cu-binding proteins. Chem Soc Rev (2023). doi:10.1039/D3CS00443K.');
  const model = pdbText.split('ENDMDL')[0];
  const matched = new Set(model.split(/\r?\n/).filter(line => line.startsWith('DBREF '))
    .map(line => line.split(/\s+/)).filter(row => row[5] === 'UNP' && row[6] === accession)
    .map(row => row[2]));
  if (!matched.size) throw Error('No matching UniProt DBREF for metal-site search.');
  const atoms = structureAtoms(model).filter(atom => !['HOH','WAT','DOD'].includes(atom.name) &&
    (!atom.line.slice(54,60).trim() || Number(atom.line.slice(54,60)) > 0));
  const receptor = atoms.filter(atom => atom.line.startsWith('ATOM') && matched.has(atom.chain));
  if (!receptor.length) throw Error('No receptor coordinates on matching chains.');
  const chains = [...new Set(receptor.map(atom => atom.chain))];
  const protein = receptor.map(atom => atom.line).join('\n') + '\nEND\n';
  const sub = (a,b) => a.map((v,i) => v-b[i]);
  const dot = (a,b) => a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
  const cross = ([x,y,z],[u,v,w]) => [y*w-z*v,z*u-x*w,x*v-y*u];
  const unit = a => { const length = Math.hypot(...a); return a.map(x => x/length); };
  const angle = (a,b) => Math.acos(Math.max(-1, Math.min(1, dot(unit(a),unit(b))))) * 180/Math.PI;
  const distance = (a,b) => Math.hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2]);
  const observed = [];
  for (const atom of atoms) {
    if (!atom.line.startsWith('HETATM')) continue;
    const label = atom.line.slice(76,78).trim().toUpperCase() || atom.atom;
    if (label !== element) continue;
    const donors = receptor.filter(a => /^[NOS]/.test(a.atom))
      .map(a => ({atom: a, distance: distance(a.xyz,atom.xyz)}))
      .filter(contact => contact.distance <= parameters.observedContact_A);
    if (donors.length) observed.push({xyz: atom.xyz, residue: atom.residue, element, donors});
  }
  const donorAtoms = {HIS: ['ND1','NE2'], CYS: ['SG'], MET: ['SD'], ASP: ['OD1','OD2'], GLU: ['OE1','OE2']};
  const sulfurs = atoms.filter(a => a.name === 'CYS' && a.atom === 'SG');
  const boundDonors = new Set(observed.flatMap(site => site.donors.map(contact => contact.atom)));
  const donors = receptor.filter(a => lengths[a.name] && donorAtoms[a.name].includes(a.atom))
    .filter(a => !boundDonors.has(a))
    .filter(a => a.name !== 'CYS' || !sulfurs.some(b => b !== a && distance(a.xyz,b.xyz) < parameters.disulfideCutoff_A));
  const donorSet = new Set(donors);
  const candidates = new Map();
  function evaluate(xyz, nearby) {
    const contacts = [];
    const residues = new Set();
    let square = 0;
    for (const atom of nearby) {
      const d = distance(xyz,atom.xyz);
      if (d > 3) continue;
      const error = d-lengths[atom.name];
      if (donorSet.has(atom) && Math.abs(error) <= parameters.distanceTolerance_A) {
        if (residues.has(atom.residue) || contacts.length === 4) return;
        residues.add(atom.residue);
        contacts.push({atom, distance: d});
        square += error*error;
      } else if (d < (atom.atom[0] === 'C' ? parameters.minCarbon_A : parameters.minNonDonor_A)) return;
    }
    const n = contacts.length;
    if (n < 2) return;
    const angles = [];
    const trans = Array(n).fill(0);
    for (const [i,{atom}] of contacts.entries()) {
      const attachment = sub(xyz,atom.xyz);
      for (const b of nearby) {
        if (b !== atom && b.residue === atom.residue && distance(b.xyz,atom.xyz) < 1.95 &&
            angle(attachment,sub(b.xyz,atom.xyz)) < parameters.minAttachmentAngle_deg) return;
      }
      for (let j = 0; j < i; j++) {
        const value = angle(attachment,sub(xyz,contacts[j].atom.xyz));
        angles.push(value);
        if (value > 135) { trans[i]++; trans[j]++; }
      }
    }
    // A square-planar shell has one trans partner per donor, a three-donor fragment one trans pair.
    if (ion === 'Cu2+' && n >= 3 && (trans.some(count => count > 1) ||
        trans.reduce((a,b) => a+b,0) !== 2*(n-2))) return;
    const target = ion === 'Cu+' ? [0,0,180,120,109.47][n] : 109.47;
    const errors = angles.map(a => a - (ion === 'Cu2+' ? (a > 135 ? 180 : 90) : target));
    if (errors.some(e => !Number.isFinite(e) || Math.abs(e) > parameters.maxAngleError_deg)) return;
    const distanceRmsd = Math.sqrt(square/n);
    const angleRmsd = Math.sqrt(errors.reduce((sum,e) => sum+e*e,0)/errors.length);
    const deviation = Math.hypot(distanceRmsd/parameters.distanceTolerance_A, angleRmsd/parameters.maxAngleError_deg);
    const key = contacts.map(({atom}) => atom.residue+':'+atom.atom).sort().join('|');
    if (candidates.has(key) && candidates.get(key).deviation <= deviation) return;
    const geometry = ion === 'Cu2+' ? 'square-planar equatorial' : ion === 'Cu+' && n < 4 ?
      (n === 2 ? 'linear' : 'trigonal planar') : 'tetrahedral';
    candidates.set(key, {xyz, donors: contacts, geometry, distanceRmsd, angleRmsd, deviation,
      complete: n === 4 || ion === 'Cu+', chains: [...new Set(contacts.map(c => c.atom.chain))]});
  }
  for (let i = 0; i < donors.length; i++) {
    const a = donors[i];
    let nearby;
    for (let j = 0; j < i; j++) {
      const b = donors[j];
      if (a.residue === b.residue) continue;
      const d = distance(a.xyz,b.xyz);
      const r = lengths[a.name], s = lengths[b.name];
      if (d < 2.2 || d > r+s+2*parameters.distanceTolerance_A) continue;
      if (!nearby) nearby = atoms.filter(atom => distance(atom.xyz,a.xyz) < 8);
      // The intersection of two donor-centered spheres is a circle, or a point at tangency.
      const axis = unit(sub(b.xyz,a.xyz));
      const u = unit(cross(axis,Math.abs(axis[0]) < 0.8 ? [1,0,0] : [0,1,0]));
      const v = cross(axis,u);
      const along = (d*d+r*r-s*s)/(2*d);
      const center = a.xyz.map((x,k) => x+along*axis[k]);
      const radius = Math.sqrt(Math.max(0,r*r-along*along));
      evaluate(center,nearby);
      if (radius < 0.01) continue;
      for (let k = 0; k < 360; k += parameters.samplingStep_deg) {
        const t = k*Math.PI/180;
        evaluate(center.map((x,m) => x+radius*(u[m]*Math.cos(t)+v[m]*Math.sin(t))),nearby);
      }
    }
  }
  const sorted = [...candidates.values()].sort((a,b) => Number(b.complete)-Number(a.complete) ||
    b.donors.length-a.donors.length || a.deviation-b.deviation);
  const sites = [];
  for (const site of sorted) {
    if (!sites.some(other => distance(other.xyz,site.xyz) < parameters.minSiteSeparation_A)) sites.push(site);
  }
  return {sites, observed, methods, parameters, references, chains, donorCount: donors.length, protein};
}
