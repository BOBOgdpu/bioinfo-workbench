'use strict';

// Independent single-threaded programs. Exchange only PDBQT text files.
importScripts('obabel.js','vina-cpu.js');

async function loadAsset(name){
  const res=await fetch(name);
  if(!res.ok)throw Error(name+' · '+res.status);
  return res.arrayBuffer();
}

self.onmessage=async({data:{protein,sdf,nativeLigand,center,box,exhaustiveness,budget,seed,poses}})=>{
  const log=[];
  const settings={noInitialRun:true,print:line=>log.push(line),printErr:line=>log.push(line)};
  try{
    const [data,babel,binary]=await Promise.all(['obabel.data','obabel.wasm','vina-cpu.wasm'].map(loadAsset));
    async function prepare(text,format,rigid=false){
      const ob=await Webobabel({...settings,wasmBinary:new Uint8Array(babel),getPreloadedPackage:()=>data.slice(0)});
      ob.FS.writeFile('input.'+format,text);
      const rc=ob.callMain(['-i'+format,'input.'+format,'-opdbqt','-O','output.pdbqt','-p','7.4','--partialcharge','gasteiger',...rigid?['-xr']:[]]);
      if(rc)throw Error('Open Babel failed for '+format);
      const result=ob.FS.readFile('output.pdbqt',{encoding:'utf8'});
      if(!/^(ATOM|HETATM)/m.test(result)||/NaN|Infinity/i.test(result))throw Error('Invalid PDBQT for '+format);
      return result;
    }
    const receptor=await prepare(protein,'pdb',true);
    const ligand=nativeLigand?await prepare(nativeLigand,'pdb'):await prepare(sdf,'sdf');
    const torsions=Number(ligand.match(/^TORSDOF\s+(\d+)/m)?.[1]);
    if(!/^ROOT/m.test(ligand)||!Number.isInteger(torsions))throw Error('Invalid ligand torsion tree.');
    if(torsions>24)throw Error('Ligand has '+torsions+' torsions, exceeding the browser budget of 24.');
    if(torsions>15)log.push('High ligand flexibility: '+torsions+' torsions. Sampling may be insufficient.');
    const vina=await VinaSingle({...settings,wasmBinary:new Uint8Array(binary)});
    vina.FS.writeFile('receptor.pdbqt',receptor);
    vina.FS.writeFile('ligand.pdbqt',ligand);
    const axes=Array.isArray(box)?box:[box,box,box];
    if(axes.length!==3||!axes.every(v=>Number.isFinite(v)&&v>0))throw Error('Invalid search box');
    const rc=vina.callMain([...center,...axes,exhaustiveness,poses,seed,budget].map(String));
    if(rc)throw Error('Vina failed ('+rc+')');
    const result=vina.FS.readFile('poses.pdbqt',{encoding:'utf8'});
    if(!/REMARK VINA RESULT:/.test(result))throw Error('Vina returned no poses.');
    self.postMessage({receptor,ligand,torsions,poses:result,log:log.join('\n')});
  }catch(error){
    self.postMessage({error:String(error?.message||error)+' '+log.slice(-2).join(' ').slice(-240)});
  }
};
