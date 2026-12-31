'use strict';
const cellReference=(()=>{
  let library;
  async function load(){
    const url='https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=CellMarker_2024';
    try{
      const response=await fetch(url,{signal:AbortSignal.timeout(4500)});
      const text=await response.text();
      if(response.ok&&text.includes('B Cell Skin Human\t'))return text;
    }catch{}
    const parts=await Promise.all([0,1,2,3].map(async i=>{
      const response=await fetch('sc/cm'+i+'.txt');
      if(!response.ok)throw Error('CellMarker 参考库无法加载');
      return (await response.text()).trim();
    }));
    const bytes=Uint8Array.from(atob(parts.join('')),s=>s.charCodeAt(0));
    return new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))).text();
  }
  // Match a complete tissue suffix. Prefer the longest name (e.g. peripheral blood).
  async function match(markers,tissue,species,settings={}){
    library??=load().catch(error=>{library=null;throw error});
    const fallback=/pancrea|islet/i.test(tissue)?['pancreas','pancreatic islet']:
      /^(blood|pbmc)$/i.test(tissue)?['blood','peripheral blood','peripheral blood mononuclear cell']:[tissue];
    const terms=(settings.tissues||fallback).map(t=>t.toLowerCase().trim()).filter(Boolean)
      .sort((a,b)=>b.length-a.length);
    const signatures=[];
    for(const line of (await library).split(/\r?\n/)){
      const [name,,...genes]=line.split('\t');
      if(!name.endsWith(' '+species))continue;
      const label=name.slice(0,-species.length-1);
      const term=terms.find(t=>label.toLowerCase().endsWith(' '+t));
      if(!term)continue;
      const type=label.slice(0,-term.length-1);
      const symbols=new Set(genes.filter(Boolean).map(g=>g.toUpperCase()));
      signatures.push({name,type,genes:symbols});
    }
    const result=[];
    const grouped=Object.groupBy(markers,r=>r.cluster);
    for(const cluster of settings.keys||Object.keys(grouped)){
      const rows=grouped[cluster]||[];
      const effect=r=>Number(r.difference??r.log2FC);
      const top=[...new Set(rows.filter(r=>effect(r)>0&&+r.pct>+r.pct_rest)
        .sort((a,b)=>(b.pct-b.pct_rest)*effect(b)-(a.pct-a.pct_rest)*effect(a))
        .map(r=>r.gene.toUpperCase()))].slice(0,100);
      const matches=signatures.map(s=>{
        const genes=top.filter(g=>s.genes.has(g));
        const score=genes.length/Math.sqrt(Math.max(1,top.length*s.genes.size));
        return {signature:s.name,type:s.type,hits:genes.length,score,genes:genes.join(',')};
      }).filter(r=>r.hits>=2).sort((a,b)=>b.score-a.score);
      const best=matches[0],other=matches.find(r=>r.type!==best.type);
      const status=!signatures.length?'no tissue sets':!top.length?'no eligible markers':
        !best||best.score<.05?'insufficient overlap':other&&best.score<=1.1*other.score?'ambiguous':'candidate';
      result.push({cluster,candidate:status==='candidate'?best.type:'Unresolved',status,
        signature:best?.signature||'',hits:best?.hits||0,score:+(best?.score||0).toFixed(5),
        genes:best?.genes||'',alternative:other?.type||'',alternative_score:+(other?.score||0).toFixed(5),
        sets:signatures.length,query_genes:top.length,tissue:terms.join(' / '),species,library:'Enrichr CellMarker_2024'});
    }
    return result;
  }
  return {match};
})();
