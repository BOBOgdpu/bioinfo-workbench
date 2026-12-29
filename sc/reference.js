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
  async function match(markers,tissue,species){
    library??=load().catch(error=>{library=null;throw error});
    const terms=tissue.match(/pancrea|islet/i)?['pancreas','pancreatic islet']:
      /blood|pbmc/i.test(tissue)?['blood','peripheral blood','peripheral blood mononuclear cell']:[tissue.toLowerCase().trim()];
    const signatures=[];
    for(const line of (await library).split(/\r?\n/)){
      const [name,,...genes]=line.split('\t');
      if(!name.endsWith(' '+species))continue;
      const label=name.slice(0,-species.length-1);
      const term=terms.find(t=>t&&label.toLowerCase().endsWith(' '+t));
      if(term)signatures.push({name,type:label.slice(0,-term.length-1),genes:new Set(genes)});
    }
    const result=[];
    for(const [cluster,rows] of Object.entries(Object.groupBy(markers,r=>r.cluster))){
      const effect=r=>Number(r.difference??r.log2FC);
      const top=[...new Set(rows.filter(r=>effect(r)>0&&+r.pct>+r.pct_rest).sort((a,b)=>
        (b.pct-b.pct_rest)*effect(b)-(a.pct-a.pct_rest)*effect(a)).map(r=>r.gene.toUpperCase()))].slice(0,100);
      const matches=signatures.map(s=>{
        const genes=top.filter(g=>s.genes.has(g));
        const score=genes.length/Math.sqrt(Math.max(1,top.length*s.genes.size));
        return {cluster,signature:s.name,type:s.type,hits:genes.length,score:+score.toFixed(5),genes:genes.join(',')};
      }).filter(r=>r.hits>=2).sort((a,b)=>b.score-a.score);
      const best=matches[0],other=matches.find(r=>r.type!==best.type);
      const candidate=best&&best.score>=.05&&(!other||best.score>1.1*other.score)?best.type:'Unresolved';
      result.push({cluster,candidate,signature:best?.signature||'',hits:best?.hits||0,score:best?.score||0,
        genes:best?.genes||'',alternative:other?.type||'',sets:signatures.length,library:'Enrichr CellMarker_2024'});
    }
    return result;
  }
  return {match};
})();
