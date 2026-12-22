'use strict';

function rankModel1Hubs(edges, top, methodCount=6) {
  const adjacency=new Map();
  for(const [a,b] of edges) {
    if(!adjacency.has(a))adjacency.set(a,new Set());
    if(!adjacency.has(b))adjacency.set(b,new Set());
    adjacency.get(a).add(b);
    adjacency.get(b).add(a);
  }
  const names=[...adjacency.keys()].sort();
  const neighbors=names.map(name=>[...adjacency.get(name)].sort());
  const byName=new Map(names.map((name,i)=>[name,i]));
  const scores=names.map((name,i)=>[neighbors[i].length,0,0,0,0,0]);
  const mcc=scores.map(()=>0n);
  let visits=0;
  function cliques(path,remaining,excluded) {
    if(++visits>200000)throw Error('MCC search exceeded the computation limit');
    if(!remaining.size&&!excluded.size){
      let weight=1n;
      for(let i=2;i<path.length;i++)weight*=BigInt(i);
      for(const node of path)mcc[byName.get(node)]+=weight;
      return;
    }
    const pivot=[...remaining,...excluded].reduce((best,node)=>{
      const count=[...remaining].filter(value=>adjacency.get(node).has(value)).length;
      return count>best.count?{node,count}:best;
    },{node:null,count:-1}).node;
    for(const node of [...remaining].filter(value=>!adjacency.get(pivot)?.has(value))){
      const next=adjacency.get(node);
      cliques([...path,node],new Set([...remaining].filter(value=>next.has(value))),new Set([...excluded].filter(value=>next.has(value))));
      remaining.delete(node);
      excluded.add(node);
    }
  }
  cliques([],new Set(names),new Set());
  for(const [i,name] of names.entries()){
    const seen=new Set(),allowed=adjacency.get(name);
    for(const first of allowed){
      if(seen.has(first))continue;
      const queue=[first];
      seen.add(first);
      for(const node of queue)for(const peer of adjacency.get(node)){
        if(allowed.has(peer)&&!seen.has(peer)){seen.add(peer);queue.push(peer);}
      }
      scores[i][2]=Math.max(scores[i][2],queue.length);
    }
    if(methodCount===3)continue;
    const queue=[name],distance=new Map([[name,0]]),paths=new Map([[name,1]]);
    const previous=new Map(),dependency=new Map();
    for(const node of queue)for(const peer of adjacency.get(node)){
      if(!distance.has(peer)){distance.set(peer,distance.get(node)+1);queue.push(peer);}
      if(distance.get(peer)!==distance.get(node)+1)continue;
      paths.set(peer,(paths.get(peer)||0)+paths.get(node));
      if(!previous.has(peer))previous.set(peer,[]);
      previous.get(peer).push(node);
    }
    const reachable=queue.length-1,total=[...distance.values()].reduce((a,b)=>a+b,0);
    scores[i][5]=total?reachable**2/((names.length-1)*total):0;
    for(const node of queue.reverse()){
      const delta=dependency.get(node)||0;
      for(const peer of previous.get(node)||[]){
        dependency.set(peer,(dependency.get(peer)||0)+paths.get(peer)/paths.get(node)*(1+delta));
      }
      if(node!==name)scores[byName.get(node)][4]+=delta/2;
    }
  }
  let seed=2026;
  for(let trial=0;trial<(methodCount===6?256:0);trial++){
    const parent=names.map((_,i)=>i);
    const find=i=>{while(parent[i]!==i)i=parent[i];return i;};
    for(const [a,b] of edges){
      seed=(Math.imul(seed,1664525)+1013904223)>>>0;
      if(seed<2147483648)parent[find(byName.get(a))]=find(byName.get(b));
    }
    const sizes=new Map();
    names.forEach((_,i)=>{const key=find(i);sizes.set(key,(sizes.get(key)||0)+1);});
    names.forEach((_,i)=>scores[i][3]+=sizes.get(find(i))/256);
  }
  mcc.forEach((value,i)=>scores[i][1]=value);
  const metrics=['Degree','MCC','MNC','EPC estimated','Betweenness','Closeness'].slice(0,methodCount);
  const rankings=metrics.map((_,j)=>names.map((_,i)=>i).sort((a,b)=>{
    const x=scores[a][j],y=scores[b][j];
    return x===y?a-b:x>y?-1:1;
  }));
  const places=rankings.map(list=>new Map(list.map((i,rank)=>[i,rank+1])));
  const rows=names.map((name,i)=>{
    const ranks=places.map(rank=>rank.get(i));
    return [name,ranks.filter(rank=>rank<=top).length,...scores[i].slice(0,methodCount).map(v=>typeof v==='bigint'?v.toString():v),...ranks];
  }).sort((a,b)=>b[1]-a[1]||a[0].localeCompare(b[0]));
  return {table:[['Gene','Top-list count',...metrics,...metrics.map(metric=>metric+' rank')],...rows],hubs:rows.filter(row=>row[1]===metrics.length).map(row=>row[0])};
}
