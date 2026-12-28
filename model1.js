'use strict';

// Bron–Kerbosch with a pivot, in the same sorted vertex order for every protocol.
// Bitsets accelerate membership tests on large CTD overlaps. Fall back to the
// existing adjacency sets if packing a larger graph would exceed 48 MiB.
function maximalCliqueCentrality(names, adjacency, byName, maxVisits) {
  const words=Math.ceil(names.length/32);
  const packed=names.length*words*Uint32Array.BYTES_PER_ELEMENT<=48*1024*1024;
  const rows=names.map(name=>{
    const peers=adjacency.get(name);
    if(!packed)return peers;
    const bits=new Uint32Array(words);
    for(const peer of peers){
      const index=byName.get(peer);
      bits[index>>>5]|=1<<(index&31);
    }
    return bits;
  });
  const adjacent=packed
    ? (row,index)=>row[index>>>5]&(1<<(index&31))
    : (row,index)=>row.has(names[index]);
  const mcc=names.map(()=>0n);
  const path=[];
  // A maximal clique of size k contributes (k - 1)! to every member.
  const weights=[1n,1n,1n];
  let visits=0;
  function cliques(remaining,excluded) {
    if(++visits>maxVisits)throw Error('MCC search exceeded the computation limit');
    if(!remaining.length&&!excluded.length){
      while(weights.length<=path.length){
        const previous=weights.length-1;
        weights.push(weights[previous]*BigInt(previous));
      }
      for(const node of path)mcc[node]+=weights[path.length];
      return;
    }
    let best=-1,pivot;
    for(const pool of [remaining,excluded]){
      for(const node of pool){
        const row=rows[node];
        let count=0;
        for(const candidate of remaining)if(adjacent(row,candidate))count++;
        if(count>best){
          pivot=row;
          best=count;
        }
      }
    }
    for(let i=0;i<remaining.length;){
      const node=remaining[i];
      if(adjacent(pivot,node)){
        i++;
        continue;
      }
      const row=rows[node];
      const neighbor=value=>adjacent(row,value);
      path.push(node);
      cliques(remaining.filter(neighbor),excluded.filter(neighbor));
      path.pop();
      remaining.splice(i,1);
      excluded.push(node);
    }
  }
  cliques(names.map((_,i)=>i),[]);
  return mcc;
}

function rankModel1Hubs(edges, top, methodCount=6, maxVisits=200000) {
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
  const mcc=maximalCliqueCentrality(names,adjacency,byName,maxVisits);
  // Two-rank protocols need only degree and MCC. Skip all remaining graph traversals.
  for(let i=0;methodCount>=3&&i<names.length;i++){
    const name=names[i];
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
