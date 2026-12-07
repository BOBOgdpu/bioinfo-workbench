'use strict';
// Fold-local histogram splits on continuous expression features.
function trainTreeModels(X,y){
  let seed=8937;
  const random=()=>((seed=(1664525*seed+1013904223)>>>0)/4294967296);
  const indices=y.map((_,i)=>i),columns=X[0].map((_,j)=>j);
  const cuts=columns.map(j=>{
    const sorted=X.map(x=>x[j]).sort((a,b)=>a-b);
    return [...new Set([.15,.3,.5,.7,.85].map(q=>sorted[Math.floor(q*(sorted.length-1))]))];
  });
  const logistic=z=>1/(1+Math.exp(-z));
  function tree(ids,g,h,depth,forest=false,penalty=0){
    let G=0,H=0;
    for(const i of ids){G+=g[i];H+=h[i];}
    const value=G/(H+penalty||1);
    if(!depth||ids.length<4)return ()=>value;
    let best=0,split;
    const features=forest?columns.map(j=>[random(),j]).sort((a,b)=>a[0]-b[0]).slice(0,Math.ceil(Math.sqrt(columns.length))).map(pair=>pair[1]):columns;
    for(const j of features)for(const cut of cuts[j]){
      let left=0,weight=0,n=0;
      for(const i of ids)if(X[i][j]<=cut){left+=g[i];weight+=h[i];n++;}
      if(n<2||ids.length-n<2)continue;
      const gain=left**2/(weight+penalty)+(G-left)**2/(H-weight+penalty)-G**2/(H+penalty);
      if(gain>best){best=gain;split=[j,cut];}
    }
    if(!split)return ()=>value;
    const [j,cut]=split;
    const left=tree(ids.filter(i=>X[i][j]<=cut),g,h,depth-1,forest,penalty);
    const right=tree(ids.filter(i=>X[i][j]>cut),g,h,depth-1,forest,penalty);
    return x=>x[j]<=cut?left(x):right(x);
  }
  const ones=y.map(()=>1),cart=tree(indices,y,ones,4);
  const forest=Array.from({length:31},()=>tree(indices.map(()=>Math.floor(random()*y.length)),y,ones,5,true));
  function boosted(symmetric){
    const base=Math.log((y.reduce((a,b)=>a+b,0)+.5)/(y.filter(v=>!v).length+.5));
    const logits=y.map(()=>base),trees=[];
    for(let iter=0;iter<24;iter++){
      const p=logits.map(logistic),g=y.map((v,i)=>v-p[i]),h=p.map(v=>v*(1-v));
      let model;
      if(symmetric){
        // Plain boosting with symmetric depth-two trees and Newton leaf updates.
        let bins=y.map(()=>0);const rules=[];
        for(let level=0;level<2;level++){
          let best=-Infinity,rule;
          for(const j of columns)for(const cut of cuts[j]){
            const sums=new Float64Array(2**(level+1)),weights=new Float64Array(sums.length);
            for(const i of indices){const k=2*bins[i]+Number(X[i][j]>cut);sums[k]+=g[i];weights[k]+=h[i];}
            const score=sums.reduce((s,v,k)=>s+v*v/(weights[k]+3),0);
            if(score>best){best=score;rule=[j,cut];}
          }
          rules.push(rule);bins=bins.map((k,i)=>2*k+Number(X[i][rule[0]]>rule[1]));
        }
        const sums=[0,0,0,0],weights=[3,3,3,3];
        bins.forEach((k,i)=>{sums[k]+=g[i];weights[k]+=h[i];});
        model=x=>{const k=rules.reduce((n,[j,c])=>2*n+Number(x[j]>c),0);return sums[k]/weights[k];};
      }else model=tree(indices,g,h,2,false,1);
      trees.push(model);indices.forEach(i=>logits[i]+=.15*model(X[i]));
    }
    return x=>logistic(trees.reduce((s,t)=>s+.15*t(x),base));
  }
  const newton=boosted(false),symmetric=boosted(true);
  return x=>[cart(x),forest.reduce((s,t)=>s+t(x),0)/forest.length,newton(x),symmetric(x)];
}
