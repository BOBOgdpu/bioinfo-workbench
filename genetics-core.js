'use strict';

function summaryTable(text, region=false) {
  const [header,...lines]=text.replace(/^\uFEFF/,'').trim().split(/\r?\n/);
  const columns=header.split('\t').map(s=>s.trim().toLowerCase());
  const keys=['snp','effect_allele','other_allele','beta','se',...(region?['chr','pos']:[])];
  if(keys.some(key=>!columns.includes(key)))throw Error('Required TSV columns: '+keys.join(', '));
  const map=new Map();
  for(const [index,line] of lines.entries()){
    if(!line.trim())continue;
    const values=line.split('\t').map(v=>v.trim());
    const row=Object.fromEntries(keys.map(key=>[key,values[columns.indexOf(key)]??'']));
    const id=row.snp.toLowerCase(),a=row.effect_allele.toUpperCase(),b=row.other_allele.toUpperCase();
    const beta=Number(row.beta),se=Number(row.se),chr=(row.chr||'').replace(/^chr/i,'').toUpperCase(),pos=Number(row.pos);
    if(!id||map.has(id)||!row.beta||!row.se||!Number.isFinite(beta)||!Number.isFinite(se)||se<=0||
      !/^[ACGT]$/.test(a)||!/^[ACGT]$/.test(b)||a===b||
      (region&&(!/^(?:[1-9]|1\d|2[0-2]|X|Y|MT)$/.test(chr)||!Number.isSafeInteger(pos)||pos<=0))){
      throw Error('Invalid or duplicate SNP, effect, allele, or coordinate at TSV row '+(index+2)+'.');
    }
    const rawP=values[columns.indexOf('p')];
    const pvalue=rawP&&Number(rawP)>=0&&Number(rawP)<=1?Number(rawP):null;
    map.set(id,{id,a,b,beta,se,chr,pos,pvalue});
  }
  if(!map.size)throw Error('The TSV has no association rows.');
  return map;
}

const complements={A:'T',T:'A',C:'G',G:'C'};
function sharedVariants(exposure,outcome,region){
  const rows=[];
  for(const x of exposure.values()){
    const y=outcome.get(x.id);
    if(!y||(region&&(x.chr!==y.chr||x.pos!==y.pos)))continue;
    const palindrome=complements[x.a]===x.b;
    if(palindrome&&!region)continue;
    let sign=0;
    for(const [a,b] of [[y.a,y.b],[complements[y.a],complements[y.b]]]){
      if(a===x.a&&b===x.b){sign=1;break;}
      if(a===x.b&&b===x.a){sign=-1;break;}
    }
    if(sign)rows.push({snp:x.id,chr:x.chr,pos:x.pos,a:x.a,b:x.b,bx:x.beta,sx:x.se,by:y.beta*sign,sy:y.se,px:x.pvalue,py:y.pvalue});
  }
  return rows;
}

function twoSidedP(z){
  const x=Math.abs(z)/Math.SQRT2,t=1/(1+.5*x);
  const poly=t*(1.00002368+t*(.37409196+t*(.09678418+t*(-.18628806+t*(.27886807+t*(-1.13520398+t*(1.48851587+t*(-.82215223+t*.17087277))))))));
  return Math.min(1,t*Math.exp(-x*x-1.26551223+poly));
}
function mrEstimate(rows,minF){
  const instruments=rows.map(r=>({...r,f:(r.bx/r.sx)**2})).filter(r=>r.f>=minF&&r.bx!==0);
  if(!instruments.length)throw Error('No harmonized instruments passed the F-statistic cutoff.');
  const denom=instruments.reduce((sum,r)=>sum+(r.bx/r.sy)**2,0);
  const beta=instruments.reduce((sum,r)=>sum+r.bx*r.by/r.sy**2,0)/denom;
  const se=instruments.length===1?Math.sqrt((instruments[0].sy/instruments[0].bx)**2+(beta*instruments[0].sx/instruments[0].bx)**2):1/Math.sqrt(denom);
  const q=instruments.reduce((sum,r)=>sum+((r.by-beta*r.bx)/r.sy)**2,0);
  return {method:instruments.length===1?'Wald ratio':'Fixed-effect IVW',beta,se,p:twoSidedP(beta/se),low:beta-1.96*se,high:beta+1.96*se,q,instruments};
}

function logAdd(a,b){
  const high=Math.max(a,b);
  return high===-Infinity?high:high+Math.log1p(Math.exp(Math.min(a,b)-high));
}
function colocEstimate(rows,p1,p2,p12,sd1,sd2){
  if(rows.length<10)throw Error('Colocalization requires at least 10 matched variants in the same locus.');
  const chrom=rows[0].chr;
  if(rows.some(r=>r.chr!==chrom))throw Error('Use exactly one locus on one chromosome.');
  if(!(p12>0&&p12<=Math.min(p1,p2)&&p1<1&&p2<1&&sd1>0&&sd2>0))throw Error('Check the effect-size SDs and priors: 0 < p12 ≤ min(p1, p2) < 1.');
  const abf=(beta,se,sd)=>{
    const ratio=sd**2/(sd**2+se**2);
    return .5*(Math.log1p(-ratio)+ratio*(beta/se)**2);
  };
  const out=rows.map(r=>({...r,l1:abf(r.bx,r.sx,sd1),l2:abf(r.by,r.sy,sd2)}));
  const suffix=[...out.map(()=>-Infinity),-Infinity];
  for(let i=out.length-1;i>=0;i--)suffix[i]=logAdd(out[i].l2,suffix[i+1]);
  let sum1=-Infinity,sum12=-Infinity,distinct=-Infinity,prefix=-Infinity;
  for(let i=0;i<out.length;i++){
    const r=out[i];
    sum1=logAdd(sum1,r.l1);sum12=logAdd(sum12,r.l1+r.l2);
    distinct=logAdd(distinct,r.l1+logAdd(prefix,suffix[i+1]));
    prefix=logAdd(prefix,r.l2);
  }
  const weights=[0,Math.log(p1)+sum1,Math.log(p2)+suffix[0],Math.log(p1*p2)+distinct,Math.log(p12)+sum12];
  const normalizer=weights.reduce(logAdd,-Infinity);
  for(const r of out)r.shared=Math.exp(r.l1+r.l2-sum12);
  return {posteriors:weights.map(w=>Math.exp(w-normalizer)),variants:out.sort((a,b)=>b.shared-a.shared)};
}
if(typeof module!=='undefined')module.exports={summaryTable,sharedVariants,mrEstimate,colocEstimate,twoSidedP};
