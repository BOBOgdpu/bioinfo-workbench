'use strict';
const avg=v=>v.reduce((s,x)=>s+x,0)/v.length;
function modelInputs(r,text){
 const names=[...new Set(text.toUpperCase().split(/[\s,，、;；]+/).filter(Boolean))];
 if(!names.length||names.length>100)throw Error('请输入 1–100 个基因 / Enter 1–100 genes');
 const totals=r.method==='limma'?null:sampleTotals(r.indices);
 const matrix=new Map(state.matrix.rows.map(row=>[row.id,row.values]));
 return names.map(name=>{
   const exact=r.rows.find(row=>row.id.toUpperCase()===name);
   const hits=exact?[exact]:r.rows.filter(row=>[row.gene,...(row.symbols||[])].some(s=>s?.toUpperCase()===name));
   const vectors=hits.map(row=>normalizedValues(matrix.get(row.id),r.indices,totals)).filter(v=>v.every(Number.isFinite));
   if(!vectors.length)throw Error(name+' · 无完整表达数据 / No complete measurements');
   return {name,hits,values:r.indices.map((_,i)=>avg(vectors.map(v=>v[i])))};
 });
}
function classify(train,y,test,logisticOnly=false,fit=null){
 const mean=train[0].map((_,j)=>avg(train.map(x=>x[j])));
 const sd=mean.map((m,j)=>Math.sqrt(avg(train.map(x=>(x[j]-m)**2))));
 const scale=x=>x.map((v,j)=>sd[j]>1e-9?(v-mean[j])/sd[j]:0);
 const X=train.map(scale),w=mean.map(()=>0);
 let bias=0;
 const sigmoid=z=>1/(1+Math.exp(-z));
 const logistic=x=>sigmoid(x.reduce((s,v,j)=>s+v*w[j],bias));
 for(let step=0;step<180;step++){
   const errors=X.map((x,i)=>logistic(x)-y[i]);
   const rate=2/(1+w.length);
   bias-=rate*avg(errors);
   w.forEach((v,j)=>w[j]-=rate*(avg(X.map((x,i)=>errors[i]*x[j]))+.1*v));
 }
 if(fit)Object.assign(fit,{mean,sd,w,bias});
 if(logisticOnly)return test.map(scale).map(logistic);
 const groups=[0,1].map(label=>{
   const rows=X.filter((_,i)=>y[i]===label);
   return {prior:rows.length/X.length,params:mean.map((_,j)=>{
     const m=avg(rows.map(x=>x[j]));
     return [m,Math.max(.05,avg(rows.map(x=>(x[j]-m)**2)))];
   })};
 });
 const trees=trainTreeModels(X,y);
 const pooled=mean.map((_,j)=>groups.reduce((sum,g)=>sum+g.prior*g.params[j][1],.001));
 return test.map(scale).map(x=>{
   const logp=groups.map(g=>Math.log(g.prior)-.5*g.params.reduce((s,[m,v],j)=>s+Math.log(v)+(x[j]-m)**2/v,0));
   const d=X.map(a=>a.reduce((s,v,j)=>s+(v-x[j])**2,0));
   const cutoff=[...d].sort((a,b)=>a-b)[4];
   const classDistance=groups.map(g=>x.reduce((s,v,j)=>s+(v-g.params[j][0])**2,0));
   const lda=x.reduce((s,v,j)=>s+(groups[1].params[j][0]-groups[0].params[j][0])*(v-(groups[1].params[j][0]+groups[0].params[j][0])/2)/pooled[j],Math.log(groups[1].prior/groups[0].prior));
   const nearest=Math.min(...d),kernel=d.map(v=>Math.exp(-(v-nearest)/(2*Math.max(1,x.length))));
   return [logistic(x),sigmoid(logp[1]-logp[0]),avg(y.filter((_,i)=>d[i]<=cutoff)),...trees(x),sigmoid((classDistance[0]-classDistance[1])/2),sigmoid(lda),kernel.reduce((s,v,i)=>s+v*y[i],0)/kernel.reduce((a,b)=>a+b,0)];
 });
}
function rocStats(p,y,threshold=.5){
 const order=p.map((_,i)=>i).sort((a,b)=>p[b]-p[a]);
 const pos=y.reduce((s,v)=>s+v,0),neg=y.length-pos;
 let tp=0,fp=0,auc=0;
 const points=[[0,0]];
 order.forEach((i,k)=>{
   tp+=y[i];fp+=1-y[i];
   if(p[i]===p[order[k+1]])return;
   const [x,last]=points.at(-1);
   auc+=(fp/neg-x)*(last+tp/pos)/2;
   points.push([fp/neg,tp/pos]);
 });
 tp=y.filter((v,i)=>v&&p[i]>=threshold).length;
 fp=y.filter((v,i)=>!v&&p[i]>=threshold).length;
 const tn=neg-fp,fn=pos-tp;
 return {points,values:[auc,(tp+tn)/y.length,tp/pos,tn/neg,tp+fp?tp/(tp+fp):'NA',2*tp/(2*tp+fp+fn),avg(p.map((v,i)=>(v-y[i])**2)),tp,fp,tn,fn]};
}
function updateGenePrompt(){
  $('mlGenes').placeholder=$('mlMode').value==='single'?'TP53':'TP53, CDKN1A';
}
$('mlMode').addEventListener('change',updateGenePrompt);
updateGenePrompt();
function runPrediction(r){
 if(Math.min(r.nA,r.nB)<5)throw Error('每组至少 5 个样本 / Minimum 5 per group');
 const genes=modelInputs(r,$('mlGenes').value);
 const single=$('mlMode').value==='single';
 if(single&&genes.length!==1||!single&&genes.length<2)throw Error(lng('单基因模式每次输入一个基因，多基因模式至少输入两个。','Enter one gene in single mode or at least two in joint mode.'));
 const X=r.indices.map((_,i)=>genes.map(g=>g.values[i])),y=X.map((_,i)=>Number(i>=r.nA));
 const folds=cohortFolds(r),scores=[];
 const validation=r.design.repeated?'Participant-grouped five-fold':'Stratified five-fold';
 for(let f=0;f<5;f++){
   const heldLabels=y.filter((_,i)=>folds[i]===f);
   const trainLabels=y.filter((_,i)=>folds[i]!==f);
   if(new Set(heldLabels).size!==2||new Set(trainLabels).size!==2)throw Error('Each validation fold must contain both classes. More independent participants are required.');
 }
 for(let f=0;f<5;f++){
   const training=(_,i)=>folds[i]!==f;
   const held=y.map((_,i)=>i).filter(i=>folds[i]===f);
   classify(X.filter(training),y.filter(training),held.map(i=>X[i])).forEach((p,i)=>scores[held[i]]=p);
 }
 const names=['L2 Logistic','Gaussian NB','5-NN','CART','Random forest','XGB-style','CatBoost-style','Nearest centroid','Diagonal LDA','Kernel classifier'];
 const rows=[['Model','AUC','Accuracy','Sensitivity','Specificity','Precision','F1','Brier','TP','FP','TN','FN']];
 const threshold=$('mlThreshold').valueAsNumber;
 const c=frame('predictionAdvancedPlot','ROC curves',validation+' validation · dots mark cutoff '+threshold);
 const colors=['#1664ab','#b34b34','#00836d','#7955a3','#35854b','#bc7836','#bc447e','#5e6990','#937230','#187e95'];
 c.font='30px Arial';
 for(let i=0;i<=5;i++){
   const t=i*200;
   c.strokeStyle='#dbe4ea';c.lineWidth=2;c.beginPath();c.moveTo(190+t,260);c.lineTo(190+t,1260);c.moveTo(190,1260-t);c.lineTo(1190,1260-t);c.stroke();
   c.fillText((i/5).toFixed(1),165+t,1310);c.fillText((i/5).toFixed(1),112,1270-t);
 }
 c.fillText('1 − Specificity',580,1380);c.save();c.translate(70,865);c.rotate(-Math.PI/2);c.fillText('Sensitivity',0,0);c.restore();
 c.setLineDash([12,10]);c.strokeStyle='#98a6b4';c.beginPath();c.moveTo(190,1260);c.lineTo(1190,260);c.stroke();c.setLineDash([]);
 names.forEach((name,j)=>{
   const {points,values}=rocStats(scores.map(p=>p[j]),y,threshold);
   rows.push([name,...values]);
   c.strokeStyle=colors[j];c.lineWidth=7;
   c.beginPath();for(const [x,z] of points)c.lineTo(190+x*1000,1260-z*1000);c.stroke();
   c.fillStyle=colors[j];c.beginPath();
   c.arc(190+1000*(1-values[3]),1260-1000*values[2],9,0,2*Math.PI);c.fill();
 });
 c.fillStyle='#ffffffed';c.fillRect(697,811,482,433);
 c.strokeStyle='#d2dce4';c.lineWidth=2;c.strokeRect(697,811,482,433);
 c.font='24px Arial';
 rows.slice(1).forEach(([name,auc],i)=>{
   const y=845+41*i;
   c.fillStyle=colors[i];c.fillRect(710,y-10,32,5);
   c.fillStyle='#192e46';c.fillText(name+' · AUC '+auc.toFixed(3),755,y,410);
 });
 const auc=rows.slice(1).map(row=>row[0]+' '+row[1].toFixed(3)).join(', ');
 const list=genes.map(g=>g.name+' ('+g.hits.length+')').join(', ');
 return {flow:(single?'Single: ':'Joint: ')+genes.map(g=>g.name).join(', ')+' → 5-fold ROC',reference:'prediction',rows,extra:[['sample','positive','fold',...names],...scores.map((p,i)=>[state.samples[r.indices[i]].id,y[i],folds[i]+1,...p])],
   method:validation+' internal validation (seed 2026) kept each participant in a single fold and used training-fold scaling and per-sample averaging of complete probes. Predictors (matched features): '+list+'. The positive class was '+r.test+'. Classification used a threshold of '+threshold+'. Browser implementations include histogram Newton boosting (XGB-style) and plain symmetric-tree boosting (CatBoost-style) on continuous features.',
   caption:'Pooled out-of-fold ROC curves. Dots mark a decision threshold of '+threshold+'. The dashed line denotes chance.',
   summary:[r.test+' 为阳性组。五折交叉验证 AUC 为 '+auc+'。基因（匹配特征数）'+list+'。若用本队列差异结果选基因，性能可能偏高，需独立队列验证。','Out-of-fold AUCs were '+auc+'. Within-cohort feature selection may inflate performance. Independent validation is needed.']};
}
async function runDeletion(r){
 const targets=modelInputs(r,$('koGene').value);
 if(targets.length!==1||Math.min(r.nA,r.nB)<5)throw Error('输入一个基因，每组至少 5 个样本 / One gene, minimum 5 per group');
 const target=targets[0];
 const center=v=>[v.slice(0,r.nA),v.slice(r.nA)].flatMap(group=>{
   const m=avg(group);return group.map(x=>x-m);
 });
 const x=center(target.values);
 const totals=r.method==='limma'?null:sampleTotals(r.indices);
 const labels=new Map(r.rows.map(row=>[row.id,row.gene]));
 const excludedGenes=new Set(target.hits.map(row=>row.gene).filter(Boolean));
 const skip=new Set(target.hits.map(row=>row.id));
 const edges=[];
 for(const row of state.matrix.rows){
   const gene=labels.get(row.id);
   if(skip.has(row.id)||!gene||excludedGenes.has(gene))continue;
   const corr=pearson(x,center(normalizedValues(row.values,r.indices,totals)));
   if(Number.isFinite(corr))edges.push([gene,row.id,corr,Math.abs(corr)]);
 }
 edges.sort((a,b)=>b[3]-a[3]);
 if(!edges.length)throw Error('缺少组内变异 / Insufficient variation');
 const unique=[...new Map(edges.slice().reverse().map(edge=>[edge[0],edge])).values()].reverse();
 const top=unique.slice(0,$('koTop').valueAsNumber);
 const c=frame('deletionAdvancedPlot',target.name+' · Top '+top.length+' affected network genes','Ranked by lost edge weight |r| · signs denote correlation direction');
 c.font='29px Arial';
 top.forEach(([gene,id,corr,weight],i)=>{
   const y=180+i*57;
   if(i%2===0){c.fillStyle='#f1f5f9';c.fillRect(65,y-3,1305,49);}
   c.fillStyle='#243751';c.fillText(String(i+1).padStart(2,'0')+'  '+gene,88,y+33,325);
   c.fillStyle=corr>0?'#2266ab':'#c65d39';c.fillRect(425,y+7,weight*755,28);
   c.fillStyle='#243751';c.fillText((corr>0?'+':'−')+weight.toFixed(3),1210,y+33);
 });
 const library=$('koLibrary').value;
 let extra=null;
 $('deletionEnrichment').hidden=true;
 message('deletionEnrichmentStatus','');
 if(state.organism&&!/Homo sapiens/i.test(state.organism)||unique.some(row=>/^ENSMUSG/i.test(row[1]))){
   message('deletionEnrichmentStatus',lng('当前富集库使用人类基因符号。','The available enrichment libraries use human gene symbols.'));
 }else{
   const selected=new Set(top.map(row=>row[0]));
   const gmt=await response(libraries[library][1]).then(res=>res.text());
   const ora=overrepresentation(unique.map(([gene])=>({gene,call:selected.has(gene)?'up':''})),gmt,'all');
   const terms=ora.terms.filter(term=>term.overlap.length).sort((a,b)=>a.q-b.q||a.p-b.p);
   if(terms.length){
     advancedBars('deletionEnrichmentPlot','Top network genes · pathway enrichment',
       libraries[library][0]+' · '+top.length+' input genes / '+ora.size+' tested background',
       terms.map(term=>[term.name,-Math.log10(Math.max(term.q,1e-300))]),'−log₁₀(BH FDR)');
     extra=[['term','overlap','term_size','input_genes','background_genes','p','BH_FDR','matched_genes'],
       ...terms.map(term=>[term.name,term.overlap.length,term.size,ora.count,ora.size,term.p,term.q,term.overlap.join(';')])];
     $('deletionEnrichment').hidden=false;
   }else message('deletionEnrichmentStatus',lng('所选基因与所选富集库没有交集。','The top genes had no overlap with this enrichment library.'));
 }
 const total=edges.reduce((s,e)=>s+e[3],0).toFixed(2);
 return {flow:target.name+' → |r| ranking · '+unique.length+' genes'+(extra?' → top '+top.length+' → '+libraries[library][0]:''),rows:[['Gene','Feature','r','Lost weight'],...unique],extra,reference:'deletion',
 method:'We averaged complete target probes per sample, centered expression within groups and removed the target node from an absolute Pearson network. For each gene the largest lost edge weight was retained.'+(extra?' Overrepresentation among the top '+top.length+' genes used '+libraries[library][0]+' and all scored genes as background. One-sided hypergeometric P values were BH adjusted.':''),
 caption:'Top genes ranked by lost network weight. Colors indicate original correlation sign.',
 summary:[target.name+'（匹配 '+target.hits.length+' 个特征）移除后，连接权重合计减少 '+total+'，损失最大的是 '+edges[0][0]+'。仅反映网络结构，不能预测真实敲除后的表达变化。','Removing '+target.name+' reduced total edge weight by '+total+'. The largest loss involved '+edges[0][0]+'. This descriptive network measure does not estimate expression responses to knockout.']};
}

assistantModules.prediction=advancedNames.prediction;
assistantModules.deletion=advancedNames.deletion;
$('outputNav').append($('outputNav').querySelector('[data-view=word]'),$('outputNav').querySelector('[data-view=history]'));
const chatStep=document.createElement('p');
$('assistant').querySelector('summary').after(chatStep);
let previousContrast;
function placeChat(){
 const chat=$('assistant');
 if(previousContrast!==state.result){
   previousContrast=state.result;
   $('assistantClear').click();
 }
 const guides=[...document.querySelectorAll('.result-guidance')].filter(el=>el.getClientRects().length);
 const guide=guides.find(el=>el.contains(document.activeElement))||guides.at(-1);
 if(guide){
   const summary=guide.querySelector('p');
   if(summary&&summary.nextElementSibling!==chat)summary.after(chat);
   const stage=$('outputNav').querySelector('[aria-pressed=true]')?.textContent||'';
   const context=[/^(GSE[0-9]+|TCGA-[A-Z]+)$/.test(state.source)?state.source:lng('本地数据','Local data'),stage,lng('你希望下一步解决什么问题？','What would you like to learn next?')].join(' · ');
   if(chatStep.textContent!==context)chatStep.textContent=context;
 }else{
   if(chatStep.textContent)chatStep.textContent='';
   if(chat.previousElementSibling!==$('history'))$('history').after(chat);
 }
}
new MutationObserver(placeChat).observe($('outputNav').parentElement,{subtree:true,childList:true,attributes:true,attributeFilter:['hidden','open','aria-pressed']});
placeChat();
