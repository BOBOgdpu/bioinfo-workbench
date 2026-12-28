'use strict';

// One numeric definition for the plan form, figure inspector and saved settings.
const extraCutGroup={tideCut:'tide',cmapN:'cmap',cmapQ:'cmap',ceSources:'ceRNA',clusterK:'consensus',clusterReps:'consensus',clusterGenes:'consensus',dockCut:'docking'};
const stageFields = {
  tideCut:['TIDE <',0,-20,20],
  cmapN:['CMap Top N',150,5,500,1],
  cmapQ:['CMap BH <',.05,.000001,1],
  ceSources:['ceRNA sources ≥',2,2,3,1],
  clusterK:['Max k',6,2,8,1],
  clusterReps:['CCP repeats',100,50,500,1],
  clusterGenes:['CCP genes',500,50,2000,1],
  dockCut:['Vina ≤ (kcal/mol)',-7,-50,0],
  fit:    ['WGCNA R² ≥', .85, .5, 1],
  mm:     ['|MM| >', .6, 0, 1],
  gs:     ['|GS| >', .2, 0, 1],
  score:  ['STRING ≥', null, .4, 1, .001],
  top:    ['Top N', null, 1, 100, 1],
  tf:     ['TF Top N', 8, 1, 8, 1],
  moduleP:['Module P <',.05,.000001,1],
  minTargets:['TF targets ≥',5,3,200,1],
  tfQ:['TF BH <',.05,.000001,1],
  boot:['Expression Bootstrap n',1000,100,10000,1],
  fullBoot:['Full pipeline Bootstrap n',20,3,1000,1],
  permutations:['GSVA permutations',9999,999,49999,1],
  gseaQ:['GSEA BH <',.05,.000001,1],
  oraQ:['GO / KEGG BH <',.05,.000001,1],
  gsvaQ:['GSVA BH <',.05,.000001,1],
  decision:['Supplementary P(class 1) ≥',.5,.001,.999],
  immQ:['LM22 BH <',.05,.000001,1],
  rho:['Spearman |ρ| >',.3,0,1],
  immP:['Spearman BH <',.05,.000001,1]
};
const figureStages = {
  TIDE:['tideCut'],
  CMap:['cmapN','cmapQ'],
  ceRNA:['ceSources'],
  CCP:['clusterK','clusterReps','clusterGenes'],
  'CCP-metrics':['clusterK','clusterReps','clusterGenes'],
  Docking:['dockCut'],'Docking-overlay':['dockCut'],'Docking-pose-2':['dockCut'],'Docking-pose-3':['dockCut'],
  'WGCNA-power':['fit'],
  'WGCNA-networkTree':['fit','moduleP','mm','gs'],
  'WGCNA-networkHeat':['fit','moduleP','mm','gs'],
  'WGCNA-networkTrait':['fit','moduleP','mm','gs'],
  'GSEA-hallmark':['gseaQ'],'GSEA-kegg':['gseaQ'],'GSEA-reactome':['gseaQ'],
  'DEG-bp':['oraQ'],'DEG-kegg':['oraQ'],
  'Hub-UpSet':['score','top'],'Hub-expression':['score','top'],
  'CV-weights':['score','top'],
  'STRING-PPI':['score','top'],'tox-network':['score','top'],
  'DGIdb':['score','top'],
  'TRRUST-network':['tf'],
  'GSVA-phenotype':['gsvaQ'],
  'GSVA-permutation':['gsvaQ','permutations'],
  'GSVA-case':['gsvaQ','permutations'],
  'bootstrap':['boot'], 'bootstrap-full':['fullBoot'],
  'TF-activity':['minTargets','tfQ'],
  'CV-ROC':['decision','top','score'],
  'CV-calibration':['decision','top','score'],
  'CV-DCA':['decision','top','score'],
  'immune-differences':['immQ'],
  'immune-heat':['immQ'],
  'immune-boxes':['immQ'],
  'immune-correlations':['rho','immP']
};
const savedStageCuts = new Map();

function stageDefaults(plan) {
  if(plan===researchProtocols.senescence)return {};
  if(plan===researchProtocols.toxicology)return {score:plan.network/1000,top:plan.top};
  const keys=['gseaQ','oraQ','immQ','fit','moduleP','mm','gs','score','top'];
  keys.push('tf','minTargets','tfQ');
  if(plan.stars===2)keys.push('boot','fullBoot');
  if(plan.stars===3)keys.push('decision');
  keys.push(...Object.keys(extraCutGroup),'gsvaQ','permutations','rho','immP');
  const defaults=Object.fromEntries(keys.map(key=>[key,stageFields[key][1]]));
  defaults.top=plan.top;
  defaults.score=plan.network/1000;
  return defaults;
}

function checkStageCuts(plan,values={}) {
  const cuts=stageDefaults(plan);
  for(const key of Object.keys(cuts)){
    if(!Object.hasOwn(values,key))continue;
    const value=values[key];
    const [,,min,max,step]=stageFields[key];
    if(!Number.isFinite(value)||value<min||value>max||
      (step&&Math.abs(value/step-Math.round(value/step))>1e-8))throw Error('Invalid cutoff: '+key);
    cuts[key]=value;
  }
  return cuts;
}

function planCuts(id) {
  return savedStageCuts.get(id)||stageDefaults(researchProtocols[id]);
}

function renderCutFields(container,keys,cuts) {
  container.replaceChildren();
  for(const key of keys){
    const [name,,min,max,step]=stageFields[key];
    const label=document.createElement('label');
    const input=document.createElement('input');
    label.textContent=name;
    Object.assign(input,{type:'number',min,max,step:step||'any',required:true,value:cuts[key]});
    input.dataset.cut=key;
    label.append(input);
    container.append(label);
  }
}

function collectCutFields(container){
  const values={};
  for(const input of container.querySelectorAll('input[data-cut]')){
    if(input.closest('label').hidden){
      values[input.dataset.cut]=planCuts(container.dataset.plan)[input.dataset.cut];
      continue;
    }
    if(!input.checkValidity()){
      const disclosure=input.closest('details');
      if(disclosure)disclosure.open=true;
      input.reportValidity();
      return null;
    }
    values[input.dataset.cut]=input.valueAsNumber;
  }
  return values;
}

function planFigureControls(body,name){
  const session=state.planExport;
  const keys=figureStages[name];
  if(!session||!keys)return;
  const fields=document.createElement('div');
  fields.className='stage-fields';
  renderCutFields(fields,keys,session.cuts);
  const apply=document.createElement('button');
  apply.type='button';
  apply.textContent=lng('应用参数并重跑方案','Apply and rerun plan');
  apply.onclick=()=>{
    if(state.planExport!==session||$('rpRun').disabled)return;
    const edits=collectCutFields(fields);
    if(!edits)return;
    for(const [key,value] of Object.entries(edits)){
      $('stageCutoffs').querySelector('[data-cut="'+key+'"]').value=value;
    }
    $('rpRun').click();
    $('researchRunStatus').scrollIntoView({block:'center'});
  };
  fields.append(apply);
  body.append(fields);
}
