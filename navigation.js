'use strict';

const analysisTabs={enrichment:'enrichmentView',expression:'expressionPanel',network:'networkPanel'};
function selectView(view){
  state.assistantStage=({charts:'differential',venn:'overlap'})[view]||view;
  const analysis=Object.hasOwn(analysisTabs,view);
  $('results').hidden=view!=='charts'&&view!=='gallery'&&!analysis;
  $('design').hidden=view!=='charts';
  $('galleryView').hidden=view!=='gallery';
  if(view==='gallery')renderFigureGallery();
  if($('planShortcuts'))showPlanShortcuts(view);
  $('chartView').hidden=view!=='charts';
  $('analysisView').hidden=!analysis;
  $('analysisModules').hidden=!['expression','network'].includes(view);
  for(const [key,id] of Object.entries(analysisTabs)){
    const panel=$(id);
    panel.hidden=key!==view;
    if(key===view&&panel.tagName==='DETAILS')panel.open=true;
  }
  if(view==='enrichment'){
    $('enrichmentPanel').open=true;
    updateEnrichmentSources();
  }
  $('manuscript').hidden=view!=='word';
  $('overlapPanel').hidden=view!=='venn';
  $('history').hidden=view!=='history';
  $('genetics').hidden=view!=='genetics';
  if(view==='genetics'){
    if(!$('mrPanel').open&&!$('colocPanel').open)$('mrPanel').open=true;
    prefillGwasOutcomes();
  }
  if($('sampleQC'))$('sampleQC').hidden=view!=='qc';
  for(const key of ['prediction','deletion','gsea','gsva','ppi','immune','tf','pathwayScores'])if($(key+'Advanced'))$(key+'Advanced').hidden=key!==view;
  if(view==='pathwayScores')loadPathwayScores().catch(error=>message('pathwayScoresAdvancedStatus',error.message,true));
  for(const button of $('outputNav').querySelectorAll('[data-view]')){
    button.setAttribute('aria-pressed',String(button.dataset.view===view));
  }
}
function goToView(view){
  selectView(view);
  $('outputNav').scrollIntoView({block:'start'});
}
$('outputNav').addEventListener('click',event=>{
  const button=event.target.closest('button[data-view]');
  if(button)goToView(button.dataset.view);
});
document.addEventListener('click',event=>{
  const target=event.target.closest('a[href^="#"]');
  if(!target)return;
  const id=target.getAttribute('href');
  const view={'#results':$('allFigures').hidden?'charts':'gallery','#manuscript':'word','#design':'charts'}[id];
  if(id==='#design'&&state.matrix){
    event.preventDefault();
    selectView('charts');
    $('design').scrollIntoView({block:'start'});
    return;
  }
  if(view){event.preventDefault();goToView(view);}
  if(id==='#assistant'){event.preventDefault();$('assistant').open=true;$('assistant').scrollIntoView({block:'start'});$('assistantInput').focus({preventScroll:true});}
});
selectView('charts');
