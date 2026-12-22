'use strict';

const themeChoices=[
  ['indigo','靛蓝','Indigo'],['jade','青绿','Jade'],['sand','暖沙','Sand'],['plum','烟紫','Plum']
];
let chosenTheme='indigo';
try{
  const saved=localStorage.getItem('transcriptome-theme');
  if(themeChoices.some(([id])=>id===saved))chosenTheme=saved;
}catch{ /* The current session can still use the chosen theme. */ }
function renderTheme(){
  document.documentElement.dataset.theme=chosenTheme;
  $('themeCaption').textContent=lng('页面底色','Page theme');
  options('themePicker',themeChoices.map(([id,zh,en])=>[id,lng(zh,en)]),chosenTheme);
}
$('themePicker').onchange=()=>{
  chosenTheme=$('themePicker').value;
  document.documentElement.dataset.theme=chosenTheme;
  try{localStorage.setItem('transcriptome-theme',chosenTheme);}catch{}
};
$('language').addEventListener('click',renderTheme);
renderTheme();

const figureStyleLabel=document.createElement('label');
const figureStyleCaption=document.createElement('span');
const figureStylePicker=document.createElement('select');
figureStylePicker.id='figureStylePicker';
figureStyleLabel.append(figureStyleCaption,figureStylePicker);
$('themePicker').closest('label').after(figureStyleLabel);
try{state.cleanFigures=localStorage.getItem('transcriptome-figure-style')!=='default';}catch{}
function renderFigureStyle(){
  figureStyleCaption.textContent=lng('图表风格','Figure style');
  options('figureStylePicker',[['default',lng('标准','Standard')],['clean',lng('论文简洁','Clean publication')]],state.cleanFigures?'clean':'default');
  figureStylePicker.title=lng('适用于火山图、GSVA、免疫浸润评分和区域曼哈顿图','Applies to the volcano, GSVA, immune scoring, and regional Manhattan plots');
}
figureStylePicker.onchange=()=>{
  state.cleanFigures=figureStylePicker.value==='clean';
  try{localStorage.setItem('transcriptome-figure-style',figureStylePicker.value);}catch{}
  if(state.result)renderResults();
  const gsva=state.advancedReports?.gsva;
  if(gsva)drawGsva(gsva.figureData);
  const immune=state.advancedReports?.immune;
  if(immune)drawImmuneScores(immune.figureData);
  if(geneticResults.coloc)plotRegionalManhattan(geneticResults.coloc.plot);
  for(const plot of ['volcano','gsvaAdvancedPlot','gsvaHeatmap','gsvaBoxplots','immuneAdvancedPlot','immuneHeatmap','immuneBoxplots','lm22All','colocRegionPlot']){
    clearDownload(document.querySelector('[data-plot='+plot+']').nextElementSibling);
  }
  invalidateWord();
};
$('language').addEventListener('click',renderFigureStyle);
renderFigureStyle();
