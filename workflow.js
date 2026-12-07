'use strict';

const flowSteps=[];
const flowBranches=[
  [['差异分析','样本质控'],['比较设计与质控','Contrast and QC']],
  [['通路富集','GSEA','GSVA','样本通路评分','免疫浸润评分'],['功能与表型','Function and phenotype']],
  [['PPI 与枢纽基因','TF–靶基因网络','WGCNA','基因交集','基因表达与相关性','虚拟敲除（网络）'],['候选基因与网络','Candidate genes and networks']],
  [['机器学习预测'],['预测建模','Prediction']],
  [['孟德尔随机化','共定位'],['遗传证据','Genetic evidence']]
];
function addFlow(title,detail){
  flowSteps.push({title,detail});
  renderFlow();
}
function resetFlow(){
  flowSteps.length=0;
  renderFlow();
}
function renderFlow(){
  const panel=document.getElementById('workflow');
  const english=document.documentElement.lang.startsWith('en');
  panel.querySelector('h2').textContent=english?'Analysis workflow':'分析流程';
  panel.querySelector('p').textContent=flowSteps.length?
    (english?'Grouped by question · numbers show execution order':'按研究问题分支，序号表示执行顺序'):
    (english?'Completed analyses will appear here.':'运行分析后，这里会显示步骤、筛选条件和输入数量。');
  const root=panel.querySelector('ol');
  root.replaceChildren();
  for(const [members,heading] of flowBranches){
    const steps=flowSteps.map((step,index)=>({...step,index})).filter(step=>members.includes(step.title[0]));
    if(!steps.length)continue;
    const branch=document.createElement('li'),label=document.createElement('b'),list=document.createElement('ol');
    branch.className='flow-branch';label.textContent=heading[english?1:0];branch.append(label,list);root.append(branch);
    for(const {title,detail,index} of steps){
    const item=document.createElement('li'),number=document.createElement('span'),name=document.createElement('strong'),text=document.createElement('small');
    number.textContent=index+1;
    name.textContent=title[english?1:0];
    text.textContent=detail;
    item.append(number,name,text);
    list.append(item);
    }
  }
}
document.getElementById('language').addEventListener('click',()=>queueMicrotask(renderFlow));
renderFlow();
