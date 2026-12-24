'use strict';

function applyPersonalChart(){
  for(const id of ['volcano','pca'])clearDownload(document.querySelector(`[data-plot=${id}]`).nextElementSibling);
  invalidateWord();
  drawVolcano(state.result);
  state.planExport?.changed($('volcano'));
}
function annotateVolcano(command,stay=false){
  if(!state.result)return lng('请先运行差异分析。','Run differential analysis first.');
  if(/清除|取消|移除|clear|remove/i.test(command)){
    state.volcanoLabels=[];
    applyPersonalChart();
    return lng('已清除火山图标注。','Volcano labels cleared.');
  }
  const requestedDirection=/上调|up[- ]?regulated/i.test(command)?'up':/下调|down[- ]?regulated/i.test(command)?'down':'';
  const ranked=requestedDirection&&/最显著|第一|排名最高|most significant|top[- ]ranked/i.test(command);
  if(ranked){
    const row=state.result.rows.filter(row=>row.call===requestedDirection)
      .sort((a,b)=>a.q-b.q||a.p-b.p||a.id.localeCompare(b.id))[0];
    if(!row)return lng('当前阈值下没有这一方向的显著基因。','No significant features in this direction at the current cutoffs.');
    const label=row.gene||row.id;
    if(state.volcanoLabels.length>=12&&!state.volcanoLabels.some(item=>item.id===row.id))
      return lng('火山图最多保留 12 个标注，请先清除旧标注。','The volcano plot supports 12 labels. Clear the current labels first.');
    state.volcanoLabels=[...state.volcanoLabels.filter(item=>item.id!==row.id),{id:row.id,label}];
    applyPersonalChart();
    if(!stay)goToView('charts');
    return lng(`按 FDR 排名已选中 ${label}（log₂FC ${fmt(row.fc)}，FDR ${fmt(row.q)}）。`,`Selected ${label} by FDR (log₂FC ${fmt(row.fc)}, FDR ${fmt(row.q)}).`);
  }
  const names=[...new Set((command.match(/[a-z0-9][a-z0-9_.-]*/gi)||[])
    .filter(x=>! /^(label|highlight|show|add|volcano|plot|on|the|gene|genes|and)$/i.test(x)).map(x=>x.toUpperCase()))];
  if(!names.length)return lng('请输入基因符号或探针 ID，例如：标注 CDKN1A、CDKN2A。','Enter gene symbols or probe IDs, for example: label CDKN1A and CDKN2A.');
  if(names.length>12)return lng('一次可标注最多 12 个基因或探针。','You can label up to 12 genes or probes at once.');
  const found=[],missing=[];
  for(const name of names){
    const row=state.result.rows.find(r=>r.id.toUpperCase()===name)||
      state.result.rows.find(r=>r.gene?.toUpperCase()===name);
    if(row)found.push({id:row.id,label:row.gene||row.id});
    else missing.push(name);
  }
  if(found.length){
    const labels=new Map(state.volcanoLabels.map(row=>[row.id,row]));
    for(const row of found)labels.set(row.id,row);
    if(labels.size>12)return lng('火山图最多保留 12 个标注，请先清除旧标注。','The volcano plot supports 12 labels. Clear the current labels first.');
    state.volcanoLabels=[...labels.values()];
    applyPersonalChart();
  }
  return [
    found.length?lng('已在火山图标记：','Marked on the volcano plot: ')+found.map(row=>row.label).join(', ')+
      lng('。同一基因有多个探针时，默认标记 P 值最小的探针。','. For genes with multiple probes, the smallest P value takes precedence.'): '',
    missing.length?lng('本次结果未找到：','Absent from this run: ')+missing.join(', '): ''
  ].filter(Boolean).join('\n');
}
