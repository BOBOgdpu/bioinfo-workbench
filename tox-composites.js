'use strict';

// Keep the panel order common to the image, both legends and the ZIP index.
// Only completed analyses have previews. A missing result must not leave a
// blank slot, a gap in the lettering, or a reference to a nonexistent panel.
function toxFigureGroups(previews) {
  const pending = new Map(previews.map(p => [p.name, p]));
  const groups = [];
  function group(zh, en, names) {
    const panels = [];
    for (const name of names) {
      if (!pending.has(name)) continue;
      panels.push(pending.get(name));
      pending.delete(name);
    }
    if (panels.length) groups.push({zh, en, panels});
  }

  group('研究设计与基因交集', 'Study design and gene overlap',
    ['Study-workflow', 'tox-overlap']);
  group('差异表达与样本质控', 'Differential expression and sample variation',
    ['volcano', 'pca', 'heat']);
  group('交集基因的功能与互作', 'Functional context of shared genes',
    ['tox-enrichment', 'tox-network']);
  group('免疫组成与表达关联', 'Immune composition and expression patterns',
    ['tox-immune', 'tox-correlations', 'immune-all-boxes']);
  group('枢纽基因与调控注释', 'Prioritized genes and regulatory annotations',
    ['Hub-expression', 'tox-regulators']);

  // Keep the summary with the first poses. Split large series symmetrically
  // so a single structure is never stranded on a separate manuscript page.
  const dock = [...pending.keys()].filter(name => name.startsWith('tox-dock-'));
  dock.sort((a,b) => a.localeCompare(b, 'en', {numeric:true}));
  const scores = dock.indexOf('tox-dock-scores');
  if (scores > 0) dock.unshift(...dock.splice(scores,1));
  const pages = Math.ceil(dock.length / 4);
  let start = 0;
  for(let i=0; i<pages; i++){
    const count = Math.ceil((dock.length-start)/(pages-i));
    group(i?'其余预测构象':'探索性分子对接',
      i?'Additional predicted poses':'Exploratory molecular docking', dock.slice(start,start+count));
    start += count;
  }
  group('补充分析', 'Additional analyses', [...pending.keys()]);

  // Sparse runs, e.g. enrichment without a STRING network, may yield just
  // one plot for a topic. Attach it to the most closely related output.
  for (const g of [...groups]) {
    if (g.panels.length !== 1 || groups.length < 2) continue;
    const key = g.panels[0].name;
    const anchor = {
      'tox-enrichment':'tox-overlap', 'tox-network':'Hub-expression',
      'Hub-expression':'tox-network', 'tox-regulators':'tox-network',
      'tox-immune':'tox-correlations', 'tox-dock-scores':'Hub-expression'
    }[key];
    const target = groups.find(x => x.panels.length<4 && x.panels.some(p => p.name === anchor))
      || groups.findLast(x => x !== g && x.panels.length < 4 &&
        !x.panels[0].name.startsWith('tox-dock-'));
    if (!target || target === g) continue;
    target.panels.push(...g.panels);
    target.zh = '';
    target.en = '';
    groups.splice(groups.indexOf(g),1);
  }
  return groups;
}

function toxFigureCanvas(panels,labelPanels=true) {
  return composeFigurePage(panels,0,labelPanels).canvas;
}

async function toxCompositeFigures(d, previews) {
  return toxFigureGroups(previews).map(group => {
    const {panels} = group;
    const keys = panels.map(p => p.name);
    function legend(zh) {
      const title = zh ? group.zh || '联合分析结果' : group.en || 'Combined results';
      const descriptions = panels.map(({name,caption},i) => {
        const label = d.labels[name]?.[zh ? 0 : 1] || caption || name;
        return '('+figurePanelLetter(i)+') '+label.trim();
      });
      return {title,caption:descriptions.join(' ')};
    }
    return {canvas:toxFigureCanvas(panels), composed:true, keys, plate:{en:legend(false),zh:legend(true)}};
  });
}
