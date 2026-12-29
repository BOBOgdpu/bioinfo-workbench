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
  const split = dock.length > 6 ? Math.ceil(dock.length / 2) : dock.length;
  group('探索性分子对接', 'Exploratory molecular docking', dock.slice(0,split));
  group('其余预测构象', 'Additional predicted poses', dock.slice(split));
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
    const target = groups.find(x => x.panels.some(p => p.name === anchor))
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
  // Two long panels fit best stacked. Reserve a larger row for dense heatmaps
  // or LM22 plots, and put the score summary above pairs of docking poses.
  const columns = panels.length < 3 ? 1 : 2;
  const width = columns === 1 ? 1840 : 2480;
  const margin = 24, gap = 32, heading = 64;
  const tiles = [];
  let y = margin;
  for (let i=0; i<panels.length;) {
    const workflow = i===0 && panels[i].name==='sen-workflow' && panels.length%2===1;
    const summary = workflow || (i===0 && panels[i].name==='tox-dock-scores' && panels.length%2===1);
    const row = panels.slice(i,i+(summary ? 1 : columns));
    i += row.length;
    const slot = (width - 2*margin - gap*(row.length-1)) / row.length;
    const wide = row.length === 1 && columns === 2;
    const height = Math.min(workflow ? width*.47 : wide ? width*.71 : width*1.14,
      Math.max(...row.map(({canvas}) => slot * canvas.height / canvas.width)));
    for (const [j,{canvas,name}] of row.entries()) {
      const scale = Math.min(slot/canvas.width, height/canvas.height);
      const w = canvas.width*scale, h = canvas.height*scale;
      const x = margin + j*(slot+gap) + (slot-w)/2;
      const top = y + heading + (height-h)/2;
      const letterX=name?.startsWith('sen-')?margin+j*(slot+gap):x;
      tiles.push({canvas, x, top, w, h, scale, letterX, baseline:y+48});
    }
    y += heading + Math.ceil(height) + gap;
  }
  const page = document.createElement('canvas');
  page.width = width;
  page.height = y - gap + margin;
  const ctx = figureContext(page), scene = vectorScenes.get(page);
  ctx.fillStyle = '#ffffff';
  ctx.fillRect(0,0,page.width,page.height);
  ctx.imageSmoothingQuality = 'high';
  ctx.fillStyle = '#16283e';
  ctx.font = 'bold 52px Arial, sans-serif';
  for (const [i,{canvas,x,top,w,h,scale,letterX,baseline}] of tiles.entries()) {
    if (!(w>0 && h>0 && x>=margin-.1 && top>=baseline &&
          x+w<=page.width-margin+.1 && top+h<=page.height-margin+.1)) {
      throw Error('Invalid panel bounds for '+panels[i].name);
    }
    if(labelPanels)ctx.fillText(figurePanelLetter(i),letterX+6,baseline);
    ctx.drawImage(canvas,x,top,w,h);
    // Embed unmodified drawing commands. vectorFile applies the paper palette
    // once to the complete sheet, preserving panel-specific color edits.
    const source = vectorScenes.get(canvas);
    const style = source?.palette ? ' style="filter:'+xml(source.palette)+'"' : '';
    const content = source ? source.nodes.join('') :
      '<image width="'+canvas.width+'" height="'+canvas.height+'" href="'+canvas.toDataURL()+'"/>';
    scene.nodes.push('<g transform="translate('+x+' '+top+') scale('+scale+')"'+style+'>'+content+'</g>');
    scene.adjustedLabels += source?.adjustedLabels || 0;
  }
  return page;
}

async function toxCompositeFigures(d, previews) {
  return toxFigureGroups(previews).map(group => {
    const {panels} = group;
    const keys = panels.map(p => p.name);
    function legend(zh) {
      const heading = zh ? group.zh : group.en;
      const descriptions = panels.map(({name,caption},i) => {
        const label = d.labels[name]?.[zh ? 0 : 1] || caption || name;
        return '('+figurePanelLetter(i)+') '+label.trim();
      });
      return (heading ? heading+(zh ? '。' : '. ') : '') + descriptions.join(' ');
    }
    return {canvas:toxFigureCanvas(panels), keys, en:legend(false), zh:legend(true)};
  });
}
