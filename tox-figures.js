'use strict';

// The caller applies the paper palette once, after all panels have been drawn.
// Use the shared recording context so the accompanying SVG retains editable text.
function toxFigures(d) {
  const figures = [];
  const width = 1120, mid = width / 2;
  const ink = '#182F43', muted = '#506579', grid = '#DFE7EC', white = '#FFFFFF';
  const blue = '#216695', red = '#BE5237', teal = '#11776E', gray = '#727F8B';
  const fmt = n => Number(n).toLocaleString('en-US');
  const count = (n,label) => fmt(n)+' '+label+(n===1 ? '' : 's');
  const unique = values => [...new Set(values)];
  const stars = q => Number.isFinite(q) && q < .05 ? (q < .001 ? '***' : q < .01 ? '**' : '*') : '';
  const starLegend = 'BH-adjusted P     * < 0.05      ** < 0.01      *** < 0.001';
  const orderP = (a,b) => a.q - b.q || a.p - b.p;
  const variation = v => v < 0 ? blue : v > 0 ? red : gray;
  const contrast = d.test + ' (n = ' + d.nTest + ') vs ' + d.ref + ' (n = ' + d.nRef + ')';
  const ctd = d.chemicalId ? 'CTD ' + d.chemicalId : '';
  const chemical = d.chemical + (ctd ? ' (' + ctd + ')' : '');
  const chemicalZh = toxChemicalName(d,true) + (ctd ? '（' + ctd + '）' : '');
  const nodes = unique(d.edges.flatMap(e => [e.a,e.b]));
  const hubNames = d.hubs.map(h => h.gene);
  let ctx;

  function text(value,x,y,size=22,color=ink,align='center',bold=false,limit=width-80) {
    ctx.fillStyle = color;
    ctx.font = (bold ? 'bold ' : '') + size + 'px Arial, sans-serif';
    ctx.textAlign = align;
    ctx.fillText(String(value),x,y,limit);
  }

  function line(x1,y1,x2,y2,color=grid,weight=1.5) {
    ctx.strokeStyle = color;
    ctx.lineWidth = weight;
    ctx.beginPath();
    ctx.moveTo(x1,y1);
    ctx.lineTo(x2,y2);
    ctx.stroke();
  }

  function dot(x,y,r,fill,border=fill,weight=1) {
    ctx.beginPath();
    ctx.arc(x,y,r,0,Math.PI*2);
    ctx.fillStyle = fill;
    ctx.fill();
    ctx.lineWidth = weight;
    ctx.strokeStyle = border;
    ctx.stroke();
  }

  function panel(key,height,title,subtitle,en,zh) {
    const canvas = document.createElement('canvas');
    canvas.width = width * 2;
    canvas.height = height * 2;
    canvas.setAttribute('aria-label',title);
    ctx = figureContext(canvas);
    ctx.setTransform(2,0,0,2,0,0);
    ctx.fillStyle = white;
    ctx.fillRect(0,0,width,height);
    text(title,mid,53,35,ink,'center',true);
    text(subtitle,mid,94,22,muted);
    figures.push({key,canvas,en,zh});
  }

  function workflow() {
    const branches = [];
    if (d.terms.length) {
      branches.push(['Pathway analysis',count(d.terms.length,'term'),unique(d.terms.map(t=>t.library)).join('  ·  ')]);
    }
    if (nodes.length) {
      branches.push(['Interaction network',count(nodes.length,'protein'),count(d.edges.length,'STRING edge')]);
    }
    if (hubNames.length) {
      branches.push(['Hub prioritization',count(hubNames.length,'hub'),
        d.tf.length ? count(unique(d.tf.map(e=>e.tf)).length,'annotated TF') : 'Degree ∩ MCC']);
    }
    if(d.structures.runs.length){
      branches.push([d.structures.separate?'Dimer docking':'Hub docking',count(d.structures.runs.length,'receptor'),'PubChem CID '+d.structures.cid]);
    }
    const tail = branches.length ? 650 : 483;
    panel('workflow',tail + (d.immune.length ? 119 : 0),'Study design and evidence integration',
      d.source + '    ·    ' + contrast + (d.cohort.paired?'    ·    '+count(d.cohort.paired,'paired participant'):''),
      'Differentially expressed genes were intersected with genes associated with '+chemical+' within the tested background.',
      '在本次检验的基因背景中，将差异基因与'+chemicalZh+'相关基因取交集。');
    const inputs = [
      [280,blue,'Expression contrast',count(d.degCount,'DEG'),count(d.background,'tested gene')],
      [840,teal,ctd || 'Chemical associations',count(d.targetCount,'measured gene'),d.chemical]
    ];
    for (const [x,color,head,value,sub] of inputs) {
      text(head,x,165,25,color,'center',true);
      text(value,x,214,35,ink,'center',true,485);
      text(sub,x,249,22,muted,'center',false,490);
      ctx.beginPath();
      ctx.moveTo(x,275);
      ctx.bezierCurveTo(x,325,mid,275,mid,334);
      ctx.strokeStyle = color;
      ctx.lineWidth = 3;
      ctx.stroke();
      dot(x,275,5,color);
    }
    ctx.fillStyle = '#EDF5F6';
    ctx.beginPath();
    ctx.roundRect(mid-232,334,464,112,56);
    ctx.fill();
    text(fmt(d.overlap.length),mid,389,45,teal,'center',true);
    text(d.overlap.length===1 ? 'Shared gene' : 'Shared genes',mid,423,24,ink);
    for (const [i,branch] of branches.entries()) {
      const col = width / branches.length;
      const x = (i+.5) * col;
      ctx.beginPath();
      ctx.moveTo(mid,446);
      ctx.bezierCurveTo(mid,500,x,455,x,509);
      ctx.lineWidth = 2.5;
      ctx.strokeStyle = gray;
      ctx.stroke();
      dot(x,509,5,gray);
      text(branch[0],x,550,24,ink,'center',true,col-25);
      text(branch[1],x,588,26,blue,'center',true,col-25);
      text(branch[2],x,620,20,muted,'center',false,col-26);
    }
    if (d.immune.length) {
      line(60,tail+5,width-60,tail+5);
      text('Parallel analysis of the expression matrix',mid,tail+48,23,ink,'center',true);
      const methods = unique(d.immune.map(r=>r.method));
      const labels = methods.map(m=>m+'  ·  '+count(d.immune.filter(r=>r.method===m).length,'cell population'));
      if (d.correlations.length) labels.push(count(d.correlations.length,'hub–cell pair'));
      text(labels.join('      /      '),mid,tail+86,22,muted);
    }
  }

  function overlap() {
    const hits = d.overlap.filter(h=>Number.isFinite(h.fc)).sort((a,b)=>a.q-b.q || Math.abs(b.fc)-Math.abs(a.fc)).slice(0,10);
    const center = hits.length ? 284 : mid;
    panel('overlap',666,hits.length ? 'Shared genes and expression changes' : 'Gene set overlap',chemical+'    ·    '+contrast,
      'Region counts use unique measured genes for '+chemical+'. Circle areas are schematic.' +
      (hits.length ? ' Signed log₂ fold changes are shown for '+count(hits.length,'shared gene')+' ranked by BH-adjusted P.' : ''),
      chemicalZh+'相关基因与差异基因按实测基因去重计数，圆面积仅作示意。' +
      (hits.length ? '按 BH 校正 P 值排序，展示前 '+hits.length+' 个交集基因的 log₂ 倍数变化。' : ''));
    const gap = d.overlap.length ? 91 : 205;
    text('DEGs',center-Math.max(gap,136),182,24,blue,'center',true);
    text('Chemical set',center+Math.max(gap,122),182,24,teal,'center',true);
    for (const [x,color] of [[center-gap,blue],[center+gap,teal]]) {
      ctx.globalAlpha = .12;
      dot(x,363,146,color);
      ctx.globalAlpha = 1;
      ctx.strokeStyle = color;
      ctx.lineWidth = 3;
      ctx.stroke();
    }
    text(fmt(d.degCount-d.overlap.length),center-Math.max(gap,144),375,35,blue,'center',true,132);
    text(fmt(d.overlap.length),center,375,36,ink,'center',true,84);
    text(fmt(d.targetCount-d.overlap.length),center+Math.max(gap,144),375,35,teal,'center',true,132);
    text(count(d.background,'tested gene'),center,573,24,ink,'center',true);
    text(d.overlap.length ? 'Schematic areas' : 'No genes shared at the selected thresholds',center,608,20,muted);
    if (!hits.length) return;
    line(551,140,551,603);
    const bound = Math.max(1,Math.ceil(Math.max(...hits.map(h=>Math.abs(h.fc)))));
    const pos = n => 889 + n/bound * 159;
    const low = 179, high = 491;
    text('Shared genes ranked by adjusted P',823,148,23,ink,'center',true,495);
    for (const n of [-bound,0,bound]) {
      line(pos(n),low,pos(n),high+29,n ? grid : muted,n ? 1.4 : 2);
      text(n,pos(n),high+62,21,muted);
    }
    const step = (high-low+20)/hits.length;
    hits.forEach((h,i)=>{
      const y = low+(i+.5)*step;
      text(h.gene,705,y+7,21,ink,'right',true,127);
      line(pos(0),y,pos(h.fc),y,variation(h.fc),3);
      dot(pos(h.fc),y,8,variation(h.fc));
    });
    text('log₂ fold change',889,599,23,ink);
  }

  function enrichment() {
    const rows = [];
    for (const library of unique(d.terms.map(t=>t.library))) {
      const terms = d.terms.filter(t=>t.library===library && Number.isFinite(t.q) && t.count>0);
      rows.push(...terms.sort(orderP).slice(0,4));
    }
    if (!rows.length) return;
    const height = 302 + 51*rows.length;
    const logQ = t=>Math.min(30,-Math.log10(Math.max(t.q,1e-30)));
    const max = Math.max(2,Math.ceil(Math.max(...rows.map(logQ))/2)*2);
    const peak = Math.max(...rows.map(t=>t.count));
    const pos = n => 562 + n/max*400;
    const end = height-121;
    const clipped = rows.some(t=>t.q<1e-30);
    panel('enrichment',height,'Functional enrichment of shared genes',
      'Up to four terms per library, ranked by BH-adjusted P',
      'Dots show over-representation statistics. Area scales with the number of shared genes in each term. The dashed line marks BH-adjusted P = 0.05.' +
      (clipped ? ' The plotted scale is capped at 30.' : ''),
      '按库展示校正 P 值最小的至多四个条目。点面积与命中的交集基因数成正比，虚线表示 BH 校正 P = 0.05。'+
      (clipped ? '横坐标上限为 30。' : ''));
    text('Library',72,151,20,muted);
    text('Term',132,151,20,muted,'left');
    text('Genes',1035,151,20,muted);
    for (let i=0;i<=4;i++) {
      const n = max*i/4;
      line(pos(n),172,pos(n),end);
      text(n,pos(n),end+34,20,muted);
    }
    ctx.setLineDash([6,5]);
    const cutoff = pos(-Math.log10(.05));
    line(cutoff,172,cutoff,end,muted,2);
    ctx.setLineDash([]);
    rows.forEach((r,i)=>{
      const y = 198+i*51;
      if (rows[i-1]?.library!==r.library) {
        line(35,y-26,width-35,y-26);
        text(r.library,72,y+7,21,ink,'center',true,92);
      }
      const words = r.term.replaceAll('_',' ').trim();
      ctx.font = '20px Arial';
      if (ctx.measureText(words).width>437) {
        const pivot = words.indexOf(' ',Math.floor(words.length*.39));
        const cut = pivot<0 ? Math.ceil(words.length/2) : pivot;
        text(words.slice(0,cut),132,y-2,19,ink,'left',false,405);
        text(words.slice(cut).trim(),132,y+18,19,ink,'left',false,405);
      } else text(words,132,y+7,20,ink,'left',false,405);
      dot(pos(logQ(r)),y,17*Math.sqrt(r.count/peak),r.q<.05 ? teal : gray);
      text(fmt(r.count),1035,y+7,22,ink);
    });
    line(35,end,width-35,end);
    text('−log₁₀ (BH-adjusted P)'+(clipped?'  ·  capped at 30':''),762,end+82,22,ink);
    dot(49,end+72,7,teal);
    text('Adjusted P < 0.05',67,end+79,20,ink,'left');
    dot(264,end+72,7,gray);
    text('Adjusted P ≥ 0.05',282,end+79,20,ink,'left');
  }

  function network() {
    if (!nodes.length) return;
    const hubs = d.hubs;
    const degrees = new Map(nodes.map(g=>[g,0]));
    for (const {a,b} of d.edges) {
      degrees.set(a,degrees.get(a)+1);
      degrees.set(b,degrees.get(b)+1);
    }
    const others = nodes.filter(g=>!hubs.some(h=>h.gene===g))
      .sort((a,b)=>degrees.get(b)-degrees.get(a) || a.localeCompare(b)).slice(0,72);
    const cx = hubs.length ? 314 : mid, cy = 405;
    const layout = new Map();
    function circle(genes,radius) {
      genes.forEach((g,i)=>{
        const angle = 2*Math.PI*i/genes.length - Math.PI/2;
        const distance = genes.length===1 ? 0 : radius;
        layout.set(g,{x:cx+Math.cos(angle)*distance,y:cy+Math.sin(angle)*distance});
      });
    }
    circle(hubs.map(h=>h.gene),116);
    // Keep an isolated non-hub on the outer ring even if there is just one hub.
    circle(others,218);
    if (others.length===1 && hubs.length) layout.set(others[0],{x:cx,y:cy+218});
    const shown = d.edges.filter(e=>layout.has(e.a)&&layout.has(e.b)).sort((a,b)=>b.score-a.score).slice(0,450);
    const limited = shown.length!==d.edges.length || layout.size!==nodes.length;
    const note = limited ? '    ·    Displaying '+count(layout.size,'protein')+', '+count(shown.length,'edge') : '';
    panel('network',735,'Protein interaction network',
      'STRING    ·    '+count(nodes.length,'protein')+'    ·    '+count(d.edges.length,'edge')+note,
      'Lines indicate STRING associations. '+(hubs.length ? 'Numbered nodes correspond to the listed hubs. Bars give full-network degree. ' : '')+
      (limited ? 'The view retains all prioritized hubs, up to 72 other highest-degree nodes and the 450 strongest links between displayed nodes.' : ''),
      '连线表示 STRING 关联。'+(hubs.length ? '节点编号与右侧枢纽基因对应，条形长度表示完整网络中的度。' : '')+
      (limited ? '图中展示所有优选枢纽及其余度最高的至多 72 个节点，保留所示节点间评分最高的至多 450 条边。' : ''));
    ctx.globalAlpha = shown.length > 200 ? .30 : .60;
    for (const e of shown) {
      const a = layout.get(e.a), b = layout.get(e.b);
      line(a.x,a.y,b.x,b.y,'#94ABBC',1.8);
    }
    ctx.globalAlpha = 1;
    others.forEach(g=>{
      const pt = layout.get(g);
      dot(pt.x,pt.y,others.length>55 ? 7 : 10,'#7CA6BD',white,1.5);
    });
    if (!hubs.length) return;
    const max = Math.max(1,...hubs.map(h=>h.degree));
    text('Hub',686,171,22,muted,'left');
    text('Degree',1023,171,22,muted);
    line(620,186,1070,186);
    hubs.forEach((h,i)=>{
      const pt = layout.get(h.gene);
      dot(pt.x,pt.y,21,teal,white,2);
      text(i+1,pt.x,pt.y+7,20,white,'center',true);
      const y = 191+426*(i+.5)/hubs.length;
      text(i+1,645,y+7,20,teal,'center',true);
      text(h.gene,686,y+7,22,ink,'left',true,122);
      ctx.fillStyle = teal;
      ctx.fillRect(825,y-9,159*h.degree/max,18);
      text(fmt(h.degree),1023,y+7,22,ink);
    });
    line(620,623,1070,623);
    dot(279,683,10,teal);
    text('Prioritized hub',301,690,22,ink,'left');
    if (others.length) {
      dot(557,683,10,'#7CA6BD');
      text('Other connected protein',579,690,22,ink,'left');
    }
  }

  function immune() {
    const data = d.immune.filter(r=>Number.isFinite(r.effect));
    if (!data.length) return;
    const methods = unique(data.map(r=>r.method));
    const groups = methods.map(m=>data.filter(r=>r.method===m).sort((a,b)=>b.effect-a.effect));
    const hasSensitivity = data.some(r=>Number.isFinite(r.sensitivity));
    const plotHeight = 35*Math.max(...groups.map(rows=>rows.length),2);
    const height = 366 + plotHeight;
    const col = (width-48)/methods.length;
    const paired=d.immuneTest==='Paired t';
    const effectName=paired?'Signed-rank effect':'Rank-biserial effect';
    const testZh=paired?'配对 t 检验':d.immuneTest==='Participant CR2'?'参与者聚类稳健检验（CR2）':'Wilcoxon 秩和检验';
    panel('immune',height,'Immune cell contrasts',contrast+'    ·    '+d.immuneTest,
      effectName+'s describe the direction of rank differences. Stars reflect '+d.immuneTest+' tests with BH adjustment within each method.'+
      (hasSensitivity ? ' Open circles show the sensitivity analysis.' : ''),
      (paired?'配对符号秩效应':'秩二列相关系数')+'描述秩差方向。星号依据'+testZh+'在各方法内经 BH 校正的 P 值。'+
      (hasSensitivity ? '空心圆表示敏感性分析。' : ''));
    groups.forEach((rows,k)=>{
      const start = 25+k*col;
      const left = start+col*.457, right = start+col-63;
      const pos = n => left+(1+n)*(right-left)/2;
      const end = 182+plotHeight;
      text(methods[k],start+col/2,153,25,ink,'center',true);
      for (const n of [-1,-.5,0,.5,1]) {
        line(pos(n),182,pos(n),end,n ? grid : muted,n ? 1.3 : 2);
        text(n,pos(n),end+28,18,muted);
      }
      rows.forEach((r,i)=>{
        const y = 182+plotHeight*(i+.5)/rows.length, x = pos(r.effect);
        text(r.name,left-20,y+7,20,ink,'right',false,left-start-26);
        line(pos(0),y,x,y,variation(r.effect),3);
        if (Number.isFinite(r.sensitivity)) dot(pos(r.sensitivity),y,10,white,ink,2.2);
        dot(x,y,6,variation(r.effect));
        text(stars(r.q),right+31,y+10,22,ink,'center',true);
      });
    });
    const row = height-100;
    text(effectName,mid,row-21,23,ink);
    dot(98,row+17,7,blue);
    text('Higher in '+d.ref,117,row+24,20,ink,'left',false,270);
    dot(415,row+17,7,red);
    text('Higher in '+d.test,434,row+24,20,ink,'left',false,270);
    if (hasSensitivity) {
      dot(750,row+17,9,white,ink,2.2);
      text('Sensitivity analysis',771,row+24,20,ink,'left');
    }
    text(starLegend,mid,row+68,20,muted);
  }

  function correlations() {
    const rows = d.correlations.filter(r=>Number.isFinite(r.rho));
    if (!rows.length) return;
    const names = unique(rows.map(r=>r.name));
    const genes = unique(rows.map(r=>r.gene));
    const shown = unique([...hubNames.filter(g=>genes.includes(g)),...genes]).slice(0,10);
    const cell = Math.min(166,770/shown.length);
    const start = mid+120-cell*shown.length/2;
    const height = 302+39*names.length;
    panel('correlations',height,'Hub expression and immune composition',
      'LM22 relative fractions    ·    Spearman rank correlation'+(d.cohort.repeated?'    ·    '+count(d.cohort.units,'participant mean'):''),
      'Color shows Spearman ρ. Stars denote BH-adjusted P. A dash indicates a missing estimate.'+
      (shown.length<genes.length ? ' The first ten hubs are shown.' : ''),
      '颜色表示 Spearman 秩相关系数，星号依据 BH 校正 P 值，短横线表示缺少估计值。'+
      (shown.length<genes.length ? '展示前十个枢纽基因。' : ''));
    const byName = new Map(names.map(name=>[name,new Map()]));
    for (const row of rows) byName.get(row.name).set(row.gene,row);
    const color = r=>{
      const target = r>0 ? [180,51,60] : [30,89,145];
      return 'rgb('+target.map(v=>Math.round(247+(v-247)*Math.abs(r))).join(',')+')';
    };
    shown.forEach((gene,i)=>text(gene,start+(i+.5)*cell,152,20,ink,'center',true,cell-5));
    names.forEach((name,j)=>{
      const y = 169+39*j;
      text(name,start-14,y+26,20,ink,'right',false,start-48);
      shown.forEach((gene,i)=>{
        const row = byName.get(name).get(gene);
        const x = start+i*cell;
        if (!row) {
          text('–',x+cell/2,y+26,20,gray);
          return;
        }
        ctx.fillStyle = color(row.rho);
        ctx.fillRect(x,y,cell-2,37);
        text(stars(row.q),x+cell/2,y+30,23,Math.abs(row.rho)>.67 ? white : ink,'center',true);
      });
    });
    const bar = height-93;
    text('Spearman ρ',322,bar+18,20,muted,'right');
    for (let i=0;i<101;i++) {
      ctx.fillStyle = color(i/50-1);
      ctx.fillRect(403+3.8*i,bar,4,20);
    }
    text('−1',381,bar+18,19,ink);
    text('0',595,bar+43,19,ink);
    text('+1',816,bar+18,19,ink);
    text(starLegend,mid,height-21,20,muted);
  }

  function regulators() {
    if (!d.tf.length) return;
    const allGenes = unique(d.tf.map(r=>r.gene));
    const targets = unique([...hubNames.filter(g=>allGenes.includes(g)),...allGenes]).slice(0,10);
    const links = new Map();
    for (const {gene,tf,mode} of d.tf) {
      if (!targets.includes(gene)) continue;
      if (!links.has(tf)) links.set(tf,new Map());
      const map = links.get(tf);
      if (!map.has(gene)) map.set(gene,new Set());
      map.get(gene).add(['Activation','Repression'].includes(mode) ? mode : 'Unknown');
    }
    const factors = [...links.keys()].sort((a,b)=>links.get(b).size-links.get(a).size || a.localeCompare(b)).slice(0,18);
    const limited = factors.length < links.size || targets.length < allGenes.length;
    const height = 306+52*Math.max(2,factors.length);
    panel('regulators',height,'Transcription factor annotations of hub genes',
      'Regulators in rows    ·    Target genes in columns',
      'TF–hub annotations are computational predictions and do not demonstrate direct regulation. Dashed gray lines indicate an unannotated direction.'+
      (limited ? ' We display the 18 TFs with the most annotated hub targets.' : ''),
      '转录因子与枢纽基因的注释交集为计算预测，无法证实直接调控。灰色虚线表示调控方向缺失。'+
      (limited ? '展示对这些枢纽注释覆盖最多的 18 个转录因子。' : ''));
    function link(x,y,len,mode) {
      const color = mode==='Activation' ? red : mode==='Repression' ? blue : gray;
      const end = x+len/2;
      ctx.setLineDash(mode==='Unknown' ? [6,4] : []);
      line(x-len/2,y,end,y,color,3);
      ctx.setLineDash([]);
      if (mode==='Unknown') return;
      line(end-10,y-6,end,y,color,3);
      line(end-10,y+6,end,y,color,3);
    }
    const cell = Math.min(196,840/targets.length);
    const start = mid+92-cell*targets.length/2;
    const length = Math.min(68,cell*.65);
    const step = (height-306)/factors.length;
    targets.forEach((g,i)=>text(g,start+(i+.5)*cell,156,22,ink,'center',true,cell-10));
    text('TF',start-27,156,21,muted,'right',true);
    factors.forEach((tf,j)=>{
      const y = 178+step*(j+.5);
      line(start-195,y-step/2,start+cell*targets.length,y-step/2);
      text(tf,start-27,y+7,22,ink,'right',true,156);
      targets.forEach((gene,i)=>{
        const x = start+cell*(i+.5);
        const modes = [...(links.get(tf).get(gene)||[])];
        modes.forEach((mode,k)=>link(x,y+(k-(modes.length-1)/2)*16,length,mode));
      });
    });
    const end = height-128;
    line(start-195,end,start+cell*targets.length,end);
    for (const [mode,x,label] of [['Activation',126,'Activation'],['Repression',401,'Repression'],['Unknown',701,'Direction unannotated']]) {
      link(x,height-63,52,mode);
      text(label,x+44,height-56,22,ink,'left');
    }
  }

  workflow();
  overlap();
  enrichment();
  network();
  immune();
  correlations();
  regulators();
  return figures;
}

// Render all structural panels from the current run's PDBQT coordinates.
function toxDockFigures(d){
  const {runs,cid,ligand,separate}=d.structures;
  if(!runs.length)return [];
  const figures=[];
  const ink='#193447',muted='#4D6575',teal='#146F74',blue='#35679B',orange='#CF7225';
  const width=1240,height=920;
  let ctx;
  function text(value,x,y,size,color=ink,bold=false,max=width-80,align='center'){
    ctx.fillStyle=color;
    ctx.font=(bold?'bold ':'')+size+'px Arial';
    ctx.textAlign=align;
    ctx.fillText(value,x,y,max);
  }
  function line(a,b,color,weight){
    ctx.strokeStyle=color;
    ctx.lineWidth=weight;
    ctx.beginPath();
    ctx.moveTo(a.x,a.y);
    ctx.lineTo(b.x,b.y);
    ctx.stroke();
  }
  function dot(x,y,r,color){
    ctx.fillStyle=color;
    ctx.beginPath();
    ctx.arc(x,y,r,0,Math.PI*2);
    ctx.fill();
  }
  function panel(key,names,title,subtitle,zh,en){
    const canvas=document.createElement('canvas');
    canvas.width=width;
    canvas.height=height;
    ctx=figureContext(canvas);
    ctx.lineCap='round';
    ctx.fillStyle='white';
    ctx.fillRect(0,0,width,height);
    text(title,620,64,49,ink,true);
    text(subtitle,620,120,34,muted);
    figureNames[key]=names;
    figures.push({key,canvas,zh,en});
  }

  const repeated=runs.some(x=>x.record.repeat);
  panel('tox-dock-scores',['Hub 对接评分','Docking scores'],separate?'Styrene dimer docking':'Docking scores by receptor',ligand+'   ·   PubChem CID '+cid,
    (separate?'仅对接苯乙烯二聚体（CID '+cid+'）。':'')+'各蛋白首位构象的 Vina 评分。'+(repeated?'空心点为独立种子复算。':''),
    (separate?'Styrene dimer only (CID '+cid+'). ':'')+'Vina scores for the top pose of each receptor.'+(repeated?' Open markers show a second seed.':''));
  const scores=runs.flatMap(x=>[x.best,x.record.repeat?.score]).filter(Number.isFinite);
  const low=Math.floor(Math.min(...scores)-.4),high=Math.ceil(Math.max(...scores)+.4);
  const step=Math.max(1,Math.ceil((high-low)/6));
  const px=v=>295+(v-low)/(high-low)*676;
  for(let tick=low;tick<=high;tick+=step){
    const x=px(tick);
    line({x,y:196},{x,y:713},'#DEE7EC',2);
    text(tick,x,766,33,muted);
  }
  for(const [i,run] of runs.entries()){
    const y=197+(i+.5)*515/runs.length;
    const x=px(run.best);
    text(run.gene,254,y+13,37,ink,true,220,'right');
    line({x:295,y},{x:971,y},'#DBE8EB',3);
    dot(x,y,15,teal);
    if(run.record.repeat){
      const other=px(run.record.repeat.score);
      line({x,y},{x:other,y:y-18},blue,3);
      dot(other,y-18,13,blue);
      dot(other,y-18,7,'#FFFFFF');
    }
    text(run.best.toFixed(3),1095,y+13,36,ink,true,210);
  }
  text('Vina score (kcal/mol)',632,832,39,ink,true);
  text(repeated?'Filled: primary seed       Open: repeat seed':'Primary search',625,885,32,muted);
  for(const [i,run] of runs.entries()){
    const {gene,record:r,contacts,pose}=run;
    const qc=run.validation.rmsd[0];
    const search=r.prediction?'P2Rank · low confidence ('+r.prediction.probability+')':
      r.blind?'Blind search':qc==null?'No redocking validation':'Redocking RMSD '+qc.toFixed(2)+' Å';
    panel('tox-dock-pose-'+(i+1),[gene+' 预测构象',gene+' pose'],gene+'   ·   PDB '+r.pdb+'  '+r.chain,
      (separate?'Styrene dimer   ·   ':'')+search+'     /     '+run.best.toFixed(3)+' kcal/mol',
      (separate?'苯乙烯二聚体与 ':'')+gene+' 的首位构象与邻近残基（PDB '+r.pdb+'，链 '+r.chain+'）。'+(r.prediction?'P2Rank 低置信预测位点。':''),
      'Top '+(separate?'styrene dimer ':'')+'pose and nearby residues for '+gene+' (PDB '+r.pdb+', chain '+r.chain+').'+(r.prediction?' Low-confidence P2Rank site.':''));
    const near=contacts.filter(([,dist])=>dist<5);
    const ids=new Set(near.map(([id])=>id));
    const neighbors=structureAtoms(run.protein).filter(a=>ids.has(a.residue));
    // Select an orthographic view with little superposition between ligand atoms.
    const center=[0,1,2].map(j=>avg(pose.map(a=>a.xyz[j])));
    let best=-Infinity,project;
    for(let i=0;i<48;i++){
      const a=i*2.399963,b=Math.acos(1-2*(i+.5)/48);
      const view=atom=>{
        const [x,y,z]=atom.xyz.map((v,k)=>v-center[k]);
        const u=x*Math.cos(a)-y*Math.sin(a),v=x*Math.sin(a)+y*Math.cos(a);
        return {...atom,x:u,y:v*Math.cos(b)-z*Math.sin(b),z:v*Math.sin(b)+z*Math.cos(b)};
      };
      const points=pose.map(view);
      let score=0;
      for(const [j,p] of points.entries())for(const q of points.slice(j+1)){
        score+=Math.min(1.7,Math.hypot(p.x-q.x,p.y-q.y));
      }
      if(score>best){best=score;project=view;}
    }
    const atoms=[...neighbors,...pose].map(project);
    const scale=Math.min(353/Math.max(...atoms.map(p=>Math.abs(p.x))),304/Math.max(...atoms.map(p=>Math.abs(p.y))));
    function draw(list,isLigand){
      const size=isLigand?15:7;
      const color=atom=>{
        const element=atom.atom.slice(0,2);
        if(isLigand&&/^(BR|CL)/i.test(element))return '#559659';
        return {O:'#CB493E',N:'#345EAC',S:'#C49C31',P:'#92549F',F:'#459350'}[element[0]]||(isLigand?orange:'#74A9AE');
      };
      const points=list.map(project).sort((a,b)=>a.z-b.z);
      for(const p of points){
        p.x=397+scale*p.x;
        p.y=484-scale*p.y;
      }
      for(const [j,p] of points.entries())for(const q of points.slice(j+1)){
        if(!isLigand&&p.residue!==q.residue)continue;
        const distance=Math.hypot(...p.xyz.map((v,k)=>v-q.xyz[k]));
        if(distance>1.96)continue;
        for(const atom of [p,q])line(atom,{x:(p.x+q.x)/2,y:(p.y+q.y)/2},color(atom),size*1.14);
      }
      for(const p of points){
        dot(p.x,p.y,size,color(p));
        dot(p.x-size*.32,p.y-size*.32,size*.3,'#FFFFFF98');
      }
    }
    draw(neighbors,false);
    draw(pose,true);
    text('Closest residues',995,241,38,ink,true,402);
    text('Min. distance (Å)',995,294,32,muted);
    for(const [j,[id,dist]] of near.slice(0,5).entries()){
      const y=388+80*j;
      text(id,793,y,33,ink,true,252,'left');
      text(dist.toFixed(2),1186,y,34,teal,true,130,'right');
      line({x:794,y:y+23},{x:1187,y:y+23},'#DCE7EA',2);
    }
    dot(123,861,14,orange);
    text('Ligand carbon',155,873,33,ink,false,273,'left');
    dot(468,861,14,'#74A9AE');
    text('Receptor carbon',500,873,33,ink,false,285,'left');
    if(!near.length)text('None within 5 Å',995,388,32,muted);
    text('Residues < 5 Å',995,873,30,muted,false,423);
  }
  return figures;
}
