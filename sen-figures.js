'use strict';

// Each panel is also a standalone, editable figure. Build the legend in the
// same branch as the geometry so skipped analyses never get panel letters.
function senFigures(d) {
  const pages = [];
  const width = 1080, center = width / 2;
  const ink = '#182F43', muted = '#4D6476', grid = '#DFE7EC', white = '#FFFFFF';
  const blue = '#216695', red = '#BE5237', teal = '#11776E', gold = '#B6731B';
  const palette = [blue,red,teal,gold,'#7355A4','#AB4F82','#517A39','#337C93','#815244'];
  const series = [teal,gold,red,blue];
  const valid = Number.isFinite;
  const count = n => Number(n).toLocaleString('en-US');
  const metric = x => valid(x) ? x.toFixed(3) : '–';
  const number = x => String(+x.toPrecision(3)).replace(/^-/,'−');
  const pValue = x => valid(x) ? x < .001 ? '<0.001' : number(x) : '–';
  const month = x => number(x) + ' mo';
  const units = [0,.2,.4,.6,.8,1];
  const unitLabel = x => x.toFixed(1);
  const model = d.model;
  const horizons = model?.horizons || [];
  const labels = d.riskLabel === 'Risk' ? ['Low risk','High risk'] : ['C1',d.k>2 ? 'C2+' : 'C2'];
  const groups = d.counts?.length === 2 ? labels.map((label,i) => label+' (n = '+count(d.counts[i])+')').join('    /    ') : '';
  let ctx;

  function group(zh,en,draw) {
    const panels = [];
    draw(panels);
    if (panels.length) pages.push({zh,en,panels});
  }

  function panel(panels,key,height,titleZh,titleEn,zh,en,subtitle='') {
    const canvas = document.createElement('canvas');
    const scale = 1.6;
    canvas.width = width * scale;
    canvas.height = Math.ceil(height * scale);
    canvas.setAttribute('aria-label',titleEn);
    ctx = figureContext(canvas);
    ctx.setTransform(scale,0,0,scale,0,0);
    rect(0,0,width,height,white);
    text(titleEn,center,53,36,ink,'center',true);
    if (subtitle) text(subtitle,center,95,24,muted);
    panels.push({name:'sen-'+key,canvas,titleZh,titleEn,zh,en});
  }

  function text(value,x,y,size=24,color=ink,align='center',bold=false,limit=width-72) {
    ctx.font = (bold ? 'bold ' : '') + size + 'px Arial, sans-serif';
    ctx.textAlign = align;
    ctx.fillStyle = color;
    ctx.fillText(String(value),x,y,limit);
  }

  function rect(x,y,w,h,fill) {
    ctx.fillStyle = fill;
    ctx.fillRect(x,y,w,h);
  }

  function dot(x,y,r,fill,outline=fill,weight=1) {
    ctx.beginPath();
    ctx.arc(x,y,r,0,2*Math.PI);
    ctx.fillStyle = fill;
    ctx.fill();
    ctx.strokeStyle = outline;
    ctx.lineWidth = weight;
    ctx.stroke();
  }

  function path(points,color,weight=3,dash=[]) {
    if (!points.length) return;
    ctx.beginPath();
    for (const [x,y] of points) ctx.lineTo(x,y);
    ctx.lineJoin = 'round';
    ctx.setLineDash(dash);
    ctx.strokeStyle = color;
    ctx.lineWidth = weight;
    ctx.stroke();
    ctx.setLineDash([]);
  }

  function line(x1,y1,x2,y2,color=grid,weight=1.5,dash=[]) {
    path([[x1,y1],[x2,y2]],color,weight,dash);
  }

  function legend(items,y) {
    const slot = Math.min(318,1000/items.length);
    items.forEach(([label,color,dash],i) => {
      const x = center + slot*(i-items.length/2);
      line(x+15,y-8,x+59,y-8,color,4,dash);
      text(label,x+71,y,23,ink,'left',false,slot-76);
    });
  }

  // Place endpoints on rounded ticks while keeping data, including negative
  // decision-curve values and very short follow-up, inside the plotting area.
  function ticks(lo,hi,n=5) {
    if (lo === hi) hi += 1;
    const raw = (hi-lo)/n;
    const base = 10**Math.floor(Math.log10(raw));
    const step = [1,2,2.5,5,10].find(v => v*base >= raw) * base;
    const start = Math.floor(lo/step + 1e-10);
    const end = Math.ceil(hi/step - 1e-10);
    return Array.from({length:end-start+1},(_,i) => +((start+i)*step).toPrecision(10));
  }

  function axis(xt,yt,xLabel,yLabel,{top=155,bottom=630,left=155,right=1020,xf=number,yf=number}={}) {
    const x = v => left+(right-left)*(v-xt[0])/(xt.at(-1)-xt[0]);
    const y = v => bottom-(bottom-top)*(v-yt[0])/(yt.at(-1)-yt[0]);
    for (const t of yt) {
      line(left,y(t),right,y(t));
      text(yf(t),left-18,y(t)+8,23,muted,'right',false,left-83);
    }
    for (const t of xt) {
      line(x(t),bottom,x(t),bottom+8,muted,2);
      text(xf(t),x(t),bottom+39,23,muted);
    }
    line(left,top,left,bottom,muted,2);
    line(left,bottom,right,bottom,muted,2);
    text(xLabel,(left+right)/2,bottom+84,26);
    ctx.save();
    ctx.translate(42,(top+bottom)/2);
    ctx.rotate(-Math.PI/2);
    text(yLabel,0,0,26,ink,'center',false,bottom-top+60);
    ctx.restore();
    return {x,y};
  }

  function workflow(panels) {
    const genes = n => count(n)+(n===1 ? ' gene' : ' genes');
    const extras = [];
    const join = parts => parts.filter(Boolean).join('     ·     ');
    const hits = (label,rows) => rows?.length
      ? label+' '+count(rows.filter(t=>valid(t.q) && t.q<.05).length)+'/'+count(rows.length)
      : '';
    const ora = join(['GO BP','KEGG'].map(lib=>hits(lib,d.terms?.filter(t=>t.library===lib))));
    const pathways = join([hits('GSEA',d.gsea),hits('GSVA',d.gsva)]);
    if (ora || pathways) extras.push(['Pathways at BH-adjusted P < 0.05',ora,pathways && 'Hallmark    '+pathways]);
    const cells = join([d.immune?.length && count(d.immune.length)+' LM22 cell types',
      d.markers?.length && count(d.markers.length)+' checkpoint genes']);
    const scores = join([d.mcpStats && 'MCP-counter',d.xcell && 'xCell',d.combined && 'ESTIMATE']);
    if (cells || scores) extras.push(['Immune and stromal profiles',cells,scores]);
    const source = /^[\x20-\x7E]{1,70}$/.test(d.source || '') ? d.source+'    ·    ' : '';
    const end = model || d.modules?.length || d.de ? 611 : 414;
    panel(panels,'workflow',end+(extras.length ? 156 : 0),'研究流程','Study design',
      (model ? '在嵌套交叉验证的训练折内从可变 CellAge 基因中筛选预后特征。' : '基于可变 CellAge 基因进行表达聚类。')+
        (!model && d.k>2 && d.de ? 'C2+ 表示合并 C2 至 C'+d.k+'。' : '')+
        (ora || pathways ? '通路数字为各检验家族中 BH 校正 P < 0.05 的条目数与检验总数。' : ''),
      (model ? 'Prognostic screening used variable CellAge genes within training folds of nested cross-validation.' : 'Consensus clustering used variable CellAge genes.')+
        (!model && d.k>2 && d.de ? ' C2+ pools clusters C2 through C'+d.k+'.' : '')+
        (ora || pathways ? ' Pathway counts show terms with BH-adjusted P < 0.05 over all tests within each family.' : ''),
      source+'Bulk expression    ·    '+count(d.n)+' samples    ·    '+count(d.total)+' variable genes');
    function link(x1,y1,x2,y2,color) {
      const y = (y1+y2)/2;
      ctx.beginPath();
      ctx.moveTo(x1,y1);
      ctx.bezierCurveTo(x1,y,x2,y,x2,y2);
      ctx.strokeStyle = color;
      ctx.lineWidth = 3;
      ctx.stroke();
      dot(x2,y2,5,color);
    }
    rect(center-265,132,530,82,'#EAF4F4');
    text('CellAge    ·    '+genes(d.matched),center,184,32,teal,'center',true);
    const left = 276, right = width-left, clusterX = model ? left : center;
    const branches = [[clusterX,blue,'Consensus clustering',d.k ? d.k+' expression clusters' : 'No cluster assigned']];
    if (model) branches.push([right,red,'Survival modeling',model.candidates.length+' models · '+model.outer+' folds']);
    for (const [x,color,title,value] of branches) {
      link(center,214,x,279,color);
      text(title,x,327,28,color,'center',true,455);
      text(value,x,374,34,ink,'center',true,460);
    }
    if (d.modules?.length) {
      const x = model || d.de ? left : center;
      link(clusterX,399,x,447,blue);
      text('Co-expression network',x,495,27,blue,'center',true);
      text(count(d.modules.length)+(d.modules.length===1 ? ' module' : ' modules')+(d.selected ? '    ·    '+d.selected+' selected' : ''),
        x,535,25,ink,'center',false,465);
      if (d.selected) text('CellAge overlap    ·    '+genes(d.shared?.length || 0),x,576,24,muted);
    }
    if (model) {
      link(right,399,right,447,red);
      text('Held-out predictions',right,495,27,red,'center',true);
      text(count(model.events)+' deaths    ·    C-index '+metric(model.cIndex),right,535,25);
      text(groups,right,576,24,muted,'center',false,463);
    } else if (d.de) {
      const x = d.modules?.length ? right : center;
      link(clusterX,399,x,447,red);
      text('Expression in '+labels[1]+' vs '+labels[0],x,495,27,red,'center',true);
      text(groups,x,535,25,ink,'center',false,465);
      text(count(d.de.up)+' higher    ·    '+count(d.de.down)+' lower',x,576,24,muted);
    }
    if (extras.length) line(60,end+2,width-60,end+2);
    extras.forEach(([title,...details],i)=>{
      const slot = width/extras.length, x = slot*(i+.5);
      text(title,x,end+48,26,teal,'center',true,slot-56);
      details.filter(Boolean).forEach((detail,j)=>text(detail,x,end+89+j*37,24,ink,'center',false,slot-56));
    });
  }

  function consensus(panels) {
    const order = d.order?.length ? d.order : d.samples.map((_,i)=>i);
    const n = order.length;
    const size = 580, left = 92, top = 149;
    // Keep individual pairs for typical cohorts. For large matrices summarize
    // blocks separately within each subtype, preserving cluster boundaries.
    const chunks = [];
    const stride = Math.ceil(n/320);
    for (let i=0;i<n;i++) {
      const cluster = d.cluster[order[i]];
      const last = chunks.at(-1);
      if (!last || last.end-last.start === stride || last.cluster !== cluster) {
        chunks.push({cluster,start:i,end:i+1});
      } else last.end++;
    }
    panel(panels,'consensus',793,'样本共识矩阵','Consensus matrix',
      '行和列按相同的样本顺序排列。颜色表示样本对的共聚类频率，色带表示表达簇。'+
        (stride>1 ? '按簇内相邻样本分块取均值，每组最多 '+stride+' 份样本。' : ''),
      'Rows and columns follow the same sample order. The matrix shows pairwise co-clustering frequencies and the strips mark expression clusters.'+
        (stride>1 ? ' Adjacent samples within each cluster were averaged in blocks of up to '+stride+'.' : ''),
      'k = '+d.k+'    ·    '+count(n)+' samples');
    const pos = i => size*i/n;
    const stops = ['#F4F7FA','#C9DEEC','#82B4D3','#3F80AD','#163F72'];
    const shade = v => {
      const t = Math.max(0,Math.min(1,v))*4;
      const i = Math.min(3,Math.floor(t));
      const a = stops[i].slice(1).match(/../g), b = stops[i+1].slice(1).match(/../g);
      return 'rgb('+a.map((c,j)=>Math.round(parseInt(c,16)*(i+1-t)+parseInt(b[j],16)*(t-i))).join(',')+')';
    };
    const bins = Array.from({length:101},()=>[]);
    rect(left,top,size,size,'#ECEEF0');
    for (const row of chunks) {
      const color = palette[(row.cluster-1)%palette.length];
      const s = pos(row.start), h = pos(row.end)-s;
      rect(left+s,top-23,h+.25,17,color);
      rect(left-23,top+s,17,h+.25,color);
      for (const col of chunks) {
        let sum = 0, pairs = 0;
        for (let i=row.start;i<row.end;i++) {
          for (let j=col.start;j<col.end;j++) {
            const v = d.consensus[order[i]][order[j]];
            if (valid(v)) { sum += v; pairs++; }
          }
        }
        if (pairs) bins[Math.min(100,Math.max(0,Math.round(sum*100/pairs)))].push(
          [left+pos(col.start),top+s,pos(col.end)-pos(col.start),h]);
      }
    }
    // Group repeated fills into paths to keep SVG size manageable.
    bins.forEach((rectangles,i) => {
      if (!rectangles.length) return;
      ctx.beginPath();
      for (const [x,y,w,h] of rectangles) ctx.rect(x,y,w+.25,h+.25);
      ctx.fillStyle = shade(i/100);
      ctx.fill();
    });
    const x = 746;
    text('Co-clustering',x,190,25,ink,'left',true);
    const gradient = ctx.createLinearGradient(x,0,x+245,0);
    stops.forEach((stop,i)=>gradient.addColorStop(i/4,stop));
    rect(x,214,245,23,gradient);
    for (const t of [0,.5,1]) text(unitLabel(t),x+t*245,272,22,muted);
    text('Cluster',x,343,25,ink,'left',true);
    text('n',x+245,343,25,ink,'right',true);
    for (let i=0;i<d.k;i++) {
      const y = 390+i*Math.min(58,335/Math.max(1,d.k-1));
      rect(x,y-20,23,23,palette[i%palette.length]);
      text('C'+(i+1),x+41,y,24,ink,'left');
      text(count(d.cluster.filter(v=>v===i+1).length),x+245,y,24,ink,'right');
    }
  }

  function stability(panels) {
    const values = (d.pac || []).filter(r=>valid(r.pac)).sort((a,b)=>a.k-b.k);
    if (!values.length) return;
    const silhouette = values.map(r=>r.silhouette).filter(valid);
    const expression = values.map(r=>r.expression).filter(valid);
    const selected = values.find(r=>r.k===d.k);
    panel(panels,'pac',793,'聚类稳定性与分离度','Cluster stability and separation',
      'PAC 为共识指数在 0.1 与 0.9 之间的样本对比例。'+
        (silhouette.length ? '在每簇至少 3 份样本的方案中，以 1 减共识指数为距离，选择平均轮廓系数最高的 k，并列时优先选择 PAC 较低者。' : '')+
        (expression.length ? '虚线为按基因标准化后用表达谱欧氏距离计算的平均轮廓系数，仅描述簇间分离度。' : ''),
      'PAC is the proportion of pairs with consensus strictly between 0.1 and 0.9.'+
        (silhouette.length ? ' Among solutions with at least three samples per cluster, we maximized mean silhouette based on one minus consensus and broke ties by lower PAC.' : '')+
        (expression.length ? ' The dashed line shows mean silhouette using Euclidean distances between gene-wise standardized expression profiles, a descriptive measure of separation only.' : ''),
      'Selected k = '+d.k+(valid(selected?.silhouette) ? '    ·    Consensus '+metric(selected.silhouette) : '')+
        (valid(selected?.expression) ? '    ·    Expression '+metric(selected.expression) : '')+
        (selected ? '    ·    PAC '+metric(selected.pac) : ''));
    const xt = values.length===1 ? [values[0].k-1,values[0].k,values[0].k+1] : values.map(r=>r.k);
    const scores = [...silhouette,...expression,...values.map(r=>r.pac)];
    const yt = ticks(Math.min(0,...scores),Math.max(.05,...scores));
    const {x,y} = axis(xt,yt,'Number of clusters (k)','Score',{top:194,bottom:666});
    const curves = [['PAC (0.1–0.9)',red,'pac']];
    if (expression.length) curves.unshift(['Expression silhouette',teal,'expression',[10,6]]);
    if (silhouette.length) curves.unshift(['Consensus silhouette',blue,'silhouette']);
    legend(curves.map(([label,color,,dash])=>[label,color,dash]),146);
    for (const [,color,field,dash] of curves) {
      values.forEach((r,i)=>{
        if (!valid(r[field])) return;
        const previous = values[i-1];
        if (valid(previous?.[field])) line(x(previous.k),y(previous[field]),x(r.k),y(r[field]),color,4,dash);
      });
      for (const r of values) {
        if (!valid(r[field])) continue;
        const active = r.k===d.k;
        dot(x(r.k),y(r[field]),active ? 11 : 8,active ? color : white,color,4);
      }
    }
  }

  function distribution(panels) {
    // Two empirical CDFs for the selected k. Exclude the diagonal and count
    // each unordered pair once, independently of display downsampling.
    const bins = [new Array(101).fill(0),new Array(101).fill(0)];
    for (let i=0;i<d.n;i++) {
      for (let j=0;j<i;j++) {
        const v = d.consensus[i][j];
        if (valid(v) && v>=0 && v<=1) bins[+(d.cluster[i]===d.cluster[j])][Math.ceil(v*100-1e-10)]++;
      }
    }
    const totals = bins.map(a=>a.reduce((s,n)=>s+n,0));
    if (totals.some(v=>!v)) return;
    panel(panels,'cdf',793,'共识指数累积分布','Pairwise consensus distribution',
      '所选 k = '+d.k+' 时，簇间和簇内样本对的共识指数经验累积分布，以 0.01 为步长计算，排除对角线。',
      'Empirical cumulative distributions within and across clusters at k = '+d.k+' use thresholds spaced by 0.01. Each distinct sample pair contributes once.');
    legend([['Across clusters',blue],['Within clusters',red]],106);
    const {x,y} = axis(units,units,'Consensus index','Cumulative proportion',{top:165,bottom:666,xf:unitLabel,yf:unitLabel});
    bins.forEach((a,i)=>{
      const points = [];
      let sum = 0;
      a.forEach((v,j)=>{
        points.push([x(j/100),y(sum/totals[i])]);
        sum += v;
        if (v) points.push([x(j/100),y(sum/totals[i])]);
      });
      path(points,palette[i],4);
    });
  }

  function specimens(panels) {
    const recorded = d.specimenLabels;
    if (recorded?.length !== d.n) return;
    const names = [...new Set(recorded)];
    if (names.length<2 || names.length>6) return;
    const totals = Array(d.k).fill(0);
    const counts = names.map(()=>Array(d.k).fill(0));
    recorded.forEach((name,i)=>{
      const j = d.cluster[i]-1;
      counts[names.indexOf(name)][j]++;
      totals[j]++;
    });
    panel(panels,'specimens',793,'各表达簇的原始分组构成','Recorded groups by expression cluster',
      '原始分组与表达簇的交叉表。数字为样本数及其占所在簇的百分比，颜色越深表示占比越高。',
      'Each entry gives the sample count and percentage within its cluster. Darker shading indicates a larger share of the cluster.',
      'Sample counts and percentages within each cluster');
    const left = 361, right = 920, cell = (right-left)/d.k;
    const step = Math.min(128,470/names.length);
    const top = 212+(470-step*names.length)/2;
    const totalX = 991;
    text('Recorded group',42,top-29,25,ink,'left',true);
    totals.forEach((_,j)=>text('C'+(j+1),left+cell*(j+.5),top-29,26,ink,'center',true));
    text('Total',totalX,top-29,25,ink,'center',true);
    line(38,top,1042,top);
    names.forEach((name,i)=>{
      const y = top+step*(i+.5);
      const split = name.length>24 ? name.lastIndexOf(' ',Math.ceil(name.length/2)+4) : -1;
      const lines = split>5 ? [name.slice(0,split),name.slice(split+1)] : [name];
      lines.forEach((s,l)=>text(s,42,y+8+(l-(lines.length-1)/2)*29,24,ink,'left',false,left-62));
      counts[i].forEach((n,j)=>{
        const x = left+cell*j, f = n/totals[j];
        ctx.globalAlpha = .5*f;
        rect(x+2,top+step*i+2,cell-4,step-4,blue);
        ctx.globalAlpha = 1;
        text(count(n),x+cell/2,y-2,27,ink,'center',true,cell-7);
        text((100*f).toFixed(1)+'%',x+cell/2,y+26,22,ink,'center',false,cell-7);
      });
      text(count(counts[i].reduce((a,b)=>a+b,0)),totalX,y+8,25,ink,'center',true,105);
      line(38,top+step*(i+1),1042,top+step*(i+1));
    });
    const bottom = top+step*names.length+45;
    text('Total',42,bottom,25,ink,'left',true);
    totals.forEach((n,j)=>text(count(n),left+cell*(j+.5),bottom,25,ink,'center',true,cell-7));
    text(count(d.n),totalX,bottom,25,ink,'center',true,105);
  }

  function modules(panels) {
    const rows = (d.modules || []).filter(r=>valid(r.r)).sort((a,b)=>
      Number(b.name===d.selected)-Number(a.name===d.selected) || Math.abs(b.r)-Math.abs(a.r)).slice(0,12);
    if (!rows.length) return;
    const step = Math.min(83,Math.max(44,Math.floor(502/rows.length)));
    const bottom = 179+step*rows.length;
    panel(panels,'modules',bottom+124,'共表达模块与表达簇','Co-expression modules and expression clusters',
      '展示按相关系数绝对值排序的前 '+rows.length+' 个模块。将 C1 编码为 0、其余簇编码为 1，计算模块特征向量与此分组的相关系数。FDR 表示 BH 校正 P 值。'+(d.selected ? '阴影表示所选模块。' : ''),
      'The leading '+rows.length+' modules are ranked by absolute correlation of the module eigengene with cluster membership (0 for C1, 1 otherwise). FDR denotes the BH-adjusted P value.'+
        (d.selected ? ' The shaded row marks the selected module.' : ''),
      (d.k>2 ? 'C2+ vs C1' : 'C2 vs C1')+(d.selected ? '    ·    Selected module '+d.selected : ''));
    const x = r => 598+213*r;
    const active = rows.findIndex(r=>r.name===d.selected);
    if (active>=0) rect(32,179+step*active,1016,step,'#E8F4F2');
    text('Module',55,161,24,ink,'left',true);
    text('Genes',330,161,24,ink,'right',true);
    text('r',894,161,24,ink,'right',true);
    text('FDR',1031,161,24,ink,'right',true);
    for (const t of [-1,-.5,0,.5,1]) {
      line(x(t),179,x(t),bottom,t===0 ? muted : grid,t===0 ? 2 : 1.5);
      text(number(t),x(t),bottom+36,23,muted);
    }
    rows.forEach((r,i)=>{
      const y = 179+step*(i+.5);
      text(r.name,55,y+8,24,ink,'left',i===active,182);
      text(count(r.size),330,y+8,23,muted,'right',false,82);
      const color = r.r>=0 ? red : blue;
      rect(x(0),y-10,x(r.r)-x(0),20,color);
      text(r.r.toFixed(2),894,y+8,23,color,'right',true);
      text(pValue(r.q),1031,y+8,23,ink,'right');
    });
    text('Correlation coefficient',x(0),bottom+82,26);
  }

  // Keep the scale fixed across the candidate and clinical comparisons.
  function performanceTable(rows,headers,step,matrix=false) {
    const top = 178, left = matrix ? 245 : 336;
    const cell = (1038-left)/headers.length;
    const x = j => left+cell*(j+.5);
    text(matrix?'Fit / Filter':'Model',48,top-23,24,ink,'left',true);
    headers.forEach((h,j)=>text(h,x(j),top-23,23,ink,'center',true,cell-10));
    rows.forEach(({label,values,selected,chosen},i)=>{
      const y = top+step*i;
      if (selected) rect(32,y+2,300,step-4,'#DCEEEA');
      text(label,48,y+step/2+8,24,selected ? teal : ink,'left',selected,left-60);
      values.forEach((value,j)=>{
        if(matrix && value===undefined)return;
        if(j===chosen)rect(left+cell*j-1,y-1,cell+2,step+2,ink);
        const color = value>=.5 ? teal : red;
        const intensity = Math.min(1,Math.abs(value-.5)*2);
        rect(left+cell*j+2,y+2,cell-4,step-4,'#F1F4F6');
        if (valid(value)) {
          ctx.globalAlpha = intensity;
          rect(left+cell*j+2,y+2,cell-4,step-4,color);
          ctx.globalAlpha = 1;
        }
        text(matrix&&!valid(value)?'×':metric(value),x(j),y+step/2+8,23,valid(value) && intensity>.76 ? white : ink,
          'center',selected||j===chosen,cell-13);
      });
    });
    const end = top+rows.length*step;
    const gradient = ctx.createLinearGradient(360,0,720,0);
    gradient.addColorStop(0,red);
    gradient.addColorStop(.5,'#F1F4F6');
    gradient.addColorStop(1,teal);
    rect(360,end+37,360,16,gradient);
    [0,.5,1].forEach(t=>text(unitLabel(t),360+360*t,end+85,22,muted));
    if(matrix){
      text('Harrell’s C',318,end+55,24,ink,'right',true);
      text('Outline = refit',770,end+55,22,ink,'left');
      text('×   Incomplete OOF      ·      Blank   Outside grid      ·      Step   F forward / B backward / FB both',center,end+133,21,muted);
    }
  }

  function comparison(panels) {
    const kinds = [...new Set(model.candidates.map(c=>c.kind))];
    const filters = [...new Set(model.candidates.map(c=>c.selector))];
    const short = name => ({
      '':'Direct','StepCox[forward]':'Step F','StepCox[backward]':'Step B','StepCox[both]':'Step FB'
    })[name] ?? name;
    const rows = kinds.map(kind=>{
      const fits = filters.map(filter=>model.candidates.find(c=>c.kind===kind && c.selector===filter));
      return {label:short(kind),values:fits.map(c=>c?.cIndex),chosen:fits.findIndex(c=>c?.name===model.model)};
    });
    const step = 40;
    panel(panels,'models',342+step*rows.length,'117 种组合的折外预测表现','Out-of-fold concordance across 117 combinations',
      '行为建模算法，列为预筛后追加的特征筛选方法。Direct 表示直接建模。单元格为汇总折外 C 指数，空白为清单外组合，× 为折外预测不完整。边框标记由全队列内层交叉验证选定的重拟合组合。',
      'Rows denote learners and columns denote additional feature filters. Direct fits used the common screen alone. Cells show pooled out-of-fold C. Blanks lie outside the grid and crosses denote missing predictions. The outline marks the final refit selected by internal cross-validation on the full cohort.',
      model.completed+' / '+model.candidates.length+' complete    ·    Nested selection C = '+metric(model.cIndex));
    performanceTable(rows,filters.map(short),step,true);
  }

  function coefficients(panels) {
    const importance = !!model.featureImportance;
    const rows = model.weights.map(w=>({...w,value:importance?w.importance:w.beta}))
      .filter(r=>valid(r.value) && r.value!==0)
      .sort((a,b)=>Math.abs(b.value)-Math.abs(a.value)).slice(0,12);
    if (!rows.length) return;
    const step = Math.min(81,Math.max(44,Math.floor(457/rows.length)));
    const bottom = 175+step*rows.length;
    panel(panels,'weights',bottom+117,importance?'相对重要性与入选频率':'模型系数与入选频率',
      importance?'Relative feature importance':'Signature coefficients',
      importance?'展示全队列模型中相对重要性最高的特征，树模型按分裂贡献、支持向量机按权重绝对值归一化。右列为外层训练集入选折数。':
      '展示全队列重拟合后标准化系数绝对值最大的 '+rows.length+' 个基因。右列为各基因在外层训练集中被选中的折数。',
      importance?'Normalized split contributions for trees or absolute weights for survival-SVM, with outer training-fold selection counts at right.':'Genes are ranked by absolute standardized coefficient in the full-cohort refit. The right column counts outer training folds retaining each gene.',
      model.model+'    ·    Full-cohort refit');
    const maximum = Math.max(...rows.map(r=>Math.abs(r.value)));
    const x = v => importance ? 282+448*v/maximum : 506+224*v/maximum;
    text('Gene',52,147,24,ink,'left',true);
    text(importance?'Share':'β',875,147,24,ink,'right',true);
    text('Folds',1025,147,24,ink,'right',true);
    for (const t of (importance?units:[-1,-.5,0,.5,1])) {
      const v = t*maximum;
      line(x(v),175,x(v),bottom,t===0 ? muted : grid,2);
      text(number(v),x(v),bottom+34,22,muted,'center',false,95);
    }
    rows.forEach((r,i)=>{
      const y = 175+step*(i+.5), color = importance ? teal : r.value>=0 ? red : blue;
      const folds = model.folds.filter(f=>f.genes.includes(r.gene)).length;
      text(r.gene,52,y+8,24,ink,'left',true,191);
      rect(x(0),y-10,x(r.value)-x(0),20,color);
      text(number(r.value),875,y+8,23,color,'right',true,116);
      text(folds+' / '+model.outer,1025,y+8,23,ink,'right');
    });
    text(importance?'Relative importance':'Coefficient per SD',506,bottom+80,26);
  }

  function followUp(panels) {
    const rows = Array.from(model.scores,(score,i)=>({
      score,time:d.time[i],event:d.event[i],high:model.high[i]
    })).filter(r=>valid(r.score) && valid(r.time));
    if (!rows.length) return;
    panel(panels,'risk',795,'折外风险评分与随访时间','Risk score and follow-up',
      '每点代表一份样本。颜色按各训练折的评分中位数分组，实心点代表死亡，空心点代表删失。',
      'Each point represents one sample. Colors use fold-specific training medians. Filled and open circles denote deaths and censoring, respectively.',
      'Out-of-fold predictions    ·    '+count(rows.length)+' samples');
    const scores = rows.map(r=>r.score);
    const xt = ticks(Math.min(...scores),Math.max(...scores));
    const yt = ticks(0,Math.max(...rows.map(r=>r.time)));
    const {x,y} = axis(xt,yt,'Standardized risk score','Follow-up (months)',{top:201,bottom:666});
    for (const [i,label] of ['Low risk','High risk','Death','Censored'].entries()) {
      const left = 103+233*i;
      const color = i<2 ? palette[i] : ink;
      dot(left,144,8,i===3 ? white : color,color,2.5);
      text(label,left+22,152,23,ink,'left');
    }
    const radius = rows.length>350 ? 4.5 : 6.5;
    ctx.globalAlpha = .78;
    for (const r of rows) {
      const color = r.high ? red : blue;
      dot(x(r.score),y(r.time),radius,r.event ? color : white,color,2);
    }
    ctx.globalAlpha = 1;
  }

  function survival(panels) {
    if (!model.km?.low?.[0]?.atRisk || !model.km.high?.[0]?.atRisk) return;
    const logrank = model.logrank?.p;
    const subtitle = valid(logrank) ? 'Exploratory log-rank P '+(logrank<.001 ? '< 0.001' : '= '+pValue(logrank)) : '';
    panel(panels,'survival',861,'风险组生存曲线','Kaplan–Meier survival',
      '按折外风险分组绘制生存曲线。阴影为 Greenwood 公式结合双对数变换得到的逐点 95% 置信区间，短线表示删失。下方列出各时点在险人数。',
      'Survival by out-of-fold risk group. Shading indicates pointwise log–log 95% confidence intervals using Greenwood’s variance. Ticks mark censoring. Counts below show the numbers at risk.',
      subtitle);
    legend([['Low risk',blue],['High risk',red]],146);
    const xt = ticks(0,Math.max(...d.time));
    const {x,y} = axis(xt,units,'Time (months)','Survival probability',
      {top:193,bottom:593,left:202,yf:unitLabel});
    text('At risk',40,732,24,ink,'left',true);
    for (const [i,curve] of [model.km.low,model.km.high].entries()) {
      const estimate = [], upper = [], lower = [];
      let variance = 0;
      for (const r of curve) {
        const s = r.survival, n = r.atRisk, deaths = r.events;
        if (deaths && n>deaths) variance += deaths/(n*(n-deaths));
        const delta = s>0 && s<1 ? 1.96*Math.sqrt(variance)/Math.abs(Math.log(s)) : 0;
        const at = x(r.time);
        for (const [points,value] of [[estimate,s],[upper,s**Math.exp(-delta)],[lower,s**Math.exp(delta)]]) {
          if (points.length) points.push([at,points.at(-1)[1]]);
          points.push([at,y(value)]);
        }
      }
      ctx.beginPath();
      for (const [px,py] of [...upper,...lower.reverse()]) ctx.lineTo(px,py);
      ctx.fillStyle = palette[i];
      ctx.globalAlpha = .13;
      ctx.fill();
      ctx.globalAlpha = 1;
      path(estimate,palette[i],4);
      for (const r of curve) if (r.censored) {
        const py = y(r.survival);
        line(x(r.time),py-7,x(r.time),py+7,palette[i],2);
      }
      const row = 776+i*43;
      text(i ? 'High risk' : 'Low risk',40,row,23,palette[i],'left',true);
      for (const t of xt) {
        const n = d.time.filter((time,j)=>time>=t && Number(model.high[j])===i).length;
        text(n,x(t),row,23,ink);
      }
    }
  }

  function roc(panels) {
    const curves = horizons.filter(h=>valid(h.auc) && h.roc?.length);
    if (!curves.length) return;
    panel(panels,'roc',760,'时间依赖性 ROC 曲线','Time-dependent ROC curves',
      '基于折外预测绘制累积／动态 ROC 曲线，用删失概率逆加权估计各时点的曲线下面积。',
      'Cumulative/dynamic ROC curves and AUCs use held-out predictions and inverse probability of censoring weights.');
    legend(curves.map(h=>[month(h.time)+'   AUC '+metric(h.auc),series[horizons.indexOf(h)]]),109);
    const {x,y} = axis(units,units,'1 − specificity','Sensitivity',{top:159,xf:unitLabel,yf:unitLabel});
    line(x(0),y(0),x(1),y(1),muted,2,[10,9]);
    curves.forEach(h=>path(h.roc.map(p=>[x(p.fpr),y(p.tpr)]),series[horizons.indexOf(h)],4));
  }

  function calibration(panels) {
    const curves = horizons.filter(h=>h.calibration?.some(p=>valid(p.predicted) && valid(p.observed)));
    if (!curves.length) return;
    panel(panels,'calibration',760,'风险校准曲线','Risk calibration',
      '按折外预测风险分箱，以 1 减 Kaplan–Meier 生存率估计各箱实际事件概率。虚线表示理想校准。',
      'Within each bin of held-out risks, the observed event probability is one minus the Kaplan–Meier estimate. The dashed line marks perfect calibration.');
    legend(curves.map(h=>[month(h.time)+(valid(h.brier) ? '   Brier '+metric(h.brier) : ''),series[horizons.indexOf(h)]]),109);
    const {x,y} = axis(units,units,'Mean predicted risk','Observed risk',{top:159,xf:unitLabel,yf:unitLabel});
    line(x(0),y(0),x(1),y(1),muted,2,[10,9]);
    curves.forEach(h=>{
      const color = series[horizons.indexOf(h)];
      const points = h.calibration.filter(p=>valid(p.predicted) && valid(p.observed))
        .map(p=>[x(p.predicted),y(p.observed)]);
      path(points,color,3);
      points.forEach(([px,py])=>dot(px,py,8,color,white,2));
    });
  }

  function decision(panels) {
    const curves = horizons.filter(h=>h.dca?.some(p=>valid(p.model) && valid(p.all)));
    if (!curves.length) return;
    const horizon = curves.find(h=>h.time===36) || curves[0];
    const rows = horizon.dca.filter(p=>valid(p.model) && valid(p.all));
    panel(panels,'decision',760,'决策曲线','Decision curve at '+month(horizon.time),
      '比较 '+number(horizon.time)+' 个月时模型、全部干预和均不干预策略的净获益。采用删失概率逆加权。',
      'Net benefit at '+number(horizon.time)+' months compares the model with treating everyone or no one using inverse probability of censoring weights.');
    legend([['Signature',teal],['Treat all',red,[10,8]],['Treat none',muted]],109);
    const values = rows.flatMap(r=>[r.model,r.all,0]);
    const xt = ticks(0,Math.max(...rows.map(r=>r.threshold)));
    const yt = ticks(Math.min(...values),Math.max(...values));
    const {x,y} = axis(xt,yt,'Threshold probability','Net benefit');
    line(x(xt[0]),y(0),x(xt.at(-1)),y(0),muted,3);
    path(rows.map(p=>[x(p.threshold),y(p.all)]),red,3,[10,8]);
    path(rows.map(p=>[x(p.threshold),y(p.model)]),teal,4);
  }

  function clinical(panels) {
    if (!model.clinical?.clinical || !model.clinical.combined) return;
    const models = [model.clinical.clinical,model,model.clinical.combined];
    const rows = models.map((m,i)=>({
      label:['Clinical','Signature','Combined'][i],
      values:[m.cIndex,...horizons.map(h=>m.horizons.find(r=>r.time===h.time)?.auc)]
    }));
    if (!rows[0].values.some(valid) || !rows[2].values.some(valid)) return;
    panel(panels,'clinical',610,'临床与联合模型比较','Clinical model comparison',
      '在相同的外层测试折中，比较临床、基因特征和联合模型的折外预测表现。',
      'Clinical, expression-based and combined models were evaluated on the same held-out folds.',
      'Pooled out-of-fold estimates');
    performanceTable(rows,['C-index',...horizons.map(h=>'AUC '+month(h.time))],98);
  }

  function enrichment(panels) {
    const rows = (d.terms || []).filter(r=>valid(r.q) && r.q>=0 && r.q<=1 && r.count>0)
      .sort((a,b)=>a.q-b.q || b.count-a.count).slice(0,10);
    if (!rows.length) return;
    const score = r => -Math.log10(Math.max(1e-300,r.q));
    const libraries = [...new Set(rows.map(r=>r.library))];
    const maxGenes = Math.max(...rows.map(r=>r.count));
    const xt = ticks(0,Math.max(...rows.map(score)),4);
    const x = t => 532+392*t/xt.at(-1);
    const step = Math.min(87,Math.max(58,Math.floor(516/rows.length)));
    const bottom = 167+step*rows.length;
    panel(panels,'enrichment',bottom+112,'功能富集','Functional enrichment',
      '按校正 P 值排序展示前 '+rows.length+' 个条目。圆面积与命中基因数成正比，右侧为命中数。'+
        (rows.some(r=>r.q<1e-300) ? '小于 10⁻³⁰⁰ 的值绘图时截为 10⁻³⁰⁰。' : ''),
      'The first '+rows.length+' terms are ranked by adjusted P value. Circle area scales with the gene count shown at right.'+
        (rows.some(r=>r.q<1e-300) ? ' Values below 10⁻³⁰⁰ are plotted at 10⁻³⁰⁰.' : ''));
    legend(libraries.map((v,i)=>[v,palette[i]]),106);
    text('Genes',1046,148,23,ink,'right',true);
    xt.forEach(t=>{
      line(x(t),167,x(t),bottom);
      text(number(t),x(t),bottom+35,22,muted);
    });
    rows.forEach((r,i)=>{
      const y = 167+step*(i+.5), color = palette[libraries.indexOf(r.library)];
      const label = r.name.replace(/_/g,' ').replace(/\s*\(GO:\d+\)$/,'');
      const split = label.length>42 ? label.lastIndexOf(' ',Math.ceil(label.length/2)+3) : -1;
      if (split>10) {
        text(label.slice(0,split),488,y-3,22,ink,'right',false,449);
        text(label.slice(split+1),488,y+21,22,ink,'right',false,449);
      } else text(label,488,y+8,23,ink,'right',false,449);
      line(x(0),y,x(score(r)),y,grid,3);
      dot(x(score(r)),y,17*Math.sqrt(r.count/maxGenes),color);
      text(count(r.count),1046,y+8,23,ink,'right');
    });
    text('−log₁₀ (adjusted P)',728,bottom+78,25);
  }

  function effects(panels,field) {
    const rows = (d[field] || []).filter(r=>valid(r.effect) && valid(r.q))
      .sort((a,b)=>a.q-b.q || Math.abs(b.effect)-Math.abs(a.effect)).slice(0,14)
      .sort((a,b)=>b.effect-a.effect);
    if (!rows.length) return;
    const markers = field==='markers';
    const top = 181, step = Math.min(78,Math.max(42,Math.floor(524/rows.length)));
    const bottom = top+rows.length*step;
    const maxEffect = Math.max(...rows.map(r=>Math.abs(r.effect))) || 1;
    const x = v => 640+231*v/maxEffect;
    const titleZh = markers ? '免疫检查点表达差异' : 'LM22 相对细胞比例差异';
    const titleEn = markers ? 'Immune checkpoint expression' : 'LM22 cell fractions';
    const contrast = d.riskLabel==='Risk' ? '高风险组减低风险组' : d.k>2 ? 'C2 至 C'+d.k+' 合并后减 C1' : 'C2 减 C1';
    const sign = labels[1]+' − '+labels[0];
    panel(panels,field,bottom+115,titleZh,titleEn,
      titleZh+'（'+contrast+'）。按 BH 校正 P 值筛选前 '+rows.length+' 项，按均值差排列。实心点表示 BH 校正 P < 0.05。',
      titleEn+'. The first '+rows.length+' features by BH-adjusted P value are ordered by mean difference ('+sign+'). '+
       (labels[1]==='C2+' ? 'C2+ combines all clusters other than C1. ' : '')+'Filled circles mark BH-adjusted P < 0.05.',
      groups);
    text(markers ? 'Gene' : 'Cell type',45,152,23,ink,'left',true);
    dot(545,145,8,ink);
    text('FDR < 0.05',567,152,22,ink,'left');
    dot(731,145,8,white,ink,2);
    text('FDR ≥ 0.05',753,152,22,ink,'left');
    text('FDR',1029,152,23,ink,'right',true);
    for (const t of [-1,-.5,0,.5,1]) {
      const v = t*maxEffect;
      line(x(v),top,x(v),bottom,t===0 ? muted : grid,t===0 ? 2 : 1.5);
      text(number(v),x(v),bottom+34,22,muted,'center',false,100);
    }
    rows.forEach((r,i)=>{
      const y = top+step*(i+.5), color = r.effect>0 ? red : r.effect<0 ? blue : muted;
      text(r.name,45,y+8,23,ink,'left',false,331);
      line(x(0),y,x(r.effect),y,color,3);
      dot(x(r.effect),y,8,r.q<.05 ? color : white,color,3);
      text(pValue(r.q),1029,y+8,23,ink,'right',r.q<.05);
    });
    text((markers ? 'Mean log₂ expression difference' : 'Mean fraction difference')+' ('+sign+')',640,bottom+81,25);
  }

  if(d.descriptive){
    group('分析样本与基因覆盖','Specimens and gene coverage',panels=>{
      function counts(key,titleZh,titleEn,zh,en,rows){
        panel(panels,key,760,titleZh,titleEn,zh,en);
        const max=Math.max(...rows.map(r=>r[1]),1);
        rows.forEach(([label,value],i)=>{
          const y=122+i*118;
          text(label,67,y,27,ink,'left');
          text(count(value),1010,y,28,ink,'right',true);
          rect(67,y+17,940,34,grid);
          rect(67,y+17,940*value/max,34,i===rows.length-1?teal:blue);
        });
      }
      counts('eligibility','样本及随访覆盖','Specimens and follow-up',
        '依次给出输入标本、符合组织要求的标本、去重后的分析单位、可用随访和死亡记录。','Input and eligible specimens, distinct analysis units, available follow-up and documented deaths.',
        [['Input specimens',d.input],['Eligible specimens',d.input-d.tissueExcluded],
          ['After resolving repeat specimens',d.input-d.tissueExcluded-d.duplicates],
          ['Usable survival records',d.usableEndpoints],['Observed deaths',d.observedDeaths]]);
      if(!d.dispersion.length){
        counts('coverage','CellAge 基因覆盖','CellAge gene coverage',
          '参考基因按历史名称统一后去重。有效表达要求全部纳入标本均有测量值。','Unique reconciled symbols and coverage among retained specimens. Complete measurements were required.',
          [['Distinct reference symbols',d.coverage.reference],['Complete measurements',d.coverage.measured],['Variable CellAge genes',d.matched]]);
        return;
      }
      const rows=d.dispersion.slice(0,10);
      panel(panels,'dispersion',760,'CellAge 表达分布','CellAge expression distributions',
        '按四分位距降序展示至多 10 个基因。点为中位数，粗线为四分位区间，细线为全距。',
        'Up to ten genes ordered by interquartile range. Points mark medians, thick segments the interquartile interval and fine lines the observed range.',
        'Median and interquartile interval    ·    n = '+d.n);
      const xt=ticks(Math.min(...rows.map(r=>r.min)),Math.max(...rows.map(r=>r.max)));
      const x=v=>280+690*(v-xt[0])/(xt.at(-1)-xt[0]);
      for(const tick of xt){
        line(x(tick),142,x(tick),635);
        text(number(tick),x(tick),672,22,muted,'center',false,98);
      }
      text(d.assay==='voom'?'log₂(CPM + 1)':d.tcga?'log₂(TPM + 1)':'Expression',625,724,26);
      rows.forEach((row,i)=>{
        const y=142+493*(i+.5)/rows.length;
        text(row.gene,53,y+8,26,ink,'left',false,208);
        line(x(row.min),y,x(row.max),y,muted,2);
        line(x(row.q1),y,x(row.q3),y,teal,12);
        dot(x(row.median),y,8,blue,white,2);
      });
    });
    return pages;
  }
  group('研究流程','Study workflow',workflow);
  group('衰老相关基因表达簇与共表达模块','Expression clusters and co-expression modules',panels=>{
    if (d.k>1 && d.consensus?.length) consensus(panels);
    if (d.k>1) stability(panels);
    if (d.k>1 && d.consensus?.length) distribution(panels);
    if (d.k>1) specimens(panels);
    modules(panels);
  });
  if (model) {
    group('预后模型筛选与基因权重','Model selection and signature weights',panels=>{
      comparison(panels);
      coefficients(panels);
    });
    group('风险分层与生存结局','Risk stratification and survival',panels=>{
      followUp(panels);
      survival(panels);
    });
    group('折外预测性能','Out-of-fold performance',panels=>{
      roc(panels);
      calibration(panels);
      clinical(panels);
      decision(panels);
    });
  }
  group('功能富集与免疫特征','Functional enrichment and immune profiles',panels=>{
    effects(panels,'immune');
    effects(panels,'markers');
    enrichment(panels);
  });
  return pages;
}
