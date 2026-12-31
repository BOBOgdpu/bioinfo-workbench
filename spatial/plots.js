'use strict';
window.SpatialPlots = (() => {
  const ink = '#203249', muted = '#50637a', rule = '#cdd8e1', grid = '#e6ecf1';
  const fallback = ['#267b84', '#e38a4a', '#6e65b6', '#bc5178', '#80a44a',
    '#51a6cf', '#c4a044', '#805a47', '#5dc4a5', '#414f79'];
  const escape = s => String(s).replace(/[&<>"']/g, c =>
    ({'&':'&amp;', '<':'&lt;', '>':'&gt;', '"':'&quot;', "'":'&apos;'}[c]));
  const pos = n => +n.toFixed(2);
  const number = n => n.toLocaleString('en-US', {maximumFractionDigits: 0});
  const short = n => n === 0 ? '0' : Math.abs(n) < .001 ? n.toExponential(1) : String(+n.toPrecision(3));
  const significant = q => Number.isFinite(q) && q < .05;
  const maxOf = values => values.reduce((m, n) => Math.max(m, n), -Infinity);
  const minOf = values => values.reduce((m, n) => Math.min(m, n), Infinity);
  const unit = x => Math.max(0, Math.min(1, x));
  const measure = document.createElement('canvas').getContext('2d');

  function inkColor(c) {
    if (/^#[\da-f]{6}$/i.test(c)) return c;
    const rgb = /^rgb\(\s*(\d+),\s*(\d+),\s*(\d+)\s*\)$/.exec(c);
    return rgb && rgb.slice(1).every(n => +n < 256)
      ? '#' + rgb.slice(1).map(n => (+n).toString(16).padStart(2, '0')).join('') : null;
  }

  function mix(a, b, weight) {
    const w = unit(weight);
    const channel = i => Math.round(parseInt(a.slice(i,i+2),16) * (1-w) +
      parseInt(b.slice(i,i+2),16) * w).toString(16).padStart(2,'0');
    return '#' + channel(1) + channel(3) + channel(5);
  }

  function colorScale(maximum, positive, negative = null) {
    const peak = maximum || 1;
    const base = '#e9eef2';
    const color = x => mix(base, x < 0 ? negative : positive, Math.abs(x) / peak);
    return {lo:negative ? -peak : 0, hi:peak, color};
  }

  // Keep the native aspect ratio and use a representative nearest-neighbor distance for the glyph size.
  function geometry(points) {
    const xs = points.map(s => s.x), ys = points.map(s => s.y);
    const x0 = minOf(xs), y0 = minOf(ys);
    const dx = maxOf(xs)-x0, dy = maxOf(ys)-y0;
    const spacing = [];
    for (let i=0; i<points.length; i+=Math.ceil(points.length/80)) {
      let nearest = Infinity;
      for (let j=0; j<points.length; j++) {
        const d = (xs[i]-xs[j])**2 + (ys[i]-ys[j])**2;
        if (d>0) nearest = Math.min(d,nearest);
      }
      if (Number.isFinite(nearest)) spacing.push(Math.sqrt(nearest));
    }
    spacing.sort((a,b) => a-b);
    const pitch = spacing[Math.floor(spacing.length/2)] || 1;
    return {x0,y0,dx,dy,pitch};
  }

  function figures(r, colors = []) {
    const {qc, settings, spots, domains} = r;
    const palette = fallback.map((c,i) => inkColor(colors[i]) || c);
    const domainColor = new Map(domains.map((d,i)=>[d.domain,palette[i]]));
    const blue = mix(palette[0],ink,.32), red = mix(palette[1],'#492321',.32);
    const frame = geometry(spots.concat(r.excluded));
    const figures = [];
    let parts = [];
    const line = (x,y,u,v,color=rule,width=1) =>
      parts.push(`<line x1="${pos(x)}" y1="${pos(y)}" x2="${pos(u)}" y2="${pos(v)}" stroke="${color}" stroke-width="${width}"/>`);
    const rect = (x,y,w,h,color) =>
      parts.push(`<rect x="${pos(x)}" y="${pos(y)}" width="${pos(w)}" height="${pos(h)}" fill="${color}"/>`);
    const dot = (x,y,size,color) =>
      parts.push(`<circle cx="${pos(x)}" cy="${pos(y)}" r="${pos(size)}" fill="${color}"/>`);

    function text(x,y,value,size=19,anchor='start',color=ink,bold=false,maxWidth=1000,angle=0) {
      const weight = bold ? 700 : 400;
      measure.font = weight+' '+size+'px Arial, sans-serif';
      const width = measure.measureText(String(value)).width;
      const fit = width>maxWidth ? ` textLength="${maxWidth}" lengthAdjust="spacingAndGlyphs"` : '';
      const rotate = angle ? ` transform="rotate(${angle} ${pos(x)} ${pos(y)})"` : '';
      parts.push(`<text x="${pos(x)}" y="${pos(y)}" font-size="${size}" font-weight="${weight}" text-anchor="${anchor}" fill="${color}"${fit}${rotate}>${escape(value)}</text>`);
    }

    function panel(x,y,key,label,maxWidth=465) {
      text(x,y,key,29,'start',ink,true);
      text(x+37,y,label,23,'start',ink,true,maxWidth);
    }

    function save(id, title, en, description, captionZh, captionEn) {
      const svg = `<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="700" viewBox="0 0 1120 700" role="img"><title>${escape(en)}</title><rect width="1120" height="700" fill="#ffffff"/><g font-family="Arial, Helvetica, sans-serif">${parts.join('')}</g></svg>`;
      figures.push({id,title,en,description,captionZh,captionEn,svg});
      parts=[];
    }

    function scaleLegend(x,y,width,scale,caption) {
      const {lo,hi,color} = scale;
      const step = width/80;
      for(let i=0;i<80;i++) rect(x+i*step,y,step+.35,12,color(lo+(hi-lo)*i/79));
      text(x-10,y+13,short(lo),17,'end',muted,false,68);
      text(x+width+10,y+13,short(hi),17,'start',muted,false,68);
      if(lo<0) {
        line(x+width/2,y+12,x+width/2,y+17,muted);
        text(x+width/2,y+34,'0',16,'middle',muted);
      }
      if(caption) text(x+width/2,y-9,caption,17,'middle',muted);
    }

    function tissue(x,y,w,h,color,includeExcluded=false,section=r) {
      const {x0,y0,dx,dy,pitch} = section===r ? frame : geometry(section.spots);
      const factor = Math.min(w/(dx+pitch), h/(dy+pitch));
      const radius = Math.max(.85,Math.min(pitch*factor*.465,17));
      const px = x+(w-dx*factor)/2, py = y+(h-dy*factor)/2;
      function place(s,fill) {
        dot(px+(s.x-x0)*factor,py+(s.y-y0)*factor,radius,fill);
      }
      if(includeExcluded) for(const s of r.excluded) place(s,'#a8b2bc');
      section.spots.forEach((s,i) => place(s,color(s,i)));
    }

    function ticks(lo,hi,n=4) {
      const raw = (hi-lo)/n;
      const base = 10**Math.floor(Math.log10(raw));
      const step = base * [1,2,2.5,5,10].find(v=>v*base>=raw);
      const start = Math.ceil(lo/step), end = Math.floor(hi/step);
      return Array.from({length:Math.max(0,end-start+1)},(_,i)=>(i+start)*step);
    }

    function scatter(x,y,w,h,points,xLabel,yLabel,identity=false) {
      const xs = points.map(p=>p.x), ys = points.map(p=>p.y);
      let xmin=minOf(xs), xmax=maxOf(xs), ymin=minOf(ys), ymax=maxOf(ys);
      if(identity) {
        xmin=ymin=Math.min(xmin,ymin,0);
        xmax=ymax=Math.max(xmax,ymax,0);
      }
      const dx=(xmax-xmin||1)*.06, dy=(ymax-ymin||1)*.06;
      const sx = v=>x+w*(v-xmin+dx)/(xmax-xmin+2*dx);
      const sy = v=>y+h*(ymax-v+dy)/(ymax-ymin+2*dy);
      for(const v of ticks(xmin-dx,xmax+dx)) {
        line(sx(v),y,sx(v),y+h,grid);
        text(sx(v),y+h+22,short(v),17,'middle',muted,false,w/5);
      }
      for(const v of ticks(ymin-dy,ymax+dy)) {
        line(x,sy(v),x+w,sy(v),grid);
        text(x-9,sy(v)+5,short(v),17,'end',muted,false,49);
      }
      if(identity) line(sx(xmin-dx),sy(ymin-dy),sx(xmax+dx),sy(ymax+dy),muted,1.5);
      line(x,y,x,y+h,muted);
      line(x,y+h,x+w,y+h,muted);
      text(x+w/2,y+h+50,xLabel,19,'middle');
      text(x-70,y+h/2,yLabel,19,'middle',ink,false,h+14,-90);
      parts.push('<g opacity="0.76">');
      const radius = points.length>3000 ? 2 : points.length>400 ? 3 : 4.5;
      for(const p of points) dot(sx(p.x),sy(p.y),radius,p.color);
      parts.push('</g>');
    }

    function mapValues(values,x,y,w,h,signed,caption) {
      let peak = maxOf(values);
      if(signed) {
        const absolute = Array.from(values, Math.abs).sort((a,b)=>a-b);
        peak = absolute[Math.ceil(.98*absolute.length)-1] || absolute.at(-1);
      }
      const scale = colorScale(peak,signed ? red : blue,signed ? blue : null);
      tissue(x,y,w,h,(_,i)=>scale.color(values[i]));
      scaleLegend(x+w/2-115,y+h+40,230,scale,caption);
    }

    function quality() {
      const n = number(spots.length);
      const depths = spots.map(s=>Math.log10(1+s.total));
      const hi = maxOf(depths), lo = minOf(depths)===hi ? 0 : minOf(depths);
      const scale = {lo,hi,color:v=>mix('#dde7ed',blue,(v-lo)/(hi-lo))};
      panel(27,45,'A','Library size across the section');
      tissue(37,76,488,444,s=>scale.color(Math.log10(1+s.total)),true);
      scaleLegend(149,575,230,scale,'log₁₀ (1 + total counts)');
      text(264,636,n+' / '+number(qc.inputSpots)+' spots retained',21,'middle',ink,true);
      if(r.excluded.length) text(264,667,number(r.excluded.length)+' excluded spots shown in grey',18,'middle',muted);
      panel(565,45,'B','Depth and feature detection');
      scatter(655,77,423,199,spots.map(s=>({
        x:Math.log10(1+s.total),y:s.genes,color:palette[0]
      })), 'log₁₀ (1 + total counts)','Detected genes');
      const key = qc.mitoAvailable ? 'mito' : 'genes';
      const label = qc.mitoAvailable ? 'Mitochondrial fraction (%)' : 'Detected genes';
      panel(565,393,'C',qc.mitoAvailable ? 'Mitochondrial fraction' : 'Feature distribution');
      const values = spots.map(s=>s[key]);
      const bins = Array(25).fill(0);
      const high = maxOf(values)||1;
      for(const v of values) bins[Math.min(24,Math.floor(25*v/high))]++;
      const top = maxOf(bins), width=423/25;
      for(const a of ticks(0,top)) {
        const y=608-185*a/top;
        line(655,y,1078,y,grid);
        text(645,y+5,short(a),17,'end',muted);
      }
      bins.forEach((b,i)=>rect(655+i*width,608-185*b/top,width-1,185*b/top,palette[1]));
      line(655,608,1078,608,muted);
      for(const a of ticks(0,high)) text(655+423*a/high,633,short(a),17,'middle',muted,false,65);
      text(585,518,'Spots',19,'middle',ink,false,200,-90);
      text(866,663,label,19,'middle');
      const distribution = qc.mitoAvailable ? ['线粒体计数比例','mitochondrial fraction'] : ['检出基因数','detected genes'];
      save('qc','空间质控','Spatial quality control',
        '质控后保留 '+n+' 个位置，每个位置的检出基因数中位数为 '+number(qc.medianGenes)+'。浅色区域可与后续空间域图对照，检查测序深度的影响。',
        '（A）原始坐标上的总计数，经加 1 后取常用对数，灰色为剔除点。（B）质控后各点的深度与基因检出数。（C）保留点的'+distribution[0]+'分布。',
        '(A) Total counts at the supplied coordinates on a log10(1 + count) scale. Grey indicates excluded spots. (B) Depth versus detected genes and (C) distribution of '+distribution[1]+' among retained spots.');
    }

    function domainMap() {
      panel(27,45,'A','Spatial domains');
      panel(564,45,'B','Expression space');
      tissue(40,78,485,473,s=>domainColor.get(s.domain));
      const pc = i=>'PC'+(i+1)+' ('+(100*qc.variance[i]).toFixed(1)+'%)';
      scatter(655,86,424,411,spots.map(s=>({x:s.pc1,y:s.pc2,color:domainColor.get(s.domain)})),pc(0),pc(1));
      const columns = Math.min(5,domains.length);
      const gap = 1040/columns;
      domains.forEach((d,i)=>{
        const x = 40+gap*(i%columns)+gap/2;
        const y = (domains.length>5?601:619)+Math.floor(i/columns)*55;
        dot(x-60,y-6,9,domainColor.get(d.domain));
        text(x-41,y,d.domain,19,'start',ink,true);
        text(x+68,y,number(d.n),19,'end',muted);
      });
      const largest = domains.reduce((a,b)=>a.n>b.n?a:b);
      save('domains','空间域与 PCA','Spatial domains and principal components',
        '共识别 '+domains.length+' 个表达空间域。'+largest.domain+' 占比最高，包含 '+number(largest.n)+' 个位置（'+(largest.fraction*100).toFixed(1)+'%）。域编号代表表达与邻域模式，细胞身份仍需独立注释。',
        '（A）各空间域在切片中的位置。（B）相同点位在前两个主成分上的分布，括号为解释方差比例。颜色与左图一致，图例列出各域点数。',
        '(A) Spatial distribution of expression domains. (B) The same spots projected onto the first two principal components, with explained variance in parentheses. Colours correspond across panels. The legend reports spot counts.');
    }

    function markerPanel() {
      if(!r.markers.length) return;
      panel(27,45,'A','Marker expression by domain');
      panel(710,45,'B','Domain contrast',330);
      // Avoid duplicate rows when a shared gene is enriched in more than one domain.
      const perDomain = Math.min(4,Math.floor(16/domains.length));
      const strongest = new Map();
      for(const row of r.markers) {
        if(!strongest.has(row.gene) || row.delta>strongest.get(row.gene).delta) strongest.set(row.gene,row);
      }
      const rows = domains.flatMap(d=>r.markers.filter(m=>m.domain===d.domain && strongest.get(m.gene)===m).slice(0,perDomain));
      const profiles = new Map(r.markerProfiles.map(p=>[p.gene+'|'+p.domain,p]));
      const scale = colorScale(maxOf(rows.flatMap(m=>domains.map(d=>profiles.get(m.gene+'|'+d.domain).mean))),blue);
      const width = 460/domains.length, height = Math.min(66,460/rows.length);
      const start = 312-height*rows.length/2;
      const radius = Math.min(height*.44,width*.4,19);
      const upper = maxOf(rows.map(m=>m.delta)) || 1;
      const x = delta => 765+302*delta/upper;
      domains.forEach((d,i)=>text(212+width*(i+.5),start-11,d.domain,18,'middle',ink,true));
      for(const v of ticks(0,upper)) {
        line(x(v),start,x(v),start+rows.length*height,grid);
        text(x(v),start-11,short(v),17,'middle',muted,false,53);
      }
      rows.forEach((m,j)=>{
        const y = start+(j+.5)*height;
        if(!j||m.domain!==rows[j-1].domain) line(30,y-height/2,1082,y-height/2,rule);
        rect(32,y-.42*height,7,height*.84,domainColor.get(m.domain));
        text(47,y+6,m.domain,17,'start',muted,true);
        text(199,y+6,m.gene,18,'end',ink,false,107);
        domains.forEach((d,i)=>{
          const p = profiles.get(m.gene+'|'+d.domain);
          if(p.pct>0) dot(212+width*(i+.5),y,radius*Math.sqrt(p.pct/100),scale.color(p.mean));
        });
        line(x(0),y,x(m.delta),y,domainColor.get(m.domain),3);
        dot(x(m.delta),y,6.5,domainColor.get(m.domain));
      });
      scaleLegend(113,634,178,scale,'Mean expression');
      text(535,624,'Detected (%)',17,'middle',muted);
      [25,50,75,100].forEach((value,i)=>{
        const cx = 433+i*69;
        dot(cx,651,radius*Math.sqrt(value/100),palette[0]);
        text(cx,689,value,16,'middle',muted);
      });
      text(914,633,'Mean difference',19,'middle',ink,true);
      text(914,661,'Inside − outside',18,'middle',muted);
      const top = rows.reduce((a,b)=>a.delta>b.delta?a:b);
      save('markers','空间域标记','Domain-associated expression markers',
        '图中 '+top.gene+' 在 '+top.domain+' 的域内外平均表达差为 '+short(top.delta)+'。标记来自同一切片的探索性排序，适合结合组织形态复核。',
        '（A）各域按平均表达差排序，最多展示前 '+perDomain+' 个正向标记。重复入选的基因仅在差值最大的域列出。点面积表示检出比例，颜色表示每万计数归一化后 log1p 表达的均值。（B）该域与其余位置的平均表达差。',
        '(A) Up to '+perDomain+' leading positive markers per domain. Shared candidates appear only under the domain with the largest mean contrast. Dot area indicates detection frequency and colour encodes mean log1p expression after scaling to 10,000 counts. (B) Mean expression inside each domain minus that outside.');
    }

    function moranPanel() {
      const tests = r.moran;
      if(!tests.length) return;
      panel(27,45,'A','Spatial autocorrelation');
      panel(568,45,'B','Neighbourhood sensitivity');
      const top = tests.slice(0,8);
      const lower = Math.min(0,minOf(top.map(t=>t.I)));
      const upper = Math.max(0,maxOf(top.map(t=>t.I)));
      const x = v=>185+244*(v-lower)/(upper-lower||1);
      const count = tests.filter(t=>significant(t.padj)).length;
      const tint = t => significant(t.padj) ? red : '#8295aa';
      for(const v of ticks(lower,upper||1)) {
        line(x(v),92,x(v),303,grid);
        text(x(v),78,short(v),16,'middle',muted,false,46);
      }
      line(x(0),92,x(0),303,muted);
      text(499,78,'BH P',17,'middle',muted,true);
      top.forEach((t,i)=>{
        const y = 93+(i+.5)*210/top.length;
        text(160,y+5,t.gene,18,'end',ink,false,131);
        line(x(0),y,x(t.I),y,tint(t),3);
        dot(x(t.I),y,5.5,tint(t));
        text(499,y+5,short(t.padj),17,'middle',tint(t),significant(t.padj),80);
      });
      text(308,336,'Moran’s I',19,'middle');
      scatter(660,69,418,217,tests.map(t=>({x:t.I,y:t.altI,color:tint(t)})),
        'Moran’s I  (k = '+settings.k+')','Moran’s I  (k = '+qc.altK+')',true);
      for(const [i,t] of top.slice(0,2).entries()) {
        const left = top.length===1 ? 300 : 27+541*i;
        panel(left,397,i?'D':'C',t.gene,295);
        text(left+482,397,'I = '+short(t.I),19,'end',muted,false,146);
        mapValues(r.expression[t.gene],left+23,416,436,198,false,'log1p expression');
      }
      const c = top.length===1 ? 'C' : 'C, D';
      save('moran','空间自相关','Spatial autocorrelation and sensitivity',
        tests.length+' 个受检基因中，'+count+' 个达到 BH 校正 P < 0.05。'+top[0].gene+' 的 Moran’s I 在两种邻域下分别为 '+short(top[0].I)+' 和 '+short(top[0].altI)+'。',
        '（A）按 BH 校正 P 从小到大排序，并列时按 Moran’s I 从大到小排序。（B）两种邻域下的 Moran’s I，斜线表示两者相等。强调色标出主分析中单侧置换检验 BH 校正 P < 0.05 的基因。（'+c+'）排名靠前的基因在切片中的表达，色标独立。',
        '(A) Genes ordered by BH-adjusted P, then decreasing Moran’s I. (B) Sensitivity to neighbourhood size. The diagonal marks equality. Accent colour indicates one-sided permutation tests with BH-adjusted P < 0.05 in the primary graph. ('+c+') Leading genes shown on independent log1p expression scales.');
    }

    function tile(x,y,w,h,value,scale,showLabel,star=false) {
      const valid = Number.isFinite(value);
      const fill = valid ? scale.color(value) : '#e1e4e9';
      rect(x+1,y+1,w-2,h-2,fill);
      const content = valid ? (showLabel ? value.toFixed(1).replace('-0.0','0.0') : '')+(star?'*':'') : '–';
      const brightness = [1,3,5].reduce((sum,i,j)=>sum+[.299,.587,.114][j]*parseInt(fill.slice(i,i+2),16),0);
      const contrast = brightness<139 ? '#fff' : ink;
      if(content) text(x+w/2,y+h/2+6,content,showLabel?18:24,'middle',contrast,star,w-6);
    }

    function adjacencyPanel() {
      const rows = r.adjacency;
      if(!rows.length) return;
      panel(27,45,'A','Neighbourhood enrichment');
      panel(566,45,'B','Between-domain contacts');
      const width = 423/domains.length;
      const scale = colorScale(maxOf(rows.map(a=>Math.abs(a.z))),red,blue);
      domains.forEach((d,i)=>{
        const center = (i+.5)*width;
        text(95+center,93,d.domain,18,'middle',ink,true);
        text(78,116+center,d.domain,18,'end',ink,true);
      });
      for(const p of rows) {
        const a = domains.findIndex(d=>d.domain===p.a);
        const b = domains.findIndex(d=>d.domain===p.b);
        const draw = (i,j)=>tile(95+i*width,110+j*width,width,width,p.z,scale,domains.length<8,significant(p.padj));
        draw(a,b);
        if(a!==b) draw(b,a);
      }
      scaleLegend(186,594,246,scale,'Permutation z score');
      text(309,666,'*  BH-adjusted P < 0.05',18,'middle',muted);
      const between = rows.filter(p=>p.a!==p.b).sort((a,b)=>a.padj-b.padj || Math.abs(b.z)-Math.abs(a.z)).slice(0,8);
      const high = maxOf(between.map(p=>Math.max(p.observed,p.expected))) || 1;
      const x = value=>710+342*value/high;
      for(const tick of ticks(0,high)) {
        line(x(tick),109,x(tick),533,grid);
        text(x(tick),94,short(tick),17,'middle',muted,false,66);
      }
      between.forEach((p,i)=>{
        const y = 110+(i+.5)*423/between.length;
        text(684,y+7,p.a+' / '+p.b,19,'end',ink,significant(p.padj));
        line(x(p.observed),y,x(p.expected),y,rule,3);
        rect(x(p.expected)-7,y-7,14,14,blue);
        dot(x(p.observed),y,6,red);
      });
      text(881,575,'Number of edges',19,'middle');
      rect(735,613,14,14,blue);
      text(760,628,'Expected',19);
      dot(908,620,7,red);
      text(926,628,'Observed',19);
      const discoveries=rows.filter(p=>p.a!==p.b&&significant(p.padj)).length;
      save('adjacency','空间邻接','Spatial adjacency between domains',
        number(qc.edges)+' 条邻接边中，'+discoveries+' 对不同空间域的连接数偏离随机标签参照（BH 校正 P < 0.05）。分域已使用空间信息，该比较主要描述组织布局。',
        '（A）固定邻接图并打乱空间域标签，以置换分布标准化边数。星号表示对全部域对进行双侧置换检验后 BH 校正 P < 0.05，短线表示方差为零。（B）按校正 P 排名前列的跨域连接，比较实际与期望边数。',
        '(A) Edge counts standardised by permuting domain labels over a fixed graph. Stars indicate two-sided permutation tests with BH-adjusted P < 0.05 across all domain pairs. Dashes denote undefined scores. (B) Observed and expected edge counts for leading between-domain pairs ranked by adjusted P.');
    }

    function programs() {
      if(!r.panels.length) return;
      panel(27,45,'A','Expression programs by domain');
      const height = Math.min(92,405/r.panels.length), width = 405/domains.length;
      const y0 = 317-height*r.panels.length/2;
      const scale = colorScale(maxOf(r.activity.map(a=>Math.abs(a.mean))),red,blue);
      domains.forEach((d,i)=>text(172+(i+.5)*width,y0-16,d.domain,18,'middle',ink,true));
      r.panels.forEach((p,j)=>{
        const y = y0+j*height;
        text(156,y+height/2-2,p.name,19,'end',ink,true,132);
        text(156,y+height/2+21,p.coverage+' / '+p.size,17,'end',muted);
        domains.forEach((d,i)=>{
          const a = r.activity.find(a=>a.domain===d.domain&&a.name===p.name);
          tile(172+i*width,y,width,height,a.mean,scale,true);
        });
      });
      scaleLegend(237,591,245,scale,'Domain mean score');
      text(306,670,'Coverage: genes detected / genes in panel',18,'middle',muted);
      for(const [i,p] of r.panels.slice(0,2).entries()) {
        const onlyOne = r.panels.length===1;
        const y = i?387:45;
        panel(622,y,i?'C':'B',p.name,244);
        text(1083,y,'BH P = '+short(p.padj),18,'end',muted,false,161);
        mapValues(r.scores[p.name],642,y+16,429,onlyOne ? 480 : 194,true,'Score');
      }
      const c = r.panels.length===1?'B':'B, C';
      save('programs','表达程序','Spatial distribution of expression programs',
        r.panels.length+' 个基因集达到覆盖要求，'+r.panels.filter(p=>significant(p.padj)).length+' 个具有显著正空间自相关。分数反映基因表达模式，细胞比例或缺氧状态需要其他证据验证。',
        '（A）每个点位按基因标准化表达值的均值打分，再对空间域取平均。名称下方为纳入基因数与预定义基因数。（'+c+'）排名靠前的基因集评分，颜色按各自绝对评分的第 98 百分位饱和。Moran’s I 单侧置换检验在合格基因集内进行 BH 校正。',
        '(A) Mean program scores across domains, computed from spot-level averages of gene-wise z scores. Counts give included and predefined genes. ('+c+') Colours saturate at the 98th percentile of absolute scores within each program. One-sided permutation tests of Moran’s I were BH-adjusted across eligible panels.');
    }

    function comparison() {
      if(!r.repeat) return;
      const other = new Map(r.repeat.moran.map(m=>[m.gene,m]));
      const common = r.moran.filter(m=>other.has(m.gene));
      if(!common.length) return;
      const first = common[0];
      const counterpart = other.get(first.gene);
      const replicated = m=>significant(m.padj) && significant(other.get(m.gene).padj) &&
        m.I>0 && other.get(m.gene).I>0;
      const paired = common.filter(replicated).length;
      panel(27,45,'A','Spatial autocorrelation across sections');
      scatter(115,92,401,395,common.map(m=>({
        x:m.I,y:other.get(m.gene).I,color:replicated(m)?red:'#8295aa'
      })),'Primary section · Moran’s I','Second section · Moran’s I',true);
      dot(78,598,7,red);
      text(97,604,'Both positive, BH P < 0.05 in each  ('+number(paired)+')',18);
      dot(78,640,7,'#8295aa');
      text(97,646,'Other shared genes  ('+number(common.length-paired)+')',18);
      const scale = colorScale(Math.max(maxOf(r.expression[first.gene]),maxOf(r.repeat.expression[first.gene])),blue);
      for(const [i,section] of [r,r.repeat].entries()) {
        const top = i?339:45;
        const values = section.expression[first.gene];
        panel(570,top,i?'C':'B',(i?'Second':'Primary')+' · '+first.gene,310);
        text(1076,top,'I = '+short(i?counterpart.I:first.I),18,'end',muted,false,144);
        tissue(595,top+18,465,234,(_,j)=>scale.color(values[j]),false,section);
      }
      scaleLegend(707,654,230,scale,'log1p expression');
      save('repeat','跨切片复核','Comparison of spatial patterns across sections',
        '两个切片共有 '+number(common.length)+' 个可比较基因，其中 '+number(paired)+' 个在两张切片中均显示显著正空间自相关。切片间未经配准，相似的自相关强度可对应不同组织位置。',
        '（A）共同受检基因的 Moran’s I。斜线表示两者相等，强调色标出在各自检验家族中 BH 校正 P 均小于 0.05 且两者均为正的基因。（B、C）主切片中排名最高的共同受检基因，使用相同表达色标，保留各切片自身坐标。切片比较未假设供者独立。',
        '(A) Moran’s I for genes tested in both sections. The diagonal marks equality. Highlighted genes have positive I and BH-adjusted P < 0.05 in each section. (B, C) The leading shared gene by primary-section rank, shown on one expression scale in native, unregistered coordinates. Donor independence was not assumed.');
    }

    quality();
    domainMap();
    markerPanel();
    moranPanel();
    adjacencyPanel();
    programs();
    comparison();
    return figures;
  }

  return {figures};
})();

