'use strict';
const originalColors=['#4b61b8','#d36347','#118880','#8863ab','#ce8b24','#2389c2','#c94d85','#6c9445','#505365','#8372d5','#e88481','#478a99','#987457','#398f65','#9b4d60','#426c78','#b589af','#463b8e','#35817c','#683353','#8a6808','#425125'];
const ink='#24364a', dim='#566777';
function makePlot(canvas,key,title,options){
  const colors=Paper.series(originalColors).slice();
  if(colors.length<22)colors.push(...originalColors.slice(colors.length));
  const c=canvas.getContext('2d'), {color,group,rows,labels}=options;
  const w=1080,h=650;
  c.setTransform(2,0,0,2,0,0);
  c.fillStyle='#fff'; c.fillRect(0,0,w,h);
  function label(value,x,y,size=17,align='left',fill=ink,weight=400,width=980){
    c.fillStyle=fill;c.textAlign=align;c.textBaseline='middle';
    c.font=weight+' '+size+'px Arial, sans-serif';
    const text=typeof value==='number'?String(value).replace(/^-/, '−').replace(/e-/,'e−'):String(value);
    c.fillText(text,x,y,width);
  }
  function line(a,b,x,y,stroke='#cfd8df',thickness=1){
    c.strokeStyle=stroke;c.lineWidth=thickness;c.beginPath();c.moveTo(a,b);c.lineTo(x,y);c.stroke();
  }
  function point(x,y,r,fill){
    c.fillStyle=fill;c.beginPath();c.arc(x,y,r,0,Math.PI*2);c.fill();
  }
  function axis(s,x,y){
    c.save();c.translate(x,y);c.rotate(-Math.PI/2);label(s,0,0,18,'center');c.restore();
  }
  function legend(values,x,y,availableHeight=500){
    const step=Math.min(41,availableHeight/values.length);
    values.forEach((v,i)=>{
      point(x,y+i*step,6,colors[i%colors.length]);
      label(v,x+16,y+i*step,Math.max(11,Math.min(18,step*.82)),'left',ink,500,1030-x);
    });
  }
  label(title,w/2,36,25,'center',ink,600);
  if(key==='group_means'){
    const adjusted=new Map(getRows('omnibus_composition').map(r=>[r.cell_type,r.padj]));
    const values=new Map();
    for(const row of rows){
      if(!values.has(row.cell_type))values.set(row.cell_type,new Map());
      values.get(row.cell_type).set(row.group,+row.mean_pct);
    }
    const peak=type=>Math.max(...values.get(type).values());
    const types=Array.from(values.keys()).sort((a,b)=>peak(b)-peak(a)).slice(0,16);
    const ceiling=Math.max(1,...types.map(peak));
    const dx=648/labels.length;
    const dy=Math.min(96,360/types.length);
    const first=345-types.length*dy/2;
    const scale=v=>Paper.active?Paper.scale(.5+.5*v):'hsl(208 50% '+(97-65*v)+'%)';
    label('Population',46,first-22,16,'left',dim,600);
    label('Overall BH P',961,first-22,16,'center',dim,600);
    for(const [i,name] of labels.entries()){
      const x=246+dx*(i+.5);
      if(dx>=95){
        const words=name.split(/\s+/);
        const lines=[];
        c.font='600 16px Arial, sans-serif';
        for(const word of words){
          const extended=lines.length?lines.at(-1)+' '+word:word;
          if(!lines.length||(lines.length<4&&c.measureText(extended).width>dx-10))lines.push(word);
          else lines[lines.length-1]=extended;
        }
        lines.forEach((s,j)=>label(s,x,first-22-19*(lines.length-j-1),16,'center',ink,600,dx-8));
      }else{
        c.save();c.translate(x,first-10);c.rotate(-Math.PI/3);
        label(name,0,0,14,'left',ink,500,104);c.restore();
      }
    }
    for(const [i,type] of types.entries()){
      const y=first+dy*i;
      const q=adjusted.get(type);
      label(type,231,y+dy/2,16,'right',ink,500,205);
      label(valid(q)?pval(q):'—',961,y+dy/2,16,'center',ink,valid(q)&&+q<.05?700:400,126);
      for(const [j,g] of labels.entries()){
        const pct=values.get(type).get(g);
        const x=246+j*dx;
        c.fillStyle=scale(pct/ceiling);
        c.fillRect(x+1,y+1,dx-2,dy-2);
        if(dx>=54){
          const rgb=parseInt(c.fillStyle.slice(1),16);
          const brightness=(rgb>>16)*.299+((rgb>>8)&255)*.587+(rgb&255)*.114;
          label(pct.toFixed(1),x+dx/2,y+dy/2,16,'center',brightness<142?'white':ink,500,dx-6);
        }
      }
    }
    label('Mean fraction (%)',369,580,16,'right',dim);
    label(0,405,580,15,'right');
    for(let i=0;i<260;i++){c.fillStyle=scale(i/259);c.fillRect(417+i,573,1.1,14)}
    label(ceiling.toFixed(1),688,580,15);
    if(values.size>types.length)label('Top 16 populations by maximum mean fraction · all populations in the table',540,620,15,'center',dim);
  }else if(key==='qc'){
    const samples=rows.slice().sort((a,b)=>labels.indexOf(a.group)-labels.indexOf(b.group)||
      String(a.donor||a.sample).localeCompare(String(b.donor||b.sample),'en',{numeric:true}));
    const step=895/samples.length;
    const groups=['Retained','QC exclusions',browserStudy()?'Labeled multiplets':'Predicted doublets'];
    const fills=[colors[0],colors[1],colors[2]];
    const excluded=r=>Number(r.doublets_removed)||Number(r.author_doublets)||0;
    if(!samples.some(excluded))groups.pop();
    groups.forEach((value,i)=>{
      const x=540+(i-(groups.length-1)/2)*246-80;
      c.fillStyle=fills[i];c.fillRect(x,73,16,16);
      label(value,x+24,81,16);
    });
    for(let i=0;i<=4;i++){
      const y=504-i*88;
      line(100,y,995,y);label(i*25+'%',85,y,16,'right',dim);
    }
    samples.forEach((row,i)=>{
      const x=100+step*(i+.5),width=Math.min(75,.72*step);
      const n=+row.input,kept=+row.retained,doublets=excluded(row);
      let y=504;
      [kept,n-kept-doublets,doublets].forEach((value,j)=>{
        const size=n?352*value/n:0;
        c.fillStyle=fills[j];c.fillRect(x-width/2,y-size,width,size);
        y-=size;
      });
      if(step>30)label(kept.toLocaleString('en-US'),x,131,15,'center',ink,600,step-4);
      if(step>16){
        c.save();c.translate(x,516);c.rotate(-Math.PI/3);
        label(row.donor||row.sample,0,0,14,'right',dim,400,80);c.restore();
      }
    });
    let start=0;
    for(const group of labels){
      const size=samples.filter(r=>r.group===group).length*step;
      line(102+start,597,98+start+size,597,ink);
      label(group,100+start+size/2,618,17,'center',ink,600,Math.max(20,size-6));
      start+=size;
    }
  }else if(key==='diversity'){
    const tests=getRows('diversity_tests');
    const paired=+study.core.paired_donors>0;
    const members=labels.map(group=>new Set(rows.filter(r=>r.group===group).map(r=>r.donor)));
    const eligible=paired?rows.filter(r=>members.every(ids=>ids.has(r.donor))):rows;
    for(const [index,name] of ['Shannon','Richness'].entries()){
      const field=name.toLowerCase(),left=70+index*526;
      const test=tests.find(r=>r.metric===name);
      const data=eligible.filter(r=>valid(r[field]));
      if(!data.length)continue;
      const peak=data.reduce((max,row)=>Math.max(max,+row[field]),0);
      const scale=field==='richness'?Math.max(4,4*Math.ceil(peak/4)):Math.max(.4,Math.ceil(peak*2.5)*.4);
      const y=value=>535-360*value/scale;
      label(index?'Detected populations':'Shannon diversity',left+195,90,20,'center',ink,600);
      label(test&&valid(test.padj)?'BH-adjusted P '+pval(test.padj):'Descriptive only',left+195,127,17,'center',dim);
      for(let j=0;j<=4;j++){
        const tick=scale*j/4;
        label(+tick.toPrecision(3),left-10,y(tick),16,'right',dim);
        line(left,y(tick),left+402,y(tick),'#e1e6ef');
      }
      const points=labels.map((group,j)=>{
        const part=data.filter(r=>r.group===group);
        const x=left+102+198*j;
        const words=group.split(/\s+/);
        if(group.length>21&&words.length>1){
          const middle=Math.ceil(words.length/2);
          label(words.slice(0,middle).join(' '),x,552,16,'center',ink,500,184);
          label(words.slice(middle).join(' '),x,571,16,'center',ink,500,184);
        }else label(group,x,566,17,'center',ink,500,184);
        label('n = '+part.length,x,595,16,'center',dim);
        return part.map((r,i)=>({x:x+((i*.618034+.42)%1-.5)*68,y:y(+r[field]),id:r.donor}));
      });
      if(paired){
        const right=new Map(points[1].map(p=>[p.id,p]));
        for(const a of points[0]){
          const b=right.get(a.id);
          if(b)line(a.x,a.y,b.x,b.y,'#b5bdcc',1.45);
        }
      }
      points.forEach((list,j)=>{
        if(!list.length)return;
        const x=left+102+198*j;
        const mean=list.reduce((sum,p)=>sum+p.y,0)/list.length;
        for(const p of list)point(p.x,p.y,list.length>40?4:6.5,colors[j]);
        line(x-39,mean,x+39,mean,ink,3);
      });
    }
    label(paired?'Lines connect complete pairs. Horizontal bars indicate means.':'Each point represents one sampling unit. Horizontal bars indicate means.',540,628,16,'center',dim);
  }else if(key in enrichmentNames){
    const terms=rows.filter(r=>valid(r.padj)&&valid(r.overlap)&&r.term).sort((a,b)=>a.padj-b.padj||a.p-b.p).slice(0,9);
    const score=r=>-Math.log10(Math.max(1e-300,Number(r.padj)));
    const max=Math.max(2,...terms.map(score)),step=Math.min(62,464/terms.length);
    const x0=532,x1=856,y0=324-terms.length*step/2;
    for(let i=0;i<5;i++){
      const x=x0+(x1-x0)*i/4;
      line(x,101,x,558,'#e1e6ef');
      label(Number((i*max/4).toPrecision(3)),x,578,16,'center',dim);
    }
    label('Term  ·  network and module',24,78,16,'left',dim,600);
    label('Overlap',911,78,16,'center',dim,600);
    label('BH-adjusted P',1007,78,15,'center',dim,600);
    line(24,93,1054,93);
    const threshold=x0+(x1-x0)*(-Math.log10(.05))/max;
    c.setLineDash([6,5]);
    line(threshold,101,threshold,558,dim);
    c.setLineDash([]);
    terms.forEach((r,i)=>{
      const y=y0+step*(i+.5),x=x0+(x1-x0)*score(r)/max;
      const hue=hit(r)?colors[0]:'#a6afbb';
      label(r.term.replace(/\s*\(GO:\d+\)$/,''),24,y-10,17,'left',ink,550,480);
      label([r.network==='all'?'Pooled':r.network,r.module].filter(Boolean).join(' · '),24,y+10,15,'left',dim,400,480);
      line(x0,y,x,y,hue,3);
      point(x,y,6,hue);
      label(r.overlap,911,y,16,'center');
      label(pval(r.padj),1007,y,16,'center',ink,hit(r)?600:400,95);
    });
    label('−log₁₀ (BH-adjusted P)',(x0+x1)/2,615,18,'center');
    label('Dashed line: BH-adjusted P = 0.05',24,615,16,'left',dim);
  }else if(key==='de_summary'){
    const visible=rows.slice(0,12);
    const max=Math.max(...visible.map(r=>r.n));
    const step=Math.min(116,450/visible.length);
    const top=317-step*visible.length/2;
    const height=Math.min(31,.52*step);
    label('Population',286,87,18,'right',dim,600);
    label('Testable genes',563,87,18,'center',dim,600);
    label('Tested',878,87,18,'center',dim,600);
    label('BH hits',994,87,18,'center',dim,600);
    line(35,108,1048,108);
    visible.forEach((row,i)=>{
      const y=top+step*(i+.5);
      label(row.label,286,y,18,'right',ink,500,269);
      c.fillStyle='#d5dfeb';
      c.fillRect(312,y-height/2,485*row.n/max,height);
      c.fillStyle=colors[0];
      c.fillRect(312,y-height/2,485*row.value/max,height);
      label(fmt(row.n),878,y,18,'center',ink,500,90);
      label(fmt(row.value),994,y,18,'center',row.value?colors[0]:dim,600,90);
    });
    const ticks=Math.min(max,4);
    for(let i=0;i<=ticks;i++){
      const x=312+i*485/ticks;
      line(x,563,x,572,dim);
      label(fmt(Math.round(max*i/ticks)),x,590,16,'center',dim);
    }
    line(312,563,797,563,dim);
    label('Dark segment: BH-adjusted P < 0.05 within each population',540,627,17,'center',dim);
  }else if(key in contrasts){
    const visible=rows.slice(0,12);
    const count=key==='branch_counts',percent=key==='browser_stability'||key==='expression_stability';
    const signed=!count&&!percent;
    const showP=visible.some(r=>valid(r.padj));
    const observedMax=Math.max(...visible.map(r=>Math.abs(+r.value)));
    const max=percent?100:key==='browser_correlation'?1:observedMax||1;
    const zero=signed?555:316,span=signed?220:458;
    const step=Math.min(62,464/visible.length),top=326-step*visible.length/2;
    const titles=count?'Genes':percent?'Agreement':key==='composition_tests'?'Δ (pp)':key==='candidate_evidence'?'log₂FC':key==='network_shift'?'Δr':'r';
    label('Measure',300,78,16,'right',dim,600);
    label(titles,showP?865:945,78,16,'center',dim,600);
    if(showP)label('BH-adjusted P',990,78,16,'center',dim,600);
    line(32,94,1050,94);
    line(zero,104,zero,565,'#8894a8',1.25);
    for(const [i,r] of visible.entries()){
      const y=top+(i+.5)*step;
      const x=zero+span*r.value/max;
      const hue=colors[r.value<0?0:1];
      label(r.label,300,y,17,'right',ink,500,284);
      line(316,y,775,y,'#e5e9f2');
      line(zero,y,x,y,hue,4);
      point(x,y,7,hue);
      const value=count?fmt(r.value):percent?(+r.value).toFixed(1)+'%':Number((+r.value).toPrecision(3));
      label(value,showP?865:945,y,17,'center',ink,500,showP?104:186);
      if(showP)label(pval(r.padj),990,y,16,'center',ink,hit(r)?700:400,118);
    }
    const ticks=signed?[-1,-.5,0,.5,1]:[0,.25,.5,.75,1];
    for(const t of ticks){
      const value=max*t;
      if(count&&!Number.isInteger(value))continue;
      label(Number(value.toPrecision(3)),zero+t*span,588,16,'center',dim);
    }
    if(signed&&key!=='browser_correlation')label(labels[1]+' − '+labels[0],550,623,16,'center',ink,500,900);
  }else if(liveKeys.includes(key)){
    const list=rows.slice(0,12),max=Math.max(.001,...list.map(r=>Math.abs(r.value)));
    const step=480/list.length;
    line(640,78,640,568,dim);
    list.forEach((r,i)=>{
      const y=78+(i+.5)*step,x=640+310*r.value/max;
      label(r.label,270,y,17,'right',ink,500,250);
      line(640,y,x,y,colors[r.value<0?0:1],8);
      point(x,y,7,colors[r.value<0?0:1]);
      label(r.value,x+(r.value<0?-14:14),y,16,r.value<0?'right':'left');
    });
    label('0',640,590,16,'center');
  }else if(['umap','spectral','trajectory','pca'].includes(key)){
    const [x,y]={pca:['PC1','PC2'],umap:['UMAP1','UMAP2'],spectral:['DC1','DC2'],trajectory:['DDR1','DDR2']}[key];
    const values=[...new Set(rows.map(r=>r[color]))].sort((a,b)=>String(a).localeCompare(String(b),'en',{numeric:true}));
    const levels=new Map(values.map((s,i)=>[s,i]));
    const bounds=k=>rows.reduce(([a,b],r)=>[Math.min(a,+r[k]),Math.max(b,+r[k])],[Infinity,-Infinity]);
    const [left,right]=bounds(x), [bottom,top]=bounds(y);
    const scale=Math.min(660/Math.max(.001,right-left),480/Math.max(.001,top-bottom));
    const expr=options.expression;
    const max=expr?expr.reduce((a,b)=>Math.max(a,b),0):0;
    const intensity=v=>Paper.active?Paper.scale(v):'hsl('+(212-53*v)+' 60% '+(92-67*v)+'%)';
    const order=rows.map((r,i)=>i);
    if(expr)order.sort((a,b)=>expr[a]-expr[b]);
    if(key==='pca'){
      for(let j=0;j<=4;j++){
        const X=417+660*(j/4-.5),Y=325+480*(.5-j/4);
        line(X,85,X,565,'#edf0f7');
        line(87,Y,747,Y,'#edf0f7');
        label(+((left+right)/2+(X-417)/scale).toPrecision(3),X,588,15,'center',dim);
        label(+((top+bottom)/2+(325-Y)/scale).toPrecision(3),77,Y,15,'right',dim,400,48);
      }
    }
    c.globalAlpha=rows.length>3000?.76:.84;
    for(const i of order){
      const r=rows[i];
      const X=417+(r[x]-(left+right)/2)*scale, Y=325-(r[y]-(top+bottom)/2)*scale;
      const fill=expr?intensity(expr[i]/(max||1)):colors[levels.get(r[color])%colors.length];
      point(X,Y,rows.length>3000?2.45:4,fill);
    }
    c.globalAlpha=1;
    if(key==='pca'){
      line(87,85,87,565,ink,1.35);line(87,565,747,565,ink,1.35);
      axis(y,17,325);label(x,417,621,18,'center');
    }else{
      line(67,490,67,577,ink,2);line(67,577,151,577,ink,2);
      axis(y,40,535);label(x,105,604,16,'center');
    }
    if(expr){
      label(browserStudy()?expressionUnit():'log1p (CP10K)',810,191,18,'left',ink,600,236);
      for(let i=0;i<200;i++){
        c.fillStyle=intensity(1-i/200);
        c.fillRect(810,222+i,24,1.3);
      }
      label(max.toFixed(2),849,222);label(0,849,422);return;
    }
    const shown=values.slice(0,21);
    legend(shown,787,Math.max(90,330-(shown.length-1)*18),480);
    if(shown.length<values.length)label('+'+(values.length-shown.length)+' labels in table',790,598,16);
  }else if(key==='composition'){
    const values=[...new Set(rows.map(r=>r.cell_type))].sort((a,b)=>a.localeCompare(b,'en',{numeric:true}));
    const samples=[...new Set(rows.map(r=>r.sample))].sort((a,b)=>{
      const A=rows.find(r=>r.sample===a),B=rows.find(r=>r.sample===b);
      return labels.indexOf(A.group)-labels.indexOf(B.group)||String(A.donor||A.sample).localeCompare(String(B.donor||B.sample));
    });
    const data=new Map(samples.map(v=>[v,[]]));
    rows.forEach(r=>data.get(r.sample).push(r));
    const dx=670/samples.length;
    for(let i=0;i<5;i++){
      const y=520-i*109;
      line(92,y,762,y);label(i*25+'%',80,y,16,'right',dim);
    }
    let i=0;
    for(const g of labels){
      const start=i;
      for(const s of samples){
        const items=data.get(s);
        if(items[0].group!==g)continue;
        let y=520;
        items.sort((a,b)=>values.indexOf(a.cell_type)-values.indexOf(b.cell_type));
        for(const row of items){
          const height=436*row.fraction;
          c.fillStyle=colors[values.indexOf(row.cell_type)%colors.length];
          c.fillRect(92+i*dx+dx*.06,y-height,dx*.88,height+.1);y-=height;
        }
        if(samples.length<=28){
          c.save();c.translate(92+(i+.5)*dx,533);c.rotate(-Math.PI/3);
          label(items[0].donor||items[0].sample,0,0,14,'right',dim,400,69);c.restore();
        }
        i++;
      }
      line(92+start*dx,602,92+i*dx-4,602,ink);
      label(g,92+(start+i)*dx/2,625,17,'center',ink,600,Math.max(20,(i-start)*dx-4));
    }
    legend(values.slice(0,22),790,110,462);
    if(values.length>22)label('+'+(values.length-22)+' labels in table',790,598,16);
  }else if(key==='de'){
    const points=rows.filter(r=>r.cell_type===group&&valid(r.padj)&&valid(expressionEffect(r))).map(r=>({...r,log2FC:expressionEffect(r)}));
    if(!points.length){label('Insufficient eligible pseudobulks',540,325,24,'center');return}
    const s=r=>-Math.log10(Math.max(1e-300,Number(r.padj)));
    const extent=points.reduce((mx,r)=>Math.max(mx,Math.abs(+r.log2FC)),1)*1.1;
    const ymax=points.reduce((mx,r)=>Math.max(mx,s(r)),-Math.log10(.05))*1.12;
    const X=r=>560+r.log2FC*444/extent, Y=r=>540-s(r)*428/ymax;
    for(let i=0;i<=4;i++){
      const y=540-107*i;
      line(116,y,1004,y);label(+(ymax*i/4).toPrecision(3),102,y,16,'right');
      label(+(extent*(i-2)/2).toFixed(2),116+222*i,576,16,'center');
    }
    c.setLineDash([6,5]);line(560,103,560,540,dim);
    line(116,Y({padj:.05}),1004,Y({padj:.05}),dim);c.setLineDash([]);
    const significant=points.filter(hit).sort((a,b)=>a.padj-b.padj);
    const higher=significant.filter(p=>+p.log2FC>0).length;
    const lower=significant.filter(p=>+p.log2FC<0).length;
    c.globalAlpha=points.length>2500?.45:.74;
    for(const p of points)if(!hit(p))point(X(p),Y(p),points.length>2500?2.45:3.2,'#8293ab');
    c.globalAlpha=1;
    for(const p of significant)point(X(p),Y(p),3.8,+p.log2FC>0?colors[1]:colors[0]);
    const marked=[];
    for(const p of significant){
      const x=Math.min(981,Math.max(153,X(p))),y=Y(p)-18;
      if(marked.some(([u,v])=>Math.abs(u-x)<128&&Math.abs(v-y)<29))continue;
      c.fillStyle='#ffffffec';c.fillRect(x-59,y-12,118,24);
      label(p.gene,x,y,16,'center',ink,600,115);
      marked.push([x,y]);if(marked.length===5)break;
    }
    axis('−log₁₀ (BH-adjusted P)',35,330);
    label((browserStudy()?'Mean difference in '+expressionUnit():'log₂ fold change')+'  ·  '+labels[1]+' vs '+labels[0],560,617,18,'center',ink,500,975);
    label('Lower · '+fmt(lower),185,77,18,'center',colors[0],600);
    label('Higher · '+fmt(higher),937,77,18,'center',colors[1],600);
    label('BH-adjusted P < 0.05',560,77,17,'center',dim);
  }else if(key==='marker_expression'){
    const annotated=!!rows[0]?.cell_type;
    const reviewed=!!rows[0]?.level;
    const rowKey=annotated?'cell_type':'cluster';
    const types=[...new Set(rows.map(r=>r[rowKey]))];
    const allGenes=[...new Set(rows.map(r=>r.gene))];
    // For large panels prioritize one specific marker per cluster before filling
    // extra columns, so a late cluster is represented even on a crowded plot.
    const firstByCluster=new Set();
    if(allGenes.length>60){
      for(const type of types){
        const best=rows.filter(r=>r[rowKey]===type).sort((a,b)=>+b.mean-a.mean)
          .find(r=>!firstByCluster.has(r.gene));
        if(best)firstByCluster.add(best.gene);
      }
    }
    const genes=[...new Set([...firstByCluster,...allGenes])].slice(0,60);
    const left=annotated?222:91, dx=(1048-left)/genes.length,dy=392/types.length;
    const peak=new Map(),targets=new Map();
    for(const row of rows){
      peak.set(row.gene,Math.max(peak.get(row.gene)||1e-8,+row.mean));
      if(reviewed)targets.set(row.gene,row.target);
    }
    const groupColors=[...types].sort((a,b)=>a.localeCompare(b,'en',{numeric:true}));
    const groupColor=type=>colors[groupColors.indexOf(type)%colors.length];
    const radius=Math.min(19,.43*dx,.43*dy);
    const shade=value=>Paper.active?Paper.scale(value):'rgb('+[0,1,2].map(i=>Math.round([226,232,248][i]*(1-value)+[56,38,168][i]*value)).join(',')+')';
    types.forEach((type,i)=>{
      const y=76+i*dy;
      if(i%2===0){c.fillStyle='#f7f8fc';c.fillRect(left,y,dx*genes.length,dy)}
      if(reviewed){
        c.fillStyle=groupColor(type);
        c.fillRect(left-7,y+2,5,dy-4);
      }
      const name=rows[0].level==='cluster'?'Cluster '+type:type;
      label(name,left-15,y+dy/2,Math.min(18,dy*.76),'right',ink,500,left-30);
    });
    genes.forEach((gene,j)=>{
      const x=left+(j+.5)*dx;
      if(reviewed){
        const target=targets.get(gene);
        if(groupColors.includes(target)){
          c.fillStyle=groupColor(target);
          c.fillRect(x-dx/2+2,68,dx-4,4);
        }
        if(j&&target!==targets.get(genes[j-1]))line(x-dx/2,76,x-dx/2,468,'#e1e6ef');
      }else if(annotated&&j%2===0){
        c.fillStyle=colors[j/2%colors.length];c.fillRect(x-dx/2+3,68,2*dx-6,4);
        line(x-dx/2,76,x-dx/2,468);
      }
      c.save();c.translate(x,481);c.rotate(-Math.PI/2);
      label(gene,0,0,Math.min(17,dx*.85),'right',ink,500,104);c.restore();
    });
    for(const r of rows){
      const ix=genes.indexOf(r.gene),iy=types.indexOf(r[rowKey]);
      if(ix<0||!(+r.pct>0))continue;
      point(left+(ix+.5)*dx,76+(iy+.5)*dy,radius*Math.sqrt(+r.pct),shade(+r.mean/peak.get(r.gene)));
    }
    if(!annotated)axis(study.online?'K-means cluster':browserStudy()?'Spectral cluster':'Leiden cluster',30,270);
    label('Cells detected',58,611,17);
    [10,25,50,100].forEach((v,i)=>{
      point(217+i*85,611,radius*Math.sqrt(v/100),shade(.75));
      label(v+'%',240+i*85,611,15);
    });
    label('Mean / gene maximum',610,611,17);
    for(let i=0;i<160;i++){c.fillStyle=shade(i/159);c.fillRect(834+i,602,1,18)}
    label('0',822,611,15,'right');label('1',1005,611,15);
  }
}
