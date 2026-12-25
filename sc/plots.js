'use strict';
const colors=['#4b61b8','#d36347','#118880','#8863ab','#ce8b24','#2389c2','#c94d85','#6c9445','#505365','#8372d5','#e88481','#478a99','#987457','#398f65','#9b4d60'];
const ink='#24364a', dim='#566777';
function makePlot(canvas,key,title,options){
  const c=canvas.getContext('2d'), {color,group,rows,labels}=options;
  const w=1080,h=650;
  c.setTransform(2,0,0,2,0,0);
  c.fillStyle='#fff'; c.fillRect(0,0,w,h);
  function label(value,x,y,size=17,align='left',fill=ink,weight=400,width=980){
    c.fillStyle=fill;c.textAlign=align;c.textBaseline='middle';
    c.font=weight+' '+size+'px Arial, sans-serif';
    c.fillText(String(value),x,y,width);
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
  if(['umap','trajectory'].includes(key)){
    const [x,y]=key==='umap'?['UMAP1','UMAP2']:['DDR1','DDR2'];
    const values=[...new Set(rows.map(r=>r[color]))].sort((a,b)=>a.localeCompare(b,'en',{numeric:true}));
    const levels=new Map(values.map((s,i)=>[s,i]));
    const bounds=k=>rows.reduce(([a,b],r)=>[Math.min(a,+r[k]),Math.max(b,+r[k])],[Infinity,-Infinity]);
    const [left,right]=bounds(x), [bottom,top]=bounds(y);
    const scale=Math.min(660/Math.max(.001,right-left),480/Math.max(.001,top-bottom));
    const expr=options.expression;
    const max=expr?expr.reduce((a,b)=>Math.max(a,b),0):0;
    const intensity=v=>'hsl('+(212-53*v)+' 60% '+(92-67*v)+'%)';
    const order=rows.map((r,i)=>i);
    if(expr)order.sort((a,b)=>expr[a]-expr[b]);
    c.globalAlpha=rows.length>3000?.76:.84;
    for(const i of order){
      const r=rows[i];
      const X=417+(r[x]-(left+right)/2)*scale, Y=325-(r[y]-(top+bottom)/2)*scale;
      const fill=expr?intensity(expr[i]/(max||1)):colors[levels.get(r[color])%colors.length];
      point(X,Y,rows.length>3000?2.45:4,fill);
    }
    c.globalAlpha=1;
    line(67,490,67,577,ink,2);line(67,577,151,577,ink,2);
    axis(y,40,535);label(x,105,604,16,'center');
    if(expr){
      label('log1p (CP10K)',810,191,18,'left',ink,600);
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
    const values=[...new Set(rows.map(r=>r.cell_type))].sort();
    const samples=[...new Set(rows.map(r=>r.sample))].sort((a,b)=>{
      const A=rows.find(r=>r.sample===a),B=rows.find(r=>r.sample===b);
      return labels.indexOf(A.group)-labels.indexOf(B.group)||A.donor.localeCompare(B.donor);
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
          label(items[0].donor,0,0,14,'right',dim,400,69);c.restore();
        }
        i++;
      }
      line(92+start*dx,602,92+i*dx-4,602,ink);
      label(g,92+(start+i)*dx/2,625,17,'center',ink,600,Math.max(20,(i-start)*dx-4));
    }
    legend(values.slice(0,22),790,110,462);
  }else if(key==='de'){
    const points=rows.filter(r=>r.cell_type===group&&valid(r.padj)&&valid(r.log2FC));
    if(!points.length){label('Insufficient eligible pseudobulks',540,325,24,'center');return}
    const s=r=>-Math.log10(Math.max(1e-300,Number(r.padj)));
    const extent=points.reduce((mx,r)=>Math.max(mx,Math.abs(+r.log2FC)),1)*1.1;
    const ymax=points.reduce((mx,r)=>Math.max(mx,s(r)),2)*1.1;
    const X=r=>560+r.log2FC*444/extent, Y=r=>553-s(r)*436/ymax;
    for(let i=0;i<=4;i++){
      const y=553-109*i;
      line(116,y,1004,y);label(+(ymax*i/4).toPrecision(3),102,y,16,'right');
      label(+(extent*(i-2)/2).toFixed(2),116+222*i,576,16,'center');
    }
    c.setLineDash([6,5]);line(560,100,560,553,dim);
    line(116,Y({padj:.05}),1004,Y({padj:.05}),dim);c.setLineDash([]);
    c.globalAlpha=.72;
    for(const p of points)point(X(p),Y(p),3.7,+p.padj>=.05?'#9caaba':+p.log2FC>0?colors[1]:colors[0]);
    c.globalAlpha=1;
    const marked=[];
    for(const p of points.filter(p=>+p.padj<.05).sort((a,b)=>+a.padj- +b.padj)){
      const x=Math.min(981,Math.max(153,X(p))),y=Y(p)-18;
      if(marked.some(([u,v])=>Math.abs(u-x)<128&&Math.abs(v-y)<29))continue;
      c.fillStyle='#ffffffec';c.fillRect(x-59,y-12,118,24);
      label(p.gene,x,y,16,'center',ink,600,115);
      marked.push([x,y]);if(marked.length===5)break;
    }
    axis('−log₁₀ (BH-adjusted P)',35,330);
    label('log₂ fold change  ·  '+labels[1]+' vs '+labels[0],560,617,18,'center');
    label('Lower',173,78,17,'center',colors[0],600);label('Higher',949,78,17,'center',colors[1],600);
  }else if(key==='marker_expression'){
    const clusters=[...new Set(rows.map(r=>r.cluster))], genes=[...new Set(rows.map(r=>r.gene))].slice(0,38);
    const dx=934/genes.length,dy=406/clusters.length;
    const max=rows.reduce((v,r)=>Math.max(v,+r.mean),.001);
    for(const [i,s] of clusters.entries())label(s,80,74+(i+.5)*dy,Math.min(15,dy*.85),'right');
    for(const [j,g] of genes.entries()){
      c.save();c.translate(94+(j+.5)*dx,488);c.rotate(-Math.PI/2);
      label(g,0,0,14,'right',ink,500,108);c.restore();
    }
    for(const r of rows){
      const ix=genes.indexOf(r.gene);
      if(ix<0)continue;
      point(94+(ix+.5)*dx,74+(clusters.indexOf(r.cluster)+.5)*dy,.44*Math.min(dx,dy)*Math.sqrt(+r.pct),'rgba(5,104,115,'+(.18+.82*r.mean/max)+')');
    }
    axis('Leiden cluster',38,270);
    label('Dot area: detection fraction   •   Darker color: higher mean log-normalized expression',540,622,17,'center');
  }
}
