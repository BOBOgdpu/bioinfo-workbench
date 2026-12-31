'use strict';

const gseaPlotIds=['gseaAdvancedPlot','gseaAdvancedPlot2','gseaAdvancedPlot3'];

function gseaPlotSlots(){
  return gseaPlotIds.map(id=>`<div id="${id}Panel" hidden>
    <div class="plot"><canvas id="${id}" width="1800" height="1440"></canvas></div>
    <div class="actions" data-plot="${id}"></div>
  </div>`).join('');
}

function gseaPathwayTitle(name){
  return name.replace(/^HALLMARK_/i,'').replace(/_/g,' ').trim();
}

function gseaCaption(lib,name,byEffect,zh){
  const metric=byEffect?'log₂FC':zh?'带方向的 −log₁₀(P)':'signed −log₁₀(P)';
  const title=libraries[lib][0]+' · '+gseaPathwayTitle(name);
  return zh?
    `${title} 的预排序 GSEA。曲线表示累积富集分数，黑线标出基因集成员的位置。色带表示排序方向，灰色区域显示${metric}。P 值在该库内进行 BH 校正。`:
    `Preranked GSEA for ${title}. The curve shows the running enrichment score. Black ticks mark gene set members, the color strip shows rank direction and the gray area shows ${metric}. P values were adjusted by BH within the library.`;
}

function drawGseaProfiles(reports,ranked,weights,lib,byEffect,passes){
  const plots=[];
  for(const [index,id] of gseaPlotIds.entries()){
    const pathway=reports[index];
    const panel=$(id+'Panel');
    panel.hidden=!pathway;
    clearDownload(panel.querySelector('.actions').nextElementSibling);
    if(!pathway)continue;

    const canvas=$(id);
    const key='GSEA-'+lib+'-'+(index+1);
    const title=gseaPathwayTitle(pathway.name);
    canvas.dataset.gseaTitle='GSEA · '+title;
    canvas.dataset.exportName=key+'-'+title.replace(/[^a-z0-9]+/gi,'-').slice(0,70);
    canvas.setAttribute('aria-label',canvas.dataset.gseaTitle);
    const points=[[0,0]];
    enrichmentWalk(pathway.hits,weights,points);
    if(points.at(-1)[0]<ranked.length)points.push([ranked.length,0]);
    drawGseaProfile(canvas,pathway,points,ranked,libraries[lib][0],byEffect,passes(pathway));
    plots.push({id,key,caption:gseaCaption(lib,pathway.name,byEffect,false),
      captionZh:gseaCaption(lib,pathway.name,byEffect,true)});
  }
  return plots;
}

function gseaTickStep(span,count){
  const target=span/count;
  const unit=Math.pow(10,Math.floor(Math.log10(target)));
  return unit*[1,2,2.5,5,10].find(multiplier=>multiplier*unit>=target);
}

function drawGseaTitle(ctx,title,left,width){
  const words=title.split(/\s+/);
  for(const size of [54,50,46,42,38,34]){
    ctx.font='bold '+size+'px Arial, sans-serif';
    const lines=[];
    let line='';
    for(const word of words){
      const next=line?line+' '+word:word;
      if(line&&ctx.measureText(next).width>width){
        lines.push(line);
        line=word;
      }else line=next;
    }
    lines.push(line);
    if(size>34&&(lines.length>2||lines.some(s=>ctx.measureText(s).width>width)))continue;
    if(lines.length>3)lines.splice(2,lines.length-2,lines.slice(2).join(' '));
    const spacing=size*1.12;
    const baseline=83+size*.35-spacing*(lines.length-1)/2;
    lines.forEach((s,i)=>ctx.fillText(s,left,baseline+i*spacing,width));
    break;
  }
}

function drawGseaProfile(canvas,pathway,points,ranked,library,byEffect,significant){
  const ctx=frame(canvas,'','');
  const left=184,right=1740,width=right-left,n=ranked.length;
  const top=216,curveBottom=802,barcodeTop=828,stripTop=948,stripBottom=1004,bottom=1294;
  const ink='#18212b',muted='#46515e',axis='#20252a';
  const x=rank=>left+width*rank/n;
  function line(x1,y1,x2,y2,color,thickness){
    ctx.strokeStyle=color;
    ctx.lineWidth=thickness;
    ctx.beginPath();
    ctx.moveTo(x1,y1);
    ctx.lineTo(x2,y2);
    ctx.stroke();
  }

  // Reserve space above the curve for statistics, including for negative enrichment.
  ctx.fillStyle=ink;
  const titleWidth=870;
  drawGseaTitle(ctx,gseaPathwayTitle(pathway.name),left,titleWidth);
  ctx.font='30px Arial, sans-serif';
  ctx.fillStyle=muted;
  const metric=byEffect?'log₂FC':'signed −log₁₀(P)';
  ctx.fillText([library,pathway.k+' genes',metric].join('   ·   '),left,182,titleWidth);

  const probability=value=>Number.isFinite(value)?value.toPrecision(3):'—';
  const stats=[
    ['NES',Number.isFinite(pathway.nes)?fmt(pathway.nes):'—'],
    ['P',probability(pathway.p)],
    ['BH-adjusted P',probability(pathway.q)]
  ];
  const tableX=1100,cellWidth=(right-tableX)/3;
  ctx.fillStyle='#e9edf0';
  ctx.fillRect(tableX,49,right-tableX,54);
  ctx.textAlign='center';
  for(const [i,[label,value]] of stats.entries()){
    const cx=tableX+(i+.5)*cellWidth;
    ctx.fillStyle=ink;
    ctx.font='bold 27px Arial, sans-serif';
    ctx.fillText(label,cx,85,cellWidth-12);
    ctx.font='31px Arial, sans-serif';
    ctx.fillText(value,cx,142,cellWidth-10);
  }
  if(!significant){
    ctx.fillStyle=muted;
    ctx.font='26px Arial, sans-serif';
    ctx.fillText('Not significant after BH adjustment',(tableX+right)/2,182);
  }

  const step=Math.max(1,Math.ceil(gseaTickStep(n,6)));
  ctx.font='32px Arial, sans-serif';
  for(let rank=step;rank<=n;rank+=step){
    line(x(rank),top,x(rank),bottom,'#e5e8eb',2);
    line(x(rank),bottom,x(rank),bottom+10,axis,3);
    ctx.fillStyle=ink;
    ctx.fillText(String(rank),x(rank),bottom+51);
  }
  ctx.font='39px Arial, sans-serif';
  ctx.fillText('Rank in Ordered Dataset',(left+right)/2,1410);

  function verticalScale(values,yTop,yBottom,count,label){
    const lo=Math.min(0,...values),hi=Math.max(0,...values);
    const span=hi-lo||1;
    const y=value=>yBottom-(value-lo)/span*(yBottom-yTop);
    const tick=gseaTickStep(span,count);
    ctx.textAlign='right';
    ctx.fillStyle=ink;
    ctx.font='32px Arial, sans-serif';
    for(let i=Math.ceil(lo/tick);i<=Math.floor(hi/tick);i++){
      const v=i*tick;
      line(left-10,y(v),left,y(v),axis,3);
      ctx.fillText(scatterTick(v,tick*5),left-21,y(v)+10,92);
    }
    ctx.save();
    ctx.translate(54,(yTop+yBottom)/2);
    ctx.rotate(-Math.PI/2);
    ctx.textAlign='center';
    ctx.font='37px Arial, sans-serif';
    ctx.fillText(label,0,0,yBottom-yTop+55);
    ctx.restore();
    return y;
  }

  const yES=verticalScale(points.map(p=>p[1]),top+14,curveBottom,5,'Running Enrichment Score');
  line(left,yES(0),right,yES(0),'#aab2b9',2);
  ctx.strokeStyle=pathway.es<0?'#26699c':'#bc302e';
  ctx.lineWidth=5;
  ctx.beginPath();
  ctx.moveTo(left,yES(0));
  for(const [rank,value] of points)ctx.lineTo(x(rank),yES(value));
  ctx.stroke();

  ctx.fillStyle='#101214';
  for(const hit of pathway.hits)ctx.fillRect(x(hit+1)-1.6,barcodeTop,3.2,stripTop-barcodeTop);

  // The zero crossing need not be at the midpoint. Keep ties at zero neutral.
  const firstNonpositive=ranked.findIndex(g=>g.rank<=0);
  const firstNegative=ranked.findIndex(g=>g.rank<0);
  const gradient=ctx.createLinearGradient(left,0,right,0);
  gradient.addColorStop(0,ranked[0].rank>0?'#d64932':'#f9f9f9');
  if(firstNonpositive>=0)gradient.addColorStop(firstNonpositive/n,'#f9f9f9');
  if(firstNegative>=0)gradient.addColorStop(firstNegative/n,'#f9f9f9');
  gradient.addColorStop(1,ranked[n-1].rank<0?'#287ab3':'#f9f9f9');
  ctx.fillStyle=gradient;
  ctx.fillRect(left,stripTop,width,stripBottom-stripTop);

  const yMetric=verticalScale([ranked[0].rank,ranked[n-1].rank],stripBottom+25,bottom-18,5,'Ranked List Metric');
  ctx.fillStyle='#b9bdc1';
  ctx.beginPath();
  ctx.moveTo(left,yMetric(0));
  // The ranking is monotone. Keep both extremes of each screen column.
  const stride=Math.ceil(n/width);
  for(let i=0;i<n;i+=stride){
    const end=Math.min(n,i+stride);
    ctx.lineTo(x(i+1),yMetric(ranked[i].rank));
    if(end>i+1)ctx.lineTo(x(end),yMetric(ranked[end-1].rank));
  }
  ctx.lineTo(right,yMetric(0));
  ctx.closePath();
  ctx.fill();
  line(left,yMetric(0),right,yMetric(0),'#939ba2',2);
  line(left,top,left,bottom,axis,4);
  line(left,bottom,right,bottom,axis,4);
}
