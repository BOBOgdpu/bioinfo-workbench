'use strict';

// Capture the plotting primitives at their original coordinates. This avoids
// raster tracing and keeps labels editable in the SVG exports.
const vectorScenes=new WeakMap();
let vectorSceneId=0;
const coord=value=>Math.round(value*1000)/1000;

function copyScene(target,source){
  const scene=vectorScenes.get(source);
  if(scene)vectorScenes.set(target,{...scene});
  else vectorScenes.delete(target);
}

function vectorMarkup(canvas){
  const scene=vectorScenes.get(canvas);
  if(!scene)throw Error('Missing drawing geometry for '+(canvas.dataset.figureKey||canvas.id));
  const style=scene.palette?' style="filter:'+xml(scene.palette)+'"':'';
  let body=scene.nodes.join('');
  if(Paper.active&&!scene.fixedColors)body=body.replace(/(fill|stroke|stop-color)="(#[a-f0-9]{6}|rgb\([\d, ]+\))"/gi,(_,attr,color)=>{
    const rgb=color.startsWith('#')?color.slice(1).match(/../g).map(s=>parseInt(s,16)):color.match(/\d+/g).map(Number);
    return attr+'="rgb('+Paper.tint(...rgb).join(',')+')"';
  });
  return '<g'+style+'>'+body+'</g>';
}

function vectorFile(canvas){
  return '<svg xmlns="http://www.w3.org/2000/svg" width="'+canvas.width+'" height="'+canvas.height+'" viewBox="0 0 '+canvas.width+' '+canvas.height+'" font-family="Arial, sans-serif">'+vectorMarkup(canvas)+'</svg>';
}

function figureContext(canvas){
  const ctx=canvas.getContext('2d');
  const scene={nodes:[],adjustedLabels:0};
  vectorScenes.set(canvas,scene);
  const stack=[],gradients=new WeakMap();
  const nextId=()=> 'plot'+(++vectorSceneId);
  let transform='',clip='',path='',dashes='';
  const attrs=fill=>{
    const paint=fill?ctx.fillStyle:ctx.strokeStyle;
    const color=gradients.get(paint)||paint;
    const opacity=ctx.globalAlpha===1?'':' opacity="'+coord(ctx.globalAlpha)+'"';
    const mask=clip?' clip-path="url(#'+clip+')"':'';
    const coordinates=transform?' transform="'+transform+'"':'';
    const dash=dashes?' stroke-dasharray="'+dashes+'"':'';
    return mask+coordinates+opacity+(fill?' fill="'+color+'"':' fill="none" stroke="'+color+'" stroke-width="'+coord(ctx.lineWidth)+'" stroke-linejoin="'+ctx.lineJoin+'" stroke-linecap="'+ctx.lineCap+'"'+dash);
  };
  function rect(x,y,w,h,fill){
    if(w&&h)scene.nodes.push('<rect x="'+coord(Math.min(x,x+w))+'" y="'+coord(Math.min(y,y+h))+'" width="'+coord(Math.abs(w))+'" height="'+coord(Math.abs(h))+'"'+attrs(fill)+'/>' );
  }
  function textNode(args,fill){
    const value=reportText(String(args[0]));
    args[0]=value;
    if(!value)return;
    const fontSize=Number(/([\d.]+)px/.exec(ctx.font)?.[1])||10;
    const anchor=({right:'end',end:'end',center:'middle'})[ctx.textAlign]||'start';
    const natural=ctx.measureText(value).width;
    let width=Math.min(natural,args[3]??Infinity);
    if(!transform){
      const fraction=anchor==='middle'?.5:anchor==='end'?1:0;
      const room=canvas.width-36;
      width=Math.min(room,width);
      const x=Math.max(18+width*fraction,Math.min(canvas.width-18-width*(1-fraction),args[1]));
      const y=Math.max(16+fontSize,Math.min(canvas.height-16-fontSize*.25,args[2]));
      if(x!==args[1]||y!==args[2]||width<natural&&args[3]===undefined)scene.adjustedLabels++;
      args[1]=x;args[2]=y;
      if(width<natural)args[3]=width;
    }
    const length=width>0?' textLength="'+coord(width)+'" lengthAdjust="spacingAndGlyphs"':'';
    const weight=/bold|[6-9]00/.test(ctx.font)?'bold':'normal';
    scene.nodes.push('<text x="'+coord(args[1])+'" y="'+coord(args[2])+'" font-size="'+fontSize+'" font-weight="'+weight+'" text-anchor="'+anchor+'"'+length+attrs(fill)+'>'+xml(value)+'</text>');
  }
  const track={
    save(){stack.push({transform,clip,dashes});},
    restore(){if(stack.length)({transform,clip,dashes}=stack.pop());},
    setTransform(a,b,c,d,e,f){transform=a===1&&b===0&&c===0&&d===1&&e===0&&f===0?'':'matrix('+[a,b,c,d,e,f].join(' ')+')';},
    translate(x,y){transform+=' translate('+coord(x)+' '+coord(y)+')';},
    rotate(a){transform+=' rotate('+coord(a*180/Math.PI)+')';},
    setLineDash(array){dashes=array.join(' ');},
    beginPath(){path='';},
    moveTo(x,y){path+='M'+coord(x)+' '+coord(y);},
    lineTo(x,y){path+=(path?'L':'M')+coord(x)+' '+coord(y);},
    bezierCurveTo(...v){path+='C'+v.map(coord).join(' ');},
    closePath(){path+='Z';},
    rect(x,y,w,h){path+='M'+[x,y].map(coord).join(' ')+'h'+coord(w)+'v'+coord(h)+'h'+coord(-w)+'Z';},
    roundRect(x,y,w,h,r){
      path+='M'+coord(x+r)+' '+coord(y)+'h'+coord(w-2*r)+'q'+[r,0,r,r].join(' ')+'v'+coord(h-2*r)+'q'+[0,r,-r,r].join(' ')+'h'+coord(2*r-w)+'q'+[-r,0,-r,-r].join(' ')+'v'+coord(2*r-h)+'q'+[0,-r,r,-r].join(' ')+'Z';
    },
    arc(x,y,r,start,end,ccw=false){
      const circle=Math.abs(end-start)>=Math.PI*2-1e-8;
      const x0=coord(x+r*Math.cos(start)),y0=coord(y+r*Math.sin(start));
      const sweep=ccw?0:1;
      const arc='A'+coord(r)+' '+coord(r)+' 0 ';
      path+=(path?'L':'M')+x0+' '+y0;
      if(circle)path+=arc+'1 '+sweep+' '+coord(2*x-x0)+' '+coord(2*y-y0)+arc+'1 '+sweep+' '+x0+' '+y0;
      else path+=arc+Number(Math.abs(end-start)>Math.PI)+' '+sweep+' '+coord(x+r*Math.cos(end))+' '+coord(y+r*Math.sin(end));
    },
    fillRect(x,y,w,h){rect(x,y,w,h,true);},
    strokeRect(x,y,w,h){rect(x,y,w,h,false);},
    fill(){if(path)scene.nodes.push('<path d="'+path+'"'+attrs(true)+'/>' );},
    stroke(){if(path)scene.nodes.push('<path d="'+path+'"'+attrs(false)+'/>' );},
    clip(){
      clip=nextId();
      scene.nodes.push('<defs><clipPath id="'+clip+'"><path d="'+path+'"/></clipPath></defs>');
    }
  };
  const handlers=new Map();
  return new Proxy(ctx,{
    get(target,key){
      if(handlers.has(key))return handlers.get(key);
      const value=target[key];
      if(typeof value!=='function')return value;
      const handler=(...args)=>{
        if(key==='fillText'||key==='strokeText')textNode(args,key==='fillText');
        else if(Object.hasOwn(track,key))track[key](...args);
        const result=value.apply(target,args);
        if(key==='createLinearGradient'){
          const id=nextId(),stops=[],slot=scene.nodes.length;
          scene.nodes.push('');
          gradients.set(result,'url(#'+id+')');
          const add=result.addColorStop.bind(result);
          result.addColorStop=(pos,color)=>{
            add(pos,color);
            stops.push('<stop offset="'+pos+'" stop-color="'+xml(color)+'"/>');
            scene.nodes[slot]='<defs><linearGradient gradientUnits="userSpaceOnUse" id="'+id+'" '+['x1','y1','x2','y2'].map((k,i)=>k+'="'+coord(args[i])+'"').join(' ')+'>'+stops.join('')+'</linearGradient></defs>';
          };
        }
        return result;
      };
      handlers.set(key,handler);
      return handler;
    },
    set(target,key,value){target[key]=value;return true;}
  });
}
