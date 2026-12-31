'use strict';
const Paper=(()=>{
  const choices={'原始配色':'','晴海桃雾':'658DB5 ADCBE1 E8F2F7 E7A0AD F4D0BE A1C8BB',
    '青柠鸢尾':'789E91 B5CEC0 EAF1E9 9A89B5 D0C1DF DFC996',
    '雾蓝赤陶':'637F9D A4BACD E5EDF2 C88F7A E9C9BA AABCA6',
    '杏露松影':'628F87 A3C6BC E6F0E9 D8AA80 EED5B9 ADABC9',
    '莓雪浅湾':'8F799E C1AFCF F0E9F3 6BA5A9 B2D5D2 E8B7AD',
    '青瓷麦金':'6F9F9A A5C5BB D4E4D8 CDAA72 E4CDA9 D5A18E'};
  let name='原始配色',palette=[],rgb=[];
  try{const saved=localStorage.getItem('paperStyle');if(Object.hasOwn(choices,saved))name=saved}catch{}
  const host=document.getElementById('paperStyle');
  const select=document.createElement('select'),sample=document.createElement('span');
  select.setAttribute('aria-label','全稿配色');
  for(const key of Object.keys(choices))select.append(new Option(key,key));
  select.value=name;
  host.style.cssText='display:flex;align-items:center;gap:10px;flex-wrap:wrap;font-size:14px;font-weight:600;margin:12px 0';
  select.style.cssText='width:auto;min-width:120px;margin:0';
  sample.style.display='flex';
  host.append('全稿配色',select,sample);
  function refresh(){
    palette=choices[name]?choices[name].split(' ').map(s=>'#'+s):[];
    rgb=palette.map(s=>s.slice(1).match(/../g).map(v=>parseInt(v,16)));
    sample.replaceChildren(...palette.map(c=>{
      const swatch=document.createElement('span');
      swatch.title=c;
      swatch.style.cssText='width:17px;height:20px;background:'+c;
      return swatch;
    }));
  }
  refresh();
  select.onchange=()=>{
    name=select.value;
    try{localStorage.setItem('paperStyle',name)}catch{}
    refresh();window.dispatchEvent(new Event('paperchange'));
  };
  function tint(r,g,b){
    const high=Math.max(r,g,b),low=Math.min(r,g,b),delta=high-low;
    if(!palette.length||delta<18||high<88)return [r,g,b];
    const hue=(6+(r===high?(g-b)/delta:g===high?2+(b-r)/delta:4+(r-g)/delta))%6;
    const target=rgb[hue<.65||hue>5.5?3:hue<1.4?4:hue<3.2?5:hue<4.4?0:1];
    const light=(high+low)/510;
    return target.map(v=>Math.round(light>.55?v+(255-v)*(light-.55)/.45:v*(.35+light*.65/.55)));
  }
  function recolor(ctx){
    if(!palette.length)return;
    const pixels=ctx.getImageData(0,0,ctx.canvas.width,ctx.canvas.height),p=pixels.data;
    const cache=new Map();
    for(let i=0;i<p.length;i+=4){
      if(p[i]===p[i+1]&&p[i]===p[i+2])continue;
      const key=p[i]*65536+p[i+1]*256+p[i+2];
      if(!cache.has(key))cache.set(key,tint(p[i],p[i+1],p[i+2]));
      const mapped=cache.get(key);
      p[i]=mapped[0];p[i+1]=mapped[1];p[i+2]=mapped[2];
    }
    ctx.putImageData(pixels,0,0);
  }
  async function image(blob){
    if(!palette.length)return blob;
    const bitmap=await createImageBitmap(blob),canvas=document.createElement('canvas');
    canvas.width=bitmap.width;canvas.height=bitmap.height;
    const ctx=canvas.getContext('2d');
    ctx.drawImage(bitmap,0,0);bitmap.close();
    recolor(ctx);
    return new Promise(resolve=>canvas.toBlob(resolve));
  }
  function scale(v){
    const weight=Math.max(0,Math.min(1,v));
    return 'rgb('+rgb[2].map((c,i)=>Math.round(c*(1-weight)+rgb[0][i]*.64*weight)).join(',')+')';
  }
  function series(fallback){
    if(!palette.length)return fallback;
    const base=name==='青瓷麦金'?[0,3,4,5,1,2]:[0,3,5,1,4];
    return [1,.67,.46,.85].flatMap(f=>base.map(i=>'rgb('+rgb[i].map(c=>Math.round(c*f)).join(',')+')'));
  }
  return {image,recolor,scale,series,tint,get active(){return palette.length>0},get name(){return name}};
})();
