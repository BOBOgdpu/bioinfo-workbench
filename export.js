'use strict';

function clearDownload(panel) {
  if (panel.dataset.fileUrl) URL.revokeObjectURL(panel.dataset.fileUrl);
  delete panel.dataset.fileUrl;
  panel.replaceChildren();
  panel.dataset.generation = String(Number(panel.dataset.generation || 0) + 1);
  return panel.dataset.generation;
}

function downloadLink(file) {
  const link = document.createElement('a');
  link.href = URL.createObjectURL(file);
  link.download = file.name;
  return link;
}

function showDownload(panel, file, translate=(zh,en)=>zh) {
  if (panel) clearDownload(panel);
  const link=downloadLink(file);
  if(panel&&window.self!==window.top){
    panel.dataset.fileUrl=link.href;
    link.textContent=translate('保存 '+file.name,'Save '+file.name);
    const fallback=document.createElement('button');
    fallback.type='button';
    fallback.className='secondary';
    fallback.textContent=translate('预览中无法保存？','Blocked in preview?');
    fallback.onclick=()=>{
      const nonce=crypto.randomUUID();
      const page=new URL('download.html',location.href);
      page.hash=nonce+(document.documentElement.lang==='en'?'-en':'');
      const target=window.open(page.href,'_blank');
      if(!target){
        feedback.textContent=translate('请允许此站点打开下载页。','Allow this site to open the download page.');
        return;
      }
      const receive=event=>{
        if(event.origin!==location.origin||event.source!==target||event.data?.ready!==page.hash)return;
        window.removeEventListener('message',receive);
        target.postMessage({token:page.hash,file},location.origin);
      };
      window.addEventListener('message',receive);
      setTimeout(()=>window.removeEventListener('message',receive),30000);
    };
    const feedback=document.createElement('span');
    panel.append(translate('文件已生成。若预览拦截下载，可使用备用保存。','File ready. Use the fallback if the preview blocks downloads.'),' ',link,' ',fallback,' ',feedback);
    link.click();
    return;
  }
  const url=link.href;
  link.hidden=true;
  document.body.append(link);
  link.click();
  link.remove();
  setTimeout(()=>URL.revokeObjectURL(url),60000);
  if(panel)panel.textContent=translate('已请求下载 '+file.name,'Download requested: '+file.name);
}

function tiff(canvas) {
  const {width: w, height: h} = canvas;
  const rgba = canvas.getContext('2d').getImageData(0, 0, w, h).data;
  const tags = [[256,4,1,w],[257,4,1,h],[258,3,3,0],[259,3,1,1],[262,3,1,2],[273,4,1,0],[277,3,1,3],[278,4,1,h],[279,4,1,w*h*3],[282,5,1,0],[283,5,1,0],[284,3,1,1],[296,3,1,2]];
  const end = 8 + 2 + tags.length * 12 + 4;
  const start = end + 22;
  const output = new ArrayBuffer(start + w*h*3);
  const v = new DataView(output);
  const short = (i,x) => v.setUint16(i,x,true), long = (i,x) => v.setUint32(i,x,true);
  short(0,0x4949); short(2,42); long(4,8); short(8,tags.length);
  const offsets = {258:end,273:start,282:end+6,283:end+14};
  tags.forEach(([tag,type,count,value],i) => {
    const p = 10 + i*12;
    short(p,tag); short(p+2,type); long(p+4,count); long(p+8,offsets[tag] ?? value);
  });
  [0,2,4].forEach(i => short(end+i,8));
  [6,14].forEach(i => {long(end+i,300);long(end+i+4,1);});
  const pixels = new Uint8Array(output,start);
  for (let i=0,k=0; i<rgba.length; i+=4) {pixels[k++]=rgba[i];pixels[k++]=rgba[i+1];pixels[k++]=rgba[i+2];}
  return output;
}
function pdf(canvas) {
  const jpeg = Uint8Array.from(atob(canvas.toDataURL('image/jpeg',.98).split(',')[1]), c => c.charCodeAt(0));
  const parts = [], offsets = [], encoder = new TextEncoder();
  let length = 0;
  const add = value => {const bytes = typeof value === 'string' ? encoder.encode(value) : value;parts.push(bytes);length += bytes.length;};
  const obj = (id, value, stream) => {
    offsets[id] = length; add(id+' 0 obj\n'+value);
    if (stream) {add('\nstream\n');add(stream);add('\nendstream');}
    add('\nendobj\n');
  };
  const w = canvas.width, h = canvas.height;
  const pageHeight = Number((576*h/w).toFixed(2));
  const paint = encoder.encode(`q 576 0 0 ${pageHeight} 0 0 cm /Figure Do Q`);
  add('%PDF-1.4\n');
  obj(1,'<< /Type /Catalog /Pages 2 0 R >>');
  obj(2,'<< /Type /Pages /Kids [3 0 R] /Count 1 >>');
  obj(3,`<< /Type /Page /Parent 2 0 R /MediaBox [0 0 576 ${pageHeight}] /Resources << /XObject << /Figure 4 0 R >> >> /Contents 5 0 R >>`);
  obj(4,`<< /Type /XObject /Subtype /Image /Width ${w} /Height ${h} /ColorSpace /DeviceRGB /BitsPerComponent 8 /Filter /DCTDecode /Length ${jpeg.length} >>`,jpeg);
  obj(5,`<< /Length ${paint.length} >>`,paint);
  const xref = length;
  add('xref\n0 6\n0000000000 65535 f \n');
  for(let i=1;i<=5;i++) add(String(offsets[i]).padStart(10,'0')+' 00000 n \n');
  add('trailer\n<< /Size 6 /Root 1 0 R >>\nstartxref\n'+xref+'\n%%EOF\n');
  return new Blob(parts,{type:'application/pdf'});
}
async function figureFile(canvas, type) {
  const filename = canvas.id + '.' + type;
  if (type === 'tiff') return new File([tiff(canvas)],filename,{type:'image/tiff'});
  if (type === 'pdf') return new File([pdf(canvas)],filename,{type:'application/pdf'});
  const png = await new Promise(resolve => canvas.toBlob(resolve,'image/png'));
  if (!png) throw Error('PNG encoding failed');
  return new File([png],filename,{type:'image/png'});
}

const xml = value => String(value).replace(/[\x00-\x08\x0B\x0C\x0E-\x1F]/g,'').replace(/[<>&"']/g,c=>({'<':'&lt;','>':'&gt;','&':'&amp;','"':'&quot;',"'":'&apos;'}[c]));
function figurePanelLetter(index){
  let name='';
  for(let n=index+1;n>0;n=Math.floor((n-1)/26))name=String.fromCharCode(65+(n-1)%26)+name;
  return name;
}
function composeFigurePage(panels,offset=0){
  const canvas=document.createElement('canvas'),tile=1240,pad=30,gap=20,heading=58;
  const cols=panels.length>1?2:1,rows=Math.ceil(panels.length/cols);
  canvas.width=2*pad+cols*tile+(cols-1)*gap;
  canvas.height=2*pad+rows*(tile+heading)+(rows-1)*gap;
  const ctx=canvas.getContext('2d');
  ctx.fillStyle='#fff';ctx.fillRect(0,0,canvas.width,canvas.height);
  panels.forEach(({canvas:panel},i)=>{
    const x=pad+i%cols*(tile+gap),y=pad+Math.floor(i/cols)*(tile+heading+gap);
    const scale=Math.min(tile/panel.width,tile/panel.height),w=panel.width*scale,h=panel.height*scale;
    ctx.fillStyle='#16283e';ctx.font='bold 54px Arial';ctx.fillText(figurePanelLetter(offset+i),x+12,y+49);
    ctx.drawImage(panel,x+(tile-w)/2,y+heading,w,h);
  });
  return canvas;
}
async function docx(sections, figures) {
  const zip = new JSZip();
  const ns = 'http://schemas.openxmlformats.org';
  const relationship = ns+'/package/2006/relationships';
  const type = ns+'/officeDocument/2006/relationships';
  const part = (id,name,target) => `<Relationship Id="${id}" Type="${type}/${name}" Target="${target}"/>`;
  const rels = contents => `<Relationships xmlns="${relationship}">${contents}</Relationships>`;
  zip.file('[Content_Types].xml',`<Types xmlns="${ns}/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/><Default Extension="png" ContentType="image/png"/><Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/><Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/></Types>`);
  zip.file('_rels/.rels',rels(part('rId1','officeDocument','word/document.xml')));
  const wordNS=ns+'/wordprocessingml/2006/main';
  const style=(id,name,properties,runs='')=>`<w:style w:type="paragraph" w:styleId="${id}"${id==='Normal'?' w:default="1"':''}><w:name w:val="${name}"/>${id==='Normal'?'':'<w:basedOn w:val="Normal"/><w:next w:val="Normal"/>'}<w:pPr>${properties}</w:pPr><w:rPr>${runs}</w:rPr></w:style>`;
  zip.file('word/styles.xml',`<w:styles xmlns:w="${wordNS}"><w:docDefaults><w:rPrDefault><w:rPr><w:rFonts w:ascii="Arial" w:hAnsi="Arial" w:eastAsia="Arial" w:cs="Arial"/><w:sz w:val="22"/><w:szCs w:val="22"/><w:lang w:val="en-US"/></w:rPr></w:rPrDefault></w:docDefaults>${style('Normal','Normal','<w:spacing w:after="120" w:line="360" w:lineRule="auto"/>')}${style('Title','Title','<w:keepNext/><w:spacing w:after="280"/>','<w:b/><w:sz w:val="36"/>')}${style('Heading1','heading 1','<w:keepNext/><w:spacing w:before="240" w:after="120"/><w:outlineLvl w:val="0"/>','<w:b/><w:sz w:val="26"/>')}${style('Heading2','heading 2','<w:keepNext/><w:spacing w:before="180" w:after="80"/><w:outlineLvl w:val="1"/>','<w:b/><w:sz w:val="22"/>')}${style('Reference','Reference','<w:ind w:left="360" w:hanging="360"/><w:spacing w:after="100"/>')}${style('Caption','Caption','<w:spacing w:before="120" w:after="160"/>','<w:sz w:val="20"/>')}</w:styles>`);
  const paragraph=(value,styleId='Normal')=>`<w:p><w:pPr><w:pStyle w:val="${styleId}"/></w:pPr><w:r><w:t xml:space="preserve">${xml(value)}</w:t></w:r></w:p>`;
  let body=sections.map(([title,...lines],i)=>paragraph(title,i===0?'Title':'Heading1')+
    lines.map(line=>line?.heading?paragraph(line.heading,'Heading2'):paragraph(line,title==='References'?'Reference':title==='Figure Legends'?'Caption':'Normal')).join('')).join('');
  let imageRels=part('rStyles','styles','styles.xml');
  const pages=figures.flatMap(({panels},i)=>panels.length===1?[{canvas:panels[0].canvas,label:'Figure '+(i+1)}]:
    Array.from({length:Math.ceil(panels.length/4)},(_,page)=>({
      canvas:composeFigurePage(panels.slice(page*4,page*4+4),page*4),
      label:'Figure '+(i+1)+(page?' (continued)':'')
    })));
  for (const [i, {canvas,label}] of pages.entries()) {
    const id = i+1, name = 'figure'+id+'.png', cx=5486400,cy=Math.round(cx*canvas.height/canvas.width);
    zip.file('word/media/'+name,canvas.toDataURL('image/png').split(',')[1],{base64:true});
    imageRels += part('rImage'+id,'image','media/'+name);
    body += paragraph(label,'Heading1')+`<w:p><w:pPr><w:jc w:val="center"/></w:pPr><w:r><w:drawing><wp:inline><wp:extent cx="${cx}" cy="${cy}"/><wp:docPr id="${id}" name="${xml(label)}"/><a:graphic><a:graphicData uri="${ns}/drawingml/2006/picture"><pic:pic><pic:nvPicPr><pic:cNvPr id="${id}" name="${name}"/><pic:cNvPicPr/></pic:nvPicPr><pic:blipFill><a:blip r:embed="rImage${id}"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill><pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="${cx}" cy="${cy}"/></a:xfrm><a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr></pic:pic></a:graphicData></a:graphic></wp:inline></w:drawing></w:r></w:p>`;
  }
  zip.file('word/_rels/document.xml.rels',rels(imageRels));
  zip.file('word/document.xml',`<w:document xmlns:w="${ns}/wordprocessingml/2006/main" xmlns:r="${type}" xmlns:a="${ns}/drawingml/2006/main" xmlns:pic="${ns}/drawingml/2006/picture" xmlns:wp="${ns}/drawingml/2006/wordprocessingDrawing"><w:body>${body}<w:sectPr><w:pgSz w:w="12240" w:h="15840"/><w:pgMar w:top="1440" w:bottom="1440" w:left="1440" w:right="1440"/></w:sectPr></w:body></w:document>`);
  return zip.generateAsync({type:'blob',mimeType:'application/vnd.openxmlformats-officedocument.wordprocessingml.document',compression:'DEFLATE'});
}
if (typeof module !== 'undefined') module.exports = {tiff,pdf,docx};
