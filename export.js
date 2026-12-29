'use strict';

function clearDownload(panel) {
  if (panel.dataset.fileUrl) URL.revokeObjectURL(panel.dataset.fileUrl);
  delete panel.dataset.fileUrl;
  panel.replaceChildren();
  panel.dataset.generation = String(Number(panel.dataset.generation || 0) + 1);
  return panel.dataset.generation;
}

function chineseWordName(name){
  return name.replace(/\.docx$/i,'-zh.docx');
}

function showManuscriptDownloads(panel,drafts,name){
  showDownload($(panel),new File([drafts.en],name,{type:drafts.en.type}),lng,
    {manual:true,label:lng('下载英文 Word','English Word')});
  showDownload($(panel+'Zh'),new File([drafts.zh],chineseWordName(name),{type:drafts.zh.type}),lng,
    {manual:true,label:lng('下载中文 Word','Chinese Word')});
}

function downloadLink(file) {
  const link = document.createElement('a');
  link.href = URL.createObjectURL(file);
  link.download = file.name;
  return link;
}

function showDownload(panel, file, translate=(zh,en)=>zh, {manual=false,label}={}) {
  if (panel) clearDownload(panel);
  const link=downloadLink(file);
  if(panel&&(manual||window.self!==window.top)){
    panel.dataset.fileUrl=link.href;
    link.textContent=label||translate('保存 '+file.name,'Save '+file.name);
    if(manual)link.className='empty-action';
    const fallback=document.createElement('button');
    fallback.type='button';
    fallback.className='secondary';
    fallback.textContent=manual?translate('打开备用下载页','Open alternate download page'):translate('预览中无法保存？','Blocked in preview?');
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
    feedback.setAttribute('role','status');
    if(manual)link.addEventListener('click',()=>{
      feedback.textContent=translate('已请求下载。若浏览器未开始保存，请使用备用下载页。','Download requested. If it does not start, use the alternate download page.');
    });
    const filename=document.createElement('span');
    filename.className='download-name';
    filename.textContent=file.name;
    if(manual)panel.append(filename);
    panel.append(link,fallback,feedback);
    if(!manual)link.click();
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

// Keep the synchronous TIFF writer usable without browser streams. For the
// gallery, compress each RGB strip as soon as it is drawn, before retaining it.
function tiff(canvas,compress=false) {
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
  if(!compress||typeof CompressionStream!=='function')return output;
  async function encodeStrip(){
    const stream=new Blob([pixels]).stream().pipeThrough(new CompressionStream('deflate'));
    const strip=await new Response(stream).arrayBuffer();
    if(strip.byteLength>=pixels.length)return output;
    const header=output.slice(0,start);
    const fields=new DataView(header);
    const offset=id=>10+12*tags.findIndex(([tag])=>tag===id)+8;
    fields.setUint16(offset(259),8,true); // TIFF Adobe Deflate
    fields.setUint32(offset(279),strip.byteLength,true);
    return new Blob([header,strip],{type:'image/tiff'});
  }
  return encodeStrip().catch(()=>output);
}
async function pdf(canvas) {
  // Avoid JPEG chroma subsampling across narrow, adjacent heatmap columns.
  const rgba=canvas.getContext('2d').getImageData(0,0,canvas.width,canvas.height).data;
  let pixels=new Uint8Array(canvas.width*canvas.height*3);
  for(let i=0,k=0;i<rgba.length;i+=4){
    const alpha=rgba[i+3]/255;
    for(let j=0;j<3;j++)pixels[k++]=Math.round(255+(rgba[i+j]-255)*alpha);
  }
  let filter='';
  if(typeof CompressionStream==='function'){
    const stream=new Blob([pixels]).stream().pipeThrough(new CompressionStream('deflate'));
    pixels=new Uint8Array(await new Response(stream).arrayBuffer());
    filter='/Filter /FlateDecode';
  }
  const parts = [], offsets = [], encoder = new TextEncoder();
  let length = 0;
  const add = value => {const bytes = typeof value === 'string' ? encoder.encode(value) : value;parts.push(bytes);length += bytes.length;};
  const obj = (id, value, stream) => {
    offsets[id] = length; add(id+' 0 obj\n'+value);
    if (stream) {add('\nstream\n');add(stream);add('\nendstream');}
    add('\nendobj\n');
  };
  const w = canvas.width, h = canvas.height;
  const pageWidth = w*72/300, pageHeight = h*72/300;
  const paint = encoder.encode(`q ${pageWidth} 0 0 ${pageHeight} 0 0 cm /Figure Do Q`);
  add('%PDF-1.4\n');
  obj(1,'<< /Type /Catalog /Pages 2 0 R >>');
  obj(2,'<< /Type /Pages /Kids [3 0 R] /Count 1 >>');
  obj(3,`<< /Type /Page /Parent 2 0 R /MediaBox [0 0 ${pageWidth} ${pageHeight}] /Resources << /XObject << /Figure 4 0 R >> >> /Contents 5 0 R >>`);
  obj(4,`<< /Type /XObject /Subtype /Image /Width ${w} /Height ${h} /ColorSpace /DeviceRGB /BitsPerComponent 8 ${filter} /Length ${pixels.length} >>`,pixels);
  obj(5,`<< /Length ${paint.length} >>`,paint);
  const xref = length;
  add('xref\n0 6\n0000000000 65535 f \n');
  for(let i=1;i<=5;i++) add(String(offsets[i]).padStart(10,'0')+' 00000 n \n');
  add('trailer\n<< /Size 6 /Root 1 0 R >>\nstartxref\n'+xref+'\n%%EOF\n');
  return new Blob(parts,{type:'application/pdf'});
}
async function figureFile(canvas, type) {
  const name=canvas.dataset.exportName||canvas.id;
  const filename=/^(mr|coloc)[A-Z]/.test(name)?name+'.'+type:datasetFilename(name+'.'+type);
  if (type === 'svg') return new File([vectorFile(canvas)],filename,{type:'image/svg+xml'});
  if (type === 'tiff') return new File([await tiff(canvas,true)],filename,{type:'image/tiff'});
  if (type === 'pdf') return new File([await pdf(canvas)],filename,{type:'application/pdf'});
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
// Use identical page boundaries for captions, embedded images and the export index.
function figurePages(figures){
  return figures.flatMap(({panels,number},i)=>{
    const pages=[];
    let offset=0;
    while(offset<panels.length){
      // The dense LM22 panel needs a full-width sheet at print size.
      const fullWidth=panels.slice(offset,offset+4).findIndex(({canvas})=>
        canvas.id==='lm22All'||canvas.dataset.figureKey==='protocol-immune-all-boxes');
      const count=fullWidth<0?4:Math.max(1,fullWidth);
      const page=panels.slice(offset,offset+count);
      pages.push({panels:page,offset,label:'Figure '+(number??i+1)+(offset?' (continued)':'')});
      offset+=page.length;
    }
    return pages;
  });
}
// Every page is flattened as one image. Fit each source inside its own
// rectangle, including a white margin for labels, even on single-panel pages.
function composeFigurePage(panels,offset=0){
  const single=panels.length===1;
  const labeled=!single||offset>0;
  const canvas=document.createElement('canvas'),tile=1440,pad=84,gap=64,heading=labeled?68:0;
  const cols=single?1:2,rows=Math.ceil(panels.length/cols);
  const cellWidth=single?panels[0].canvas.width:tile;
  const cellHeight=single?panels[0].canvas.height:tile;
  canvas.width=2*pad+cols*cellWidth+(cols-1)*gap;
  // The unpaired last panel of a triptych gets the full row. Preserve each aspect ratio.
  const largeLast=panels.length===3;
  const lastHeight=largeLast?Math.round(tile*1.55):cellHeight;
  canvas.height=2*pad+rows*(cellHeight+heading)+(rows-1)*gap+lastHeight-cellHeight;
  const ctx=canvas.getContext('2d');
  ctx.fillStyle='#fff';ctx.fillRect(0,0,canvas.width,canvas.height);
  const scene={nodes:['<rect width="100%" height="100%" fill="white"/>'],adjustedLabels:0};
  vectorScenes.set(canvas,scene);
  const boxes=[];
  panels.forEach(({canvas:panel},i)=>{
    const wide=largeLast&&i===2;
    const slotWidth=wide?canvas.width-2*pad:cellWidth,slotHeight=wide?lastHeight:cellHeight;
    const x=pad+(i%cols)*(cellWidth+gap),y=pad+Math.floor(i/cols)*(cellHeight+heading+gap);
    const scale=Math.min(slotWidth/panel.width,slotHeight/panel.height);
    const w=panel.width*scale,h=panel.height*scale;
    const tx=x+(slotWidth-w)/2,ty=y+heading+(slotHeight-h)/2;
    if(!(w>0&&h>0&&tx>=pad-.1&&ty>=pad-.1&&tx+w<=canvas.width-pad+.1&&ty+h<=canvas.height-pad+.1))
      throw Error('A panel exceeds the manuscript image area.');
    if(boxes.some(b=>tx<b.right&&tx+w>b.left&&ty<b.bottom&&ty+h>b.top))
      throw Error('Overlapping figure panels.');
    boxes.push({left:tx,top:ty,right:tx+w,bottom:ty+h});
    if(labeled){
      const letter=figurePanelLetter(offset+i);
      ctx.fillStyle='#16283e';ctx.font='bold 54px Arial';ctx.fillText(letter,tx+12,y+49);
      scene.nodes.push('<text x="'+(tx+12)+'" y="'+(y+49)+'" font-size="54" font-weight="bold" fill="#16283e">'+letter+'</text>');
    }
    ctx.drawImage(panel,0,0,panel.width,panel.height,tx,ty,w,h);
    if(vectorScenes.has(panel)){
      scene.nodes.push('<g transform="translate('+tx+' '+ty+') scale('+scale+')">'+vectorMarkup(panel)+'</g>');
      scene.adjustedLabels+=vectorScenes.get(panel).adjustedLabels;
    }
  });
  return {canvas,tiles:panels.length,gutter:pad};
}

function wordRaster(page,label){
  // Bound the long edge to avoid graphics tiling in embedded document viewers.
  const raster=document.createElement('canvas');
  const scale=Math.min(1,1728/Math.max(page.width,page.height));
  raster.width=Math.round(page.width*scale);
  raster.height=Math.round(page.height*scale);
  const ctx=raster.getContext('2d');
  ctx.imageSmoothingEnabled=true;
  ctx.imageSmoothingQuality='high';
  ctx.fillStyle='#fff';
  ctx.fillRect(0,0,raster.width,raster.height);
  ctx.drawImage(page,0,0,page.width,page.height,0,0,raster.width,raster.height);
  const w=raster.width,h=raster.height;
  const borders=[[0,0,w,4],[0,h-4,w,4],[0,0,4,h],[w-4,0,4,h]];
  if(borders.some(rect=>ctx.getImageData(...rect).data.some(channel=>channel<248)))
    throw Error('Insufficient outer margin on '+label);
  return raster;
}

// The figure section has half-inch margins on a letter page. Reserve room
// for the longer of the two editable captions before sizing the artwork.
function plateHeight(plate){
  const ctx=document.createElement('canvas').getContext('2d');
  ctx.font='10px Arial, sans-serif';
  const lines=Object.values(plate).map(({caption})=>{
    let rows=1,width=0;
    for(const word of caption.match(/[\x21-\x7e]+\s*|./gu)||[]){
      const advance=ctx.measureText(word).width;
      if(width+advance>480){rows++;width=0;}
      width+=advance;
    }
    return rows;
  });
  return (720-75-14*Math.max(...lines))*12700;
}

// Rasterize each page once. The two manuscripts share the same ordered images,
// dimensions and relationships, even when the user has edited a figure.
async function docx(sections,figures,pageExport,chineseSections,study) {
  const images=[];
  const pages=figurePages(figures);
  for (const [i, {panels,offset,label}] of pages.entries()) {
    const plate=panels.length===1&&panels[0].plate;
    const {canvas,tiles,gutter}=plate?panels[0]:composeFigurePage(panels,offset);
    const raster=wordRaster(canvas,label);
    // Twips to EMUs. Reserve space for the heading, gutters and inline baseline.
    const pageWidth=plate?528*12700:(12240-2*1440-240)*635;
    const pageHeight=plate?plateHeight(plate):(15840-2*1440-1800)*635;
    const scale=Math.min(pageWidth/raster.width,pageHeight/raster.height);
    const cx=Math.floor(scale*raster.width),cy=Math.floor(scale*raster.height);
    if(!(cx>0&&cy>0&&cx<=pageWidth&&cy<=pageHeight))throw Error('Invalid page size for '+label);
    if(pageExport)pageExport(canvas,label,i,{members:panels.map(p=>p.canvas),offset,cx,cy,pageWidth,pageHeight,tiles,gutter,edges:'clear',embeddedWidth:raster.width,embeddedHeight:raster.height});
    images.push({label,cx,cy,plate,png:raster.toDataURL('image/png').split(',')[1]});
    raster.width=0;
    if(!pageExport&&!plate)canvas.width=0;
  }
  const english=englishParagraphs(sections);
  const en=await wordFile(study?prepareArticle(english,study,false):english,images);
  if(!chineseSections)return en;
  const zh=await wordFile(study?prepareArticle(chineseSections,study,true):chineseSections,images,true);
  return {en,zh};
}

// Native Word tables retain editable cell text, keep each test family on
// one row, and repeat the column headings when a page break is required.
function testFamilyTable(table){
  const widths=[3090,1830,1500,2940];
  const grid=widths.map(width=>'<w:gridCol w:w="'+width+'"/>').join('');
  const body=table.map((row,i)=>{
    const cells=row.map((text,j)=>{
      const fill=i===0?'DDE9EF':i%2?'FFFFFF':'F3F6F8';
      const cell='<w:tcPr><w:tcW w:w="'+widths[j]+'" w:type="dxa"/><w:shd w:fill="'+fill+'"/></w:tcPr>';
      const layout='<w:pPr>'+(i<table.length-1||i===0?'<w:keepNext/>':'')+'<w:snapToGrid w:val="0"/><w:spacing w:before="40" w:after="40" w:line="228" w:lineRule="auto"/></w:pPr>';
      const font='<w:rPr>'+(i?'':'<w:b/>')+'<w:sz w:val="18"/></w:rPr>';
      return '<w:tc>'+cell+'<w:p>'+layout+'<w:r>'+font+'<w:t>'+xml(text)+'</w:t></w:r></w:p></w:tc>';
    });
    return '<w:tr><w:trPr><w:cantSplit/>'+(i?'':'<w:tblHeader/>')+'</w:trPr>'+cells.join('')+'</w:tr>';
  });
  const properties='<w:tblPr><w:tblW w:w="9360" w:type="dxa"/><w:tblLayout w:type="fixed"/></w:tblPr>';
  return '<w:tbl>'+properties+'<w:tblGrid>'+grid+'</w:tblGrid>'+body.join('')+'</w:tbl>';
}

async function wordFile(sections,images,chinese=false) {
  const zip = new JSZip();
  const ns = 'http://schemas.openxmlformats.org';
  const relationship = ns+'/package/2006/relationships';
  const type = ns+'/officeDocument/2006/relationships';
  const part = (id,name,target) => `<Relationship Id="${id}" Type="${type}/${name}" Target="${target}"/>`;
  const rels = contents => `<Relationships xmlns="${relationship}">${contents}</Relationships>`;
  zip.file('[Content_Types].xml',`<Types xmlns="${ns}/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/><Default Extension="png" ContentType="image/png"/><Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/><Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/><Override PartName="/word/footer.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.footer+xml"/></Types>`);
  zip.file('_rels/.rels',rels(part('rId1','officeDocument','word/document.xml')));
  const wordNS=ns+'/wordprocessingml/2006/main';
  zip.file('word/footer.xml',`<w:ftr xmlns:w="${wordNS}"><w:p>
    <w:pPr><w:spacing w:before="0" w:after="0" w:line="240" w:lineRule="auto"/><w:jc w:val="center"/></w:pPr>
    <w:r><w:fldChar w:fldCharType="begin"/></w:r><w:r><w:instrText xml:space="preserve"> PAGE </w:instrText></w:r>
    <w:r><w:fldChar w:fldCharType="separate"/></w:r><w:r><w:t>1</w:t></w:r>
    <w:r><w:fldChar w:fldCharType="end"/></w:r>
  </w:p></w:ftr>`);
  const style=(id,name,properties,runs='')=>`<w:style w:type="paragraph" w:styleId="${id}"${id==='Normal'?' w:default="1"':''}><w:name w:val="${name}"/>${id==='Normal'?'':'<w:basedOn w:val="Normal"/><w:next w:val="Normal"/>'}<w:pPr>${properties}</w:pPr><w:rPr>${runs}</w:rPr></w:style>`;
  zip.file('word/styles.xml',`<w:styles xmlns:w="${wordNS}"><w:docDefaults><w:rPrDefault><w:rPr><w:rFonts w:ascii="Arial" w:hAnsi="Arial" w:eastAsia="SimSun" w:cs="Arial"/><w:sz w:val="22"/><w:szCs w:val="22"/><w:lang w:val="en-US" w:eastAsia="zh-CN"/></w:rPr></w:rPrDefault></w:docDefaults>${style('Normal','Normal','<w:widowControl/><w:spacing w:after="120" w:line="300" w:lineRule="auto"/>')}${style('Title','Title','<w:keepNext/><w:spacing w:after="280"/>','<w:b/><w:sz w:val="36"/>')}${style('Heading1','heading 1','<w:keepNext/><w:spacing w:before="240" w:after="120"/><w:outlineLvl w:val="0"/>','<w:b/><w:sz w:val="26"/>')}${style('Heading2','heading 2','<w:keepNext/><w:spacing w:before="180" w:after="80"/><w:outlineLvl w:val="1"/>','<w:b/><w:sz w:val="22"/>')}${style('Reference','Reference','<w:keepLines/><w:ind w:left="360" w:hanging="360"/><w:spacing w:after="72" w:line="260" w:lineRule="auto"/>')}${style('Caption','Caption','<w:keepLines/><w:spacing w:before="120" w:after="160"/>','<w:sz w:val="20"/>')}</w:styles>`);
  const paragraph=(value,styleId='Normal',breakBefore=false)=>`<w:p><w:pPr><w:pStyle w:val="${styleId}"/>${breakBefore?'<w:pageBreakBefore/>':''}</w:pPr><w:r><w:t xml:space="preserve">${xml(value)}</w:t></w:r></w:p>`;
  let body=sections.map(([title,...lines],i)=>paragraph(title,i===0?'Title':'Heading1')+
    lines.map(line=>line?.table?testFamilyTable(line.table):line?.heading?paragraph(line.heading,'Heading2'):paragraph(line,['References','参考文献'].includes(title)?'Reference':['Figure Legends','图注'].includes(title)?'Caption':'Normal')).join('')).join('');
  const plates=images.length>0&&images.every(image=>image.plate);
  const section=margin=>`<w:sectPr><w:footerReference w:type="default" r:id="rFooter"/><w:pgSz w:w="12240" w:h="15840"/><w:pgMar w:top="${margin}" w:bottom="${margin}" w:left="${margin}" w:right="${margin}" w:footer="${margin===720?320:720}"/></w:sectPr>`;
  if(plates){
    // End the text section on its last paragraph, avoiding an extra blank line.
    const end=body.lastIndexOf('</w:pPr>');
    body=body.slice(0,end)+section(1440)+body.slice(end);
  }
  let imageRels=part('rStyles','styles','styles.xml')+part('rFooter','footer','footer.xml');
  for(const [i,image] of images.entries()){
    const {cx,cy}=image;
    const label=chinese?chinesePageLabel(image.label):image.label;
    const id=i+1,name='figure'+id+'.png';
    zip.file('word/media/'+name,image.png,{base64:true,compression:'STORE'});
    imageRels += part('rImage'+id,'image','media/'+name);
    const legend=image.plate?.[chinese?'zh':'en'];
    if(legend){
      const title=label+(chinese?'　':'. ')+legend.title;
      const start=i===0&&plates?'':'<w:pageBreakBefore/>';
      body+=`<w:p><w:pPr><w:pStyle w:val="Heading1"/>${start}<w:spacing w:before="0" w:after="120"/><w:jc w:val="center"/></w:pPr><w:r><w:t>${xml(title)}</w:t></w:r></w:p>`;
    }else body+=paragraph(label,'Heading1',true);
    body += `<w:p><w:pPr>${legend?'<w:keepNext/>':''}<w:keepLines/><w:snapToGrid w:val="0"/><w:spacing w:before="0" w:after="0" w:line="240" w:lineRule="auto"/><w:ind w:left="0" w:right="0" w:firstLine="0"/><w:jc w:val="center"/></w:pPr><w:r><w:drawing><wp:inline distT="0" distB="0" distL="0" distR="0"><wp:extent cx="${cx}" cy="${cy}"/><wp:effectExtent l="0" t="0" r="0" b="0"/><wp:docPr id="${id}" name="${xml(label)}"/><wp:cNvGraphicFramePr><a:graphicFrameLocks noChangeAspect="1"/></wp:cNvGraphicFramePr><a:graphic><a:graphicData uri="${ns}/drawingml/2006/picture"><pic:pic><pic:nvPicPr><pic:cNvPr id="${id}" name="${name}"/><pic:cNvPicPr/></pic:nvPicPr><pic:blipFill><a:blip r:embed="rImage${id}"/><a:srcRect l="0" t="0" r="0" b="0"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill><pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="${cx}" cy="${cy}"/></a:xfrm><a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr></pic:pic></a:graphicData></a:graphic></wp:inline></w:drawing></w:r></w:p>`;
    if(legend){
      const style='<w:pPr><w:pStyle w:val="Caption"/><w:keepLines/><w:snapToGrid w:val="0"/><w:spacing w:before="100" w:after="0" w:line="240" w:lineRule="auto"/></w:pPr>';
      const runs=legend.caption.split(/(\([A-Z]\))/g).map((text,j)=>
        '<w:r>'+(j%2?'<w:rPr><w:b/></w:rPr>':'')+'<w:t xml:space="preserve">'+xml(text)+'</w:t></w:r>').join('');
      body+='<w:p>'+style+runs+'</w:p>';
    }
  }
  zip.file('word/_rels/document.xml.rels',rels(imageRels));
  zip.file('word/document.xml',`<w:document xmlns:w="${ns}/wordprocessingml/2006/main" xmlns:r="${type}" xmlns:a="${ns}/drawingml/2006/main" xmlns:pic="${ns}/drawingml/2006/picture" xmlns:wp="${ns}/drawingml/2006/wordprocessingDrawing"><w:body>${body}${section(plates?720:1440)}</w:body></w:document>`);
  return zip.generateAsync({type:'blob',mimeType:'application/vnd.openxmlformats-officedocument.wordprocessingml.document',compression:'DEFLATE'});
}
if (typeof module !== 'undefined') module.exports = {tiff,pdf,docx};
