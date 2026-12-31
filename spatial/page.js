'use strict';
(() => {
  const el = id => document.getElementById(id);
  const all = selector => [...document.querySelectorAll(selector)];
  const count = n => n.toLocaleString('en-US');
  const geoURL = id => 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+encodeURIComponent(id);
  const parameters = ['minGenes','maxMito','k','domains','permutations','seed'];
  const options = () => Object.fromEntries(parameters.map(id => [id,Number(el(id).value)]));
  const controls = all('#geoLive input, #geoLive button, #plans input, #plans select, #plans button, #section, [data-gse]');
  const steps = [
    ['点位匹配与质量控制','按条形码对齐表达和坐标，检查总计数、基因数与线粒体比例。'],
    ['空间分区','对数归一化后筛选高变基因，结合 PCA 和空间近邻划分表达域。'],
    ['区域标记','比较域内外平均表达和检出率，识别各区域中相对富集的基因。'],
    ['基因空间聚集','对最多 120 个高变基因做 Moran’s I 置换检验，复核邻域大小与技术因素的影响。'],
    ['空间邻接','比较各域之间的接触边数与随机标签期望，识别相邻和分离模式。'],
    ['表达程序','检查免疫、血管、上皮、基质、细胞周期及缺氧相关基因集的空间分布。'],
    ['跨切片复核','在第二张切片中复测相同基因，独立校正并统计两次均呈显著聚集的基因。']
  ];
  let study, task, output, chartUrl;
  let plan = 'map';
  let active = 'domains';
  let page = 0;
  let runNumber = 0;
  let exporting = false;

  function status(text = '', type = '') {
    el('status').textContent = text;
    el('status').dataset.status = type;
    el('status').setAttribute('aria-busy',String(type === 'busy'));
  }

  function logError(error) {
    const network = /fetch|network|timed out|timeout/i.test(error.message);
    status(network ? '无法连接 GEO 或请求超时，请重试。三个示例可以直接查看实测结果。' : error.message, 'error');
    el('inspectGeo').hidden = !/^GSE\d+$/.test(el('geoId').value.trim().toUpperCase());
  }

  function updateButtons() {
    controls.forEach(button => button.disabled = !!task);
    el('paperStyle').querySelector('select').disabled = exporting;
    el('analyze').disabled = !!task || !study;
    document.querySelector('[data-plan=repeat]').disabled = !!task || !study || !el('second').options.length;
    el('cancel').hidden = !task;
    for(const id of ['wordZh','wordEn','archive']) el(id).disabled = !output || exporting;
  }

  function cancel() {
    ++runNumber;
    task?.terminate();
    task = null;
    updateButtons();
    status();
  }

  function worker(data, onReady) {
    cancel();
    const id = runNumber;
    status('正在连接 GEO…','busy');
    task = new Worker('spatial/worker.js?v=1.0.0');
    updateButtons();
    function finish(error) {
      task.terminate();
      task = null;
      updateButtons();
      if (error) logError(error);
      else status();
    }
    task.onerror = event => {
      if(id === runNumber) finish(Error('后台计算中断。请刷新后重试，或改选较小切片。'));
      event.preventDefault();
    };
    task.onmessage = ({data}) => {
      if(id !== runNumber) return;
      if(data.message) {
        status(data.message,'busy');
        el('pendingText').textContent = data.message;
        return;
      }
      finish(data.error ? Error(data.error) : null);
      if(!data.error) {
        try { onReady(data.value); } catch(error) { logError(error); }
      } else {
        el('pendingText').textContent = el('status').textContent;
      }
    };
    task.postMessage(data);
  }

  function resetResult() {
    if(chartUrl) URL.revokeObjectURL(chartUrl);
    chartUrl = null;
    output = null;
    exporting = false;
    el('results').hidden = true;
    el('pending').hidden = false;
    el('lightbox').close();
    el('downloadInfo').textContent = '分析完成后，可下载双语初稿、全部组图和统计表。';
    el('saveStatus').textContent = '';
    for (const id of ['savePanel','figureSave','tableSave']) clearDownload(el(id));
    updateButtons();
  }

  function resetStudy() {
    cancel();
    study = null;
    plan = 'map';
    el('geoResolve').hidden = true;
    el('inspectGeo').hidden = true;
    el('section').replaceChildren();
    el('second').replaceChildren();
    all('[data-gse]').forEach(b=>b.setAttribute('aria-pressed','false'));
    choosePlan('map');
  }

  const section = name => study?.sections.find(s => s.id === el(name).value);

  function choosePlan(value) {
    plan = value;
    const repeat = value === 'repeat';
    el('secondField').hidden = !repeat;
    const primary = section('section');
    const secondary = repeat && section('second');
    const labels = [primary?.label,secondary?.label].filter(Boolean).join(' / ');
    const currentSteps = steps.slice(0,repeat ? 7 : 6);
    all('[data-plan]').forEach(b => b.setAttribute('aria-pressed',String(b.dataset.plan===value)));
    el('advice').textContent = repeat ? '两张切片独立构图，比较聚集信号。请结合样本来源解释差异。'
      : primary && !el('second').options.length ? '只识别到一张可用切片，推荐单切片分析。'
      : '有多张同物种切片时，可选择跨切片复核。';
    el('steps').replaceChildren(...currentSteps.map(([name]) => {
      const row = document.createElement('li');
      row.textContent = name;
      return row;
    }));
    resetResult();
    el('pendingTitle').textContent = primary ? study.id+' · '+(repeat?'跨切片空间信号复核':'组织分区与空间微环境') : '空间转录组研究设计';
    el('pendingText').textContent = primary ? labels+'。确认切片和参数后，点击「运行分析并生成中英文手稿」。'
      : '输入空间转录组 GSE 编号读取切片，或选择一个公开示例查看实测结果。';
    el('timeline').replaceChildren(...currentSteps.map(([name,text]) => {
      const row = document.createElement('div');
      const heading = document.createElement('strong');
      const description = document.createElement('p');
      heading.textContent = name;
      description.textContent = text;
      row.append(heading,description);
      return row;
    }));
  }

  function primaryChanged() {
    const primary = section('section');
    const choices = study.sections.filter(s => s.id !== primary.id && s.species === primary.species);
    el('second').replaceChildren(...choices.map(s=>new Option(s.label,s.id)));
    el('slideInfo').textContent = [primary.species,primary.format,primary.label].filter(Boolean).join(' · ');
    choosePlan(choices.length ? plan : 'map');
  }

  function populate(data) {
    if(!data.sections?.length) throw Error('没有可分析的空间切片。');
    study = data;
    el('geoId').value = study.id;
    all('[data-gse]').forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.gse === study.id)));
    el('geoLink').href = geoURL(study.id);
    el('geoLink').textContent = study.id+' ↗';
    el('sectionCount').textContent = study.sections.length+' 张候选切片';
    el('section').replaceChildren(...study.sections.map(s=>new Option(s.label,s.id)));
    el('geoResolve').hidden = false;
    primaryChanged();
  }

  async function example(gse) {
    resetStudy();
    el('geoId').value = gse;
    el('inspectGeo').href = geoURL(gse);
    status('正在载入 '+gse+' 的实测结果…','busy');
    const id = runNumber;
    try {
      const response = await fetch('spatial/'+gse+'.zip?v=1.0.0');
      if(!response.ok) throw Error('示例文件暂时无法访问。');
      const zip = await JSZip.loadAsync(await response.arrayBuffer(),{checkCRC32:true});
      const {study:data,result} = JSON.parse(await zip.file('result.json').async('string'));
      if (id !== runNumber) return;
      if(data.id !== gse || result.meta.id !== gse || result.section.id !== data.sections[0].id) throw Error('示例来源不一致。');
      populate(data);
      for(const name of parameters) el(name).value = result.settings[name];
      status();
      present(result, true);
    } catch (error) {
      if (id===runNumber) logError(error);
    }
  }

  function tablesFor(r) {
    const qc = a => ({section:a.section.id,format:a.section.format,coordinates:a.section.scale,
      matrixSpots:a.section.matrixSpots,inTissue:a.section.inTissue,featureCount:a.section.featureCount,
      ...a.qc,variance:a.qc.variance.join(', ')});
    const rows = [
      ['QC','切片质控',[qc(r),...(r.repeat?[qc(r.repeat)]:[])]],
      ['Spots','坐标与空间域',r.spots],
      ['Excluded','剔除点位',r.excluded],
      ['HVG','高变基因',r.hvg],
      ['Domains','空间域概览',r.domains],
      ['Markers','空间域标记',r.markers],
      ['MarkerProfiles','标记表达与检出率',r.markerProfiles],
      ['Moran','空间自相关与敏感性',r.moran],
      ['Sensitivity','残差分析协变量',r.residualAudit],
      ['Adjacency','空间域邻接',r.adjacency],
      ['Programs','表达程序',r.panels],
      ['Coverage','基因集覆盖',r.panelAudit],
      ['Activity','空间域平均评分',r.activity],
      ['SpotScores','点位表达评分',r.panels.length ? r.spots.map((s,i) =>
        Object.fromEntries([['id',s.id],...r.panels.map(p => [p.name,r.scores[p.name][i]])])) : []],
      ['Edges','近邻图边',r.links.map(([i,j])=>({source:r.spots[i].id,target:r.spots[j].id}))]
    ];
    if(r.repeat) rows.push(
      ['Comparison','跨切片复核',r.comparison],
      ['RepeatMoran','复核切片自相关',r.repeat.moran],
      ['RepeatSensitivity','复核切片协变量',r.repeat.residualAudit],
      ['RepeatSpots','复核切片点位',r.repeat.spots],
      ['RepeatExcluded','复核切片剔除',r.repeat.excluded]
    );
    return rows.filter(row => row[2]?.length);
  }

  function tableString(rows) {
    const keys = Object.keys(rows[0]);
    const cell = value => {
      if(value == null) return '';
      const text = String(value).replace(/[\r\n\t]/g,' ');
      return typeof value === 'string' && /^\s*[=+@-]/.test(text) ? "'"+text : text;
    };
    return '\uFEFF'+[keys.join('\t'),...rows.map(row => keys.map(k=>cell(row[k])).join('\t'))].join('\r\n');
  }

  function showTable() {
    const rows = output.tables[el('whichTable').selectedIndex][2];
    const keys = Object.keys(rows[0]);
    const table = document.createElement('table');
    const header = table.createTHead().insertRow();
    keys.forEach(key => {
      const th = document.createElement('th');
      th.textContent = key;
      header.append(th);
    });
    const body = table.createTBody();
    const start = page * 12;
    rows.slice(start,start+12).forEach(item => {
      const row = body.insertRow();
      for (const key of keys) {
        const value = item[key];
        row.insertCell().textContent = typeof value === 'number' && !Number.isInteger(value)
          ? Number(value.toPrecision(5)) : value ?? '—';
      }
    });
    el('table').replaceChildren(table);
    el('table').scrollTop = 0;
    el('previous').disabled = page === 0;
    el('next').disabled = start+12 >= rows.length;
    el('nrows').textContent = (start+1)+'–'+Math.min(start+12,rows.length)+' / '+count(rows.length);
  }

  function figure() { return output.figures.find(f=>f.id===active); }

  function showFigure(key) {
    active = key;
    const f = figure();
    all('#tabs button').forEach(button => button.setAttribute('aria-pressed',String(button.dataset.key===key)));
    if(chartUrl) URL.revokeObjectURL(chartUrl);
    chartUrl = URL.createObjectURL(new Blob([f.svg],{type:'image/svg+xml'}));
    el('chart').src = chartUrl;
    el('chart').alt = f.title;
    el('figTitle').textContent = '图 '+(output.figures.indexOf(f)+1)+'　'+f.title;
    el('caption').textContent = f.captionZh;
    el('interpretation').textContent = f.description;
    clearDownload(el('figureSave'));
  }

  function redraw() {
    output.drafts = null;
    clearDownload(el('savePanel'));
    el('saveStatus').textContent = '';
    output.figures = SpatialPlots.figures(output.r, Paper.series([]));
    el('tabs').replaceChildren(...output.figures.map(f => {
      const button = document.createElement('button');
      button.dataset.key = f.id;
      button.textContent = f.title;
      button.onclick = () => showFigure(f.id);
      return button;
    }));
    showFigure(active);
  }

  function present(r, cached) {
    const label = [r.meta.id,r.section.id,r.repeat?.section.id].filter(Boolean).join(' · ');
    output = {r,tables:tablesFor(r),prefix:label.replaceAll(' · ','_')+'_Spatial',cached};
    active = 'domains';
    redraw();
    const q = r.qc;
    const primary = r.moran[0];
    const markers = r.moran.filter(m=>m.I>0 && m.padj<.05);
    const numbers = [
      ['质控后点位',count(q.spots)],['检出基因',count(q.genes)],['空间域',q.domains],
      ['显著聚集基因',markers.length+' / '+r.moran.length]
    ];
    el('numbers').replaceChildren(...numbers.map(([name,value])=>{
      const block = document.createElement('div');
      const field = document.createElement('span');
      const number = document.createElement('strong');
      field.textContent = name;
      number.textContent = value;
      block.append(field,number);
      return block;
    }));
    el('resultTitle').textContent = label;
    el('runMode').textContent = cached ? '示例实测结果 · 可重新运行' : '本次计算结果';
    const findings = output.figures.filter(f=>['markers','adjacency','programs','repeat'].includes(f.id)).map(f=>f.description);
    const residual = Number.isFinite(primary.residualI) ?
      '，去除组织连通分量和可估计的技术因素影响后为 '+primary.residualI.toPrecision(3) : '';
    findings.unshift('按 BH 校正 P 升序、Moran’s I 降序排列，首位基因为 '+primary.gene+'。其 Moran’s I 为 '+
      primary.I.toPrecision(3)+'（BH 校正 P = '+primary.padj.toPrecision(3)+'）'+residual+'。');
    el('story').replaceChildren(...findings.map(text=>{
      const p = document.createElement('p');
      p.textContent = text;
      return p;
    }));
    const warnings = [r,r.repeat].filter(Boolean).flatMap(a=>{
      const notes = [...a.warnings];
      if(a.qc.spots < .5*a.qc.inputSpots) notes.push('质控留存率低于 50%，请核对文库深度和筛选阈值。');
      return notes.map(x=>a.section.id+' · '+x);
    });
    el('cautions').textContent = warnings.join(' ');
    const source = el('source');
    source.replaceChildren(document.createTextNode(r.meta.title+' '));
    function attach(text,url) {
      const a = document.createElement('a');
      a.textContent = text+' ↗';
      a.href = url;
      a.target = '_blank';
      a.rel = 'noopener';
      source.append(a);
    }
    attach('GEO',geoURL(r.meta.id));
    if(r.meta.pmid) attach('关联论文','https://pubmed.ncbi.nlm.nih.gov/'+r.meta.pmid+'/');
    el('whichTable').replaceChildren(...output.tables.map(([key,name],i)=>new Option((i+1)+' · '+name,key)));
    el('whichTable').value = r.repeat ? 'Comparison' : 'Moran';
    page = 0;
    showTable();
    el('pending').hidden = true;
    el('results').hidden = false;
    el('downloadInfo').textContent = label+' · '+output.figures.length+' 组图 · '+output.tables.length+' 张结果表';
    updateButtons();
    if (!cached) prepareDownloads('generate');
  }

  function tableName(item,i) {
    return item.prefix+'_Table'+String(i+1).padStart(2,'0')+'_'+item.tables[i][0]+'.tsv';
  }

  function figureName(item,f) {
    return item.prefix+'_Figure'+(item.figures.indexOf(f)+1)+'_'+f.id;
  }

  async function archive(item) {
    const {r,prefix,figures,tables,drafts} = item;
    const zip = new JSZip();
    for(const lang of ['zh','en']) zip.file(prefix+'_'+lang+'.docx',drafts[lang]);
    for(const [i,entry] of tables.entries()) zip.file('Tables/'+tableName(item,i),tableString(entry[2]));
    const audit = {study:r.meta,settings:r.settings,palette:Paper.name,cachedExample:item.cached,
      sections:[r,r.repeat].filter(Boolean).map(({section,source,qc,warnings,residualAudit})=>({section,source,qc,warnings,residualAudit})),
      tables:tables.map(([key,title,rows],i)=>({file:tableName(item,i),title,rows:rows.length})),
      figures:figures.map(({title,en,captionZh,captionEn})=>({title,en,captionZh,captionEn}))};
    zip.file(prefix+'_Audit.json',JSON.stringify(audit,null,2));
    for(const f of figures) {
      const file = 'Figures/'+figureName(item,f);
      zip.file(file+'.svg',f.svg);
      zip.file(file+'.png',await SpatialReport.imageFile(f,'png'));
    }
    return zip.generateAsync({type:'blob',compression:'DEFLATE'});
  }

  async function prepareDownloads(kind) {
    const item = output;
    if(!item || exporting) return;
    exporting = true;
    updateButtons();
    const message = el('saveStatus');
    message.dataset.status = '';
    message.textContent = kind==='zip' ? '正在整理图、表和双语手稿…' : '正在排版中英文手稿…';
    try {
      item.drafts ??= await SpatialReport.manuscripts(item.r,item.figures);
      if (item !== output) return;
      message.textContent = '中英文手稿已生成。';
      if (kind === 'generate') return;
      const blob = kind==='zip' ? await archive(item) : item.drafts[kind];
      if(item !== output) return;
      const suffix = kind==='zip' ? '.zip' : '_'+kind+'.docx';
      showDownload(el('savePanel'),new File([blob],item.prefix+suffix,{type:blob.type}));
    } catch (error) {
      if(item !== output) return;
      message.dataset.status = 'error';
      message.textContent = '导出失败。'+error.message;
    } finally {
      if(item === output) {
        exporting = false;
        updateButtons();
      }
    }
  }

  el('saveFig').onclick = async () => {
    const item = output;
    const f = figure();
    const format = el('format').value.toLowerCase();
    try {
      const blob = await SpatialReport.imageFile(f,format);
      if(item === output && f === figure()) showDownload(el('figureSave'),
        new File([blob],figureName(item,f)+'.'+format,{type:blob.type}));
    } catch(error) { el('figureSave').textContent = error.message; }
  };
  el('saveTable').onclick = () => {
    const i = el('whichTable').selectedIndex;
    showDownload(el('tableSave'),new File([tableString(output.tables[i][2])],tableName(output,i),
      {type:'text/tab-separated-values;charset=utf-8'}));
  };
  el('wordZh').onclick = () => prepareDownloads('zh');
  el('wordEn').onclick = () => prepareDownloads('en');
  el('archive').onclick = () => prepareDownloads('zip');
  el('whichTable').onchange = () => { page=0; clearDownload(el('tableSave')); showTable(); };
  el('next').onclick = () => { page++; showTable(); };
  el('previous').onclick = () => { page--; showTable(); };
  el('chart').onclick = el('expand').onclick = () => {
    el('largeTitle').textContent = figure().title;
    el('large').src = chartUrl;
    el('large').alt = figure().title;
    el('lightbox').showModal();
  };
  el('dismiss').onclick = () => el('lightbox').close();
  window.addEventListener('paperchange',()=> { if(output) redraw(); });
  el('geoId').oninput = resetStudy;
  el('geoLive').onsubmit = event => {
    event.preventDefault();
    const gse = el('geoId').value.trim().toUpperCase();
    resetStudy();
    if(!/^GSE\d{1,9}$/.test(gse)) return status('请输入 GSE 开头的数字编号。','error');
    el('inspectGeo').href = geoURL(gse);
    worker({gse},populate);
  };
  el('section').onchange = primaryChanged;
  el('second').onchange = () => choosePlan('repeat');
  el('cancel').onclick = () => {
    cancel();
    choosePlan(plan);
    status('任务已停止。');
  };
  el('runForm').oninput = () => { if(output) choosePlan(plan); };
  el('runForm').addEventListener('invalid',()=>{el('advanced').open=true;},true);
  el('runForm').onsubmit = event => {
    event.preventDefault();
    if(!study || task) return;
    const primary = section('section');
    const secondary = plan==='repeat' ? section('second') : null;
    resetResult();
    el('inspectGeo').hidden = true;
    worker({study,primary,secondary,options:options()},result => present(result,false));
  };
  all('[data-gse]').forEach(button => button.onclick = () => example(button.dataset.gse));
  all('[data-plan]').forEach(button => button.onclick = () => {
    if(plan !== button.dataset.plan) choosePlan(button.dataset.plan);
  });
  const requested = new URLSearchParams(location.search).get('gse')?.toUpperCase();
  if(!requested || all('[data-gse]').some(b => b.dataset.gse===requested)) example(requested || 'GSE272564');
  else {
    el('geoId').value = requested;
    el('geoLive').requestSubmit();
  }
})();
