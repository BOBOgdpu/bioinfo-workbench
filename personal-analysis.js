'use strict';

if(personalWorkspace){
  const specs={
    estimate:['ESTIMATE 基质/免疫评分','ESTIMATE',[],['tumor'],['immune','expression']],
    signatures:['免疫与基质评分','Immune signatures',['immQ'],['scoreMode','tech'],['immune','expression']],
    activity:['TF 活性推断','TF activity',['minTargets','tfQ'],['tfMode'],['tf','expression']],
    dgidb:['DGIdb 药物互作','DGIdb',[''],['genes','drugFile'],['ppi','docking']],
    tide:[...optionalStudies.tide,['tideCut'],['tumor','cancer'],['immune','expression']],
    cmap:[...optionalStudies.cmap,['cmapN','cmapQ'],[],['dgidb','docking']],
    ceRNA:[...optionalStudies.ceRNA,['ceSources'],['genes'],['tf','expression']],
    consensus:[...optionalStudies.consensus,['clusterK','clusterReps','clusterGenes'],['scope'],['gsva','immune']],
    docking:['分子对接','Molecular docking',['dockCut'],['dockSpecies','dockTarget','dockDrug','valence','metalPdb','pocketCode','full','dockFile','dockSource'],['dgidb','expression']],
    association:['Hub–免疫关联','Hub–immune association',['rho','immP'],['genes','tumor'],['immune','gsva']]
  };
  specs.dgidb[2]=[];
  const panel=document.createElement('section');
  panel.id='personalAdditional';
  panel.hidden=true;
  panel.innerHTML='<h2 id="personalExtraTitle"></h2><p id="personalExtraIntro"></p><form id="personalExtraForm"><div class="personal-extra-controls" id="personalExtraFields"></div><button>运行分析 / Run</button></form><p id="personalExtraStatus" role="status"></p><div id="personalExtraResult" class="personal-extra-result"></div>';
  $('history').after(panel);
  const tabs=document.createElement('div');
  tabs.className='module-buttons personal-extra-tabs';
  const heading=document.createElement('span');
  heading.className='module-label';heading.textContent=lng('扩展分析','Additional analyses');
  const group=document.createElement('div');group.className='module-group';group.append(heading,tabs);
  $('moduleGroups').append(group);
  const results=state.personalReports=new Map(),settings=new Map(),statuses=new Map();
  let active='',busy=false;
  for(const [key,[zh,en]] of Object.entries(specs)){
    const b=document.createElement('button');
    b.type='button';b.dataset.view='extra-'+key;b.textContent=lng(zh,en);tabs.append(b);
  }
  // Existing navigation owns normal module visibility; this handler extends it.
  const originalSelect=selectView;
  selectView=function(view){
    const key=view.startsWith('extra-')?view.slice(6):'';
    originalSelect(view);
    panel.hidden=!Object.hasOwn(specs,key);
    if(!panel.hidden){if(active!==key){remember();active=key;renderForm();}renderResult();message('personalExtraStatus',statuses.get(key)||'');}
  };
  function remember(){
    if(!active)return;
    const saved={};
    for(const input of $('personalExtraFields').querySelectorAll('input,select')){
      saved[input.name]=input.type==='checkbox'?input.checked:input.type==='file'?input.files[0]:input.value;
    }
    settings.set(active,saved);
  }
  function renderForm(){
    const [zh,en,cuts,fields]=specs[active],box=$('personalExtraFields'),saved=settings.get(active)||{};
    $('personalExtraTitle').textContent=lng(zh,en);
    $('personalExtraIntro').textContent=active==='docking'?lng('无需表达矩阵。小分子使用 Vina 共晶口袋对接。输入 Cu、Cu⁺、Cu²⁺ 或 Zn²⁺ 可切换为金属离子配位搜索。','No matrix needed. Enter a small molecule for Vina or Cu, Cu+, Cu2+ or Zn2+ for metal coordination analysis.'):lng('独立运行。基于本工作区的差异分析与输入基因。','Independent run using this workspace’s differential results and input genes.');
    box.replaceChildren();
    function control(name,label,type,value,opts){
      const wrap=document.createElement('label');
      wrap.textContent=label;
      const input=document.createElement(type==='select'?'select':'input');
      input.name=name;
      if(type==='select')for(const [v,t] of opts)input.add(new Option(t,v));
      else input.type=type;
      if(type==='file'){
        input.accept='.tsv,.txt,.pdbqt';
        if(saved[name]){const transfer=new DataTransfer();transfer.items.add(saved[name]);input.files=transfer.files;}
      }else if(type==='checkbox')input.checked=saved[name]??value;
      else input.value=saved[name]??value;
      wrap.append(input);box.append(wrap);return input;
    }
    for(const key of cuts){
      const [name,value,min,max,step]=stageFields[key];
      const input=control(key,name,'number',value);
      Object.assign(input,{min,max,step:step||'any',required:true});
    }
    for(const key of fields){
      if(key==='tfMode')control(key,lng('调控库','Regulons'),'select','dorothea',[['dorothea','DoRothEA A/B'],['collectri','CollecTRI']]);
      if(key==='scoreMode')control(key,lng('评分方法','Scoring method'),'select','xcell',[['xcell','xCell'],['markers','MCP-counter marker mean + ssGSEA']]);
      if(key==='tech')control(key,lng('xCell 校准平台','xCell platform'),'select',state.tcga||state.geoCounts||state.geoTechnology==='rna'||state.result?.method!=='limma'?'rna':'array',[['rna','RNA-seq'],['array','Microarray']]);
      if(key==='dockSpecies')control(key,lng('受体物种','Receptor species'),'select','9606',[['9606','人 · Human'],['10090','小鼠 · Mouse']]);
      if(key==='genes')control(key,lng('基因符号（逗号/空格分隔）','Gene symbols (comma or space separated)'),'text','');
      if(key==='tumor')control(key,lng('确认比较组为肿瘤','Confirm comparison tumors'),'checkbox',false);
      if(key==='cancer')control(key,'TIDE','select','Other',[['Other','Other'],['Melanoma','Melanoma'],['NSCLC','NSCLC']]);
      if(key==='scope')control(key,lng('聚类样本','Clustering samples'),'select','case',[['case',lng('比较组','Comparison')],['all',lng('全部','All')]]);
      if(key==='drugFile')control(key,lng('DGIdb TSV（可选）','DGIdb TSV (optional)'),'file');
      if(key==='dockFile')control(key,lng('对接结果 TSV/PDBQT（可选）','Docking TSV/PDBQT (optional)'),'file');
      if(['dockTarget','dockDrug','dockSource'].includes(key))control(key,{dockTarget:lng('受体基因符号或别名（如 STING）','Receptor gene symbol or alias (e.g. STING)'),dockDrug:lng('配体名称、PubChem CID 或离子','Ligand, PubChem CID or ion'),dockSource:lng('仅导入 PDBQT 时填结构来源','Structure source for PDBQT import')}[key],'text','');
      if(key==='valence')control(key,lng('铜离子价态','Copper oxidation state'),'select','',[['',lng('请选择','Select')],['Cu+', 'Cu⁺ · Cu(I)'],['Cu2+','Cu²⁺ · Cu(II)']]);
      if(key==='metalPdb')control(key,lng('PDB ID（留空自动匹配）','PDB ID (optional)'),'text','');
      if(key==='pocketCode')control(key,lng('可选 · 共晶配体三字码，限定口袋','Optional co-crystal ligand code'),'text','');
      if(key==='full')control(key,lng('标准搜索预算（大型配体建议勾选）','Standard search budget'),'checkbox',true);
    }
    if(active==='docking')bindMetalInputs(box);
    $('personalExtraForm').querySelector('button').disabled=busy;
  }
  function renderResult(){
    const host=$('personalExtraResult');
    host.replaceChildren();
    const record=results.get(active);
    if(!record)return;
    host.append(record.node);
  }
  function profileFor(r,s){
    return {tumor:!!s.tumor,affy:state.source==='GSE15605',type:state.tcga||state.geoCounts||state.geoTechnology==='rna'?'rna':'array',scale:r.method!=='limma'?'linear':state.tcga||state.geoImport?.converted?'log1':'log',extras:{cancer:s.cancer||'Other',clusterScope:s.scope||'case',pairLimit:1,dockFull:!!s.full,
      targetFilter:'',ligandFilter:'',dockTarget:(s.dockTarget||'').trim().toUpperCase(),dockDrug:s.dockDrug||'',dockSource:s.dockSource||''}};
  }
  async function execute(key,s){
    const r=state.result;
    if(!r&&key!=='docking')throw Error(lng('请先在此工作区运行差异分析。','Run differential analysis in this workspace first.'));
    if(key!=='docking'&&state.organism&&!/Homo sapiens/i.test(state.organism))throw Error(lng('该扩展分析使用人类参考库。','This analysis uses a human reference.'));
    const cuts={...stageDefaults(researchProtocols.validation)};
    for(const k of specs[key][2])cuts[k]=Number(s[k]);
    const genes=r?advancedGenes(r):[];
    const requested=[...new Set((s.genes||'').toUpperCase().split(/[\s,，、;]+/).filter(Boolean))];
    const receptor=(s.dockTarget||'').trim().toUpperCase();
    const ligand=(s.dockDrug||'').trim().toUpperCase();
    const metal=key==='docking'?metalInput(ligand,s.valence):null;
    if(key==='docking'){
      if(metal?.unsupported)throw Error(lng('仅支持游离 Cu⁺、Cu²⁺、Zn²⁺。','Supported free ions: Cu+, Cu2+ and Zn2+.'));
      if(metal&&!metal.ion)throw Error(lng('请选择 Cu⁺ 或 Cu²⁺。','Choose Cu+ or Cu2+.'));
      if(!/^[A-Z0-9][A-Z0-9.-]{0,39}$/.test(receptor))throw Error(lng('请填写一个受体基因符号。','One receptor symbol required.'));
      if(!metal&&!s.dockFile&&!/^[A-Z0-9(][A-Z0-9(), .+'‐‑–-]{0,119}$/.test(ligand))throw Error(lng('请填写配体英文名或数字 CID。','Enter a ligand name or numeric CID.'));
    }
    const hubs=key==='docking'?[receptor]:requested.length?requested:state.advancedReports.ppi?.rows?.slice(1,6).map(row=>row[0])||[];
    if(specs[key][3].includes('genes')&&!hubs.length)throw Error(lng('请填写基因符号，或先运行 PPI 以获取候选基因。','Enter gene symbols or run PPI first.'));
    const archive=new JSZip(),notes=[],figures=[],tables=[],sources=[];
    const outputs={personal:true,cuts,archive,notes,progress(text){statuses.set(key,text);if(active===key)message('personalExtraStatus',text);},tsv(name,rows){tables.push({name,rows});archive.file(name+'.tsv',resultTable(rows));},resources(...args){sources.push(args);},
      async figure(canvas,name,caption){
        const copy=document.createElement('canvas');
        copy.width=canvas.width;copy.height=canvas.height;
        copy.getContext('2d').drawImage(canvas,0,0);copyScene(copy,canvas);
        copy.id='personal-'+key+'-'+name;
        figures.push({canvas:copy,name,caption});
      }};
    const profile=profileFor(r||{method:'limma'},s);
    let response;
    if(key==='estimate')response=await cohortEstimate(r,profile,outputs);
    if(key==='activity')response=s.tfMode==='collectri'?await cohortCollectri(r,outputs,hubs):await cohortActivity(r,outputs,hubs);
    if(key==='signatures')response=s.scoreMode==='xcell'?await cohortXcell(r,{...profile,type:s.tech},outputs):await cohortOrthogonalImmune(r,null,outputs);
    if(key==='dgidb')response={summary:'DGIdb records: '+await planDgidb(hubs,s.drugFile,outputs)};
    if(key==='tide'){
      if(!profile.tumor||r.nB<5)throw Error(lng('需要确认比较组至少五份肿瘤样本。','Confirm at least five comparison tumors.'));
      response=await tideScores(r,genes,profile,outputs);
    }
    if(key==='cmap')response=await cmapReversal(genes,outputs);
    if(key==='ceRNA')response=await ceRnaPrediction(genes,hubs,outputs);
    if(key==='consensus'){
      const indices=s.scope==='all'?r.indices:r.indices.slice(r.nA);
      if(indices.length<15)throw Error(lng('需要至少 15 例样本。','At least 15 samples required.'));
      response=await clusterSamples(r,indices,outputs);
    }
    if(key==='docking'){
      Object.assign(profile.extras,{taxon:Number(s.dockSpecies),manualLigand:ligand,pocketCode:s.pocketCode.trim().toUpperCase()});
      response=metal?await metalEvidence(receptor,metal.ion,profile.extras.taxon,s.metalPdb.trim().toUpperCase(),outputs):
        await dockingEvidence(hubs,profile,s.dockFile,outputs);
    }
    if(key==='association'){
      if(r.design.repeated&&!profile.tumor)throw Error(lng('重复受试者的全组偏相关尚需独立验证。请使用独立样本，或确认比较组肿瘤且每位受试者仅有一份肿瘤样本。','Repeated-participant pooled partial correlation is not validated. Use independent samples or confirm a tumor-only comparison with one tumor per participant.'));
      // Reuse scores computed by the same participant-aware LM22 estimator.
      const fit=state.advancedReports.immune;
      if(profile.tumor&&new Set(r.indices.slice(r.nA).map(i=>state.samples[i].participant||state.samples[i].id)).size!==r.nB)throw Error(lng('比较组含重复受试者，请先选择每人一份肿瘤样本。','The comparison group includes repeated participants; select one tumor per participant.'));
      if(!fit?.figureData?.fractions)throw Error(lng('请先在免疫浸润评分中运行 LM22，再进行关联。','Run LM22 in Immune signature scores before association.'));
      const estimate=profile.tumor?await cohortEstimate(r,profile,outputs):null;
      response=await cohortAssociation(r,hubs,fit.figureData.rows,estimate?.value,profile,outputs);
    }
    if(state.result!==r)throw Error('The active dataset changed during computation.');
    const node=document.createElement('div');
    if(key==='docking'){
      const label=document.createElement('h3');
      label.textContent=receptor+' / '+(metal?.ion||ligand||'Import')+' · '+(metal?lng('金属配位搜索','Metal coordination'):s.dockFile?lng('导入结果','Import'):'AutoDock Vina');
      node.append(label);
    }
    for(const figure of figures){
      const plot=document.createElement('div');plot.className='plot';plot.append(figure.canvas);
      const buttons=document.createElement('div');buttons.className='actions';buttons.dataset.plot=figure.canvas.id;
      node.append(plot,buttons);bindFigureDownloads(buttons);
      const caption=document.createElement('p');caption.className='subtle';caption.textContent=figure.caption;node.append(caption);
    }
    for(const item of tables){
      const details=document.createElement('details');
      const summary=document.createElement('summary');summary.textContent=item.name+' · '+Math.max(0,item.rows.length-1)+' records';
      const preview=document.createElement('div');preview.className='table';preview.id='personal-table-'+key+'-'+item.name;
      const download=document.createElement('button');download.type='button';download.className='secondary';download.textContent=lng('下载 TSV','Download TSV');
      details.open=['docking-scores','metal-sites','metal-contacts'].includes(item.name);details.append(summary,download,preview);node.append(details);
      download.onclick=()=>showDownload(null,new File([resultTable(item.rows)],datasetFilename('personal-'+item.name+'.tsv'),{type:'text/tab-separated-values'}),lng);
      details.addEventListener('toggle',()=>{if(details.open&&!preview.childNodes.length)table(preview.id,item.rows[0],item.rows.slice(1,21));});
    }
    const guide=document.createElement('section');guide.className='result-guidance';
    const title=document.createElement('h3');title.textContent=lng('结果解读','Interpretation');guide.append(title);
    if(metal){
      const summary=document.createElement('p');
      summary.textContent=response.summary+' '+lng('部分配位仅表示几何线索。解压下载包后，在 metal 目录中用 PyMOL 执行 @view.pml 查看空间位置。','For the 3D view, run @view.pml in the extracted metal directory with PyMOL.');
      guide.append(summary);
    }
    for(const line of notes.flatMap(n=>[metal?null:n.results,n.discussion]).filter(Boolean)){
      const p=document.createElement('p');p.textContent=line;guide.append(p);
    }
    if(!notes.some(n=>n.results)){const p=document.createElement('p');p.textContent=response?.summary||lng('已返回结果，请检查表格。','Review the returned tables.');guide.append(p);}
    const next=document.createElement('h4');next.textContent=lng('推荐下一步','Suggested next steps');guide.append(next);
    for(const view of specs[key][4]){
      const button=document.createElement('button');button.type='button';button.className='secondary';
      button.textContent=specs[view]?lng(...specs[view].slice(0,2)):$(view+'Advanced')?lng(...advancedNames[view]):view==='expression'?lng('基因表达与相关性','Expression and correlation'):view;
      button.onclick=()=>goToView(specs[view]?'extra-'+view:view);guide.append(button);
    }
    const exportButton=document.createElement('button');exportButton.type='button';exportButton.textContent=lng('下载本分析图表与中英文报告','Download this analysis and both reports');
    const downloadPanel=document.createElement('div');downloadPanel.className='file-ready';
    exportButton.onclick=async()=>{
      exportButton.disabled=true;
      try{
        const references=[...new Set(notes.flatMap(n=>n.references||[]))].map((k,i)=>metal?'['+(i+1)+'] '+k:papers[k]).filter(Boolean);
        const sections=[[(metal?'Metal coordination search':specs[key][1])+' · '+(key==='docking'?receptor+' / '+(metal?.ion||ligand||'import'):state.source)],['Methods',...notes.map(n=>n.methods).filter(Boolean)],['Results',...notes.map(n=>n.results).filter(Boolean)],['Discussion',...notes.map(n=>n.discussion).filter(Boolean),...(metal?[]:['Exploratory analysis.'])],['Figure Legends',...figures.map((f,i)=>'Figure '+(i+1)+'. '+f.caption)],['References',...references]];
        const [ref,test]=chineseGroups(state.source||'',r?.ref||'',r?.test||'');
        const context={key,metal,receptor,ligand,references,source:state.source,ref,test,r,tables,cuts,hubs,profile,figures,response};
        const zhSections=chineseStandalone(context);
        const pages=figures.map((f,i)=>({number:i+1,panels:[{canvas:f.canvas,legend:f.caption,key:'personal-'+key+'-'+i}]}));
        if(pages.length)zhSections.push(['图注',...chineseFigureLegends(pages,context)]);
        if(references.length)zhSections.push(['参考文献',...references.map((ref,i)=>metal?ref:'['+(i+1)+'] '+ref)]);
        const drafts=await docx(sections,pages,null,zhSections);
        archive.file('analysis.docx',await drafts.en.arrayBuffer());
        archive.file('analysis-zh.docx',await drafts.zh.arrayBuffer());
        archive.file('settings.json',JSON.stringify(metal?{receptor,ion:metal.ion,input:ligand,taxon:s.dockSpecies,method:'Rigid metal coordination search',parameters:response.parameters,resources:sources}:{dataset:key==='docking'?null:state.source,reference:r?.ref,comparison:r?.test,nA:r?.nA,nB:r?.nB,ligand,taxon:s.dockSpecies,method:s.tfMode||s.scoreMode,thresholds:cuts,genes:hubs,resources:sources},null,2));
        for(const f of figures)for(const format of ['png','pdf','tiff','svg']){
          const file=await figureFile(f.canvas,format);archive.file('figures/'+f.name+'.'+format,await file.arrayBuffer());
        }
        showDownload(downloadPanel,new File([await archive.generateAsync({type:'blob'})],metal?receptor+'-'+metal.ion.replace('+','plus')+'-coordination.zip':datasetFilename('personal-'+key+'.zip'),{type:'application/zip'}),lng,{manual:true});
      }catch(error){downloadPanel.textContent=error.message;}finally{exportButton.disabled=false;}
    };
    node.append(guide,exportButton,downloadPanel);
    results.set(key,{node,name:specs[key][1],notes,figures,tables,cuts,hubs,profile});
    renderWordChoices();invalidateWord();
    if(active===key){renderResult();installPlotEditors();}
    addFlow(specs[key].slice(0,2),response?.summary||notes.map(n=>n.results).filter(Boolean).join(' '));
  }
  $('personalExtraForm').onsubmit=async event=>{
    event.preventDefault();
    if(busy||$('demo').disabled)return;
    remember();const key=active,s=settings.get(key);
    busy=true;results.delete(key);renderWordChoices();invalidateWord();renderResult();$('personalExtraForm').querySelector('button').disabled=true;
    statuses.set(key,lng('正在运行…','Running…'));message('personalExtraStatus',statuses.get(key));
    await action(key,'personalExtraStatus',async()=>{
      await execute(key,s);
      message('personalExtraStatus',lng('分析完成。','Analysis complete.'));
    });
    statuses.set(key,$('personalExtraStatus').textContent);busy=false;$('personalExtraForm').querySelector('button').disabled=false;
  };
  document.addEventListener('workbenchresultsreset',()=>{results.clear();statuses.clear();renderResult();});
  document.addEventListener('workbenchdatachange',()=>{settings.clear();if(active)renderForm();});
}
