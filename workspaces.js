'use strict';

{
  const root = document.documentElement;
  const keys = ['tcga','tcgaProvider','bundledTcga','bundledGeo','geoCounts','geoImport','geoTechnology','geoTitle','organism','gdcEligible','geoFiles'];
  root.classList.add(personalWorkspace?'personal-document':'research-document');
  if (personalWorkspace) {
    // All computation, controls, history, figures and exports belong to this document.
    window.receivePersonalInput = packet => {
      if ($('demo').disabled) return false;
      const {matrix,samples,source,annotation,metadata,traits,comparison} = structuredClone(packet);
      setData(matrix,samples,source,annotation,metadata);
      Object.assign(state,traits);
      state.exportPrefix=packet.exportPrefix;
      $('exportFolder').value=packet.exportPrefix;
      for(const field of ['method','reference','case']) {
        const element=$(field);
        if([...element.options].some(option=>option.value===comparison[field]))element.value=comparison[field];
        if(field==='reference')updateContrast();
      }
      $('confirmGroups').checked=false;
      sampleGroups(true);
      document.dispatchEvent(new Event('workbenchcontrastchange'));
      selectView('charts');
      return true;
    };
    $('researchPlanner').hidden=true;
    if(window.parent!==window) {
      root.classList.add('embedded-workspace');
      let lastHeight=0;
      const resize=()=>{
        const height=Math.ceil(document.querySelector('main').getBoundingClientRect().height+32);
        if(height!==lastHeight){
          lastHeight=height;
          parent.postMessage({kind:'personal-workspace-height',height},location.origin);
        }
      };
      new ResizeObserver(resize).observe(document.querySelector('main'));
      parent.postMessage({kind:'personal-workspace-ready'},location.origin);
    }
    returnWorkspaceLinks();
  } else {
    const bar=document.createElement('section');
    bar.className='workspace-switch';
    bar.innerHTML='<div><h2 id="workspaceTitle">选择分析工作区</h2><p id="workspaceHint">两种 Bulk 分析共享输入。单细胞工作区独立读取细胞计数和供者信息。</p></div><div class="workspace-tabs" role="group" aria-labelledby="workspaceTitle"><button type="button" id="researchMode" aria-pressed="true">研究方案推荐</button><button type="button" id="personalMode" aria-pressed="false">个性化分析模块</button><a id="singleCellMode" href="singlecell.html" style="border:1px solid currentColor;border-radius:10px;font-weight:650;padding:9px 14px;text-decoration:none">单细胞转录组 ↗</a><button type="button" id="researchHistory" class="secondary">方案历史</button></div><p id="workspaceNotice" role="status"></p>';
    const grid=document.querySelector('.workspace-grid');
    grid.before(bar);
    const frame=document.createElement('iframe');
    frame.id='personalWorkspaceFrame';
    frame.title='个性化分析模块';
    frame.hidden=true;
    grid.after(frame);
    let loadedMatrix=null, ready=false, personal=false;
    const sync=()=>{
      if(!ready||!state.matrix||loadedMatrix===state.matrix||$('demo').disabled)return;
      const snapshot={matrix:state.matrix,samples:state.samples,source:state.source,annotation:state.annotation,metadata:state.metadata,exportPrefix:state.exportPrefix,
        traits:Object.fromEntries(keys.map(key=>[key,state[key]])),comparison:Object.fromEntries(['method','reference','case'].map(key=>[key,$(key).value]))};
      try{
        if(frame.contentWindow.receivePersonalInput(snapshot)) {
          loadedMatrix=state.matrix;
          message('workspaceNotice',lng('数据已共享。请在个性化工作区独立核对分组。','Dataset shared. Confirm groups in the personal workspace.'));
        }else message('workspaceNotice',lng('个性化计算进行中，完成后会载入新矩阵。','The personal analysis is busy. The new dataset will be loaded afterward.'));
      }catch(error){message('workspaceNotice',error.message,true);}
    };
    const mode=next=>{
      personal=next;
      root.classList.toggle('show-personal',personal);
      $('researchHistory').hidden=personal;
      $('researchMode').setAttribute('aria-pressed',String(!personal));
      $('personalMode').setAttribute('aria-pressed',String(personal));
      frame.hidden=!personal;
      if(personal){
        if(!frame.getAttribute('src')){
          const url=new URL(location.href);
          url.search='?workspace=personal&release='+encodeURIComponent(releaseQuery);
          url.hash='';
          frame.src=url.href;
        }
        sync();
        if(!state.matrix)message('workspaceNotice',lng('分子对接可直接运行，表达分析请先导入数据。','Docking can run directly. Import data for expression analyses.'));
      }else {message('workspaceNotice','');selectView(state.planExport?'gallery':'charts');}
    };
    $('researchMode').onclick=()=>mode(false);
    $('personalMode').onclick=()=>mode(true);
    $('researchHistory').onclick=()=>{mode(false);goToView('history');};
    window.addEventListener('message',event=>{
      if(event.origin!==location.origin||event.source!==frame.contentWindow)return;
      if(event.data?.kind==='personal-workspace-ready'){ready=true;sync();}
      if(event.data?.kind==='personal-workspace-idle')sync();
      if(event.data?.kind==='personal-workspace-height'&&Number.isFinite(event.data.height))frame.style.height=Math.max(500,event.data.height)+'px';
    });
    document.addEventListener('workbenchactioncomplete',sync);
    // New data invalidates the independent workspace, but changing parameters never does.
    document.addEventListener('workbenchdatachange',()=>{loadedMatrix=null;});
    document.querySelectorAll('.topbar nav a').forEach(a=>{
      a.addEventListener('click',event=>{
        if(a.hash==='#researchPlanner'){mode(false);return;}
        if(a.hash==='#data')return;
        if(a.hash==='#manuscript'){
          event.preventDefault();event.stopPropagation();mode(true);
          if(ready)frame.contentWindow.openPersonalView('word');
          frame.scrollIntoView({block:'start'});
        }else if(personal){
          event.preventDefault();event.stopPropagation();
          if(ready)frame.contentWindow.openPersonalView(a.hash==='#design'?'charts':'charts');
          frame.scrollIntoView({block:'start'});
        }
      });
    });
    $('language').addEventListener('click',()=>{
      $('workspaceTitle').textContent=lng('选择分析工作区','Choose a workspace');
      $('workspaceHint').textContent=lng('两种 Bulk 分析共享输入。单细胞工作区独立读取细胞计数和供者信息。','Bulk workspaces share inputs. Single-cell studies use their own counts and donor metadata.');
      $('researchMode').textContent=lng('研究方案推荐','Research plans');
      $('personalMode').textContent=lng('个性化分析模块','Personal analyses');
      $('singleCellMode').textContent=lng('单细胞转录组 ↗','Single cell ↗');
      $('researchHistory').textContent=lng('方案历史','Research history');
      if(ready&&frame.contentDocument.documentElement.lang!==root.lang)frame.contentDocument.getElementById('language').click();
    });
    mode(false);
  }
  function returnWorkspaceLinks(){
    window.openPersonalView = view => {
      goToView(view);
    };
    document.addEventListener('workbenchactioncomplete',()=>{
      if(window.parent!==window)parent.postMessage({kind:'personal-workspace-idle'},location.origin);
    });
  }
}
