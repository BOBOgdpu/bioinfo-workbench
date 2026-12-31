'use strict';

// Each table is built from the same score records as the TSV and the plot.
// Keep validation and repeat-seed stability as distinct fields.
const DockTables = (() => {
  function review(run,zh) {
    const {record:r, validation} = run;
    const rmsd = validation.rmsd[0];
    const labels = [];
    if (r.blind) labels.push(zh?'盲搜':'Blind');
    if (r.prediction) labels.push(zh?'预测口袋':'Predicted site');
    if (Number.isFinite(rmsd)) {
      labels.push('RMSD '+rmsd.toFixed(2)+' Å');
      if (rmsd>2) labels.push(zh?'超出界值':'QC failed');
    } else labels.push(zh?'无重对接验证':'No redocking');
    if (r.repeat) {
      labels.push((zh?'偏移 ':'Shift ')+r.repeat.centroidShift_A.toFixed(2)+' Å');
      if (r.repeat.centroidShift_A>5) labels.push(zh?'位置不稳定':'Unstable');
    }
    if (r.repeatError) labels.push(zh?'复算失败':'Repeat failed');
    if (r.warning) labels.push(zh?'复核芳香性':'Check aromaticity');
    return labels.join(' · ');
  }

  function build({runs,rows,metal,quality,qualityZh},zh) {
    const t=(a,b)=>zh?a:b;
    let title, table, widths, note;
    if (metal) {
      title=t('金属配位几何','Metal coordination geometry');
      table=[t(['位点','来源','离子','几何构型','供体数','距离 RMSD (Å)'],
        ['Site','Origin','Ion','Geometry','Donors','Distance RMSD (Å)']),
        ...metal.map(row=>[row[0], row[1], row[2], row[3], row[5], row[6]||'—'])];
      note=t('配位搜索评估供体距离和角度，不产生 kcal/mol 结合能。',
        'The coordination search evaluates distances and angles. No binding energy is available.');
    } else if (runs) {
      title=t('预测结合能与结构复核','Predicted binding energies and structural checks');
      widths=[24,17,14,14,31];
      table=[t(['靶点 · PDB（链）','配体 CID','主评分','复算','质控'],
          ['Target · PDB (chain)','Ligand CID','Primary','Repeat','Quality checks']),
        ...runs.map(run=>[run.gene+' · '+run.record.pdb+' ('+run.record.chain+')',run.record.cid,
          run.best.toFixed(3),run.record.repeat?.score.toFixed(3)??'—',review(run,zh)])];
      note=t('主评分与复算均为 Vina 首位构象评分（kcal/mol）。偏移为两次搜索的配体质心距离，RMSD 为共晶配体重对接误差。短线表示未获得复算值。',
        'Primary and repeat values are top-pose Vina scores (kcal/mol). Shift denotes ligand centroid displacement between seeds. RMSD refers to native-ligand redocking. A dash denotes no repeat value.');
    } else {
      title=t('各构象的预测结合能','Predicted binding energies by pose');
      const imported=rows[0][7]==='user';
      if(imported){
        widths=[13,19,23,17,10,18];
        table=[t(['受体','配体','结构','方法','构象','评分 (kcal/mol)'],
          ['Target','Ligand','Structure','Method','Pose','Score (kcal/mol)']),
          ...rows.map(([target,drug,value,method,structure,pose])=>[target,drug,structure||'—',method,pose||'—',Number(value).toFixed(3)])];
        note=t('数据来自上传文件。结构信息和评分按所填方法报告，未在本站执行重对接。',
          'Imported scores and structures are reported as supplied. No redocking was performed.');
      }else{
        widths=[15,27,19,13,26];
        table=[t(['受体','配体','PDB（链）','构象','评分 (kcal/mol)'],
          ['Target','Ligand','PDB (chain)','Pose','Score (kcal/mol)']),
          ...rows.map(([target,drug,value,,structure,pose])=>
            [target,drug,structure.split(' / ')[0].replace(/^PDB /,''),pose,Number(value).toFixed(3)])];
        note='AutoDock Vina 1.2.7 · '+rows[0][4]+t('。','.'); 
      }
    }
    if (quality) note+=(zh?' 结构复核：':' Structural checks: ')+(zh?qualityZh:quality)+t('。','.');
    if (!metal) note+=t(' 计算评分仅供探索，实验亲和力需独立测定。',' These scores are exploratory. Affinity requires independent measurement.');
    return {title, content:{table,threeLine:true,widths,compact:!!quality}, note};
  }

  function mount(host, data, prefix, archive) {
    const zh=lng(true,false);
    const {title,content,note}=build(data,zh);
    const panel=document.createElement('section');
    panel.className='dock-energy';
    const heading=document.createElement('h3');
    heading.textContent=title;
    const wrap=document.createElement('div'), table=document.createElement('table');
    wrap.className='dock-table-wrap';
    const header=table.createTHead(),body=table.createTBody();
    for (const [i,row] of content.table.slice(0,21).entries()) {
      const tr=(i?body:header).insertRow();
      for (const cell of row) {
        const node=document.createElement(i?'td':'th');
        node.textContent=cell;
        if(!i) node.scope='col';
        tr.append(node);
      }
    }
    wrap.append(table);
    const text=document.createElement('p');
    text.textContent=(content.table.length>21?lng('页面预览前 20 行，Word 包含全部记录。','Preview of the first 20 rows. Word includes all records. '):'')+note;
    const buttons=document.createElement('div');
    buttons.className='actions';
    const status=document.createElement('div');
    status.setAttribute('role','status');
    function action(label,cls,file,create) {
      const button=document.createElement('button');
      button.type='button';
      button.className=cls+' secondary';
      button.textContent=label;
      button.onclick=async()=>{
        button.disabled=true;
        status.textContent='';
        try {
          const blob=await create();
          showDownload(null,new File([blob],prefix+'-'+file,{type:blob.type}),lng);
        } catch(e) {status.textContent=e.message;}
        finally {button.disabled=false;}
      };
      buttons.append(button);
    }
    action(lng('三线表 Word','Table · Word'),'dock-energy-word',data.metal?'Geometry.docx':'Docking.docx',
      ()=>wordFile([[title,content,note]],[],zh));
    panel.append(heading,wrap,text,buttons,status);
    if(archive && archive.file(/^(?:metal|docking)\/.*view\.pml$/).length) {
      action(lng('PyMOL 结构包','PyMOL files'),'dock-pymol','PyMOL.zip',async()=>{
        const zip=new JSZip();
        for(const entry of archive.file(/^(?:metal|docking)\//)){
          zip.file(entry.name,entry.async('uint8array'));
        }
        return zip.generateAsync({type:'blob',compression:'DEFLATE'});
      });
      const tip=document.createElement('p');
      tip.textContent=lng('解压后在对应结构目录下打开 PyMOL，执行 @view.pml。','Run @view.pml in PyMOL from the extracted structure directory.')+
        (data.metal?'':lng('脚本导出整体图和口袋图，使用本次首位构象坐标。',' The script renders the complex and pocket from the top pose.'));
      panel.append(tip);
    }
    if(!data.runs){
      host.append(panel);
      return;
    }
    // Keep wide tables accessible from the narrow study controls and gallery.
    const dialog=document.createElement('dialog');
    dialog.className='dock-energy-popup';
    dialog.setAttribute('aria-label',title);
    const open=document.createElement('button');
    open.type='button';
    open.className='secondary';
    open.textContent=lng('查看结合能三线表','View energy table');
    open.onclick=()=>dialog.showModal();
    const close=document.createElement('button');
    close.type='button';
    close.className='secondary';
    close.textContent=lng('关闭','Close');
    close.onclick=()=>dialog.close();
    panel.prepend(close);
    dialog.append(panel);
    host.append(open,dialog);
  }

  function sections(data,zh) {
    const {title,content,note}=build(data,zh);
    return [title,content,note];
  }
  return {mount,sections,review};
})();
