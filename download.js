'use strict';

const english = location.hash.endsWith('-en');
const label = (zh,en) => english ? en : zh;
document.documentElement.lang = english ? 'en' : 'zh-CN';
document.title = label('保存分析文件','Save analysis file');
document.getElementById('fileTitle').textContent = document.title;
document.getElementById('fileHome').textContent = label('返回分析工作台','Return to the workbench');
const status = document.getElementById('fileStatus');
status.textContent = label('正在接收文件…','Receiving the file…');
const timeout = setTimeout(() => {
  status.textContent = label('未收到文件。请返回分析页重试，或在独立站点中重新导出。','No file received. Retry from the analysis page, or export directly from the standalone site.');
}, 8000);
window.addEventListener('message', event => {
  if (event.origin !== location.origin || event.source !== window.opener || event.data?.token !== location.hash || !(event.data.file instanceof File)) return;
  clearTimeout(timeout);
  const file = event.data.file;
  const link = downloadLink(file);
  link.textContent = label('下载 ','Download ') + file.name;
  document.getElementById('fileLink').replaceChildren(link);
  status.textContent = label('文件已就绪，点击下方链接保存。','The file is ready. Click the link below to save it.');
});
window.opener?.postMessage({ready: location.hash},location.origin);
