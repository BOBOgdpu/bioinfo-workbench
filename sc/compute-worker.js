'use strict';
const runtime = 'https://cdn.jsdelivr.net/pyodide/v0.27.7/full/';
const progress = text => postMessage({progress: text});
let resume;

async function response(url) {
  let reason;
  for (let attempt=0;attempt<2;attempt++) {
    try {
      const result = await fetch(url,{signal:AbortSignal.timeout(240000),credentials:'omit'});
      if(result.ok)return result;
      reason = 'HTTP '+result.status;
      if(result.status<500)break;
    } catch (error) {
      reason = error.message;
    }
  }
  throw Error('读取 '+url.split('/').slice(-2).join('/')+' 失败 · '+reason);
}

async function start(accession) {
  progress('加载 Python、NumPy 和 SciPy，首次打开需要下载计算组件');
  importScripts(runtime+'pyodide.js');
  const [py, geo, stats, profiles, rds] = await Promise.all([
    loadPyodide({indexURL:runtime}),
    response('geo.py'+location.search).then(r=>r.text()),
    response('analysis.py'+location.search).then(r=>r.text()),
    response('studies.json'+location.search).then(r=>r.json()),
    response('rds.py'+location.search).then(r=>r.text())
  ]);
  await py.loadPackage(['numpy','scipy']);
  py.globals.set('accession',accession);
  py.globals.set('profile',JSON.stringify(profiles[accession]||{}));
  py.globals.set('progress',progress);
  py.globals.set('ensure_h5',async()=>{await py.loadPackage('h5py')});
  py.globals.set('ensure_rds',async()=>{await py.loadPackage('lzma')});
  py.globals.set('download',async url=>{
    const r=await response(url);
    if(Number(r.headers.get('content-length'))>850e6)throw Error('单文件超过浏览器内存预算，请使用计算服务。');
    return new Uint8Array(await r.arrayBuffer());
  });
  py.globals.set('request', (kind,payload) => new Promise(resolve=>{
    resume=resolve;
    postMessage({kind,payload:JSON.parse(payload)});
  }));
  py.runPython(geo);
  py.runPython(rds);
  py.runPython(stats);
  const output=await py.runPythonAsync(`
async def ask(kind, value):
    return json.loads(await request(kind,json.dumps(value)))
async def get(url):
    data = await download(url)
    return bytes(data.to_py())
async def compute():
    source = json.loads(profile)
    result = await analyze(accession,source,*(await retrieve(accession,source,get,ask,progress)),ask,progress)
    progress("汇总细胞坐标、统计表与注释证据")
    return json.dumps(result,allow_nan=False,separators=(',',':'),ensure_ascii=False)
await compute()
`);
  postMessage({output});
}

onmessage=async({data})=>{
  if(data.reply!==undefined){
    const send=resume;
    resume=undefined;
    send(JSON.stringify(data.reply));
    return;
  }
  try{
    await start(data.accession);
  }catch(error){
    const msg=String(error.message||error).trim().split('\n').pop();
    postMessage({error: msg.slice(0,320),detail:String(error).slice(-2000)});
  }
};
