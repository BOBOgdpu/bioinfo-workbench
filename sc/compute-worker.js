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
      if(result.status<500&&result.status!==429)break;
    } catch (error) {
      reason = error.message;
    }
    if(attempt===0)await new Promise(resolve=>setTimeout(resolve,1500));
  }
  const file=url.split('/').filter(Boolean).at(-1);
  throw Error('读取 '+file+' 失败 · '+reason+'。请检查网络或稍后重试。');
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
  py.globals.set('send_rows',(table,chunk)=>postMessage({table,chunk}));
  py.globals.set('ensure_h5',async()=>{await py.loadPackage('h5py')});
  py.globals.set('ensure_rds',async()=>{await py.loadPackage('lzma')});
  py.globals.set('download',async url=>{
    const r=await response(url);
    const limit=850e6;
    const tooLarge=()=>Error(url.split('/').pop()+' 超过浏览器单文件上限（850 MB）。请在高级分析中连接计算服务。');
    const size=Number(r.headers.get('content-length'));
    if(size>limit){
      await r.body?.cancel();
      throw tooLarge();
    }
    if(size||!r.body)return new Uint8Array(await r.arrayBuffer());
    let received=0;
    const checked=r.body.pipeThrough(new TransformStream({
      transform(chunk,controller){
        received+=chunk.byteLength;
        if(received>limit)throw tooLarge();
        controller.enqueue(chunk);
      }
    }));
    return new Uint8Array(await new Response(checked).arrayBuffer());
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
    # Keep only a small serialization buffer alongside the large sparse matrix.
    # Send an empty array too, so skipped tests retain their table names.
    tables = result.pop('data')
    for name in list(tables):
        rows = tables.pop(name)
        for start in range(0, max(1, len(rows)), 2048):
            batch = rows[start:start+2048]
            send_rows(name,json.dumps(batch,allow_nan=False,separators=(',',':'),ensure_ascii=False))
        del rows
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
    const detail=String(error.message||error).trim();
    const msg=/MemoryError|out of memory|unable to allocate|memory access out of bounds/i.test(detail)
      ? '浏览器可用内存不足。请关闭其他大型页面后重试，或为此队列连接计算服务。'
      : detail.split('\n').pop().replace(/^(?:pyodide\.ffi\.JsException: )?(?:ValueError|Error): /,'');
    postMessage({error: msg.slice(0,320),detail:String(error).slice(-2000)});
  }
};
