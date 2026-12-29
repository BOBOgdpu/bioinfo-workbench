'use strict';

// Only application code and the versioned interpreter are fetched. Matrices stay in this worker.
const cdn = 'https://cdn.jsdelivr.net/pyodide/v0.27.7/full/';
const version = location.search;
let runtime;

async function start(files) {
  importScripts(cdn + 'pyodide.js');
  const py = await loadPyodide({indexURL: cdn});
  await py.loadPackage(['numpy', 'scipy', 'scikit-learn']);
  const scripts = await Promise.all(files.map(async file => {
    const response = await fetch(file + version);
    if (!response.ok) throw Error(file + ' HTTP ' + response.status);
    return response.text();
  }));
  for (const [i, source] of scripts.entries()) py.runPython(source, {filename: files[i]});
  return py;
}

function compute(py, name, args) {
  const fn = py.globals.get(name);
  if (!fn) throw Error('Missing Python entry point: ' + name);
  const converted = [];
  let result;
  try {
    for (const arg of args) converted.push(arg == null ? undefined : py.toPy(arg));
    result = fn(...converted);
    return result?.toJs ? result.toJs({dict_converter: Object.fromEntries, create_pyproxies: false}) : result;
  } finally {
    result?.destroy?.();
    for (const value of converted) value?.destroy?.();
    fn.destroy();
  }
}

self.onmessage = async ({data}) => {
  const {id, name, args, files} = data;
  try {
    runtime ??= start(files);
    const py = await runtime;
    const value = compute(py, name, args);
    self.postMessage({id, value});
  } catch (issue) {
    self.postMessage({id, error: String(issue.message || issue)});
  }
};
