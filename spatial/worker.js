'use strict';
importScripts('../jszip.min.js', 'geo.js?v=1.0.0', 'stats.js?v=1.0.0');

const progress = message => postMessage({message});

async function analyze(study, section, options) {
  const input = await SpatialGeo.load(study, section, progress);
  const output = analyzeSpatial(input, options, progress);
  output.section = {...section, format:input.format, urls:input.urls, scale:input.scale,
    inTissue:input.inTissue, matrixSpots:input.matrixSpots, featureCount:input.featureCount};
  return output;
}

async function run({study, primary, secondary, options}) {
  const result = await analyze(study, primary, options);
  result.meta = {id: study.id, title:study.title, pmid:study.pmid, version:'1.0.0'};
  if (secondary) {
    if (primary.id === secondary.id) throw Error('请选择两张不同的切片。');
    progress('复核切片 · ' + secondary.id);
    const testGenes = result.moran.map(row => row.gene);
    const repeat = await analyze(study, secondary, {...options, testGenes});
    const matched = new Map(repeat.moran.map(row => [row.gene, row]));
    result.comparison = result.moran.map(row => {
      const other = matched.get(row.gene);
      return {gene: row.gene, primaryI:row.I, primaryBH:row.padj,
        repeatI:other?.I ?? null, repeatP:other?.p ?? null, repeatBH:other?.padj ?? null,
        bothPositive:other ? row.I > 0 && other.I > 0 && row.padj < .05 && other.padj < .05 : null};
    });
    const {section,qc,source,spots,excluded,moran,expression,warnings,residualAudit} = repeat;
    result.repeat = {section,qc,source,spots,excluded,moran,expression,warnings,residualAudit};
  }
  return result;
}

onmessage = async ({data}) => {
  try {
    const value = data.gse ? await SpatialGeo.discover(data.gse, progress) : await run(data);
    postMessage({value});
  } catch (error) {
    postMessage({error: error?.message || String(error)});
  }
};
