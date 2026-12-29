'use strict';

// Both site dictionaries are human. The final CTD column describes ortholog
// evidence, not the species of the Entrez identifier in the first column.
const scGeneMaps = new Map();

function scHumanDictionary(kind) {
  if (!scGeneMaps.has(kind)) {
    const file = kind === 'entrez' ? 'tox-gene-map.tsv.gz' : 'tcga-symbols.json';
    const task = fetch(file, {signal: AbortSignal.timeout(9500)}).then(async response => {
      if (!response.ok) throw new Error(file + ' HTTP ' + response.status);
      if (kind === 'ensembl') return response.json();
      const bytes = new Uint8Array(await response.arrayBuffer());
      const body = bytes[0] === 31 && bytes[1] === 139
        ? new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))
        : bytes;
      const rows = (await new Response(body).text()).split(/\r?\n/);
      const map = Object.create(null);
      for (const row of rows) {
        const [id, symbol] = row.split('\t');
        if (!/^\d+$/.test(id) || !symbol) continue;
        if (id in map && map[id] !== symbol) map[id] = null;
        else map[id] = symbol;
      }
      return map;
    }).catch(error => {
      scGeneMaps.delete(kind);
      console.warn('Gene annotation unavailable', error);
      return {};
    });
    scGeneMaps.set(kind, task);
  }
  return scGeneMaps.get(kind);
}

async function resolveSymbols(ids, species) {
  const symbols = {};
  if (!/^(human|homo sapiens|9606)$/i.test(String(species).trim())) return symbols;
  const queries = {entrez: [], ensembl: []};
  for (const value of ids) {
    const raw = String(value).trim();
    if (/^\d+$/.test(raw)) queries.entrez.push([raw, raw]);
    const match = /^(ENSG\d{11})(?:\.\d+)?$/i.exec(raw);
    if (match) queries.ensembl.push([raw, match[1].toUpperCase()]);
  }
  await Promise.all(Object.entries(queries).map(async ([kind, entries]) => {
    if (!entries.length) return;
    const map = await scHumanDictionary(kind);
    for (const [raw, key] of entries) {
      if (map[key]) symbols[raw] = map[key];
    }
  }));
  return symbols;
}
