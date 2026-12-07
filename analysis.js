'use strict';

function parseMatrix(input) {
  const lines = input.trim().replace(/^\uFEFF/, '').split(/\r?\n/);
  const fields = line => line.split('\t').map(cell => cell.trim().replace(/^"|"$/g, ''));
  const ids = fields(lines.shift()).slice(1);
  if (ids.length < 4 || ids.includes('') || new Set(ids).size !== ids.length) {
    throw Error('需要至少 4 个样本，样本名须非空且唯一。');
  }
  const seen = new Set();
  const rows = lines.filter(line => line.trim()).map((line, idx) => {
    const [id, ...cells] = fields(line);
    if (!id || seen.has(id) || cells.length !== ids.length) throw Error(`第 ${idx + 2} 行特征 ID 重复、缺失或列数不一致。`);
    seen.add(id);
    return {id, values: Float64Array.from(cells, cell => cell ? Number(cell) : NaN)};
  });
  if (!rows.length) throw Error('表达矩阵没有数据行。');
  return {ids, rows};
}

function adjust(rows) {
  rows.sort((a, b) => a.p - b.p);
  let lowest = 1;
  for (let i = rows.length - 1; i >= 0; i--) {
    lowest = Math.min(lowest, rows[i].p * rows.length / (i + 1));
    rows[i].q = lowest;
  }
  return rows;
}

function overrepresentation(rows, gmt, direction) {
  const symbols = new Map();
  for (const row of rows) if (row.gene && !symbols.has(row.gene)) symbols.set(row.gene, row);
  const hits = new Set([...symbols].filter(([, row]) => row.call && (direction === 'all' || row.call === direction)).map(([gene]) => gene));
  const size = symbols.size;
  if (!hits.size) return {size, count: 0, terms: []};
  const factorial = [0];
  for (let i = 1; i <= size; i++) factorial[i] = factorial[i - 1] + Math.log(i);
  const choose = (n, k) => factorial[n] - factorial[k] - factorial[n - k];
  const terms = [];
  for (const line of gmt.trim().split(/\r?\n/)) {
    const [name, , ...genes] = line.split('\t');
    const members = [...new Set(genes)].filter(gene => symbols.has(gene));
    if (!members.length || members.length > size) continue;
    const overlap = members.filter(gene => hits.has(gene));
    let p = 0;
    for (let k = Math.max(overlap.length, members.length + hits.size - size); k <= Math.min(members.length, hits.size); k++) {
      p += Math.exp(choose(members.length, k) + choose(size - members.length, hits.size - k) - choose(size, hits.size));
    }
    terms.push({name, size: members.length, overlap, p: overlap.length ? Math.min(1, p) : 1});
  }
  return {size, count: hits.size, terms: adjust(terms), direction};
}
if (typeof module !== 'undefined') module.exports = {parseMatrix, overrepresentation};
