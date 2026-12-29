'use strict';

function parseMatrix(input) {
  const lines = input.replace(/^\uFEFF/, '').replace(/^\s*\r?\n/, '').split(/\r?\n/);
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

function upperOverlapTest(size) {
  const factorial = [0];
  for (let i = 1; i <= size; i++) factorial[i] = factorial[i - 1] + Math.log(i);
  const choose = (n, k) => factorial[n] - factorial[k] - factorial[n - k];
  return (a,b,observed)=>{
    if(!observed)return 1;
    let p=0;
    for(let k=Math.max(observed,a+b-size);k<=Math.min(a,b);k++){
      p+=Math.exp(choose(a,k)+choose(size-a,b-k)-choose(size,b));
    }
    return Math.min(1,p);
  };
}

function overrepresentation(rows, gmt, direction, deferTests=false) {
  const symbols = new Map();
  for (const row of rows) if (row.gene && !symbols.has(row.gene)) symbols.set(row.gene, row);
  const hits = new Set([...symbols].filter(([, row]) => row.call && (direction === 'all' || row.call === direction)).map(([gene]) => gene));
  const size = symbols.size;
  if (!hits.size) return {size, count: 0, terms: []};
  const test = upperOverlapTest(size);
  const terms = [];
  for (const line of gmt.trim().split(/\r?\n/)) {
    const [name, , ...genes] = line.split('\t');
    const members = [...new Set(genes)].filter(gene => symbols.has(gene));
    if (!members.length || members.length > size) continue;
    const overlap = members.filter(gene => hits.has(gene));
    terms.push({name, size: members.length, overlap, p:deferTests ? NaN : test(members.length,hits.size,overlap.length)});
  }
  return {size, count: hits.size, terms: deferTests ? terms : adjust(terms), direction};
}
if (typeof module !== 'undefined') module.exports = {parseMatrix, overrepresentation};
