'use strict';

// Enumerate maximal cliques on the full thresholded graph. Keep integer
// multiplicities by vertex and size so both runtimes can rank exact MCCs.
function enumerateCliques(edges, limit) {
  const names = [...new Set(edges.flat())];
  const n = names.length;
  const index = new Map(names.map((name, i) => [name, i]));
  const degree = new Uint32Array(n);
  const links = names.map(() => new Uint8Array(n));
  for (const [a, b] of edges) {
    const i = index.get(a), j = index.get(b);
    if (i === j) throw Error('Self edges must be removed before centrality scoring.');
    if (links[i][j]) continue;
    links[i][j] = links[j][i] = 1;
    degree[i]++;
    degree[j]++;
  }

  const counts = names.map((_, i) => new Uint32Array(degree[i] + 2));
  const path = new Uint32Array(n);
  const buffers = [];
  let visits = 0, cliques = 0;

  // Pivoted Bron–Kerbosch. Each depth owns one reusable buffer. The first
  // active entries are candidates, followed by the excluded vertices.
  function visit(pool, active, end, depth) {
    if (++visits > limit) throw Error('MCC search exceeded the computation limit. Increase the STRING cutoff to retry.');
    if (!active) {
      if (!end) {
        for (let i = 0; i < depth; i++) counts[path[i]][depth]++;
        cliques++;
      }
      return;
    }
    let best = active + 1, pivot;
    for (let i = 0; i < end; i++) {
      const row = links[pool[i]];
      let misses = 0;
      for (let j = 0; j < active && misses < best; j++) misses += 1 - row[pool[j]];
      if (misses < best) {
        pivot = row;
        best = misses;
        if (!best) return;
        if (best === 1 && active === end) break;
      }
    }

    const child = buffers[depth] ??= new Uint32Array(n);
    for (let i = 0; i < active;) {
      const node = pool[i];
      if (pivot[node]) {
        i++;
        continue;
      }
      const row = links[node];
      let size = 0;
      for (let j = 0; j < active; j++) if (row[pool[j]]) child[size++] = pool[j];
      const next = size;
      for (let j = active; j < end; j++) if (row[pool[j]]) child[size++] = pool[j];
      path[depth] = node;
      visit(child, next, size, depth + 1);
      pool[i] = pool[--active];
      pool[active] = node;
    }
  }

  const order = names.map((_, i) => i).sort((a, b) => degree[b] - degree[a]);
  visit(Uint32Array.from(order), n, n, 0);
  const rows = [];
  counts.forEach((row, i) => {
    for (let size = 2; size < row.length; size++) {
      if (row[size]) rows.push([names[i], size, row[size]]);
    }
  });
  return {rows, cliques, visits, vertices: n};
}

self.onmessage = ({data}) => {
  try {
    self.postMessage(enumerateCliques(data.edges, data.limit));
  } catch (error) {
    self.postMessage({error: error.message});
  }
};
