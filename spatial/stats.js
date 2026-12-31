/* Spatial analysis on one tissue section. All statistics use the same retained spots. */
(function (scope) {
  'use strict';

  // Compact, prespecified expression panels. No cell abundance or oxygen calibration.
  const programs = {
    Immune: ['PTPRC', 'CD3D', 'CD3E', 'CD79A', 'MS4A1', 'LST1', 'TYROBP', 'CD68'],
    Vascular: ['PECAM1', 'VWF', 'CDH5', 'KDR', 'ENG', 'EMCN', 'ESAM', 'CLDN5'],
    Epithelial: ['EPCAM', 'KRT8', 'KRT18', 'KRT19', 'KRT7', 'CDH1', 'TACSTD2', 'KRT14'],
    Matrix: ['COL1A1', 'COL1A2', 'COL3A1', 'COL5A1', 'COL6A1', 'DCN', 'LUM', 'FN1'],
    'Cell cycle': ['MKI67', 'TOP2A', 'CENPF', 'CDK1', 'UBE2C', 'BIRC5', 'CCNB1', 'PCNA'],
    Hypoxia: ['CA9', 'VEGFA', 'SLC2A1', 'LDHA', 'PDK1', 'BNIP3', 'ALDOA', 'ENO1']
  };

  function settingsFor(options) {
    const settings = {};
    for (const [name, def, min, max] of [
      ['minGenes', 200, 0, 100000], ['maxMito', 20, 0, 100], ['k', 6, 2, 15],
      ['domains', 5, 2, 10], ['permutations', 999, 99, 9999], ['seed', 42, 0, 4294967295]
    ]) {
      const value = Number(options[name] ?? def);
      if (!Number.isInteger(value) || value < min || value > max) {
        throw new Error(name + ' 必须为 ' + min + ' 至 ' + max + ' 的整数。');
      }
      settings[name] = value;
    }
    return settings;
  }

  // Reproducible, separate random streams for PCA, domains and permutations.
  function generator(seed) {
    let state = seed >>> 0;
    return function () {
      state = (state + 0x6d2b79f5) >>> 0;
      let t = Math.imul(state ^ state >>> 15, 1 | state);
      t ^= t + Math.imul(t ^ t >>> 7, 61 | t);
      return ((t ^ t >>> 14) >>> 0) / 4294967296;
    };
  }

  function median(values) {
    values.sort((a, b) => a - b);
    const mid = Math.floor(values.length / 2);
    return values.length % 2 ? values[mid] : (values[mid - 1] + values[mid]) / 2;
  }

  function dot(x, y) {
    let sum = 0;
    for (let i = 0; i < x.length; i++) sum += x[i] * y[i];
    return sum;
  }

  function centered(values) {
    let sum = 0;
    for (const value of values) sum += value;
    const mean = sum / values.length;
    return Float64Array.from(values, x => x - mean);
  }

  function qualityControl(input, s, warnings) {
    const {genes, rows, spots: raw} = input;
    if (!raw?.length || !genes?.length || genes.length !== rows.length) {
      throw new Error('缺少可匹配的基因、计数或空间坐标。');
    }
    if (new Set(genes).size !== genes.length || new Set(raw.map(r => r.id)).size !== raw.length) {
      throw new Error('位点编号或基因名重复，请先合并重复计数。');
    }
    if (raw.length > 12000 || genes.length * raw.length > 400e6) {
      throw new Error('切片超过浏览器计算上限（12,000 个位点或 4 亿个矩阵元素），请选择较小的切片。');
    }
    const totals = new Float64Array(raw.length);
    const mito = new Float64Array(raw.length);
    const detected = new Uint32Array(raw.length);
    let mitoAvailable = false;
    for (let g = 0; g < genes.length; g++) {
      const row = rows[g];
      if (row.length !== raw.length) throw new Error('矩阵列数与位点数不一致。');
      const mitochondrial = /^mt-/i.test(genes[g]);
      mitoAvailable ||= mitochondrial;
      for (let i = 0; i < row.length; i++) {
        const c = row[i];
        if (c === 0) continue;
        if (!Number.isSafeInteger(c) || c < 0) throw new Error('空间分析需要非负整数原始计数。');
        detected[i]++;
        totals[i] += c;
        if (mitochondrial) mito[i] += c;
      }
    }
    if (!mitoAvailable) warnings.push('未识别 MT- 前缀的基因，已跳过线粒体比例筛选。');
    const spots = [], excluded = [], keep = [], positions = new Set();
    raw.forEach(({id, x, y}, i) => {
      if (!Number.isFinite(x) || !Number.isFinite(y)) throw new Error('空间坐标含缺失或非数值。');
      const pct = mitoAvailable && totals[i] > 0 ? 100 * mito[i] / totals[i] : null;
      const spot = {id, x, y, total: totals[i], genes: detected[i], mito: pct};
      const reasons = [];
      if (totals[i] === 0) reasons.push('zero counts');
      if (detected[i] < s.minGenes) reasons.push('low gene count');
      if (pct != null && pct > s.maxMito) reasons.push('high mitochondrial fraction');
      if (reasons.length) {
        excluded.push({...spot, reason: reasons.join(', ')});
        return;
      }
      const key = x + ',' + y;
      if (positions.has(key)) throw new Error('有多个位点共用同一坐标，请核对切片与条形码。');
      positions.add(key);
      spots.push(spot);
      keep.push(i);
    });
    const minimum = Math.max(12, s.domains * 3, s.k + 2);
    if (spots.length < minimum) {
      throw new Error('质控后剩余 ' + spots.length + ' 个位点，至少需要 ' + minimum + ' 个。请核对计数及质控阈值。');
    }
    const qc = {
      inputSpots: raw.length, spots: spots.length, inputGenes: genes.length, mitoAvailable,
      medianTotal: median(spots.map(r => r.total)), medianGenes: median(spots.map(r => r.genes)),
      medianMito: mitoAvailable ? median(spots.map(r => r.mito)) : null
    };
    return {qc, keep, spots, excluded};
  }

  function spatialGraph(spots, k, qc, warnings) {
    const n = spots.length;
    const altK = Math.min(2 * k, n - 1);
    const nearest = [];
    // Exact 2D neighbors, maintaining only the first altK candidates in each row.
    for (let i = 0; i < n; i++) {
      const distances = new Float64Array(altK).fill(Infinity);
      const indices = new Int32Array(altK);
      for (let j = 0; j < n; j++) {
        if (i === j) continue;
        const d = (spots[i].x - spots[j].x) ** 2 + (spots[i].y - spots[j].y) ** 2;
        if (d >= distances[altK - 1]) continue;
        let pos = altK - 1;
        while (pos && d < distances[pos - 1]) {
          distances[pos] = distances[pos - 1];
          indices[pos] = indices[pos - 1];
          pos--;
        }
        distances[pos] = d;
        indices[pos] = j;
      }
      nearest.push({distances, indices});
    }
    const cutoff = 2.5 * median(nearest.map(r => Math.sqrt(r.distances[0])));
    const neighbors = spots.map(() => []);
    function edges(count) {
      const unique = new Set();
      for (let i = 0; i < n; i++) {
        const {distances, indices} = nearest[i];
        for (let h = 0; h < count && distances[h] <= cutoff * cutoff; h++) {
          const j = indices[h];
          unique.add(Math.min(i, j) * n + Math.max(i, j));
        }
      }
      return Array.from(unique, code => [Math.floor(code / n), code % n]);
    }
    const links = edges(k), alternate = edges(altK);
    for (const [i, j] of links) {
      neighbors[i].push(j);
      neighbors[j].push(i);
    }
    const membership = new Uint16Array(n);
    let components = 0;
    for (let i = 0; i < n; i++) {
      spots[i].degree = neighbors[i].length;
      if (membership[i]) continue;
      components++;
      membership[i] = components;
      const stack = [i];
      while (stack.length) {
        for (const j of neighbors[stack.pop()]) {
          if (!membership[j]) {
            membership[j] = components;
            stack.push(j);
          }
        }
      }
    }
    const isolates = spots.filter(r => !r.degree).length;
    if (!links.length || !Number.isFinite(cutoff)) throw new Error('无法从坐标建立有效的空间近邻图。');
    if (components > 1) warnings.push('近邻图有 ' + components + ' 个连通分量、' + isolates +
      ' 个孤立位点。置换覆盖整张切片，结果可能反映组织块之间的差异。');
    if (alternate.length === links.length) warnings.push('扩大邻居数后保留的边完全相同，无法评价邻域敏感性。');
    Object.assign(qc, {edges: links.length, altEdges: alternate.length, components, isolates, cutoff, altK});
    return {links, alternate, neighbors, membership};
  }

  function expressionData(input, keep, spots, qc) {
    const n = spots.length;
    const factors = Float64Array.from(spots, r => 10000 / r.total);
    function normalized(g, buffer) {
      const row = input.rows[g];
      for (let i = 0; i < n; i++) {
        const count = row[keep[i]];
        buffer[i] = count ? Math.log1p(count * factors[i]) : 0;
      }
      return buffer;
    }
    const features = [];
    const buffer = new Float64Array(n);
    qc.genes = 0;
    for (let g = 0; g < input.genes.length; g++) {
      normalized(g, buffer);
      let positive = 0, sum = 0, squares = 0;
      for (let i = 0; i < n; i++) {
        if (!buffer[i]) continue;
        positive++;
        sum += buffer[i];
        squares += buffer[i] * buffer[i];
      }
      if (positive < 3) continue;
      qc.genes++;
      const mean = sum / n;
      const variance = squares / n - mean * mean;
      if (variance > 1e-10) features.push({g, gene: input.genes[g], mean, variance, positive});
    }
    features.sort((a, b) => b.variance - a.variance || a.g - b.g);
    if (features.length < 3) throw new Error('质控后可变基因不足，请核对原始矩阵。');
    const expression = Object.create(null);
    function values(f) {
      return expression[f.gene] ??= normalized(f.g, new Float32Array(n));
    }
    function zscore(f) {
      const sd = Math.sqrt(f.variance);
      return Float64Array.from(values(f), v => (v - f.mean) / sd);
    }
    return {features, expression, normalized, values, zscore};
  }

  // Orthonormal subspace iteration followed by a small symmetric Jacobi eigensolve.
  function orthogonalize(vectors) {
    const basis = [];
    for (const v of vectors) {
      for (const u of basis) {
        const projection = dot(u, v);
        for (let i = 0; i < v.length; i++) v[i] -= projection * u[i];
      }
      const norm = Math.sqrt(dot(v, v));
      if (norm < 1e-7) continue;
      for (let i = 0; i < v.length; i++) v[i] /= norm;
      basis.push(v);
    }
    return basis;
  }

  function principalComponents(data, qc, seed) {
    const random = generator(seed);
    const n = qc.spots;
    const genes = data.features.slice(0, 500).map(data.zscore);
    const width = Math.min(14, n - 1, genes.length);
    let basis = orthogonalize(Array.from({length: width}, () =>
      Float64Array.from({length: n}, () => random() - 0.5)));
    function multiply(v) {
      const out = new Float64Array(n);
      for (const row of genes) {
        const scale = dot(row, v);
        for (let i = 0; i < n; i++) out[i] += scale * row[i];
      }
      return out;
    }
    for (let iter = 0; iter < 8; iter++) basis = orthogonalize(basis.map(multiply));
    if (basis.length < 2) throw new Error('表达矩阵的可用主成分少于两个。');
    const matrix = basis.map(v => {
      const product = multiply(v);
      return basis.map(u => dot(u, product));
    });
    function rotate(x, y, i, c, s) {
      const a = x[i], b = y[i];
      x[i] = c * a - s * b;
      y[i] = s * a + c * b;
    }
    for (let pass = 0; pass < 30; pass++) {
      let rotations = 0;
      for (let a = 0; a < basis.length; a++) {
        for (let b = a + 1; b < basis.length; b++) {
          if (Math.abs(matrix[a][b]) < 1e-8) continue;
          const angle = 0.5 * Math.atan2(2 * matrix[a][b], matrix[b][b] - matrix[a][a]);
          const c = Math.cos(angle), s = Math.sin(angle);
          for (let i = 0; i < matrix.length; i++) rotate(matrix[a], matrix[b], i, c, s);
          for (const row of matrix) {
            const x = row[a], y = row[b];
            row[a] = c * x - s * y;
            row[b] = s * x + c * y;
          }
          for (let i = 0; i < n; i++) rotate(basis[a], basis[b], i, c, s);
          rotations++;
        }
      }
      if (!rotations) break;
    }
    const pcs = basis.map((u, j) => ({u, lambda: matrix[j][j]}))
      .filter(pc => pc.lambda > 1e-6).sort((a, b) => b.lambda - a.lambda).slice(0, 10);
    if (pcs.length < 2) throw new Error('表达矩阵的有效秩过低，无法分析空间域。');
    qc.hvg = genes.length;
    qc.pcs = pcs.length;
    qc.variance = pcs.map(pc => pc.lambda / (n * genes.length));
    return pcs.map(({u, lambda}) => u.map(x => x * Math.sqrt(lambda)));
  }

  function identifyDomains(spots, graph, pcs, settings, warnings) {
    const points = spots.map((spot, i) => {
      spot.pc1 = pcs[0][i];
      spot.pc2 = pcs[1][i];
      const neighbors = graph.neighbors[i];
      return pcs.map(v => {
        if (!neighbors.length) return v[i];
        const sum = neighbors.reduce((total, j) => total + v[j], 0);
        return 0.7 * v[i] + 0.3 * sum / neighbors.length;
      });
    });
    const random = generator(settings.seed + 1);
    const k = settings.domains;
    function distance(a, b) {
      let squared = 0;
      for (let j = 0; j < a.length; j++) squared += (a[j] - b[j]) ** 2;
      return squared;
    }
    let best = null;
    for (let attempt = 0; attempt < 8; attempt++) {
      let centers = [points[Math.floor(random() * points.length)]];
      const nearest = new Float64Array(points.length).fill(Infinity);
      while (centers.length < k) {
        let total = 0;
        for (let i = 0; i < points.length; i++) {
          nearest[i] = Math.min(nearest[i], distance(points[i], centers.at(-1)));
          total += nearest[i];
        }
        if (total < 1e-10) throw new Error('可区分表达模式不足，请减少空间域数量。');
        let threshold = random() * total;
        let index = 0;
        while (index < points.length - 1 && (threshold -= nearest[index]) >= 0) index++;
        centers.push(points[index]);
      }
      const labels = new Int32Array(points.length).fill(-1);
      const counts = new Int32Array(k);
      for (let iteration = 0; iteration < 100; iteration++) {
        counts.fill(0);
        const sums = centers.map(() => new Float64Array(pcs.length));
        let changed = false;
        for (let i = 0; i < points.length; i++) {
          let label = 0, min = Infinity;
          for (let d = 0; d < k; d++) {
            const loss = distance(points[i], centers[d]);
            if (loss < min) { min = loss; label = d; }
          }
          if (labels[i] !== label) changed = true;
          labels[i] = label;
          counts[label]++;
          for (let j = 0; j < pcs.length; j++) sums[label][j] += points[i][j];
        }
        if (!changed || counts.includes(0)) break;
        centers = sums.map((row, d) => row.map(x => x / counts[d]));
      }
      if (counts.includes(0)) continue;
      const loss = points.reduce((sum, p, i) => sum + distance(p, centers[labels[i]]), 0);
      if (!best || loss < best.loss) best = {loss, labels, counts};
    }
    if (!best) throw new Error('空间域划分产生空域，请减少空间域数量。');
    const {labels, counts} = best;
    const domains = Array.from(counts, (n, d) => {
      const subset = spots.filter((r, i) => labels[i] === d);
      const mean = field => subset.reduce((sum, r) => sum + r[field], 0) / n;
      const domain = 'D' + (d + 1);
      for (const spot of subset) spot.domain = domain;
      if (n < 10) warnings.push(domain + ' 仅有 ' + n + ' 个位点，标记及邻接估计可能不稳定。');
      return {domain, n, fraction: n / spots.length, meanTotal: mean('total'), meanGenes: mean('genes'),
        meanMito: subset[0].mito == null ? null : mean('mito')};
    });
    return {labels, domains};
  }

  function markerSummary(data, labels, domains) {
    const n = labels.length;
    const means = new Float64Array(domains.length);
    const detections = new Int32Array(domains.length);
    const buffer = new Float64Array(n);
    const ranked = domains.map(() => []);
    function summarize(f) {
      data.normalized(f.g, buffer);
      means.fill(0);
      detections.fill(0);
      for (let i = 0; i < n; i++) {
        if (buffer[i] > 0) {
          means[labels[i]] += buffer[i];
          detections[labels[i]]++;
        }
      }
    }
    for (const f of data.features) {
      summarize(f);
      for (let d = 0; d < domains.length; d++) {
        const {domain, n: count} = domains[d];
        const pct = 100 * detections[d] / count;
        if (pct < 10) continue;
        const mean = means[d] / count;
        const otherMean = (n * f.mean - means[d]) / (n - count);
        const delta = mean - otherMean;
        if (delta <= 0) continue;
        const otherPct = 100 * (f.positive - detections[d]) / (n - count);
        ranked[d].push({gene: f.gene, domain, mean, otherMean, delta, pct, otherPct});
      }
    }
    const markers = ranked.flatMap(rows => rows.sort((a, b) => b.delta - a.delta).slice(0, 20));
    const selected = new Set(markers.map(r => r.gene));
    const markerProfiles = [];
    for (const f of data.features) {
      if (!selected.has(f.gene)) continue;
      data.values(f);
      summarize(f);
      domains.forEach(({domain, n: count}, d) => {
        markerProfiles.push({gene: f.gene, domain, mean: means[d] / count, pct: 100 * detections[d] / count});
      });
    }
    return {markers, markerProfiles};
  }

  function programSummary(data, labels, domains) {
    const panels = [], panelAudit = [], activity = [], scores = {};
    const byName = new Map();
    for (const f of data.features) {
      const symbol = f.gene.toUpperCase();
      if (!byName.has(symbol)) byName.set(symbol, f);
    }
    for (const [name, ids] of Object.entries(programs)) {
      const members = ids.map(id => byName.get(id)).filter(Boolean);
      const audit = {
        name, requested: ids.join(', '), matched: members.map(f => f.gene).join(', '),
        coverage: members.length, size: ids.length, status: 'Insufficient coverage'
      };
      panelAudit.push(audit);
      if (members.length < 3) continue;
      const score = new Float32Array(labels.length);
      for (const f of members) {
        const z = data.zscore(f);
        for (let i = 0; i < z.length; i++) score[i] += z[i] / members.length;
      }
      if (dot(score, score) / score.length < 1e-10) {
        audit.status = 'Insufficient variation';
        continue;
      }
      audit.status = 'Scored';
      scores[name] = score;
      panels.push({name, genes: audit.matched, size: ids.length, coverage: members.length});
      domains.forEach(({domain, n}, d) => {
        const sum = score.reduce((total, x, i) => total + (labels[i] === d ? x : 0), 0);
        activity.push({domain, name, mean: sum / n});
      });
    }
    return {activity, scores, panels, panelAudit};
  }

  function adjust(rows) {
    const sorted = rows.filter(r => Number.isFinite(r.p)).sort((a, b) => a.p - b.p);
    let q = 1;
    for (let i = sorted.length - 1; i >= 0; i--) {
      q = Math.min(q, sorted[i].p * sorted.length / (i + 1));
      sorted[i].padj = q;
    }
  }

  function adjacencyTests(domains, labels, graph) {
    const n = labels.length;
    const classes = domains.length;
    const pairs = [];
    const key = new Uint16Array(classes * classes);
    for (let a = 0; a < classes; a++) {
      for (let b = a; b < classes; b++) {
        const numerator = a === b ? domains[a].n * (domains[a].n - 1) : 2 * domains[a].n * domains[b].n;
        const expected = graph.links.length * numerator / (n * (n - 1));
        key[a * classes + b] = key[b * classes + a] = pairs.length;
        pairs.push({a: domains[a].domain, b: domains[b].domain, expected});
      }
    }
    const counts = new Int32Array(pairs.length);
    const shuffledLabels = new Int32Array(n);
    const lo = Int32Array.from(graph.links, edge => edge[0]);
    const hi = Int32Array.from(graph.links, edge => edge[1]);
    function count(order) {
      counts.fill(0);
      for (let i = 0; i < n; i++) shuffledLabels[i] = order ? labels[order[i]] : labels[i];
      for (let e = 0; e < lo.length; e++) counts[key[shuffledLabels[lo[e]] * classes + shuffledLabels[hi[e]]]]++;
    }
    count();
    pairs.forEach((r, i) => {
      r.observed = counts[i];
      r.ratio = r.expected > 0 ? r.observed / r.expected : null;
    });
    const sums = new Float64Array(pairs.length), squares = new Float64Array(pairs.length);
    const extreme = new Int32Array(pairs.length);
    return {
      collect(order) {
        count(order);
        pairs.forEach((r, i) => {
          sums[i] += counts[i];
          squares[i] += counts[i] ** 2;
          if (Math.abs(counts[i] - r.expected) >= Math.abs(r.observed - r.expected) - 1e-10) extreme[i]++;
        });
      },
      finish(B) {
        pairs.forEach((r, i) => {
          const sd = Math.sqrt(Math.max(0, (squares[i] - sums[i] ** 2 / B) / (B - 1)));
          r.z = sd ? (r.observed - r.expected) / sd : null;
          r.p = (extreme[i] + 1) / (B + 1);
        });
        adjust(pairs);
        return pairs;
      }
    };
  }

  function permutationTests(data, graph, labels, domains, programs, settings, testGenes, progress) {
    const n = labels.length;
    const B = settings.permutations;
    const moran = [];
    const {panels, scores} = programs;
    const random = generator(settings.seed + 2);
    const indices = Int32Array.from({length: n}, (_, i) => i);
    const left = Int32Array.from(graph.links, edge => edge[0]);
    const right = Int32Array.from(graph.links, edge => edge[1]);
    const jobs = [];
    const adjacency = adjacencyTests(domains, labels, graph);
    const requested = testGenes ? new Set(testGenes) : null;

    // With binary symmetric weights each undirected edge contributes twice
    // to both the numerator and total weight. Include isolates in n and variance.
    function crossProducts(x) {
      let sum = 0;
      for (let j = 0; j < left.length; j++) sum += x[left[j]] * x[right[j]];
      return sum;
    }
    function add(row, values, sensitivity) {
      const x = centered(values);
      const scale = n / dot(x, x);
      const observed = crossProducts(x);
      row.I = observed * scale / left.length;
      if (sensitivity) {
        let alt = 0;
        for (const [i, j] of graph.alternate) alt += x[i] * x[j];
        row.altI = alt * scale / graph.alternate.length;
      }
      jobs.push({x, row, observed, extreme: 0});
    }
    for (let i = 0; i < data.features.length; i++) {
      const f = data.features[i];
      if (requested ? !requested.has(f.gene) : i >= 120) continue;
      const row = {gene: f.gene, rank: i + 1};
      add(row, data.values(f), true);
      moran.push(row);
    }
    for (const panel of panels) add(panel, scores[panel.name], false);
    if ((jobs.length + 1) * B * left.length > 12e9) {
      throw new Error('置换运算量超出浏览器限制。请减少置换次数或邻居数量。');
    }
    const shuffled = new Float64Array(n);
    const update = Math.ceil(B / 20);
    for (let b = 0; b < B; b++) {
      for (let i = n - 1; i > 0; i--) {
        const j = Math.floor(random() * (i + 1));
        const old = indices[i];
        indices[i] = indices[j];
        indices[j] = old;
      }
      adjacency.collect(indices);
      for (const job of jobs) {
        for (let i = 0; i < n; i++) shuffled[i] = job.x[indices[i]];
        if (crossProducts(shuffled) >= job.observed - 1e-10 * Math.max(1, Math.abs(job.observed))) job.extreme++;
      }
      if ((b + 1) % update === 0 || b + 1 === B) progress('空间自相关与邻接置换 · ' + (b + 1) + ' / ' + B);
    }
    for (const job of jobs) job.row.p = (job.extreme + 1) / (B + 1);
    for (const rows of [moran, panels]) {
      adjust(rows);
      rows.sort((a, b) => a.padj - b.padj || b.I - a.I);
    }
    return {moran, adjacency: adjacency.finish(B)};
  }

  // Component fixed effects are absorbed before estimating common technical slopes.
  // This is a descriptive re-estimate on the original graph, without re-testing.
  function residualSensitivity(moran, expression, spots, graph, qc) {
    const {membership, links} = graph;
    const n = spots.length;
    const sizes = new Uint32Array(qc.components + 1);
    for (const component of membership) sizes[component]++;
    function withinComponent(x) {
      const sums = new Float64Array(sizes.length);
      for (let i = 0; i < n; i++) sums[membership[i]] += x[i];
      return Float64Array.from(x, (value, i) => value - sums[membership[i]] / sizes[membership[i]]);
    }

    const depth = withinComponent(spots.map(r => Math.log1p(r.total)));
    const mito = qc.mitoAvailable ? withinComponent(spots.map(r => r.mito)) : null;
    const basis = orthogonalize(mito ? [depth, mito] : [depth]);
    qc.residualDF = n - qc.components - basis.length;
    for (const row of moran) {
      const x = expression[row.gene];
      const residual = withinComponent(x);
      for (const vector of basis) {
        const slope = dot(vector, residual);
        for (let i = 0; i < n; i++) residual[i] -= slope * vector[i];
      }
      const total = centered(x);
      const ss = dot(residual, residual);
      row.residualI = null;
      if (qc.residualDF < 1 || ss <= 1e-12 * dot(total, total)) continue;
      let sum = 0;
      for (const [i, j] of links) sum += residual[i] * residual[j];
      row.residualI = n * sum / (links.length * ss);
    }
    function covariate(term, vector) {
      const used = basis.includes(vector);
      const reason = !vector ? 'Unavailable' : used ? 'Pooled linear slope' : 'Constant or collinear';
      return {term, used, rank: Number(used), reason};
    }
    return [
      {term: 'Graph components', used: true, rank: qc.components, reason: 'One intercept per component'},
      covariate('log1p(total counts)', depth),
      covariate('Mitochondrial percentage', mito)
    ];
  }

  scope.analyzeSpatial = function (input, options = {}, progress = () => {}) {
    const settings = settingsFor(options);
    const warnings = [];
    progress('核对原始计数与空间坐标 · 位点质控');
    const {qc, keep, spots, excluded} = qualityControl(input, settings, warnings);
    progress('构建切片近邻图 · 检查组织间隙');
    const graph = spatialGraph(spots, settings.k, qc, warnings);
    progress('按位点归一化 · 计算高变基因与主成分');
    const data = expressionData(input, keep, spots, qc);
    const pcs = principalComponents(data, qc, settings.seed);
    const hvg = data.features.slice(0, qc.hvg).map(({gene, mean, variance, positive}, i) =>
      ({gene, rank: i + 1, mean, variance, positive}));
    progress('空间域划分 · 比较区域表达及标记检出率');
    const {labels, domains} = identifyDomains(spots, graph, pcs, settings, warnings);
    qc.domains = domains.length;
    const markers = markerSummary(data, labels, domains);
    const panelData = programSummary(data, labels, domains);
    if (!panelData.panels.length) warnings.push('表达面板未达到最低覆盖或变异要求。请检查是否使用基因符号。');
    if (!markers.markers.length) warnings.push('当前空间域未找到达标的正向标记。');
    const statistics = permutationTests(data, graph, labels, domains, panelData, settings, options.testGenes, progress);
    const residualAudit = residualSensitivity(statistics.moran, data.expression, spots, graph, qc);
    return {
      source: input.source, settings, qc, warnings, spots, excluded, domains, hvg, links: graph.links, residualAudit,
      expression: data.expression, ...markers, ...panelData, ...statistics
    };
  };
})(typeof self === 'undefined' ? globalThis : self);
