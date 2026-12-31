// GEO supplementary files are read in this worker, one tissue section at a time.
'use strict';
self.SpatialGeo = (() => {
  const ncbi = 'https://ftp.ncbi.nlm.nih.gov/geo/';
  const decoder = new TextDecoder();
  const maxBytes = 360 * 1024 * 1024;
  const fail = message => { throw new Error(message); };
  const clean = s => String(s ?? '').replace(/\0/g, '').trim().replace(/^"|"$/g, '').trim();
  const directory = id => ncbi + (id.startsWith('GSM') ? 'samples/' : 'series/') +
    id.slice(0, -3) + 'nnn/' + id + '/';
  const base = name => name.split('/').pop();
  const table = /\.(?:txt|csv|tsv)(?:\.gz)?$/i;
  const archive = /\.(?:tar(?:\.gz)?|tgz|zip)$/i;

  async function bytesOf(stream, limit) {
    const reader = stream.getReader();
    const parts = [];
    let length = 0;
    for (;;) {
      const {value, done} = await reader.read();
      if (done) break;
      length += value.length;
      if (length > limit) {
        await reader.cancel();
        fail('单个文件超过当前浏览器读取上限，请换用较小的切片。');
      }
      parts.push(value);
    }
    const result = new Uint8Array(length);
    let offset = 0;
    for (const part of parts) {
      result.set(part, offset);
      offset += part.length;
    }
    return result;
  }

  async function request(url, limit = maxBytes) {
    if (!url.startsWith(ncbi)) fail('数据文件必须来自 GEO。');
    const response = await fetch(url, {credentials: 'omit', signal: AbortSignal.timeout(180000)});
    if (!response.ok) fail('GEO 请求失败（HTTP ' + response.status + '）' + base(url));
    if (+response.headers.get('Content-Length') > limit) fail('GEO 文件过大，请选择其他切片。');
    return bytesOf(response.body, limit);
  }

  async function unpack(data, limit = maxBytes) {
    if (data[0] !== 31 || data[1] !== 139) return data;
    const stream = new Blob([data]).stream().pipeThrough(new DecompressionStream('gzip'));
    return bytesOf(stream, limit);
  }

  function metadata(data, result, samples, files) {
    const fields = new Map();
    for (const line of decoder.decode(data).split(/\r?\n/)) {
      if (!line.trim()) continue;
      if (!line.startsWith('!') || line.startsWith('!series_matrix_table_begin')) break;
      const [tag, ...values] = line.split('\t').map(clean);
      if (tag === '!Series_title') result.title = values[0];
      if (tag === '!Series_pubmed_id' && !result.pmid && /^\d+$/.test(values[0])) result.pmid = values[0];
      if (tag.startsWith('!Sample_')) fields.set(tag, values);
      if (/^!(Sample|Series)_supplementary_file/.test(tag)) {
        for (const value of values) {
          const url = value.replace(/^ftp:/, 'https:');
          if (url.startsWith(ncbi)) files.set(decodeURIComponent(base(url)), url);
        }
      }
    }
    fields.get('!Sample_geo_accession')?.forEach((gsm, i) => {
      samples.set(gsm, {
        name: fields.get('!Sample_title')?.[i],
        species: fields.get('!Sample_organism_ch1')?.[i]
      });
    });
  }

  function positionName(name) {
    return table.test(name) && /tissue[_-]?positions?|coordinates?|spot[_-]?(?:pos|loc|data.selection)|(?:^|[_.-])(?:spatial|coords|positions?)\./i.test(base(name));
  }
  function sectionFiles(names) {
    const coords = names.filter(positionName);
    if (coords.length !== 1) return;
    const h5 = names.filter(name => /\.(?:h5|hdf5)(?:\.gz)?$/i.test(name))
      .sort((a,b) => Number(/filtered/i.test(b)) - Number(/filtered/i.test(a)));
    if (h5.length === 1 || h5.filter(n => /filtered/i.test(n)).length === 1) {
      return {format:'10x H5', files:[coords[0], h5[0]]};
    }
    const matrix = names.filter(name => /\.mtx(?:\.gz)?$/i.test(name));
    const features = names.filter(name => table.test(name) && /(?:features|genes)\./i.test(name));
    const barcodes = names.filter(name => table.test(name) && /barcodes\./i.test(name));
    if (matrix.length === 1 && features.length === 1 && barcodes.length === 1) {
      return {format:'10x MTX', files:[coords[0], matrix[0], features[0], barcodes[0]]};
    }
    const counts = names.filter(name => table.test(name) && name !== coords[0] &&
      /counts?|expression|matrix|stdata/i.test(name) && !/normalized|log2|TPM|FPKM|scaled/i.test(name));
    if (counts.length === 1) return {format:'Counts', files:[coords[0], counts[0]]};
  }

  function listSections(result, samples, files) {
    const groups = new Map();
    for (const name of files.keys()) {
      const id = name.match(/^GSM\d+/i)?.[0] || result.id;
      if (!groups.has(id)) groups.set(id, []);
      groups.get(id).push(name);
    }
    for (const [id, names] of groups) {
      let match = sectionFiles(names);
      if (!match) {
        const packages = names.filter(n => archive.test(n) && /visium|spatial|spaceranger/i.test(n)
          && !/(?:^|[_-])images?\b/i.test(n));
        if (packages.length !== 1) continue;
        const combined = sectionFiles([...names, 'tissue_positions.csv']);
        if (id === result.id && groups.size > 1 && !combined) continue;
        match = combined ? {format:combined.format, files:[packages[0], ...combined.files.slice(1)]}
          : {format:'Archive', files:packages};
      }
      const sample = samples.get(id);
      const label = id + (sample?.name ? ' · ' + sample.name : '');
      result.sections.push({id, label, species:sample?.species || '', ...match, urls:match.files.map(n => files.get(n))});
    }
    result.sections.sort((a,b) => a.id.localeCompare(b.id,'en',{numeric:true}));
  }

  async function discover(gse, progress = () => {}) {
    const id = clean(gse).toUpperCase();
    if (!/^GSE\d{1,9}$/.test(id)) fail('请使用 GSE 开头的数字编号。');
    const result = {id, title:id, pmid:'', sections:[]};
    const samples = new Map();
    const files = new Map();
    const root = directory(id);
    progress('正在核对 ' + id + ' 样本信息与空间坐标');
    const matrixPath = root + 'matrix/';
    const extra = request(root + 'suppl/filelist.txt', 8e6).catch(() => null);
    const index = decoder.decode(await request(matrixPath));
    const matrices = Array.from(index.matchAll(/href="(GSE\d+(?:-GPL\d+)?_series_matrix\.txt\.gz)"/gi), m => m[1]);
    // The sample URLs point to individual members of GSE_RAW.tar, avoiding a multi-GB archive transfer.
    const parsed = await Promise.allSettled(matrices.map(async filename => {
      const data = await request(matrixPath + filename, 12e6);
      metadata(await unpack(data, 36e6), result, samples, files);
    }));
    const listing = await extra;
    if (listing) {
      for (const line of decoder.decode(listing).split(/\r?\n/)) {
        const [kind, name] = line.split('\t');
        if (kind !== 'File' || !name || name.includes('/') || files.has(name)) continue;
        const owner = name.match(/^GSM\d+/)?.[0] || id;
        files.set(name, directory(owner) + 'suppl/' + encodeURIComponent(name));
      }
    }
    listSections(result, samples, files);
    if (!result.sections.length) {
      if (!files.size && parsed.length && parsed.every(x => x.status === 'rejected')) throw parsed[0].reason;
      fail(id + ' 未找到可成对读取的切片计数矩阵与坐标。请核对 GEO 文件，当前支持 10x H5、MTX 或计数表及对应位置表。');
    }
    return result;
  }

  function parsePositions(data) {
    const lines = decoder.decode(data).trim().split(/\r?\n/);
    const delimiter = lines[0].includes('\t') ? '\t' : ',';
    const split = line => line.split(delimiter).map(clean);
    const first = split(lines[0]);
    const header = first.map(s => s.toLowerCase().replace(/[\s.]+/g,'_'));
    let id = header.findIndex(s => /^(barcode|spot_?id|spot|id|cell_?id)$/.test(s));
    let inside = header.indexOf('in_tissue');
    let x = header.indexOf('pxl_col_in_fullres');
    let y = header.indexOf('pxl_row_in_fullres');
    let scale = 'full-resolution pixels';
    let start = 1;
    // Older ST releases supply an x/y spot selection and corrected image coordinates.
    const selection = id < 0 && ['x','y','pixel_x','pixel_y'].every(s => header.includes(s));
    if (selection) {
      id = header.indexOf('x');
      x = header.indexOf('pixel_x');
      y = header.indexOf('pixel_y');
    } else if (x < 0 || y < 0) {
      if (first.length === 6 && /^[01]$/.test(first[1]) && first.slice(2).every(s => s && Number.isFinite(+s))) {
        [id,inside,x,y,start] = [0,1,5,4,0];
      } else {
        x = header.findIndex(s => /^(?:x|x_?coord(?:inate)?|imagecol|pixel_x|pxl_col)$/.test(s));
        y = header.findIndex(s => /^(?:y|y_?coord(?:inate)?|imagerow|pixel_y|pxl_row)$/.test(s));
        scale = 'source coordinates';
        if (x < 0 || y < 0) {
          x = header.indexOf('array_col');
          y = header.indexOf('array_row');
          scale = 'array coordinates';
        }
      }
    }
    if (id < 0 && x > 0 && y > 0) id = 0;
    if (Math.min(id,x,y) < 0 || id === x || id === y) fail('无法确认坐标表的条码和横纵坐标字段。');
    const positions = new Map();
    let inTissue = 0;
    for (const line of lines.slice(start)) {
      if (!line.trim()) continue;
      const row = split(line);
      const key = selection ? row[id] + 'x' + row[header.indexOf('y')] : row[id];
      if (!key || positions.has(key)) fail('空间坐标表存在空白或重复条码。');
      if (inside >= 0 && /^(?:0|false)$/i.test(row[inside])) {
        positions.set(key, null);
        continue;
      }
      if (inside >= 0 && !/^(?:1|true)$/i.test(row[inside])) fail('无法识别组织内标记。');
      if (!row[x] || !row[y] || !Number.isFinite(+row[x]) || !Number.isFinite(+row[y])) fail('组织内位置表含缺失或无效坐标。');
      // Visium staggered array rows are sqrt(3) column units apart.
      positions.set(key, {id:key, x:+row[x], y:+row[y] * (scale === 'array coordinates' ? Math.sqrt(3) : 1)});
      inTissue++;
    }
    return {positions, scale, inTissue, selection};
  }

  function builder(coords, features, barcodes) {
    const {positions,scale,inTissue} = coords;
    const spots = [];
    const seen = new Set();
    const columns = Int32Array.from(barcodes, raw => {
      const key = clean(raw);
      const spot = positions.get(key);
      if (spot === undefined && coords.selection) return -1;
      if (spot === undefined) fail('表达矩阵条码缺少匹配的空间坐标：' + key);
      if (spot === null) return -1;
      if (seen.has(key)) fail('表达矩阵含重复条码。');
      seen.add(key);
      return spots.push(spot) - 1;
    });
    if (!spots.length || spots.length > 12000 || spots.length * features.length > 400e6) {
      fail('组织内匹配点为空或矩阵超出浏览器处理范围。请改选切片。');
    }
    const names = new Map();
    const rows = [];
    const zeros = new Float32Array(spots.length);
    const indices = Int32Array.from(features, ([id, symbol, type]) => {
      if (type && clean(type) !== 'Gene Expression') return -1;
      const name = clean(symbol) || clean(id);
      if (!name) fail('计数矩阵包含空基因名。');
      if (!names.has(name)) names.set(name, rows.push(zeros) - 1);
      return names.get(name);
    });
    function add(i,j,value) {
      const row = indices[i];
      const col = columns[j];
      if (row === undefined || col === undefined) fail('矩阵稀疏索引越界。');
      if (row < 0 || col < 0 || value === 0) return;
      if (!Number.isSafeInteger(value) || value < 0) fail('需要非负整数计数，请核对矩阵类型。');
      if (rows[row] === zeros) rows[row] = new Float32Array(spots.length);
      rows[row][col] += value;
    }
    const result = {
      spots, rows, genes:Array.from(names.keys()), scale, inTissue,
      matrixSpots:barcodes.length, featureCount:features.length
    };
    return {add, result};
  }

  function readH5(data, coords) {
    if (!self.hdf5) importScripts('jsfive-0.4.0.js');
    const file = new self.hdf5.File(data.buffer);
    if (!file.keys.includes('matrix')) fail('H5 缺少 10x /matrix 数据组，当前支持标准 10x H5。');
    const get = path => file.get('matrix/' + path).value;
    const [ng,nb] = get('shape');
    const symbols = get('features/name');
    const ids = get('features/id');
    const types = file.get('matrix/features').keys.includes('feature_type') ? get('features/feature_type') : [];
    const barcodes = get('barcodes');
    if (symbols.length !== ng || barcodes.length !== nb) fail('H5 数据维度与基因或条码不一致。');
    const features = symbols.map((name,i) => [ids[i], name, types[i]]);
    const {add, result} = builder(coords, features, barcodes);
    const indptr = get('indptr');
    if (indptr.length !== nb+1 || indptr[0] !== 0 || indptr[nb] > 35e6) fail('H5 压缩列索引异常或矩阵过大。');
    const index = get('indices');
    const counts = get('data');
    if (counts.length !== index.length || indptr[nb] !== index.length) fail('H5 数据长度不符。');
    for (let j = 0; j < nb; j++) {
      if (indptr[j] > indptr[j+1]) fail('H5 压缩列索引异常。');
      for (let p = indptr[j]; p < indptr[j+1]; p++) add(index[p], j, counts[p]);
    }
    return result;
  }

  function readMTX(data, features, barcodes, coords) {
    const lines = input => decoder.decode(input).trimEnd().split(/\r?\n/);
    const genes = lines(features).map(s => s.split('\t'));
    const ids = lines(barcodes).map(s => s.split('\t')[0]);
    const {add, result} = builder(coords, genes, ids);
    const header = decoder.decode(data.subarray(0, 100));
    if (!/^%%MatrixMarket matrix coordinate (?:integer|real) general/i.test(header)) {
      fail('需要 Matrix Market 的基因 × 条码稀疏计数格式。');
    }
    // Scan bytes directly to avoid millions of JS strings for large triplet matrices.
    let p = 0;
    while (data[p] === 37) {
      while (p < data.length && data[p] !== 10) p++;
      p++;
    }
    function number() {
      while (data[p] <= 32) p++;
      const start = p;
      let value = 0;
      while (data[p] >= 48 && data[p] <= 57) value = value * 10 + data[p++] - 48;
      if (data[p] > 32) {
        while (data[p] > 32) p++;
        value = Number(decoder.decode(data.subarray(start, p)));
      }
      if (p === start || !Number.isSafeInteger(value)) fail('MTX 含非整数或记录不完整。');
      return value;
    }
    const ng = number(), nb = number(), count = number();
    if (ng !== genes.length || nb !== ids.length || count < 0) fail('MTX 维度与基因或条码表不一致。');
    for (let r = 0; r < count; r++) add(number()-1, number()-1, number());
    while (data[p] <= 32) p++;
    if (p !== data.length) fail('MTX 记录数与声明不符。');
    return result;
  }

  function readCounts(data, coords) {
    const text = decoder.decode(data).trimEnd();
    const end = text.indexOf('\n');
    if (end < 0) fail('计数表没有数据行。');
    const header = text.slice(0, end);
    const delimiter = header.includes('\t') ? '\t' : ',';
    const columns = header.split(delimiter).map(clean);
    const ids = [];
    for (let p = end+1; p < text.length;) {
      const next = text.indexOf(delimiter, p);
      if (next < p) fail('计数表行格式异常。');
      ids.push(clean(text.slice(p,next)));
      const newline = text.indexOf('\n', next);
      if (newline < 0) break;
      p = newline+1;
    }
    const bySpot = ids.some(id => coords.positions.has(id));
    const width = text.slice(end+1, text.indexOf('\n',end+1)).split(delimiter).length;
    if (columns.length === width) columns.shift();
    const genes = (bySpot ? columns : ids).map(id => [id]);
    const {add, result} = builder(coords, genes, bySpot ? ids : columns);
    let p = end+1;
    for (let i=0; i<ids.length; i++) {
      const next = text.indexOf('\n', p);
      if (!bySpot || coords.positions.get(ids[i])) {
        const row = text.slice(p, next < 0 ? text.length : next).split(delimiter);
        if (row.length !== columns.length+1) fail('计数表行长度不一致。');
        for (let j=0; j<columns.length; j++) {
          const value = Number(clean(row[j+1]) || NaN);
          if (bySpot) add(j,i,value);
          else add(i,j,value);
        }
      }
      p = next+1;
    }
    return result;
  }

  async function fromArchive(name, data, positionsOnly) {
    const members = new Map();
    if (/\.zip$/i.test(name)) {
      const zip = await self.JSZip.loadAsync(data);
      zip.forEach((path, item) => {
        if (!item.dir && !path.includes('__MACOSX')) {
          members.set(path, () => item.async('uint8array'));
        }
      });
    } else {
      // TAR is scanned in memory. Paths are labels only and never written to disk.
      for (let offset = 0; offset + 512 <= data.length;) {
        const path = decoder.decode(data.subarray(offset, offset+100)).split('\0')[0];
        if (!path) break;
        const size = parseInt(decoder.decode(data.subarray(offset+124, offset+136)), 8);
        const start = offset + 512;
        if (!Number.isSafeInteger(size) || size < 0 || start+size > data.length) fail('TAR 切片包不完整。');
        if (size && (data[offset+156] === 48 || data[offset+156] === 0)) {
          if (members.has(path)) fail('TAR 内存在同名文件，无法确认所属切片。');
          members.set(path, () => data.slice(start, start+size));
        }
        offset = start + Math.ceil(size/512)*512;
      }
    }
    const paths = Array.from(members.keys()).filter(path => !/raw_feature_bc_matrix/i.test(path) && !base(path).startsWith('._'));
    if (positionsOnly) {
      const matches = paths.filter(positionName);
      if (matches.length !== 1) fail('切片包内没有唯一匹配的坐标表。');
      return unpack(await members.get(matches[0])());
    }
    const match = sectionFiles(paths);
    if (!match) fail('切片包内没有唯一匹配的矩阵与坐标表。');
    const inputs = await Promise.all(match.files.map(async file => unpack(await members.get(file)())));
    return {...match, data:inputs};
  }

  async function load(study, section, progress = () => {}) {
    if (typeof section === 'string') section = study.sections.find(s => s.id === section);
    if (!section) fail('请选择切片。');
    progress('正在下载 ' + section.id + ' 的空间坐标和表达计数');
    let {files,urls,format} = section;
    let data = await Promise.all(urls.map(async url => unpack(await request(url))));
    if (format === 'Archive') {
      const contents = await fromArchive(files[0], data[0]);
      ({files,format,data} = contents);
    } else if (archive.test(files[0])) data[0] = await fromArchive(files[0], data[0], true);
    progress('正在匹配 ' + format + ' 表达条码与组织内坐标');
    const coords = parsePositions(data[0]);
    let result;
    if (format === '10x H5') result = readH5(data[1], coords);
    else if (format === '10x MTX') result = readMTX(data[1], data[2], data[3], coords);
    else result = readCounts(data[1], coords);
    return {...result, source:files.join('; '), urls, format};
  }

  return {discover, load};
})();
