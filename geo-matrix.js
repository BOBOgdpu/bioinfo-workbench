'use strict';

// Series metadata and expression columns often use different identifiers.
// Only explicit, unique matches are eligible for automatic assignment.
const GeoMatrix = (() => {
  const clean = value => String(value ?? '').trim().replace(/^"|"$/g,'').trim();
  const key = value => clean(value).normalize('NFKC').toUpperCase().replace(/[\s._-]+/g,'_');
  const unique = values => [...new Set(values.filter(Boolean))];
  const control = /^(?:normal|non[- ]?tumou?r|adjacent.*normal|.*for control\)|control|ctrl|ctl|con|healthy|mock|vehicle|untreated|unaffected|non[- ]?failing|wild[- ]?type|wt|baseline|sham|对照|正常)(?:[ _.-]|$)/i;

  function combine(records) {
    const ids = unique(records.flatMap(r => r.ids));
    const local = new Set(ids);
    const titles = new Map(), aliases = new Map(), columns = new Map();
    const platforms = unique(records.flatMap(r => r.platforms));
    const add = (field,id,value) => {
      if (!value) return;
      if (!columns.has(field)) columns.set(field,new Map());
      columns.get(field).set(id,value);
    };
    for (const r of records) {
      r.ids.forEach((id,i) => {
        titles.set(id,r.titles[i] || id);
        for (const [label,values] of r.metadata) add(label,id,values[i]);
        if (platforms.length > 1) add('platform',id,r.samplePlatforms[i]);
        aliases.set(id,r.aliases[i].slice());
      });
    }
    // A reanalysis may provide the GSM crosswalk only in the study design.
    // Do not infer accessions from sample order or a range of GSM numbers.
    for (const r of records) {
      for (const [alias,id] of r.crosswalk) {
        if (!aliases.has(id)) {
          ids.push(id);
          aliases.set(id,[]);
          titles.set(id,alias);
        }
        aliases.get(id).push(alias);
        add('design alias',id,alias);
      }
    }
    const meta = {
      ids, local, platforms, titles:ids.map(id => titles.get(id)),
      metadata:new Map(Array.from(columns,([field,values]) => [field,ids.map(id => values.get(id) || '')])),
      organism:unique(records.map(r => r.organism)).join(', '),
      types:unique(records.flatMap(r => r.types)),
      strategies:unique(records.flatMap(r => r.strategies)),
      title:records[0]?.title || ''
    };
    const exact = new Map(), normalized = new Map();
    function index(map,label,id) {
      if (label) map.set(label,map.has(label) && map.get(label)!==id ? null : id);
    }
    for (const id of ids) {
      const title = titles.get(id) || '';
      const embedded = [...title.matchAll(/\[([A-Za-z0-9._-]*\d[A-Za-z0-9._-]*)\]/g)].map(m=>m[1]);
      const specimen = title.replace(/[._ -]+(?:bulk[._ -]?)?rna[._ -]?seq$/i,'');
      for (const alias of [id,title,specimen,...embedded,...aliases.get(id)]) {
        const name = clean(alias);
        if (!name || /^(na|n\/a|none|unknown|missing|null|-+)$/i.test(name)) continue;
        index(exact,name,id);
        index(normalized,key(name),id);
      }
    }
    const markers = new Map(ids.map((id,i) => [id,new Set([...meta.metadata]
      .filter(([label]) => /(^source_name|group|status|disease|tissue|condition|treatment|phenotype)/i.test(label))
      .map(([,values]) => key(values[i])).filter(Boolean))]));
    meta.resolve = label => {
      const name = clean(label);
      if (local.has(name) || /^GSM\d+$/.test(name) && aliases.has(name)) return name;
      if (exact.has(name)) return exact.get(name);
      const base = key(name);
      if (normalized.has(base)) return normalized.get(base);
      const gsm = name.match(/(?:^|[^A-Z0-9])(GSM\d+)(?!\d)/ig) || [];
      if (gsm.length === 1) {
        const id = gsm[0].toUpperCase().match(/GSM\d+/)[0];
        if (aliases.has(id)) return id;
      }
      const stripped = base.replace(/^X(?=\d)/,'').replace(/_(?:(?:SORTED|ALIGNED)_)?(?:BAM|SAM|COUNTS?|READS?|FPKM|TPM|RPKM)$/,'');
      if (normalized.has(stripped)) return normalized.get(stripped);
      // A suffix such as ".normal" can be removed only when confirmed by
      // that specific sample's metadata. Never match an arbitrary prefix.
      const last = stripped.lastIndexOf('_');
      if (last > 0) {
        const id = normalized.get(stripped.slice(0,last));
        if (id && markers.get(id).has(stripped.slice(last+1))) return id;
      }
      return null;
    };
    return meta;
  }

  function binary(values) {
    const labels = unique(values);
    return labels.length === 2 && labels.every(label => values.filter(x => x === label).length >= 2)
      && values.every(x => x && !/^(?:na|n\/a|unknown|missing|none|null|-)$/i.test(x));
  }

  function prefixes(names) {
    const labels = names.map(name => clean(name).match(/^([^\d\s_.-]+)(?=[\d\s_.-])/)?.[1] || '');
    const canonical = new Map();
    const values = labels.map(label => {
      if (!canonical.has(key(label))) canonical.set(key(label),label);
      return canonical.get(key(label));
    });
    if (binary(values) && unique(values).filter(v => control.test(v)).length === 1) return values;
    return null;
  }

  function suggestGroup(options,names) {
    const combined = options.find(m => m.label==='Cell type × population doublings');
    if (combined) return combined;
    const fields = options.filter(m => binary(m.values));
    const priorities = [
      /^(?:group|group name|disease(?: state| status)?|affected status(?: \(disease state\))?|diagnosis|phenotype|condition|experimental group|sample group|case.control|tumou?r status|disease type|tumou?r\/non[- ]?tumou?r)$/i,
      /^(?:treatment|treatment group|stimulus|genotype|tissue type|sample type|tissue|source name ch1)$/i
    ];
    for (const pattern of priorities) {
      const choices = fields.filter(f => pattern.test(f.label.replace(/_/g,' ')));
      if (!choices.length) continue;
      const first = choices[0].values;
      // Do not choose among independent experimental factors automatically.
      if (choices.some(m => m.values.some((v,i) => (v===m.values[0]) !== (first[i]===first[0])))) return null;
      return choices[0];
    }
    const values = prefixes(names);
    if (values) {
      const group = {label:lng('矩阵样本名前缀（推断）','Column prefix (inferred)'),values};
      options.unshift(group);
      return group;
    }
    return null;
  }

  function scale(name) {
    if (/(?:^|[_. -])(?:log[_ .-]?[2e]?|rlog|vst)(?:[^a-z]|$)/i.test(name)) return 'log';
    if (/fpkm|rpkm|(?:^|[_ .-])(?:tpm|cpm)(?:[_ .-]|$)/i.test(name)) return 'abundance';
    if (/normali[sz]ed|(?:^|[_.-])norm[_.-]/i.test(name)) return 'normalized';
    if (/counts?|htseq|raw[_. -]?reads?/i.test(name)) return 'counts';
    return 'unknown';
  }

  function priority(url) {
    const name = filename(url);
    if (/annotat|metadata|_degs?[_.]|overlap|_samples?[_ .]?(?:list|info)|clinical|phenotype|readme/i.test(name)) return 0;
    const rank = {counts:5,log:4,abundance:3,normalized:2,unknown:1};
    return rank[scale(name)];
  }

  function headerInfo(header,width,meta) {
    // R's write.table commonly omits the header of the row names.
    if (width === header.length+1) header = ['',...header];
    if (header.length !== width || width < 2) return null;
    const gene = header.findIndex(s => /^(?:id(?:_ref)?|ensembl(?:[_. ]gene)?[_. ]?id|gene(?:[_. ]?id)?|ensenble|entrez[_. ](?:gene[_. ])?id|feature(?:_id)?|probe(?:_id)?)$/i.test(s));
    const symbol = header.findIndex(s => /^(?:external_gene_id|gene[_. ]?(?:symbol|name)|symbol)$/i.test(s));
    const accession = header.findIndex(s=>/^accession$/i.test(s));
    const transcript = accession>=0 && gene>=0 && /^gene$/i.test(header[gene]) && header.some(s=>/^strand$/i.test(s));
    const idCol = gene >= 0 ? gene : symbol >= 0 ? symbol : 0;
    const columns = [];
    for (let j=0;j<header.length;j++) {
      if (j === idCol || j === symbol) continue;
      const name = header[j];
      const id = meta.resolve(name);
      if (id) columns.push({id,name,j});
    }
    if (!columns.length || unique(columns.map(c=>c.id)).length !== columns.length) return null;
    const assigned = new Set(columns.map(c=>c.j));
    const extra = header.filter((s,j) => s && !assigned.has(j) && j!==idCol && j!==symbol &&
      !/^(?:average|mean|max|min|median|sum|sd|length|chr(?:omosome)?|start|end|strand|width|description|biotype|annotation|baseMean|log2FoldChange|lfcSE|stat|pvalue|padj|fdr|gene[_. ]?(?:type|biotype|description|length|name)|ensembl.*|entrez.*)(?:$|[ ._-])/i.test(s));
    return {columns,idCol,symbol,extra,width,transcript,accession};
  }

  function * textRows(input) {
    for (const match of input.matchAll(/[^\r\n]+/g)) {
      if (match[0].trim()) yield match[0].split('\t');
    }
  }

  function read(sheet,meta,url) {
    const rows = typeof sheet.rows==='string' ? textRows(sheet.rows) : sheet.rows;
    const data = new Map(), symbols = Object.create(null);
    const declared = scale(sheet.name)==='unknown' ? scale(filename(url)) : scale(sheet.name);
    let previous, info, n=0, maximum=-Infinity, minimum=Infinity, integers=true;
    for (const row of rows) {
      if (!info) {
        if (++n>50) return null;
        if (previous) info = headerInfo(previous,row.length,meta);
        if (!info) {
          previous = row.map(clean);
          continue;
        }
      }
      let id = clean(row[info.idCol]);
      if (!id || id.startsWith('#') || id.startsWith('!')) continue;
      if (row.length!==info.width) throw Error(lng('数据行与表头列数不一致','Row width differs from header'));
      const values = new Float64Array(info.columns.length);
      let measured = false;
      for (let i=0;i<values.length;i++) {
        const raw = row[info.columns[i].j];
        const value = typeof raw==='number' ? raw : clean(raw);
        if (value==='' || /^(?:na|n\/a|null|nan|\.)$/i.test(value)) {
          values[i]=NaN;
          continue;
        }
        const v=Number(value);
        if (!Number.isFinite(v)) throw Error(lng('样本列含非数值内容','Non-numeric sample column'));
        if (!Number.isInteger(v)) integers=false;
        maximum=Math.max(maximum,v);
        minimum=Math.min(minimum,v);
        values[i]=v;
        measured=true;
      }
      if (!measured) continue;
      if (info.transcript) {
        const name = id;
        const transcript = clean(row[info.accession]);
        id = name+'|'+transcript+'|'+(data.size+1);
        symbols[id] = name;
      }
      const composite = id.match(/^ENS[A-Z]*G\d+(?:\.\d+)?\|([^|]+)$/i);
      if (composite) symbols[id]=composite[1];
      if (data.has(id)) throw Error(lng('特征 ID 重复','Duplicate feature ID'));
      data.set(id,values);
      if (info.symbol>=0 && info.symbol!==info.idCol && clean(row[info.symbol])) symbols[id]=clean(row[info.symbol]);
    }
    if (!info || data.size<2) return null;
    let kind=declared;
    if (declared==='counts' && (!integers || minimum<0)) throw Error(lng('原始计数包含小数或负数','Non-integer or negative raw counts'));
    if (declared==='unknown' && integers && minimum>=0 && maximum>100 && meta.strategies.some(s=>/^RNA-Seq$/i.test(s))) kind='counts';
    if (kind==='normalized' && (minimum<0 || maximum<=35)) kind='log';
    if (kind==='abundance' && minimum<0) kind='log';
    return {kind,data,symbols,columns:info.columns,extra:info.extra,files:[url],sheets:[sheet.name]};
  }

  function merge(a,b) {
    if (a.kind!==b.kind || a.kind==='unknown' || a.data.size!==b.data.size) return null;
    const ids=new Set(a.columns.map(c=>c.id));
    if (b.columns.some(c=>ids.has(c.id))) return null;
    for (const id of a.data.keys()) {
      if (!b.data.has(id) || (a.symbols[id] && b.symbols[id] && a.symbols[id]!==b.symbols[id])) return null;
    }
    const data=new Map();
    for (const [id,left] of a.data) {
      const right=b.data.get(id);
      const values=new Float64Array(left.length+right.length);
      values.set(left);
      values.set(right,left.length);
      data.set(id,values);
    }
    return {kind:a.kind,data,symbols:Object.assign(Object.create(null),a.symbols,b.symbols),
      columns:[...a.columns,...b.columns],extra:[...a.extra,...b.extra],
      files:unique([...a.files,...b.files]),sheets:[...a.sheets,...b.sheets]};
  }

  function matrix(table,meta) {
    const ids=[],indices=[],names=[];
    const lookup=new Map(table.columns.map(({id,name},i)=>[id,{name,i}]));
    for (const id of meta.ids) {
      if (!lookup.has(id)) continue;
      const {name,i}=lookup.get(id);
      ids.push(id);
      indices.push(i);
      names.push(name);
    }
    const transform=['abundance','normalized'].includes(table.kind);
    const rows=[];
    for (const [id,values] of table.data) {
      const aligned = new Float64Array(indices.length);
      for (let i=0;i<indices.length;i++) {
        const v=values[indices[i]];
        aligned[i]=transform ? Math.log2(v+1) : v;
      }
      rows.push({id,values:aligned});
    }
    return {ids,rows,names};
  }
  return {combine,suggestGroup,control,priority,read,merge,matrix,scale};
})();
