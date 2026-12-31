"""Resolve public GEO matrix files, retaining the original cell/sample join keys."""
import asyncio
import csv
import gzip
import io
import json
import re
import tarfile
from collections import Counter, defaultdict
from itertools import chain
from urllib.parse import quote, unquote
import numpy as np
from scipy import sparse

GROUPS = ('condition', 'disease state', 'disease status', 'disease condition', 'disease', 'treatment group',
          'treatment', 'group', 'phenotype', 'diagnosis', 'genotype', 'stimulus',
          'response', 'status', 'tissue type', 'sample type', 'developmental stage',
          'disease stage', 'resident tissue', 'tissue', 'time point', 'timepoint',
          'molecular subtype', 'disease subtype', 'therapy', 'subject status', 'inhibitors', 'diet', 'source')
DONORS = ('donor id', 'donor', 'patient id', 'patient', 'subject id', 'subject', 'subject #',
          'individual id', 'individual', 'mouse id', 'mouse', 'islet unos id', 'animal id')
LABELS = ('cell type', 'celltype', 'cell annotation', 'cell label', 'celltype annotation',
          'cell subtype', 'cell types', 'author cell type', 'assigned cluster')
IDENTIFIERS = ('cell barcode', 'barcode', 'cell id', 'cell', 'cells', 'cellid', 'sample', '')
TABLE = r'\.(?:txt|csv|tsv|tab|dat|xls)(?:\.gz)?$'


def key(value):
    return re.sub(r'[\s_.-]+', ' ', value.lower().strip()).strip()


def clean(value):
    return value.strip().strip('"').strip("'").strip()


def stream(content):
    raw = io.BytesIO(content)
    return gzip.GzipFile(fileobj=raw) if content[:2] == b'\x1f\x8b' else raw


def lines(content):
    with io.TextIOWrapper(stream(content), encoding='utf-8-sig', errors='replace') as f:
        for line in f:
            if line.strip() and not line.startswith(('#', '!')):
                yield line.rstrip('\r\n')


def delimiter(text):
    return '\t' if '\t' in text else ',' if ',' in text else ' '


def metadata(content, source, attachments=None):
    rows = []
    with io.TextIOWrapper(stream(content), encoding='utf-8-sig', errors='replace') as f:
        for line in f:
            name = line.partition('\t')[0]
            if name.startswith('!series_matrix_table_begin'):
                break
            if name in ('!Series_pubmed_id', '!Series_title', '!Series_summary'):
                attr = {'!Series_pubmed_id':'pmid','!Series_title':'title','!Series_summary':'summary'}[name]
                source.setdefault(attr, clean(line.partition('\t')[2])[:1200])
            if not name.startswith('!Sample_'):
                continue
            if attachments is not None and name.startswith('!Sample_supplementary_file'):
                for row, url in zip(rows, next(csv.reader([line], delimiter='\t'))[1:]):
                    gsm = row.get('gsm', '')
                    if not re.fullmatch(r'GSM\d+', gsm):
                        continue
                    filename = unquote(url.rsplit('/',1)[-1])
                    if re.match(gsm+r'[_\.-]',filename) and not re.search(r'[/\\\x00]',filename):
                        attachments[gsm][filename] = None
                continue
            field = {'!Sample_title':'title','!Sample_geo_accession':'gsm','!Sample_source_name_ch1':'source',
                     '!Sample_organism_ch1':'organism','!Sample_characteristics_ch1':'attr'}.get(name)
            if not field:
                continue
            vals = next(csv.reader([line], delimiter='\t'))[1:]
            if not rows:
                rows = [{} for _ in vals]
            for row, value in zip(rows, vals):
                if field == 'attr':
                    k, sep, v = value.partition(':')
                    if sep:
                        row[key(k)] = v.strip()
                else:
                    row[field] = clean(value)
    return rows


def annotation(content):
    it = lines(content)
    first = next(it)
    sep = delimiter(first)
    names = [key(v) for v in next(csv.reader([first], delimiter=sep))]
    identity = next((k for k in IDENTIFIERS if k in names), names[0])
    result = {}
    for fields in csv.reader(it, delimiter=sep):
        row = dict(zip(names, map(clean, fields)))
        cell = row.get(identity, '')
        if cell in result:
            raise ValueError('作者注释表中存在重复条码。需要分文库匹配。')
        result[cell] = row
    return result


def author_markers(content):
    rows = lines(content)
    header = next(rows, '')
    sep = delimiter(header)
    fields = [key(v) for v in next(csv.reader([header], delimiter=sep))]
    label = next((name for name in LABELS if name in fields), None)
    gene = next((name for name in ('gene', 'genes', 'gene symbol', 'symbol', 'marker', 'markers', 'marker genes') if name in fields), None)
    if not label or not gene:
        return {}
    markers = defaultdict(dict)
    for row in csv.reader(rows, delimiter=sep):
        record = dict(zip(fields, map(clean, row)))
        cell_type = record.get(label)
        if not cell_type:
            continue
        for symbol in re.split(r'[,;|\s]+', record.get(gene, '')):
            if symbol and symbol.lower() not in ('na', 'nan', 'none'):
                markers[cell_type][symbol] = None
    return {name: list(symbols) for name, symbols in markers.items()}


def cells_as_rows(header, rows, sep, start, identifier):
    genes = header[start:]
    fields = [key(v) for v in header[:start]]
    cells, attrs, blocks, chunk = [], [], [], []
    for line in rows:
        parts = line.split(sep, start)
        if len(parts) != start+1:
            raise ValueError('横向表达矩阵分隔符或列数不一致。')
        cell = clean(parts[identifier])
        values = np.fromstring(parts[start].replace('"', ''), dtype=np.float32, sep=sep)
        if not cell or len(values) != len(genes) or not np.isfinite(values).all():
            raise ValueError('细胞标识为空，或基因表达值不完整。')
        cells.append(cell)
        attrs.append({name: clean(value) for name, value in zip(fields, parts) if name})
        chunk.append(values)
        if len(chunk) == 128:
            blocks.append(sparse.csr_matrix(np.stack(chunk)))
            chunk = []
    if chunk:
        blocks.append(sparse.csr_matrix(np.stack(chunk)))
    return sparse.vstack(blocks, format='csr'), genes, cells, attrs


def count_block(rows, sep, width):
    """Parse plain unsigned counts without converting every zero to a float."""
    # Most entries in droplet count files are a single digit. Pack longer
    # counts into a side array so we can decode an entire stripe at once.
    longer = []
    def remember(match):
        longer.append(match[0])
        return ':'

    expected = 2*width-1
    packed = []
    for row in rows:
        if not row.isascii() or ':' in row:
            return None
        if len(row)>expected:
            if '.' in row or '"' in row or 'e' in row or 'E' in row:
                return None
            row = re.sub(r'[0-9][0-9]+',remember,row)
        if len(row)!=expected:
            return None
        packed.append(row)
    raw = np.frombuffer((sep.join(packed)+sep).encode('ascii'),dtype=np.uint8)
    digits = raw[::2]-ord('0')
    if digits.max()>10 or np.any(raw[1::2]!=ord(sep)):
        return None
    positions = np.flatnonzero(digits)
    data = digits[positions].astype(np.float32)
    if longer:
        data[data==10] = np.asarray(longer,dtype=np.float32)
        if not np.isfinite(data).all():
            raise ValueError('计数超出可表示的数值范围。')
    offsets = np.searchsorted(positions,np.arange(len(rows)+1)*width)
    return sparse.csr_matrix((data,positions%width,offsets),shape=(len(rows),width))


def expression_block(rows, sep, width):
    if width and sep in (',','\t'):
        matrix = count_block(rows,sep,width)
        if matrix is not None:
            return matrix
    values = np.empty((len(rows),width),dtype=np.float32)
    for i,row in enumerate(rows):
        parsed = np.fromstring(row.replace('"',''),dtype=np.float32,sep=sep)
        if len(parsed)!=width or not np.isfinite(parsed).all():
            raise ValueError('矩阵中包含缺失值或非数值列，请核对 GEO 提供的表达文件。')
        values[i] = parsed
    return sparse.csr_matrix(values)


def text_matrix(content):
    it = lines(content)
    head = next(it)
    sep = delimiter(head)
    header = [clean(s) for s in next(csv.reader([head], delimiter=sep, skipinitialspace=True))]
    first = next(it)
    fields = first.split(sep)
    start = 1
    symbol = 0
    if len(fields) == len(header)+1:
        header.insert(0, '')
    # A cell-by-gene file typically starts with barcode and sample covariates.
    # A lone "Cell" in the corner can also label the columns of a gene-by-cell table.
    names = [key(v) for v in header[:20]]
    identity = next((i for i, name in enumerate(names) if name in ('barcode', 'cell barcode', 'cellid', 'cell id')), None)
    if identity is not None:
        start = identity+1
        while start < len(names) and names[start] in (*LABELS, *DONORS, *GROUPS, 'sample', 'cluster', 'replicate', 'experiment'):
            start += 1
        if identity == 1 and not names[0] and clean(fields[0]) and not clean(fields[0]).isdigit():
            identity = 0
        return cells_as_rows(header, chain([first], it), sep, start, identity)
    while start < len(header) and key(header[start]) in ('gene id','gene name','symbol','gene symbol','gene type','length','description','ensembl id','entrez id'):
        if key(header[start]) in ('symbol','gene name','gene symbol'):
            symbol = start
        start += 1
    cells = header[start:]
    attrs = [{} for _ in cells]
    genes, blocks, chunk = [], [], []
    for line in chain([first],it):
        parts = line.split(sep, start)
        if len(parts) != start+1:
            raise ValueError('表达矩阵分隔符或列数不一致。')
        gene = clean(parts[symbol])
        if not genes and (not gene or re.search(r'processed by |^lymph node$|classified |non-cancer cell type|^sample$|^cell.type$|^condition$|^donor$|^group$', gene, re.I)):
            name = key(gene or 'sample')
            for attr, item in zip(attrs, parts[start].split(sep)):
                attr[name] = clean(item)
            continue
        if not gene:
            continue
        match = re.match(r'^chr[^_]+_(.+)_ENSG', gene)
        if match:
            gene = match[1]
        genes.append(re.sub(r'^(ENS\w*G\d+)\.\d+$',r'\1',gene))
        chunk.append(parts[start])
        if len(chunk) == 128:
            blocks.append(expression_block(chunk,sep,len(cells)))
            chunk = []
    if chunk:
        blocks.append(expression_block(chunk,sep,len(cells)))
    if not blocks:
        raise ValueError('表达矩阵为空。')
    # Stack along the compressed axis before transposing. Building a full COO
    # copy here exhausted browser memory on dense, full-length RNA libraries.
    by_gene = sparse.vstack(blocks, format='csr')
    blocks.clear()
    return by_gene.T.tocsr(), genes, cells, attrs


def read_mtx(raw, features, barcodes):
    tags = [s.split('\t') for s in lines(features)]
    genes = [r[min(1,len(r)-1)] for r in tags]
    cells = [s.split('\t')[0] for s in lines(barcodes)]
    with stream(raw) as f:
        header = f.readline()
        if b'coordinate' not in header:
            raise ValueError('仅支持坐标型 Matrix Market。')
        dims = next(row for row in f if not row.startswith(b'%'))
        m,n,nnz = map(int,dims.split())
        if (m,n) != (len(genes),len(cells)):
            raise ValueError('10x 特征、条码和矩阵维度不一致。')
        coords = np.empty((nnz,3), np.float32)
        pos = 0
        while True:
            block = f.read(2**20)
            if not block:
                break
            block += f.readline()
            values = np.fromstring(block,sep=' ',dtype=np.float32).reshape(-1,3)
            coords[pos:pos+len(values)] = values
            pos += len(values)
        if pos != nnz:
            raise ValueError('10x 条目不完整。')
    matrix = sparse.csr_matrix((coords[:,2], (coords[:,1].astype(int)-1,coords[:,0].astype(int)-1)),shape=(n,m))
    keep = [i for i,r in enumerate(tags) if len(r)<3 or r[2]=='Gene Expression']
    return matrix[:,keep], [genes[i] for i in keep], cells, [{} for _ in cells]


def read_h5(raw):
    import h5py
    def strings(values):
        return [v.decode() if isinstance(v, bytes) else str(v) for v in values]
    def values(field):
        if isinstance(field, h5py.Dataset) and field.ndim == 1:
            return strings(field[:])
        if isinstance(field, h5py.Group) and 'categories' in field and 'codes' in field:
            levels = strings(field['categories'][:])
            return [levels[i] if i>=0 else '' for i in field['codes'][:]]
        return []

    with h5py.File(io.BytesIO(raw),'r') as f:
        if 'obs' in f and 'var' in f and ('X' in f or 'layers/counts' in f):
            x = f['layers/counts'] if 'layers/counts' in f else f['X']
            if isinstance(x,h5py.Dataset):
                parts = (sparse.csr_matrix(x[i:i+256], dtype='f') for i in range(0,x.shape[0],256))
                matrix = sparse.vstack(list(parts),format='csr')
            else:
                kind = x.attrs.get('encoding-type', x.attrs.get('h5sparse_format'))
                if isinstance(kind,bytes):
                    kind = kind.decode()
                if kind not in ('csc','csr','csc_matrix','csr_matrix'):
                    raise ValueError('H5AD 中的稀疏矩阵格式缺失或不受支持。')
                form = sparse.csc_matrix if kind.startswith('csc') else sparse.csr_matrix
                shape = x.attrs.get('shape',x.attrs.get('h5sparse_shape'))
                matrix = form((x['data'][:].astype('f',copy=False),x['indices'][:],x['indptr'][:]),shape=shape).tocsr()
            obs,var = f['obs'],f['var']
            cells = values(obs[obs.attrs.get('_index','_index')])
            genes = values(var[var.attrs.get('_index','_index')])
            symbols = next((name for name in var if key(name) in ('gene symbol','symbol','gene symbols','gene name','feature name')),None)
            if symbols:
                names = values(var[symbols])
                if len(names)==len(genes):
                    genes = [name if name and name.lower() not in ('nan','na','none') else ident for name,ident in zip(names,genes)]
            if matrix.shape != (len(cells),len(genes)):
                raise ValueError('H5AD 条码、基因与矩阵维度不一致。')
            attrs = [{} for _ in cells]
            for name,field in obs.items():
                if name==obs.attrs.get('_index','_index'):
                    continue
                for a,v in zip(attrs, values(field)):
                    a[key(name)] = v
            return matrix,genes,cells,attrs
        groups = [v for v in f.values() if isinstance(v,h5py.Group) and {'data','indices','indptr','shape','barcodes'}<=set(v)]
        if len(groups)!=1:
            raise ValueError('需要单物种 10x H5 或含细胞元数据的 H5AD 矩阵。')
        group = groups[0]
        matrix = sparse.csc_matrix((group['data'][:].astype('f'),group['indices'][:],group['indptr'][:]),shape=group['shape'][:]).T
        cells = strings(group['barcodes'][:])
        tags = group.get('features')
        genes = strings(tags['name'][:] if tags else group['gene_names'][:])
        if matrix.shape != (len(cells),len(genes)):
            raise ValueError('10x H5 条码、基因与矩阵维度不一致。')
        if tags and 'feature_type' in tags:
            selected = [k for k,v in enumerate(strings(tags['feature_type'][:])) if v=='Gene Expression']
            matrix,genes = matrix[:,selected], [genes[i] for i in selected]
        return matrix,genes,cells,[{} for _ in cells]


def bind_samples(sheet,cells,attrs,annotations,filename):
    index = {}
    aliases = {}
    for row in sheet:
        ids = [row['title'],row['gsm'],row.get('individuals','')]
        if 'plate id' in row and 'well' in row:
            ids.append(row['plate id']+'.'+row['well'])
        if match:=re.search(r'\bsample (\d+)$',row['title'],re.I):
            ids.append('Sample_'+match[1])
        for identity in set(ids):
            if identity:
                index[identity] = row if identity not in index else {}
        # Combined matrices often use a well or barcode embedded in the title.
        match = re.search(r'\[([^\[\]]+)\]$|^Cell\s+(\S+)$',row['title'],re.I)
        if match:
            alias = match[1] or match[2]
            aliases[alias] = row if alias not in aliases else {}
    gsm = re.search('GSM[0-9]+', filename)
    for cell,attr in zip(cells,attrs):
        extra = annotations.get(cell,{})
        lookup = [cell,cell.split('__')[0],extra.get('geo sample'),extra.get('sample'),attr.get('sample'),attr.get('gsm')]
        if gsm:
            lookup.append(gsm[0])
        if match:=re.search(r'_((?:Ct|AD)\d+)_((?:Ct|AD)\d+)$',cell,re.I):
            lookup.append('-'.join(match.groups()))
        base = next((index[x] for x in lookup if index.get(x)),{})
        if not base:
            base = aliases.get(cell) or index.get(cell.partition(':')[0],{})
        row = {**base,**extra,**attr}
        # A sorted input population labels the whole GSM. Keep its description
        # as metadata, but never treat it as an author label on every barcode.
        if base and base['gsm'] != cell and base['title'] != cell:
            for label in LABELS:
                if label in base and label not in extra and label not in attr and (gsm or ':' in cell):
                    row.pop(label,None)
        if re.match(r'^RH[CL]\d+__',cell):
            row['author'] = cell.split('__')[1]
        if 'non cancer cell type' in attr:
            row['author'] = 'Malignant' if attr.get('classified as cancer cell')=='1' else attr['non cancer cell type']
            if match:=re.match(r'^HN(?:SCC)?_?(\d+)',cell):
                row['patient id'] = 'HN'+match[1]
        if re.match(r'^BC\d+(?:LN)?_',cell) and (match:=re.fullmatch(r'(BC\d+)(?:LN|_Re)?',row.get('patient id',''))):
            row['patient id'] = match[1]
            row['baseline'] = not re.search(r'_(?:Pooled|Tumor)$',cell,re.I)
        if 'patient id (pre=baseline; post=on treatment)' in row:
            row['baseline'] = row['title'].lower().startswith('pre_')
        attr.update(row)


class PackedLibrary:
    """Keep 10x column indices and small integral counts compact until stacking."""
    def __init__(self,x):
        x = x.tocsr()
        x.eliminate_zeros()
        self.shape = x.shape
        self.indptr = x.indptr
        self.indices = x.indices.astype(np.uint16) if x.shape[1]<=65536 else x.indices
        self.data = x.data
        if x.nnz and x.data.min()>=0 and x.data.max()<=65535 and np.all(x.data==np.floor(x.data)):
            self.data = x.data.astype(np.uint8 if x.data.max()<=255 else np.uint16)

    def unpack(self):
        return sparse.csr_matrix((self.data.astype('f',copy=False),self.indices,self.indptr),shape=self.shape)


class LibraryBlocks:
    """Keep large aligned libraries packed. Materialize only requested cells or genes."""
    def __init__(self, blocks):
        self.blocks = blocks
        self.dtype = np.dtype('float32')
        self.location = [(b,i) for b in blocks for i in range(b.shape[0])]
        self.shape = (len(self.location),blocks[0].shape[1])
        self.scale = 'log'
        self.factors = None

    def restrict(self, indices):
        self.location = [self.location[i] for i in indices]
        self.shape = (len(self.location),self.shape[1])

    def prepare_counts(self):
        detected = np.empty(self.shape[0],np.int32)
        total = np.empty(self.shape[0],np.float32)
        for start in range(0,self.shape[0],512):
            block = self[start:start+512]
            if block.nnz and (not np.isfinite(block.data.max()) or block.data.min()<0):
                raise ValueError('需要非负、有限的表达值。')
            detected[start:start+512] = np.diff(block.indptr)
            total[start:start+512] = block.sum(axis=1).A1
        return detected,total

    def normalize(self, keep, scale, total):
        self.restrict(keep)
        self.scale = scale
        if scale=='counts':
            self.factors = 1e4/total[keep]

    def __getitem__(self, rows):
        if isinstance(rows,slice):
            rows = range(*rows.indices(self.shape[0]))
        spans = []
        pointers = np.zeros(len(rows)+1,np.int32)
        for j,r in enumerate(rows):
            block,i = self.location[r]
            start,end = block.indptr[i:i+2]
            spans.append((block,start,end))
            pointers[j+1] = pointers[j]+end-start
        data = np.empty(pointers[-1],np.float32)
        indices = np.empty(pointers[-1],np.int32)
        for j,(block,start,end) in enumerate(spans):
            dest = slice(pointers[j],pointers[j+1])
            data[dest] = block.data[start:end]
            indices[dest] = block.indices[start:end]
            if self.factors is not None:
                data[dest] *= self.factors[rows[j]]
        if self.scale!='log':
            np.log1p(data,out=data)
            data /= np.log(2)
        return sparse.csr_matrix((data,indices,pointers),shape=(len(rows),self.shape[1]))

    def select_columns(self, columns):
        if not len(columns):
            return sparse.csr_matrix((self.shape[0],0),dtype=self.dtype)
        # Count entries first to avoid holding both a list of HVG matrices and a full stack.
        used = np.zeros(self.shape[1],bool)
        used[columns] = True
        pointers = np.zeros(self.shape[0]+1,np.int32)
        for j,(block,i) in enumerate(self.location):
            ids = block.indices[block.indptr[i]:block.indptr[i+1]]
            pointers[j+1] = pointers[j]+np.count_nonzero(used[ids])
        data = np.empty(pointers[-1],np.float32)
        indices = np.empty(pointers[-1],np.int32)
        for start in range(0,self.shape[0],512):
            end = min(start+512,self.shape[0])
            piece = self[start:end][:,columns]
            dest = slice(pointers[start],pointers[end])
            data[dest] = piece.data
            indices[dest] = piece.indices
        return sparse.csr_matrix((data,indices,pointers),shape=(self.shape[0],len(columns)))


def stack_libraries(items):
    matrices = [m if isinstance(m,PackedLibrary) else m.tocsr() for m,_,_,_ in items]
    pointers = [np.zeros(1,dtype=np.int32)]
    offset = 0
    for matrix in matrices:
        if offset+len(matrix.data)>np.iinfo(np.int32).max:
            raise ValueError('表达矩阵超出浏览器索引容量，请连接计算服务。')
        pointers.append(matrix.indptr[1:]+offset)
        offset += len(matrix.data)
    # Stacking indices and float32 values alone would allocate > 480 MB here.
    if offset>60_000_000 and all(isinstance(m,PackedLibrary) for m in matrices):
        return LibraryBlocks(matrices)
    data = np.concatenate([m.data for m in matrices],dtype=np.float32)
    indices = np.concatenate([m.indices for m in matrices],dtype=np.int32,casting='same_kind')
    shape = (sum(m.shape[0] for m in matrices),matrices[0].shape[1])
    return sparse.csr_matrix((data,indices,np.concatenate(pointers)),shape=shape)


def combine(items, counts=False):
    if len(items)==1:
        matrix,genes,cells,attrs = items[0]
        return (matrix.unpack() if isinstance(matrix,PackedLibrary) else matrix),genes,cells,attrs
    # GEO sample uploads often have identical feature order. Skip column copies.
    first = items[0][1]
    if len(set(first)) == len(first) and all(genes==first for _,genes,_,_ in items):
        return (stack_libraries(items), first,
                [cell for item in items for cell in item[2]], [row for item in items for row in item[3]])
    shared = set(items[0][1]).intersection(*(set(it[1]) for it in items[1:]))
    if len(shared)<200:
        raise ValueError('文库间可匹配的共同基因不足 200。')
    matrices,cells,attrs = [],[],[]
    genes = sorted(shared)
    for x,g,c,a in items:
        if isinstance(x,PackedLibrary):
            x = x.unpack()
        if len(g)!=len(set(g)):
            if not counts:
                raise ValueError('已归一化矩阵无法按重复符号直接求和，请核对基因标识。')
            # Sum count columns for duplicate symbols within each library.
            index = {v:k for k,v in enumerate(genes)}
            rows, cols = zip(*((i,index[v]) for i,v in enumerate(g) if v in index))
            collapse = sparse.csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)), shape=(len(g),len(genes)))
            matrices.append(x @ collapse)
        else:
            indices = {v:k for k,v in enumerate(g)}
            matrices.append(x[:,[indices[k] for k in genes]])
        cells.extend(c)
        attrs.extend(a)
    return sparse.vstack(matrices,format='csr'), genes, cells, attrs


def group_order(label):
    control = re.search(r'control|normal|healthy|^wt$|untreated|vehicle|baseline|^ctrl$',label,re.I)
    parts = re.split(r'(\d+)', label.lower())
    return not control, tuple(int(v) if i % 2 else v for i,v in enumerate(parts)), label


def validate_groups(field, groups, choices):
    if field not in choices or not isinstance(groups, list) or not all(isinstance(g,str) for g in groups):
        raise ValueError('分组信息无效，请重新选择分组依据。')
    available = choices[field]
    if len(groups) not in (2, len(available)) or len(set(groups)) != len(groups) or not set(groups) <= set(available):
        raise ValueError('请选择两个不同的组，或纳入该字段下的全部组别。')


def eligible_cell(row):
    if row.get('_author_excluded'):
        return False
    if 'cells in well' in row:
        if not re.fullmatch(r'1(?:\.0+)?',row['cells in well'].strip()):
            return False
        if any(row.get(k,'').lower() in ('true','yes','1') for k in ('control well','debris')):
            return False
    return row.get('baseline',True) and ('index3' not in row or row.get('type')=='SC')


def select_groups(attrs, source):
    group = key(source.get('group',''))
    if 'selected_libraries' in source:
        # The user selected the groups before downloading the sample files.
        return group,source['groups'],None
    tally = defaultdict(Counter)
    for row in attrs:
        if not eligible_cell(row):
            continue
        for k,v in row.items():
            if k and v and k not in ('author','gsm','title','cell barcode','cell','barcode','organism'):
                tally[k][v] += 1
    time_fields = [k for k in tally if re.match(r'^(?:hours?|days?|weeks?|time) (?:after|post|since)\b',k)]
    fields = dict.fromkeys([group,*time_fields,*GROUPS])
    potential = {}
    for field in fields:
        levels = tally[field]
        if not (2 <= len(levels) <= 40):
            continue
        # Free-text source labels can encode donor identities. Don't introduce
        # them as additional study arms in a curated comparison.
        if group and field == 'source' and field != group:
            continue
        preferred = source.get('groups',[]) if field == group else []
        order = [g for g in preferred if g in levels]
        order.extend(sorted(set(levels)-set(order),key=group_order))
        potential[field] = {g:levels[g] for g in order}
    if group and 'groups' in source and not any(len(levels)>2 for levels in potential.values()):
        return group,source['groups'],None
    if len(potential)==1:
        field,levels = next(iter(potential.items()))
        if len(levels)==2 and sum(levels.values())==len(attrs):
            return field,list(levels),None
    if not potential:
        potential = {k:dict(v) for k,v in tally.items() if 2<=len(v)<=40}
    if not potential:
        raise ValueError('无法从 GEO 的细胞标识和样本表确认至少两组。请在自定义任务中补充条码、样本和分组。')
    return None,None,potential


def choose_matrix(files):
    matrices = [n for n in files if re.search(r'\.(mtx|h5|h5ad|hdf5)(\.gz)?$',n,re.I) and not re.search('antibody|atac|peaks|molecule_info',n,re.I)]
    if matrices:
        filtered = [n for n in matrices if 'filtered' in n.lower() and 'unfiltered' not in n.lower()]
        return filtered or matrices
    rds = [n for n in files if re.search(r'\.rds(\.gz)?$',n,re.I) and not re.search('metadata|marker|annotation|annot_table|umap|clustered_labels',n,re.I)]
    names = [n for n in files if re.search(TABLE,n,re.I) and not re.search(r'metadata|cluster|annotat|\.anno\.|covariate|barcode|feature|genes\.|sample[_\.]|marker|bulk|readme|_DEG|_DE\.',n,re.I)]
    if names:
        dem = [n for n in names if '.dem.' in n]
        if dem:
            return dem
        counts = [n for n in names if re.search('count|umi',n,re.I) and not re.search(r'norm(?:ali[sz]ed)?(?:[._-]|counts)|bulk',n,re.I)]
        if counts:
            return counts
        if rds and not any(re.search('tpm|rpkm|fpkm|expression|matrix',n,re.I) for n in names):
            return rds
        if len(names)==1 or all(re.search('GSM[0-9]+',n) for n in names):
            return names
        return [max(names,key=lambda n:len(re.findall(r'matrix|all|tpm|rpkm|fpkm|expression',n.lower())))]
    return rds or [n for n in files if re.search(r'\.(?:tar(?:\.gz)?|tgz)$',n,re.I)]


def sample_matrices(sheet, attachments):
    """Require one unambiguous expression matrix per library before pruning by group."""
    libraries = {}
    for row in sheet:
        gsm = row['gsm']
        files = list(attachments.get(gsm,{}))
        names = choose_matrix(files)
        if len(names)!=1 or gsm in libraries:
            return {}
        name = names[0]
        if re.search(TABLE,name,re.I):
            if not re.search('count|umi|expression|matrix|tpm|rpkm|fpkm',name,re.I):
                return {}
        elif not re.search(r'\.(mtx|h5|h5ad|hdf5)(\.gz)?$',name,re.I):
            return {}
        if re.search(r'\.mtx(\.gz)?$',name,re.I) and not all(
                any(re.search(p,f,re.I) for f in files) for p in (r'barcode',r'genes|features')):
            return {}
        libraries[gsm] = (name,files)
    return libraries


def library_labels(content,sheet):
    """Match pooled author annotations by sample and barcode, never by row order."""
    rows = lines(content)
    header = next(rows,'')
    sep = delimiter(header)
    fields = [key(v) for v in next(csv.reader([header],delimiter=sep))]
    sample = next((k for k in ('gsm','geo sample','sample id','sampleid','sample') if k in fields),None)
    barcode = next((k for k in ('cell barcode','barcode','cell id','cellid') if k in fields),None)
    label = next((k for k in (*LABELS,'supercluster','super cluster') if k in fields),None)
    if not (sample and barcode and label):
        return {}
    def compact(value):
        return re.sub(r'[\s_-]+','',value.casefold())
    lookup = defaultdict(set)
    for row in sheet:
        for value in (row['gsm'], row['title']):
            lookup[compact(value)].add(row['gsm'])
    result = defaultdict(dict)
    for items in csv.reader(rows,delimiter=sep):
        row = dict(zip(fields,items))
        ids = lookup.get(compact(row.get(sample,'')),set())
        if len(ids)!=1 or not row.get(barcode):
            continue
        group = result[next(iter(ids))]
        tag = row[barcode]
        value = row.get(label,'').strip()
        if row.get('isdoublet','').lower() in ('true','1'):
            value = 'Doublet'
        if tag in group and group[tag]!=value:
            raise ValueError('同一文库条码对应多个作者标签，无法确认细胞身份。')
        group[tag] = value
    return result


def attach_labels(labels,cells,attrs):
    # Aggregated 10x libraries can have different GEM-group suffixes. Use
    # the sequence alone only if it is unique on both sides within this GSM.
    def stem(tag):
        return re.sub(r'^([ACGTN]{12,})-\d+$',r'\1',tag)
    unique = Counter(map(stem,cells))
    pooled = Counter(map(stem,labels))
    by_sequence = {stem(tag):value for tag,value in labels.items() if pooled[stem(tag)]==1}
    for cell,row in zip(cells,attrs):
        value = labels.get(cell)
        if not value and unique[stem(cell)]==1:
            value = by_sequence.get(stem(cell))
        if value and not row.get('author') and not any(row.get(k) for k in LABELS):
            row['author'] = value


async def select_libraries(sheet,source,ask):
    donor = key(source.get('donor','')) or next((k for k in DONORS if all(r.get(k) for r in sheet)),'')
    candidates = {}
    for field in GROUPS:
        values = {row.get(field) for row in sheet}
        if not (2 <= len(values) <= 40) or not all(values):
            continue
        candidates[field] = {}
        for value in sorted(values,key=group_order):
            rows = [row for row in sheet if row[field]==value]
            candidates[field][value] = dict(libraries=len(rows),donors=len({r[donor] for r in rows}) if donor else None)
    if not candidates:
        return sheet
    field = next(iter(candidates))
    groups = list(candidates[field])
    if len(groups)>2 or len(candidates)>1:
        field,groups = await ask('libraries',candidates)
    validate_groups(field,groups,candidates)
    kept = [row for row in sheet if row[field] in groups]
    source.update(group=field,groups=groups,total_libraries=len(sheet),selected_libraries=len(kept))
    return kept


async def retrieve(accession,source,get,ask,progress):
    root = 'https://ftp.ncbi.nlm.nih.gov/geo/series/'+accession[:-3]+'nnn/'+accession+'/'
    async def files(directory):
        listing = (await get(root+directory+'/')).decode('utf8','replace')
        return [unquote(n) for n in re.findall(r'href="(GSE[^"/]+)"',listing) if '/' not in unquote(n)]
    progress('核对 GEO 样本表、物种和矩阵')
    sheet = []
    attachments = defaultdict(dict)
    for name in await files('matrix'):
        if name.endswith('_series_matrix.txt.gz'):
            sheet.extend(metadata(await get(root+'matrix/'+name),source,attachments))
    for column,allowed in source.get('include',{}).items():
        sheet = [row for row in sheet if row.get(key(column)) in allowed]
    if not sheet:
        raise ValueError('GEO 暂无可解析的样本记录。')
    species = set(row.get('organism') for row in sheet)
    if len(species)>1 and all(species) and sample_matrices(sheet,attachments) and not source.get('file') and not source.get('files'):
        selected = await ask('species',dict(Counter(row['organism'] for row in sheet)))
        sheet = [row for row in sheet if row['organism']==selected]
        species = {row['organism'] for row in sheet}
    if len(species)!=1 or not all(species):
        raise ValueError('无法按物种拆分该矩阵。请在自定义任务中使用单一物种的数据。')
    source['species'] = {'Homo sapiens':'Human','Mus musculus':'Mouse'}.get(next(iter(species)),next(iter(species)))
    if not source.get('file') and not re.search(r'single[\s_-]*(?:cell|nucle)|s[cn]rna|drop[\s-]*seq|10[xX]|smart[\s-]*seq|chromium',str([source.get('title'),source.pop('summary',''),sheet[0]]),re.I):
        raise ValueError('元数据未确认是单细胞文库。请核对编号，常规组织测序请用 Bulk 入口。')
    source.pop('summary',None)
    try:
        listing = await files('suppl')
    except Exception:
        if not attachments:
            raise
        listing = []
    chosen = source.get('files') or ([source['file']] if source.get('file') else choose_matrix(listing))
    libraries = {}
    if not source.get('files') and not source.get('file') and not source.get('groups') and (
            not chosen or all(re.search(r'\.(?:rds|tar|tgz)(?:\.gz)?$',n,re.I) or re.search(TABLE,n,re.I) for n in chosen)):
        libraries = sample_matrices(sheet,attachments)
        if libraries:
            sheet = await select_libraries(sheet,source,ask)
    if not chosen and not libraries:
        raise ValueError('未找到可直接读取的公开表达矩阵。仅有原始测序文件时需先定量。')
    items = []
    used = []
    labels = {}
    async def fetch(name):
        used.append(name)
        return await get(root+'suppl/'+name)
    async def add_markers(files, read):
        if source.get('markers'):
            return
        candidates = [n for n in files if re.search(TABLE,n,re.I) and re.search('marker',n,re.I)]
        for name in candidates:
            markers = author_markers(await read(name))
            if markers:
                source['markers'] = markers
                source['marker_source'] = name
                break

    sample_ids = {row['gsm'] for row in sheet}
    async def parse(names,read,available):
        await add_markers(available, read)
        for name in names:
            gsm = re.search(r'GSM\d+', name)
            if gsm and gsm[0] not in sample_ids:
                continue
            if not libraries:
                progress('读取 '+name)
            raw = await read(name)
            if re.search(r'\.(?:tar(?:\.gz)?|tgz)$',name,re.I):
                with tarfile.open(fileobj=io.BytesIO(raw),mode='r:*') as archive:
                    members = [r.name for r in archive if r.isfile()]
                    async def member(k):
                        return archive.extractfile(k).read()
                    nested = choose_matrix(members)
                    if not nested:
                        raise ValueError('归档中未识别可直接读取的矩阵。')
                    await parse(nested,member,members)
                continue
            if re.search(r'\.mtx(\.gz)?$',name,re.I):
                prefix = re.sub(r'(matrix)?\.mtx(\.gz)?$','',name,flags=re.I)
                def partner(pattern):
                    matches = [f for f in available if f.startswith(prefix) and re.search(pattern,f,re.I)]
                    if len(matches)!=1:
                        raise ValueError('缺少与 '+name+' 匹配的基因或条码表。')
                    return matches[0]
                item = read_mtx(raw,await read(partner(r'(genes|features)\.tsv')),await read(partner(r'barcodes\.tsv')))
            elif re.search(r'\.(?:h5(?:ad)?|hdf5)(\.gz)?$',name,re.I):
                if 'ensure_h5' in globals():
                    await ensure_h5()
                item = read_h5(gzip.decompress(raw) if name.endswith('.gz') else raw)
            elif re.search(r'\.rds(\.gz)?$',name,re.I):
                item = await read_rds(raw,get)
            else:
                item = text_matrix(raw)
            del raw
            matrix,genes,cells,attrs = item
            del item
            if len(set(cells))!=len(cells):
                raise ValueError('同一矩阵含重复的细胞名，无法唯一对应注释。')
            # Unfiltered droplet matrices include the entire barcode whitelist.
            # Empty columns are not cells and have no expression to annotate.
            if re.search(r'\.(?:mtx|h5|hdf5)(?:\.gz)?$', name, re.I):
                matrix.eliminate_zeros()
                nonempty = np.flatnonzero(np.diff(matrix.indptr))
                if len(nonempty) != len(cells):
                    source['empty_barcodes'] = source.get('empty_barcodes',0)+len(cells)-len(nonempty)
                    cells = [cells[i] for i in nonempty]
                    attrs = [attrs[i] for i in nonempty]
                    matrix = matrix[nonempty]
            side = source.get('metadata')
            if isinstance(side,dict):
                side = side.get(name)
            if not side and '.dem.' in name:
                suffix = re.sub(r'^GSM\d+_', '', name.replace('.dem.', '.anno.'))
                side = next((n for n in available if re.sub(r'^GSM\d+_', '', n)==suffix),None)
            if not side:
                options = [n for n in available if re.search(TABLE,n,re.I) and re.search(r'metadata|cell.?annot|covariate|barcode.*type|cell.*type|sample.*info',n,re.I)]
                if len(options)==1:
                    side = options[0]
            annotations = annotation(await (read(side) if side in available else fetch(side))) if side else {}
            bind_samples(sheet,cells,attrs,annotations,name)
            if gsm and gsm[0] in labels:
                attach_labels(labels[gsm[0]],cells,attrs)
            if len(names)>1 or libraries:
                stem = re.sub(r'\.(?:txt|csv|tsv|tab|mtx|h5|h5ad|hdf5)(?:\.gz)?$', '', name, flags=re.I)
                cells = [stem+':'+c for c in cells]
            if items and items[0][1]==genes:
                genes = items[0][1]
            if libraries and len(sheet)>1:
                matrix = PackedLibrary(matrix)
            items.append((matrix,genes,cells,attrs))
    if libraries:
        await add_markers(listing, fetch)
        annotations = [n for n in listing if re.search(TABLE,n,re.I) and re.search(r'metadata|cluster.?annot|cell.?annot|cell.?type',n,re.I)]
        if len(annotations)==1:
            labels = library_labels(await fetch(annotations[0]),sheet)
            if labels:
                source['label_file'] = annotations[0]
        async def sample_file(name):
            gsm = re.match(r'GSM\d+',name)[0]
            path = f'https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/'
            return await get(path+quote(name))

        # Bound in-flight compressed matrices and parse one sample at a time.
        names = [libraries[row['gsm']][0] for row in sheet]
        for start in range(0,len(names),3):
            batch = names[start:start+3]
            span = f'{start+1}–{start+len(batch)}' if len(batch)>1 else str(start+1)
            progress(f'下载所选文库 {span} / {len(names)}')
            pending = dict(zip(batch,await asyncio.gather(*(sample_file(n) for n in batch))))
            async def read_sample(name):
                if name in pending:
                    return pending.pop(name)
                return await sample_file(name)
            for i,name in enumerate(batch,start+1):
                gsm = sheet[i-1]['gsm']
                progress(f'解析稀疏表达矩阵 {i} / {len(names)} · {gsm}')
                used.append(name)
                await parse([name],read_sample,libraries[gsm][1])
        source['matrix_files'] = names
    else:
        await parse(chosen,fetch,listing)
    if not items:
        raise ValueError('没有可与所选样本唯一匹配的表达文件。')
    if len(items)>1:
        source['collapsed_features'] = sum(len(g)-len(set(g)) for _,g,_,_ in items)
    counts = source.get('scale')=='counts' or ('scale' not in source and all(np.all(x.data==np.floor(x.data)) for x,_,_,_ in items))
    progress('按基因标识对齐并合并文库')
    matrix,genes,cells,attrs = combine(items,counts)
    items.clear()
    source['file'] = f'{accession} · {len(names)} GSM matrices' if libraries else ', '.join(dict.fromkeys(used))
    source.setdefault('reference','PMID '+source['pmid'] if source.get('pmid') else accession)
    source.setdefault('tissue',sheet[0].get('tissue') or sheet[0].get('source',''))
    if source.get('author_filter'):
        field = key(source['author_filter']['field'])
        allowed = set(source['author_filter']['keep'])
        if not any(row.get(field) in allowed for row in attrs):
            raise ValueError('未能匹配作者质控字段 '+field+'，请核查 GEO 元数据。')
        excluded = 0
        for row in attrs:
            if eligible_cell(row) and row.get(field) not in allowed:
                row['_author_excluded'] = True
                excluded += 1
        source['author_excluded'] = excluded
    field,groups,choices = select_groups(attrs,source)
    if choices:
        field,groups = await ask('groups',choices)
        validate_groups(field,groups,choices)
    source.update(group=field,groups=groups)
    donor = key(source.get('donor','')) or next((k for k in DONORS if any(a.get(k) for a in attrs)),'')
    label = key(source.get('label','')) or next((k for k in LABELS if k!=field and any(a.get(k) for a in attrs)),'')
    source.update(donor=donor,label=label)
    repeated = Counter(a.get('gsm') for a in attrs if a.get('gsm'))
    if not donor:
        source['unit'] = 'GSM library' if any(n>1 for n in repeated.values()) else 'group pool'
    if 'unit' in source:
        source['donor_note'] = source['unit']
    obs = []
    for cell,a in zip(cells,attrs):
        group = a.get(field)
        subject = a.get(donor) if donor else (a.get('gsm') if repeated.get(a.get('gsm'),0)>1 else group)
        if not subject or group not in groups or not eligible_cell(a):
            continue
        raw = a.get('author') or (a.get(label,'') if label else '')
        author = source.get('label_aliases',{}).get(raw,raw)
        if raw.lower() in ('0','na','n/a','none','unknown','unassigned','unclassified','unid','undetermined','?'):
            author = ''
        obs.append(dict(cell=cell,group=group,donor=subject,sample=subject+' / '+group,author_raw=raw,author=author,
                        column=len(obs),gsm=a.get('gsm','')))
    missing_groups = set(groups)-{r['group'] for r in obs}
    if missing_groups:
        raise ValueError('以下组别缺少可匹配的细胞，请核对条码与样本信息：'+'、'.join(sorted(missing_groups)))
    if len(obs)<12:
        raise ValueError('唯一匹配的细胞不足 12 个，无法稳定聚类。')
    if 'scale' not in source:
        scale_hint = ', '.join(source['matrix_files']) if libraries else source['file']
        if re.search('log|\\.h5ad',scale_hint,re.I):
            source['scale'] = 'log' if re.search('log',scale_hint,re.I) else None
        elif re.search(r'norm(?:ali[sz]ed)?(?:[._-]|counts)|tpm|rpkm|fpkm|cpm',scale_hint,re.I):
            source['scale'] = 'normalized'
        if not source.get('scale'):
            source['scale'] = 'counts' if counts else await ask('scale',{})
    ids = [i for i,g in enumerate(genes) if re.fullmatch(r'ENS\w*G\d+|\d+',g)]
    if ids and len(ids)>0.25*len(genes):
        progress('核对基因符号与原始 ID')
        mapping = await ask('symbols',dict(ids=[genes[i] for i in ids],species=source['species']))
        for i in ids:
            genes[i] = mapping.get(genes[i]) or genes[i]
        source['mapped'] = len(mapping)
    positions = {cell:i for i,cell in enumerate(cells)}
    if len(positions) != len(cells):
        raise ValueError('同一文库中存在重复细胞编号，无法唯一匹配作者注释。')
    use = [positions[r['cell']] for r in obs]
    source['input_cells'] = len(cells)
    source['excluded'] = len(cells)-len(obs)
    if isinstance(matrix,LibraryBlocks):
        matrix.restrict(use)
        return matrix,genes,obs
    return (matrix if len(use)==len(cells) else matrix[use]),genes,obs
