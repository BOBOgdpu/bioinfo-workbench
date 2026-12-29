"""Read expression data from RDS without launching R or dispatching R classes."""
import hashlib
import io
import re
import sys
import tempfile
import zipfile

import numpy as np
from scipy import sparse


_RDATA_WHEEL = ('https://files.pythonhosted.org/packages/29/ef/'
                'acc15553b522a3710837520a76556958d533753d27e5ead18a8600159398/'
                'rdata-1.1.0-py3-none-any.whl')
_RDATA_SHA256 = '12efb7597725d6db6cc78d84eb522a9634008f8fce1c2733b7fd42b9013bc41f'


async def _rds_parser(get):
    if 'rdata.parser' in sys.modules:
        return sys.modules['rdata.parser']
    if 'ensure_rds' in globals():
        await ensure_rds()
    wheel = await get(_RDATA_WHEEL)
    if hashlib.sha256(wheel).hexdigest() != _RDATA_SHA256:
        raise ValueError('RDS 解析组件校验失败。')
    # Only the parser and NA helpers need NumPy. Leave the optional conversion
    # layer (pandas and xarray) out of the browser worker.
    root = tempfile.mkdtemp(prefix='rds-parser-')
    with zipfile.ZipFile(io.BytesIO(wheel)) as package:
        for module in ('missing', 'parser/__init__', 'parser/_parser',
                       'parser/_xdr', 'parser/_binary', 'parser/_ascii'):
            package.extract('rdata/'+module+'.py', root)
    sys.path.insert(0, root)
    import rdata.parser
    return rdata.parser


def _r_text(node):
    if node.value is None:
        return ''
    return node.value.decode('latin-1' if node.info.gp & 4 else 'utf-8')


def _r_attrs(node):
    result = {}
    pair = node.attributes
    while pair is not None and pair.info.type.name == 'LIST':
        tag = pair.tag
        if tag.info.type.name == 'REF':
            tag = tag.referenced_object
        value, pair = pair.value
        result[_r_text(tag.value)] = value
    return result


def _r_strings(node):
    if node is None or node.info.type.name in ('NIL', 'NILVALUE'):
        return []
    if node.info.type.name == 'STR':
        return [_r_text(s) for s in node.value]
    if node.info.type.name not in ('INT', 'REAL', 'LGL'):
        return []
    levels = _r_strings(_r_attrs(node).get('levels'))
    if levels:
        return [levels[i-1] if 1 <= i <= len(levels) else '' for i in np.ma.filled(node.value, 0)]
    return ['' if np.ma.is_masked(v) or not np.isfinite(v) else str(v) for v in node.value]


def _r_fields(node):
    fields = _r_attrs(node)
    if node.info.type.name == 'VEC':
        names = _r_strings(fields.get('names'))
        if len(set(names)) != len(names):
            raise ValueError('RDS 含重复字段，无法判断计数层。')
        return dict(zip(names, node.value))
    return fields


def _r_meta(node):
    if node is None:
        return {}
    columns = _r_fields(node)
    cells = _r_strings(_r_attrs(node).get('row.names'))
    # R data frames can have compressed automatic row numbers, which cannot
    # be used to assign a donor or label to a barcode by column position.
    if not cells or not all(cells):
        id_field = next((name for name in ('barcode', 'cell', 'cell_id') if name in columns), None)
        cells = _r_strings(columns.get(id_field))
    metadata = {cell:{} for cell in cells}
    if len(cells) != len(metadata):
        raise ValueError('RDS 细胞元数据中存在重复条码。')
    for column, vector in columns.items():
        values = _r_strings(vector)
        if len(values) == len(cells):
            name = re.sub(r'[\s_.-]+', ' ', column.lower()).strip()
            for cell, value in zip(cells, values):
                metadata[cell][name] = value
    return metadata


def _r_dimnames(slots):
    labels = slots.get('Dimnames') or slots.get('dimnames')
    if labels is None or labels.info.type.name != 'VEC' or len(labels.value) != 2:
        return [], []
    return tuple(_r_strings(v) for v in labels.value)


def _r_members(logmap, layer):
    slots = _r_attrs(logmap)
    names, layers = _r_dimnames(slots)
    if layer not in layers or not names:
        raise ValueError('Seurat v5 的 RNA 层缺少成员表。')
    membership = np.asarray(logmap.value).reshape((len(layers),len(names)))
    return [v for v,keep in zip(names,membership[layers.index(layer)]) if keep]


def _r_counts(node, layer=None, assay=None):
    slots = _r_attrs(node)
    genes, cells = _r_dimnames(slots)
    if layer is not None:
        genes = genes or _r_members(assay['features'], layer)
        cells = cells or _r_members(assay['cells'], layer)
    if not genes or not cells or not all(genes) or not all(cells):
        raise ValueError('RDS 表达矩阵需要基因名与细胞条码。')
    shape = (len(cells),len(genes))
    dim = slots.get('Dim') or slots.get('dim')
    if dim is None or tuple(dim.value) != shape[::-1]:
        raise ValueError('RDS 矩阵维度与基因名、条码不一致。')
    if {'x','i','p'} <= slots.keys():
        # R genes-by-cells CSC is directly the transpose of cells-by-genes CSR.
        values = np.asarray(slots['x'].value,dtype='f')
        indices = slots['i'].value
        indptr = slots['p'].value
        if len(values) != len(indices) or len(indptr) != len(cells)+1 or indptr[-1] != len(values):
            raise ValueError('dgCMatrix 的索引长度与计数不一致。')
        matrix = sparse.csr_matrix((values,indices,indptr),shape=shape)
        matrix.check_format(full_check=True)
    elif node.info.type.name in ('INT', 'REAL'):
        if np.ma.is_masked(node.value):
            raise ValueError('RDS 表达矩阵包含缺失值。')
        matrix = sparse.csr_matrix(node.value.reshape(shape),dtype='f')
    else:
        raise ValueError('仅支持数值矩阵或 dgCMatrix。')
    return matrix, genes, cells


def _r_assay(root):
    fields = _r_fields(root)
    metadata = _r_meta(fields.get('meta.data') or fields.get('metadata'))
    if 'assays' in fields:
        assays = _r_fields(fields['assays'])
        if 'RNA' not in assays:
            raise ValueError('Seurat 对象中缺少 RNA assay。')
        fields = _r_fields(assays['RNA'])
        if 'layers' in fields:
            counts = [(k,v) for k,v in _r_fields(fields['layers']).items()
                      if k=='counts' or k.startswith('counts.')]
            if not counts or len(counts)>1 and any(k=='counts' for k,_ in counts):
                raise ValueError('Seurat RNA counts 层缺失或存在重叠版本。')
            matrices = [_r_counts(value,name,fields) for name,value in counts]
            genes = matrices[0][1]
            if any(names!=genes for _,names,_ in matrices):
                raise ValueError('Seurat 各计数层基因不一致，请使用计算服务合并。')
            cells = [cell for _,_,barcodes in matrices for cell in barcodes]
            matrix = sparse.vstack([x for x,_,_ in matrices],format='csr')
            return matrix,genes,cells,metadata
        if 'counts' not in fields:
            raise ValueError('Seurat RNA assay 缺少原始 counts。')
    matrix,genes,cells = _r_counts(fields.get('counts',root))
    return matrix,genes,cells,metadata


async def read_rds(raw,get):
    parser = await _rds_parser(get)
    try:
        # Use only data nodes. Do not call any R method or class constructor.
        obj = parser.parse_data(raw,extension='.rds',expand_altrep=False).object
        matrix,genes,cells,metadata = _r_assay(obj)
    except (AssertionError, KeyError, TypeError, IndexError, AttributeError,
            NotImplementedError, RecursionError, UnicodeError) as error:
        raise ValueError('当前 RDS 对象结构需要计算服务解析。') from error
    if len(cells)!=len(set(cells)):
        raise ValueError('RDS 含重复细胞名，不能可靠匹配样本。')
    if metadata and not set(cells).intersection(metadata):
        raise ValueError('RDS 细胞元数据与表达矩阵的条码不匹配。')
    return matrix,genes,cells,[metadata.get(cell,{}) for cell in cells]
