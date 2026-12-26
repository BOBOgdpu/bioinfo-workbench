"""Download a GEO series and create a full, two-condition Scanpy job."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import re
import shutil
import tempfile
import urllib.error
import urllib.request
from urllib.parse import unquote, quote, urlsplit

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


FTP = 'https://ftp.ncbi.nlm.nih.gov/geo/'
HGNC = 'https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt'
GROUP = ('disease state', 'disease status', 'disease', 'condition', 'group', 'treatment',
         'phenotype', 'diagnosis', 'genotype', 'stimulus', 'status')
DONOR = ('donor id', 'donor', 'patient id', 'patient', 'subject id', 'subject',
         'individual id', 'individual', 'islet unos id', 'mouse id', 'mouse')
LABEL = ('cell type', 'celltype', 'cell annotation', 'cell label', 'celltype annotation')
SPECIES = {'Homo sapiens': 'human', 'Mus musculus': 'mouse'}
TABLE = re.compile(r'\.(csv|txt|tab|tsv)(?:\.gz)?$', re.I)


def key(s):
    return re.sub(r'[\s_.-]+', ' ', s.strip().lower())


def fetch(url, dest):
    """Reuse completed downloads only. Never unpack GEO-provided paths directly."""
    if dest.is_file() and dest.stat().st_size:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(3):
        try:
            print('Downloading', dest.name, flush=True)
            with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
                local = Path(tmp) / 'data'
                with urllib.request.urlopen(url, timeout=180) as src, local.open('wb') as out:
                    expected = src.headers.get('Content-Length')
                    shutil.copyfileobj(src, out, length=1024**2)
                if not local.stat().st_size or (expected and int(expected) != local.stat().st_size):
                    raise OSError('Incomplete download of ' + dest.name)
                local.replace(dest)
            return dest
        except urllib.error.HTTPError as error:
            if error.code == 404 or attempt == 2:
                raise
        except OSError:
            if attempt == 2:
                raise


def series_tables(accession, root, cache):
    matrices = root + 'matrix/'
    try:
        single = fetch(matrices + accession + '_series_matrix.txt.gz', cache/'meta.gz')
        return sample_metadata(single)
    except urllib.error.HTTPError as error:
        if error.code != 404:
            raise
    with urllib.request.urlopen(matrices, timeout=60) as response:
        listing = response.read().decode()
    pattern = accession + r'-GPL\d+_series_matrix\.txt\.gz'
    names = sorted(set(re.findall(pattern, listing)))
    if not names:
        raise ValueError('GEO did not provide a Series Matrix sample sheet.')
    tables, files = [], []
    for name in names:
        samples, data = sample_metadata(fetch(matrices + name, cache/name))
        tables.append(samples)
        files.extend(data)
    return pd.concat(tables, ignore_index=True).fillna(''), list(dict.fromkeys(files))


def sample_metadata(meta):
    samples, files, pubmed_ids = [], [], []
    with gzip.open(meta, 'rt', encoding='utf-8-sig', errors='replace') as stream:
        for line in stream:
            if line.startswith('!series_matrix_table_begin'):
                break
            if line.startswith('!Series_pubmed_id'):
                pubmed_ids.extend(s for s in next(csv.reader([line], delimiter='\t'))[1:] if s.isdigit())
            if line.startswith('!Series_supplementary_file'):
                for url in next(csv.reader([line], delimiter='\t'))[1:]:
                    name = unquote(urlsplit(url).path.split('/')[-1])
                    if name and name not in ('.', '..', 'NONE') and not re.search(r'[/\\\x00-\x1f]', name):
                        files.append(name)
            if not line.startswith('!Sample_'):
                continue
            field, *values = next(csv.reader([line], delimiter='\t'))
            if field == '!Sample_title':
                samples = [{'title': title} for title in values]
            elif field in ('!Sample_characteristics_ch1', '!Sample_geo_accession',
                           '!Sample_organism_ch1', '!Sample_source_name_ch1'):
                for sample, value in zip(samples, values, strict=True):
                    if field == '!Sample_characteristics_ch1':
                        name, sep, term = value.partition(':')
                        if sep:
                            sample[key(name)] = term.strip()
                    else:
                        sample[field[8:]] = value.strip()
    if not samples:
        raise ValueError('GEO Series Matrix has no sample metadata.')
    table = pd.DataFrame(samples).fillna('')
    table.attrs['pubmed_ids'] = list(dict.fromkeys(pubmed_ids))
    return table, list(dict.fromkeys(files))


def field(frame, keys, binary=False):
    for k in keys:
        if k not in frame or frame[k].isna().any() or not frame[k].astype(str).str.strip().ne('').all():
            continue
        if not binary or frame[k].nunique() == 2:
            return k
    return None


def matrix_text(path, expected):
    """Read gene rows as bounded CSR blocks. Never subsample cells."""
    sep = ',' if '.csv' in path.name.lower() else '\t'
    opener = gzip.open if path.suffix.lower() == '.gz' else open
    genes, blocks = [], []
    with opener(path, 'rt', encoding='utf-8-sig') as source:
        header = next(csv.reader(source, delimiter=sep))
        batch = []
        cells = None
        for line in source:
            if not line.strip():
                continue
            line = line.rstrip('\r\n')
            name, marker, values = line.partition(sep)
            if not marker:
                raise ValueError('Expected gene-by-cell text counts.')
            if '"' in line:
                # Quoted numeric columns and commas inside quoted identifiers
                # must have the same meaning as in the header.
                name, *quoted = next(csv.reader([line], delimiter=sep, strict=True))
                values = sep.join(quoted)
                if any(sep in value for value in quoted):
                    raise ValueError('Invalid numeric column: ' + name)
            if cells is None:
                n = values.count(sep) + 1
                if len(header) not in (n, n+1):
                    raise ValueError('Matrix header differs from the number of columns.')
                cells = header[-n:]
            if values.count(sep) + 1 != n:
                raise ValueError('Inconsistent matrix width: ' + name)
            numbers = np.fromstring(values, sep=sep, dtype=np.float64)
            if len(numbers) != n or not np.isfinite(numbers).all() or numbers.min() < 0:
                raise ValueError('Invalid expression row: ' + name)
            if not expected and (numbers.max() > np.iinfo(np.int32).max or np.any(numbers != np.floor(numbers))):
                raise ValueError('Expected raw counts. Normalized expression cannot be used as counts.')
            genes.append(name)
            batch.append(numbers if expected else numbers.astype(np.int32))
            if len(batch) * n >= 2_000_000:
                blocks.append(sparse.csr_matrix(np.stack(batch)))
                batch = []
        if batch:
            blocks.append(sparse.csr_matrix(np.stack(batch)))
    if not blocks or not pd.Index(cells).is_unique or not pd.Index(genes).is_unique:
        raise ValueError('Check that the matrix is nonempty with unique cell IDs and features.')
    return ad.AnnData(sparse.vstack(blocks).T.tocsr(), obs=pd.DataFrame(index=cells),
                      var=pd.DataFrame(index=genes))


def gene_symbols(obj, species, cache):
    ids = obj.var_names.str.replace(r'\.\d+$', '', regex=True)
    if not ids.str.match(r'^ENS(MUS)?G\d+$').any():
        return None
    if species == 'human':
        source = HGNC
        names = ['ensembl_gene_id', 'symbol']
    else:
        source = FTP + 'rnaseq_counts/annot/Mouse.GRCm39.annot.tsv.gz'
        names = ['EnsemblGeneID', 'Symbol']
    path = fetch(source, cache / source.split('/')[-1])
    table = pd.read_table(path, usecols=names, dtype=str).dropna(subset=names)
    table = table.drop_duplicates(subset=names[0], keep=False)
    mapped = ids.map(table.set_index(names[0])[names[1]])
    use = mapped.notna() & ~mapped.duplicated(keep=False) & ~mapped.isin(obj.var_names)
    obj.var['original_id'] = obj.var_names
    obj.var_names = obj.var_names.where(~use, mapped)
    return dict(reference=source, unique_mappings=int(use.sum()))


def sample_lookup(samples):
    aliases = {}
    for idx, row in samples.iterrows():
        for name in ('geo_accession', 'title', 'source_name_ch1', 'sample id', 'sample name'):
            if not row.get(name, ''):
                continue
            label = row[name].lower()
            variants = {label, re.sub(r'^control(?=\d)', 'ctrl', label)}
            # Some submissions abbreviate numbered samples in the barcodes.
            # Require both a >=4-character prefix and the exact sample number,
            # and never resolve collisions by matrix order.
            numbered = re.fullmatch(r'([a-z]{5,})[-_ ]?(\d+)', label)
            if numbered:
                stem, suffix = numbered.groups()
                variants.update(stem[:n]+suffix for n in range(4, len(stem)+1))
            for value in variants:
                aliases.setdefault(value, set()).add(idx)
    return {k: next(iter(v)) for k, v in aliases.items() if len(v) == 1}


def companion_tables(files, download, job):
    """Only explicit marker/label tables qualify as author evidence."""
    annotations, panels, panel_names = [], [], []
    for name in files:
        if not TABLE.search(name) or not re.search(r'marker|annotat|meta[._-]?data|cell[._-]?type', name, re.I):
            continue
        if re.search(r'counts?|matrix', name, re.I):
            continue
        delimiter = ',' if '.csv' in name.lower() else '\t'
        table = pd.read_csv(download(name), sep=delimiter, dtype=str, keep_default_na=False)
        table.columns = [key(v) for v in table.columns]
        if not table.columns.is_unique:
            continue
        label = field(table, LABEL)
        gene = field(table, ('gene', 'symbol', 'gene symbol', 'marker', 'marker gene'))
        if label and gene and 'marker' in name.lower():
            panel = table[[label, gene]].drop_duplicates()
            panel.columns = ['cell_type', 'gene']
            panel = panel.loc[panel.gene.str.fullmatch(r'[A-Za-z0-9._-]+')]
            if not panel.empty:
                panels.append(panel)
                panel_names.append(name)
            continue
        barcode = field(table, ('cell', 'barcode', 'cell id', 'cell barcode', 'cellid', 'unnamed: 0'))
        if barcode and table[barcode].is_unique:
            annotations.append((name, table.set_index(barcode)))
    if panels:
        panel = pd.concat(panels).drop_duplicates()
        panel.to_csv(job/'resources'/'author_markers.tsv', sep='\t', index=False)
        (job/'resources'/'marker_genes.txt').write_text('\n'.join(panel.gene.unique())+'\n')
    return annotations, panel_names


def assign_library(obj, origin, samples, annotations):
    names = sample_lookup(samples)
    file_matches = {names[g.lower()] for g in re.findall(r'GSM\d+', origin, re.I) if g.lower() in names}
    meta = obj.obs.astype('string').fillna('').astype(str)
    meta.columns = [key(v) for v in meta.columns]
    if not meta.columns.is_unique:
        raise ValueError('Ambiguous metadata fields after normalizing column names.')
    for name, table in annotations:
        # A barcode shared by several physical captures is not a cell ID.
        if file_matches and len(table) != obj.n_obs:
            continue
        if obj.obs_names.isin(table.index).all():
            table = table.reindex(obj.obs_names)
            for col in table.columns.difference(meta.columns):
                meta[col] = table[col]
            meta['annotation file'] = name
    candidate = field(meta, ('sample', 'sample id', 'library', 'orig ident', 'gsm', 'geo accession'))
    lookup = []
    for cell in obj.obs_names:
        choices = [cell.lower(), re.split(r'[_:.-]', cell.lower())[0]]
        if candidate:
            choices.insert(0, meta.at[cell, candidate].lower())
        matches = {names[k] for k in choices if k in names}
        if file_matches:
            matches.update(file_matches)
        lookup.append(next(iter(matches)) if len(matches) == 1 else None)
    if None not in lookup:
        geo = samples.loc[lookup].set_axis(obj.obs_names)
        for k in geo.columns:
            if k in meta and k in GROUP + DONOR and geo[k].ne('').all() and meta[k].ne('').all():
                if not meta[k].str.lower().eq(geo[k].str.lower()).all():
                    raise ValueError(f'GEO and deposited metadata disagree on {k} for {origin}.')
            if k not in meta:
                meta[k] = geo[k]
    # A deposited per-library object can contain only one condition. Confirm
    # the two-condition design once, after combining all submitted libraries.
    elif not field(meta, GROUP) or not (field(meta, DONOR) or candidate):
        raise ValueError('Cannot match all cells unambiguously to GEO samples: ' + origin)
    if 'geo_accession' not in meta:
        meta['geo_accession'] = meta[candidate or field(meta, DONOR)]
        meta['source unit'] = 'embedded'
    else:
        meta['source unit'] = 'GSM'
    return meta


def configure(obj, meta):
    candidates = [name for name in GROUP if field(meta, [name], True)]
    if not candidates:
        raise ValueError('A unique two-condition design could not be identified.')
    grouping = candidates[0]
    # Two aliases of the same split are compatible. Distinct contrasts, e.g.
    # disease and treatment, need an explicit design instead of a guessed one.
    for other in candidates[1:]:
        if len(meta[[grouping, other]].drop_duplicates()) != 2:
            raise ValueError(f'Conflicting binary contrasts: {grouping}, {other}. Choose a condition in meta.tsv.')
    donor = field(meta, DONOR)
    groups = sorted(meta[grouping].unique(), key=lambda s:
                    not re.match(r'^(healthy|normal|control|non[- ]|ctrl|wild|untreated|vehicle|mock|wt\b)', s, re.I))
    if not donor and meta.geo_accession.is_unique:
        raise ValueError('Single-cell GSM records require an explicit donor field.')
    people = meta[donor or 'geo_accession'].astype(str)
    labels = next((name for name in LABEL if name in meta and meta[name].fillna('').ne('').any()), None)
    sample = people + '_' + meta[grouping]
    obj.obs = pd.DataFrame({'donor': people, 'sample': sample, 'group': meta[grouping],
                            'library': meta.geo_accession, 'gsm': meta.geo_accession.where(meta['source unit'].eq('GSM'), '')})
    if labels:
        obj.obs['cell_type'] = meta[labels].fillna('').replace('', 'Unassigned')
    for k in ('batch', 'clinical'):
        if k in meta and meta[k].ne('').all():
            obj.obs[k] = meta[k]
    return dict(group_field=grouping, donor_field=donor, annotation_field=labels,
                annotation_files=meta['annotation file'].unique().tolist() if 'annotation file' in meta else [],
                reference=groups[0], test=groups[1], cells=obj.n_obs, genes=obj.n_vars,
                donors=int(people.nunique()), cells_per_group=meta[grouping].value_counts().to_dict(),
                donor_note='' if donor else 'Sample IDs are proxy units. Donor independence is unverified.')


def write_job(obj, job, cfg, source):
    print(cfg, source, flush=True)
    obj.obs.index.name = 'cell'
    obj.obs.to_csv(job/'meta.tsv', sep='\t')
    obj.write_h5ad(job/'counts.h5ad', compression='gzip', compression_opts=1)
    (job/'source.json').write_text(json.dumps(source, indent=2, ensure_ascii=False))
    (job/'config.json').write_text(json.dumps(cfg, indent=2, ensure_ascii=False))
    return cfg


def prepare(accession, job, cache, plan=1):
    accession = accession.strip().upper()
    if not re.fullmatch(r'GSE\d{3,9}', accession) or plan not in (1,2,3):
        raise ValueError('Provide a GEO series accession and plan 1, 2 or 3.')
    job, cache = Path(job), Path(cache)
    (job/'resources').mkdir(parents=True, exist_ok=True)
    cfg = dict(name=accession, plan=plan, min_genes=200, max_mito=15, harmonize='auto')
    if accession == 'GSE96583':
        import example
        example.prepare(job, cache / accession)
        cfg.update(reference='CTRL', test='STIM', species='human', tissue='PBMC',
                   focus='CD14+ Monocytes', doublets='none')
        (job/'config.json').write_text(json.dumps(cfg, indent=2))
        return cfg
    root = FTP + 'series/' + accession[:-3] + 'nnn/' + accession + '/'
    series = cache / accession
    samples, files = series_tables(accession, root, series)
    organisms = samples.organism_ch1.unique()
    if len(organisms) != 1 or organisms[0] not in SPECIES:
        raise ValueError('One species per series is required (human or mouse).')
    species = SPECIES[organisms[0]]
    tissue = samples.get('tissue', samples.source_name_ch1)
    cfg.update(species=species, tissue=tissue.iloc[0] if tissue.nunique() == 1 else '')
    text = [f for f in files if TABLE.search(f) and re.search(r'counts?|raw[_.-]?matrix', f, re.I)
            and not re.search(r'normalized|cpm|tpm|bulk|pseudo|sparse|barcode|features|marker|annotation', f, re.I)]

    def download(name):
        return fetch(root+'suppl/'+quote(name), series/name)

    annotations, panels = companion_tables(files, download, job)
    if len(text) == 1:
        expected = 'rsem' in text[0].lower() and 'expected' in text[0].lower()
        obj = matrix_text(download(text[0]), expected)
        meta = assign_library(obj, text[0], samples, annotations)
        used = text
    else:
        obj, meta, used = combined_matrices(files, samples, download, annotations)
        expected = False
    source = {'source': accession, 'files': used, 'author_marker_files': panels,
              'pubmed_ids': samples.attrs.get('pubmed_ids', []), **configure(obj, meta)}
    cfg.update(reference=source['reference'], test=source['test'])
    source['gene_mapping'] = gene_symbols(obj, species, cache)
    if expected:
        cfg.update(doublets='none', max_counts=2147483647, min_cells=10)
        source['count_kind'] = 'rsem_expected'
        obj.obs['count_kind'] = 'rsem_expected'
    else:
        cfg.update(doublets='scrublet')
    return write_job(obj, job, cfg, source)


def combined_matrices(files, samples, download, annotations):
    from formats import ARCHIVE, supported, read_bundle
    accepted = [f for f in files if supported(Path(f))]
    if not accepted:
        raise ValueError('No supported raw matrix. GEO must supply gene counts or a serialized object with counts.')
    # Avoid merging alternative distributions of the same experiment.
    archives = [f for f in accepted if ARCHIVE.search(f)]
    h5ad = [f for f in accepted if re.search(r'\.h5ad(?:\.gz)?$', f, re.I)]
    accepted = h5ad or archives or accepted
    parts = []
    for origin, obj in read_bundle([download(f) for f in accepted]):
        meta = assign_library(obj, origin, samples, annotations)
        repeated = meta.geo_accession.nunique() == 1
        if repeated:
            meta['raw_barcode'] = obj.obs_names
            meta.index = obj.obs_names = meta.geo_accession.iloc[0] + ':' + obj.obs_names
        obj.obs = meta
        parts.append(obj)
    if not parts:
        raise ValueError('No expression matrix could be loaded.')
    if len(parts) == 1:
        result = parts[0]
    else:
        if not pd.Index(np.concatenate([m.obs_names for m in parts])).is_unique:
            raise ValueError('Overlapping matrix IDs across libraries. Choose one expression distribution.')
        result = ad.concat(parts, axis=0, join='inner')
        if not result.n_vars:
            raise ValueError('No shared gene IDs across libraries.')
    return result, result.obs.copy(), accepted


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('accession')
    parser.add_argument('job', type=Path)
    parser.add_argument('--cache', type=Path, default=Path('geo-cache'))
    parser.add_argument('--plan', type=int, choices=[1, 2, 3], default=1)
    args = parser.parse_args()
    prepare(args.accession, args.job, args.cache, args.plan)
