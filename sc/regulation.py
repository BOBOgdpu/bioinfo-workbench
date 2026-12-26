"""pySCENIC consensus inference and evidence integration for one two-group run."""
import argparse
import hashlib
import json
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
import os
import shutil

import numpy as np
import pandas as pd
from scipy import io, sparse, stats

SEED = 2026
RUNS = 100
MIN_RUNS = 80
DATABASE = '*.genes_vs_motifs.rankings.feather'


def write(folder, name, table):
    tmp = folder / f'.{name}.{os.getpid()}.tmp'
    table.to_csv(tmp, sep='\t', index=False, na_rep='NA')
    tmp.replace(folder / (name + '.tsv'))


def load(folder, name, required):
    path = folder / (name + '.tsv')
    columns = required.split()
    if not path.exists() or not path.stat().st_size:
        return pd.DataFrame(columns=columns)
    frame = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)
    missing = set(columns) - set(frame)
    if missing:
        raise ValueError(f"{path.name}: missing {', '.join(sorted(missing))}")
    return frame


def bh(values):
    """BH across the finite tests in one declared family."""
    p = pd.to_numeric(values, errors='coerce').dropna().sort_values()
    q = p * len(p) / np.arange(1, len(p) + 1)
    return q.iloc[::-1].cummin().clip(upper=1).reindex(values.index)


def expression(folder, cells):
    mtx = next((p for p in (folder / 'counts.mtx', folder / 'counts.mtx.gz') if p.exists()), None)
    if mtx:
        counts = sparse.csr_matrix(io.mmread(mtx).T, dtype='float32')
        barcodes = folder / 'barcodes.tsv'
        if barcodes.exists():
            order = barcodes.read_text(encoding='utf-8-sig').splitlines()
            if order != list(cells.index):
                raise ValueError('barcodes.tsv and cells.tsv are not in the same order')
        genes = pd.read_csv(folder / 'genes.tsv', header=None, sep='\t',
                            dtype=str, keep_default_na=False).iloc[:, 0]
        if len(genes) == counts.shape[1] + 1 and genes.iat[0].lower() in {'gene', 'symbol'}:
            genes = genes.iloc[1:]
        genes = pd.Index(genes)
    else:
        import anndata
        data = anndata.read_h5ad(folder / 'cells.h5ad')
        if 'counts' not in data.layers:
            raise ValueError('Provide raw counts.mtx and genes.tsv or cells.h5ad with layers["counts"]')
        counts = sparse.csr_matrix(data[cells.index, :].layers['counts'], dtype='float32')
        genes = data.var_names
    if counts.shape != (len(cells), len(genes)) or not genes.is_unique:
        raise ValueError('Expected genes × cells counts aligned to unique genes.tsv and cells.tsv IDs')
    audit = folder / 'core.json'
    expected = audit.exists() and json.loads(audit.read_text()).get('count_kind') == 'rsem_expected'
    if not np.isfinite(counts.data).all() or (counts.data < 0).any() or (not expected and (counts.data % 1).any()):
        raise ValueError('Expected finite nonnegative counts in the declared input scale')
    depth = np.asarray(counts.sum(axis=1)).ravel()
    if (depth == 0).any():
        raise ValueError('Remove zero-depth cells before SCENIC')
    keep = np.asarray((counts > 0).sum(axis=0)).ravel() >= 3
    x = counts[:, keep].multiply((1e4 / depth)[:, None]).toarray()
    np.log1p(x, out=x)
    variable = np.ptp(x, axis=0) > 0
    return pd.DataFrame(x[:, variable], columns=genes[keep][variable], index=cells.index)


def checkpoint_directory(x, factors, params):
    location = os.environ.get('SCENIC_CACHE')
    if not location:
        return None
    # Invalidate partial fits when the matrix, feature order, TFs or fitter change.
    versions = {name: version(name) for name in ('arboreto', 'scikit-learn', 'numpy')}
    settings = [list(x.index), list(x.columns), list(factors), params, versions, SEED, RUNS]
    digest = hashlib.sha256(json.dumps(settings, sort_keys=True).encode())
    for i in range(0, len(x), 256):
        digest.update(np.ascontiguousarray(x.iloc[i:i + 256]).view(np.uint8))
    cache = Path(location) / digest.hexdigest()
    cache.mkdir(parents=True, exist_ok=True)
    return cache


def fit_consensus(folder, x, factors, workers):
    from arboreto.core import SGBM_KWARGS, infer_partial_network
    from joblib import Parallel, delayed

    cache = checkpoint_directory(x, factors, SGBM_KWARGS)
    hits = np.zeros((len(factors), x.shape[1]), dtype=np.uint8)
    weights = np.zeros(hits.shape, dtype=np.float64)
    totals = np.zeros((RUNS, 2), dtype=np.int64)
    tf_data = x[factors].to_numpy()
    names = list(factors)
    audit = {begin: [] for begin in range(0, x.shape[1], 256)}
    if cache:
        for begin in audit:
            path = cache / f'{begin}.npz'
            if path.is_file():
                with np.load(path, allow_pickle=False) as state:
                    block = slice(begin, begin + 256)
                    hits[:, block] = state['hits']
                    weights[:, block] = state['weights']
                    completed = state['audit']
                    totals[:len(completed)] += completed
                    audit[begin] = completed.tolist()
    with Parallel(n_jobs=workers) as pool:
        for i in range(RUNS):
            for begin in audit:
                block = slice(begin, begin + 256)
                if i < len(audit[begin]):
                    continue
                parts = pool(delayed(infer_partial_network)(
                    'GBM', SGBM_KWARGS, tf_data, names, gene, x[gene].to_numpy(), seed=SEED+i
                ) for gene in x.columns[block])
                edges = pd.concat(parts, ignore_index=True)
                edges = edges[edges.importance > 0].drop_duplicates(['TF', 'target'])
                coords = factors.get_indexer(edges.TF), x.columns.get_indexer(edges.target)
                hits[coords] += 1
                weights[coords] += edges.importance.to_numpy()
                counts = (len(edges), edges.target.nunique())
                totals[i] += counts
                audit[begin].append(counts)
                if cache:
                    path = cache / f'{begin}.npz'
                    temp = path.with_suffix(f'.{os.getpid()}.tmp')
                    with temp.open('wb') as stream:
                        np.savez(stream, audit=audit[begin], hits=hits[:, block], weights=weights[:, block])
                    temp.replace(path)
                print(f'GRNBoost2 {i+1}/{RUNS} · {min(begin+256, x.shape[1])}/{x.shape[1]} targets', flush=True)
            if not totals[i, 0]:
                raise RuntimeError(f'No valid GRNBoost2 edges in round {i+1}, consensus not computed')
    report = pd.DataFrame(totals, columns=['edges', 'targets'])
    report.insert(0, 'seed', np.arange(SEED, SEED+RUNS))
    report.insert(0, 'round', np.arange(1, RUNS+1))
    write(folder, 'grn_runs', report)
    a, b = np.where(hits >= MIN_RUNS)
    consensus = pd.DataFrame(dict(TF=factors[a], target=x.columns[b],
                                  importance=weights[a, b] / hits[a, b], runs=hits[a, b]))
    write(folder, 'grn_consensus', consensus)
    return consensus


def infer(folder, resource, x):
    from ctxcore.rnkdb import FeatherRankingDatabase
    from pyscenic.aucell import aucell
    from pyscenic.prune import prune2df
    from pyscenic.transform import df2regulons
    from pyscenic.utils import modules_from_adjacencies, load_motif_annotations

    annotations = resource / 'motifs.tbl'
    databases = [FeatherRankingDatabase(str(p), p.stem) for p in sorted(resource.glob(DATABASE))]
    factors = x.columns.intersection((resource / 'allTFs.txt').read_text(encoding='utf-8-sig').split())
    annotated = load_motif_annotations(str(annotations)).index.get_level_values(0)
    if len(factors) < 2 or factors.intersection(annotated).empty:
        raise ValueError('Need ≥2 detected TF symbols and matching genes in motifs.tbl. Check species and IDs.')
    if any(len(x.columns.intersection(db.genes)) < 20 for db in databases):
        raise ValueError('Fewer than 20 expression genes match a cisTarget ranking. Check gene IDs and species.')

    workers = max(1, int(os.environ.get('SCENIC_WORKERS', '2')))
    consensus = fit_consensus(folder, x, factors, workers)
    if consensus.empty:
        raise ValueError('No positive-importance edges occurred in ≥80/100 rounds')
    modules = modules_from_adjacencies(consensus[['TF', 'target', 'importance']], x,
                                       min_genes=20, keep_only_activating=True)
    if not modules:
        raise ValueError('No positive co-expression modules with at least 20 genes for motif pruning')
    motifs = prune2df(databases, modules, str(annotations), rank_threshold=1500,
                      auc_threshold=.05, nes_threshold=3, motif_similarity_fdr=.001,
                      client_or_address='dask_multiprocessing', num_workers=workers)
    if motifs.empty:
        raise ValueError('No regulatory modules retained after cisTarget pruning (NES ≥ 3)')
    motif_table = motifs.copy()
    motif_table.columns = motif_table.columns.get_level_values(-1)
    write(folder, 'regulon_motifs', motif_table.reset_index())
    regulons, links = [], []
    for reg in df2regulons(motifs):
        # pySCENIC adds the TF itself during module construction. Do not treat
        # that synthetic self-link as either a target or evidence for activity.
        targets = {g:w for g, w in reg.gene2weight.items() if g != reg.transcription_factor}
        if targets:
            regulons.append(reg.copy(gene2weight=targets))
            links.extend((reg.transcription_factor, gene, reg.name) for gene in sorted(targets))
    if not regulons:
        raise ValueError('No non-self motif-supported targets')
    links = pd.DataFrame(links, columns=['TF', 'target', 'regulon']).merge(
        consensus, on=['TF', 'target'], validate='one_to_one')
    write(folder, 'regulon_edges', links)
    auc = aucell(x, regulons, auc_threshold=.05, seed=SEED, num_workers=workers)
    auc = auc.loc[x.index].rename_axis(index='cell')
    write(folder, 'aucell', auc.reset_index())
    return links, auc


def compare_activity(folder, cells, auc, reference, test):
    # Equal weight for each sample of a donor and each donor in a group.
    samples = auc.groupby([cells.cell_type, cells.group, cells.donor, cells['sample']]).mean()
    donors = samples.groupby(level=[0, 1, 2]).mean()
    write(folder, 'regulon_donors', donors.reset_index())
    write(folder, 'regulon_means', donors.groupby(level=[0, 1]).mean().reset_index())
    rows = []
    paired_design = cells.groupby('donor').group.nunique().gt(1).any()
    for cell_type, scores in donors.groupby(level=0):
        scores = scores.droplevel(0)
        ref, case = [scores[scores.index.get_level_values(0) == g].droplevel(0) for g in (reference, test)]
        paired = ref.index.intersection(case.index)
        for reg in auc.columns:
            p = effect = np.nan
            if paired_design:
                method = 'Wilcoxon signed-rank, complete pairs'
                diff = case.loc[paired, reg] - ref.loc[paired, reg]
                if len(paired):
                    effect = diff.median()
                if len(paired) >= 3:
                    p = stats.wilcoxon(diff).pvalue if diff.ne(0).any() else 1.
            else:
                method = 'Wilcoxon rank-sum, independent donors'
                effect = case[reg].median() - ref[reg].median()
                if min(len(ref), len(case)) >= 3:
                    p = stats.mannwhitneyu(case[reg], ref[reg], alternative='two-sided').pvalue
            rows.append(dict(cell_type=cell_type, regulon=reg, method=method, n_reference=len(ref),
                             n_test=len(case), pairs=len(paired), delta=effect, p=p))
    tests = pd.DataFrame(rows)
    tests['padj'] = bh(tests.p)
    tests['magnitude'] = tests.delta.abs()
    tests = tests.sort_values(['padj', 'magnitude'], ascending=[True, False]).drop(columns='magnitude')
    write(folder, 'regulon_tests', tests)
    return tests


def plots(folder, cells, auc, tests, links):
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    from matplotlib.colors import CenteredNorm
    import networkx as nx

    def save(name):
        plt.savefig(folder / (name + '.png'), dpi=300, bbox_inches='tight')
        plt.close()

    order = tests.regulon.unique()[:20]
    effect = tests.pivot(index='regulon', columns='cell_type', values='delta').loc[order]
    q = tests.pivot(index='regulon', columns='cell_type', values='padj').loc[order]
    fig, ax = plt.subplots(figsize=(max(5, .55*len(effect.columns)), max(3, .32*len(order))))
    m = ax.imshow(effect, cmap='RdBu_r', norm=CenteredNorm(), aspect='auto')
    ax.set_xticks(range(len(effect.columns)), effect.columns, rotation=50, ha='right')
    ax.set_yticks(range(len(order)), order)
    for i, j in np.argwhere(q.to_numpy() < .05):
        ax.text(j, i, '*', ha='center', va='center', fontweight='bold', color='black')
    ax.set_title('Donor-level AUCell contrasts\n* BH-adjusted P < 0.05')
    fig.colorbar(m, ax=ax, label='Median shift (test − reference)')
    save('regulon_heatmap')

    if {'UMAP1', 'UMAP2'} <= set(cells):
        name = order[0]
        fig, ax = plt.subplots(figsize=(6, 5))
        points = ax.scatter(cells.UMAP1.astype(float), cells.UMAP2.astype(float), c=auc[name],
                            s=5, linewidths=0, cmap='viridis')
        ax.set(title=name + ' activity', xlabel='UMAP 1', ylabel='UMAP 2')
        fig.colorbar(points, ax=ax, label='AUCell score')
        save('regulon_umap')

    # All directed edges are available for import into Cytoscape.
    graph = nx.from_pandas_edgelist(links, source='TF', target='target',
                                    edge_attr=['importance', 'runs', 'regulon'], create_using=nx.DiGraph())
    nx.write_graphml(graph, folder / 'regulon_network.graphml')
    view = links[links.regulon.isin(order[:3])].sort_values('importance', ascending=False)
    view = view.groupby('TF').head(5).sort_values('TF')
    targets = list(view.target.unique())
    fig, ax = plt.subplots(figsize=(6, max(3, .34*len(targets))))
    def layer(names, x, color, side):
        points = dict(zip(names, (np.arange(len(names)) + .5)/len(names)))
        for gene, y in points.items():
            ax.text(x, y, gene, color=color, va='center', ha=side, weight='bold')
        return points
    regulators = layer(view.TF.unique(), 0, '#284960', 'right')
    positions = layer(targets, 1, '#106e69', 'left')
    for row in view.itertuples():
        ax.annotate('', (.98, positions[row.target]), (.02, regulators[row.TF]),
                    arrowprops={'arrowstyle':'->', 'color':'#718798'})
    ax.set(xlim=(-.48, 1.48), ylim=(0, 1), title='Predicted TF → target links\nUp to five targets per TF')
    ax.axis('off')
    save('regulon_network')


def enrichment(links, sets, universe):
    """One-sided ORA. Zero-overlap tests remain in the correction family."""
    targets = {reg: set(x.target) & universe for reg, x in links.groupby('regulon')}
    rows = []
    for term, genes in sets.items():
        members = genes & universe
        if not members:
            continue
        for reg, geneset in targets.items():
            if not geneset:
                continue
            overlap = geneset & members
            rows.append(dict(regulon=reg, term=term, measured=len(universe), targets=len(geneset),
                             members=len(members), overlap=len(overlap), genes=';'.join(sorted(overlap))))
    result = pd.DataFrame(rows)
    if result.empty:
        return result
    result['p'] = stats.hypergeom.sf(result.overlap-1, result.measured, result.members, result.targets)
    result['padj'] = bh(result.p)
    return result.sort_values('padj')


def clinical_targets(folder, cells, x, targets, reference, test):
    data = x.loc[:, sorted(targets)].copy()
    data['clinical'] = pd.to_numeric(cells.clinical, errors='coerce')
    sample = data.dropna().groupby([cells.donor, cells.group, cells['sample']]).mean()
    donors = sample.groupby(level=[0, 1]).mean()
    if (donors.clinical.groupby(level=0).nunique() > 1).any():
        values = (donors.xs(test, level=1) - donors.xs(reference, level=1)).dropna()
        method = 'paired donor changes'
    else:
        values = donors.groupby(level=0).mean()
        method = 'donor means'
    if len(values) < 4 or values.clinical.nunique() < 2:
        return pd.DataFrame()
    rows = []
    for gene in sorted(targets):
        if values[gene].nunique() > 1:
            rho, p = stats.spearmanr(values[gene], values.clinical)
            rows.append(dict(gene=gene, donors=len(values), method=method, rho=rho, p=p))
    result = pd.DataFrame(rows)
    if not result.empty:
        result['padj'] = bh(result.p)
        write(folder, 'regulon_clinical', result.sort_values('padj'))
    return result


def selected(frame):
    return frame.selected.str.lower().isin(['true', '1', 'yes'])


def integrate(args, cells, links, tests, x, report):
    folder, focus = args.folder, args.focus
    measured = load(folder, 'modules', 'network module gene kME hub')
    modules = measured[~measured.module.str.lower().isin(['gray','grey','unassigned','0','na'])]
    traits = load(folder, 'module_traits', 'network module trait selected')
    traits = traits[selected(traits)]
    keys = ['network','module']
    hub_pool = modules
    if args.plan == 3:
        hub_pool = modules.merge(traits[keys].drop_duplicates(), on=keys)
    hubs = set(hub_pool.loc[hub_pool.hub.str.lower().isin(['true','1','yes']), 'gene'])
    tf = set(links.TF)
    candidates = [(g, focus, 'hub') for g in hubs] + [(g, focus, 'TF') for g in tf]
    chat = load(folder, 'cellchat', 'source target ligand receptor delta')
    chat = chat[pd.to_numeric(chat.delta, errors='coerce').abs() > 0].copy()
    overlap = []
    for role, location in [('ligand','source'), ('receptor','target')]:
        flags = []
        partners = chat.get(role + '_genes', chat[role])
        for partner, cell in zip(partners, chat[location]):
            # Keep database complex names intact if a subunit list is unavailable.
            genes = set(partner.split(';')) - {''}
            candidates.extend((g, cell, role) for g in genes)
            hits = genes & tf
            if not focus or cell == focus:
                hits |= genes & hubs
            flags.append(';'.join(sorted(hits)))
        chat[role+'_overlap'] = flags
        overlap.append(chat[role+'_overlap'].ne(''))
    if len(chat):
        matches = chat[overlap[0] | overlap[1]]
        write(folder, 'communication_overlap', matches)
        report('CellChat overlap', 'completed', f'{len(matches)}/{len(chat)} nonzero changes with hub/TF overlap. Descriptive only.')
    else:
        report('CellChat overlap', 'skipped', 'No nonzero probability differences in cellchat.tsv')

    de = load(folder, 'de', 'cell_type gene log2FC p padj')
    if candidates:
        panel = pd.DataFrame(sorted(set(candidates)), columns=['gene','cell_type','role'])
        if not focus:
            loose = panel[panel.cell_type == ''].drop(columns='cell_type')
            types = cells[['cell_type']].drop_duplicates()
            panel = pd.concat([panel[panel.cell_type != ''], loose.merge(types, how='cross')])
        checks = panel.merge(de, how='left', on=['cell_type','gene'], validate='many_to_one')
        q = pd.to_numeric(checks.padj, errors='coerce')
        checks['evidence'] = np.select([q.isna(), q < .05], ['not tested','BH < 0.05'], default='BH ≥ 0.05')
        write(folder, 'candidate_evidence', checks)
        report('Pseudobulk overlap', 'completed' if q.notna().any() else 'skipped',
               f'{q.notna().sum()}/{len(panel)} candidate roles tested in de.tsv, {(q < .05).sum()} with BH < 0.05. Same-cohort evidence.')
    else:
        report('Pseudobulk overlap', 'skipped', 'No candidate hubs, TFs or communication genes')

    beam = load(folder, 'beam', 'gene padj')
    beam = beam[pd.to_numeric(beam.padj, errors='coerce') < .05]
    if len(beam) and len(modules):
        joined = beam.merge(modules, on='gene').merge(links, how='left', left_on='gene', right_on='target')
        write(folder, 'branch_overlap', joined)
        report('BEAM overlap', 'completed', f'{joined.gene.nunique()} branch genes in modules. ' +
               (f'{joined.dropna(subset=["TF"]).gene.nunique()} also in regulons.' if tf else 'SCENIC unavailable.'))
    else:
        report('BEAM overlap', 'skipped', 'Requires significant beam.tsv genes (BH < 0.05) and modules.tsv')
    if args.plan == 1 or not tf or modules.empty or tests.empty:
        if args.plan != 1:
            report('Regulatory axes', 'skipped', 'Requires modules.tsv, motif-supported targets and AUCell tests')
        return

    if args.plan == 2:
        preservation = load(folder, 'module_preservation', 'network module selected')
        hits = preservation[selected(preservation)].copy()
        hits['trait'] = 'low preservation'
        traits = pd.concat([traits, hits], ignore_index=True)
    tested = []
    for network, track in modules.groupby('network'):
        sets = {module:set(group.gene) for module, group in track.groupby('module')}
        background = set(measured.loc[measured.network == network, 'gene']) & set(x.columns)
        result = enrichment(links, sets, background)
        if not result.empty:
            tested.append(result.rename(columns={'term':'module'}).assign(network=network))
    if not tested:
        report('Regulatory axes', 'skipped', 'No common symbols in hdWGCNA and SCENIC')
        return

    combined = pd.concat(tested, ignore_index=True)
    write(folder, 'regulon_modules', combined)
    strong = combined[combined.padj < .05].merge(traits, on=keys, suffixes=('_enrichment','_trait'))
    active = tests[tests.padj < .05]
    if focus:
        active = active[active.cell_type == focus]
    axes = strong.merge(active, on='regulon', suffixes=('_module','_activity'))
    axes['TF'] = axes.regulon.map(links.set_index('regulon').TF.groupby(level=0).first())
    if args.plan == 3:
        if 'clinical' in cells:
            use = cells[cells.cell_type == focus] if focus else cells
            assoc = clinical_targets(folder, use, x.loc[use.index], set(links.target), args.reference, args.test)
        else:
            assoc = pd.DataFrame()
        if assoc.empty:
            report('Clinical targets', 'skipped', 'Requires varying clinical values and expression in ≥4 donors')
        else:
            hits = set(assoc.loc[assoc.padj < .05, 'gene'])
            axes['clinical_hits'] = [';'.join(sorted(set(g.split(';')) & hits)) for g in axes.genes]
            report('Clinical targets', 'completed', f'{len(hits)}/{len(assoc)} targets at BH < 0.05')
    axes['interpretation'] = 'computational hypothesis'
    write(folder, 'regulatory_axes', axes)
    report('Regulatory axes', 'completed' if len(traits) else 'skipped',
           f'{len(axes)} candidates. Selected module trait or low preservation, target ORA BH < 0.05 per network, AUCell BH < 0.05.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    parser.add_argument('plan', type=int, choices=[1, 2, 3])
    parser.add_argument('reference')
    parser.add_argument('test')
    parser.add_argument('focus')
    parser.add_argument('resource', type=Path)
    parser.add_argument('--integrate-only', action='store_true')
    parser.add_argument('--all-plans', action='store_true', help='Share one regulon fit across the same three-plan cohort.')
    args = parser.parse_args()
    folder = args.folder
    log = []

    def report(step, status, detail):
        print(f'{step} · {status} · {detail}', flush=True)
        log.append(dict(step=step, status=status, detail=detail))
        write(folder, 'regulation_status', pd.DataFrame(log))

    cells = load(folder, 'cells', 'cell sample donor group cell_type').set_index('cell', verify_integrity=True)
    if cells.empty or set(cells.group) != {args.reference, args.test}:
        raise ValueError('Expected cells.tsv for the two specified groups')
    links = pd.DataFrame(columns=['TF','target','regulon'])
    tests = pd.DataFrame()
    x = None
    missing = [f for f in ['allTFs.txt','motifs.tbl'] if not (args.resource / f).is_file()]
    if not list(args.resource.glob(DATABASE)):
        missing.append(DATABASE)
    for name in ['pyscenic','arboreto','ctxcore','dask','pyarrow','distributed','joblib']:
        try:
            installed = version(name)
            if name == 'pyscenic' and not installed.startswith('0.12.'):
                missing.append('pySCENIC 0.12.x')
        except PackageNotFoundError:
            missing.append(name)
    if missing or args.integrate_only:
        report('SCENIC', 'skipped', 'Integration-only run. No consensus GRN or regulon inference.' if args.integrate_only
               else 'Missing: ' + ', '.join(missing))
    else:
        try:
            x = expression(folder, cells)
            links, auc = infer(folder, args.resource, x)
            report('SCENIC', 'completed',
                   f"pySCENIC {version('pyscenic')}, {len(cells)} cells, {x.shape[1]} genes detected "
                   f"in ≥3 cells, variable log1p(CP10K). GRNBoost2 positive importance "
                   f"≥{MIN_RUNS}/{RUNS} runs (seeds {SEED}–{SEED+RUNS-1}), mean when present. "
                   "Positive modules ≥20, cisTarget rank 1500, NES ≥3, motif FDR ≤0.001. "
                   f"Weighted AUCell top 5%, seed {SEED}. {len(links)} links, {auc.shape[1]} regulons.")
            tests = compare_activity(folder, cells, auc, args.reference, args.test)
            valid = tests.p.notna().sum()
            report('AUCell tests', 'completed' if valid else 'skipped',
                   f'{(tests.padj < .05).sum()}/{valid} at global BH < 0.05. '
                   'Two-sided Wilcoxon on donor means, ≥3 per group or ≥3 complete pairs.')
            plots(folder, cells, auc, tests, links)
        except Exception as exc:
            report('SCENIC processing', 'failed', f'{type(exc).__name__}: {exc}')

    # Reuse the same inference only inside this job. Rebuild overlaps for each
    # network and its own set of candidate genes, traits and communication results.
    baseline = log.copy()
    first = folder
    for plan in ((1, 2, 3) if args.all_plans else (args.plan,)):
        folder = first.parent / f'plan{plan}' if args.all_plans else first
        args.folder, args.plan = folder, plan
        log = baseline.copy()
        if folder != first:
            if not (folder / 'cells.tsv').samefile(first / 'cells.tsv'):
                raise ValueError('Three-plan integration requires a shared cohort')
            if not links.empty:
                for file in first.iterdir():
                    if file.name.startswith(('grn_', 'aucell.', 'regulon_')) and file.suffix in {'.png', '.pdf', '.tsv', '.graphml'}:
                        shutil.copyfile(file, folder / file.name)
        write(folder, 'regulation_status', pd.DataFrame(log))
        integrate(args, cells, links, tests, x, report)
        if plan == 2 and not links.empty:
            regulon_go(args, folder, x, links, report)


def regulon_go(args, folder, x, links, report):
    gmt = args.resource / 'go_bp.gmt'
    if not gmt.is_file():
        report('Regulon GO', 'skipped', 'Missing go_bp.gmt')
    else:
        sets = {}
        for line in gmt.read_text(encoding='utf-8-sig').splitlines():
            fields = line.split('\t')
            if len(fields) >= 3:
                sets.setdefault(fields[0], set()).update(fields[2:])
        go = enrichment(links, sets, set(x.columns))
        if go.empty:
            report('Regulon GO', 'skipped', 'No mapped terms in go_bp.gmt')
        else:
            write(folder, 'regulon_go', go)
            report('Regulon GO', 'completed', f'{(go.padj < .05).sum()}/{len(go)} hypergeometric tests at global BH < 0.05.')


if __name__ == '__main__':
    main()
