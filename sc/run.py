"""Run a two-condition single-cell study. Use a new directory per run."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import urllib.request
from zipfile import ZipFile, ZIP_DEFLATED

import pandas as pd

HERE = Path(__file__).resolve().parent
SITE = 'https://bobogdpu.github.io/bioinfo-workbench/'
LIBRARIES = {'go_bp.gmt':'GO_Biological_Process_2023.gmt', 'kegg.gmt':'KEGG_2021_Human.gmt'}


def save(frame, path):
    frame.to_csv(path, sep='\t', index=False, float_format='%.8g')


def attach_annotations(out, config):
    """Reuse the fitted embedding. Preserve all supplied per-cell labels."""
    import anndata as ad
    from core import differential, composition
    from types import SimpleNamespace
    import numpy as np

    info = json.loads((out/'core.json').read_text())
    if info.get('cell_type') != 'cluster only':
        return 'Supplied cell-type labels retained, see annotation.tsv for cluster review.'
    labels = pd.read_table(out/'annotation.tsv', dtype=str, keep_default_na=False).set_index('cluster')
    mapping = labels.candidate[labels.candidate.ne('')]
    if not len(mapping):
        return 'No confident proxy labels. Results use cluster IDs.'
    obj = ad.read_h5ad(out/'cells.h5ad')
    new = obj.obs.cluster.astype(str).map(mapping)
    obj.obs['cell_type'] = new.fillna(obj.obs.cell_type.astype(str))
    params = SimpleNamespace(reference=config['reference'], test=config['test'], cpus=1, min_cells=20, seed=2026)
    proportions, tests = composition(obj.obs, params.reference, params.test)
    de, audit = differential(obj.layers['counts'], obj.obs, obj.var_names, params)
    records = pd.read_table(out/'cells.tsv', dtype=str, keep_default_na=False)
    if not np.array_equal(records.cell, obj.obs_names):
        raise ValueError('Cell order changed.')
    records['cell_type'] = obj.obs.cell_type.to_numpy()
    info['cell_type'] = 'provisional'
    info['annotation'] = 'Cluster proposals from CellMarker scores or pruned SingleR. Manual review required.'
    stage = out/'reviewed'
    stage.mkdir()
    for name, frame in [('de', de), ('de_audit',audit), ('composition',proportions),
                        ('composition_tests',tests), ('cells',records)]:
        save(frame, stage/(name+'.tsv'))
    (stage/'core.json').write_text(json.dumps(info, ensure_ascii=False))
    obj.write_h5ad(stage/'cells.h5ad', compression='gzip')
    for item in stage.iterdir():
        item.replace(out/item.name)
    stage.rmdir()
    return info['annotation']


def package(out):
    """Portable result tables and figures. Large intermediate objects stay in the run folder."""
    with ZipFile(out/'results.zip','w',ZIP_DEFLATED,compresslevel=6) as archive:
        for path in sorted(out.iterdir()):
            if path.suffix in {'.tsv','.png','.pdf','.json','.graphml'} and path.is_file():
                archive.write(path,path.name)


def run(job, out, no_r=False, core_r=False):
    cfg = json.loads((job/'config.json').read_text(encoding='utf-8-sig'))
    ref, test = cfg['reference'], cfg['test']
    plan = int(cfg['plan'])
    species, tissue = cfg.get('species','human'), cfg.get('tissue','')
    if not ref.strip() or not test.strip() or ref == test or plan not in (1,2,3) or species not in ('human','mouse'):
        raise ValueError('Check species, reference, test and plan.')
    out.mkdir(parents=True,exist_ok=False)
    log = []

    def record(step, status, detail):
        print(f'{step} · {status} · {detail}',flush=True)
        log.append(dict(step=step,status=status,detail=detail))
        save(pd.DataFrame(log), out/'run_status.tsv')

    def execute(label, args, required=False):
        print(f'Running {label}',flush=True)
        try:
            subprocess.run([str(s) for s in args],check=True)
            record(label,'completed','See the output tables and individual stage logs.')
            return True
        except (OSError,subprocess.CalledProcessError) as error:
            record(label,'failed',str(error))
            if required:
                raise
            return False

    res = job/'resources'
    res.mkdir(exist_ok=True)
    if cfg.get('example'):
        if species!='human' or (ref,test)!=('CTRL','STIM'):
            raise ValueError('The example is human CTRL vs STIM.')
        src = out/'source'
        execute('GEO', [sys.executable,HERE/'example.py','--out',src,'--cache',job/'geo_cache'], True)
        shutil.copyfile(src/'source.json',out/'source.json')
        cfg.update(doublets='none',tissue='PBMC',name='GSE96583')
        tissue = 'PBMC'
    else:
        src = job
    mat = next((src/f for f in ('counts.h5ad','counts.tsv.gz','counts.tsv','matrix.mtx','matrix.mtx.gz','counts.mtx','counts.mtx.gz')
                if (src/f).is_file()),None)
    if mat is None:
        raise ValueError('Missing counts.h5ad, counts.tsv[.gz] or 10x matrix.mtx[.gz].')
    if no_r and (cfg.get('doublets','none')!='none' or (job/'soup').is_dir()):
        raise ValueError('Doublet removal and SoupX require R. Use the core or advanced R setup.')
    command = [sys.executable,HERE/'core.py','--out',out,'--counts',mat,'--reference',ref,'--test',test]
    if (src/'meta.tsv').exists():
        command.extend(['--meta',src/'meta.tsv'])
    for key in ('min_genes','max_mito','min_counts','max_counts','hvg','pcs','resolution','harmonize','doublets','doublet_rate','pk'):
        if key in cfg:
            command.extend(['--'+key.replace('_','-'),cfg[key]])
    if (res/'marker_genes.txt').exists():
        command.extend(['--marker-genes',res/'marker_genes.txt'])
    if (job/'soup').is_dir():
        command.extend(['--soup',job/'soup'])
    execute('Scanpy / PyDESeq2',command,True)
    with_r = not no_r and bool(shutil.which('Rscript'))
    if with_r:
        execute('Annotation', ['Rscript',HERE/'annotate.R',out,res,species,tissue,cfg.get('disease','')])
        if (out/'annotation.tsv').exists():
            try:
                record('Label review','completed',attach_annotations(out,cfg))
            except Exception as error:
                record('Label review','failed',str(error))
    else:
        record('R modules','unavailable','Run with Rscript and the required R packages to enable annotation, trajectory, network and communication.')
    m = pd.read_table(out/'cells.tsv', dtype=str, keep_default_na=False)
    counts = m.loc[~m.cell_type.isin(['Unknown','Unassigned'])].groupby(['cell_type','group']).size().unstack(fill_value=0)
    eligible = counts.loc[counts.min(axis=1)>0].sum(axis=1)
    focus = cfg.get('focus','').strip() or (eligible.idxmax() if len(eligible) else '')
    cfg['focus'] = focus
    (out/'config.json').write_text(json.dumps(cfg,ensure_ascii=False,indent=2))
    if with_r and core_r:
        record("Advanced R","skipped","Core R profile selected.")
    if with_r and not core_r:
        if focus not in eligible.index:
            record('Lineage','skipped','Choose one exact cell_type present in both conditions.')
        else:
            for name, url in LIBRARIES.items():
                path = res/name
                if not path.exists() and species=='human':
                    try:
                        with urllib.request.urlopen(SITE+url,timeout=60) as response:
                            data = response.read()
                        if b'\t' not in data[:1000]:
                            raise ValueError('Not a GMT library')
                        path.write_bytes(data)
                    except (OSError, ValueError) as err:
                        record(name,'unavailable',str(err))
                if path.exists():
                    shutil.copyfile(path, out/name)
            execute('Lineage and network',['Rscript',HERE/'advanced.R',out,plan,ref,test,focus,cfg.get('root',''),species])
        if plan>=2:
            execute('CellChat',['Rscript',HERE/'communication.R',out,ref,test,species])
    scenic = os.environ.get('SCENIC_PYTHON',sys.executable)
    regulation = [scenic,HERE/'regulation.py',out,plan,ref,test,focus,res]
    if os.environ.get('SCENIC_DISABLED')=='1':
        regulation.append('--integrate-only')
    execute('Regulatory evidence',regulation)
    if with_r and ((out/'aucell.tsv').exists() or plan==3):
        execute('Seurat / inferCNV',['Rscript',HERE/'clinical.R',out,res if plan==3 and not core_r else out])
    package(out)
    print(out/'results.zip',flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('job',type=Path)
    parser.add_argument('out',type=Path)
    parser.add_argument('--no-r',action='store_true',help='Run only Python modules. Use input with prefiltered singlets.')
    parser.add_argument('--core-r',action='store_true',help='Core R quality control and cell annotation only.')
    args = parser.parse_args()
    run(args.job.resolve(),args.out.resolve(),args.no_r,args.core_r)
