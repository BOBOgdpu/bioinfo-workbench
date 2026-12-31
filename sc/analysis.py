"""Single-cell analysis with group tests on donor-level summaries."""
import json
import re
import sys
import scipy
from collections import Counter, defaultdict
from itertools import combinations
import numpy as np
from scipy import sparse, special
from scipy.spatial import cKDTree
from scipy.sparse.linalg import eigsh, ArpackNoConvergence

SEED = 3401
MIN_CELLS = 5


def adjust(values):
    out = np.full(len(values),np.nan)
    idx = np.flatnonzero(np.isfinite(values))
    order = idx[np.argsort(values[idx])]
    q = values[order]*len(order)/np.arange(1,len(order)+1)
    out[order] = np.minimum(np.minimum.accumulate(q[::-1])[::-1],1)
    return out


def number(value):
    return float(value) if np.isfinite(value) else ''


def prepare_sparse(x,genes,scale):
    x = x.astype('f',copy=False)
    if x.nnz and (not np.isfinite(x.data.max()) or x.data.min()<0):
        raise ValueError('需要非负、有限的表达值。请提供计数或非中心化表达矩阵。')
    x.eliminate_zeros()
    # Resolve duplicate symbols before counting detected features. Never add log measurements.
    if len(set(genes))!=len(genes):
        index = {name:i for i,name in enumerate(dict.fromkeys(genes))}
        if scale=='counts':
            dest = [index[g] for g in genes]
            x = x @ sparse.csr_matrix((np.ones(len(dest),'f'),(np.arange(len(dest)),dest)),shape=(len(dest),len(index)))
        else:
            detected = x.getnnz(axis=0)
            representatives = {}
            for i,g in enumerate(genes):
                if g not in representatives or detected[representatives[g]]<detected[i]:
                    representatives[g] = i
            x = x[:,list(representatives.values())]
        genes = list(index)
    return x,genes,x.getnnz(axis=1),x.sum(axis=1).A1


def select_columns(x,columns):
    if hasattr(x,'blocks'):
        return x.select_columns(columns)
    return x[:,columns]


def preprocess(x, genes, obs, scale):
    packed = hasattr(x,'blocks')
    if packed:
        if len(set(genes))!=len(genes):
            raise ValueError('分块矩阵含重复的基因标识，请连接计算服务合并重复特征。')
        detected,total = x.prepare_counts()
    else:
        x,genes,detected,total = prepare_sparse(x,genes,scale)
    mt = [j for j,g in enumerate(genes) if g.upper().startswith('MT-')]
    has_mt = bool(mt) and scale=='counts'
    valid = (detected>200)&(total>0)
    if has_mt:
        mito = select_columns(x,mt).sum(axis=1).A1
        valid &= mito < .15*total
    qc = {}
    keep = []
    for i,r in enumerate(obs):
        sample = r['sample']
        entry = qc.setdefault(sample,dict(sample=sample,donor=r['donor'],group=r['group'],input=0,retained=0,author_doublets=0))
        entry['input'] += 1
        if re.search(r'doublet|multiplet', r['author'],re.I):
            entry['author_doublets'] += 1
        elif valid[i]:
            entry['retained'] += 1
            keep.append(i)
    if len(keep)<12:
        raise ValueError('过滤后细胞不足 12 个。请核对表达标度与组织质控阈值。')
    missing = {r['group'] for r in obs} - {obs[i]['group'] for i in keep}
    if missing:
        raise ValueError('质控后以下组别没有合格细胞，请重新选择分组或核对数据：'+'、'.join(sorted(missing)))
    if packed:
        x.normalize(keep,scale,total)
        return x,genes,[obs[i] for i in keep],list(qc.values()),has_mt
    if len(keep)!=len(obs):
        x = x[keep]
    x = x.tocsr()
    if scale=='counts':
        factors = 1e4/total[keep]
        for i,factor in enumerate(factors):
            x.data[x.indptr[i]:x.indptr[i+1]] *= factor
    if scale!='log':
        np.log1p(x.data,out=x.data)
        x.data /= np.log(2)
    return x,genes,[obs[i] for i in keep],list(qc.values()),has_mt


def reduce_dimensions(x):
    # Accumulate detection counts and sums for marker testing in this same pass.
    packed = hasattr(x,'blocks')
    totals = np.zeros(x.shape[1],dtype='f') if packed else x.sum(axis=0).A1
    detected = np.zeros(x.shape[1],dtype=np.int64) if packed else x.getnnz(axis=0)
    squares = np.zeros(x.shape[1],dtype='f')
    for start in range(0,x.shape[0],1024):
        block = x[start:start+1024]
        if packed:
            totals += block.sum(axis=0).A1
            detected += block.getnnz(axis=0)
        np.square(block.data,out=block.data)
        squares += block.sum(axis=0).A1
        del block
    means = totals / x.shape[0]
    var = squares / x.shape[0]-means*means
    idx = np.argsort(-var)[:2000]
    idx = idx[var[idx]>1e-6]
    if len(idx)<3:
        raise ValueError('过滤后可变基因不足。')
    selected = select_columns(x,idx)
    center = means[idx]
    # Apply centering as a rank-one term, keeping the cell-by-feature table sparse.
    def project(coefficients):
        return selected @ coefficients - center @ coefficients

    def transpose_project(scores):
        return selected.T @ scores - np.outer(center, scores.sum(axis=0))

    rng = np.random.default_rng(SEED)
    k = min(30,min(selected.shape)-1)
    # Randomized range finder with two power iterations and a small SVD.
    basis = project(rng.standard_normal((len(idx),k+8),dtype='f'))
    for _ in range(2):
        basis = np.linalg.qr(basis,mode='reduced')[0]
        basis = project(transpose_project(basis))
    basis = np.linalg.qr(basis,mode='reduced')[0]
    u,s,_ = np.linalg.svd(transpose_project(basis).T,full_matrices=False)
    return (basis @ (u[:,:k]*s[:k])).astype(float),len(idx),totals,detected


def graph_clusters(pc,progress=None,on_neighbors=None):
    n = len(pc)
    k = min(15,max(4,n//5))
    # Symmetric adaptive neighbourhood weights. The tiny self-loop handles isolated nodes.
    tree = cKDTree(pc)
    dist = np.empty((n,k+1),float)
    indices = np.empty((n,k+1),np.int32)
    for start in range(0,n,4096):
        end = min(start+4096,n)
        dist[start:end],indices[start:end] = tree.query(pc[start:end],k+1)
        if progress and n>4096:
            progress(f'构建联合近邻图 · {end:,} / {n:,} 个细胞')
    del tree
    # Tied distances can put another cell first or omit self from the query.
    # UMAP expects self at index zero. Keep k distinct non-self neighbors.
    for i in np.flatnonzero(indices[:,0]!=np.arange(n)):
        found = np.flatnonzero(indices[i]==i)
        end = found[0] if len(found) else k
        indices[i,1:end+1] = indices[i,:end]
        dist[i,1:end+1] = dist[i,:end]
        indices[i,0],dist[i,0] = i,0.
    if on_neighbors is not None:
        on_neighbors(indices,dist)
    weights = np.exp(-(dist[:,1:]/np.maximum(dist[:,-1:],1e-7))**2)
    a = sparse.csr_matrix((weights.ravel(),(np.arange(n).repeat(k),indices[:,1:].ravel())),shape=(n,n))
    a = a.maximum(a.T)+sparse.eye(n)*1e-7
    d = sparse.diags(a.sum(axis=1).A1**(-.5))
    z = d @ a @ d
    del a,d,dist,indices,weights
    if progress:
        progress('谱嵌入与聚类')
    clusters = max(2,min(16,round(np.sqrt(n/45))))
    rng = np.random.default_rng(SEED)
    try:
        values,vectors = eigsh(z,k=clusters+1,which='LA',tol=1e-5,maxiter=300,v0=rng.standard_normal(n))
        embedding = vectors[:,np.argsort(-values)[1:]]
    except ArpackNoConvergence:
        raise ValueError('近邻图谱分解未收敛，请检查文库间技术差异。')
    coords = embedding / np.maximum(np.linalg.norm(embedding,axis=1,keepdims=True),1e-8)
    centers = coords[rng.choice(n,clusters,replace=False)]
    assigned = np.full(n,-1)
    for _ in range(60):
        labels = (np.square(centers).sum(1)-2*coords@centers.T).argmin(axis=1)
        if np.array_equal(labels,assigned):
            break
        assigned = labels
        for c in range(clusters):
            members = coords[labels==c]
            if len(members):
                centers[c] = members.mean(axis=0)
    return embedding[:,:2], np.unique(assigned,return_inverse=True)[1]+1, k, clusters


def population_totals(x,rows):
    """Bound sparse slicing memory even if one cluster dominates the cohort."""
    expression = np.zeros(x.shape[1],dtype='f')
    detected = np.zeros(x.shape[1],dtype=np.int64)
    size = 1024 if hasattr(x,'blocks') or x.nnz>10_000_000 else len(rows)
    for start in range(0,len(rows),size):
        block = x[rows[start:start+size]]
        expression += block.sum(axis=0).A1
        detected += block.getnnz(axis=0)
    return expression,detected


def sample_mean(x,rows):
    if len(rows)<=1024 or (not hasattr(x,'blocks') and x.nnz<=10_000_000):
        return x[rows].mean(axis=0).A1
    total = np.zeros(x.shape[1],dtype=float)
    for start in range(0,len(rows),1024):
        total += x[rows[start:start+1024]].sum(axis=0).A1
    return total/len(rows)


def marker_stats(x,genes,labels,panels,all_sum,all_detected):
    markers,means,fractions = [],{},{}
    display = []
    for cluster in sorted(set(labels)):
        rows = np.flatnonzero(labels==cluster)
        n,rest = len(rows),x.shape[0]-len(rows)
        inside,freq = population_totals(x,rows)
        pct = freq/n
        outside = (all_detected-freq)/max(1,rest)
        effect = inside/n-(all_sum-inside)/max(1,rest)
        means[cluster] = inside/n
        fractions[cluster] = pct
        candidates = np.flatnonzero((pct>=.25)&(pct>outside)&(effect>.25))
        rank = candidates[np.argsort(-(pct[candidates]-outside[candidates])*effect[candidates])]
        if not rest:
            continue
        selected = 0
        for j in rank[:100]:
            gene = genes[j]
            markers.append(dict(cluster=str(cluster),gene=gene,difference=float(effect[j]),pct=float(pct[j]),pct_rest=float(outside[j])))
            if selected<3 and j not in display and not re.match(r'^(?:MT-|RP[SL]\d|ENS\w*G\d|\d+$)',gene,re.I):
                display.append(j)
                selected += 1
    bubble = [dict(cluster=str(c),gene=genes[j],pct=float(fractions[c][j]),mean=float(means[c][j]))
              for c in means for j in display]
    # Keep the published marker panel distinct from markers discovered in this cohort.
    # The original cluster-based set still defines the coexpression screen.
    author_panel, evidence, selected_genes = [], [], {}
    if panels:
        positions = {gene.upper():j for j,gene in enumerate(genes)}
        for lineage,symbols in panels.items():
            candidates = {}
            for symbol in symbols:
                j = positions.get(symbol.upper())
                evidence.append(dict(lineage=lineage,marker=symbol,feature=genes[j] if j is not None else '',
                                     detected_cells=int(all_detected[j]) if j is not None else 0))
                if j is None or not all_detected[j]:
                    continue
                detected = [freq[j] for freq in fractions.values()]
                candidates[j] = max(detected)-min(detected)
            for j in sorted(candidates,key=candidates.get,reverse=True)[:2]:
                selected_genes.setdefault(j,lineage)
        # A compact dot plot remains legible even when the supplied table is long.
        selected_genes = dict(list(selected_genes.items())[:30])
        author_panel = [dict(cluster=str(c),lineage=lineage,gene=genes[j],
                             pct=float(fractions[c][j]),mean=float(means[c][j]))
                        for c in means for j,lineage in selected_genes.items()]
    marker_map = {}
    marker_indices = list(dict.fromkeys([*selected_genes,*display]))
    subset = select_columns(x,marker_indices).tocsc()
    for column,j in enumerate(marker_indices):
        expr = subset[:,column].tocoo()
        marker_map[genes[j]] = [expr.row.tolist(),np.round(expr.data.astype(float),5).tolist()]
    return markers,bubble,marker_map,display,author_panel,evidence


def annotate(obs,markers,matches,panels):
    evidence = {}
    # Keep the original marker set name when a database label differs only by
    # case or a regular plural. Retain the database evidence in the audit table.
    def lineage_key(name):
        return re.sub(r'(cell|cyte|phage|phil|blast|neuron)s?$',r'\1',name.strip().casefold())
    aliases = defaultdict(list)
    for name in panels:
        aliases[lineage_key(name)].append(name)
    for cluster in {r['cluster'] for r in obs}:
        candidates = [m for m in markers if m['cluster']==cluster]
        expressed = {m['gene'].upper() for m in candidates}
        scores = []
        for label,genes in panels.items():
            overlap = expressed.intersection(g.upper() for g in genes)
            if len(overlap)>=2:
                scores.append((len(overlap)/np.sqrt(len(genes)),label,sorted(overlap)))
        scores.sort(reverse=True)
        label,source,hits = 'Cluster '+cluster,'unresolved',''
        ref = next((r for r in matches if r['cluster']==cluster),{})
        if scores and (len(scores)==1 or scores[0][0]>1.1*scores[1][0]):
            label,source,hits = scores[0][1]+'?','author markers',','.join(scores[0][2])
        elif ref.get('candidate') and ref['candidate']!='Unresolved':
            names = aliases[lineage_key(ref['candidate'])]
            label = (names[0] if len(names)==1 else ref['candidate'])+'?'
            source,hits = 'CellMarker_2024',ref['genes']
        evidence[cluster] = dict(cluster=cluster,candidate=label,source=source,hits=hits,author_labels='',author_cells=0,cells=0)
    counts = defaultdict(Counter)
    for row in obs:
        entry = evidence[row['cluster']]
        entry['cells'] += 1
        if row['author']:
            counts[row['cluster']][row['author']] += 1
            entry['author_cells'] += 1
        row['cell_type'] = row['author'] or entry['candidate']
        row['annotation_source'] = 'author annotation' if row['author'] else entry['source']
    for cluster,count in counts.items():
        evidence[cluster]['author_labels'] = ', '.join(f'{name} ({n})' for name,n in count.most_common())
    return [evidence[k] for k in sorted(evidence,key=int)]


def compare(samples,groups,paired):
    left,right = ({d for d,g in samples if g==arm} for arm in groups)
    if paired:
        left = right = left & right
    sizes = dict(reference_n=len(left),test_n=len(right),method='paired t' if paired else 'Welch t')
    if not left or not right:
        return sizes,None,None
    a,b = (np.asarray([samples[d,g] for d in sorted(ids)],float) for g,ids in zip(groups,(left,right)))
    difference = b.mean(0)-a.mean(0)
    p = np.full(difference.shape,np.nan)
    if min(len(a),len(b))>=2:
        if paired:
            se2 = (b-a).var(0,ddof=1)/len(a)
            df = len(a)-1
        else:
            u,v = a.var(0,ddof=1)/len(a),b.var(0,ddof=1)/len(b)
            se2 = u+v
            df = se2**2/np.maximum(u*u/(len(a)-1)+v*v/(len(b)-1),1e-60)
        good = se2>1e-15
        t = np.abs(difference)/np.sqrt(np.maximum(se2,1e-15))
        p[good] = 2*special.stdtr(df,-t)[good]
    return sizes,difference,p


def network_shift(population,averages,groups,display,genes):
    matrices = [[row[display] for (_,arm),row in averages.items() if arm==g] for g in groups]
    sizes = [len(matrix) for matrix in matrices]
    if min(sizes)<4 or len(display)<2:
        return []
    with np.errstate(invalid='ignore',divide='ignore'):
        left,right = [np.corrcoef(matrix,rowvar=False) for matrix in matrices]
    rows = []
    for i,j in combinations(range(len(display)),2):
        a,b = left[i,j],right[i,j]
        if np.isfinite(a+b):
            rows.append(dict(cell_type=population,gene_a=genes[display[i]],gene_b=genes[display[j]],
                             reference_n=sizes[0],test_n=sizes[1],reference_r=float(a),test_r=float(b),delta_r=float(b-a)))
    return sorted(rows,key=lambda row:-abs(row['delta_r']))[:10]


def expression_stability(population,averages,groups,pairs,indices,effect,q,genes):
    top = indices[:10]
    subjects = {d for d,g in averages}
    if pairs:
        subjects = {d for d in subjects if all((d,g) in averages for g in groups)}
    differences = []
    for removed in sorted(subjects):
        reduced = {k:v[top] for k,v in averages.items() if k[0]!=removed}
        _,delta,_ = compare(reduced,groups,bool(pairs))
        if delta is not None:
            differences.append(delta)
    if not differences:
        return []
    keep = (np.sign(differences)==np.sign(effect[top])).mean(0)
    return [dict(cell_type=population,gene=genes[j],difference=float(effect[j]),padj=float(q[j]),
                 agreement=float(s),n=len(differences)) for j,s in zip(top,keep) if effect[j]!=0]


def omnibus(samples,groups,blocked):
    """Vectorized one-way F tests, removing donor means for complete blocks."""
    members = [{d for d,g in samples if g==arm} for arm in groups]
    complete = set.intersection(*members)
    if blocked:
        members = [complete for _ in groups]
    counts = [len(ids) for ids in members]
    method = 'complete-block ANOVA' if blocked else 'one-way ANOVA'
    info = dict(method=method,samples=sum(counts),complete_blocks=len(complete),
                n_by_group=json.dumps(dict(zip(groups,counts)),ensure_ascii=False),
                df1=len(groups)-1,df2='',status='skipped',reason='',tested=0,significant=0)
    if min(counts)<2:
        info['reason'] = 'fewer than two complete blocks' if blocked else 'fewer than two samples in a group'
        return info,None,None,None
    arms = [np.asarray([samples[d,g] for d in sorted(ids)],float) for g,ids in zip(groups,members)]
    means = np.stack([arm.mean(axis=0) for arm in arms])
    grand = np.average(means,axis=0,weights=counts)
    between = np.sum(np.asarray(counts)[:,None]*(means-grand)**2,axis=0)
    donor_effect = sum(arms)/len(arms)-grand if blocked else 0
    residual = np.zeros_like(grand)
    for arm,mean in zip(arms,means):
        centered = arm-mean-donor_effect
        residual += np.einsum('ij,ij->j',centered,centered)
    df1 = info['df1']
    df2 = (len(complete)-1)*df1 if blocked else sum(counts)-len(groups)
    info['df2'] = df2
    f = np.full_like(grand,np.nan)
    valid = residual > 1e-15*df2
    f[valid] = (between[valid]/df1)/(residual[valid]/df2)
    p = special.fdtrc(df1,df2,f)
    q = adjust(p)
    info['tested'] = int(np.isfinite(q).sum())
    info['significant'] = int((q<.05).sum())
    if info['tested']:
        info['status'] = 'completed'
    else:
        info['reason'] = 'no estimable residual variance'
    return info,f,p,q


def add_omnibus(tables,samples,groups,blocked,features,population=None):
    info,f,p,q = omnibus(samples,groups,blocked)
    expression = population is not None
    family = 'expression' if expression else 'composition'
    tables['omnibus_audit'].append(dict(family=family,cell_type=population or '',**info))
    common = dict(method=info['method'],df1=info['df1'],df2=info['df2'])
    if expression:
        if not info['tested']:
            return
        tested = np.flatnonzero(np.isfinite(q))
        for j in tested[np.lexsort((p[tested],q[tested]))]:
            tables['omnibus_de'].append(dict(cell_type=population,gene=features[j],f=float(f[j]),
                                               p=float(p[j]),padj=float(q[j]),**common))
    else:
        for j,t in enumerate(features):
            tables['omnibus_composition'].append(dict(cell_type=t,**common,
                f=number(f[j]) if f is not None else '',p=number(p[j]) if p is not None else '',
                padj=number(q[j]) if q is not None else ''))


def composition_contrast(fractions,groups,pairs,populations):
    donors = {d for d,g in fractions}
    sizes,change,p = compare(fractions,groups,bool(pairs))
    q = adjust(p)
    tests,stability = [],[]
    changes = []
    for removed in sorted(pairs or donors):
        _,diff,_ = compare({k:v for k,v in fractions.items() if k[0]!=removed},groups,bool(pairs))
        if diff is not None:
            changes.append(diff)
    for j,t in enumerate(populations):
        tests.append(dict(cell_type=t,**sizes,difference_pp=float(change[j]),p=number(p[j]),padj=number(q[j])))
        fraction = float(np.mean(np.sign(np.array(changes)[:,j])==np.sign(change[j]))) if changes and change[j]!=0 else ''
        stability.append(dict(cell_type=t,difference_pp=float(change[j]),agreement=fraction,n=len(changes)))
    return tests,stability


def expression_contrast(tables,t,averages,groups,pairs,display,genes):
    de,audit = tables['de'],tables['de_audit']
    shifts,robustness = tables['network_shift'],tables['expression_stability']
    shifts.extend(network_shift(t,averages,groups,display,genes))
    info,effect,p = compare(averages,groups,bool(pairs))
    tested = 0
    if p is not None:
        q = adjust(p)
        indices = np.flatnonzero(np.isfinite(q))
        tested = len(indices)
        order = indices[np.lexsort((p[indices],q[indices]))]
        if tested:
            robustness.extend(expression_stability(t,averages,groups,pairs,order,effect,q,genes))
        for i in order:
            de.append(dict(cell_type=t,gene=genes[i],difference=float(effect[i]),p=float(p[i]),padj=float(q[i])))
    audit.append(dict(cell_type=t,status='completed' if tested else 'skipped',**info,tested=tested,min_cells=MIN_CELLS))


def marker_correlations(values,display,genes,paired):
    associations = []
    if len(values)>=4 and len(display)>=2:
        values = np.asarray(values,float)
        centered = values-values.mean(0)
        norm = np.linalg.norm(centered,axis=0)
        r = (centered.T@centered)/np.maximum(norm[:,None]*norm,1e-30)
        for i,j in combinations(range(len(display)),2):
            if min(norm[i],norm[j])<1e-9:
                continue
            rho = np.clip(r[i,j],-1,1)
            df = len(values)-2
            pval = 2*special.stdtr(df,-abs(rho)*np.sqrt(df/max(1e-30,1-rho*rho)))
            associations.append(dict(gene_a=genes[display[i]],gene_b=genes[display[j]],r=float(rho),p='' if paired else float(pval),padj='',n=len(values)))
        if not paired:
            for a,qval in zip(associations,adjust(np.array([a['p'] for a in associations]))):
                a['padj'] = number(qval)
    return associations


def summarize(x,genes,obs,groups,display,progress,emit=None):
    units = defaultdict(list)
    by_type = defaultdict(lambda:defaultdict(list))
    for i,r in enumerate(obs):
        subject = (r['donor'],r['group'])
        units[subject].append(i)
        by_type[r['cell_type']][subject].append(i)
    donors = {d for d,g in units}
    pairs = {d for d in donors if all((d,g) in units for g in groups)}
    populations = sorted(by_type)
    fractions,composition = {},[]
    for (d,g),indices in units.items():
        counts = Counter(obs[i]['cell_type'] for i in indices)
        fractions[d,g] = np.array([100*counts[t]/len(indices) for t in populations])
        for t in populations:
            composition.append(dict(sample=obs[indices[0]]['sample'],group=g,donor=d,cell_type=t,cells=counts[t],fraction=counts[t]/len(indices)))
    tables = dict(composition=composition)
    sizes = dict(samples=len(units),donors=len(donors),paired_donors=len(pairs))
    multi = len(groups)>2
    members = {g:{d for d,arm in units if arm==g} for g in groups}
    repeated = sum(n>1 for n in Counter(d for d,g in units).values())
    if multi:
        progress('按样本汇总全部组别并检验细胞组成')
        sizes.update(groups=groups,repeated_donors=repeated)
        summary = [dict(group=g,samples=len(members[g]),cells=sum(len(units[d,g]) for d in members[g])) for g in groups]
        tables.update(group_summary=summary,omnibus_composition=[],omnibus_de=[],omnibus_audit=[],contrasts=[])
        add_omnibus(tables,fractions,groups,bool(repeated),populations)

    profiles = {}
    if len(units)>=4 and len(display)>=2:
        chosen = select_columns(x,display)
        profiles = {unit:chosen[rows].mean(axis=0).A1 for unit,rows in units.items()}
    contrasts = []
    reference = groups[0]
    for i,study in enumerate(groups[1:],1):
        arms = (reference,study)
        matched = members[reference] & members[study]
        subset = {k:v for k,v in fractions.items() if k[1] in arms}
        tests,stability = composition_contrast(subset,arms,matched,populations)
        associations = marker_correlations([v for (_,g),v in profiles.items() if g in arms],display,genes,bool(matched))
        results = dict(composition_tests=tests,de=[],de_audit=[],stability=stability,
                       coexpression=associations,network_shift=[],expression_stability=[])
        contrasts.append((arms,matched,results))
        if multi:
            prefix = 'contrast'+str(i)
            tables['contrasts'].append(dict(key=prefix,reference=reference,comparison=study,
                samples=len(subset),donors=len(members[reference] | members[study]),paired_donors=len(matched),
                cells=sum(len(units[k]) for k in subset)))
            tables.update({prefix+'_'+key:rows for key,rows in results.items()})
        else:
            tables.update(results)

    progress('按样本比较细胞群内表达，独立校正每个检验家族')
    # Compute each donor-by-group mean once, keeping only one population in memory.
    for index,(t,sets) in enumerate(by_type.items(),1):
        if emit and multi:
            progress(f'按样本比较细胞群内表达 · {index} / {len(by_type)}')
        averages = {k:sample_mean(x,rows) for k,rows in sets.items() if len(rows)>=MIN_CELLS}
        if multi:
            add_omnibus(tables,averages,groups,bool(repeated),genes,t)
            if emit:
                emit('omnibus_de',tables['omnibus_de'])
                tables['omnibus_de'].clear()
        for i,(arms,matched,results) in enumerate(contrasts,1):
            subset = {k:v for k,v in averages.items() if k[1] in arms}
            expression_contrast(results,t,subset,arms,matched,display,genes)
            # Release the population's gene tests before computing the next
            # contrast. The page appends batches using the original table key.
            if emit:
                emit(f'contrast{i}_de' if multi else 'de',results['de'])
                results['de'].clear()
    for _,_,results in contrasts:
        results['network_shift'].sort(key=lambda row:-abs(row['delta_r']))
    return tables,sizes


async def analyze(accession,source,x,genes,obs,ask,progress,emit=None,project_umap=None):
    source['cells'] = len(obs)
    source['pubmed_ids'] = re.findall(r'PMID\s*(\d+)',source.get('reference',''))
    progress(f'质控与表达变换 · {len(obs):,} 个细胞')
    scale = source['scale']
    x,genes,obs,qc,has_mt = preprocess(x,genes,obs,scale)
    missing = set(source['groups']) - {r['group'] for r in obs}
    if missing:
        raise ValueError('缺少选定组别的可用细胞：'+'、'.join(sorted(missing)))
    progress(f'随机化 PCA · 全部 {len(obs):,} 个合格细胞')
    pc,hvg,totals,detected = reduce_dimensions(x)
    umap = {}
    def embed(indices,dist):
        progress(f'计算 UMAP · 全部 {len(obs):,} 个质控后细胞')
        umap.update(method='umap-js',version='1.4.0',metric='euclidean',seed=SEED,
                    n_neighbors=indices.shape[1],min_dist=0.1,spread=1.0,
                    epochs=500 if len(obs)<=10000 else 200)
        points = project_umap(pc,indices,dist,umap)
        if points.shape!=(len(obs),2) or not np.isfinite(points).all() or np.any(np.ptp(points,axis=0)==0):
            raise ValueError('UMAP 坐标不完整或退化，无法绘制。')
        for row,(u,v) in zip(obs,points):
            row.update(UMAP1=float(u),UMAP2=float(v))

    progress('在主成分空间构建联合近邻图')
    coords,labels,neighbors,requested_clusters = graph_clusters(pc,progress,embed if project_umap else None)
    pca = []
    for i,r in enumerate(obs):
        r.update(cluster=str(labels[i]),DC1=float(coords[i,0]),DC2=float(coords[i,1]))
        pca.append(dict(cell=r['cell'],PC1=float(pc[i,0]),PC2=float(pc[i,1])))
    panels = source.pop('markers',{})
    progress('筛选各簇标记并核对原文标记表达')
    markers,bubble,marker_map,display,author_panel,evidence = marker_stats(x,genes,labels,panels,totals,detected)
    progress('优先匹配作者逐细胞注释和原文标记，复核 CellMarker 候选')
    matches = await ask('markers',dict(rows=markers,tissue=source['tissue'],species=source['species']))
    annotations = annotate(obs,markers,matches,panels)
    groups = source['groups']
    tables,sizes = summarize(x,genes,obs,groups,display,progress,emit)
    core = dict(cells=len(obs),**sizes,reference=groups[0],comparison=groups[1],clusters=len(set(labels)),
                software=dict(python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__),
                neighbors=neighbors,requested_clusters=requested_clusters,
                min_genes_exclusive=200,min_counts=0,max_counts=None,max_mito_exclusive=15,
                mito_available=has_mt,scale=scale,min_cells=MIN_CELLS,hvg=hvg,pcs=pc.shape[1],seed=SEED)
    if umap:
        core['umap'] = umap
    source['author_cells'] = sum(bool(r['author']) for r in obs)
    config = dict(name=accession,plan=1,engine='browser',species=source['species'],tissue=source['tissue'])
    data = dict(qc=qc,cells=obs,pca=pca,markers=markers,marker_expression=bubble,annotation=annotations,
                cellmarker_matches=matches,**tables)
    if evidence:
        data.update(author_panel=author_panel,author_markers=evidence)
    return dict(data=data,config=config,core=core,source=source,markerMap=marker_map)
