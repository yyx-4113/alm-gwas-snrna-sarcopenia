# -*- coding: utf-8 -*-
"""P1-2 (nine-population version): reconstruct the exact top-300 specificity
gene sets from the deposited h5ad raw layer, then repeat the length/SNP-density
adjusted gene-property test on the same 9 cell-type sets reported in the paper.
"""
import os, json, warnings
import numpy as np, pandas as pd, h5py, scipy.sparse as sp
from scipy import stats
warnings.filterwarnings('ignore')

ROOT = r'D:/2026.9/骨骼肌·肌少症,纯生信'
OUT = os.path.join(ROOT, 'Rebuttal_AGG')
H5AD = os.path.join(ROOT, 'data/GSE167186/snrna_results/snrna_annotated.h5ad')
GL = pd.read_csv(os.path.join(OUT, 'P1_gene_length_snp_density.csv'))
gene2idx = {g: i for i, g in enumerate(GL.gene)}
print('gene universe', len(GL), flush=True)

# ---------- load raw layer ----------
with h5py.File(H5AD, 'r') as f:
    genes = [x.decode() if isinstance(x, bytes) else str(x)
             for x in f['raw/var/_index/values'][:]]
    data = f['raw/X/data'][:]
    indices = f['raw/X/indices'][:]
    indptr = f['raw/X/indptr'][:]
    ct = np.array([x.decode() if isinstance(x, bytes) else str(x)
                   for x in f['obs/cell_type2/categories'][:]])
    codes = f['obs/cell_type2/codes'][:]
celltypes = ct[codes]
X = sp.csr_matrix((data, indices, indptr), shape=(len(celltypes), len(genes)))
print('raw matrix', X.shape, 'nnz', X.nnz, flush=True)
del data, indices, indptr

# ---------- top-300 specificity sets (exact reproduction of snrna_celltype_gwas.py) ----------
sets = {}
for c in sorted(set(celltypes)):
    mask = (celltypes == c).astype(np.float32)
    M = sp.csr_matrix(mask.reshape(1, -1)) @ X
    m_in = np.asarray(M.todense()).ravel() / mask.sum()
    m_all = np.asarray(X.mean(axis=0)).ravel()
    spec = m_in - m_all
    order = np.argsort(-spec)
    top = []
    for i in order:
        if genes[i] in gene2idx:
            top.append(genes[i])
        if len(top) >= 300:
            break
    sets[c] = top
    print(c, len(top), flush=True)
pd.DataFrame([dict(cell_type=c, gene=g) for c, gs in sets.items() for g in gs]).to_csv(
    os.path.join(OUT, 'P1_top300_specificity_sets.csv'), index=False)

# ---------- tests ----------
raw = GL.gwas_neglog10p.clip(upper=300).to_numpy()
Xp = np.column_stack([np.ones(len(GL)), np.log10(GL.gene_len_kb.clip(lower=0.1)),
                      np.log10(GL.snp_count + 1)])
beta, *_ = np.linalg.lstsq(Xp, raw, rcond=None)
adj = raw - Xp @ beta
GL['adj_score'] = adj
GL.to_csv(os.path.join(OUT, 'P1_gene_length_snp_density.csv'), index=False)
lbin = pd.qcut(np.log10(GL.gene_len_kb.clip(lower=0.1)), 10, labels=False, duplicates='drop')
sbin = pd.qcut(np.log10(GL.snp_count + 1), 10, labels=False, duplicates='drop')
bg_by_bin = {}
for l in range(10):
    for s in range(10):
        idx = np.where((lbin == l) & (sbin == s))[0]
        if len(idx) >= 3:
            bg_by_bin[(l, s)] = idx
rows = []
rng = np.random.default_rng(20261207)
orig = pd.read_csv(os.path.join(ROOT, 'data/GSE167186/snrna_results/celltype_gwas_enrichment.csv')).set_index('cell_type')
for c, gs in sets.items():
    idx = np.array([gene2idx[g] for g in gs])
    bg = np.setdiff1d(np.arange(len(GL)), idx)
    _, p_naive = stats.mannwhitneyu(raw[idx], raw[bg], alternative='greater')
    _, p_adj = stats.mannwhitneyu(adj[idx], adj[bg], alternative='greater')
    obs = adj[idx].mean()
    null = np.empty(5000)
    bins = [(int(lbin[i]), int(sbin[i])) for i in idx]
    all_bg = np.setdiff1d(np.arange(len(GL)), np.unique(np.concatenate([np.array([gene2idx[g] for g in gs]) for gs in sets.values()])))
    for b in range(len(null)):
        null[b] = adj[[rng.choice(bg_by_bin.get(k, all_bg)) for k in bins]].mean()
    p_match = (1 + (null >= obs).sum()) / (len(null) + 1)
    rows.append(dict(cell_type=c, n_genes=len(idx),
        original_p=float(orig.loc[c, 'wilcoxon_p']) if c in orig.index else np.nan,
        reproduced_p=float(p_naive),
        adj_mean_residual=round(float(obs), 4), adj_p=float(p_adj),
        matched_perm_p=float(p_match), matched_null_mean=round(float(null.mean()), 4)))
res = pd.DataFrame(rows).sort_values('adj_p')
for col in ['reproduced_p', 'adj_p', 'matched_perm_p']:
    order = res[col].rank(method='first')
    res['q_' + col] = np.minimum.accumulate((res[col] * len(res) / order)[::-1])[::-1].clip(upper=1)
res.to_csv(os.path.join(OUT, 'P1_magma_style_enrichment_nine.csv'), index=False)
print(res.to_string(index=False), flush=True)
json.dump(dict(method='MAGMA-style length/SNP-density-adjusted gene-property regression + '
                     'decile-matched permutation (5,000); nine-population top-300 specificity sets',
               results=res.to_dict('records'),
               note='Proxy only; official MAGMA binary/CELLEX unavailable (no R interpreter).'),
          open(os.path.join(OUT, 'P1_magma_style_nine_report.json'), 'w', encoding='utf-8'), indent=2)
print('saved', flush=True)
