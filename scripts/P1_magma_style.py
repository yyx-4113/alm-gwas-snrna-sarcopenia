# -*- coding: utf-8 -*-
"""P1-2: gene-length / SNP-density adjusted gene-set enrichment.

Official MAGMA (binary, requires registration) and CELLEX (R package) are not
available in this environment and no R interpreter is installed. We therefore
implement an explicit MAGMA-style gene-property adjustment:
  1. gene score = -log10(min GWAS P within +-50 kb), as in the original test;
  2. regress gene score on log10(gene length) and log10(SNPs in window + 1);
  3. test cell-type specificity sets against the residual distribution with
     both a Mann-Whitney test and a length/SNP-count-matched permutation.
This is labelled a proxy, not official MAGMA/CELLEX, in the manuscript.
"""
import os, json, bisect, warnings
import numpy as np, pandas as pd
from scipy import stats
warnings.filterwarnings('ignore')

ROOT = r'D:/2026.9/骨骼肌·肌少症,纯生信'
OUT = os.path.join(ROOT, 'Rebuttal_AGG')
GL = pd.read_csv(os.path.join(ROOT, 'data/GWAS/integration_results/gwas_gene_level.csv'))
SSF = os.path.join(ROOT, 'data/GWAS/GCST90000025_GRCh37.tsv')
print('genes', len(GL), flush=True)

# ---------- SNP counts per gene window ----------
print('counting SNPs per gene window ...', flush=True)
per_chr = {}
reader = pd.read_csv(SSF, sep='\t', usecols=['chromosome', 'base_pair_location'],
                     dtype={'chromosome': str, 'base_pair_location': 'int64'}, chunksize=2_000_000)
for chunk in reader:
    for c, g in chunk.groupby('chromosome'):
        p = g.base_pair_location.to_numpy()
        per_chr[c] = np.concatenate([per_chr[c], p]) if c in per_chr else p
for c in per_chr:
    per_chr[c].sort()
print('SNPs parsed', sum(len(v) for v in per_chr.values()), flush=True)

counts = np.zeros(len(GL), dtype=np.int32)
for i, row in enumerate(GL.itertuples(index=False)):
    c = str(row.chr)
    if c not in per_chr:
        continue
    p = per_chr[c]
    a = bisect.bisect_left(p, int(row.start) - 50_000)
    b = bisect.bisect_right(p, int(row.end) + 50_000)
    counts[i] = b - a
GL['snp_count'] = counts
GL['gene_len_kb'] = (GL['end'] - GL['start'] + 1) / 1000.0
GL['snp_per_100kb'] = 100.0 * GL.snp_count / GL.gene_len_kb.clip(lower=0.1)
GL['score'] = GL.gwas_neglog10p.clip(upper=300)
GL.to_csv(os.path.join(OUT, 'P1_gene_length_snp_density.csv'), index=False)

# ---------- gene-property regression ----------
X = np.column_stack([np.ones(len(GL)), np.log10(GL.gene_len_kb.clip(lower=0.1)),
                     np.log10(GL.snp_count + 1)])
y = GL.score.to_numpy()
beta, *_ = np.linalg.lstsq(X, y, rcond=None)
GL['adj_score'] = y - X @ beta
print('regression coefficients (intercept, log10 length, log10 SNP count):', beta.round(4), flush=True)
print('corr(score,length)=%.3f corr(score,snp_count)=%.3f' %
      (np.corrcoef(y, X[:, 1])[0, 1], np.corrcoef(y, X[:, 2])[0, 1]), flush=True)

# ---------- cell-type specificity sets ----------
mk = pd.read_csv(os.path.join(ROOT, 'data/GSE167186/snrna_results/celltype_markers.csv'))
gene2idx = {g: i for i, g in enumerate(GL.gene)}
rows = []
rng = np.random.default_rng(20261207)
adj = GL.adj_score.to_numpy()
raw = GL.score.to_numpy()
# background bins by length and SNP-count deciles
lbin = pd.qcut(np.log10(GL.gene_len_kb.clip(lower=0.1)), 10, labels=False, duplicates='drop')
sbin = pd.qcut(np.log10(GL.snp_count + 1), 10, labels=False, duplicates='drop')
bg_by_bin = {}
for l in range(10):
    for s in range(10):
        idx = np.where((lbin == l) & (sbin == s))[0]
        if len(idx) >= 3:
            bg_by_bin[(l, s)] = idx
all_bg = np.array([i for idx in bg_by_bin.values() for i in idx])

for ct, grp in mk.groupby('cell_type'):
    genes = [g for g in grp.gene if g in gene2idx]
    idx = np.array([gene2idx[g] for g in genes])
    if len(idx) < 5:
        continue
    bg = np.array([i for i in range(len(GL)) if i not in set(idx)])
    # naive test
    _, p_naive = stats.mannwhitneyu(raw[idx], raw[bg], alternative='greater')
    _, p_adj = stats.mannwhitneyu(adj[idx], adj[bg], alternative='greater')
    # matched permutation
    obs = adj[idx].mean()
    null = np.empty(10000)
    bins = [(int(lbin[i]), int(sbin[i])) for i in idx]
    for b in range(10000):
        sample = np.array([rng.choice(bg_by_bin[k]) for k in bins])
        null[b] = adj[sample].mean()
    p_match = (1 + (null >= obs).sum()) / (len(null) + 1)
    rows.append(dict(cell_type=ct, n_genes=len(idx),
        median_score_set=round(float(np.median(raw[idx])), 3),
        median_score_bg=round(float(np.median(raw[bg])), 3),
        naive_p=float(p_naive),
        adj_mean_residual=round(float(obs), 4),
        adj_p=float(p_adj),
        matched_perm_p=float(p_match),
        matched_null_mean=round(float(null.mean()), 4)))
res = pd.DataFrame(rows).sort_values('adj_p')
for col in ['naive_p', 'adj_p', 'matched_perm_p']:
    order = res[col].rank(method='first')
    res['q_' + col] = np.minimum.accumulate((res[col] * len(res) / order)[::-1])[::-1].clip(upper=1)
res.to_csv(os.path.join(OUT, 'P1_magma_style_enrichment.csv'), index=False)
print(res.to_string(index=False), flush=True)

json.dump(dict(method='MAGMA-style OLS on log10(gene length) and log10(SNP count+1); '
                     'competitive Mann-Whitney + length/SNP-count decile-matched permutation (10,000)',
               coefficients=dict(intercept=float(beta[0]), log10_length=float(beta[1]),
                                 log10_snpcount=float(beta[2])),
               n_genes=len(GL), results=res.to_dict('records'),
               limitation='Proxy only: official MAGMA binary and CELLEX/R were unavailable.'),
          open(os.path.join(OUT, 'P1_magma_style_report.json'), 'w', encoding='utf-8'), indent=2)
print('saved P1_magma_style outputs', flush=True)
