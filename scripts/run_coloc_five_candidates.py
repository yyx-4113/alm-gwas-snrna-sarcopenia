# -*- coding: utf-8 -*-
"""对 5 个 lead-level 候选做与 SLC12A2-DT 同深度的 per-variant coloc。
输入：eQTL Catalogue QTD000281 muscle 全量 + GCST90000025 GRCh37 原始 GWAS。
口径完全复制 data/GWAS/coloc_deterministic.py（Wakefield ABF、logsumexp、等位对齐、MAF 0.01-0.99、双先验）。
"""
import gzip, json, os, time
import numpy as np
import pandas as pd

ROOT = r"D:/2026.9/骨骼肌·肌少症,纯生信"
EQ = os.path.join(ROOT, "data/GWAS/eqtl_catalogue/QTD000281.all.tsv.gz")
GW = os.path.join(ROOT, "data/GWAS/GCST90000025_GRCh37.tsv")
OUT = os.path.join(ROOT, "Rebuttal_AGG/coloc_five_candidates_pervariant.json")

# gene -> (ensembl id without version, chrom, hg19 start, hg19 end)
GENES = {
    "TMEM11":    ("ENSG00000178307", "17", 21100593, 21117937),
    "DDX42":     ("ENSG00000198231", "17", 61850963, 61896677),
    "MAP1LC3A":  ("ENSG00000101460", "20", 33134658, 33148149),
    "UQCC1":     ("ENSG00000101019", "20", 33890369, 33999944),
    "RBM12":     ("ENSG00000244462", "20", 34236847, 34252878),
}
WINDOW = 1_000_000
ID2GENE = {v[0].split('.')[0]: k for k, v in GENES.items()}
REGIONS = {v[1]: [] for v in GENES.values()}
for g, (_, chrom, s, e) in GENES.items():
    REGIONS[chrom].append((s - WINDOW, e + WINDOW))

def wabf(beta, se, W):
    v = se ** 2
    z = beta / np.sqrt(v)
    return 0.5 * (np.log(v / (v + W)) + (z ** 2) * (W / (v + W)))

def logsumexp(x):
    m = x.max()
    return m + np.log(np.exp(x - m).sum())

def coloc_abf(d1, d2, sd, p1=1e-4, p2=1e-4, p12=1e-5):
    W = sd ** 2
    l1 = wabf(d1.iloc[:, 0].values, d1.iloc[:, 1].values, W)
    l2 = wabf(d2.iloc[:, 0].values, d2.iloc[:, 1].values, W)
    p0 = 1 - p1 - p2 - p12
    L1, L2, L4 = logsumexp(l1), logsumexp(l2), logsumexp(l1 + l2)
    L12 = L1 + L2
    L3 = -np.inf if L4 >= L12 else L12 + np.log1p(-np.exp(L4 - L12))
    lv = np.array([np.log(p0), np.log(p1)+L1, np.log(p2)+L2,
                   np.log(p1)+np.log(p2)+L3, np.log(p12)+L4])
    m = lv.max()
    return np.exp(lv - m) / np.exp(lv - m).sum()

def align_alleles(g):
    s = []
    for _, r in g.iterrows():
        ga, go = str(r['effect']).upper(), str(r['other']).upper()
        ea, er = str(r['alt']).upper(), str(r['ref']).upper()
        if ga == ea:
            s.append(1.0)
        elif ga == er and go == ea:
            s.append(-1.0)
        elif (ga == 'A' and ea == 'T' and er == 'A') or (ga == 'T' and ea == 'A' and er == 'T'):
            s.append(1.0)
        else:
            s.append(np.nan)
    return np.array(s)

t0 = time.time()
eq = {k: [] for k in GENES}
with gzip.open(EQ, 'rt') as f:
    h = f.readline().rstrip('\n').split('\t')
    gi, ri, bi, si, mi = (h.index(x) for x in ('gene_id', 'rsid', 'beta', 'se', 'maf'))
    ci, rf, al = (h.index(x) for x in ('chromosome', 'ref', 'alt'))
    for line in f:
        p = line.rstrip('\n').split('\t')
        key = p[gi].split('.')[0]
        if key in ID2GENE:
            rs = p[ri]
            if rs in ('', 'NA', '.'):
                continue
            eq[ID2GENE[key]].append((rs, p[bi], p[si], p[mi], p[rf], p[al]))
print('[eQTL]', {g: len(v) for g, v in eq.items()}, '%.0fs' % (time.time()-t0), flush=True)

gwas = {c: [] for c in REGIONS}
with open(GW) as f:
    h = f.readline().rstrip('\n').split('\t')
    vi, ci, pi = (h.index(x) for x in ('variant_id', 'chromosome', 'base_pair_location'))
    ea, oa, eaf = (h.index(x) for x in ('effect_allele', 'other_allele', 'effect_allele_frequency'))
    b, s = h.index('beta'), h.index('standard_error')
    for line in f:
        p = line.rstrip('\n').split('\t')
        c = p[ci]
        if c not in gwas:
            continue
        pos = int(p[pi])
        if any(lo <= pos <= hi for lo, hi in REGIONS[c]):
            gwas[c].append((p[vi], p[ea], p[oa], p[b], p[s]))
print('[GWAS]', {c: len(v) for c, v in gwas.items()}, '%.0fs' % (time.time()-t0), flush=True)

results = {}
for gene, (gid, chrom, gs, ge) in GENES.items():
    e = pd.DataFrame(eq[gene], columns=['rsid', 'beta_e', 'se_e', 'maf', 'ref', 'alt'])
    g = pd.DataFrame(gwas[chrom], columns=['rsid', 'effect', 'other', 'beta_g', 'se_g'])
    e['beta_e'] = pd.to_numeric(e['beta_e'], errors='coerce')
    e['se_e'] = pd.to_numeric(e['se_e'], errors='coerce')
    e['maf'] = pd.to_numeric(e['maf'], errors='coerce')
    g['beta_g'] = pd.to_numeric(g['beta_g'], errors='coerce')
    g['se_g'] = pd.to_numeric(g['se_g'], errors='coerce')
    m = g.merge(e, on='rsid', suffixes=('_g', '_e'))
    sign = align_alleles(m)
    m['sign'] = sign
    n_bad = int(np.isnan(sign).sum())
    m = m[~np.isnan(sign)].copy()
    m['beta_g'] = m['beta_g'] * m['sign']
    m = m[(m['maf'] > 0.01) & (m['maf'] < 0.99)].copy()
    m = m.dropna(subset=['beta_g', 'se_g', 'beta_e', 'se_e'])
    m = m[(m['se_g'] > 0) & (m['se_e'] > 0)]
    row = dict(gene=gene, ensembl=gid, chrom=chrom, n_eqtl=len(e), n_gwas_window=len(g),
               n_join=len(m), n_allele_unaligned=n_bad)
    for sd in (0.15, 0.05):
        pp = coloc_abf(m[['beta_g', 'se_g']], m[['beta_e', 'se_e']], sd)
        row['ppH4_sd%.2f' % sd] = round(float(pp[4]), 6)
        row['ppH3_sd%.2f' % sd] = round(float(pp[3]), 6)
    results[gene] = row
    print(gene, row, flush=True)

with open(OUT, 'w', encoding='utf-8') as f:
    json.dump(results, f, indent=2, ensure_ascii=False)
print('[SAVED]', OUT, 'elapsed %.0fs' % (time.time()-t0), flush=True)
