# -*- coding: utf-8 -*-
"""P1-1: reference-based label transfer of the GSE167186 snRNA atlas.

Reference: GSE143704 (De Micheli 2020) labelled human skeletal-muscle scRNA atlas,
including ACTA1+ Mature skeletal muscle and two PAX7+ MuSC classes.
Query: 44,941 nuclei of the reprocessed GSE167186 snRNA object (raw 10x matrices,
matched to the deposited cell_type2 labels by barcode).

Outputs:
  P1_label_transfer_cluster_summary.csv
  P1_label_transfer_cell_assignments.csv (per nucleus, for audit)
  P1_label_transfer_report.json
"""
import os, gzip, csv, json, time, warnings
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings('ignore')
t0 = time.time()
ROOT = r'D:/2026.9/骨骼肌·肌少症,纯生信'
OUT = os.path.join(ROOT, 'Rebuttal_AGG')
REF_DATA = os.path.join(ROOT, 'data/GSE143704')
H5DIR = os.path.join(ROOT, 'data/GSE167186/snrna_h5')
H5AD = os.path.join(ROOT, 'data/GSE167186/snrna_results/snrna_annotated.h5ad')
log = lambda *a: print(*a, flush=True)

# ---------- 1. query metadata and feature list ----------
log('== load query metadata ==')
adata = sc.read_h5ad(H5AD, backed='r')
obs = adata.obs.copy()
obs['barcode'] = [str(x).rsplit('-', 1)[0] for x in obs.index]
obs['query_row'] = np.arange(len(obs), dtype=np.int32)
qgroups = obs.groupby('cell_type2', observed=True).indices
del adata
import h5py
with h5py.File(os.path.join(H5DIR, 'GSM5098737_HM1_filtered_feature_bc_matrix.h5'), 'r') as f:
    query_genes = [x.decode() if isinstance(x, bytes) else str(x)
                   for x in f['matrix']['features']['name'][:]]
query_gene_set = set(query_genes)
log('query nuclei', len(obs), 'genes', len(query_genes))

# ---------- 2. reference metadata and barcodes ----------
log('== load reference metadata ==')
with gzip.open(os.path.join(REF_DATA, 'metadata.txt.gz'), 'rt') as f:
    r = csv.reader(f, delimiter='\t')
    hdr = next(r)
    md_rows = [row for row in r]
md = pd.DataFrame(md_rows, columns=hdr)
md = md.loc[:, ~md.columns.duplicated()]
md = md.rename(columns={hdr[0]: 'barcode'})
md['cell_annotation'] = md['cell_annotation'].astype(str).str.strip()
md['nFeature_RNA'] = pd.to_numeric(md['nFeature_RNA'], errors='coerce')
md['nCount_RNA'] = pd.to_numeric(md['nCount_RNA'], errors='coerce')
md['percent_mito'] = pd.to_numeric(md['percent_mito'], errors='coerce')
md = md[(md.percent_mito < 0.25) & (md.nCount_RNA > 300) & (md.nFeature_RNA > 200)].reset_index(drop=True)
md_idx = {b: i for i, b in enumerate(md['barcode'])}

# broad classes (merge subtypes; keep mature muscle separate)
def broad(label):
    s = label.lower()
    if 'muscle' in s and 'smooth' not in s: return 'Mature_skeletal_muscle'
    if 'musc' in s: return 'MuSC'
    if 'fibroblast' in s: return 'Fibroblast'
    if 'smooth muscle' in s: return 'SMC'
    if 'pericyte' in s: return 'Pericyte'
    if 'endothelial' in s: return 'Endothelial'
    if 'macrophage' in s or 'inflammatory' in s: return 'Macrophage'
    if 'adipocyte' in s: return 'Adipocyte'
    if 't/nk' in s: return 'Lymphoid'
    if 'platelet' in s: return 'Platelet'
    if 'erythroblast' in s: return 'Erythroblast'
    return 'Other'
md['broad'] = md['cell_annotation'].map(broad)
log('reference cells after QC', len(md), 'classes', md.broad.nunique())

# ---------- 3. load reference matrix restricted to query genes ----------
log('== load reference matrix (shared genes only) ==')
with gzip.open(os.path.join(REF_DATA, 'rawdata.txt.gz'), 'rt') as f:
    ref_header = f.readline().rstrip('\n').split('\t')[1:]
    genes, blocks, buf = [], [], []
    CH = 2000
    for line in f:
        p = line.rstrip('\n').split('\t')
        if p[0] not in query_gene_set:
            continue
        genes.append(p[0])
        buf.append(np.array(p[1:], dtype=np.float32))
        if len(buf) >= CH:
            blocks.append(sp.csr_matrix(np.asarray(buf, dtype=np.float32)))
            buf = []
    if buf:
        blocks.append(sp.csr_matrix(np.asarray(buf, dtype=np.float32)))
ref_gx = sp.vstack(blocks).tocsr()          # genes x cells
ref_barcodes = ref_header
order = [md_idx[b] for b in ref_barcodes if b in md_idx]
keep_cols = [i for i, b in enumerate(ref_barcodes) if b in md_idx]
ref_gx = ref_gx[:, keep_cols]
md = md.iloc[order].reset_index(drop=True)
assert md['barcode'].tolist() == [ref_barcodes[i] for i in keep_cols]
ref_X = ref_gx.T.tocsr()                    # cells x genes
ref_genes = np.array(genes)
log('reference matrix', ref_X.shape, 'elapsed', round(time.time()-t0, 1), 's')

# ---------- 4. load query raw-count matrix on shared genes ----------
log('== load query raw-count matrix ==')
gene_pos = {g: i for i, g in enumerate(query_genes)}
shared = [g for g in ref_genes if g in gene_pos]
shared_idx_ref = np.array([list(ref_genes).index(g) for g in shared], dtype=np.int32)
shared_idx_qry = np.array([gene_pos[g] for g in shared], dtype=np.int32)
ref_X = ref_X[:, shared_idx_ref].tocsr()
qry_blocks = []
for fn in sorted(os.listdir(H5DIR)):
    if not fn.endswith('.h5'):
        continue
    sample = fn[:-3]
    with h5py.File(os.path.join(H5DIR, fn), 'r') as f:
        m = f['matrix']
        names = [x.decode() if isinstance(x, bytes) else str(x) for x in m['features']['name'][:]]
        bc = [x.decode() if isinstance(x, bytes) else str(x) for x in m['barcodes'][:]]
        indptr, indices, data = m['indptr'][:], m['indices'][:], m['data'][:]
    # map each 10x feature to its index in the shared-gene panel
    shared_pos = np.full(len(names), -1, dtype=np.int64)
    q2s = {int(q): s for s, q in enumerate(shared_idx_qry)}
    for j, g in enumerate(names):
        p = gene_pos.get(g)
        if p is not None and int(p) in q2s:
            shared_pos[j] = q2s[int(p)]
    sub_ind, sub_val, sub_ptr = [], [], [0]
    for c in range(len(bc)):
        a, b = int(indptr[c]), int(indptr[c+1])
        idx = shared_pos[indices[a:b]]
        keep = idx >= 0
        sub_ind.append(idx[keep].astype(np.int32))
        sub_val.append(data[a:b][keep].astype(np.float32))
        sub_ptr.append(sub_ptr[-1] + int(keep.sum()))
    sub_ind = np.concatenate(sub_ind) if sub_ind else np.array([], dtype=np.int32)
    sub_val = np.concatenate(sub_val) if sub_val else np.array([], dtype=np.float32)
    csc = sp.csc_matrix((sub_val, sub_ind, np.array(sub_ptr, dtype=np.int64)),
                        shape=(len(shared), len(bc)))
    bc_map = {b: i for i, b in enumerate(bc)}
    sel_obs = obs[obs.barcode.isin(set(bc))]
    cols = np.array([bc_map[b] for b in sel_obs.barcode], dtype=np.int32)
    rows = sel_obs.query_row.to_numpy(dtype=np.int32)
    mat = csc[:, cols].T.tocsr()
    qry_blocks.append((rows, mat))
    log('  ', sample, 'cells', len(rows), 'elapsed', round(time.time()-t0, 1), 's')
# assemble one CSR aligned to obs rows
qry_X = sp.csr_matrix((len(obs), len(shared)), dtype=np.float32)
for rows, mat in qry_blocks:
    qry_X[rows] = mat
log('query matrix', qry_X.shape, 'nnz', qry_X.nnz, 'shared genes', len(shared))

# ---------- 5. normalise & select shared HVGs ----------
log('== normalise and select HVGs ==')
def normalize_log_sparse(X, target=1e4):
    X = X.tocsr().astype(np.float32)
    rs = np.asarray(X.sum(axis=1)).ravel()
    rs[rs == 0] = 1.0
    X = sp.diags(target / rs, format='csr') @ X
    X.data = np.log1p(X.data)
    return X
ref_X = normalize_log_sparse(ref_X)
qry_X = normalize_log_sparse(qry_X)
var_df = pd.DataFrame(index=[str(g) for g in shared])
ref_a = sc.AnnData(ref_X.copy(), var=var_df.copy())
qry_a = sc.AnnData(qry_X.copy(), var=var_df.copy())
sc.pp.highly_variable_genes(ref_a, n_top_genes=2000, flavor='cell_ranger')
sc.pp.highly_variable_genes(qry_a, n_top_genes=2000, flavor='cell_ranger')
hv = np.where(ref_a.var.highly_variable.values & qry_a.var.highly_variable.values)[0]
del ref_a, qry_a
log('shared HVGs', len(hv))
ref_H = ref_X[:, hv].toarray().astype(np.float32)
qry_H = qry_X[:, hv].toarray().astype(np.float32)
np.savez_compressed(os.path.join(OUT, 'P1_label_transfer_cache.npz'),
                    ref_H=ref_H, qry_H=qry_H, hv=hv, shared=np.array(shared),
                    ref_broad=md.broad.astype(str).values,
                    qry_type=obs.cell_type2.astype(str).values)

# ---------- 6. pseudobulk correlation ----------
log('== pseudobulk correlation ==')
q_pb = {}
for ct, idx in qgroups.items():
    q_pb[ct] = qry_H[idx].mean(axis=0)
r_pb = {}
for ct in sorted(md.broad.unique()):
    r_pb[ct] = ref_H[(md.broad == ct).values].mean(axis=0)
corr_rows = []
for qct, qv in q_pb.items():
    for rct, rv in r_pb.items():
        rho = spearmanr(qv, rv).statistic
        corr_rows.append(dict(query_type=qct, reference_class=rct, spearman_rho=float(rho)))
corr = pd.DataFrame(corr_rows)
corr.to_csv(os.path.join(OUT, 'P1_label_transfer_pseudobulk_correlation.csv'), index=False)
best = corr.loc[corr.groupby('query_type').spearman_rho.idxmax()].sort_values('query_type')
log(best[['query_type', 'reference_class', 'spearman_rho']].to_string(index=False))
# key comparison: MuSC vs mature muscle for the dominant cluster
key = corr[corr.query_type == 'MuSC'].set_index('reference_class').spearman_rho
log('MuSC-query rho(MuSC ref) %.4f rho(mature muscle ref) %.4f' %
    (key.get('MuSC', np.nan), key.get('Mature_skeletal_muscle', np.nan)))

# ---------- 7. cell-level classifier ----------
log('== cell-level logistic-regression label transfer ==')
rng = np.random.default_rng(20261207)
train_idx = []
for ct in md.broad.unique():
    idx = np.where((md.broad == ct).values)[0]
    train_idx.extend(rng.choice(idx, size=min(600, len(idx)), replace=False).tolist())
train_idx = np.array(sorted(train_idx))
mu, sd = ref_H[train_idx].mean(axis=0), ref_H[train_idx].std(axis=0)
sd[sd < 1e-6] = 1.0
Xtr = np.clip((ref_H[train_idx] - mu) / sd, -10, 10)
clf = LogisticRegression(max_iter=1200, C=0.2, class_weight='balanced', n_jobs=-1)
clf.fit(Xtr, md.broad.values[train_idx])
classes = clf.classes_
pred_counts = {}
probs_all = np.zeros((qry_H.shape[0], len(classes)), dtype=np.float32)
for a in range(0, qry_H.shape[0], 4000):
    b = min(a + 4000, qry_H.shape[0])
    Xq = np.clip((qry_H[a:b] - mu) / sd, -10, 10)
    probs_all[a:b] = clf.predict_proba(Xq)
pred = classes[np.argmax(probs_all, axis=1)]
assign = pd.DataFrame(dict(query_row=np.arange(len(obs)), barcode=obs.barcode.values,
                           cell_type2=obs.cell_type2.astype(str).values,
                           transferred_label=pred,
                           confidence=probs_all.max(axis=1).astype(np.float32)))
assign.to_csv(os.path.join(OUT, 'P1_label_transfer_cell_assignments.csv'), index=False)
srows = []
for ct, idx in qgroups.items():
    vc = pd.Series(pred[idx]).value_counts(normalize=True)
    srows.append(dict(query_type=ct, n=len(idx),
                      pct_MuSC=round(100*vc.get('MuSC', 0), 2),
                      pct_Mature_muscle=round(100*vc.get('Mature_skeletal_muscle', 0), 2),
                      pct_Fibroblast=round(100*vc.get('Fibroblast', 0), 2),
                      pct_SMC_Pericyte=round(100*(vc.get('SMC', 0)+vc.get('Pericyte', 0)), 2),
                      pct_Endothelial=round(100*vc.get('Endothelial', 0), 2),
                      pct_Macrophage=round(100*vc.get('Macrophage', 0), 2),
                      pct_Other=round(100*(1-sum(v for k, v in vc.items() if k in
                          ['MuSC','Mature_skeletal_muscle','Fibroblast','SMC','Pericyte','Endothelial','Macrophage'])), 2),
                      median_confidence=round(float(np.median(probs_all[idx].max(axis=1))), 4)))
summary = pd.DataFrame(srows)
summary.to_csv(os.path.join(OUT, 'P1_label_transfer_cluster_summary.csv'), index=False)
log(summary.to_string(index=False))

report = dict(
    reference='GSE143704 / De Micheli 2020, 16 annotated classes, QC-filtered',
    query='GSE167186 reprocessed snRNA, 44,941 nuclei, raw 10x matrices',
    n_shared_genes=len(shared), n_shared_hvg=len(hv),
    pseudobulk_best_match=best.to_dict('records'),
    dominant_cluster_vs_reference={k: float(v) for k, v in key.items()},
    cell_level_summary=summary.to_dict('records'),
    elapsed_sec=round(time.time()-t0, 1))
json.dump(report, open(os.path.join(OUT, 'P1_label_transfer_report.json'), 'w', encoding='utf-8'), indent=2)
log('saved outputs; elapsed', round(time.time()-t0, 1), 's')
