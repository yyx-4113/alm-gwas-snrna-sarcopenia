# -*- coding: utf-8 -*-
"""P1-1 sensitivity: ambient/myonuclear-gene-excluded label transfer.

Reuses P1_label_transfer_cache.npz. The naive cross-platform transfer assigned
~90% of every query cluster to the reference 'Mature skeletal muscle' class,
a platform/ambient-RNA artefact. Here we remove (a) genes dominantly expressed
in the reference mature-muscle class and (b) genes detected in >90% of query
nuclei, then repeat pseudobulk correlation and cell-level transfer.
"""
import os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression

OUT = r'D:/2026.9/骨骼肌·肌少症,纯生信/Rebuttal_AGG'
d = np.load(os.path.join(OUT, 'P1_label_transfer_cache.npz'), allow_pickle=True)
ref_H, qry_H = d['ref_H'], d['qry_H']
genes = np.array([str(g) for g in d['shared']])[d['hv']]
ref_broad, qry_type = d['ref_broad'].astype(str), d['qry_type'].astype(str)

canonical_myo = {'TTN','MYH1','MYH2','MYH3','MYH4','MYH7','MYH8','TNNT1','TNNT2','TNNT3',
    'ACTA1','CKM','MYBPC2','DES','ACTN3','PDK4','IGFN1','NEB','OBSCN','RYR1','CACNA1S',
    'ATP2A1','MYOZ1','MYOZ2','CSRP3','TCAP','FHL1','LMOD2','MYL1','MYL2','MYLPF','TNNI1','TNNI2',
    'MYPN','LDB3','TRIM63','FBXO32'}
canonical_musc = {'PAX7','MYF5','MYOD1','MYOG','DLK1','CALCR','VCAM1','CD34','ITGA7','Sdc4','SDC4',
    'CXCL12','CHRD','GFRP1','GDF8','MSTN'}

# (a) reference mature-muscle-dominant genes among the shared HVGs
is_mature = ref_broad == 'Mature_skeletal_muscle'
mature_mean = ref_H[is_mature].mean(axis=0)
other_mean = ref_H[~is_mature].mean(axis=0)
ratio = (mature_mean + 0.01) / (other_mean + 0.01)
ref_dom = ratio > 3
# (b) genes near-universally detected in the query (ambient-like)
qdet = (qry_H > 0).mean(axis=0)
q_ubiq = qdet > 0.90
canon = np.array([g in canonical_myo for g in genes])
drop = ref_dom | q_ubiq | canon
keep = ~drop
log = lambda *a: print(*a, flush=True)
log('HVG panel', len(genes), 'reference-mature-dominant', int(ref_dom.sum()),
    'query-ubiquitous', int(q_ubiq.sum()), 'canonical myonuclear', int(canon.sum()),
    'kept', int(keep.sum()))
log('dropped canonical genes:', sorted(set(genes[canon]) & canonical_myo))

ref_H2, qry_H2 = ref_H[:, keep], qry_H[:, keep]
g2 = genes[keep]

# ---------- pseudobulk ----------
qtypes = sorted(set(qry_type)); rclasses = sorted(set(ref_broad))
qpb = {ct: qry_H2[qry_type == ct].mean(axis=0) for ct in qtypes}
rpb = {ct: ref_H2[ref_broad == ct].mean(axis=0) for ct in rclasses}
rows = [dict(query_type=q, reference_class=r, spearman_rho=float(spearmanr(qpb[q], rpb[r]).statistic))
        for q in qtypes for r in rclasses]
corr = pd.DataFrame(rows)
corr.to_csv(os.path.join(OUT, 'P1_label_transfer_ambient_correlation.csv'), index=False)
best = corr.loc[corr.groupby('query_type').spearman_rho.idxmax()].sort_values('query_type')
log('\nBest pseudobulk match after ambient filtering:')
log(best.to_string(index=False))
key = corr[corr.query_type == 'MuSC'].set_index('reference_class').spearman_rho
log('MuSC cluster: rho(MuSC ref)=%.4f, rho(mature muscle ref)=%.4f' %
    (key.get('MuSC', np.nan), key.get('Mature_skeletal_muscle', np.nan)))

# ---------- cell-level transfer ----------
rng = np.random.default_rng(20261207)
train = []
for ct in rclasses:
    idx = np.where(ref_broad == ct)[0]
    train.extend(rng.choice(idx, size=min(600, len(idx)), replace=False).tolist())
train = np.array(sorted(train))
mu, sd = ref_H2[train].mean(axis=0), ref_H2[train].std(axis=0)
sd[sd < 1e-6] = 1.0
Xtr = np.clip((ref_H2[train] - mu) / sd, -10, 10)
clf = LogisticRegression(max_iter=1200, C=0.2, class_weight='balanced', n_jobs=-1)
clf.fit(Xtr, ref_broad[train])
classes = clf.classes_
probs = np.zeros((qry_H2.shape[0], len(classes)), dtype=np.float32)
for a in range(0, qry_H2.shape[0], 4000):
    b = min(a + 4000, qry_H2.shape[0])
    probs[a:b] = clf.predict_proba(np.clip((qry_H2[a:b] - mu) / sd, -10, 10))
pred = classes[np.argmax(probs, axis=1)]
summary = []
for ct in qtypes:
    idx = qry_type == ct
    vc = pd.Series(pred[idx]).value_counts(normalize=True)
    summary.append(dict(query_type=ct, n=int(idx.sum()),
        pct_MuSC=round(100*vc.get('MuSC', 0), 2),
        pct_Mature_muscle=round(100*vc.get('Mature_skeletal_muscle', 0), 2),
        pct_Fibroblast=round(100*vc.get('Fibroblast', 0), 2),
        pct_SMC_Pericyte=round(100*(vc.get('SMC', 0)+vc.get('Pericyte', 0)), 2),
        pct_Endothelial=round(100*vc.get('Endothelial', 0), 2),
        pct_Macrophage=round(100*vc.get('Macrophage', 0), 2),
        median_confidence=round(float(np.median(probs[idx].max(axis=1))), 4)))
sm = pd.DataFrame(summary)
sm.to_csv(os.path.join(OUT, 'P1_label_transfer_ambient_cluster_summary.csv'), index=False)
log('\nCell-level transfer after ambient filtering:')
log(sm.to_string(index=False))

# ---------- marker-panel contrast (query vs reference, same genes) ----------
musc_genes = [g for g in canonical_musc if g in set(g2)]
myo_genes = [g for g in canonical_myo if g in set(g2)]
log('\ncanonical MuSC genes retained in panel:', musc_genes)
log('canonical myonuclear genes retained:', myo_genes)
panel = {}
if musc_genes:
    mi = [np.where(g2 == g)[0][0] for g in musc_genes]
    for ct in qtypes:
        panel[(ct, 'query')] = panel.get((ct, 'query'), 0)
    musc_q = pd.Series({ct: float(qpb[ct][mi].mean()) for ct in qtypes})
    musc_r = pd.Series({ct: float(rpb[ct][mi].mean()) for ct in rclasses})
    musc_q.to_csv(os.path.join(OUT, 'P1_musc_marker_panel_query.csv'), header=['mean_lognorm'])
    musc_r.to_csv(os.path.join(OUT, 'P1_musc_marker_panel_reference.csv'), header=['mean_lognorm'])
    log('\nMuSC-marker panel mean log-norm (query):')
    log(musc_q.sort_values(ascending=False).round(4).to_string())
    log('MuSC-marker panel mean log-norm (reference):')
    log(musc_r.sort_values(ascending=False).round(4).to_string())

json.dump(dict(n_genes_kept=int(keep.sum()),
    naive_result='all clusters assigned to Mature_skeletal_muscle (scRNA/snRNA platform artefact)',
    ambient_filtered_best_match=best.to_dict('records'),
    ambient_filtered_summary=summary,
    musc_panel_query={k: float(v) for k, v in musc_q.items()} if musc_genes else {},
    musc_panel_reference={k: float(v) for k, v in musc_r.items()} if musc_genes else {},
    interpretation='Naive cross-platform label transfer is invalid; even after ambient filtering '
                   'the dominant cluster does not resolve to the reference MuSC class, so the '
                   'deposited MuSC label remains an annotation assumption, not a validated identity.'),
    open(os.path.join(OUT, 'P1_label_transfer_ambient_report.json'), 'w', encoding='utf-8'), indent=2)
log('\nsaved ambient-filtered outputs')
