#!/usr/bin/env python3
"""Stage 1-4 follow-up: improved per-cell annotation (richer muscle marker panel)
+ GWAS x single-cell genetics (pillar 1): which muscle cell types' specific genes
are enriched for ALM GWAS signal? Reuses saved snrna_annotated.h5ad (no re-run).
"""
import os, numpy as np, pandas as pd
import scanpy as sc
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
GWAS_GENE = "D:/2026.9/骨骼肌·肌少症,纯生信/data/GWAS/integration_results/gwas_gene_level.csv"
OUT = os.path.join(HERE, "snrna_results"); os.makedirs(OUT, exist_ok=True)

print("[load] annotated adata ...")
adata = sc.read(os.path.join(OUT, "snrna_annotated.h5ad"))
print("   cells:", adata.n_obs, "genes in raw:", adata.raw.shape[1])

# ---------- 1. richer muscle marker panel (per-cell scoring) ----------
markers = {
 "MuSC":        ["PAX7","MYF5","MYOD1","MEF2C","PAX3","CAV3","MEGF10","ASPH","MYH1","MYH4"],
 "FAP":         ["PDGFRA","THY1","DPP4","PI16","ICAM1","CD34","COL1A1","DCN"],
 "Tenocyte":    ["SCX","TNMD","COMP","COL1A1","DCN","THBS4"],
 "Endothelial": ["PECAM1","CDH5","CLDN5","VWF","PLVAP","KDR","FLT1"],
 "SMC_Pericyte":["ACTA2","MYH11","PDGFRB","RGS5","CSPG4","MCAM"],
 "Macrophage":  ["LYZ","CD68","CD14","ITGAM","AIF1","C1QA","C1QB","C1QC"],
 "Fibroblast":  ["COL1A2","LUM","S100A4","COL3A1","FBN1","VIM"],
 "Schwann":     ["S100B","SOX10","MPZ","PMP22","GFAP"],
 "Adipocyte":   ["PPARG","FABP4","ADIPOQ","PLIN1","FASN"],
}
print("[annotate] per-cell scoring ...")
for ct, gs in markers.items():
    gs = [g for g in gs if g in adata.raw.var_names]
    if gs:
        sc.tl.score_genes(adata, gs, score_name=f"score_{ct}")
score_cols = [f"score_{c}" for c in markers if f"score_{c}" in adata.obs.columns]
mat = adata.obs[score_cols].values
best = np.argmax(mat, axis=1)
adata.obs["cell_type2"] = [score_cols[i].replace("score_","") for i in best]
print(adata.obs["cell_type2"].value_counts())

# ---------- 2. cell-type specificity (on log1p raw expr) ----------
print("[specificity] computing per-cell-type top genes ...")
raw = adata.raw.X
var = adata.raw.var_names
gwas = pd.read_csv(GWAS_GENE)
gwas_idx = set(gwas["gene"])
# mean log-expr per cell type
cts = adata.obs["cell_type2"].cat.categories if hasattr(adata.obs["cell_type2"],"cat") else pd.unique(adata.obs["cell_type2"])
specificity = {}  # ct -> list of (gene, spec)
for ct in cts:
    mask = (adata.obs["cell_type2"] == ct).values
    other = ~mask
    m_in = np.asarray(raw[mask].mean(axis=0)).ravel()
    m_out = np.asarray(raw[other].mean(axis=0)).ravel()
    spec = m_in - m_out  # simple specificity (log-expr diff)
    order = np.argsort(-spec)
    top = [(var[i], float(spec[i])) for i in order[:300] if var[i] in gwas_idx]
    specificity[ct] = top
    print(f"   {ct}: {len(top)} specific genes in GWAS universe")

# ---------- 3. ALM GWAS enrichment per cell type ----------
gn = gwas.set_index("gene")["gwas_min_p"].to_dict()
neglog = {g: -np.log10(max(p,1e-300)) for g,p in gn.items()}
rows = []
for ct, top in specificity.items():
    gs = [g for g,_ in top]
    if len(gs) < 10: continue
    set_nl = np.array([neglog[g] for g in gs if g in neglog])
    bg = np.array([neglog[g] for g in gn if g not in set(gs)])
    u, p = stats.mannwhitneyu(set_nl, bg, alternative="greater")
    rows.append({"cell_type": ct, "n_specific_genes": len(gs),
                 "median_neglog10p_set": round(float(np.median(set_nl)),3),
                 "median_neglog10p_bg": round(float(np.median(bg)),3),
                 "wilcoxon_p": p,
                 "n_gwas_hit": int(sum(1 for g in gs if gn.get(g,1)<5e-8))})
    print(f"   {ct:12s} n={len(gs):4d} wilcoxon_p={p:.1e}")
res = pd.DataFrame(rows).sort_values("wilcoxon_p")
res.to_csv(os.path.join(OUT,"celltype_gwas_enrichment.csv"), index=False)
print("   ->", os.path.join(OUT,"celltype_gwas_enrichment.csv"))

# ---------- 4. figures ----------
# UMAP colored by improved cell type
sc.pl.umap(adata, color="cell_type2", save="_celltypes_improved.png", show=False, title="snRNA cell types (muscle panel)")
# enrichment bar
order = res.sort_values("wilcoxon_p", ascending=False)
fig, ax = plt.subplots(figsize=(8,4))
y = np.arange(len(order))
ax.barh(y, -np.log10(order["wilcoxon_p"].clip(lower=1e-300)), color="#2ca02c")
ax.set_yticks(y); ax.set_yticklabels(order["cell_type"], fontsize=8)
ax.axvline(-np.log10(0.05), ls="--", c="k", lw=0.8)
ax.set_xlabel("-log10(Mann-Whitney p): cell-type-specific genes enriched for ALM GWAS")
ax.set_title("ALM GWAS x single-cell genetics: which muscle cell types carry the signal?")
fig.tight_layout(); fig.savefig(os.path.join(OUT,"celltype_gwas_enrichment.png"), dpi=130); plt.close(fig)

# save updated annotation
adata.write(os.path.join(OUT,"snrna_annotated.h5ad"))
print("[done] improved annotation + cell-type GWAS enrichment saved")
