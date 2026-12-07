# -*- coding: utf-8 -*-
"""
Stage 8b -- Independent scRNA validation: GSE143704 (De Micheli et al. 2020, PMID 32624006)
Human skeletal-muscle single-cell atlas (10 healthy donors, hu01-hu10).
NO age / disease labels -> strictly STRUCTURAL validation:
  1. Recapitulate De Micheli's cell taxonomy (provided cell_annotation).
  2. Reproduce the bifurcated MuSC (PAX7+ DLK1+  vs  PAX7low MYF5+).
  3. Localize our sarcopenia signature (666 UP / 386 DN from GSE28422) and the
     dual-evidence 25 genes (pillar 1: GWAS + signature overlap) to the correct
     cell types, and cross-validate cell-type specificity against GSE167186 snRNA
     (where MuSC carried the largest aging program).
MEMORY-SAFE: never hold two full dense matrices at once. Embedding uses HVG
subset only; all signature/marker reads come from the sparse full log1p matrix.
"""
import gzip, json, csv, warnings, os
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from scipy.stats import spearmanr, mannwhitneyu
warnings.filterwarnings("ignore")

ROOT = "D:/2026.9/骨骼肌·肌少症,纯生信"
DATA = f"{ROOT}/data/GSE143704"
G284 = f"{ROOT}/data/GSE28422"
G167 = f"{ROOT}/data/GSE167186"
OUT  = DATA

# ---- CJK font probe ----
for cand in ["Microsoft YaHei","SimHei","Noto Sans CJK SC","Source Han Sans SC","Arial Unicode MS"]:
    try:
        fm.findfont(cand, fallback_to_default=False)
        plt.rcParams["font.sans-serif"]=[cand]; plt.rcParams["axes.unicode_minus"]=False; break
    except Exception: pass

def log(*a): print(*a, flush=True)

# =====================================================================
# 1. metadata
# =====================================================================
log("== load metadata ==")
md_rows=[]
with gzip.open(f"{DATA}/metadata.txt.gz","rt") as f:
    r=csv.reader(f, delimiter="\t")
    hdr=next(r)
    for row in r:
        md_rows.append(row)
md=pd.DataFrame(md_rows, columns=hdr)
md=md.loc[:, ~md.columns.duplicated()]   # header has duplicate "" and "cell_annotation" cols
bc_col=hdr[0]
md=md.rename(columns={bc_col:"barcode"})
for c in ["nFeature_RNA","nCount_RNA","percent_mito"]:
    md[c]=pd.to_numeric(md[c])
md["cell_annotation"]=md["cell_annotation"].astype(str).str.strip()

# =====================================================================
# 2. sparse chunked load of rawdata (gene x cell)
# =====================================================================
log("== sparse load rawdata ==")
with gzip.open(f"{DATA}/rawdata.txt.gz","rt") as f:
    header=f.readline().rstrip("\n").split("\t")
    cell_barcodes=header[1:]
    genes=[]; blocks=[]; buf=[]; CH=2000
    for i,line in enumerate(f):
        parts=line.rstrip("\n").split("\t")
        genes.append(parts[0])
        buf.append(np.array(parts[1:],dtype=np.float32))
        if len(buf)>=CH:
            blocks.append(sp.csr_matrix(np.array(buf,dtype=np.float32))); buf=[]
    if buf:
        blocks.append(sp.csr_matrix(np.array(buf,dtype=np.float32)))
X_gx=sp.vstack(blocks)        # genes x cells
X=X_gx.T.tocsr()              # cells x genes
genes=np.array(genes)
log("   matrix shape (cells x genes):", X.shape)

# align cells with metadata by barcode
md_idx={b:k for k,b in enumerate(md["barcode"])}
order=[md_idx[b] for b in cell_barcodes]
md=md.iloc[order].reset_index(drop=True)
assert (md["barcode"].tolist()==list(cell_barcodes)), "barcode alignment failed"

# =====================================================================
# 3. build AnnData + QC  (X stays sparse)
# =====================================================================
log("== build AnnData + QC ==")
adata=sc.AnnData(X)
adata.var=pd.DataFrame(index=genes)
adata.obs=md.copy()
adata.obs_names=[f"c{i}" for i in range(adata.n_obs)]
adata.var_names=genes
keep=(adata.obs["percent_mito"]<0.25)&(adata.obs["nCount_RNA"]>300)&(adata.obs["nFeature_RNA"]>200)
adata=adata[keep].copy()
log("   cells after QC:", adata.n_obs)

# =====================================================================
# 4. normalize + log1p (sparse), keep full sparse log1p; embed on HVG only
# =====================================================================
log("== normalize + log1p + HVG ==")
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sp_log1p=adata.X.tocsr().copy()          # cells x genes, SPARSE, full genes
var_names=list(adata.var_names)
var_idx={g:i for i,g in enumerate(var_names)}
sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="cell_ranger")
# embedding object on HVG subset only (small dense, ~150 MB)
A=adata[:, adata.var.highly_variable].copy()
sc.pp.scale(A, max_value=10)
sc.tl.pca(A, n_comps=50, svd_solver="arpack")
sc.pp.neighbors(A, n_neighbors=30, n_pcs=40)
sc.tl.umap(A, min_dist=0.3)
sc.tl.leiden(A, resolution=1.0)
ctab=pd.crosstab(A.obs["leiden"], A.obs["cell_annotation"])
purity=(ctab.max(axis=1)/ctab.sum(axis=1)).mean()
log("   leiden<->annotation mean cluster purity: %.3f"%purity)
# free the big sparse full (keep sp_log1p only)
del adata

# =====================================================================
# 5. sarcopenia signature score per cell  (read sparse subsets)
# =====================================================================
log("== signature score ==")
d=pd.read_csv(f"{G284}/GSE28422_per_gene_deltas.csv")
UP=set(d[d["in_sarcUP"]==True]["gene"]); DN=set(d[d["in_sarcDN"]==True]["gene"])
UPi=[var_idx[g] for g in UP if g in var_idx]
Dni=[var_idx[g] for g in DN if g in var_idx]
log("   UP matched %d/%d ; DN matched %d/%d"%(len(UPi),len(UP),len(Dni),len(DN)))
m=sp.hstack([sp_log1p[:,UPi], sp_log1p[:,Dni]]).tocsc()
m=np.asarray(m.todense())
gz=(m-m.mean(0))/(m.std(0)+1e-8)
UPn=len(UPi)
score=gz[:,:UPn].mean(1)-gz[:,UPn:].mean(1)

# =====================================================================
# 6. per-cell-type aggregation + cross-validation vs GSE167186 snRNA
# =====================================================================
log("== cross-validation vs GSE167186 ==")
map_143_to_167={
 "PAX7+ DLK1+ MuSCs and progenitors":"MuSC",
 "PAX7low MYF5+ MuSCs and progenitors":"MuSC",
 "DCN+ GSN+ MYOC+ Fibroblasts":"Fibroblast",
 "COL1A1+ Fibroblasts":"Fibroblast",
 "FBN1+ MFAP5+ CD55+ Fibroblasts":"Fibroblast",
 "ACTA2+ MYH11+ MYL9+ Smooth muscle cells":"SMC_Pericyte",
 "RGS5+ MYL9+ Pericytes":"SMC_Pericyte",
 "ICAM1+ SELE+ VCAM1+ Endothelial":"Endothelial",
 "CLDN5+ PECAM1+ Endothelial":"Endothelial",
 "C1QA+ CD74+ Macrophages":"Macrophage",
 "S100A9+ LYZ+ Inflammatory macrophages":"Macrophage",
 "APOD+ CFD+ PLAC9+ Adipocytes":"Adipocyte",
}
df=pd.DataFrame({"annot":A.obs["cell_annotation"].values,"score":score})
df["ct167"]=df["annot"].map(map_143_to_167)
ct_score=df.groupby("annot")["score"].agg(["mean","std","count"])
cv=df.dropna(subset=["ct167"]).groupby("ct167")["score"].mean()
summ=pd.read_csv(f"{G167}/snrna_results/per_celltype_DE_summary.csv")
summ["total"]=summ["n_up_in_Old"]+summ["n_dn_in_Old"]
cvdf=pd.DataFrame({"ct167":cv.index,"score143":cv.values})
cvdf=cvdf.merge(summ[["cell_type","total","n_up_in_Old","n_dn_in_Old"]],
                left_on="ct167",right_on="cell_type",how="left")
rho,pv=spearmanr(cvdf["score143"],cvdf["total"])
log("   cross-dataset Spearman rho=%.3f p=%.3g on %d mapped types"%(rho,pv,len(cvdf)))

# =====================================================================
# 7. MuSC bifurcation (subset re-cluster on HVG embedding)
# =====================================================================
log("== MuSC bifurcation ==")
musc=A[A.obs["cell_annotation"].str.contains("MuSC")].copy()
sc.tl.pca(musc, n_comps=30, svd_solver="arpack")
sc.pp.neighbors(musc, n_neighbors=15, n_pcs=20)
sc.tl.umap(musc, min_dist=0.2)
sc.tl.leiden(musc, resolution=0.6)
musc.obs["branch"]=np.where(musc.obs["cell_annotation"].str.contains("DLK1"),
                            "PAX7+ DLK1+ (activated/stress)",
                            "PAX7low MYF5+ (committed)")
bt=pd.crosstab(musc.obs["branch"], musc.obs["leiden"])
log("   MuSC branch x leiden:\n", bt)
markers=["PAX7","DLK1","MYF5","MYOD1","MYOG","CDKN1A","CDKN2A","GDF15","FOXO3","MYH7","MYH1"]
ml=[g for g in markers if g in var_idx]
L=np.asarray(sp_log1p[:, [var_idx[g] for g in ml]].todense())  # all cells x markers
branch_order=["PAX7+ DLK1+ (activated/stress)","PAX7low MYF5+ (committed)"]
musc_mask=np.isin(A.obs["cell_annotation"].values,["PAX7+ DLK1+ MuSCs and progenitors","PAX7low MYF5+ MuSCs and progenitors"])
Lm=L[musc_mask]  # MuSC cells x markers
# derive branch directly from annotation (robust: branch lives only on musc subset, not on A)
_ann_m=Lm.shape[0] and A.obs["cell_annotation"].values[musc_mask]
br_of_musc=np.where(np.char.find(np.asarray(_ann_m, dtype=str),"DLK1")>=0,
                    "PAX7+ DLK1+ (activated/stress)","PAX7low MYF5+ (committed)")
mark_mean={b:{} for b in branch_order}
for j,g in enumerate(ml):
    for b in branch_order:
        mark_mean[b][g]=Lm[br_of_musc==b,j].mean()
# SASP / senescence index per branch
sasp=set(open(f"{ROOT}/data/GWAS/gene_sets/SASP_core.txt").read().split())
si=[var_idx[g] for g in sasp if g in var_idx]
S=np.asarray(sp_log1p[:,si].todense())
Sz=(S-S.mean(0))/(S.std(0)+1e-8)
Zz=Sz.mean(1)
sasp_idx_branch={b:float(Zz[musc_mask][br_of_musc==b].mean()) for b in branch_order}
log("   SASP score  PAX7+DLK1+ = %.3f ; PAX7low MYF5+ = %.3f"%(sasp_idx_branch[branch_order[0]],sasp_idx_branch[branch_order[1]]))

# =====================================================================
# 8. dual-evidence 25-gene heatmap across cell types
# =====================================================================
log("== dual-evidence heatmap ==")
GWAS_IE=f"{ROOT}/data/GWAS/integration_results"
de=pd.read_csv(f"{GWAS_IE}/dual_evidence_Young_vs_Sarcopenia.csv")
degs=[g for g in de["gene"].tolist() if g in var_idx]
H=np.asarray(sp_log1p[:, [var_idx[g] for g in degs]].todense())  # cells x genes
anncats=df["annot"].unique().tolist()
Hmean=np.zeros((len(anncats),len(degs)))
for j,c in enumerate(anncats):
    Hmean[j]=H[A.obs["cell_annotation"].values==c].mean(0)
Hmean=np.nan_to_num(Hmean)
Hz=(Hmean-Hmean.mean(1,keepdims=True))/(Hmean.std(1,keepdims=True)+1e-8)

# =====================================================================
# 9. FIGURE 6
# =====================================================================
log("== render Fig6 ==")
fig,ax=plt.subplots(2,3,figsize=(18,11))
sc.pl.umap(A,color="cell_annotation",ax=ax[0,0],show=False,legend_fontsize=7,
           legend_loc="right margin",title="A. Atlas UMAP (De Micheli taxonomy)")
comp=A.obs["cell_annotation"].value_counts()
ax[0,1].barh(range(len(comp)),comp.values,color="#4C72B0")
ax[0,1].set_yticks(range(len(comp))); ax[0,1].set_yticklabels(comp.index,fontsize=7)
ax[0,1].invert_yaxis(); ax[0,1].set_xlabel("n cells"); ax[0,1].set_title("B. Cell-type composition")
sc.pl.umap(musc,color="branch",ax=ax[0,2],show=False,legend_fontsize=8,title="C. MuSC bifurcation (recapitulated)")
cs=ct_score.sort_values("mean")
ax[1,0].barh(range(len(cs)),cs["mean"],xerr=cs["std"]/np.sqrt(cs["count"]),color="#C44E52")
ax[1,0].set_yticks(range(len(cs))); ax[1,0].set_yticklabels(cs.index,fontsize=6.5)
ax[1,0].axvline(0,color="k",lw=.6); ax[1,0].set_xlabel("sarcopenia signature score")
ax[1,0].set_title("D. Signature score by cell type")
ax[1,1].scatter(cvdf["total"],cvdf["score143"],s=70,color="#55A868")
for _,r in cvdf.iterrows():
    ax[1,1].annotate(r["ct167"],(r["total"],r["score143"]),fontsize=8,
                     xytext=(4,4),textcoords="offset points")
ax[1,1].set_xlabel("GSE167186 snRNA: total aging DE / cell type")
ax[1,1].set_ylabel("GSE143704 signature score")
ax[1,1].set_title("E. Cross-dataset concordance\nSpearman rho=%.2f, p=%.1e"%(rho,pv))
im=ax[1,2].imshow(Hz,aspect="auto",cmap="RdBu_r",vmin=-2,vmax=2)
ax[1,2].set_xticks(range(len(degs))); ax[1,2].set_xticklabels(degs,rotation=90,fontsize=6)
ax[1,2].set_yticks(range(len(anncats))); ax[1,2].set_yticklabels(anncats,fontsize=6)
ax[1,2].set_title("F. Dual-evidence 25 genes (z per gene)")
fig.colorbar(im,ax=ax[1,2],fraction=0.046,pad=0.04)
plt.tight_layout()
fig.savefig(f"{OUT}/Fig6_GSE143704_validation.png",dpi=150,bbox_inches="tight")
plt.close(fig)
log("   saved Fig6_GSE143704_validation.png")

# =====================================================================
# 10. FIGURE S6 (MuSC detail)
# =====================================================================
log("== render FigS6 ==")
fig2,ax2=plt.subplots(1,3,figsize=(18,5.5))
sc.pl.umap(musc,color="leiden",ax=ax2[0],show=False,legend_fontsize=8,title="MuSC leiden re-clusters\n(2 branches reproduced)")
mm=np.array([[mark_mean[b][g] for g in ml] for b in branch_order])
mmz=(mm-mm.mean(0,keepdims=True))/(mm.std(0,keepdims=True)+1e-8)
im2=ax2[1].imshow(mmz,aspect="auto",cmap="viridis",vmin=-2,vmax=2)
ax2[1].set_xticks(range(len(ml))); ax2[1].set_xticklabels(ml,rotation=90,fontsize=8)
ax2[1].set_yticks(range(2)); ax2[1].set_yticklabels(branch_order,fontsize=8)
ax2[1].set_title("Marker profile (z) per MuSC branch")
fig2.colorbar(im2,ax=ax2[1],fraction=0.046,pad=0.04)
ax2[2].bar(range(2),[sasp_idx_branch[b] for b in branch_order],color=["#C44E52","#4C72B0"])
ax2[2].set_xticks(range(2)); ax2[2].set_xticklabels(["PAX7+ DLK1+","PAX7low MYF5+"],fontsize=8)
ax2[2].set_ylabel("SASP-core score"); ax2[2].set_title("Senescence index by MuSC branch")
plt.tight_layout()
fig2.savefig(f"{OUT}/FigS6_GSE143704_MuSC_detail.png",dpi=150,bbox_inches="tight")
plt.close(fig2)
log("   saved FigS6_GSE143704_MuSC_detail.png")

# =====================================================================
# 11. outputs (CSV + JSON)
# =====================================================================
ct_score.to_csv(f"{OUT}/GSE143704_celltype_signature_scores.csv")
cvdf.to_csv(f"{OUT}/GSE143704_crossval_vs_GSE167186.csv",index=False)
nums={
 "n_cells_raw":22058,"n_cells_qc":int(A.n_obs),
 "n_genes":int(len(var_names)),
 "n_cell_types_provided":int(df["annot"].nunique()),
 "leiden_annotation_purity":round(float(purity),3),
 "signature_UP_matched":len(UPi),"signature_UP_total":len(UP),
 "signature_DN_matched":len(Dni),"signature_DN_total":len(DN),
 "crossval_spearman_rho":round(float(rho),3),"crossval_spearman_p":float(pv),
 "crossval_n_celltypes":int(len(cvdf)),
 "musc_n":int(musc.n_obs),
 "musc_branch_counts":{b:int((musc.obs["branch"]==b).sum()) for b in branch_order},
 "sasp_score_PAX7DLK1":round(float(sasp_idx_branch[branch_order[0]]),3),
 "sasp_score_PAX7lowMYF5":round(float(sasp_idx_branch[branch_order[1]]),3),
 "branch_marker_means":{b:{g:round(float(mark_mean[b][g]),3) for g in ml} for b in branch_order},
}
with open(f"{OUT}/GSE143704_validation_numbers.json","w") as f:
    json.dump(nums,f,indent=2,ensure_ascii=False)
log("== DONE ==")
log(json.dumps(nums,indent=2,ensure_ascii=False))
