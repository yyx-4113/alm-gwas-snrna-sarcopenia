#!/usr/bin/env python3
"""Tier 2 返修补强 ①: 双证据候选基因精细定位 (fine-mapping-lite) + LocusZoom 风格位点图。

输入:
  - GCST90000025_GRCh37.tsv  (ALM GWAS 汇总统计, 18.4M 变异, 1 GB)
  - integration_results/gwas_gene_level.csv  (gene,chr,start,end,gwas_min_p,...)
  - integration_results/dual_evidence_Young_vs_Sarcopenia.csv (gene,log2FC,pval,FDR,gwas_min_p,combined_score)
  - GSE167186/snrna_results/celltype_gwas_enrichment.csv (细胞类型 GWAS 富集, 聚合层)

方法学 (诚实声明):
  - 本脚本做「LD-free 精细定位近似」: 在基因 ±250 kb 窗口内提取全部 GWAS 变异,
    用位置聚类 (gap>500 kb 视为独立信号) 估计独立信号数。这不等同于需要 LD 参考
    (1000G) + fine-mapping 软件 (susieR/FINEMAP) 的真精细定位, 也非 colocalization
    (需 GTEx 肌 eQTL)。两者列为下一步, 见计划书第十一章 Tier 2 段。
  - 窗口 ±250 kb 内 p<5e-8 变异数 = 该位点信号"广度"; 位置聚类簇数 = 独立信号近似。

输出:
  - integration_results/finemap_dual_evidence.csv   (候选基因精细定位表)
  - integration_results/Fig6c_locuszoom_top.png     (Top 候选 LocusZoom 风格图)
  - integration_results/Fig6c_locuszoom_UQCC1.png   (单一旗舰候选放大图)
  - finemap.log
"""
import os, sys, csv, bisect, time, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
SSF  = os.path.join(HERE, "GCST90000025_GRCh37.tsv")
GGL  = os.path.join(HERE, "integration_results", "gwas_gene_level.csv")
DE   = os.path.join(HERE, "integration_results", "dual_evidence_Young_vs_Sarcopenia.csv")
CTE  = os.path.join(HERE, "..", "GSE167186", "snrna_results", "celltype_gwas_enrichment.csv")
OUT  = os.path.join(HERE, "integration_results")
os.makedirs(OUT, exist_ok=True)
LOG  = os.path.join(HERE, "finemap.log")
W = 250_000        # 基因 ± 窗口
CLUMP_GAP = 500_000  # 独立信号位置间距阈值

def log(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True)
    with open(LOG, "a") as f: f.write(s + "\n")

t0 = time.time()
log("[start] fine-mapping-lite of dual-evidence genes; W=%d CLUMP_GAP=%d" % (W, CLUMP_GAP))

# ---------- 1. load gene coordinates + dual-evidence annotations ----------
ggl = pd.read_csv(GGL)
de  = pd.read_csv(DE)
de_genes = set(de["gene"].tolist())
genes = ggl[ggl["gene"].isin(de_genes)].copy()
log("[load] dual-evidence genes with coordinates: %d / %d" % (len(genes), len(de)))

# cell-type enrichment (aggregate) for narrative context
cte = pd.read_csv(CTE)
cte_sorted = cte.sort_values("wilcoxon_p")
top_ct = cte_sorted.iloc[0]["cell_type"]
log("[ct] top GWAS-enriched cell type (aggregate): %s (wilcoxon_p=%.2e)" %
    (top_ct, cte_sorted.iloc[0]["wilcoxon_p"]))

# build per-chr gene windows
by_chr = {}
for _, r in genes.iterrows():
    c = str(r["chr"])
    by_chr.setdefault(c, []).append((int(r["start"]), int(r["end"]), r["gene"],
                                     float(r["gwas_min_p"])))
for c in by_chr:
    by_chr[c].sort(key=lambda x: x[0])
    by_chr[c] = {
        "start": np.array([g[0] for g in by_chr[c]], dtype="int64"),
        "end":   np.array([g[1] for g in by_chr[c]], dtype="int64"),
        "gene":  [g[2] for g in by_chr[c]],
        "gminp": [g[3] for g in by_chr[c]],
    }
log("[index] chromosomes with dual-evidence genes: %s" % ",".join(sorted(by_chr.keys())))

# ---------- 2. single-pass stream of summary stats ----------
# collected: gene -> list of (pos, p, variant_id, beta, eaf, ea, oa)
collected = {g: [] for g in genes["gene"].tolist()}
chr_list = list(by_chr.keys())
total = 0
with open(SSF, "r") as f:
    header = f.readline().rstrip("\n").split("\t")
    ci = {c: i for i, c in enumerate(header)}
    c_col, p_col, b_col = ci["chromosome"], ci["p_value"], ci["base_pair_location"]
    ea_col, oa_col = ci["effect_allele"], ci["other_allele"]
    eaf_col, beta_col = ci["effect_allele_frequency"], ci["beta"]
    for line in f:
        total += 1
        if total % 2_000_000 == 0:
            log("   ... %d SNPs scanned (%.1f min)" % (total, (time.time()-t0)/60))
        parts = line.rstrip("\n").split("\t")
        if len(parts) <= max(c_col, p_col, b_col):
            continue
        chrom = parts[c_col]
        if chrom not in by_chr:
            continue
        try:
            pos = int(parts[b_col]); p = float(parts[p_col])
        except ValueError:
            continue
        rec = by_chr[chrom]
        starts = rec["start"]
        # candidate genes: start <= pos + W
        idx = bisect.bisect_right(starts, pos + W) - 1
        while idx >= 0 and starts[idx] > pos + W:
            idx -= 1
        hit = False
        while idx >= 0 and starts[idx] >= pos - W:  # start-w <= pos  (start >= pos-W)
            if rec["end"][idx] + W >= pos:           # end+w >= pos
                g = rec["gene"][idx]
                collected[g].append((pos, p, parts[0],
                                     float(parts[beta_col]) if parts[beta_col] not in ("", "NA") else np.nan,
                                     parts[eaf_col], parts[ea_col], parts[oa_col]))
                hit = True
            idx -= 1
        # (if not hit, variant not in any window -> skip; fine)

log("[scan] done. total SNPs scanned=%d (%.1f min)" % (total, (time.time()-t0)/60))
n_var_total = sum(len(v) for v in collected.values())
log("[collect] variants kept in all windows: %d" % n_var_total)

# ---------- 3. per-gene fine-mapping-lite metrics ----------
rows = []
for _, r in genes.iterrows():
    g = r["gene"]
    arr = collected[g]
    if not arr:
        rows.append(dict(gene=g, chr=r["chr"], start=int(r["start"]), end=int(r["end"]),
                        gwas_min_p=r["gwas_min_p"], gwas_neglog10p=-np.log10(max(r["gwas_min_p"],1e-300)),
                        lead_variant="NA", lead_p=1.0, lead_neglog10p=0.0, lead_beta=np.nan,
                        lead_eaf="NA", lead_ea="NA", lead_oa="NA",
                        n_var_locus=0, n_sig_locus=0, n_indep_clusters=0, n_indep_clusters_sig=0))
        continue
    pos = np.array([a[0] for a in arr], dtype="int64")
    pv  = np.array([a[1] for a in arr], dtype="float64")
    # lead SNP = min p
    li = int(np.argmin(pv))
    lead = arr[li]
    n_sig = int(np.sum(pv < 5e-8))
    # position-clump independent signals
    order = np.argsort(pos)
    clusters = []
    cur = [order[0]]
    for k in order[1:]:
        if pos[k] - pos[cur[0]] <= CLUMP_GAP:
            cur.append(k)
        else:
            clusters.append(cur); cur = [k]
    clusters.append(cur)
    n_indep = len(clusters)
    n_indep_sig = sum(1 for cl in clusters if any(pv[k] < 5e-8 for k in cl))
    de_row = de[de["gene"] == g].iloc[0]
    rows.append(dict(
        gene=g, chr=r["chr"], start=int(r["start"]), end=int(r["end"]),
        gwas_min_p=r["gwas_min_p"], gwas_neglog10p=round(-np.log10(max(r["gwas_min_p"],1e-300)),3),
        lead_variant=lead[2], lead_p=lead[1], lead_neglog10p=round(-np.log10(max(lead[1],1e-300)),3),
        lead_beta=lead[3], lead_eaf=lead[4], lead_ea=lead[5], lead_oa=lead[6],
        n_var_locus=len(arr), n_sig_locus=n_sig,
        n_indep_clusters=n_indep, n_indep_clusters_sig=n_indep_sig,
        bulk_log2FC=de_row["log2FC"], bulk_FDR=de_row["FDR"],
        combined_score=de_row["combined_score"]))

fm = pd.DataFrame(rows).sort_values("combined_score", ascending=False)
fm.to_csv(os.path.join(OUT, "finemap_dual_evidence.csv"), index=False)
log("[table] wrote finemap_dual_evidence.csv : %d genes" % len(fm))
log("[table] genes with >=1 significant variant in locus: %d" % (fm["n_sig_locus"]>0).sum())
log("[table] genes with >=1 independent signal cluster: %d" % (fm["n_indep_clusters_sig"]>0).sum())

# ---------- 4. LocusZoom-style plots ----------
def locus_plot(g, savepath, title_extra=""):
    arr = collected[g]
    if not arr:
        return False
    pos = np.array([a[0] for a in arr], dtype="float64")
    pv  = np.array([a[1] for a in arr], dtype="float64")
    nl = -np.log10(np.maximum(pv, 1e-300))
    order = np.argsort(pos); pos = pos[order]; nl = nl[order]
    lead_i = int(np.argmax(nl))
    fig, ax = plt.subplots(figsize=(7.2, 3.0))
    sig = nl >= -np.log10(5e-8)
    ax.scatter(pos[~sig], nl[~sig], s=9, c="#9ecae1", alpha=0.8)
    ax.scatter(pos[sig], nl[sig], s=11, c="#fb6a4a", alpha=0.9)
    # gene body rectangle
    gstart, gend = int(genes[genes["gene"]==g]["start"].iloc[0]), int(genes[genes["gene"]==g]["end"].iloc[0])
    ax.add_patch(Rectangle((gstart, 0), gend-gstart, nl.max()*0.12, color="#31a354", alpha=0.35))
    ax.axhline(-np.log10(5e-8), ls="--", c="#888", lw=0.8)
    ax.annotate(g, (gstart, nl.max()*0.14), fontsize=9, color="#31a354", fontweight="bold")
    ax.annotate("lead: %s\np=%.1e" % (arr[order[lead_i]][2], arr[order[lead_i]][1]),
                (pos[lead_i], nl[lead_i]), fontsize=7, xytext=(4, -2), textcoords="offset points")
    ax.set_xlabel("Chromosomal position (GRCh37)")
    ax.set_ylabel("-log10(p)")
    ax.set_title("%s locus  (GWAS ALM, n=450,243)%s" % (g, title_extra), fontsize=10)
    ax.set_xlim(pos.min()-W*0.1, pos.max()+W*0.1)
    fig.tight_layout(); fig.savefig(savepath, dpi=130); plt.close(fig)
    return True

# top candidates by GWAS signal among dual-evidence (use gwas_neglog10p then combined_score)
top_genes = fm.sort_values(["gwas_neglog10p","combined_score"], ascending=False).head(8)["gene"].tolist()
log("[plot] top 8 by GWAS signal: %s" % ", ".join(top_genes))

# combined grid figure
n = len(top_genes); ncol = 2; nrow = int(np.ceil(n/ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(14, 2.8*nrow))
axes = np.atleast_1d(axes).ravel()
for i, g in enumerate(top_genes):
    arr = collected[g]
    pos = np.array([a[0] for a in arr], dtype="float64")
    pv  = np.array([a[1] for a in arr], dtype="float64")
    nl = -np.log10(np.maximum(pv,1e-300))
    order = np.argsort(pos); pos=pos[order]; nl=nl[order]
    ax = axes[i]
    sig = nl >= -np.log10(5e-8)
    ax.scatter(pos[~sig], nl[~sig], s=8, c="#9ecae1", alpha=0.8)
    ax.scatter(pos[sig], nl[sig], s=10, c="#fb6a4a", alpha=0.9)
    gstart=int(genes[genes["gene"]==g]["start"].iloc[0]); gend=int(genes[genes["gene"]==g]["end"].iloc[0])
    ax.add_patch(Rectangle((gstart,0), gend-gstart, nl.max()*0.12, color="#31a354", alpha=0.35))
    ax.axhline(-np.log10(5e-8), ls="--", c="#888", lw=0.7)
    ax.set_title("%s  (lead p=%.1e, %d sig var)" % (g, fm[fm.gene==g]["lead_p"].iloc[0], fm[fm.gene==g]["n_sig_locus"].iloc[0]), fontsize=9)
    ax.set_xlabel("position", fontsize=7); ax.set_ylabel("-log10(p)", fontsize=7)
    ax.tick_params(labelsize=6)
for j in range(i+1, len(axes)):
    axes[j].axis("off")
fig.suptitle("Dual-evidence candidate gene loci (ALM GWAS, ±250 kb windows; LD-free view)", fontsize=11)
fig.tight_layout(rect=[0,0,1,0.97]); fig.savefig(os.path.join(OUT,"Fig6c_locuszoom_top.png"), dpi=130); plt.close(fig)
log("[plot] wrote Fig6c_locuszoom_top.png")

# flagship single-gene plot
flagship = "UQCC1" if "UQCC1" in collected else top_genes[0]
locus_plot(flagship, os.path.join(OUT,"Fig6c_locuszoom_%s.png"%flagship), title_extra="  [flagship candidate]")
log("[plot] wrote Fig6c_locuszoom_%s.png" % flagship)

log("[done] fine-mapping-lite complete in %.1f min" % ((time.time()-t0)/60))
