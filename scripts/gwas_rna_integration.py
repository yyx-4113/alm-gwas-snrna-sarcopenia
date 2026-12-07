#!/usr/bin/env python3
"""Stage 7 - GWAS x transcriptome integration (pillar 1).
ALM GWAS (GCST90000025, GRCh37) gene-level min-p  x  bulk DE + senescence/muscle sets.
Outputs: gwas_gene_level.csv, gwas_rna_convergence_results.csv, gwas_convergence.png
"""
import os, gzip, csv, bisect
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
BULK = "D:/2026.9/骨骼肌·肌少症,纯生信/data/GSE167186"
SSF  = os.path.join(HERE, "GCST90000025_GRCh37.tsv")
GTF  = os.path.join(HERE, "gencode.v19.annotation.gtf.gz")
GENESETS = os.path.join(HERE, "gene_sets")
WINDOW = 50_000  # +-50 kb
os.makedirs("integration_results", exist_ok=True)

# ---------- 1. parse GENCODE v19 (GRCh37) protein-coding genes ----------
print("[1] parsing GENCODE v19 GTF (GRCh37) ...")
genes = {}  # gene_name -> [chr, min_start, max_end]
with gzip.open(GTF, "rt") as f:
    for line in f:
        if not line.startswith("#") and "\tgene\t" in line:
            parts = line.rstrip("\n").split("\t")
            chrom = parts[0].replace("chr", "") if parts[0].startswith("chr") else parts[0]
            start, end = int(parts[3]), int(parts[4])
            attr = parts[8]
            gid = gtype = gname = None
            for kv in attr.strip().split(";"):
                kv = kv.strip()
                if kv.startswith("gene_id"):
                    gid = kv.split('"')[1]
                elif kv.startswith("gene_type"):
                    gtype = kv.split('"')[1]
                elif kv.startswith("gene_name"):
                    gname = kv.split('"')[1]
            if gtype != "protein_coding" or not gname:
                continue
            if gname not in genes:
                genes[gname] = [chrom, start, end]
            else:
                genes[gname][1] = min(genes[gname][1], start)
                genes[gname][2] = max(genes[gname][2], end)
print("    protein-coding genes (by name):", len(genes))

# ---------- 2. stream summary stats -> per-chr sorted (pos, p) ----------
print("[2] streaming summary stats (1.02 GB) ...")
hdr = open(SSF, "r").readline().rstrip("\n").split("\t")
ci = {c: i for i, c in enumerate(hdr)}
c_col, p_col, b_col = ci["chromosome"], ci["p_value"], ci["base_pair_location"]
col_chr, col_pos, col_p = hdr[c_col], hdr[b_col], hdr[p_col]
print("    columns:", {k: hdr[ci[k]] for k in ["chromosome","base_pair_location","p_value"]})
per_chr_pos, per_chr_p = {}, {}
reader = pd.read_csv(SSF, sep="\t", header=0, chunksize=2_000_000,
                     usecols=[col_chr, col_pos, col_p],
                     dtype={col_chr: str, col_pos: "Int64", col_p: "float64"})
n = 0
for chunk in reader:
    chunk = chunk.dropna(subset=[col_pos, col_p])
    for chrom, g in chunk.groupby(col_chr):
        pos = g[col_pos].to_numpy(dtype="int64")
        pv = g[col_p].to_numpy(dtype="float64")
        if chrom in per_chr_pos:
            per_chr_pos[chrom] = np.concatenate([per_chr_pos[chrom], pos])
            per_chr_p[chrom]   = np.concatenate([per_chr_p[chrom], pv])
        else:
            per_chr_pos[chrom], per_chr_p[chrom] = pos, pv
    n += len(chunk)
    print(f"    ... {n:,} SNPs parsed", end="\r")
print(f"\n    total SNPs: {n:,} across {len(per_chr_pos)} chromosomes")
for c in per_chr_pos:
    s = np.argsort(per_chr_pos[c])
    per_chr_pos[c] = np.sort(per_chr_pos[c])
    per_chr_p[c] = per_chr_p[c][s]

# ---------- 3. per-gene min p ----------
print("[3] computing per-gene min-p (+-50kb) ...")
gwas_minp = {}
for gname, (chrom, st, en) in genes.items():
    if chrom not in per_chr_pos:
        gwas_minp[gname] = 1.0
        continue
    pos = per_chr_pos[chrom]; pv = per_chr_p[chrom]
    i0 = bisect.bisect_left(pos, st - WINDOW)
    i1 = bisect.bisect_right(pos, en + WINDOW)
    gwas_minp[gname] = float(pv[i0:i1].min()) if i1 > i0 else 1.0
universe = set(genes.keys())
print("    genes with GWAS signal (min_p<5e-8):", sum(1 for v in gwas_minp.values() if v < 5e-8))
pd.DataFrame([{"gene": g, "chr": genes[g][0], "start": genes[g][1], "end": genes[g][2],
               "gwas_min_p": gwas_minp[g], "gwas_neglog10p": -np.log10(max(gwas_minp[g], 1e-300))}
              for g in universe]).to_csv("integration_results/gwas_gene_level.csv", index=False)

# ---------- 4. convergence tests ----------
def load_set(fn):
    with open(fn) as f:
        return [x.strip() for x in f if x.strip()]

sets = {}
# bulk DE sets (from Stage 6)
sets["DE_Young_vs_Sarcopenia"] = load_set(f"{BULK}/GWASxRNA_Young_vs_Sarcopenia_FDRsig.txt")
sets["DE_Young_vs_OldHealthy"]  = load_set(f"{BULK}/GWASxRNA_Young_vs_OldHealthy_FDRsig.txt")
sets["DE_Young_vs_Sarcopenia_strongFC"] = load_set(f"{BULK}/GWASxRNA_Young_vs_Sarcopenia_strongFC.txt")
# senescence / muscle sets
for fn in os.listdir(GENESETS):
    if fn.endswith(".txt"):
        sets[fn[:-4]] = load_set(os.path.join(GENESETS, fn))

rows = []
all_neglog = np.array([gwas_minp[g] for g in universe])
all_neglog = -np.log10(np.maximum(all_neglog, 1e-300))
for name, gs in sets.items():
    in_uni = [g for g in gs if g in universe]
    if len(in_uni) < 5:
        continue
    bg = [g for g in universe if g not in set(in_uni)]
    set_nl = -np.log10(np.maximum(np.array([gwas_minp[g] for g in in_uni]), 1e-300))
    bg_nl  = -np.log10(np.maximum(np.array([gwas_minp[g] for g in bg]), 1e-300))
    u, p_wil = stats.mannwhitneyu(set_nl, bg_nl, alternative="greater")
    # hypergeometric: GWAS hit = min_p < 5e-8
    M = len(universe); n_hit = sum(1 for g in universe if gwas_minp[g] < 5e-8)
    N = len(in_uni); k = sum(1 for g in in_uni if gwas_minp[g] < 5e-8)
    if 0 < k < N and 0 < n_hit < M:
        p_hyp = stats.hypergeom.sf(k - 1, M, n_hit, N)
        OR = (k / (N - k)) / ((n_hit - k) / (M - n_hit - N + k))
    else:
        p_hyp, OR = float("nan"), float("nan")
    rows.append({"set": name, "n_in_universe": len(in_uni), "median_neglog10p_set": round(float(np.median(set_nl)),3),
                 "median_neglog10p_bg": round(float(np.median(bg_nl)),3),
                 "wilcoxon_p": p_wil, "n_gwas_hit": k, "hypergeom_OR": round(OR,3),
                 "hypergeom_p": p_hyp})
    print(f"    {name:38s} n={len(in_uni):4d}  wilcoxon_p={p_wil:.1e}  hit={k}  OR={OR:.2f}  hyp_p={p_hyp:.1e}")

res = pd.DataFrame(rows).sort_values("wilcoxon_p")
res.to_csv("integration_results/gwas_rna_convergence_results.csv", index=False)
print("    -> integration_results/gwas_rna_convergence_results.csv")

# ---------- 5. figure ----------
order = res.sort_values("wilcoxon_p", ascending=False)
colors = {"DE":"#1f77b4", "SASP":"#d62728", "Hallmark":"#2ca02c"}
def cat(s):
    if s.startswith("DE"): return "DE"
    if s.startswith("SASP"): return "SASP"
    return "Hallmark"
fig, ax = plt.subplots(figsize=(9, max(4, len(order)*0.32)))
y = np.arange(len(order))
ax.barh(y, -np.log10(order["wilcoxon_p"].clip(lower=1e-300)),
        color=[colors[cat(s)] for s in order["set"]])
ax.set_yticks(y); ax.set_yticklabels(order["set"], fontsize=8)
ax.axvline(-np.log10(0.05), ls="--", c="k", lw=0.8)
ax.set_xlabel("-log10(Mann-Whitney p): set GWAS signal > background")
ax.set_title("ALM GWAS x transcriptome convergence (gene-level min-p)")
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=colors[c], label=c) for c in colors], fontsize=8, loc="lower right")
fig.tight_layout(); fig.savefig("integration_results/gwas_convergence.png", dpi=130); plt.close(fig)
print("[done] integration complete")
