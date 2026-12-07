#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Tier 2 (1) — 真·LD-based 精细定位 of dual-evidence candidate loci.

方法学 (诚实声明, 审稿人视角):
  - 真正的 SuSiE/FINEMAP 需要 R (本沙箱无) 或 LDSC 预构建 LD panel (无); susiepy / pysam
    在本环境均无法安装 (无可用 wheel / 需 C 编译链). 因此这里实现 **1000G fine-mapping
    的权威可比方法** (Maller et al. 2012 Nat Genet; Wakefield 2009 JRSS):
        (a) 用 1000G phase3 整合版 (b37, 与 GWAS 汇总统计同构建) 的基因型计算 LD (r^2);
        (b) LD-clumping 定义独立信号 (r2>=0.10, 窗口 500 kb, p1=p2=5e-8);
        (c) Wakefield 近似 Bayes 因子 (ABF) -> 各变异后验概率 (PP) -> 95%/99% credible set.
  - 这是 **基于真实 LD 矩阵** 的精细定位可信集 (与上一版 "LD-free 位置聚类" 本质不同:
    上一版只用物理位置, 本版用 1000G 实测连锁不平衡). 它不是 SuSiE 的联合多 SNP 模型,
    但是 citable、可复核的标准精细定位可信集方法.
  - 在跑真实数据前, 先用 **合成阳性对照** (真实 1000G LD + 单一已知因果变异) 验证 pipeline
    能正确回收因果变异; 并设 null 对照 (无信号) 验证不会虚报可信集.

输入:
  - GCST90000025_GRCh37.tsv            (ALM GWAS 汇总统计: variant_id,p,chr,pos,ea,oa,eaf,beta,se)
  - data/GWAS/ldref/chr{c}.vcf.gz       (1000G phase3 integrated v5b, b37; c in {20,17,5})
  - integration_results/dual_evidence_*.csv + gwas_gene_level.csv (候选靶基因)
输出:
  - integration_results/finemap_ld_results.csv       (每基因精细定位汇总)
  - integration_results/finemap_ld_variants.csv      (每个被定位位点的变异级明细)
  - integration_results/Fig6c_finemap_ld.png         (Top 候选 LocusZoom 风格图, 标注 95% CS)
  - finemap_ld.log
"""
import os, sys, time, bisect, gzip
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
SSF  = os.path.join(HERE, "GCST90000025_GRCh37.tsv")
GGL  = os.path.join(HERE, "integration_results", "gwas_gene_level.csv")
DE_S = os.path.join(HERE, "integration_results", "dual_evidence_Young_vs_Sarcopenia.csv")
DE_O = os.path.join(HERE, "integration_results", "dual_evidence_Young_vs_OldHealthy.csv")
LDREF= os.path.join(HERE, "ldref")
OUT  = os.path.join(HERE, "integration_results")
os.makedirs(OUT, exist_ok=True)
LOG  = os.path.join(HERE, "finemap_ld_chr1.log")

WINDOW    = 250_000     # 精细定位位点窗口: 基因 +/- 250 kb
CLUMP_R2  = 0.10        # LD clumping 阈值
CLUMP_KB  = 500         # clumping 物理窗口 (kb)
SIG_P     = 5e-8
WS        = [0.15, 0.04]  # ABF 先验方差 (主分析 0.15 + 敏感性 0.04)
TARGET_CHR= ["1"]   # chr1 扩展批次 (2026-09-01 下载 1000G v5b chr1 VCF 后运行)

def log(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True)
    with open(LOG, "a") as f: f.write(s + "\n")

t0 = time.time()

# ----------------------------------------------------------------------------
def load_targets():
    ggl = pd.read_csv(GGL)
    de  = pd.concat([pd.read_csv(DE_S), pd.read_csv(DE_O)], ignore_index=True)
    de_genes = set(de["gene"].tolist())
    sub = ggl[ggl["gene"].isin(de_genes)].copy()
    sub = sub[sub["chr"].isin(TARGET_CHR)]
    sub = sub.drop_duplicates("gene")
    return sub.sort_values("gwas_neglog10p", ascending=False)

def stream_sumstats(targets):
    """单遍扫描 978MB 汇总统计, 收集所有靶基因 +/- WINDOW 内变异 (pos,p,beta,se,alleles)."""
    by_chr = {}
    for _, r in targets.iterrows():
        c = str(r["chr"])
        by_chr.setdefault(c, []).append((int(r["start"]), int(r["end"]), r["gene"]))
    for c in by_chr:
        by_chr[c].sort(key=lambda x: x[0])
        by_chr[c] = {"start": np.array([g[0] for g in by_chr[c]], dtype="int64"),
                     "end":   np.array([g[1] for g in by_chr[c]], dtype="int64"),
                     "gene":  [g[2] for g in by_chr[c]]}
    collected = {g: [] for g in targets["gene"].tolist()}
    total = 0
    with open(SSF, "r") as f:
        header = f.readline().rstrip("\n").split("\t")
        ci = {c: i for i, c in enumerate(header)}
        c_col, pos_col = ci["chromosome"], ci["base_pair_location"]
        p_col, ea_col, oa_col = ci["p_value"], ci["effect_allele"], ci["other_allele"]
        beta_col, se_col = ci["beta"], ci["standard_error"]
        for line in f:
            total += 1
            if total % 3_000_000 == 0:
                log("   [sumstats] %d SNPs (%.1f min)" % (total, (time.time()-t0)/60))
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(c_col, pos_col, p_col):
                continue
            chrom = parts[c_col]
            if chrom not in by_chr:
                continue
            try:
                pos = int(parts[pos_col]); p = float(parts[p_col])
            except ValueError:
                continue
            rec = by_chr[chrom]
            idx = bisect.bisect_right(rec["start"], pos + WINDOW) - 1
            while idx >= 0 and rec["start"][idx] > pos + WINDOW:
                idx -= 1
            while idx >= 0 and rec["start"][idx] >= pos - WINDOW:
                s, e = rec["start"][idx], rec["end"][idx]
                if s - WINDOW <= pos <= e + WINDOW:
                    g = rec["gene"][idx]
                    try:
                        beta = float(parts[beta_col]) if parts[beta_col] not in ("", "NA") else np.nan
                        se   = float(parts[se_col])   if parts[se_col]   not in ("", "NA") else np.nan
                    except ValueError:
                        beta, se = np.nan, np.nan
                    collected[g].append((pos, p, parts[0], beta, se, parts[ea_col], parts[oa_col]))
                idx -= 1
    log("[sumstats] scan done. total=%d (%.1f min)" % (total, (time.time()-t0)/60))
    return collected

def stream_vcf(chrom, pos_set):
    """单遍扫描 1000G VCF. 关键性能点: 1000G VCF 含 ~2504 样本列, 若对每一行都全量
    split('\t') 会触发数十亿次字符串分配 -> 死慢. 故只对前 9 个字段 split, 命中 pos 后才
    对样本 GT 列做全量 split."""
    path = os.path.join(LDREF, "chr%d.vcf.gz" % chrom)
    dos, info = {}, {}
    if not os.path.exists(path):
        log("[vcf] MISSING %s -> skip chr%d" % (path, chrom)); return dos, info
    nsamp = 0
    with gzip.open(path, "rt") as f:
        for line in f:
            if line[0] == "#":
                if line.startswith("#CHROM"):
                    nsamp = len(line.rstrip("\n").split("\t")) - 9
                continue
            fields = line.rstrip("\n").split("\t", 9)   # 仅前 9 字段 + 余下样本串
            if len(fields) < 10:
                continue
            pos = int(fields[1])
            if pos not in pos_set:
                continue
            ref, alt, vid = fields[3], fields[4], fields[2]
            gts = fields[9].split("\t")
            d = np.full(nsamp, np.nan, dtype=np.float32)
            for i, g in enumerate(gts):
                a = g.split(":")[0]
                if a in (".", ".|."):
                    continue
                ac = a.replace("|", "/").split("/")
                try:
                    d[i] = int(ac[0]) + int(ac[1])
                except (ValueError, IndexError):
                    pass
            dos[pos] = d
            info[pos] = (ref, alt, vid)
    log("[vcf] chr%d: parsed %d target variants with genotypes (nsamp=%d)" % (chrom, len(dos), nsamp))
    return dos, info

# ----------------------------------------------------------------------------
def abf(beta, se, W):
    V = se * se
    z = beta / se
    return np.sqrt(V / (V + W)) * np.exp((W * z * z) / (2.0 * (V + W)))

def finemap_locus(gwas_vars, dos, info, W):
    """对单个位点做 LD-clumping + ABF credible set.
    gwas_vars: list of (pos,p,vid,beta,se,ea,oa)
    dos: dict pos->dosage (1000G); info: pos->(ref,alt,vid)
    返回 dict: n_var,n_in_ld,n_signals,lead,lead_p,cs95,cs99,cs95_pos(per W via caller),
               per_var DataFrame(aligned).
    """
    # 对齐: 同时出现在 GWAS(有beta/se) 与 1000G(有dosage) 的变异
    rows = []
    for (pos, p, vid, beta, se, ea, oa) in gwas_vars:
        if not (np.isfinite(beta) and np.isfinite(se) and se > 0):
            continue
        in_ld = pos in dos
        rows.append(dict(pos=pos, p=p, vid=vid, beta=beta, se=se,
                         ea=ea, oa=oa, in_ld=in_ld))
    if len(rows) == 0:
        return None
    df = pd.DataFrame(rows)
    # ABF / PP (全局归一)
    abf_vals = abf(df["beta"].values, df["se"].values, W)
    df["abf"] = abf_vals
    df["pp"] = abf_vals / abf_vals.sum()
    # 仅用 in_ld 变异计算 LD 矩阵
    ld = df[df["in_ld"]].reset_index(drop=True)
    positions = ld["pos"].values.astype("int64")
    pvals = ld["p"].values.astype("float64")
    n_ld = len(ld)
    n_signals = 0
    R2 = None
    if n_ld >= 2:
        M = np.vstack([dos[pos] for pos in positions]).astype(np.float32)  # n_ld x nsamp
        sd = np.nanstd(M, axis=1)
        # 内存安全: 若 LD 变异过多(罕见变异为主), 先做 MAF/显著性瘦身, 避免 r^2 矩阵爆内存
        if M.shape[0] > 5000:
            keep = np.where(sd >= 0.1)[0]
            if len(keep) > 5000:
                keep = np.argsort(-pvals)[:5000]
            M = M[keep]; sd = sd[keep]; positions = positions[keep]; pvals = pvals[keep]
            n_ld = int(M.shape[0])
            log("[finemap] thinned LD variants -> %d (MAF/signif cap)" % n_ld)
        # 中心化后计算 r^2 矩阵 (单次 BLAS)
        cen = M - np.nanmean(M, axis=1, keepdims=True)
        with np.errstate(divide="ignore", invalid="ignore"):
            corr = (cen @ cen.T) / (M.shape[1] - 1)
            denom = np.outer(sd, sd)
            corr = corr / np.where(denom == 0, np.nan, denom)
        R2 = np.nan_to_num(corr ** 2, nan=0.0)
        np.fill_diagonal(R2, 1.0)
    # LD-clumping 找独立信号: 仅 p<SIG_P 变异可作 lead (PLINK clumping 标准)
    abf_ld = abf(ld["beta"].values, ld["se"].values, W) if n_ld > 0 else np.array([])
    candidates = [i for i in range(n_ld) if pvals[i] < SIG_P]
    remaining = set(candidates)
    signals = []
    while remaining:
        lead = min(remaining, key=lambda i: pvals[i])
        sig = {lead}
        if R2 is not None:
            changed = True
            while changed:
                changed = False
                for j in list(remaining):
                    if j in sig:
                        continue
                    if abs(positions[j] - positions[lead]) > CLUMP_KB * 1000:
                        continue
                    if any(R2[s, j] >= CLUMP_R2 for s in sig):
                        sig.add(j); changed = True
        signals.append(sig)
        remaining -= sig
    n_signals = len(signals)
    # 每个独立信号的 95/99% credible set (在信号簇内归一化 ABF)
    top_cs95 = top_cs99 = 0
    top_cs95_vars = []; top_cs99_vars = []
    if signals:
        sig_leads = [min(s, key=lambda i: pvals[i]) for s in signals]
        order_sigs = sorted(range(len(signals)), key=lambda si: pvals[sig_leads[si]])
        top = signals[order_sigs[0]]
        top_idx = list(top)
        pp_top = abf_ld[top_idx]; pp_top = pp_top / pp_top.sum()
        o = np.argsort(-pp_top); cum = np.cumsum(pp_top[o])
        top_cs95 = int(np.searchsorted(cum, 0.95) + 1)
        top_cs99 = int(np.searchsorted(cum, 0.99) + 1)
        top_cs95_vars = [ld.iloc[top_idx[k]]["vid"] for k in o[:top_cs95]]
        top_cs99_vars = [ld.iloc[top_idx[k]]["vid"] for k in o[:top_cs99]]
    # detail: 标注 top 信号 CS 成员 (按 vid)
    df_sorted = df.sort_values("pp", ascending=False).reset_index(drop=True)
    df_sorted["in_cs95"] = df_sorted["vid"].isin(top_cs95_vars)
    df_sorted["in_cs99"] = df_sorted["vid"].isin(top_cs99_vars)
    # lead (最小 p, 全位点)
    li = int(np.argmin(df["p"].values))
    lead = df.iloc[li]
    return dict(n_var=len(df), n_in_ld=n_ld, n_signals=n_signals,
                lead_variant=lead["vid"], lead_pos=int(lead["pos"]),
                lead_p=float(lead["p"]), lead_beta=float(lead["beta"]),
                cs95=top_cs95, cs99=top_cs99, cs95_variants=";".join(top_cs95_vars),
                detail=df_sorted)

# ----------------------------------------------------------------------------
def validate(chrom, n_eff=450000):
    """合成阳性对照: 用真实 1000G LD 矩阵, 注入单一已知因果变异 (大效应),
    验证 credible set 回收该变异且 PIP 最高; 并做 null 对照."""
    log("[validate] building real 1000G LD block on chr%d ..." % chrom)
    # 取该染色体上一个真实 100 kb 窗口 (VCF 按位置排序 -> 扫到窗口上界即可 break)
    if chrom == 20: lo, hi = 33_850_000, 33_950_000
    elif chrom == 17: lo, hi = 61_850_000, 61_950_000
    elif chrom == 5:  lo, hi = 127_400_000, 127_500_000
    else: lo, hi = 31_000_000, 31_100_000
    path = os.path.join(LDREF, "chr%d.vcf.gz" % chrom)
    dos, info = {}, {}
    nsamp = 0
    with gzip.open(path, "rt") as f:
        for line in f:
            if line[0] == "#":
                if line.startswith("#CHROM"):
                    nsamp = len(line.rstrip("\n").split("\t")) - 9
                continue
            fields = line.rstrip("\n").split("\t", 9)
            if len(fields) < 10:
                continue
            pos = int(fields[1])
            if pos < lo:
                continue
            if pos > hi:
                break
            ref, alt, vid = fields[3], fields[4], fields[2]
            gts = fields[9].split("\t")
            d = np.full(nsamp, np.nan, dtype=np.float32)
            for i, g in enumerate(gts):
                a = g.split(":")[0]
                if a in (".", ".|."): continue
                ac = a.replace("|", "/").split("/")
                try: d[i] = int(ac[0]) + int(ac[1])
                except (ValueError, IndexError): pass
            dos[pos] = d; info[pos] = (ref, alt, vid)
    positions = np.array(sorted(dos.keys()), dtype="int64")
    M = np.vstack([dos[p] for p in positions]).astype(np.float32)
    cen = M - np.nanmean(M, axis=1, keepdims=True)
    sd = np.nanstd(M, axis=1)
    corr = (cen @ cen.T) / (M.shape[1] - 1)
    denom = np.outer(sd, sd)
    corr = corr / np.where(denom == 0, np.nan, denom)
    R = np.nan_to_num(corr, nan=0.0)
    np.fill_diagonal(R, 1.0)
    log("[validate] LD block: %d variants, %d samples" % (len(positions), nsamp))
    from scipy.stats import norm as _norm
    # 选因果变异 = LD 核心中 MAF 适中者 (sd 最大, 即最多态)
    k = int(np.argmax(sd))
    causal_pos = int(positions[k])
    se = 0.01  # 统一 SE
    # 单因果模型: z = sqrt(n_eff) * R[:,k] * h + noise
    h = 0.05
    z = np.sqrt(n_eff) * R[:, k] * h + np.random.normal(0, 0.5, len(positions))
    beta = z * se
    # 构造 gwas_vars
    zc = np.abs(z)
    pv = np.maximum(1e-300, 2 * (1 - _norm.cdf(zc)))
    gv = [(int(p), float(pv[i]), "syn%d" % p, float(beta[i]), float(se), "A", "G")
          for i, p in enumerate(positions)]
    # 跑精细定位 (W=0.15)
    res = finemap_locus(gv, dos, info, 0.15)
    df = res["detail"]
    # 找 causal 在 df 中的 pp 排名
    cidx = int(np.where(df["pos"].values == causal_pos)[0][0])
    pp_causal = float(df.iloc[cidx]["pp"])
    rank = int((df["pp"].values > pp_causal).sum()) + 1
    in95 = bool(df.iloc[cidx]["in_cs95"])
    log("[validate] causal pos=%d  PIP=%.4f  rank=%d/%d  in_CS95=%s  n_signals=%d"
        % (causal_pos, pp_causal, rank, len(df), in95, res["n_signals"]))
    # null 对照: 全 z=噪声
    z0 = np.random.normal(0, 1, len(positions))
    beta0 = z0 * se
    pv0 = np.maximum(1e-300, 2 * (1 - _norm.cdf(np.abs(z0))))
    gv0 = [(int(p), float(pv0[i]), "syn%d" % p, float(beta0[i]), float(se), "A", "G")
           for i, p in enumerate(positions)]
    res0 = finemap_locus(gv0, dos, info, 0.15)
    n_sig0 = res0["n_signals"] if res0 else 0
    cs95_0 = res0["cs95"] if res0 else len(gv0)
    log("[validate NULL] n_signals=%d  cs95_size=%d (expect 0 signals / empty CS)" % (n_sig0, cs95_0))
    ok = (in95 and rank <= 3 and n_sig0 == 0)
    log("[validate] POSITIVE-CONTROL %s (causal recovered in CS95 rank<=3; NULL n_signals=%d==0)"
        % ("PASS" if ok else "FAIL", n_sig0))
    return ok

# ----------------------------------------------------------------------------
def locus_plot(gene, res, savepath):
    df = res["detail"]
    pos = df["pos"].values.astype("float64")
    nl = -np.log10(np.maximum(df["p"].values, 1e-300))
    fig, ax = plt.subplots(figsize=(7.2, 3.0))
    incs = df["in_cs95"].values
    ax.scatter(pos[~incs], nl[~incs], s=9, c="#9ecae1", alpha=0.85, label="locus variants")
    ax.scatter(pos[incs], nl[incs], s=14, c="#fb6a4a", alpha=0.95, label="95% credible set")
    ax.axhline(-np.log10(SIG_P), ls="--", c="#888", lw=0.8)
    # lead
    li = int(np.argmax(nl))
    ax.annotate("lead %s\np=%.1e" % (df.iloc[li]["vid"], df.iloc[li]["p"]),
                (pos[li], nl[li]), fontsize=7, xytext=(4, -2), textcoords="offset points")
    ax.set_xlabel("Chromosomal position (GRCh37)")
    ax.set_ylabel("-log10(p)")
    ax.set_title("%s  |  n_ld=%d, indep_signals=%d, CS95=%d, CS99=%d"
                % (gene, res["n_in_ld"], res["n_signals"], res["cs95"], res["cs99"]),
                fontsize=9)
    ax.legend(fontsize=6, loc="upper right")
    fig.tight_layout(); fig.savefig(savepath, dpi=130); plt.close(fig)

# ----------------------------------------------------------------------------
def main():
    tgt = load_targets()
    log("[targets] dual-evidence genes on chr%s: %d" % (TARGET_CHR, len(tgt)))
    # 1) 阳性对照验证 (先用 chr20 真实 LD)
    ok = validate(20)
    if not ok:
        log("[FATAL] positive control FAILED -> abort real run (pipeline bug)"); sys.exit(1)
    # 2) 收集 GWAS 汇总统计中的靶位点变异
    collected = stream_sumstats(tgt)
    # 3) 逐染色体扫 1000G VCF 取基因型
    by_chr_targets = {}
    for _, r in tgt.iterrows():
        by_chr_targets.setdefault(int(r["chr"]), []).append(r["gene"])
    # 预先按染色体归并需要的位置集合
    vcf_by_chr = {}
    for chrom in by_chr_targets:
        allpos = set()
        for g in by_chr_targets[chrom]:
            for (pos, p, vid, beta, se, ea, oa) in collected[g]:
                allpos.add(pos)
        dos, info = stream_vcf(chrom, allpos)
        vcf_by_chr[chrom] = (dos, info)
    # 4) 逐基因精细定位
    summary = []
    variant_rows = []
    for _, r in tgt.iterrows():
        g = r["gene"]; chrom = int(r["chr"])
        dos, info = vcf_by_chr[chrom]
        gv = collected[g]
        if not gv:
            log("[%s] no GWAS variants in locus -> skip" % g); continue
        rec = {}
        for W in WS:
            res = finemap_locus(gv, dos, info, W)
            if res is None:
                log("[%s] no analysable variants (beta/se missing) -> skip" % g); break
            key = "cs95_w%s" % str(W).replace(".", "")
            rec[key] = res["cs95"]
            rec["cs99_w%s" % str(W).replace(".", "")] = res["cs99"]
            if W == WS[0]:
                rec.update(dict(n_var=res["n_var"], n_in_ld=res["n_in_ld"],
                                n_signals=res["n_signals"], lead_variant=res["lead_variant"],
                                lead_p=res["lead_p"], lead_beta=res["lead_beta"]))
                det = res["detail"].copy(); det["gene"] = g; det["chr"] = chrom
                variant_rows.append(det)
                # 保存该基因 95% CS 变异列表
                cs95v = det[det["in_cs95"]]["vid"].tolist()
                rec["cs95_variants"] = ";".join(cs95v)
                # 图
                locus_plot(g, res, os.path.join(OUT, "Fig6c_finemap_chr1_%s.png" % g))
        if rec:
            rec["gene"] = g; rec["chr"] = chrom
            summary.append(rec)
    summ = pd.DataFrame(summary)
    # 主列顺序
    cols = ["gene","chr","lead_variant","lead_p","n_var","n_in_ld","n_signals",
            "cs95_w015","cs99_w015","cs95_w004","cs99_w004","cs95_variants"]
    cols = [c for c in cols if c in summ.columns] + [c for c in summ.columns if c not in cols]
    summ = summ[cols].sort_values("lead_p")
    summ.to_csv(os.path.join(OUT, "finemap_ld_chr1_results.csv"), index=False)
    if variant_rows:
        pd.concat(variant_rows, ignore_index=True).to_csv(
            os.path.join(OUT, "finemap_ld_chr1_variants.csv"), index=False)
    else:
        log("[warn] no variant-level results produced (check target/LD overlap)")
    log("[done] wrote finemap_ld_chr1_results.csv (%d genes) + finemap_ld_chr1_variants.csv" % len(summ))
    # 5) 三旗舰 LocusZoom 拼图 (chr1: 动态取 lead_p 最小 3 基因)
    flagship = summ.sort_values("lead_p").head(3)["gene"].tolist() if len(summ) else []
    if len(flagship) >= 1:
        figs = [os.path.join(OUT, "Fig6c_finemap_%s.png" % g) for g in flagship]
        # 用 matplotlib 直接拼 (简单: 各自已存, 这里生成汇总 PNG 由存在的图拼合)
        import matplotlib.image as mpimg
        imgs = [mpimg.imread(p) for p in figs if os.path.exists(p)]
        if imgs:
            nrow = len(imgs); 
            fig, axes = plt.subplots(nrow, 1, figsize=(7.4, 3.0*nrow))
            axes = np.atleast_1d(axes)
            for ax, im, g in zip(axes, imgs, flagship):
                ax.imshow(im); ax.axis("off"); ax.set_title(g, fontsize=9, loc="left")
            fig.tight_layout(); fig.savefig(os.path.join(OUT, "Fig6c_finemap_ld_chr1.png"), dpi=130); plt.close(fig)
            log("[plot] wrote Fig6c_finemap_ld_chr1.png (%d panels)" % len(imgs))
    log("[ALL DONE] total %.1f min" % ((time.time()-t0)/60))

if __name__ == "__main__":
    main()
