#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""S-LDSC munge_sumstats 本地实现（沙箱内可交付部分 2/3）。

将 ALM GWAS 汇总统计（GCST90000025_GRCh37.tsv）转换为 LDSC 标准输入格式
（.sumstats.gz: CHR SNP BP A1 A2 Z N P），与 ldsc munge_sumstats.py 核心逻辑一致：
  - 仅保留 rsID 变异；去重；删除缺失 beta/se；
  - 移除 MHC 区域 (chr6:25-35 Mb, hg19) —— LDSC 标准；
  - Z = beta / se；N = 450243 (GWAS 总样本量, 与 Stage 5c/5d 一致)。
后续 --l2 / --h2-cts 需全基因组 LD scores（1000G/UKBB 面板），沙箱内不可达 -> sandbox-out。

输出: integration_results/ALM.munge.sumstats.gz
"""
import gzip, os, time

HERE = os.path.dirname(os.path.abspath(__file__))
SSF  = os.path.join(HERE, "GCST90000025_GRCh37.tsv")
OUTP = os.path.join(HERE, "integration_results", "ALM.munge.sumstats.gz")
N_EFF = 450243

t0 = time.time()
n_total = n_rs = n_dup = n_mhc = n_bad = n_out = 0
seen = set()
with open(SSF, "r") as f, gzip.open(OUTP, "wt") as g:
    g.write("CHR\tSNP\tBP\tA1\tA2\tZ\tN\tP\n")
    header = f.readline().rstrip("\n").split("\t")
    ci = {c: i for i, c in enumerate(header)}
    c_chr, c_bp, c_ea, c_oa = (ci["chromosome"], ci["base_pair_location"],
                               ci["effect_allele"], ci["other_allele"])
    c_beta, c_se, c_p = ci["beta"], ci["standard_error"], ci["p_value"]
    for line in f:
        n_total += 1
        p = line.rstrip("\n").split("\t")
        if len(p) <= max(c_bp, c_ea, c_beta, c_se, c_p):
            n_bad += 1; continue
        vid = p[0]
        if not vid.startswith("rs"):
            n_bad += 1; continue
        n_rs += 1
        if vid in seen:
            n_dup += 1; continue
        seen.add(vid)
        chrom, bp = p[c_chr], p[c_bp]
        try:
            bp_i = int(bp)
            if chrom == "6" and 25_000_000 <= bp_i <= 35_000_000:
                n_mhc += 1; continue
            beta, se, pv = float(p[c_beta]), float(p[c_se]), float(p[c_p])
        except ValueError:
            n_bad += 1; continue
        if not (beta == beta and se == se and se > 0):
            n_bad += 1; continue
        z = beta / se
        g.write("%s\trs%s\t%s\t%s\t%s\t%.6g\t%d\t%.6g\n" % (chrom, vid[2:], bp_i,
                p[c_ea], p[c_oa], z, N_EFF, pv))
        n_out += 1
        if n_total % 3_000_000 == 0:
            print("  %d SNPs processed (%.1f min)" % (n_total, (time.time() - t0) / 60), flush=True)
print("total=%d rs=%d dup=%d mhc=%d bad=%d OUT=%d  (%.1f min)"
      % (n_total, n_rs, n_dup, n_mhc, n_bad, n_out, (time.time() - t0) / 60))
print("wrote:", OUTP)
