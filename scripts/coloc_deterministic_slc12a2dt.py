# -*- coding: utf-8 -*-
"""确定性 coloc：eQTL Catalogue 全量 per-variant beta/se × ALM GWAS，SLC12A2-DT（lncRNA 新候选，无 Stage 5d 对照）"""
import numpy as np, pandas as pd

def wabf(beta, se, W):
    """Wakefield Approximate Bayes Factor (single SNP)"""
    v = se ** 2
    z = beta / np.sqrt(v)
    return 0.5 * (np.log(v / (v + W)) + (z ** 2) * (W / (v + W)))

def logsumexp(x):
    """数值稳定 log(sum(exp(x)))"""
    m = x.max()
    return m + np.log(np.exp(x - m).sum())

def coloc_abf(d1, d2, sd, p1=1e-4, p2=1e-4, p12=1e-5):
    """d1/d2: DataFrame with beta,se (方向已对齐)。返回 PP.H0-H4
    (Giambartolomei 2014 / Wallace 2013, 与 stage5d_coloc.py 同口径:
     区域级假设的 BF 必须用 logsumexp, 严禁逐 SNP 直接求和)"""
    W = sd ** 2
    l1 = wabf(d1.iloc[:, 0].values, d1.iloc[:, 1].values, W)
    l2 = wabf(d2.iloc[:, 0].values, d2.iloc[:, 1].values, W)
    p0 = 1 - p1 - p2 - p12
    p3 = 1 - p0 - p1 - p2 - p12  # = 0（官方先验组合）
    # 区域级证据（logsumexp）:
    L1 = logsumexp(l1)          # 性状1 有任一 SNP 为因果
    L2 = logsumexp(l2)          # 性状2 有任一 SNP 为因果
    L4 = logsumexp(l1 + l2)     # 同一 SNP 同时为两性状因果
    # H3: 两性状各自独立因果 = 独立模型证据 减去 共享模型证据 (Wallace 2013 logdiff)
    L12 = L1 + L2               # 独立模型
    L3 = L12 + np.log1p(-np.exp(min(L4 - L12, 0.0))) if L4 < L12 else -np.inf
    # logdiff(L12, L4): 当 L4>L12 时 H3 证据为 -inf（共享更可能）
    if L4 >= L12:
        L3 = -np.inf
    lv = np.array([
        np.log(p0),
        np.log(p1) + L1,
        np.log(p2) + L2,
        np.log(p1) + np.log(p2) + L3,
        np.log(p12) + L4,
    ])
    m = lv.max()
    pp = np.exp(lv - m) / np.exp(lv - m).sum()
    return pp  # [PP.H0, PP.H1, PP.H2, PP.H3, PP.H4]

def align_alleles(g, e):
    """方向对齐：返回 GWAS beta 调整系数（+1 同向 / -1 翻转）"""
    s = []
    for _, r in g.iterrows():
        ga = r['effect'].upper(); go = r['other'].upper()
        ea = r['alt'].upper(); er = r['ref'].upper()
        if ga == ea:
            s.append(1.0)
        elif ga == er and go == ea:
            s.append(-1.0)
        elif (ga == 'A' and ea == 'T' and er == 'A') or (ga == 'T' and ea == 'A' and er == 'T'):
            s.append(1.0)  # 链互补模糊，保守按同向
        else:
            s.append(np.nan)  # 无法对齐
    return np.array(s)

# ---- 读入 ----
e = pd.read_csv('eqtl_catalogue/slc12a2dt_eqtl.tsv', sep='\t')
g = pd.read_csv('eqtl_catalogue/slc12a2dt_gwas.tsv', sep='\t')
print('[IN] eQTL %d 变异 | GWAS chr5 窗口 %d 变异' % (len(e), len(g)), flush=True)

# rsID join（唯一 key，跨构建纪律）
m = g.merge(e, on='rsid', suffixes=('_g', '_e'))
print('[JOIN] rsID 交集: %d' % len(m), flush=True)

# 方向对齐
sign = align_alleles(m, m)
m['sign'] = sign
bad = m['sign'].isna()
print('[ALLELE] 方向一致/翻转/无法对齐: %d/%d/%d' % ((sign == 1).sum(), (sign == -1).sum(), bad.sum()), flush=True)
m = m[~bad].copy()
m['beta_g'] = m['beta_g'] * m['sign']

# 双侧 MAF 过滤（可选保守）：仅用 maf 合理 SNP（0.01 < maf < 0.99）
m = m[(m['maf'] > 0.01) & (m['maf'] < 0.99)].copy()
print('[FILTER] MAF 0.01-0.99 后: %d' % len(m), flush=True)

# ---- 双先验 coloc ----
for sd in (0.15, 0.05):
    pp = coloc_abf(m[['beta_g','se_g']], m[['beta_e','se_e']], sd)
    print('sd=%.2f  PP.H0=%.4f H1=%.4f H2=%.4f H3=%.4f H4=%.4f' % (sd, *pp), flush=True)

# ---- 与 Stage 5d SLC12A2 反向对比（同一窗口，新候选验证）----
print('\n=== 新候选验证 vs SLC12A2 勘误结论 ===', flush=True)
print('Stage 5d SLC12A2 (lead-only): ppH4_sd0.15=0.7275（已勘误为 0.029）', flush=True)
print('SLC12A2-DT 期望: 若 PP.H4≥0.5 则支持其为真实共定位对象', flush=True)
# 汇总结果落盘
pp15 = coloc_abf(m[['beta_g','se_g']], m[['beta_e','se_e']], 0.15)
pp05 = coloc_abf(m[['beta_g','se_g']], m[['beta_e','se_e']], 0.05)
out = {
    'gene': 'SLC12A2-DT', 'n_eqtl': len(e), 'n_gwas_window': len(g), 'n_join': len(m),
    'ppH4_sd0.15': round(float(pp15[4]), 6), 'ppH3_sd0.15': round(float(pp15[3]), 6),
    'ppH4_sd0.05': round(float(pp05[4]), 6), 'ppH3_sd0.05': round(float(pp05[3]), 6),
    'stage5d_slc12a2_ppH4_sd0.15': 0.727543,
    'note': '新候选验证; SLC12A2-DT 为 SLC12A2 相邻反义 lncRNA',
}
import json
with open('integration_results/coloc_deterministic_slc12a2dt.json', 'w') as f:
    json.dump(out, f, ensure_ascii=False, indent=2)
print('[SAVED] integration_results/coloc_deterministic_slc12a2dt.json', flush=True)
