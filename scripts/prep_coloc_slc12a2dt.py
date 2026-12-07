# -*- coding: utf-8 -*-
"""确定性 coloc 数据准备：从 eQTL Catalogue 全量与 GWAS 原始数据流式提取 SLC12A2-DT 两侧输入"""
import gzip, collections, time

E_GZ = 'eqtl_catalogue/QTD000281.all.tsv.gz'
G_TAB = 'GCST90000025_GRCh37.tsv'
GENE = 'ENSG00000245937'         # SLC12A2-DT (SLC12A2 相邻反义 lncRNA, 新候选)
# SLC12A2-DT hg38: chr5:127,939,152-128,083,974, 与 SLC12A2 重叠; 复用 SLC12A2 hg19 窗口 ±1Mb 完全覆盖
SLC_HG19 = (127419458, 127525380) # 复用 SLC12A2 hg19 窗口
WINDOW = 1_000_000
CHR5_LO = SLC_HG19[0] - WINDOW
CHR5_HI = SLC_HG19[1] + WINDOW

t0 = time.time()

# ---------- 1) eQTL 侧：按 gene_id 全量提取 ----------
out_e = 'eqtl_catalogue/slc12a2dt_eqtl.tsv'
n = 0
with gzip.open(E_GZ, 'rt') as f, open(out_e, 'w') as w:
    header = f.readline().rstrip('\n').split('\t')
    gi = header.index('gene_id'); ri = header.index('rsid')
    bi = header.index('beta'); si = header.index('se')
    mi = header.index('maf'); pi = header.index('position'); ci = header.index('chromosome')
    rf = header.index('ref'); al = header.index('alt')
    w.write('rsid\tpos38\tref\talt\tbeta\tse\tmaf\n')
    for line in f:
        p = line.rstrip('\n').split('\t')
        if p[gi] == GENE:
            rs = p[ri]
            if rs in ('', 'NA', '.'): continue
            n += 1
            w.write('%s\t%s\t%s\t%s\t%s\t%s\t%s\n' % (rs, p[pi], p[rf], p[al], p[bi], p[si], p[mi]))
print('[eQTL] SLC12A2-DT variants with rsID:', n, '->', out_e, '%.0fs' % (time.time()-t0), flush=True)

# ---------- 2) GWAS 侧：chr5 窗口提取 ----------
out_g = 'eqtl_catalogue/slc12a2dt_gwas.tsv'
m = 0
with open(G_TAB) as f, open(out_g, 'w') as w:
    header = f.readline().rstrip('\n').split('\t')
    vi = header.index('variant_id'); ci = header.index('chromosome')
    bi2 = header.index('base_pair_location'); ea = header.index('effect_allele')
    oa = header.index('other_allele'); eaf = header.index('effect_allele_frequency')
    b = header.index('beta'); s = header.index('standard_error')
    w.write('rsid\tpos37\teffect\tother\teaf\tbeta\tse\n')
    for line in f:
        p = line.rstrip('\n').split('\t')
        if p[ci] == '5' and CHR5_LO <= int(p[bi2]) <= CHR5_HI:
            m += 1
            w.write('%s\t%s\t%s\t%s\t%s\t%s\t%s\n' % (p[vi], p[bi2], p[ea], p[oa], p[eaf], p[b], p[s]))
print('[GWAS] chr5 window variants:', m, '->', out_g, '%.0fs' % (time.time()-t0), flush=True)

# ---------- 3) rsID join 统计 ----------
rs_e = set()
with open(out_e) as f:
    f.readline()
    for line in f: rs_e.add(line.split('\t')[0])
rs_g = set()
with open(out_g) as f:
    f.readline()
    for line in f: rs_g.add(line.split('\t')[0])
ov = rs_e & rs_g
print('[JOIN] eQTL %d | GWAS %d | overlap %d' % (len(rs_e), len(rs_g), len(ov)), flush=True)
