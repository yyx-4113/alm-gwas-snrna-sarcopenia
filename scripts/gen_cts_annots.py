#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""自实现 S-LDSC 细胞类型注释生成（替代 make_annot.py，规避 pybedtools/bedtools 系统依赖）。

对每类细胞类型 × 每条染色体：
  读 1000G EUR bim（GRCh37）→ 每 SNP 一行
  读细胞类型 BED（基因 ±100kb）→ SNP 落在任一区间标 1，否则 0
  输出 annot.gz：CHR  BP  SNP  CM  BASE  {celltype}
BASE 恒为 1（截距）。与 make_annot.py 输出格式完全一致，可直接喂 ldsc.py --l2。

输入:
  sldsc_data/1000G_EUR_Phase3_plink/1000G.EUR.QC.{chr}.bim
  integration_results/sldsc_annot_bed/{ct}.bed
输出:
  sldsc_data/cts_annots/{ct}.{chr}.annot.gz  (88 个)
"""
import os, gzip, time

HERE = os.path.dirname(os.path.abspath(__file__))
PLINK = os.path.join(HERE, "sldsc_data", "1000G_EUR_Phase3_plink")
BEDD  = os.path.join(HERE, "integration_results", "sldsc_annot_bed")
OUTD  = os.path.join(HERE, "sldsc_data", "cts_annots")
os.makedirs(OUTD, exist_ok=True)

CELLTYPES = ["Adipocyte", "Endothelial", "FAP", "Fibroblast", "Macrophage",
             "MuSC", "SMC_Pericyte", "Schwann", "Tenocyte"]

def load_bed(path):
    """返回 {chr(无chr前缀): [(start, end), ...]}"""
    iv = {}
    with open(path) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            c = p[0].replace("chr", "")  # GRCh37 BED 常带 chr 前缀，bim 为纯数字
            iv.setdefault(c, []).append((int(p[1]), int(p[2])))
    return iv

def in_any(ivs, pos):
    for s, e in ivs:
        if s <= pos <= e:
            return True
    return False

def main():
    import sys
    chrs = [int(a) for a in sys.argv[1:] if a.isdigit()] or list(range(1, 23))
    t0 = time.time()
    for ct in CELLTYPES:
        bed_file = os.path.join(BEDD, ct + ".bed")
        if not os.path.exists(bed_file):
            print("SKIP 缺失 BED:", bed_file, flush=True)
            continue
        ivs = load_bed(bed_file)
        n_bed = sum(len(v) for v in ivs.values())
        for chrom in chrs:
            bim = os.path.join(PLINK, "1000G.EUR.QC.%d.bim" % chrom)
            out = os.path.join(OUTD, "%s.%d.annot.gz" % (ct, chrom))
            if os.path.exists(out):
                continue  # 断点续跑
            n_snp = n_annot = 0
            with open(bim) as f, gzip.open(out, "wt") as g:
                g.write("CHR\tBP\tSNP\tCM\tBASE\t%s\n" % ct)
                for line in f:
                    p = line.rstrip("\n").split("\t")
                    # bim: chr snp cm bp alt ref (0/3/4 为 LDSC 用的 1/2/3/4 列)
                    chrom_bim, snp, cm, bp = p[0], p[1], p[2], p[3]
                    n_snp += 1
                    v = 1 if in_any(ivs.get(chrom_bim, []), int(bp)) else 0
                    n_annot += v
                    g.write("%s\t%s\t%s\t%s\t1\t%d\n" % (chrom_bim, bp, snp, cm, v))
            print("  %s chr%d: %d SNPs, %d annotated (%.2f%%)  %.0fs"
                  % (ct, chrom, n_snp, n_annot, 100.0 * n_annot / n_snp, time.time() - t0), flush=True)
    print("[done] 88 annot.gz in %.0fs" % (time.time() - t0), flush=True)

if __name__ == "__main__":
    main()
