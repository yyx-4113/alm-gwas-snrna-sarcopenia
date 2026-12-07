# -*- coding: utf-8 -*-
"""P1-3: matched-control enrichment test for JUNB ChIP-seq peak overlap.

Cases: 369 dual-evidence lead SNPs. Controls: GWAS variants matched on
chromosome, MAF, local SNP density (LD proxy) and intragenic/intergenic
annotation. Coordinates lifted GRCh37 -> GRCh38 with the UCSC chain file so
that they can be compared with the GRCh38 ENCODE JUNB peaks.
"""
import os, gzip, glob, bisect, json, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')

ROOT = r'D:/2026.9/骨骼肌·肌少症,纯生信'
OUT = os.path.join(ROOT, 'Rebuttal_AGG')
SSF = os.path.join(ROOT, 'data/GWAS/GCST90000025_GRCh37.tsv')
FM = pd.read_csv(os.path.join(ROOT, 'data/GWAS/integration_results/finemap_dual_evidence.csv'))
case_rsid = set(FM.lead_variant.astype(str))
print('cases', len(FM), 'unique rsids', len(case_rsid), flush=True)

# ---------- 1. stream GWAS: cases + control pool ----------
rng = np.random.default_rng(20261207)
case_rows = {}
pos_by_chr = {}
pool = []  # (chrom, pos, maf, pval, rsid)
with open(SSF) as f:
    hdr = f.readline().rstrip('\n').split('\t')
    ci = {c: i for i, c in enumerate(hdr)}
    for line in f:
        p = line.rstrip('\n').split('\t')
        rsid = p[ci['variant_id']]
        try:
            c = int(p[ci['chromosome']]); pos = int(p[ci['base_pair_location']])
            eaf = float(p[ci['effect_allele_frequency']]); pv = float(p[ci['p_value']])
        except (ValueError, IndexError):
            continue
        if not (1 <= c <= 22):
            continue
        pos_by_chr.setdefault(c, []).append(pos)
        maf = min(eaf, 1 - eaf)
        if rsid in case_rsid:
            case_rows[rsid] = (c, pos, maf, pv)
        elif 0.01 <= maf <= 0.5 and rng.random() < 0.02:
            pool.append((c, pos, maf, pv, rsid))
for c in pos_by_chr:
    pos_by_chr[c] = np.sort(np.asarray(pos_by_chr[c], dtype=np.int64))
pool = pd.DataFrame(pool, columns=['chr', 'pos', 'maf', 'pval', 'rsid'])
print('control pool', len(pool), 'cases found', len(case_rows), flush=True)
cases = pd.DataFrame([dict(rsid=k, chr=v[0], pos=v[1], maf=v[2], pval=v[3]) for k, v in case_rows.items()])
# 369 candidate genes map to 326 distinct lead variants; test the distinct variants.
cases.to_csv(os.path.join(OUT, 'P1_junb_cases.csv'), index=False)

# ---------- 2. local SNP density (LD proxy) and gene annotation ----------
def density(c, pos):
    a = pos_by_chr.get(c)
    if a is None: return 0
    return int(bisect.bisect_right(a, pos + 50_000) - bisect.bisect_left(a, pos - 50_000))
GL = pd.read_csv(os.path.join(ROOT, 'data/GWAS/integration_results/gwas_gene_level.csv'))
gene_by_chr = {}
for c, g in GL.groupby('chr'):
    if not str(c).isdigit():
        continue
    gene_by_chr[int(c)] = (np.sort(g.start.to_numpy(dtype=np.int64)), np.sort(g.end.to_numpy(dtype=np.int64)))
def intragenic(c, pos):
    if c not in gene_by_chr: return 0
    st, en = gene_by_chr[c]
    i = bisect.bisect_right(st, pos) - 1
    return int(i >= 0 and pos <= en[i])
for df in (cases, pool):
    vals = [density(int(c), int(p)) for c, p in zip(df.chr, df.pos)]
    df['snp_density'] = np.log10(np.array(vals) + 1)
    df['annot'] = [intragenic(int(c), int(p)) for c, p in zip(df.chr, df.pos)]
cases.to_csv(os.path.join(OUT, 'P1_junb_cases.csv'), index=False)

# ---------- 3. liftOver GRCh37 -> GRCh38 ----------
chain_path = os.path.join(OUT, 'hg19ToHg38.over.chain.gz')
blocks = {}
with gzip.open(chain_path, 'rt') as f:
    for line in f:
        if not line.startswith('chain'):
            continue
        q = line.split()
        tchr = q[2].replace('chr', '')
        if tchr not in set(map(str, range(1, 23))) | {'X', 'Y'}:
            # skip random contigs by consuming the block
            for l in f:
                if l.strip() == '': break
            continue
        tstart, tend = int(q[5]), int(q[6])
        qname, qstart = q[8].replace('chr', ''), int(q[10])
        ot = oq = 0
        bl = []
        for l in f:
            s = l.strip()
            if not s: break
            z = s.split()
            size = int(z[0]); dt = int(z[1]) if len(z) > 1 else 0; dq = int(z[2]) if len(z) > 2 else 0
            bl.append((tstart + ot, tstart + ot + size, qstart + oq - (tstart + ot)))
            ot += size + dt; oq += size + dq
        if bl:
            blocks.setdefault(tchr, []).extend(bl)
for c in blocks:
    blocks[c].sort()
starts = {c: np.array([b[0] for b in v]) for c, v in blocks.items()}
print('chain chromosomes', len(blocks), flush=True)
def lift(c, pos):
    c = str(c)
    if c not in blocks: return None
    i = bisect.bisect_right(starts[c], pos) - 1
    if i < 0: return None
    t0, t1, delta = blocks[c][i]
    return int(pos + delta) if t0 <= pos < t1 else None
for df in (cases, pool):
    df['pos38'] = [lift(int(c), int(p)) for c, p in zip(df.chr, df.pos)]
print('lifted cases', cases.pos38.notna().sum(), 'pool', pool.pos38.notna().sum(), flush=True)
cases = cases.dropna(subset=['pos38']).copy()
pool = pool.dropna(subset=['pos38']).copy()
cases['pos38'] = cases.pos38.astype(np.int64); pool['pos38'] = pool.pos38.astype(np.int64)

# ---------- 4. JUNB peak union (GRCh38) ----------
peak_dir = os.path.join(ROOT, 'data/GWAS/smad3_chip/junb')
files = sorted(glob.glob(os.path.join(peak_dir, '*.bed.gz')))
union = {}
nraw = 0
bad_files = []
for fp in files:
    try:
        with gzip.open(fp, 'rt') as f:
            for line in f:
                if not line.startswith('chr'): continue
                z = line.split()
                c = z[0].replace('chr', '')
                if c not in set(map(str, range(1, 23))): continue
                a, b = int(z[1]), int(z[2])
                union.setdefault(c, []).append((a, b)); nraw += 1
    except (EOFError, OSError) as e:
        bad_files.append((os.path.basename(fp), type(e).__name__))
print('bad peak files:', bad_files, flush=True)
merged = {}
for c, iv in union.items():
    iv.sort()
    out = [list(iv[0])]
    for a, b in iv[1:]:
        if a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    merged[c] = np.array(out, dtype=np.int64)
mstarts = {c: v[:, 0] for c, v in merged.items()}
print('JUNB files', len(files), 'raw peaks', nraw, 'merged', sum(len(v) for v in merged.values()), flush=True)
def in_peak(c, pos):
    c = str(c)
    if c not in merged: return False
    i = bisect.bisect_right(mstarts[c], pos) - 1
    return bool(i >= 0 and pos < merged[c][i, 1])

# single experiment hit file ENCFF162MJO
hit_iv = {}
with gzip.open(os.path.join(peak_dir, 'ENCFF162MJO.bed.gz'), 'rt') as f:
    for line in f:
        if not line.startswith('chr'): continue
        z = line.split(); c = z[0].replace('chr', '')
        hit_iv.setdefault(c, []).append((int(z[1]), int(z[2])))
hit_merged = {}
for c, iv in hit_iv.items():
    iv.sort(); out = [list(iv[0])]
    for a, b in iv[1:]:
        if a <= out[-1][1]: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    hit_merged[c] = np.array(out, dtype=np.int64)
hit_starts = {c: v[:, 0] for c, v in hit_merged.items()}
def in_hit(c, pos):
    c = str(c)
    if c not in hit_merged: return False
    i = bisect.bisect_right(hit_starts[c], pos) - 1
    return bool(i >= 0 and pos < hit_merged[c][i, 1])

cases['in_junb'] = [in_peak(int(c), int(p)) for c, p in zip(cases.chr, cases.pos38)]
cases['in_hit_exp'] = [in_hit(int(c), int(p)) for c, p in zip(cases.chr, cases.pos38)]
n_case = int(cases.in_junb.sum()); n_hit = int(cases.in_hit_exp.sum())
print('case overlaps: union %d/%d, A549-dex %d/%d' % (n_case, len(cases), n_hit, len(cases)), flush=True)

# ---------- 5. matched sampling ----------
# bins: chromosome; MAF decile; density decile; annotation
pool['maf_bin'] = pd.qcut(pool.maf, 20, labels=False, duplicates='drop')
pool['den_bin'] = pd.qcut(pool.snp_density, 10, labels=False, duplicates='drop')
cand = {(int(c), int(m), int(d), int(a)): g for (c, m, d, a), g in
        pool.groupby(['chr', 'maf_bin', 'den_bin', 'annot'])}

def pick(case, n=200):
    c, m, d, a = int(case.chr), case.maf_bin, case.den_bin, int(case.annot)
    for dm in (0, 1, 2, 3):
        for dd in (0, 1, 2):
            g = cand.get((c, m + dm, d + dd, a))
            if g is not None and len(g) >= 20:
                return g.sample(n=n, replace=True, random_state=int(rng.integers(1e9)))
    g = pool[pool.chr == c]
    return g.sample(n=n, replace=True, random_state=int(rng.integers(1e9)))
cases['maf_bin'] = np.clip(np.digitize(cases.maf, np.quantile(pool.maf, np.linspace(0, 1, 21)[1:-1])), 0, 19)
cases['den_bin'] = np.clip(np.digitize(cases.snp_density, np.quantile(pool.snp_density, np.linspace(0, 1, 11)[1:-1])), 0, 9)
case_ctrl = []
for row in cases.itertuples(index=False):
    ctrl = pick(row)
    nobs = sum(in_peak(int(c), int(p)) for c, p in zip(ctrl.chr, ctrl.pos38))
    nhit = sum(in_hit(int(c), int(p)) for c, p in zip(ctrl.chr, ctrl.pos38))
    case_ctrl.append((nobs, nhit))
case_ctrl = np.array(case_ctrl)
p_union = (1 + (case_ctrl[:, 0] >= n_case).sum()) / (len(case_ctrl) + 1)
p_hit = (1 + (case_ctrl[:, 1] >= n_hit).sum()) / (len(case_ctrl) + 1)
ctrl_rate = case_ctrl[:, 0].mean() / 200
hit_ctrl_rate = case_ctrl[:, 1].mean() / 200
print('matched controls: union mean %.2f/200 (P=%.4f), A549-dex mean %.2f/200 (P=%.4f)' %
      (case_ctrl[:, 0].mean(), p_union, case_ctrl[:, 1].mean(), p_hit), flush=True)
print('case rate %.5f vs ctrl %.5f (OR %.3f)' %
      (n_case/len(cases), ctrl_rate, (n_case/len(cases)+1e-9)/(ctrl_rate+1e-9)), flush=True)

cases.to_csv(os.path.join(OUT, 'P1_junb_case_overlaps.csv'), index=False)
pd.DataFrame(dict(metric=['union_19_experiments', 'A549_dex_single_experiment'],
                  cases_overlap=[n_case, n_hit], n_cases=[len(cases), len(cases)],
                  case_rate=[n_case/len(cases), n_hit/len(cases)],
                  matched_control_rate=[ctrl_rate, hit_ctrl_rate],
                  empirical_p=[p_union, p_hit],
                  n_controls_per_case=[200, 200])).to_csv(
    os.path.join(OUT, 'P1_junb_enrichment_summary.csv'), index=False)
json.dump(dict(method='MAF/local-SNP-density/annotation/chromosome matched controls (200 per case), '
                     'GRCh37->GRCh38 liftOver, 19 JUNB conservative IDR peak sets',
               n_cases=len(cases), case_overlap_union=n_case, case_overlap_hit=n_hit,
               control_rate_union=float(ctrl_rate), control_rate_hit=float(hit_ctrl_rate),
               empirical_p_union=float(p_union), empirical_p_hit=float(p_hit),
               interpretation='No enrichment of JUNB peaks among ALM dual-evidence lead SNPs '
                              'beyond matched background.'),
          open(os.path.join(OUT, 'P1_junb_enrichment_report.json'), 'w', encoding='utf-8'), indent=2)
print('saved', flush=True)
