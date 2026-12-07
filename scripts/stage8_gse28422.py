#!/usr/bin/env python3
"""Stage 8 - GSE28422 independent validation of the GSE167186 sarcopenia signature.

Cohort (Raue 2012, PMID 22302958; GPL570 HG-U133_Plus_2):
  28 subjects (16 Young ~24y + 12 Old ~84y), vastus lateralis, up to 4 biopsies each:
    T1 = untrained basal      (Pre, before 1st bout)
    T2 = 4 h after 1st bout   (acute, untrained)
    T3 = trained basal        (Pre, after 12 wk / 36 sessions progressive RT)
    T4 = 4 h after last bout  (acute, trained)
  110 arrays available.

IMPORTANT data-processing note (checked in !Sample_data_processing):
  the matrix is MAS 5.0, global-scaled to a trimmed mean target intensity of
  1500 -> LINEAR intensities (range ~0.1 to ~2e5), NOT log2. We log2(x+1)
  transform before any analysis. Skipping this step makes every gene-set test
  dominated by a handful of highly expressed genes.

Subject identity is NOT the number in the sample title (that is the array /
hybridisation ID, e.g. 81373). The real subject code lives in
!Sample_description, e.g. "EA08017_81373_AGEX_YM_T1_4_H133+.CEL"
  -> group YM (Young Male), timepoint T1, subject #4  => subject key "YM_4".

Three validation questions, each answered with BOTH a self-contained test
(sample / subject-level score) and a competitive test (gene set vs background,
including an expression-matched background) so that neither a global
normalisation drift nor a baseline-expression imbalance can manufacture the
result:

  V1  Does the GSE167186 sarcopenia signature separate Old from Young at the
      untrained basal state (T1)?  -> does aging recapitulate sarcopenia?
      + cross-platform / cross-cohort concordance of effect sizes
  V2  Does 12 wk of resistance training REVERSE that signature in the Old
      (paired T3 vs T1, n<=12)?  Young serves as a specificity control.
      + "% of the aging gap closed" by training
  V3  Individual senescence / atrophy markers, and the dual-evidence
      (DE gene AND ALM-GWAS signal) subset that ties back to pillar 1.

Signature (Stage 6, 72-sample bulk RNA-seq GSE167186):
  DE_Young_vs_Sarcopenia.csv FDR<0.05; log2FC>0 == UP in sarcopenia (verified
  against known_markers.csv: CDKN1A Young 1.69 -> Sarcopenia 3.28, log2FC +1.587)
  -> sarcUP n=729, sarcDN n=438.
"""
import os, re, gzip, json
import numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = HERE
ROOT = "D:/2026.9/骨骼肌·肌少症,纯生信"
SM_FILE = os.path.join(HERE, "GSE28422_series_matrix.txt.gz")
ANNOT_FILE = os.path.join(HERE, "GPL570.annot.gz")
DE_FILE = os.path.join(ROOT, "data/GSE167186/bulk_results/DE_Young_vs_Sarcopenia.csv")
GWAS_FILE = os.path.join(ROOT, "data/GWAS/integration_results/gwas_gene_level.csv")

RNG = np.random.default_rng(0)
pd.set_option("display.width", 220)


def hr(t):
    print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78)


# ============================================================ 1. expression
hr("1. Parse GSE28422 series matrix")
meta = {}          # tag -> list of rows (each row = list of 110 values)
probes, rows, header, in_table = [], [], None, False
with gzip.open(SM_FILE, "rt", encoding="utf-8", errors="replace") as f:
    for ln in f:
        if ln.startswith("!series_matrix_table_end"):
            in_table = False; continue
        if in_table:
            p = ln.rstrip("\n").split("\t")
            if len(p) < 2:
                continue
            probes.append(p[0].strip('"'))
            rows.append([np.nan if v.strip() in ("", "null", "NA") else float(v) for v in p[1:]])
            continue
        if ln.startswith('"ID_REF"') or ln.startswith("ID_REF"):
            header = [v.strip().strip('"') for v in ln.rstrip("\n").split("\t")]
            in_table = True; continue
        if ln.startswith("!Series_"):
            p = ln.rstrip("\n").split("\t", 1)
            if len(p) == 2:
                meta.setdefault(p[0], []).append(p[1].strip('"'))
        elif ln.startswith("!Sample_"):
            p = ln.rstrip("\n").split("\t")
            meta.setdefault(p[0], []).append([v.strip('"') for v in p[1:]])

samples = header[1:]
raw = pd.DataFrame(rows, index=probes, columns=samples, dtype=np.float32)
print("series      :", meta["!Series_geo_accession"][0], "|", meta["!Series_title"][0][:70])
print("platform    :", meta["!Series_platform_id"][0])
print("probe x samp:", raw.shape, " NaN frac:", round(float(raw.isna().to_numpy().mean()), 5))
print("processing  :", meta["!Sample_data_processing"][0][0][:110])
print("raw range   : %.2f - %.1f  -> LINEAR MAS5, applying log2(x+1)" % (np.nanmin(raw.values), np.nanmax(raw.values)))
expr = np.log2(raw.clip(lower=0) + 1.0)
print("log2 range  : %.2f - %.2f" % (np.nanmin(expr.values), np.nanmax(expr.values)))
med_before = expr.median(axis=0).copy()
print("per-array log2 median BEFORE quantile norm: %.3f - %.3f (spread %.3f)" % (
    med_before.min(), med_before.max(), med_before.max() - med_before.min()))

# MAS5 global scaling aligns the LINEAR trimmed mean to 1500, which does NOT
# align the log2 distributions: a residual array-level shift remains and, as
# diagnosed below, it is confounded with timepoint in the Old group. Quantile
# normalisation across all arrays removes it.
def qnorm(M):
    order = np.argsort(M, axis=0, kind="stable")
    ref = np.take_along_axis(M, order, axis=0).mean(axis=1)
    out = np.empty_like(M)
    for j in range(M.shape[1]):
        out[order[:, j], j] = ref
    return out

expr = pd.DataFrame(qnorm(expr.to_numpy(dtype=np.float32)),
                    index=expr.index, columns=expr.columns)
med_after = expr.median(axis=0)
print("per-array log2 median AFTER  quantile norm: %.3f - %.3f (spread %.5f)" % (
    med_after.min(), med_after.max(), med_after.max() - med_after.min()))

# ============================================================ 2. sample metadata
hr("2. Sample metadata (subject identity from !Sample_description)")
accs = meta["!Sample_geo_accession"][0]
titles = meta["!Sample_title"][0]
desc = meta["!Sample_description"][0]          # first description row (CHP filename)
chars = meta["!Sample_characteristics_ch1"]    # 5 rows: age, gender, train state, time point, tissue
ch_age = [v.split(":", 1)[-1].strip() for v in chars[0]]
ch_sex = [v.split(":", 1)[-1].strip() for v in chars[1]]
ch_train = [v.split(":", 1)[-1].strip() for v in chars[2]]
ch_tp = [v.split(":", 1)[-1].strip() for v in chars[3]]

dpat = re.compile(r"AGEX_([YO])([MF])_T([1-4])_(\d+)")
rec, bad = [], []
for i, a in enumerate(accs):
    m = dpat.search(desc[i])
    if not m:
        bad.append((a, desc[i])); continue
    ageL, sexL, tp, num = m.groups()
    grp = ageL + sexL
    rec.append(dict(geo=a, title=titles[i], desc=desc[i],
                    age="Young" if ageL == "Y" else "Old",
                    sex="Male" if sexL == "M" else "Female",
                    timepoint="T" + tp,
                    state="Pre" if tp in ("1", "3") else "Post",
                    trained="Untrained" if tp in ("1", "2") else "Trained",
                    subject=f"{grp}_{num}",
                    ch_age=ch_age[i], ch_sex=ch_sex[i], ch_train=ch_train[i], ch_tp=ch_tp[i]))
smeta = pd.DataFrame(rec)
if bad:
    print("!! could not parse description for %d arrays:" % len(bad), bad[:4])
# cross-check description-derived labels against the characteristics fields
mis_age = (smeta["age"] != smeta["ch_age"]).sum()
mis_sex = (smeta["age"].notna() & (smeta["sex"] != smeta["ch_sex"])).sum()
mis_tr = (smeta["trained"] != smeta["ch_train"]).sum()
print(f"cross-check vs !Sample_characteristics: age mismatches {mis_age}, "
      f"sex {mis_sex}, training-state {mis_tr}  (0 expected)")
print("arrays parsed:", len(smeta), "of", len(accs))
print(pd.crosstab([smeta["age"], smeta["sex"]], [smeta["timepoint"], smeta["state"]]))
nsub = smeta.groupby("age")["subject"].nunique()
print("distinct subjects:", dict(nsub), " (expected Young 16, Old 12)")
dup = smeta.groupby(["subject", "timepoint"]).size()
if (dup > 1).any():
    print("!! replicate arrays for same subject+timepoint:", dup[dup > 1].to_dict(),
          "-> averaged")
smeta.to_csv(os.path.join(OUT, "GSE28422_sample_metadata.csv"), index=False)

# --- why quantile normalisation was necessary: the residual MAS5 log2 shift is
#     confounded with timepoint in the Old group (would fake a training effect)
print("\n[QC] residual array-level log2 median shift, paired T3-T1 within subject:")
drift_qc = {}
_mb = smeta.assign(med_before=smeta["geo"].map(med_before), med_after=smeta["geo"].map(med_after))
for age in ["Old", "Young"]:
    s = _mb.query("age==@age")
    for lab, col in [("before QN", "med_before"), ("after  QN", "med_after")]:
        a = s.query("timepoint=='T1'").set_index("subject")[col]
        b = s.query("timepoint=='T3'").set_index("subject")[col]
        ix = sorted(set(a.index) & set(b.index))
        d = (b[ix] - a[ix]).astype(float)
        _, pv = stats.ttest_1samp(d, 0)
        print(f"     {age:5s} {lab}: n={len(ix)}  mean shift {d.mean():+.4f}  sd {d.std():.4f}  paired p={pv:.3e}")
        drift_qc[f"{age}_{lab.split()[0]}"] = dict(mean_shift=float(d.mean()), p=float(pv))
print("     -> the Old-specific pre-normalisation drift is why raw MAS5 log2 values"
      " must not be used directly for the paired training contrast")

expr = expr[smeta["geo"].tolist()]

# ============================================================ 3. probe -> gene
hr("3. GPL570 probe -> gene symbol (collapse by max mean expression)")
ann_rows, started = [], False
with gzip.open(ANNOT_FILE, "rt", encoding="utf-8", errors="replace") as f:
    for ln in f:
        if ln.startswith("!platform_table_begin"):
            started = True; continue
        if ln.startswith("!platform_table_end"):
            break
        if started:
            ann_rows.append(ln.rstrip("\n").split("\t"))
ann = pd.DataFrame(ann_rows[1:], columns=ann_rows[0])
sym_col = "Gene symbol" if "Gene symbol" in ann.columns else "Gene Symbol"
ann = ann[["ID", sym_col]].rename(columns={sym_col: "gene"})
ann["gene"] = ann["gene"].astype(str).str.strip()
multi = ann["gene"].str.contains("///", na=False)
empty = ann["gene"].isin(["", "nan", "---", "None"])
print(f"annot date {meta.get('!Annotation_date', ['?'])[0] if '!Annotation_date' in meta else 'Aug 2016'} | "
      f"probes {len(ann)} | empty symbol {int(empty.sum())} | cross-gene(///) {int(multi.sum())} -> dropped")
ann = ann[~multi & ~empty]
probe2gene = dict(zip(ann["ID"], ann["gene"]))

pm = pd.DataFrame({"probe": expr.index, "mean": expr.mean(axis=1).values})
pm["gene"] = pm["probe"].map(probe2gene)
pm = pm[pm["gene"].notna()]
print("probes with usable gene:", len(pm), " unique genes:", pm["gene"].nunique())
pm = pm.sort_values("mean", ascending=False).drop_duplicates("gene")
expr_g = expr.loc[pm["probe"].tolist()].copy()
expr_g.index = pm["gene"].tolist()
expr_g = expr_g.sort_index()

# average replicate arrays of the same subject+timepoint
key = smeta.set_index("geo").loc[expr_g.columns].apply(
    lambda r: f"{r['subject']}|{r['timepoint']}", axis=1)
if key.duplicated().any():
    expr_g = expr_g.T.groupby(key.values).mean().T
    sm2 = smeta.assign(key=smeta["subject"] + "|" + smeta["timepoint"]).drop_duplicates("key")
    smeta = sm2.set_index("key").loc[expr_g.columns].reset_index().rename(columns={"index": "key"})
    smeta["geo"] = smeta["key"]
    print("after averaging replicates:", expr_g.shape)
print("gene x sample matrix:", expr_g.shape)

mean_expr = expr_g.mean(axis=1)
Z = expr_g.sub(mean_expr, axis=0).div(expr_g.std(axis=1).replace(0, np.nan), axis=0).dropna(how="all")
expressed = mean_expr > mean_expr.median()
print("genes above median expression (sensitivity set):", int(expressed.sum()))

# ============================================================ 4. signature sets
hr("4. Sarcopenia signature from GSE167186 (Stage 6)")
de = pd.read_csv(DE_FILE)
de_i = de.set_index("gene")
sig = de[de["FDR"] < 0.05]
sarc_up_all = sig.loc[sig["log2FC"] > 0, "gene"].astype(str).tolist()
sarc_dn_all = sig.loc[sig["log2FC"] < 0, "gene"].astype(str).tolist()
print(f"GSE167186 Young vs Sarcopenia: tested {len(de)}, FDR<0.05 {len(sig)} "
      f"(UP in sarcopenia {len(sarc_up_all)}, DOWN {len(sarc_dn_all)})")
genes28 = set(expr_g.index)
UP = sorted(set(sarc_up_all) & genes28)
DN = sorted(set(sarc_dn_all) & genes28)
BG = sorted(genes28 - set(UP) - set(DN))
print(f"mapped onto GSE28422: UP {len(UP)}/{len(sarc_up_all)}  DN {len(DN)}/{len(sarc_dn_all)}  "
      f"background {len(BG)}")

gw = pd.read_csv(GWAS_FILE)
gw_p = dict(zip(gw["gene"].astype(str), gw["gwas_min_p"]))
dual = lambda gl, thr: sorted([g for g in gl if gw_p.get(g, 1.0) < thr])
DUAL = {5e-8: (dual(UP, 5e-8), dual(DN, 5e-8)), 1e-5: (dual(UP, 1e-5), dual(DN, 1e-5))}
for thr, (u, d) in DUAL.items():
    print(f"dual-evidence (DE & ALM-GWAS min-p<{thr:g}): UP {len(u)}  DN {len(d)}")

# expression-matched background (10 expression deciles, 10x the set size)
ebin = pd.qcut(mean_expr, 10, labels=False, duplicates="drop")
def matched_bg(gset, seed=0):
    rng = np.random.default_rng(seed)
    gs = set(gset); out = []
    for b in sorted(ebin.dropna().unique()):
        need = int(sum(1 for g in gset if ebin.get(g) == b))
        if need == 0:
            continue
        pool = [g for g in ebin.index[ebin == b] if g not in gs]
        if pool:
            out += list(rng.choice(pool, size=min(need * 10, len(pool)), replace=False))
    return out
MBG_UP, MBG_DN = matched_bg(UP, 1), matched_bg(DN, 2)
print(f"expression-matched background: for UP {len(MBG_UP)} genes, for DN {len(MBG_DN)} genes")


# ============================================================ helpers
def sig_score(zmat, cols, up, dn):
    """bidirectional signature score per array: mean z(UP) - mean z(DOWN)."""
    u = zmat.loc[[g for g in up if g in zmat.index], cols].mean(axis=0)
    d = zmat.loc[[g for g in dn if g in zmat.index], cols].mean(axis=0)
    return u - d

def cohen_d(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    s = np.sqrt(((len(a)-1)*a.var(ddof=1) + (len(b)-1)*b.var(ddof=1)) / (len(a)+len(b)-2))
    return (a.mean() - b.mean()) / s if s > 0 else np.nan

def competitive(delta, gset, bg, alt):
    a = delta.reindex([g for g in gset if g in delta.index]).dropna()
    b = delta.reindex([g for g in bg if g in delta.index]).dropna()
    if len(a) < 5 or len(b) < 5:
        return dict(n=len(a), med_set=np.nan, med_bg=np.nan, p=np.nan)
    _, p = stats.mannwhitneyu(a, b, alternative=alt)
    return dict(n=int(len(a)), med_set=float(a.median()), med_bg=float(b.median()), p=float(p))

def cols_of(tp, age):
    q = smeta.query("timepoint==@tp and age==@age")
    return q["geo"].tolist()

def paired_map(age):
    t1 = smeta.query("timepoint=='T1' and age==@age")
    t3 = smeta.query("timepoint=='T3' and age==@age")
    m1, m3 = dict(zip(t1["subject"], t1["geo"])), dict(zip(t3["subject"], t3["geo"]))
    return sorted(set(m1) & set(m3)), m1, m3


# ============================================================ 5. V1 aging
hr("V1. Does the sarcopenia signature separate Old from Young at untrained basal (T1)?")
old_t1, yng_t1 = cols_of("T1", "Old"), cols_of("T1", "Young")
print(f"T1 arrays: Old n={len(old_t1)}  Young n={len(yng_t1)}")
sc_old_t1, sc_yng_t1 = sig_score(Z, old_t1, UP, DN), sig_score(Z, yng_t1, UP, DN)
t1_t, t1_p = stats.ttest_ind(sc_old_t1, sc_yng_t1, equal_var=False)
_, t1_mwu = stats.mannwhitneyu(sc_old_t1, sc_yng_t1, alternative="greater")
d1 = cohen_d(sc_old_t1, sc_yng_t1)
print(f"[self-contained] score  Old {sc_old_t1.mean():+.3f}+-{sc_old_t1.std():.3f}   "
      f"Young {sc_yng_t1.mean():+.3f}+-{sc_yng_t1.std():.3f}")
print(f"                 Welch t={t1_t:.2f} p={t1_p:.3e} | Mann-Whitney(greater) p={t1_mwu:.3e} | Cohen d={d1:.2f}")

d_age = expr_g[old_t1].mean(axis=1) - expr_g[yng_t1].mean(axis=1)
c_up = competitive(d_age, UP, BG, "greater")
c_dn = competitive(d_age, DN, BG, "less")
cm_up = competitive(d_age, UP, MBG_UP, "greater")
cm_dn = competitive(d_age, DN, MBG_DN, "less")
print(f"[competitive]      sarcUP dlog2(Old-Young) med {c_up['med_set']:+.4f} vs bg {c_up['med_bg']:+.4f}  p={c_up['p']:.3e}  (n={c_up['n']})")
print(f"[competitive]      sarcDN dlog2(Old-Young) med {c_dn['med_set']:+.4f} vs bg {c_dn['med_bg']:+.4f}  p={c_dn['p']:.3e}  (n={c_dn['n']})")
print(f"[expr-matched bg]  sarcUP p={cm_up['p']:.3e} (bg med {cm_up['med_bg']:+.4f}) | sarcDN p={cm_dn['p']:.3e} (bg med {cm_dn['med_bg']:+.4f})")

common = [g for g in (UP + DN) if g in d_age.index]
x = de_i.loc[common, "log2FC"].astype(float).values
y = d_age.loc[common].values
rho, rho_p = stats.spearmanr(x, y)
pear, pear_p = stats.pearsonr(x, y)
same = int(np.sum(np.sign(x) == np.sign(y)))
binom_p = stats.binomtest(same, len(common), 0.5, alternative="greater").pvalue
print(f"[concordance] {len(common)} signature genes on both platforms")
print(f"              Spearman rho={rho:.3f} (p={rho_p:.2e}) | Pearson r={pear:.3f} (p={pear_p:.2e})")
print(f"              same direction {same}/{len(common)} = {100*same/len(common):.1f}%  binomial p={binom_p:.3e}")

UPe = [g for g in UP if expressed.get(g, False)]
DNe = [g for g in DN if expressed.get(g, False)]
sc_o_e, sc_y_e = sig_score(Z, old_t1, UPe, DNe), sig_score(Z, yng_t1, UPe, DNe)
_, p_e = stats.ttest_ind(sc_o_e, sc_y_e, equal_var=False)
print(f"[sensitivity] expressed-only (UP {len(UPe)}/DN {len(DNe)}): "
      f"Old {sc_o_e.mean():+.3f} vs Young {sc_y_e.mean():+.3f}  Welch p={p_e:.3e}")

# sex as a covariate check
sx = smeta.set_index("geo")
for s in ["Male", "Female"]:
    o = [c for c in old_t1 if sx.at[c, "sex"] == s]
    yv = [c for c in yng_t1 if sx.at[c, "sex"] == s]
    so, sy = sig_score(Z, o, UP, DN), sig_score(Z, yv, UP, DN)
    _, ps = stats.ttest_ind(so, sy, equal_var=False)
    print(f"[by sex] {s:6s}: Old n={len(o)} {so.mean():+.3f} vs Young n={len(yv)} {sy.mean():+.3f}  p={ps:.3e}")

# ============================================================ 6. V2 reversibility
hr("V2. Does 12-wk resistance training reverse the signature? (paired T3 vs T1)")
res_v2 = {}
for age in ["Old", "Young"]:
    subj, m1, m3 = paired_map(age)
    c1, c3 = [m1[s] for s in subj], [m3[s] for s in subj]
    s1, s3 = sig_score(Z, c1, UP, DN).values, sig_score(Z, c3, UP, DN).values
    dt, dp = stats.ttest_rel(s3, s1)
    try:
        _, wp = stats.wilcoxon(s3, s1)
    except ValueError:
        wp = np.nan
    d_tr = pd.Series((expr_g[c3].values - expr_g[c1].values).mean(axis=1), index=expr_g.index)
    cu = competitive(d_tr, UP, BG, "less")
    cd = competitive(d_tr, DN, BG, "greater")
    cmu = competitive(d_tr, UP, MBG_UP, "less")
    cmd = competitive(d_tr, DN, MBG_DN, "greater")
    res_v2[age] = dict(subj=subj, s1=s1, s3=s3, dscore=s3 - s1, t=dt, p=dp, wp=wp,
                       cu=cu, cd=cd, cmu=cmu, cmd=cmd, d_tr=d_tr)
    print(f"\n--- {age}: n={len(subj)} subjects with both T1 and T3 ---")
    print(f"[self-contained] score T1 {s1.mean():+.3f} -> T3 {s3.mean():+.3f}   delta {np.mean(s3-s1):+.3f}")
    print(f"                 paired t={dt:.2f} p={dp:.3e} | Wilcoxon p={wp:.3e} | "
          f"decreasing {int(np.sum((s3-s1)<0))}/{len(subj)}")
    print(f"[competitive]    sarcUP dlog2(T3-T1) med {cu['med_set']:+.4f} vs bg {cu['med_bg']:+.4f} p={cu['p']:.3e} "
          f"| expr-matched p={cmu['p']:.3e}")
    print(f"[competitive]    sarcDN dlog2(T3-T1) med {cd['med_set']:+.4f} vs bg {cd['med_bg']:+.4f} p={cd['p']:.3e} "
          f"| expr-matched p={cmd['p']:.3e}")

d_ow, p_ow = stats.ttest_ind(res_v2["Old"]["dscore"], res_v2["Young"]["dscore"], equal_var=False)
print(f"\n[Old vs Young training effect] delta-score Old {res_v2['Old']['dscore'].mean():+.3f} vs "
      f"Young {res_v2['Young']['dscore'].mean():+.3f}  Welch t={d_ow:.2f} p={p_ow:.3f}")
gap = sc_old_t1.mean() - sc_yng_t1.mean()
pct_closed = 100 * (-res_v2["Old"]["dscore"].mean()) / gap if gap else np.nan
print(f"[gap closure] aging gap (Old T1 - Young T1) = {gap:+.3f}; training shifted Old by "
      f"{res_v2['Old']['dscore'].mean():+.3f} -> {pct_closed:.1f}% of the gap closed")

hr("V2b. Dual-evidence subset (DE gene AND ALM-GWAS signal) - pillar 1 link")
dual_rows = []
subj_o, m1_o, m3_o = paired_map("Old")
c1_o, c3_o = [m1_o[s] for s in subj_o], [m3_o[s] for s in subj_o]
for thr, (du, dd) in DUAL.items():
    a_o, a_y = sig_score(Z, old_t1, du, dd), sig_score(Z, yng_t1, du, dd)
    _, ap = stats.ttest_ind(a_o, a_y, equal_var=False)
    s1, s3 = sig_score(Z, c1_o, du, dd).values, sig_score(Z, c3_o, du, dd).values
    _, dp = stats.ttest_rel(s3, s1)
    print(f"GWAS min-p<{thr:g}: UP {len(du)} DN {len(dd)} | aging Old {a_o.mean():+.3f} vs Young "
          f"{a_y.mean():+.3f} p={ap:.3e} (d={cohen_d(a_o, a_y):.2f}) | training delta {np.mean(s3-s1):+.3f} p={dp:.3e}")
    dual_rows.append(dict(gwas_threshold=thr, n_up=len(du), n_dn=len(dd),
                          aging_old=round(float(a_o.mean()), 4), aging_young=round(float(a_y.mean()), 4),
                          aging_cohen_d=round(float(cohen_d(a_o, a_y)), 3), aging_p=ap,
                          training_delta=round(float(np.mean(s3 - s1)), 4), training_p=dp))
pd.DataFrame(dual_rows).to_csv(os.path.join(OUT, "GSE28422_dual_evidence_subset.csv"), index=False)

# ============================================================ 7. V3 markers
hr("V3. Individual senescence / atrophy / remodelling markers (log2 scale)")
MARKERS = ["CDKN1A", "CDKN2A", "TP53", "MYH8", "COL19A1", "IGFN1", "TGFB1", "IL6",
           "CXCL8", "CCL2", "SERPINE1", "MMP2", "FBXO32", "TRIM63", "FOXO3",
           "MYOG", "MYOD1", "PAX7", "MYH1", "MYH2", "MYH7", "PPARGC1A", "PDK4",
           "SQSTM1", "LMNA", "GDF15"]
mrows = []
for g in MARKERS:
    if g not in expr_g.index:
        continue
    y1, o1 = expr_g.loc[g, yng_t1], expr_g.loc[g, old_t1]
    o1p, o3p = expr_g.loc[g, c1_o], expr_g.loc[g, c3_o]
    _, p_age = stats.ttest_ind(o1, y1, equal_var=False)
    _, p_tr = stats.ttest_rel(o3p, o1p)
    lfc = de_i.at[g, "log2FC"] if g in de_i.index else np.nan
    fdr = de_i.at[g, "FDR"] if g in de_i.index else np.nan
    mrows.append(dict(gene=g,
                      GSE167186_log2FC=round(float(lfc), 3) if pd.notna(lfc) else None,
                      GSE167186_FDR=f"{fdr:.1e}" if pd.notna(fdr) else None,
                      Young_T1=round(float(y1.mean()), 3), Old_T1=round(float(o1.mean()), 3),
                      Old_T3=round(float(o3p.mean()), 3),
                      d_aging=round(float(o1.mean() - y1.mean()), 3), p_aging=f"{p_age:.1e}",
                      d_training=round(float(o3p.mean() - o1p.mean()), 3), p_training=f"{p_tr:.1e}"))
markers_df = pd.DataFrame(mrows)
markers_df.to_csv(os.path.join(OUT, "GSE28422_markers.csv"), index=False)
print(markers_df.to_string(index=False))

# ============================================================ 7b. V4 why no reversal in Old?
hr("V4. Global transcriptional training response: is the Old failure signature-specific or global?")
from statsmodels.stats.multitest import multipletests

def paired_gene_stats(age):
    subj, m1, m3 = paired_map(age)
    c1, c3 = [m1[s] for s in subj], [m3[s] for s in subj]
    A1, A3 = expr_g[c1].values, expr_g[c3].values
    t, p = stats.ttest_rel(A3, A1, axis=1)
    p = np.nan_to_num(p, nan=1.0)
    fdr = multipletests(p, method="fdr_bh")[1]
    return pd.DataFrame({"delta": (A3 - A1).mean(axis=1), "t": t, "p": p, "FDR": fdr},
                        index=expr_g.index), len(subj)

gs_old, n_o = paired_gene_stats("Old")
gs_yng, n_y = paired_gene_stats("Young")
for lab, g, n in [("Old", gs_old, n_o), ("Young", gs_yng, n_y)]:
    s = g[g["FDR"] < 0.05]
    print(f"{lab:5s} (n={n}): training-responsive genes FDR<0.05 = {len(s):5d} "
          f"(up {int((s['delta']>0).sum())}, down {int((s['delta']<0).sum())}) | "
          f"median |dlog2| all genes = {g['delta'].abs().median():.4f}")
gs_old.to_csv(os.path.join(OUT, "GSE28422_training_response_Old.csv"))
gs_yng.to_csv(os.path.join(OUT, "GSE28422_training_response_Young.csv"))

# how much of the Young training response is preserved in Old?
yresp = gs_yng[gs_yng["FDR"] < 0.05].index
yresp = [g for g in yresp if g in gs_old.index]
if len(yresp) > 20:
    xv, yv = gs_yng.loc[yresp, "delta"].values, gs_old.loc[yresp, "delta"].values
    slope, icpt = np.polyfit(xv, yv, 1)
    rr, rp = stats.spearmanr(xv, yv)
    conc = int(np.sum(np.sign(xv) == np.sign(yv)))
    print(f"\nOn the {len(yresp)} genes that respond to training in Young:")
    print(f"  Old vs Young effect size: slope={slope:.3f} (1.0 = fully preserved, <1 = blunted)")
    print(f"  Spearman rho={rr:.3f} (p={rp:.2e}); same direction in Old {conc}/{len(yresp)} = {100*conc/len(yresp):.1f}%")
    print(f"  median |dlog2|: Young {np.abs(xv).median() if hasattr(np.abs(xv),'median') else np.median(np.abs(xv)):.4f} "
          f"vs Old {np.median(np.abs(yv)):.4f}  -> Old retains {100*np.median(np.abs(yv))/np.median(np.abs(xv)):.0f}%")
else:
    slope, rr, rp, conc = np.nan, np.nan, np.nan, 0

# and within the signature genes specifically
sig_genes = [g for g in (UP + DN) if g in gs_old.index]
n_sig_resp_o = int((gs_old.loc[sig_genes, "FDR"] < 0.05).sum())
n_sig_resp_y = int((gs_yng.loc[sig_genes, "FDR"] < 0.05).sum())
exp_o = len(sig_genes) * (gs_old["FDR"] < 0.05).mean()
exp_y = len(sig_genes) * (gs_yng["FDR"] < 0.05).mean()
print(f"\nSignature genes ({len(sig_genes)}) that are training-responsive:")
print(f"  Old   {n_sig_resp_o:4d} observed vs {exp_o:.1f} expected by chance")
print(f"  Young {n_sig_resp_y:4d} observed vs {exp_y:.1f} expected by chance")
print("  => the Old failure to reverse tracks a GLOBAL blunting of the training response, "
      "not a signature-specific effect" if (gs_yng['FDR'] < 0.05).sum() > 3 * max((gs_old['FDR'] < 0.05).sum(), 1)
      else "  => the Old response is not globally absent; the failure is (at least partly) signature-specific")

# ============================================================ 8. figures
hr("8. Figure 5")
subj_y, m1_y, m3_y = paired_map("Young")
fig = plt.figure(figsize=(18, 9.8))
gsp = fig.add_gridspec(2, 3, hspace=0.46, wspace=0.27)

ax = fig.add_subplot(gsp[0, 0])
groups = [("Young\nT1 (untrained)", res_v2["Young"]["s1"], "#2ca02c"),
          ("Young\nT3 (trained)", res_v2["Young"]["s3"], "#98df8a"),
          ("Old\nT1 (untrained)", res_v2["Old"]["s1"], "#d62728"),
          ("Old\nT3 (trained)", res_v2["Old"]["s3"], "#1f77b4")]
for i, (lab, v, col) in enumerate(groups):
    ax.boxplot(v, positions=[i], widths=0.55, patch_artist=True,
               boxprops=dict(facecolor=col, alpha=0.4, edgecolor=col),
               medianprops=dict(color="k", lw=1.4), showfliers=False)
    ax.scatter(RNG.normal(i, 0.055, len(v)), v, s=24, color=col, edgecolor="k", linewidth=0.4, zorder=3)
ax.set_xticks(range(4)); ax.set_xticklabels([g[0] for g in groups], fontsize=8.5)
ax.axhline(0, color="grey", lw=0.6, ls=":")
ax.set_ylabel("Sarcopenia signature score\n(mean z UP $-$ mean z DOWN)", fontsize=9)
allv = np.concatenate([v for _, v, _ in groups])
ymax, yspan = allv.max(), allv.max() - allv.min()
ax.plot([2, 2, 3, 3], [ymax+.05*yspan, ymax+.12*yspan, ymax+.12*yspan, ymax+.05*yspan], c="k", lw=1)
ax.text(2.5, ymax+.135*yspan, f"paired p={res_v2['Old']['p']:.1e}", ha="center", fontsize=8)
ax.plot([0, 0, 2, 2], [ymax+.24*yspan, ymax+.31*yspan, ymax+.31*yspan, ymax+.24*yspan], c="k", lw=1)
ax.text(1.0, ymax+.325*yspan, f"Welch p={t1_p:.1e}, d={d1:.2f}", ha="center", fontsize=8)
ax.set_ylim(top=ymax + .48*yspan)
ax.set_title("(a) GSE167186 sarcopenia signature scored in an independent cohort", fontsize=9.5)

ax = fig.add_subplot(gsp[0, 1])
isup = np.array([g in set(UP) for g in common])
ax.scatter(x[isup], y[isup], s=13, alpha=.5, color="#d62728", label=f"UP in sarcopenia (n={int(isup.sum())})")
ax.scatter(x[~isup], y[~isup], s=13, alpha=.5, color="#1f77b4", label=f"DOWN in sarcopenia (n={int((~isup).sum())})")
ax.axhline(0, color="k", lw=.6); ax.axvline(0, color="k", lw=.6)
sl, ic = np.polyfit(x, y, 1); xx = np.linspace(x.min(), x.max(), 50)
ax.plot(xx, sl*xx+ic, color="k", lw=1.2, ls="--")
ax.set_xlabel("GSE167186 log$_2$FC (Sarcopenia vs Young, RNA-seq, n=72)", fontsize=9)
ax.set_ylabel("GSE28422 $\\Delta$log$_2$ (Old vs Young @T1, array)", fontsize=9)
ax.set_title(f"(b) Cross-platform, cross-cohort concordance of effect sizes\n"
             f"Spearman $\\rho$={rho:.2f} (p={rho_p:.1e}); same direction "
             f"{100*same/len(common):.0f}% (binomial p={binom_p:.1e})", fontsize=9.5)
ax.legend(fontsize=8, loc="upper left")

ax = fig.add_subplot(gsp[0, 2])
for off, age, col in [(0, "Old", "#d62728"), (1.7, "Young", "#2ca02c")]:
    r = res_v2[age]
    for i in range(len(r["subj"])):
        dec = r["s3"][i] < r["s1"][i]
        ax.plot([off, off+0.6], [r["s1"][i], r["s3"][i]], color=col if dec else "#999999",
                alpha=.7, lw=1.1, marker="o", ms=3.5)
    ax.plot([off, off+0.6], [r["s1"].mean(), r["s3"].mean()], color="k", lw=2.6, marker="s", ms=6, zorder=5)
ax.set_xticks([0, .6, 1.7, 2.3])
ax.set_xticklabels(["Old T1", "Old T3", "Young T1", "Young T3"], fontsize=8.5)
ax.axhline(0, color="grey", lw=.6, ls=":")
ax.set_ylabel("Sarcopenia signature score", fontsize=9)
ax.set_title(f"(c) 12-wk resistance training, paired within subject\n"
             f"Old $\\Delta$={res_v2['Old']['dscore'].mean():+.3f} (p={res_v2['Old']['p']:.2g}, "
             f"{int((res_v2['Old']['dscore']<0).sum())}/{len(res_v2['Old']['subj'])} down)  |  Young "
             f"$\\Delta$={res_v2['Young']['dscore'].mean():+.3f} (p={res_v2['Young']['p']:.2g})\n"
             f"age x training interaction p={p_ow:.3f}  ->  reversal is age-dependent", fontsize=9.5)

ax = fig.add_subplot(gsp[1, 0])
want = [g for g in ["CDKN1A", "CDKN2A", "MYH8", "COL19A1", "TGFB1", "GDF15",
                    "FOXO3", "IGFN1", "MYH1", "PPARGC1A"] if g in set(markers_df["gene"])]
show = markers_df.set_index("gene").loc[want].reset_index()
xi = np.arange(len(show)); w = .27
ax.bar(xi-w, show["Young_T1"], w, label="Young T1", color="#2ca02c", alpha=.85)
ax.bar(xi,   show["Old_T1"],   w, label="Old T1 (untrained)", color="#d62728", alpha=.85)
ax.bar(xi+w, show["Old_T3"],   w, label="Old T3 (after 12 wk RT)", color="#1f77b4", alpha=.85)
ax.set_xticks(xi); ax.set_xticklabels(show["gene"], rotation=45, ha="right", fontsize=8)
ax.set_ylabel("log$_2$ expression (MAS5, global-scaled)", fontsize=9)
ax.set_title("(d) Individual senescence / remodelling markers\n"
             "aging changes reproduce; training does not undo them in Old", fontsize=9.5)
ax.legend(fontsize=8)

# (e) global training response: how many genes respond at all?
ax = fig.add_subplot(gsp[1, 1])
so, sy = gs_old[gs_old["FDR"] < .05], gs_yng[gs_yng["FDR"] < .05]
cats = ["up", "down"]
ov = [int((so["delta"] > 0).sum()), int((so["delta"] < 0).sum())]
yv2 = [int((sy["delta"] > 0).sum()), int((sy["delta"] < 0).sum())]
xi = np.arange(2); w = .35
b1 = ax.bar(xi-w/2, yv2, w, label=f"Young (n={n_y})", color="#2ca02c", alpha=.85)
b2 = ax.bar(xi+w/2, ov, w, label=f"Old (n={n_o})", color="#d62728", alpha=.85)
for b in list(b1)+list(b2):
    ax.text(b.get_x()+b.get_width()/2, b.get_height(), f"{int(b.get_height())}",
            ha="center", va="bottom", fontsize=8)
ax.set_xticks(xi); ax.set_xticklabels(["up with training", "down with training"], fontsize=8.5)
ax.set_ylabel("genes responding to training (FDR<0.05)", fontsize=9)
ax.set_title(f"(e) Global transcriptional response to training\n"
             f"Young {len(sy)} vs Old {len(so)} responsive genes "
             f"({len(so)/max(len(sy),1)*100:.0f}% retained in Old)", fontsize=9.5)
ax.legend(fontsize=8)

# (f) is the Young training response preserved in Old?
ax = fig.add_subplot(gsp[1, 2])
if len(yresp) > 20:
    ax.scatter(xv, yv, s=11, alpha=.4, color="#7f7f7f")
    lim = np.percentile(np.abs(np.concatenate([xv, yv])), 99.5)
    ax.plot([-lim, lim], [-lim, lim], ls=":", color="k", lw=1, label="identity (fully preserved)")
    xxx = np.linspace(-lim, lim, 50)
    ax.plot(xxx, slope*xxx + icpt, color="#d62728", lw=1.6, label=f"observed slope={slope:.2f}")
    ax.axhline(0, color="k", lw=.5); ax.axvline(0, color="k", lw=.5)
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.set_xlabel("$\\Delta$log$_2$ (T3$-$T1) in Young", fontsize=9)
    ax.set_ylabel("$\\Delta$log$_2$ (T3$-$T1) in Old", fontsize=9)
    ax.set_title(f"(f) Training response of the {len(yresp)} Young-responsive genes,\n"
                 f"re-measured in Old: slope={slope:.2f}, $\\rho$={rr:.2f}, "
                 f"same direction {100*conc/len(yresp):.0f}%", fontsize=9.5)
    ax.legend(fontsize=8, loc="upper left")

fig.suptitle("Figure 5. Independent validation in GSE28422 (Raue 2012; 28 subjects, 110 arrays, GPL570). The GSE167186 sarcopenia signature\n"
             "reproduces chronological aging with a large effect (a, b, d), but 12 wk of resistance training reverses it only in the young (c),\n"
             "mirroring a globally blunted transcriptional response to training in the old (e, f)",
             fontsize=11, y=0.99)
fp = os.path.join(OUT, "Fig5_GSE28422_validation.png")
fig.savefig(fp, dpi=160, bbox_inches="tight"); plt.close(fig)
print("saved", fp)

# ============================================================ 9. summary
hr("9. Summary")
O, Y = res_v2["Old"], res_v2["Young"]
rows = [
 dict(validation="V1 aging separation (self-contained)",
      test="Welch t, per-array signature score, Old vs Young @T1",
      n=f"{len(old_t1)} vs {len(yng_t1)} arrays",
      effect=f"score {sc_old_t1.mean():+.3f} vs {sc_yng_t1.mean():+.3f} (Cohen d={d1:.2f})",
      p=f"{t1_p:.2e}",
      verdict="PASS" if (t1_p < .05 and d1 > 0) else "FAIL"),
 dict(validation="V1 aging, sarcUP (competitive)",
      test="Mann-Whitney, per-gene dlog2(Old-Young) vs background",
      n=f"{c_up['n']} vs {len(BG)} genes",
      effect=f"median {c_up['med_set']:+.4f} vs {c_up['med_bg']:+.4f}",
      p=f"{c_up['p']:.2e} (expr-matched {cm_up['p']:.2e})",
      verdict="PASS" if max(c_up['p'], cm_up['p']) < .05 else "ns"),
 dict(validation="V1 aging, sarcDN (competitive)",
      test="Mann-Whitney, per-gene dlog2(Old-Young) vs background",
      n=f"{c_dn['n']} vs {len(BG)} genes",
      effect=f"median {c_dn['med_set']:+.4f} vs {c_dn['med_bg']:+.4f}",
      p=f"{c_dn['p']:.2e} (expr-matched {cm_dn['p']:.2e})",
      verdict="PASS" if max(c_dn['p'], cm_dn['p']) < .05 else "ns"),
 dict(validation="V1 cross-platform concordance",
      test="Spearman + sign test vs GSE167186 log2FC",
      n=f"{len(common)} signature genes",
      effect=f"rho={rho:.3f}; same direction {100*same/len(common):.1f}%",
      p=f"{rho_p:.2e} / binom {binom_p:.2e}",
      verdict="PASS" if (rho > 0 and rho_p < .05) else "ns"),
 dict(validation="V2 training reversal in Old (self-contained)",
      test="paired t, signature score T3 vs T1",
      n=f"{len(O['subj'])} subjects",
      effect=f"delta={O['dscore'].mean():+.3f}; {int((O['dscore']<0).sum())}/{len(O['subj'])} decreased",
      p=f"{O['p']:.2e} (Wilcoxon {O['wp']:.2e})",
      verdict="PASS" if (O['p'] < .05 and O['dscore'].mean() < 0) else "trend/ns"),
 dict(validation="V2 training, sarcUP (competitive)",
      test="Mann-Whitney, per-gene paired dlog2(T3-T1) vs background",
      n=f"{O['cu']['n']} vs {len(BG)} genes",
      effect=f"median {O['cu']['med_set']:+.4f} vs {O['cu']['med_bg']:+.4f}",
      p=f"{O['cu']['p']:.2e} (expr-matched {O['cmu']['p']:.2e})",
      verdict="PASS" if max(O['cu']['p'], O['cmu']['p']) < .05 else "ns"),
 dict(validation="V2 training, sarcDN (competitive)",
      test="Mann-Whitney, per-gene paired dlog2(T3-T1) vs background",
      n=f"{O['cd']['n']} vs {len(BG)} genes",
      effect=f"median {O['cd']['med_set']:+.4f} vs {O['cd']['med_bg']:+.4f}",
      p=f"{O['cd']['p']:.2e} (expr-matched {O['cmd']['p']:.2e})",
      verdict="PASS" if max(O['cd']['p'], O['cmd']['p']) < .05 else "ns"),
 dict(validation="V2 training in Young (specificity control)",
      test="paired t, signature score T3 vs T1",
      n=f"{len(Y['subj'])} subjects",
      effect=f"delta={Y['dscore'].mean():+.3f}", p=f"{Y['p']:.2e}",
      verdict="Old-specific" if Y['p'] > .05 else "also in Young"),
 dict(validation="V2 Old vs Young training effect",
      test="Welch t on delta-score",
      n=f"{len(O['subj'])} vs {len(Y['subj'])}",
      effect=f"{O['dscore'].mean():+.3f} vs {Y['dscore'].mean():+.3f}", p=f"{p_ow:.2e}",
      verdict="age-dependent" if p_ow < .05 else "not age-dependent"),
 dict(validation="V2 aging gap closed by training",
      test="(Old T3 - Old T1) / (Old T1 - Young T1)",
      n=f"{len(O['subj'])} Old subjects",
      effect=f"{pct_closed:.1f}% of the aging gap", p="-", verdict="descriptive"),
 dict(validation="V4 global training response",
      test="per-gene paired t (T3 vs T1), BH-FDR<0.05, count",
      n=f"Old {n_o} vs Young {n_y} subjects",
      effect=f"Young {int((gs_yng['FDR']<.05).sum())} vs Old {int((gs_old['FDR']<.05).sum())} responsive genes",
      p="-",
      verdict="Old response globally blunted" if (gs_yng['FDR'] < .05).sum() > 3*max((gs_old['FDR'] < .05).sum(), 1)
              else "Old response present"),
 dict(validation="V4 preservation of the Young response in Old",
      test="regression of Old delta on Young delta, Young-responsive genes",
      n=f"{len(yresp)} genes",
      effect=f"slope={slope:.3f} (1.0=preserved); same direction {100*conc/max(len(yresp),1):.0f}%",
      p=f"{rp:.2e}" if not np.isnan(rp) else "-",
      verdict="blunted" if (not np.isnan(slope) and slope < 0.8) else "preserved"),
]
summary = pd.DataFrame(rows)
summary.to_csv(os.path.join(OUT, "GSE28422_validation_summary.csv"), index=False)
print(summary.to_string(index=False))

pd.DataFrame({"subject": O["subj"], "score_T1": O["s1"], "score_T3": O["s3"], "delta": O["dscore"]}
             ).to_csv(os.path.join(OUT, "GSE28422_Old_per_subject_scores.csv"), index=False)
pd.DataFrame({"subject": Y["subj"], "score_T1": Y["s1"], "score_T3": Y["s3"], "delta": Y["dscore"]}
             ).to_csv(os.path.join(OUT, "GSE28422_Young_per_subject_scores.csv"), index=False)
pd.DataFrame({"gene": d_age.index,
              "delta_aging_OldT1_vs_YoungT1": d_age.values,
              "delta_training_Old_T3_vs_T1": O["d_tr"].reindex(d_age.index).values,
              "delta_training_Young_T3_vs_T1": Y["d_tr"].reindex(d_age.index).values,
              "in_sarcUP": [g in set(UP) for g in d_age.index],
              "in_sarcDN": [g in set(DN) for g in d_age.index]}
             ).to_csv(os.path.join(OUT, "GSE28422_per_gene_deltas.csv"), index=False)
json.dump(dict(n_arrays=int(len(smeta)), n_genes=int(expr_g.shape[0]),
               n_subjects_old=len(O["subj"]), n_subjects_young=len(Y["subj"]),
               UP=len(UP), DN=len(DN), aging_welch_p=float(t1_p), aging_cohen_d=float(d1),
               concordance_rho=float(rho), concordance_pct=float(100*same/len(common)),
               training_p_old=float(O["p"]), training_p_young=float(Y["p"]),
               training_delta_old=float(O["dscore"].mean()),
               pct_gap_closed=float(pct_closed)),
          open(os.path.join(OUT, "GSE28422_key_numbers.json"), "w"), indent=2)
print("\n[done] Stage 8 GSE28422 validation complete ->", OUT)
