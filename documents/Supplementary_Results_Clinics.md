# Supplementary Results — P1 robustness analyses

These analyses address three issues raised during external review: (i) whether the dominant MuSC-like cluster is really MuSC, (ii) whether the gene-level cell-type ranking survives adjustment for gene length and SNP density, and (iii) whether the rs28613758–JUNB peak overlap exceeds a matched background. All outputs are reproducible from the scripts and tables listed at the end.

## S1. Reference-based label transfer (De Micheli 2020 atlas)

**Reference.** GSE143704 (De Micheli et al., 2020), human skeletal-muscle single-cell atlas. For the reference cells only, we applied the deposited study's QC (percent_mito < 0.25, nCount_RNA > 300, nFeature_RNA > 200); query nuclei were filtered as in main Methods 2.2. A total of 18,917 labelled reference cells remained, spanning 16 classes. Broad classes included two PAX7+ MuSC/progenitor classes (1,724 + 1,468 cells), three fibroblast classes, smooth muscle, pericytes, two endothelial classes, two macrophage classes, adipocytes, lymphoid cells, platelets, erythroblasts, and 256 ACTA1+ mature skeletal-muscle cells.

**Query.** The 44,941 GSE167186 nuclei were reconstructed from the 16 raw 10x matrices and matched to the deposited `cell_type2` labels by barcode. The shared gene panel contained 17,026 genes and 669 shared HVGs.

**Naive cross-platform transfer.** A logistic-regression classifier trained on the reference cells assigned 91.2% of the dominant MuSC-like cluster and 62–93% of every other cluster to the reference mature-skeletal-muscle class. Pseudobulk correlation gave the same pattern (MuSC-like cluster ρ = 0.768 to mature muscle versus 0.539 to reference MuSC). This systematic shift is a scRNA/snRNA platform and ambient-transcript artefact, not evidence that every cluster is myonuclear.

**Ambient-filtered transfer.** We removed 29 genes that were ≥3-fold enriched in the reference mature-muscle class, canonical myonuclear transcripts present in the HVG panel (IGFN1, MYH8, MYOZ2, TNNT2), and genes detected in >90% of query nuclei; 640 HVGs remained. After filtering, the dominant cluster still correlated more strongly with reference mature muscle than with reference MuSC (ρ = 0.745 versus 0.616), and 97.1% of its nuclei transferred to mature muscle. The canonical MuSC marker panel retained in the shared panel (PAX7, MYF5, DLK1, CALCR, VCAM1) had a mean log-normalised value of 0.022 in this cluster — lower than the fibroblast cluster (0.070) — whereas it was highest in the reference MuSC class (0.735). Fibroblast, FAP, SMC/Pericyte and macrophage query labels did map to the corresponding reference classes after filtering, so the failure is specific to the dominant cluster rather than a global classifier breakdown.

**Conclusion.** The deposited MuSC label for the dominant population cannot be validated by reference-based transfer. Because the reference contains mature skeletal muscle but the query is a myonucleus-depleted preparation, the likely explanation is a mixed/ambiguous nuclear population; we therefore treat every label as an annotation assumption and make no claim about myofibres.

## S2. Gene-length and SNP-density adjustment (MAGMA-style proxy)

Official MAGMA (requires registration and a compiled binary) and CELLEX (R package; no R interpreter is installed) were unavailable. We therefore implemented an explicit proxy on 20,242 protein-coding genes from GENCODE v19: gene score = −log10(min GWAS P within ±50 kb); covariates = log10(gene length in kb) and log10(SNPs in the same ±50 kb window + 1). OLS coefficients were intercept 1.4424, log10(length) −0.5296 and log10(SNP count) 2.6322. Competitive tests used the same nine top-300 specificity gene sets as the original analysis, with (a) Mann–Whitney on regression residuals and (b) 5,000 permutations drawing background genes from the same length-decile × SNP-count-decile bins.

| Cell type | Original P | Adjusted P (residual MWU) | Length/SNP-matched permutation P |
|---|---:|---:|---:|
| Fibroblast | 1.21 × 10⁻⁴ | 1.9 × 10⁻⁵ | 0.154 |
| SMC/Pericyte | 1.37 × 10⁻⁷ | 7.9 × 10⁻⁵ | 0.174 |
| FAP | 1.06 × 10⁻⁴ | 8.0 × 10⁻⁵ | 0.217 |
| MuSC | 3.00 × 10⁻⁷ | 2.5 × 10⁻⁴ | 0.189 |
| Tenocyte | 6.50 × 10⁻⁴ | 0.0029 | 0.451 |
| Endothelial | 2.29 × 10⁻³ | 0.0051 | 0.333 |
| Macrophage | 4.15 × 10⁻³ | 0.122 | 0.382 |
| Adipocyte | 2.95 × 10⁻² | 0.240 | 0.709 |
| Schwann | 1.19 × 10⁻¹ | 0.709 | 0.892 |

Residual-based competitive tests remain significant for six sets, but the stricter length/SNP-count-matched permutation is null for every set (minimum P = 0.154). Together with the null S-LDSC h2-cts result, this indicates that the original ranking is not robust to the standard confounders and is reported only as hypothesis-generating.

## S3. Matched-control enrichment for JUNB peaks

**Cases.** The 369 dual-evidence genes correspond to 326 distinct lead variants; 325 were successfully lifted from GRCh37 to GRCh38 using the UCSC hg19ToHg38 chain.

**Controls.** For each case we sampled 200 variants from the ALM GWAS matched on chromosome, minor-allele-frequency bin (20 bins), local SNP-count decile within ±50 kb (LD proxy), and intragenic/intergenic annotation. The control pool contained 186,361 common variants.

**Peaks.** 19 ENCODE JUNB conservative IDR peak files were downloaded; two were truncated on re-reading (ENCFF185LJE, ENCFF570UKO) and excluded, leaving 17 usable sets (291,068 raw intervals; 66,888 merged intervals after union).

**Result.** Across the 17 peak sets, 11/325 cases (3.38%) overlapped at least one JUNB peak versus a matched-control rate of 1.22% (OR 2.78; matched empirical P = 0.046). For the specific A549 + dexamethasone experiment containing rs28613758, 3/325 cases (0.92%) overlapped versus 0.26% of controls (P = 0.055). The overlapping case variants were rs28613758, rs3176333, rs6720730 (A549 experiment) and rs8019890, rs938662, rs653178, rs773685329, rs4360494, rs413016, rs36100359, rs11545700 (other experiments). The genome-wide set-level signal is borderline, the specific experiment is not significant at 0.05, and all experiments are non-muscle cell lines; no chromatin-level claim is made.

## Reproducibility files

- `Rebuttal_AGG/P1_label_transfer.py`, `P1_label_transfer_ambient.py`, `P1_label_transfer_cache.npz`
- `Rebuttal_AGG/P1_label_transfer_cluster_summary.csv`, `P1_label_transfer_ambient_cluster_summary.csv`, `P1_label_transfer_ambient_correlation.csv`, `P1_musc_marker_panel_query.csv`, `P1_musc_marker_panel_reference.csv`
- `Rebuttal_AGG/P1_magma_style.py`, `P1_magma_style_nine.py`, `P1_gene_length_snp_density.csv`, `P1_top300_specificity_sets.csv`, `P1_magma_style_enrichment_nine.csv`
- `Rebuttal_AGG/P1_junb_enrichment.py`, `P1_junb_case_overlaps.csv`, `P1_junb_enrichment_summary.csv`, `hg19ToHg38.over.chain.gz`
- Reference inputs: GEO GSE143704 (`rawdata.txt.gz`, `metadata.txt.gz`), GSE167186 raw 10x matrices and annotated h5ad, GCST90000025_GRCh37.tsv, GENCODE v19 GTF, ENCODE JUNB peak files (accessions in Table S5A).
