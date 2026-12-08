# Reproducibility repository: ALM GWAS × human skeletal-muscle snRNA-seq

This is the public reproducibility bundle for the manuscript
"GWAS-Integrated Single-Nucleus Analysis of Human Skeletal Muscle Identifies an
Exploratory Perivascular–Stromal Cell Ranking and a Candidate Colocalizing Locus
at SLC12A2-DT", submitted to *Clinics (São Paulo)*.

Repository: https://github.com/yyx-4113/alm-gwas-snrna-sarcopenia
Archived DOI: https://doi.org/10.5281/zenodo.24943041 (concept DOI, always
resolving to the latest Zenodo version; this tag is v1.0.4. The DOI is the
preferred citation and the GitHub repository is a mirror).

The study is an exploratory integration of appendicular lean mass (ALM) GWAS
summary statistics with single-nucleus and bulk transcriptomes. All findings
are associative/predictive; no causal or cell-type-activation claim is made.

## Contents

- `scripts/` — analysis and manuscript-build scripts actually used for the
  reported results, including the three post-review robustness analyses
  (MuSC label transfer, MAGMA-style length/SNP-density adjustment, JUNB
  peak-set enrichment with matched control SNPs).
- `outputs/` — key result tables, logs and reports, including total LDSC
  heritability, per-variant colocalization and all P1 robustness outputs.
- `documents/` — manuscript source, supplementary methods/results, cover letter
  and title page used for submission (Markdown sources).
- `MANIFEST.csv` — relative path, byte size and SHA-256 for every distributed
  file. Regenerate with `python scripts/generate_manifest.py`.
- `CITATION.cff` / `LICENSE` — citation metadata and MIT license.

## Data availability

No third-party raw data are redistributed here. Inputs are referenced by
accession only:

- GEO: GSE167186 (snRNA-seq + bulk), GSE268953, GSE143704 (MuSC reference),
  GSE28422 (resistance-training cohort)
- GWAS Catalog: GCST90000025 (ALM)
- GTEx v8 skeletal-muscle cis-eQTLs / eQTL Catalogue QTD000281
- ENCODE ChIP-seq accessions listed in Table S5 of the manuscript
- 1000 Genomes Phase 3 reference panel (LDSC / fine-mapping)

## Reproduction notes

Scripts expect the original project layout (`data/GWAS`, `data/GSE167186`,
`data/GSE143704`, `data/GSE28422`, `Rebuttal_AGG/`, `Clinics/`) and must be run
from the project root. Download the public source datasets first; place them
under the corresponding `data/` folders, then adjust the absolute/relative
paths at the top of each script if needed. Required packages: Python 3.10+,
numpy, pandas, scipy; single-nucleus scripts additionally need scanpy, anndata
and h5py. LDSC requires its own baselineLD / 1000G weight resources and must be
run from `data/GWAS` with relative paths.

For a transparency-only check without rerunning analyses, verify the deposited
files against `MANIFEST.csv`:

```bash
python scripts/generate_manifest.py --check
```

## Key interpretive caveats

1. The pooled-nucleus group comparison is exploratory: 16 of 17 libraries were
   integrated and three libraries contribute 99.6% of nuclei.
2. Mature myofiber nuclei are abundant in the deposit; no "not myofibres"
   claim is made. The dominant cluster could not be validated as MuSC by
   label transfer.
3. The self-implemented MAGMA-style gene-length/SNP-density adjustment is a
   proxy, not official MAGMA/CELLEX; no cell-type enrichment survives it.
4. Per-variant colocalization at the reported candidate locus is weak
   (PP.H4 ≤ 0.022 at sd0.15); lead-level estimates were optimistic.
5. The JUNB peak overlap is only nominal and derives from a non-muscle
   experimental context; no chromatin-level mechanism is claimed.
6. The resistance-training contrast did not demonstrate an age × training
   interaction.

These caveats are stated in the manuscript and supplementary results.
