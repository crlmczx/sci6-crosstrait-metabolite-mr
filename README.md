# Cross-trait metabolomic Mendelian randomization across hepatobiliary diseases

Code and derived tables for the manuscript:

> **Cross-trait Mendelian randomization identifies shared and endpoint-specific plasma
> metabolite associations across hepatobiliary diseases**

## Contents

- `code/00_download_finngen.py`, `00b_download_tbi.py`, `00c_download_parallel.sh`,
  `00d_download_gc_parallel.sh` — retrieval of FinnGen release-12 summary statistics (tabix index).
- `code/01_instruments_bulk.py`, `01a_metabolite_index.py`, `01b_instruments.py`,
  `01c_instruments_pos.py` — instrument construction from the plasma-metabolome GWAS
  (GCST90199621–GCST90201020, PMID 36635386): genome-wide significant lead associations
  (P < 5×10⁻⁸), position de-duplication (one association per metabolite per genomic position,
  smallest P), reconstructed exposure standard error `se = |β| / Φ⁻¹(1 − P/2)`.
- `code/02_cross_trait_mr.py`, `02a_positive_control.py`, `06_mr_single_iv.py` — IVW, MR-Egger,
  weighted median, weighted mode, Cochran's Q, Wald-ratio layer for single-instrument metabolites.
- `code/03_downstream.py`, `04_diagnose.py`, `09_sensitivity.py`, `09b_specificity_power.py` —
  multiplicity tiers (within-endpoint, liver-spectrum, global FDR), hit-count-matched permutation
  sharing test, endpoint-similarity clustering and label permutation, leave-one-out, directionality.
- `code/07_liver_eqtl_chain.py`, `08_gene_eqtl_mr.py` — GTEx v8 liver cis-eQTL projection and the
  hepatic-gene MR layer.
- `code/05_figures.py`, `10_consolidate.py`, `11_figures_final.py` — figure generation and assembly.

## Environment

- Python 3 with NumPy, pandas, SciPy, matplotlib; tabix/htslib (bcftools) for regional extraction.
- All stochastic steps use fixed seeds: weighted-median bootstrap 400 resamples, seed 42;
  permutation test, 100,000 permutations, seed 20260930; endpoint-label permutation 10,000 draws.

## Data sources

- Plasma metabolome GWAS: GWAS Catalog GCST90199621–GCST90201020 (PMID 36635386).
- Outcomes: FinnGen release 12 summary statistics
  (`https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/`),
  21 endpoints listed in Supplementary Table S1.
- Liver cis-eQTL: GTEx v8 (significant variant–gene pairs, 629,559 pairs / 5,734 genes).
- LD reference: 1000 Genomes Phase 3 European panel (n = 503) for the clumping sensitivity analysis.

## Notes

- The analysis plan (Supplementary Methods S1) is archived with this repository and its version
  history; no prospective public registration was made.
- Summary-level data only; no individual-level or identifiable data are included here.
