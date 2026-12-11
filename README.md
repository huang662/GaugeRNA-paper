# GaugeRNA-paper: Companion Code for Manuscript

This repository contains the analysis scripts and simulation code for the manuscript:

**"Auditing normalization-dependent identifiability in RNA-seq differential expression analysis"**

## Repository Structure

```
GaugeRNA-paper/
├── scripts/                    # R and Python analysis scripts
│   ├── 01_simulation_framework.R    # Extended simulation framework (5 scenarios)
│   ├── 02_gis_computation.R         # GIS computation for all methods
│   ├── 03_gamma_projection.R        # Gamma reference projection
│   ├── 04_sensitivity_analysis.R    # Parameter sensitivity (sigma, n_perturb, N)
│   ├── 05_seqc_benchmark.R          # SEQC reference dataset benchmark
│   ├── 06_scrna_validation.R        # Single-cell validation (GSE77288, GSE96583)
│   ├── 07_biological_propagation.R  # PAM50 and pathway analysis
│   ├── 08_luad_validation.R         # TCGA LUAD validation
│   ├── 09_generate_figures.py       # Figure generation (Python/matplotlib)
│   └── 10_reproducibility_check.R   # Reproducibility verification
├── simulation_results/         # Pre-computed simulation outputs
│   ├── sensitivity_sigma.csv
│   ├── sensitivity_nperturb.csv
│   ├── sensitivity_ngenes.csv
│   ├── simulation_summary.csv
│   ├── global_shift.csv
│   ├── compositional_bias.csv
│   ├── hk_violation.csv
│   ├── unbalanced.csv
│   ├── onesided.csv
│   ├── pbmc_validation.csv
│   └── sensitivity_summary.csv
├── data/                       # External data references
│   └── README.md               # Instructions for downloading public datasets
├── renv.lock                   # Locked R package versions
└── README.md                   # This file
```

## Requirements

### R packages
- GaugeRNA (https://github.com/huang662/GaugeRNA)
- DESeq2 (>= 1.42.0)
- edgeR (>= 4.0.2)
- limma (>= 3.58.0)
- clusterProfiler (>= 4.10.0)
- genefu (>= 2.32.0)
- sva (>= 3.50.0)
- RUVSeq (>= 1.36.0)
- EDASeq (>= 2.32.0)

### Python packages
- numpy, scipy, pandas, matplotlib, seaborn

### Datasets
All datasets are publicly available:
- SEQC/MAQC-III: [GEO accession GSE47774](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE47774) (34,335 genes across 160 UHR and HBR libraries in the revised analysis).
- GSE77288: iPSC single-cell RNA-seq
- GSE96583: PBMC single-cell RNA-seq
- TCGA BRCA: https://portal.gdc.cancer.gov
- TCGA LUAD: https://portal.gdc.cancer.gov

## Reproducibility

The revised manuscript uses analysis-specific seeds, as documented in Supplementary Table 9.

| Analysis | Seed |
| --- | --- |
| SEQC variance decomposition and fitted sample offsets (Figure 2A–B) | None (deterministic) |
| SEQC perturbations, four-arm ablation, draw-count sensitivity, and comparison of perturbation distributions | `456` |
| SEQC split-sample analysis | `2024` for sample allocation, `456` for perturbations |
| SEQC bootstrap | `2026` |
| SEQC nested library subsets (Figure 4C) | `20261210` for library ordering, `456` for perturbations |
| Five simulation scenarios (Figure 5 and Supplementary Figures 6–9) | `20261210` |
| GSE77288 two-line comparison and replicate-sensitivity analysis | `42` for perturbations, `7` for permutations |
| GSE77288 archived ComBat comparison | `42` |

The commands below run examples from this repository. For the revised figure and benchmark calculations, use the scripts and inputs listed in Supplementary Table 9 of the revision.

```r
# Install GaugeRNA
devtools::install_github("huang662/GaugeRNA")

# Run example scripts
source("scripts/01_simulation_framework.R")
source("scripts/02_gis_computation.R")
# ... etc.
```

## Citation

If you use this code, please cite:

```
GaugeRNA Research Group. Auditing normalization-dependent identifiability
in RNA-seq differential expression analysis. Nature Methods (2026).
```

## License

MIT License. See LICENSE file for details.
