# Reproducing the main manuscript simulations

This directory contains the processed HMP2 inputs, simulation code, and simulation outputs used for the main manuscript figures in:

**Effect-Size Estimation and Confounding-Aware Permutations for PERMANOVA**

The analyses reproduce the repeated-measures PERMANOVA simulations shown in **Figures 3 and 4** of the manuscript.

## Directory structure

```text
analysis/
├── README.md
├── main_figures.R
├── main_figures_smoke_test.R
├── data/
│   ├── d_hmp.Rda
│   └── bugs_hmp.Rda
└── results/
    ├── permanova_sim_invariant.Rda
    ├── permanova_sim_variant.Rda
    ├── sessionInfo.txt
    └── plots/
        ├── invariant_pval_grid.png
        └── variant_pval_grid.png
```

## Input data

The simulations use processed data derived from the Human Microbiome Project 2 (HMP2).

- `data/d_hmp.Rda` contains the processed sample metadata used in the simulations and loads an R object named `d`.
- `data/bugs_hmp.Rda` contains the processed microbial abundance data used in the simulations and loads an R object named `bugs`.

The analysis script assumes that the metadata contain columns named `sample` and `subject`, and that the sample identifiers correspond to the row names of the abundance matrix.

## Full manuscript analysis

Run the full simulation from the root of the `permaBrioche` repository:

```bash
Rscript analysis/main_figures.R
```

The full analysis uses:

- 500 simulation replicates per setting
- 999 permutations per test
- the original HMP2 repeated-measures sampling structure
- corruption/effect parameter values of `0`, `0.05`, `0.1`, and `0.5`

The script runs both the block-invariant and block-variant simulation designs.

### Figure 3

The block-invariant simulation evaluates a subject-level covariate whose association with the microbiome is progressively corrupted by randomly flipping subject labels.

The corresponding manuscript figure is generated as:

```text
results/plots/invariant_pval_grid.png
```

The simulation results are stored as:

```text
results/permanova_sim_invariant.Rda
```

### Figure 4

The block-variant simulation generates a within-subject-varying binary covariate and introduces microbiome effects of varying magnitude.

The corresponding manuscript figure is generated as:

```text
results/plots/variant_pval_grid.png
```

The simulation results are stored as:

```text
results/permanova_sim_variant.Rda
```

## Quick smoke test

A reduced version of the analysis is provided to verify that the code, package installation, parallel backend, data loading, and plotting pipeline work correctly without running the full simulation.

From the repository root, run:

```bash
Rscript analysis/main_figures_smoke_test.R
```

The smoke test uses:

- 2 simulation replicates
- 9 permutations per test
- parameter values `0` and `0.5`
- at most 2 processor cores

The smoke test is intended **only for debugging and installation checks**. Its numerical results should not be used for scientific interpretation or manuscript reproduction.

Because the smoke-test script writes to the same default result filenames as the full analysis, any smoke-test outputs should be moved, renamed, or removed before archiving the final manuscript results.

## Software requirements

The analysis requires R and the following R packages:

- `permabrioche`
- `vegan`
- `permute`
- `foreach`
- `doParallel`
- `dplyr`
- `tidyr`
- `reshape2`
- `ggplot2`
- `cowplot`

The exact R and package versions used for the archived analysis are recorded in:

```text
results/sessionInfo.txt
```

## Reproducibility notes

All paths in the analysis scripts are relative to the root of the `permaBrioche` repository. The scripts should therefore be run from the repository root rather than from within the `analysis/` directory.

The simulation code uses fixed deterministic seeds for individual simulation replicates so that the analyses can be reproduced using the same software environment and input data.