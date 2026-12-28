# Within-mouse cognitive–physical associations in SAMP8 mice

R scripts for analysing contemporaneous associations between grip strength and cognitive performance in SAMP8 mice, accounting for mouse-specific differences and sex-specific age trajectories. This repository covers the within-mouse regression analyses described in Appendix 5; longitudinal trajectory models and automated Y-maze video processing are not included.

## Contents

- `data/`: instructions for the local input workbook (the workbook is not included).
- `scripts/`: data preparation, primary models, sensitivity analyses, figures and the analysis runner.

## Requirements

R and the following packages:

```r
install.packages(c("readxl", "lme4", "lmerTest", "pbkrtest",
                   "clubSandwich", "ggplot2", "patchwork"))
```

## Input and execution

Place the permitted local workbook at `data/cognitive_physical_data.xlsx`. Its required worksheets and column layout are described in [`data/README.md`](data/README.md). The workbook is deliberately excluded from version control.

From the repository root, run:

```sh
Rscript scripts/run_analysis.R
```

Alternatively, supply a workbook path:

```sh
Rscript scripts/run_analysis.R /path/to/cognitive_physical_data.xlsx
```

Generated tables and figures are saved under `outputs/tables/` and `outputs/figures/`.

## Analyses

The scripts fit within-mouse fixed-effects regressions and sex interactions, log10-predictor sensitivity models, REML mixed-effects models with Kenward–Roger inference, CR2 cluster-robust inference, and leave-one-mouse-out analyses. Holm correction is applied separately to the four common-slope tests and four interaction tests within each analytical approach.

## Reproducibility

The scripts were reorganised from the original working analysis. The workbook is not distributed; users must have authorised access to the input data. Syntax checks and partial tests have been performed, but the complete workflow has not yet been run in an environment with all required R packages. Numerical reproduction of the dissertation results therefore remains to be confirmed using the original workbook and a fully configured R environment. Package and platform information is recorded after a successful run in `outputs/session_info.txt`.
