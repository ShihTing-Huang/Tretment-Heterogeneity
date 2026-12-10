# Treatment Heterogeneity

## Overview

This repository contains R code for identifying prognostic and predictive biomarkers and estimating heterogeneous treatment effects in high-dimensional survival analysis.

The code accompanies the manuscript:

**Sparse Group-Weighted Adaptive Lasso for Prognostic and Predictive Biomarker Selection in High-Dimensional Survival Analysis**

## Simulation Studies

Four simulation scenarios are considered, with a sample size of 1,000 and 2,000 covariates.

| Scenario | Prognostic | Predictive | Overlap | Correlation |
|---|---:|---:|---:|---:|
| 1 | 10 | 10 | 0 | Independent |
| 2 | 15 | 15 | 5 | Independent |
| 3 | 10 | 10 | 0 | AR(1), ρ = 0.7 |
| 4 | 15 | 15 | 5 | AR(1), ρ = 0.7 |

Note: AR(1) means first-order autoregressive correlation structure

## Repository Contents

- `Simulation/`: R scripts for simulation studies and performance evaluation.
- `LICENSE`: Software licensing information.
- `README.md`: Repository documentation.

## Software Requirements

The simulation studies are implemented in R. Core packages can be installed using:

```r
install.packages(c("glmnet", "survival", "Hmisc", "SGL", "MASS"))
```

## Performance Measures

- Concordance index (C-index)
- True positive rate (TPR)
- False positive rate (FPR)
- Treatment recommendation accuracy

## Citation

If you use the code in this repository, please cite the accompanying manuscript.

## Contact

Shih-Ting Huang, Ph.D.  
Department of Bioinformatics and Biostatistics  
University of Louisville

ORCID: 0000-0002-2381-7115

## License

This repository is distributed under the MIT License.
