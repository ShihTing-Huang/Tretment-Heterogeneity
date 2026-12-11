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

### Correlation Structure

The covariates are generated from a multivariate normal 
distribution,

$$
\mathbf{x}_i \sim N_p(\mathbf{0},\boldsymbol{\Sigma}),
\quad i=1,\ldots,n,
$$

where $p=2000$ and the covariance matrix 
$\boldsymbol{\Sigma}$ is partitioned into 20 equally 
sized blocks, each containing 100 covariates.

The covariance matrix has a block-diagonal structure:

$$
\boldsymbol{\Sigma} =
\mathrm{diag}
\left(
\boldsymbol{\Sigma}_1,
\boldsymbol{\Sigma}_2,
\ldots,
\boldsymbol{\Sigma}_{20}
\right).
$$

Within each block, the covariance matrix follows a 
first-order autoregressive (AR(1)) correlation structure:

$$
(\boldsymbol{\Sigma}_b)_{jk}=
\rho^{|j-k|},
\quad j,k=1,\ldots,100,
\quad b=1,\ldots,20.
$$

We consider two correlation settings:

- **Independent:** $\rho=0$.
- **Correlated:** $\rho=0.7$.

Covariates within the same block are correlated according 
to the AR(1) structure, whereas covariates belonging to 
different blocks are independent.

## Repository Contents

- `Simulation.R`: R scripts for simulation studies and performance evaluation.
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
Assistant Professsor
Department of Bioinformatics and Biostatistics  
University of Louisville

Michael Sekula, Ph.D. 
Assistant Professsor
Department of Bioinformatics and Biostatistics  
University of Louisville

Maiying Kong, Ph.D. 
Professor
Department of Bioinformatics and Biostatistics  
University of Louisville

## License

This repository is distributed under the MIT License.
