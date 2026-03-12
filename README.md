# High-Dimensional Regression on Riboflavin Production Data

> **Language:** R · **Methods:** PCR, PLS, Ridge, Lasso, Multi-Split Inference · **Dataset:** `riboflavin` (public, `hdi` package)

## Overview

This project analyses a classic **high-dimensional genomics regression problem**: predicting the log-transformed riboflavin (Vitamin B₂) production rate of *Bacillus subtilis* from the log-expression levels of 4088 genes measured across 71 bacterial samples.

Because the number of predictors **p = 4088 vastly exceeds** the number of observations **n = 71**, standard Ordinary Least Squares (OLS) is mathematically infeasible — the design matrix is rank-deficient and non-invertible. This analysis explores three principled strategies for handling such high-dimensional data.

## Problem Setting

| Property | Value |
|----------|-------|
| Observations (n) | 71 |
| Predictors (p) | 4,088 gene expression levels |
| Response (y) | Log riboflavin production rate |
| Challenge | p ≫ n — OLS undefined, severe multicollinearity |

## Methodology

### Goal 1 — Dimension Reduction

**Principal Component Regression (PCR)** and **Partial Least Squares (PLS)** compress the 4088 genes into a small set of latent components, making regression feasible:

- PCR components are chosen to maximise variance in X (unsupervised).
- PLS components are chosen to maximise covariance between X and y (supervised), resulting in fewer components needed for the same predictive performance.
- The optimal number of components M is selected via **10-fold cross-validation** — chosen over LOOCV for its lower variance in error estimates given the small sample size.

### Goal 2 — Regularisation

**Ridge Regression** (L₂ penalty) and **Lasso Regression** (L₁ penalty) fit all 4088 predictors simultaneously but constrain coefficient magnitudes:

- Ridge shrinks all coefficients toward zero continuously — good for correlated predictors.
- Lasso drives some coefficients to exactly zero, achieving **variable selection** and identifying a sparse subset of potentially relevant genes.
- Optimal penalty λ is selected via cross-validated MSE.

### Goal 3 — Post-Selection Inference

Selecting variables with Lasso and then testing them with standard t-tests leads to **inflated false-positive rates** (double-dipping / data snooping). This goal applies **Multi-Split Inference** (Dezeure et al., 2015):

1. Randomly split observations: one half for Lasso selection, the other for OLS inference.
2. Repeat B = 100 times to eliminate the instability of a single split.
3. Aggregate p-values with a correction that controls the **Familywise Error Rate (FWER)**.

## Key Results

| Method | Optimal Parameter | Test MSE |
|--------|------------------|----------|
| PCR | See analysis output | See analysis output |
| PLS | See analysis output | See analysis output |
| Ridge | See analysis output | See analysis output |
| Lasso | See analysis output | See analysis output |

> Run `analysis.Rmd` to reproduce all results and figures.

## Repository Structure

```
project-1-high-dimensional-regression/
├── analysis.Rmd      # Main analysis — renders to HTML or PDF
└── README.md         # This file
```

The dataset is loaded directly from the `hdi` R package — no separate data download is needed.

## How to Run

### Prerequisites

```r
install.packages(c("hdi", "glmnet", "pls", "knitr", "rmarkdown"))
```

### Render the report

```r
rmarkdown::render("analysis.Rmd")          # produces analysis.html
# or
rmarkdown::render("analysis.Rmd", output_format = "pdf_document")
```

> **Note on Goal 3:** Multi-split runs B = 100 iterations and takes approximately 20–30 seconds. Set `cache=TRUE` in the chunk options (already set) to avoid re-running on every knit.

## Skills Demonstrated

- High-dimensional statistics (p ≫ n regime)
- Cross-validation strategy and bias-variance trade-off analysis
- Regularisation path interpretation (Ridge trace, Lasso shrinkage)
- Post-selection inference and multiple-testing correction (FWER)
- Prediction vs. inference distinction in statistical modelling
- R programming: `glmnet`, `pls`, `hdi`, `knitr`

## References

1. James, G., Witten, D., Hastie, T., & Tibshirani, R. (2013). *An Introduction to Statistical Learning*. Springer.
2. Dezeure, R., Bühlmann, P., Meier, L., & Meinshausen, N. (2015). High-dimensional inference: Confidence intervals, p-values and R-Software `hdi`. *Statistical Science*, 30(4), 533–558.
3. Bühlmann, P. & van de Geer, S. (2011). *Statistics for High-Dimensional Data*. Springer.
