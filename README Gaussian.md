[README Gaussian.md](https://github.com/user-attachments/files/36295135/README.2.md)
# Gaussian Directed Graphical Model

This R implementation accompanies the manuscript **A Graphical Gibbs Sampling Approach for Joint Missing-Data Imputation and Bayesian Network Structure Learning: An Application to Breast Cancer Data**. The function `DAG()` fits the Gaussian version of the model to continuous data with missing values. It uses predictive mean matching (PMM) from `mice` for initialization, then uses a Gibbs sampler to update missing values, model parameters, and graph structure. The initial PMM imputations are also returned for comparison.

## Installation

Install the required R packages once:

```r
install.packages(c("MASS", "mice"))
```

Save the Gaussian function in `DAG.R` alongside this README, or change the filename in `source()` below.

These MCMC settings illustrate the interface; they are not a recommendation for final inference. Check convergence and Monte Carlo stability for your data.

## Arguments

| Argument | Description |
| --- | --- |
| `XOB` | Numeric data frame or matrix. Rows are observations, columns are continuous variables, and missing entries are coded as `NA`. |
| `simulate` | Total number of Gibbs iterations. |
| `burnin` | Number of initial iterations to discard. Use at least one: edge indicators are not updated in the first iteration. |
| `Break` | Retain every `Break`-th iteration after burn-in. Use a positive integer and ensure `simulate - burnin >= Break`. |
| `b.m` | Prior mean of `beta`, a vector of length `K` (number of columns). |
| `I.B` | Prior precision of `beta`: a positive scalar interpreted as a multiple of the identity, or a symmetric positive-definite `K × K` matrix. Default: `0.00001`. |
| `l.s` | Prior precision for nonzero off-diagonal entries of `L`. Default: `0.1`. |
| `c.s1`, `c.s2` | Shape and rate of the Gamma prior on the conditional precisions. Both default to `1e-6`. |

Use at least two columns. Each variable needs enough observed data for PMM initialization and a positive, finite variance after initialization. The function expects missingness to be present in `XOB`; it does not generate missing entries or evaluate imputation against ground truth.

## Returned values

| Name | Description |
| --- | --- |
| `E.beta` | Posterior mean of the Gaussian mean vector. |
| `E.sig2` | Posterior means of the conditional **precisions**, despite the name `sig2`. |
| `E.L` | Posterior mean of the unit lower-triangular factor `L`. |
| `E.P` | Posterior means of the edge-exclusion probability parameters in the strictly lower triangle. |
| `E.G` | Posterior edge-exclusion probabilities estimated from the retained indicators in the strictly lower triangle. For `i > j`, `1 - E.G[i, j]` estimates the inclusion probability of `j → i`. |
| `Q` | Plug-in precision matrix, `t(E.L) %*% diag(E.sig2) %*% E.L`. It is not the posterior mean of the precision matrix. |
| `Dag` | Estimated adjacency matrix. `Dag[i, j] = 1` denotes `j → i` and is selected when `E.G[i, j] < 0.5`. |
| `Ximp` | Posterior mean imputations from retained Gibbs draws, with `NA` at originally observed positions. |
| `X_mice_imp` | Initial MICE-PMM imputations, also with `NA` at originally observed positions. |

**Column order matters.** The sampler considers edges only from earlier to later columns. Reordering columns changes the candidate graph space. An estimated edge is not, on its own, evidence of causation.

