[README Ordinal.md](https://github.com/user-attachments/files/36295278/README.Ordinal.md)
# Ordinal Directed Graphical Model

`DAG.ordinal()` is the R implementation of the ordinal model accompanying the manuscript *A Graphical Gibbs Sampling Approach for Joint Missing-Data Imputation and Bayesian Network Structure Learning: An Application to Breast Cancer Data*. It uses a latent Gaussian model to jointly impute missing ordinal responses and estimate a directed acyclic graph (DAG) under a specified variable order. Binary variables are supported as a special case.

## Installation

The script as supplied loads the following R packages:

```r
install.packages(c("MASS", "tmvtnorm", "bayesm", "mice", "readxl", "writexl"))
```

Only `MASS`, `tmvtnorm`, `bayesm`, and `mice` are used by the model. `readxl` and `writexl` are for optional Excel input and output outside the function. The function accepts data directly and does not read or write files.

## Input data

- Supply a numeric data frame or matrix with observations in rows and at least two ordered variables in columns.
- Code the categories of each variable as consecutive integers starting at `1`, in increasing ordinal order. Each column must have at least two observed categories. Code missing entries as `NA` and provide at least one observed entry per row.
- Choose the column order before fitting. The model only considers edges from earlier columns to later columns; changing the order changes the candidate graph space.

## Arguments

| Argument | Description |
| --- | --- |
| `YOB` | Input data with ordinal category codes and missing entries. |
| `simulate` | Total number of Gibbs iterations. |
| `burnin` | Number of initial iterations discarded. Use at least one because the edge indicators are not updated in the first iteration. |
| `Break` | Positive integer specifying the retention interval after burn-in. Ensure `simulate - burnin >= Break` so at least one draw is retained. |
| `b.m` | Prior mean of the latent Gaussian mean vector `beta`. Supply a vector of length `K`, the number of columns. The default `NULL` uses the initial estimates from the univariate probit fits. |
| `I.B` | Prior precision of `beta`: a positive scalar multiplying the identity matrix, or a symmetric positive-definite `K × K` matrix. Default: `0.00001`. |
| `l.s` | Prior precision for nonzero off-diagonal entries of `L`. Default: `0.1`. |

## Model and initialization

The function first uses MICE with logistic regression for binary variables and proportional-odds regression for variables with more than two categories. It then initializes the latent means and cutoffs using univariate probit fits. The Gibbs sampler updates the latent variables, missing categories, cutoffs, latent means, and graph parameters. The conditional precisions of the latent Gaussian model are fixed at one; the first finite cutoff for each variable is held fixed.

## Returned values

`DAG.ordinal()` returns a named list:

| Name | Description |
| --- | --- |
| `E.beta` | Posterior mean of the latent Gaussian mean vector. |
| `E.kappa` | List of posterior mean cutoff vectors, one per variable in input column order, including the boundary values `-Inf` and `Inf`. |
| `E.L` | Posterior mean of the unit lower-triangular factor `L`. |
| `E.P` | Posterior means of the edge-exclusion probability parameters in the strictly lower triangle. |
| `E.G` | Estimated posterior edge-exclusion probabilities in the strictly lower triangle. For `i > j`, `1 - E.G[i, j]` estimates the posterior probability of the edge from `j` to `i`. |
| `Q` | Plug-in latent precision matrix, `t(E.L) %*% E.L`. It is not the posterior mean of the precision matrix. |
| `Dag` | Estimated adjacency matrix. `Dag[i, j] = 1` denotes an edge from `j` to `i`, selected when `E.G[i, j] < 0.5`. |
| `Yimp` | Imputed category codes obtained by rounding the posterior mean category code at each missing entry and restricting it to the variable's valid range. This is not the posterior modal category. |
| `Y_mice_imp` | Imputed category codes from the initial single MICE completion. |
| `time` | Elapsed time for the main Gibbs sampling run and posterior summaries, excluding initialization. |

Both imputation matrices contain values **only at originally missing positions** and retain `NA` elsewhere. They are not completed copies of the input data.
