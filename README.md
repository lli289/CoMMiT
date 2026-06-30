# CoMMiT Co-informed inference of microbiome-metabolome interactions via transfer learning

This folder contains R code for simulating microbiome-metabolome regression settings and running CoMMiT, a co-informed transfer learning method for estimating and testing microbiome-metabolome associations.

The code is organized to match the manuscript implementation: use `alpha = 4` and `res.debias = TRUE` for the estimator and inference procedure described in the paper.

## Files

| File | Purpose |
| --- | --- |
| `Simdata.R` | Simulation functions for generating a target outcome, informative auxiliaries, and optional unrelated auxiliary outcomes. |
| `CoMMiT.R` | CoMMiT estimation function. |
| `CoMMiTinfer.R` | CoMMiT inference function. |
| `ISelect.R` | Auxiliary selection procedure based on microbial correlation and K-fold CoMMiT prediction MSE. |

## Requirements

Install the required R packages before running the code:

```r
install.packages(c("MASS", "glmnet"))
```

Then load the package dependencies and source the functions:

```r
library(MASS)
library(glmnet)

source("Simdata.R")
source("CoMMiT.R")
source("CoMMiTinfer.R")
source("ISelect.R")
```

If you run scripts from a parent directory, use the folder prefix:

```r
source("Code/Simdata.R")
source("Code/CoMMiT.R")
source("Code/CoMMiTinfer.R")
source("Code/ISelect.R")
```

## Quick Start

The following example simulates data with two informative auxiliary outcomes and ten unrelated auxiliary outcomes. 

```r
library(MASS)
library(glmnet)

source("Simdata.R")
source("CoMMiT.R")
source("CoMMiTinfer.R")

set.seed(1)

dat <- sim_dataV2(
  n = 100,
  p = 200,
  s = 5,
  rho = 0.3,
  theta1 = 0.5,
  theta2 = 0.2,
  sigma0 = 1,
  sigma1 = 1,
  sigma2 = 1,
  n_uninformative = 10,
  sigma_uninformative = rep(1, 10)
)

X <- dat$X
y_0 <- dat$y0
Y_aux <- dat$Y_aux
```

In this example, `Y_aux` contains twelve candidate auxiliary outcomes:

```r
colnames(Y_aux)
# "y1" "y2" "y3" ... "y12"
```

Here, `y1` and `y2` are informative auxiliaries, while `y3` through `y12` are unrelated by construction.

## Select Auxiliary Outcomes

We propose a data-driven procedure to choose an informative auxiliary set from a larger candidate pool. The function `ISelect()` implements that procedure:

```r
selection <- ISelect(
  X = X,
  y0 = y_0,
  Y_pool = Y_aux,
  r0 = 0.1,
  p0 = 0.05,
  K_folds = 5,
  seed = 1
)

selection$selected_names
selection$mse_cv
```

The selected auxiliary matrix can then be passed to CoMMiT:

```r
Y_selected <- Y_aux[, selection$selected_idx, drop = FALSE]

fit <- CoMMiT(
  X = X,
  y_0 = y_0,
  Y_aux = Y_selected
)
```

If no candidate passes the screening thresholds, `ISelect()` returns an empty selected set. In that case, loosen `r0` or `p0`, or use external biological knowledge to define the candidate pool.

## Run CoMMiT Estimation

For the manuscript-consistent estimator, use the default `alpha = 4`:

```r
fit <- CoMMiT(
  X = X,
  y_0 = y_0,
  Y_aux = Y_aux
)

beta_hat <- fit$beta_est
alpha_hat <- fit$alpha_est
```

## Run CoMMiT Inference

For manuscript-consistent inference, use the default `res.debias = TRUE`. 

```r
infer <- CoMMiT_infer(
  X = X,
  y_0 = y_0,
  Y_aux = Y_aux
)

beta_debiased <- infer$beta_debiased1
p_values <- infer$p_value1
sigma0_hat <- infer$sigma0
```

## Important Settings

Use these settings for results consistent with the manuscript:

```r
alpha = 4
res.debias = TRUE
```

For all settings with alpha $<$ 4, the sparse residual component is estimated by lasso. The settings differ only in how the auxiliary weights are obtained. Other `alpha` settings are retained only for sensitivity checks:

| Setting | Meaning |
| --- | --- |
| `alpha = 1` | Estimate auxiliary weights using predicted auxiliary outcomes, then estimate the residual by lasso. |
| `alpha = 2` | Estimate auxiliary weights using observed auxiliary outcomes, then estimate the residual by lasso. |
| `alpha = 3` | Uses the true auxiliary weights (`alpha.true`), then estimates the residual using lasso.|
| `alpha = 4` | Manuscript estimator. Jointly estimates auxiliary weights and sparse residual component. |

## Simulation Notes

The function `sim_dataV2()` can generate many unrelated auxiliary outcomes:

```r
dat <- sim_dataV2(
  n = 100,
  p = 200,
  s = 5,
  rho = 0.3,
  theta1 = 0.5,
  theta2 = 0.2,
  sigma0 = 1,
  sigma1 = 1,
  sigma2 = 1,
  n_uninformative = 10,
  sigma_uninformative = 1
)
```

When using unrelated auxiliaries, make sure:

```r
p >= (5 + n_uninformative) * s
```
For example, with `n_uninformative = 10` and `s = 5`, use `p >= 75`.

## Running on an HPC or Cluster

A typical cluster driver script can source the code and run one simulation setting:

```r
library(MASS)
library(glmnet)

source("Code/Simdata.R")
source("Code/CoMMiT.R")
source("Code/CoMMiTinfer.R")
source("Code/ISelect.R")

set.seed(2026)

dat <- sim_dataV2(
  n = 100,
  p = 200,
  s = 5,
  rho = 0.3,
  theta1 = 0.5,
  theta2 = 0.2,
  sigma0 = 1,
  sigma1 = 1,
  sigma2 = 1,
  n_uninformative = 10,
  sigma_uninformative = rep(1, 10)
)

fit <- CoMMiT(dat$X, dat$y0, dat$Y_aux)
infer <- CoMMiT_infer(dat$X, dat$y0, dat$Y_aux)

saveRDS(
  list(fit = fit, infer = infer),
  file = "commit_sim_result.rds"
)
```

Run the script with:

```bash
Rscript run_simulation.R
```

## Reproducibility Tips

Set a seed before each simulation:

```r
set.seed(1)
```

For large simulation studies, save the parameters along with the results:

```r
params <- list(n = 100, p = 300, s = 5, n_uninformative = 10)
saveRDS(list(params = params, fit = fit, infer = infer), "result.rds")
```

## Citation

If you use this code, please cite:

Li, L., Ye, C., Randolph, T., Hullar, M., Lampe, J., Neuhouser, M., Raftery, D., & Wang, Y. (2025). CoMMiT: Co-informed inference of microbiome-metabolome interactions via transfer learning. arXiv:2506.24013. 

