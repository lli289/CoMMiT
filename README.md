# CoMMiT: Co-informed inference of microbiome-metabolome interactions via transfer learning

R package for CoMMiT and Replication code for paper. 

Use `alpha = 4` and `res.debias = TRUE` for the estimator and inference procedure described in the paper.

## Data Availability

The participant-level CARB data are not publicly available and are not included
in this repository. The public code therefore contains the main CoMMiT
functions, package documentation, and examples and replication scripts based on
simulated data. No real-data files or participant-level analysis scripts are
required to run the examples below.

You can use the code in three ways:

1. Source the standalone R scripts in this folder.
2. Install the lightweight R package in `Code/Package` from GitHub.
3. Run the manuscript replication scripts in `Code/Replicate`.

## Files

| File | Purpose |
| --- | --- |
| `Simdata.R` | Simulation functions for generating a target outcome, informative auxiliaries, and optional unrelated auxiliary outcomes. |
| `CoMMiT.R` | CoMMiT estimation function. |
| `CoMMiTinfer.R` | CoMMiT inference function. |
| `ISelect.R` | Auxiliary selection procedure based on microbial correlation and K-fold CoMMiT prediction MSE. |
| `Package/` | GitHub-installable R package version of the same functions. |
| `Replicate/` | Manuscript replication scripts for simulation, auxiliary-selection, and figure. |

## Repository Structure

```text
Code/
├── CoMMiT.R              # Standalone CoMMiT estimation function
├── CoMMiTinfer.R         # Standalone CoMMiT inference function
├── ISelect.R             # Standalone auxiliary selection function
├── Simdata.R             # Standalone simulation functions
├── README.md             # This guide
├── Package/              # GitHub-installable R package
│   ├── DESCRIPTION
│   ├── NAMESPACE
│   ├── README.md
│   ├── R/
│   │   ├── commit.R
│   │   ├── commit_infer.R
│   │   ├── iselect.R
│   │   └── simdata.R
│   ├── inst/
│   │   └── doc/
│   │       └── CoMMiT-manual.pdf
│   └── man/
│       ├── CoMMiT-package.Rd
│       ├── CoMMiT.Rd
│       ├── CoMMiT_infer.Rd
│       ├── ISelect.Rd
│       ├── sim_data.Rd
│       └── sim_dataV2.Rd
├── Replicate/            # Manuscript replication material
│   ├── BoxplotS4.R
│   ├── SimATLMSES4.R
│   ├── SimCombS4.R
│   ├── SimInferLDPE_RidgeS4.R
│   ├── SimInferS4.R
│   ├── SimInferTransLassoS4.R
│   └── SimMSES4.R
```

## Requirements

Install the required R packages before running the code:

```r
install.packages(c("MASS", "glmnet", "natural"))
```

Some manuscript replication scripts use additional packages:

```r
install.packages(c("ggplot2", "gridExtra", "readr", "hdi"))
```

The competitor simulations may also require packages such as `glmtrans`, depending on which replication script is run.

Then load the package dependencies and source the functions:

```r
library(MASS)
library(glmnet)
library(natural)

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

## Install as an R Package

You can also install the package version directly from the `Package` subdirectory:

```r
install.packages("remotes")
remotes::install_github("lli289/CoMMiT", subdir = "Package")
```

or equivalently:

```r
install.packages("devtools")
devtools::install_github("lli289/CoMMiT", subdir = "Package")
```

Then load CoMMiT:

```r
library(CoMMiT)
```

After `library(CoMMiT)`, the exported functions are available without `source()`:

```r
sim_data()
sim_dataV2()
ISelect()
CoMMiT()
CoMMiT_infer()
```

Each exported function has a standard R help page:

```r
?sim_data
?sim_dataV2
?ISelect
?CoMMiT
?CoMMiT_infer
```

The package also includes a PDF reference manual:

```text
Package/inst/doc/CoMMiT-manual.pdf
```

## Quick Start

The following example simulates data with two informative auxiliary outcomes and ten unrelated auxiliary outcomes. 

```r
library(MASS)
library(glmnet)
library(natural)

source("Simdata.R")
source("CoMMiT.R")
source("CoMMiTinfer.R")
source("ISelect.R")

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
  r0 = 0.2,
  p0 = 0.05,
  K_folds = 5,
  seed = 1,
  cv_rule = "minimum"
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

The manuscript uses `cv_rule = "minimum"`, which selects the nested auxiliary
set with the smallest cross-validated MSE. The optional `cv_rule = "one_se"`
selects the smallest set whose MSE is within one standard error of the minimum.

When using the installed package, the same workflow becomes:

```r
library(CoMMiT)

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

selection <- ISelect(
  dat$X, dat$y0, dat$Y_aux,
  r0 = 0.2, p0 = 0.05,
  cv_rule = "minimum"
)
Y_selected <- dat$Y_aux[, selection$selected_idx, drop = FALSE]

fit <- CoMMiT(dat$X, dat$y0, Y_selected)
infer <- CoMMiT_infer(dat$X, dat$y0, Y_selected)
```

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

## Manuscript Replication

The folder `Replicate/` contains scripts used to reproduce the manuscript simulation results. These files are intended as replication materials. For routine use, install the package in `Package/` or source the four standalone functions in the main `Code/` folder.

The main replication scripts are:

| Script | Purpose |
| --- | --- |
| `Replicate/SimMSES4.R` | Simulation study for prediction MSE of CoMMiT and competing methods. |
| `Replicate/SimATLMSES4.R` | AngleTL MSE simulation, separated file. |
| `Replicate/SimInferS4.R` | CoMMiT type-I error and power simulation. |
| `Replicate/SimInferLDPE_RidgeS4.R` | LDPE and ridge inference comparison. |
| `Replicate/SimInferTransLassoS4.R` | Trans-Lasso inference comparison. |
| `Replicate/SimCombS4.R` | Auxiliary-combination experiment with two informative auxiliaries and ten uninformative auxiliaries. |
| `Replicate/BoxplotS4.R` | Figure-generation script for combining simulation outputs into four panel side-by-side boxplots. |

For example, run these commands from the project root that contains the `Code/` folder. The replication scripts call `setwd("Code")`. Ensure your working directory is set up correctly.

```bash
Rscript Code/Replicate/SimMSES4.R
Rscript Code/Replicate/SimInferS4.R
Rscript Code/Replicate/SimCombS4.R
```

The replication scripts write CSV outputs to `Results/` and figures to `Plots/`, relative to the working directory used by the script. Ensure the two folders exist before running the scripts.

## Running on an HPC or Cluster

A typical cluster driver script can source the code and run one simulation setting:

```r
library(MASS)
library(glmnet)
library(natural)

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

## Reproducibility 

1. Set a seed before each simulation.

2. For large simulation studies, you may want to save the parameters along with the results:

```r
params <- list(n = 100, p = 300, s = 5, n_uninformative = 10)
saveRDS(list(params = params, fit = fit, infer = infer), "result.rds")
```

## Citation

If you use this code, please cite:

Li, L., Ye, C., Randolph, T., Hullar, M., Lampe, J., Neuhouser, M., Raftery, D., & Wang, Y. (2025). CoMMiT: Co-informed inference of microbiome-metabolome interactions via transfer learning. arXiv:2506.24013. 
