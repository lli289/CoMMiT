# CoMMiT R Package

R package version of the CoMMiT code. 

## Install From GitHub

You can install the package with:

```r
install.packages("remotes")
remotes::install_github("lli289/CoMMiT", subdir = "Package")
```

or equivalently:

```r
install.packages("devtools")
devtools::install_github("lli289/CoMMiT", subdir = "Package")
```

Then load it:

```r
library(CoMMiT)
```

## Quick Example

```r
library(CoMMiT)

set.seed(1)

dat <- sim_dataV2(
  n = 100,
  p = 300,
  s = 5,
  rho = 0.3,
  theta1 = 0.5,
  theta2 = 0.4,
  sigma0 = 1,
  sigma1 = 1,
  sigma2 = 1,
  n_uninformative = 10,
  sigma_uninformative = rep(1, 10)
)

selection <- ISelect(
  X = dat$X,
  y0 = dat$y0,
  Y_pool = dat$Y_aux,
  r0 = 0.1,
  p0 = 0.05,
  K_folds = 5,
  seed = 1
)

Y_selected <- dat$Y_aux[, selection$selected_idx, drop = FALSE]

fit <- CoMMiT(dat$X, dat$y0, Y_selected)
infer <- CoMMiT_infer(dat$X, dat$y0, Y_selected)
```

Use `alpha = 4` and `res.debias = TRUE` for the manuscript-consistent estimator and inference procedure. These are the package defaults.

## Function Help

Each exported function has a standard R help page with arguments, returned
values, details, and examples:

```r
?sim_data
?sim_dataV2
?ISelect
?CoMMiT
?CoMMiT_infer
```

A PDF reference manual is also included at:

```text
inst/doc/CoMMiT-manual.pdf
```