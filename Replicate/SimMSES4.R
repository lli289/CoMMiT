# SimMSES4.R
# Purpose  : MSE of CoMMiT and other methods under different sigma0 values. 
#            Section 4 Figure 3 A and B. AngleTL is very slow so is running 
#            separately.
#
# Methods  : Lasso, Ridge, CoMMiT, Trans-Lasso  
# Settings : p=300, theta1=0.3, s=20, rho=0.3, sigma1=sigma2=0.1
#            theta2 in {0, 0.2}, n in {100, 150, 200}. 
#            Only n = {100, 200} for MSE are plotted in the mansucript.
#            sigma0 in {0.2, 1, 2}
#
# Outputs  : For each sigma0 and n value, one CSV file: Sd123MSE_n{n}_sigma0_{sigma0}.csv
#            Columns: Lasso.0, Ridge.0, CoMMiT.0, Trans-Lasso.0,
#                     Lasso.02, Ridge.02, CoMMiT.02, Trans-Lasso.02
#            Rows: 100 replications


setwd("Code")
output_dir <- "../Results"
source("Simdata.R")
source("CoMMiT.R")

personal_lib <- file.path(Sys.getenv("HOME"), "R", "library")
dir.create(personal_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(personal_lib, .libPaths()))

# Load Libraries 
library(glmnet)
library(glmtrans)
library(glmnet)
library(MASS)
library(parallel)

# Global parameters 
p      <- 300
theta1 <- 0.3
s      <- 20
rho    <- 0.3
sigma1 <- 0.1
sigma2 <- 0.1

# Sigma_0 values
sigma0_values <- c(0.2, 1, 2)

# Sample sizes for MSE comparison
n_values <- c(100, 150, 200)

# Theta2 values
theta2_values <- c(0, 0.2)

# Number of simulations per scenario
n_sim <- 100

# Number of cores
slurm_cpus <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))
n_cores <- if (!is.na(slurm_cpus) && slurm_cpus > 0L) slurm_cpus else max(1L, detectCores() - 1L)

# Other methods (5-fold CV for prediction MSE)

# Lasso
sim_lasso <- function(rep = 1, sigma0, n, theta2, nfolds_outer = 5) {
  mse_vec <- numeric(rep)
  for (m in 1:rep) {
    data     <- sim_data(n, p, s, rho, theta1, theta2, sigma0, sigma1, sigma2)
    X        <- data$X
    y0       <- as.numeric(data$y0)
    fold_ids <- sample(rep(seq_len(nfolds_outer),
                           ceiling(n / nfolds_outer))[seq_len(n)])
    se <- numeric(n)
    for (k in seq_len(nfolds_outer)) {
      tr <- which(fold_ids != k)
      te <- which(fold_ids == k)
      fit.cv <- cv.glmnet(X[tr, ], y0[tr], family = "gaussian", alpha = 1,
                          nfolds = 3, standardize = FALSE)
      fit    <- glmnet(X[tr, ], y0[tr], family = "gaussian", alpha = 1,
                       lambda = fit.cv$lambda.min, standardize = FALSE)
      se[te] <- (y0[te] - predict(fit, newx = X[te, , drop = FALSE],
                                   s = fit.cv$lambda.min))^2
    }
    mse_vec[m] <- mean(se)
  }
  mse_vec
}

# Ridge
sim_ridge <- function(rep = 1, sigma0, n, theta2, nfolds_outer = 5) {
  mse_vec <- numeric(rep)
  for (m in 1:rep) {
    data     <- sim_data(n, p, s, rho, theta1, theta2, sigma0, sigma1, sigma2)
    X        <- data$X
    y0       <- as.numeric(data$y0)
    fold_ids <- sample(rep(seq_len(nfolds_outer),
                           ceiling(n / nfolds_outer))[seq_len(n)])
    se <- numeric(n)
    for (k in seq_len(nfolds_outer)) {
      tr <- which(fold_ids != k)
      te <- which(fold_ids == k)
      fit.cv <- cv.glmnet(X[tr, ], y0[tr], family = "gaussian", alpha = 0,
                          nfolds = 3, standardize = FALSE)
      fit    <- glmnet(X[tr, ], y0[tr], family = "gaussian", alpha = 0,
                       lambda = fit.cv$lambda.min, standardize = FALSE)
      se[te] <- (y0[te] - predict(fit, newx = X[te, , drop = FALSE],
                                   s = fit.cv$lambda.min))^2
    }
    mse_vec[m] <- mean(se)
  }
  mse_vec
}

# Trans-Lasso
sim_trans_b <- function(rep = 1, sigma0, n, theta2, nfolds_outer = 5) {
  mse_vec <- numeric(rep)
  for (m in 1:rep) {
    data     <- sim_data(n, p, s, rho, theta1, theta2, sigma0, sigma1, sigma2)
    X        <- data$X
    y0       <- as.numeric(data$y0)
    y1       <- as.numeric(data$y1)
    y2       <- as.numeric(data$y2)
    fold_ids <- sample(rep(seq_len(nfolds_outer),
                           ceiling(n / nfolds_outer))[seq_len(n)])
    se <- numeric(n)
    for (k in seq_len(nfolds_outer)) {
      tr <- which(fold_ids != k)
      te <- which(fold_ids == k)
      out <- glmtrans(
        target = list(x = X[tr, ], y = y0[tr]),
        source = list(
          list(x = X[tr, ], y = y1[tr]),
          list(x = X[tr, ], y = y2[tr])
        ),
        family = "gaussian", standardize = FALSE, nfolds = 3
      )
      pred   <- X[te, ] %*% as.matrix(out$beta[-1]) + out$beta[1]
      se[te] <- (y0[te] - pred)^2
    }
    mse_vec[m] <- mean(se)
  }
  mse_vec
}

# CoMMiT Estimation
sim_commit_b <- function(rep = 1, sigma0, n, theta2, nfolds_outer = 5) {
  mse_vec <- numeric(rep)
  for (m in 1:rep) {
    data     <- sim_data(n, p, s, rho, theta1, theta2, sigma0, sigma1, sigma2)
    X        <- data$X
    y0       <- as.numeric(data$y0)
    y1       <- data$y1
    y2       <- data$y2
    fold_ids <- sample(rep(seq_len(nfolds_outer),
                           ceiling(n / nfolds_outer))[seq_len(n)])
    se <- numeric(n)
    for (k in seq_len(nfolds_outer)) {
      tr <- which(fold_ids != k)
      te <- which(fold_ids == k)
      out <- CoMMiT(X = X[tr, ], y_0 = y0[tr], Y_aux = cbind(y1, y2)[tr, ], alpha = 4)
      pred <- X[te, ] %*% out$beta_est + out$intercept_est
      se[te] <- (y0[te] - pred)^2
    }
    mse_vec[m] <- mean(se)
  }
  mse_vec
}

# Main function to run one scenario of MSE simulation for all methods, returning a data.frame of results
run_mse_scenario <- function(n, theta2, sigma0,
                              n_sim   = 100,
                              n_cores = 1,
                              seed    = 123) {
  cat(sprintf("  MSE: n=%d | theta2=%.1f | sigma0=%.1f | cores=%d\n",
              n, theta2, sigma0, n_cores))

  set.seed(seed, kind = "L'Ecuyer-CMRG")

  rl  <- mclapply(rep(1L, n_sim),
                  FUN = function(r) sim_lasso(r, sigma0 = sigma0, n = n, theta2 = theta2),
                  mc.set.seed = TRUE, mc.cores = n_cores)

  rr  <- mclapply(rep(1L, n_sim),
                  FUN = function(r) sim_ridge(r, sigma0 = sigma0, n = n, theta2 = theta2),
                  mc.set.seed = TRUE, mc.cores = n_cores)

  rcb <- mclapply(rep(1L, n_sim),
                  FUN = function(r) sim_commit_b(r, sigma0 = sigma0, n = n, theta2 = theta2),
                  mc.set.seed = TRUE, mc.cores = n_cores)

  rtb <- mclapply(rep(1L, n_sim),
                  FUN = function(r) sim_trans_b(r, sigma0 = sigma0, n = n, theta2 = theta2),
                  mc.set.seed = TRUE, mc.cores = n_cores)

  data.frame(
    Lasso        = unlist(rl),
    Ridge        = unlist(rr),
    CoMMiT       = unlist(rcb),
    Trans_Lasso  = unlist(rtb)
  )
}

# MAIN LOOP

for (s0 in sigma0_values) {
  for (n_val in n_values) {

    # theta2 = 0
    df_t0 <- run_mse_scenario(n = n_val, theta2 = 0, sigma0 = s0,
                               n_sim = n_sim, n_cores = n_cores)

    # theta2 = 0.2
    df_t02 <- run_mse_scenario(n = n_val, theta2 = 0.2, sigma0 = s0,
                                n_sim = n_sim, n_cores = n_cores)

    df_out <- data.frame(
      Lasso.0        = df_t0$Lasso,
      Ridge.0        = df_t0$Ridge,
      CoMMiT.0       = df_t0$CoMMiT,
      `Trans-Lasso.0`  = df_t0$Trans_Lasso,
      Lasso.02       = df_t02$Lasso,
      Ridge.02       = df_t02$Ridge,
      CoMMiT.02      = df_t02$CoMMiT,
      `Trans-Lasso.02` = df_t02$Trans_Lasso,
      check.names = FALSE
    )

    fname <- file.path(output_dir,
                       sprintf("Sd123MSE_n%d_sigma0_%.1f.csv", n_val, s0))
    write.csv(df_out, fname, row.names = FALSE)
  }
}
