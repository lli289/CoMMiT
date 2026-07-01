# SimATLMSES4.R
# Purpose  : MSE of AngleTL under different sigma0 values. 
#            Section 4 Figure 3 A and B. 

# Method   : AngleTL 
# Settings : p=300, theta1=0.3, s=20, rho=0.3, sigma1=sigma2=0.1
#            theta2 in {0, 0.2}, n in {100, 150, 200}. 
#            Only n = {100, 200} for MSE are plotted in the mansucript.
#            sigma0 in {0.2, 1, 2}
#
# Outputs  : For each sigma0 and n value: Sd123ATLMSE_n{n}_sigma0_{sigma0}.csv
#            Columns: AngleTL.0, AngleTL.02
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
library(MASS)
library(parallel)

# Pure R implementation of ridge_closed_form_result
ridge_closed_form_result <- function(x, y, lam, w, eta, x_val, y_val, standard) {
  n <- nrow(x)
  p <- ncol(x)
  I_p <- diag(p)

  if (n > p) {
    XtX <- crossprod(x) + n * lam * I_p
    if (standard) {
      beta_est <- solve(XtX, crossprod(x, y))
    } else {
      w_vector <- as.numeric(w)
      beta_est <- solve(XtX, crossprod(x, y) + n * eta * w_vector)
    }
  } else {
    sv <- svd(x, nu = n, nv = p)
    d  <- sv$d
    U  <- sv$u
    V  <- sv$v[, seq_along(d), drop = FALSE]

    d_inv1 <- d / (d^2 + n * lam)          # for Sigma1_inv
    d_inv2 <- 1 / (d^2 + n * lam)          # for Sigma2_inv

    if (standard) {
      beta_est <- V %*% (d_inv1 * crossprod(U, y))
    } else {
      w_vector <- as.numeric(w)
      VVt <- tcrossprod(V)
      tmp <- V %*% (d_inv2 * crossprod(V, w_vector)) +
             (diag(p) - VVt) %*% w_vector / (n * lam)
      beta_est <- V %*% (d_inv1 * crossprod(U, y)) + n * eta * tmp
    }
  }

  predictions <- x_val %*% beta_est
  metric <- mean((predictions - y_val)^2)
  list(beta = beta_est, metric = metric)
}

# AngleTL helper functions 

train_test_split <- function(x, y, size) {
  n <- length(y)
  train <- sample(1:n, size * n)
  test  <- setdiff(1:n, train)
  list(x_train = x[train, ], y_train = y[train],
       x_test  = x[test, ],  y_test  = y[test])
}

CV_ridge_2D <- function(x_train, y_train, w, rho, var) {
  num <- as.integer(nrow(x_train) / 3)
  ss  <- c(rep(1, num), rep(2, num), rep(3, nrow(x_train) - 2 * num))
  ss  <- sample(ss)

  # Determine response type
  response_type <- ifelse(length(unique(y_train)) == 2, "binary", "continuous")
  family_type   <- ifelse(response_type == "binary", "binomial", "gaussian")

  # Define theoretical optimal lambda & eta
  opt_lam <- 1 / (nrow(x_train) * var[1] * (1 - rho^2))
  opt_eta <- rho * opt_lam * sqrt(var[1] / var[2])

  eta_2D_grid <- seq(as.numeric(opt_eta) / 10,
                     as.numeric(opt_eta) * 1000, length.out = 10)

  # Use glmnet to choose lambda candidates
  cv_fit <- cv.glmnet(x_train, y_train, alpha = 0.02,
                      family = family_type, standardize = FALSE)
  lam_2D_grid <- sort(cv_fit$lambda[1:5], decreasing = TRUE)

  best_metric <- if (response_type == "binary") 0 else Inf
  best_lambda <- NULL
  best_eta    <- NULL
  best_beta   <- NULL

  for (lambda in lam_2D_grid) {
    for (eta in eta_2D_grid) {
      metrics_fold <- numeric(3)
      for (k in 1:3) {
        x     <- x_train[ss != k, ]
        y     <- y_train[ss != k]
        x_val <- x_train[ss == k, ]
        y_val <- y_train[ss == k]
        fit   <- ridge_closed_form_result(x, y, lambda, w, eta,
                                          x_val, y_val, standard = FALSE)
        metrics_fold[k] <- fit$metric
      }
      avg_metric <- mean(metrics_fold)
      if ((response_type == "binary"     && avg_metric > best_metric) ||
          (response_type == "continuous" && avg_metric < best_metric)) {
        best_metric <- avg_metric
        best_lambda <- lambda
        best_eta    <- eta
        best_beta   <- fit$beta
      }
    }
  }

  # Refit on whole training set
  fit_final  <- ridge_closed_form_result(x_train, y_train, best_lambda, w,
                                         best_eta, x_train, y_train,
                                         standard = FALSE)
  list(best_lambda = best_lambda,
       best_eta    = best_eta,
       best_beta   = fit_final$beta,
       best_metric = fit_final$metric)
}

angleTL <- function(X, y, w.src) {
  family_type <- ifelse(length(unique(y)) == 2, "binomial", "gaussian")

  if (!(is.matrix(w.src) || is.vector(w.src)))
    stop("w.src must be a numeric matrix or vector.")
  if (!is.numeric(w.src))
    stop("w.src must be numeric.")
  if (is.vector(w.src))
    w.src <- matrix(w.src, ncol = 1)

  if (ncol(w.src) != 1) {
    w.src_unit <- apply(w.src, 2, function(x) x / sqrt(sum(x^2)))
    B <- X %*% w.src_unit
    G <- cor(B)
    w_weight <- (eigen(G)$vectors[, 1])^2
    w.src <- w.src_unit %*% w_weight
  } else {
    w.src <- w.src[, 1]
  }

  glm.tar <- glmnet(X, y, family = family_type, alpha = 0)
  beta    <- predict(glm.tar, s = 0.05, type = "coefficients")[-1]
  v       <- c(var(beta), var(w.src))
  rho_val <- cor(beta, w.src)

  xy_split <- train_test_split(X, y, size = 0.6)
  fit_cv   <- CV_ridge_2D(xy_split$x_train, xy_split$y_train,
                           w = w.src, rho = rho_val, var = v)

  list(beta = fit_cv$best_beta,
       lam  = fit_cv$best_lambda,
       eta  = fit_cv$best_eta)
}

# Global parameters (same as Simulation_CoMMiT_SNR.R)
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

slurm_cpus <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))
n_cores <- if (!is.na(slurm_cpus) && slurm_cpus > 0L) slurm_cpus else max(1L, detectCores() - 1L)

# AngleTL
sim_angletl_b <- function(rep = 1, sigma0, n, theta2, nfolds_outer = 5) {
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
      # Step 1: get gamma_est from CoMMiT as source weights
      out <- CoMMiT(X = X[tr, ], y_0 = y0[tr], Y_aux = cbind(y1, y2)[tr, ], alpha = 4)
      gammaest <- out$gamma_est
      # Step 2: only keep non-zero source columns
      w_src <- as.matrix(gammaest[, colSums(gammaest) != 0, drop = FALSE])
      # Step 3: AngleTL
      angTL   <- angleTL(X = X[tr, ], y = y0[tr], w.src = w_src)
      betaest <- angTL$beta
      # Step 4: predict
      pred   <- X[te, ] %*% betaest
      se[te] <- (y0[te] - pred)^2
    }
    mse_vec[m] <- mean(se)
  }
  mse_vec
}

# MAIN LOOP

for (s0 in sigma0_values) {
  for (n_val in n_values) {
    set.seed(123, kind = "L'Ecuyer-CMRG")

    # theta2 = 0
    r_t0  <- mclapply(rep(1L, n_sim), 
                    FUN = function(r) sim_angletl_b(r, sigma0 = s0,
                    n = n_val, theta2 = 0), mc.set.seed = TRUE, mc.cores = n_cores)
    mse_t0 <- unlist(r_t0)

    # theta2 = 0.2
    r_t02 <- mclapply(rep(1L, n_sim), 
                    FUN = function(r) sim_angletl_b(r, sigma0 = s0,
                    n = n_val, theta2 = 0.2), mc.set.seed = TRUE, mc.cores = n_cores)
    mse_t02 <- unlist(r_t02)

    df_out <- data.frame(
      AngleTL.0  = mse_t0,
      AngleTL.02 = mse_t02
    )

    fname <- file.path(output_dir,
                       sprintf("Sd123ATLMSE_n%d_sigma0_%.1f.csv", n_val, s0))
    write.csv(df_out, fname, row.names = FALSE)
  }
}
