# CoMMiT inference. The manuscript-consistent setting is alpha = 4 and
# res.debias = TRUE.
CoMMiT_infer <- function(X, y_0, Y_aux, alpha = 4, res.debias = TRUE,
                         alpha.true = NULL, verbose = FALSE) {
  if (!alpha %in% 1:4) {
    stop("alpha must be one of 1, 2, 3, or 4. Use alpha = 4 for the manuscript estimator.")
  }

  X <- as.matrix(X)
  Y_aux <- as.matrix(Y_aux)
  n <- length(y_0)
  p <- ncol(X)
  K <- ncol(Y_aux)

  y_0 <- scale(y_0, center = TRUE, scale = FALSE)
  Y_aux <- scale(Y_aux, center = TRUE, scale = FALSE)

  beta_est.list <- CoMMiT(X, y_0, Y_aux, alpha, alpha.true = alpha.true)
  alpha_est <- beta_est.list$alpha_est
  gamma_est <- beta_est.list$gamma_est
  w_est <- beta_est.list$w_est
  beta_est <- beta_est.list$beta_est
  res <- beta_est.list$res

  C_mat <- diag(p)
  T_vec <- rep(0, p)
  for (j in seq_len(p)) {
    outcome <- X[, j]
    design <- X[, -j, drop = FALSE]
    fit1.lasso.cv <- glmnet::cv.glmnet(
      design, outcome, family = "gaussian", alpha = 1,
      standardize = FALSE, intercept = FALSE, nfolds = 3
    )
    fit1.lasso <- glmnet::glmnet(
      design, outcome, family = "gaussian", alpha = 1,
      lambda = fit1.lasso.cv$lambda.min,
      standardize = FALSE, intercept = FALSE
    )
    node_beta <- as.numeric(fit1.lasso$beta)
    C_mat[j, -j] <- -node_beta
    T_vec[j] <- sum((outcome - design %*% node_beta)^2) / n +
      2 * fit1.lasso.cv$lambda.min * sum(abs(node_beta))
  }
  Theta_est <- diag((1 / T_vec)^2) %*% C_mat

  r_est <- matrix(0, p, K)
  for (j in seq_len(K)) {
    r_est[, j] <- gamma_est[, j] +
      Theta_est %*% t(X) %*% (Y_aux[, j] - X %*% gamma_est[, j]) / n
  }

  if (res.debias) {
    nu <- w_est +
      Theta_est %*% t(X[seq_len(n), ]) %*% (res - X[seq_len(n), ] %*% w_est) / n
    beta_debiased1 <- nu + r_est %*% alpha_est
  } else {
    beta_debiased1 <- w_est + r_est %*% alpha_est
  }

  y0.c <- scale(y_0, center = TRUE, scale = FALSE)
  nlasso_fit <- natural::nlasso_cv(X[seq_len(n), ], y0.c)
  sigma0.1 <- nlasso_fit$sig_obj^2
  if (verbose) {
    message("Sigma 0 = ", sigma0.1)
  }

  p_value1 <- rep(0, p)
  for (j in seq_len(p)) {
    Zj <- X[, j] + X[, -j, drop = FALSE] %*% C_mat[j, -j]
    tau_j_inv <- (t(Zj) %*% X[, j])^2 / sum(as.numeric(Zj)^2)
    p_value1[j] <- 2 * stats::pnorm(
      q = abs(beta_debiased1[j]) / sqrt(sigma0.1) * sqrt(tau_j_inv),
      lower.tail = FALSE
    )
  }

  list(
    beta_debiased1 = beta_debiased1,
    p_value1 = p_value1,
    beta_est = beta_est,
    sigma0 = sigma0.1
  )
}
