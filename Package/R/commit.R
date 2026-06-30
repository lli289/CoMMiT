# CoMMiT estimation. The manuscript-consistent setting is alpha = 4.
CoMMiT <- function(X, y_0, Y_aux, alpha = 4, alpha.true = NULL) {
  if (!alpha %in% 1:4) {
    stop("alpha must be one of 1, 2, 3, or 4. Use alpha = 4 for the manuscript estimator.")
  }
  if (alpha == 3 && is.null(alpha.true)) {
    stop("alpha.true must be supplied when alpha = 3.")
  }

  X <- as.matrix(X)
  Y_aux <- as.matrix(Y_aux)
  n <- length(y_0)
  p <- ncol(X)
  K <- ncol(Y_aux)

  y_0 <- scale(y_0, center = TRUE, scale = FALSE)
  Y_aux <- scale(Y_aux, center = TRUE, scale = FALSE)

  gamma_est <- matrix(0, p, K)
  for (j in seq_len(K)) {
    fit1.lasso.cv <- glmnet::cv.glmnet(
      X, Y_aux[, j], family = "gaussian", alpha = 1,
      standardize = FALSE, intercept = FALSE, nfolds = 3
    )
    fit1.lasso <- glmnet::glmnet(
      X, Y_aux[, j], family = "gaussian", alpha = 1,
      lambda = fit1.lasso.cv$lambda.min,
      standardize = FALSE, intercept = FALSE
    )
    gamma_est[, j] <- as.numeric(fit1.lasso$beta)
  }

  Y_aux_pred <- X %*% gamma_est

  if (alpha == 1) {
    fit1 <- stats::lm(y_0 ~ -1 + Y_aux_pred[seq_len(n), ])
    alpha_est <- fit1$coef
    res <- fit1$res
  }

  if (alpha == 2) {
    fit1 <- stats::lm(y_0 ~ -1 + Y_aux[seq_len(n), ])
    alpha_est <- fit1$coef
    res <- fit1$res
  }

  if (alpha == 3) {
    alpha_est <- alpha.true
    res <- y_0 - as.matrix(Y_aux[seq_len(n), ]) %*% alpha_est
  }

  if (alpha < 4) {
    fit.res.cv <- glmnet::cv.glmnet(
      X[seq_len(n), ], res, family = "gaussian", alpha = 1,
      standardize = FALSE, intercept = FALSE, nfolds = 3
    )
    fit.res.lasso <- glmnet::glmnet(
      X[seq_len(n), ], res, family = "gaussian", alpha = 1,
      lambda = fit.res.cv$lambda.min,
      standardize = FALSE, intercept = FALSE
    )
    w_est <- as.numeric(fit.res.lasso$beta)
  }

  if (alpha == 4) {
    joint_mat <- cbind(Y_aux_pred, X)
    fit.joint.cv <- glmnet::cv.glmnet(
      joint_mat, y_0, family = "gaussian", alpha = 1,
      standardize = FALSE, intercept = FALSE, nfolds = 3,
      penalty.factor = c(rep(0, K), rep(1, p))
    )
    fit.joint.lasso <- glmnet::glmnet(
      joint_mat, y_0, family = "gaussian", alpha = 1,
      lambda = fit.joint.cv$lambda.min,
      standardize = FALSE, intercept = FALSE,
      penalty.factor = c(rep(0, K), rep(1, p))
    )
    est.joint <- as.numeric(fit.joint.lasso$beta)
    alpha_est <- est.joint[seq_len(K)]
    w_est <- est.joint[-seq_len(K)]
    res <- as.numeric(y_0 - Y_aux_pred[seq_len(n), , drop = FALSE] %*% alpha_est)
  }

  beta_est <- w_est + gamma_est %*% alpha_est
  intercept_est <- mean(y_0 - X %*% beta_est)

  list(
    alpha_est = alpha_est,
    gamma_est = gamma_est,
    w_est = w_est,
    beta_est = beta_est,
    res = as.numeric(res),
    intercept_est = intercept_est
  )
}
