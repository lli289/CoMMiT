# Select informative auxiliary outcomes using the manuscript procedure.
ISelect <- function(X, y0, Y_pool,
                    r0 = 0.5, p0 = 0.01,
                    K_folds = 5,
                    seed = NULL) {
  X <- as.matrix(X)
  y0 <- as.numeric(y0)
  Y_pool <- as.matrix(Y_pool)

  n <- nrow(X)
  q <- ncol(Y_pool)

  if (length(y0) != n) {
    stop("length(y0) must equal nrow(X).")
  }
  if (nrow(Y_pool) != n) {
    stop("nrow(Y_pool) must equal nrow(X).")
  }
  if (q < 1) {
    stop("Y_pool must contain at least one candidate auxiliary outcome.")
  }
  if (K_folds < 2 || K_folds > n) {
    stop("K_folds must be at least 2 and no larger than nrow(X).")
  }

  aux_names <- colnames(Y_pool)
  if (is.null(aux_names)) {
    aux_names <- paste0("y", seq_len(q))
    colnames(Y_pool) <- aux_names
  }

  all_metabs <- cbind(target = y0, Y_pool)
  R <- stats::cor(X, all_metabs, use = "pairwise.complete.obs")
  target_profile <- R[, "target"]

  rho_hat <- numeric(q)
  p_value <- numeric(q)

  for (j in seq_len(q)) {
    aux_profile <- R[, j + 1]
    complete_idx <- stats::complete.cases(target_profile, aux_profile)

    if (sum(complete_idx) < 3) {
      rho_hat[j] <- NA_real_
      p_value[j] <- NA_real_
    } else {
      test <- stats::cor.test(target_profile[complete_idx], aux_profile[complete_idx])
      rho_hat[j] <- as.numeric(test$estimate)
      p_value[j] <- test$p.value
    }
  }

  r_hat <- abs(rho_hat)
  candidate_idx <- which(r_hat > r0 & p_value < p0)

  if (length(candidate_idx) == 0) {
    return(list(
      selected_idx = integer(0),
      selected_names = character(0),
      ranked_idx = integer(0),
      ranked_candidates = character(0),
      rho_hat = rho_hat,
      r_hat = r_hat,
      p_value = p_value,
      pval = p_value,
      mse_cv = numeric(0),
      m_opt = NA_integer_,
      fold_ids = integer(0)
    ))
  }

  ranked_idx <- candidate_idx[order(r_hat[candidate_idx], decreasing = TRUE)]

  if (!is.null(seed)) {
    set.seed(seed)
  }
  fold_ids <- sample(rep(seq_len(K_folds), length.out = n))

  commit_predict <- function(X_tr, y_tr, Y_tr, X_te) {
    fit <- CoMMiT(
      X = X_tr,
      y_0 = y_tr,
      Y_aux = Y_tr,
      alpha = 4
    )
    as.numeric(X_te %*% fit$beta_est + fit$intercept_est)
  }

  mse_cv <- numeric(length(ranked_idx))

  for (m in seq_along(ranked_idx)) {
    selected_now <- ranked_idx[seq_len(m)]
    Y_now <- Y_pool[, selected_now, drop = FALSE]
    sq_err <- numeric(n)

    for (k in seq_len(K_folds)) {
      tr <- which(fold_ids != k)
      te <- which(fold_ids == k)

      yhat <- commit_predict(
        X[tr, , drop = FALSE],
        y0[tr],
        Y_now[tr, , drop = FALSE],
        X[te, , drop = FALSE]
      )

      sq_err[te] <- (y0[te] - yhat)^2
    }

    mse_cv[m] <- mean(sq_err)
  }

  m_opt <- which.min(mse_cv)
  selected_idx <- ranked_idx[seq_len(m_opt)]

  list(
    selected_idx = selected_idx,
    selected_names = aux_names[selected_idx],
    ranked_idx = ranked_idx,
    ranked_candidates = aux_names[ranked_idx],
    rho_hat = rho_hat,
    r_hat = r_hat,
    p_value = p_value,
    pval = p_value,
    mse_cv = mse_cv,
    m_opt = m_opt,
    fold_ids = fold_ids
  )
}
