# Select informative auxiliary outcomes 
#
# This function implements the heuristic selection procedure described in
# Section "Heuristic selection of the informative metabolite set" of the
# CoMMiT manuscript.
#
# Inputs:
#   X: n by p design matrix of microbial features.
#   y0: length-n target outcome vector y^(0).
#   Y_pool: n by q matrix of candidate auxiliary outcomes. Each column is one
#           candidate auxiliary metabolite y^(j), j = 1, ..., q.
#   r0: minimum absolute microbial-correlation threshold. The manuscript keeps
#       candidates with |rho_hat_j| > r0.
#   p0: significance threshold for the microbial-correlation test. The
#       manuscript keeps candidates with p_value_j < p0.
#   K_folds: number of cross-validation folds used to choose the final number
#            of ranked auxiliaries.
#   seed: optional random seed for assigning cross-validation folds. Use this
#         for reproducible selection results.
#   cv_rule: rule for choosing the nested-set size. "minimum" reproduces the
#            manuscript argmin rule. "one_se" chooses the smallest set whose
#            CV MSE is within one standard error of the minimum.
#
# Outputs:
#   A list containing:
#     selected_idx: column indices of Y_pool selected by the procedure.
#     selected_names: column names of the selected auxiliaries.
#     ranked_idx: retained candidate indices after thresholding, ordered by
#                 decreasing |rho_hat_j|.
#     ranked_candidates: retained candidate names in ranked order.
#     rho_hat: signed microbial correlations for all q candidates.
#     r_hat: absolute microbial correlations for all q candidates.
#     p_value: p-values for all q microbial-correlation tests.
#     pval: same as p_value, retained for compatibility with older scripts.
#     mse_cv: K-fold CV MSE for using the first m ranked auxiliaries.
#     se_cv: standard error of the fold-specific MSE for each nested set.
#     m_min: number of auxiliaries minimizing CV MSE.
#     m_opt: selected number of ranked auxiliaries. NA if no candidates pass.
#     fold_ids: fold assignment used for cross-validation.
ISelect <- function(X, y0, Y_pool,
                    r0 = 0.2, p0 = 0.05,
                    K_folds = 5,
                    seed = NULL,
                    cv_rule = c("minimum", "one_se")){
  cv_rule <- match.arg(cv_rule)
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
  if (length(r0) != 1 || !is.finite(r0) || r0 < 0 || r0 >= 1) {
    stop("r0 must be a single number in [0, 1).")
  }
  if (length(p0) != 1 || !is.finite(p0) || p0 <= 0 || p0 > 1) {
    stop("p0 must be a single number in (0, 1].")
  }
  if (length(K_folds) != 1 || K_folds != as.integer(K_folds) ||
      K_folds < 2 || K_folds > n) {
    stop("K_folds must be at least 2 and no larger than nrow(X).")
  }
  K_folds <- as.integer(K_folds)

  aux_names <- colnames(Y_pool)
  if (is.null(aux_names)) {
    aux_names <- paste0("y", seq_len(q))
    colnames(Y_pool) <- aux_names
  }

  # Step 1: compute microbe-metabolite correlation profiles.
  all_metabs <- cbind(target = y0, Y_pool)
  R <- cor(X, all_metabs, use = "pairwise.complete.obs")
  target_profile <- R[, "target"]

  rho_hat <- numeric(q)
  p_value <- numeric(q)

  for (j in seq_len(q)) {
    aux_profile <- R[, j + 1]
    complete_idx <- complete.cases(target_profile, aux_profile)

    if (sum(complete_idx) < 3) {
      rho_hat[j] <- NA_real_
      p_value[j] <- NA_real_
    } else {
      test <- cor.test(target_profile[complete_idx], aux_profile[complete_idx])
      rho_hat[j] <- as.numeric(test$estimate)
      p_value[j] <- test$p.value
    }
  }

  r_hat <- abs(rho_hat)

  # Step 2: threshold candidates exactly as in the manuscript.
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
      se_cv = numeric(0),
      m_min = NA_integer_,
      m_opt = NA_integer_,
      cv_rule = cv_rule,
      fold_ids = integer(0)
    ))
  }

  # Step 3: rank retained auxiliaries by decreasing absolute microbial correlation.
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

  # Step 4: choose the number of ranked auxiliaries by K-fold prediction MSE.
  mse_cv <- numeric(length(ranked_idx))
  fold_mse <- matrix(NA_real_, nrow = length(ranked_idx), ncol = K_folds)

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
      fold_mse[m, k] <- mean(sq_err[te])
    }

    mse_cv[m] <- mean(sq_err)
  }

  se_cv <- apply(fold_mse, 1, stats::sd) / sqrt(K_folds)
  m_min <- which.min(mse_cv)
  m_opt <- m_min
  if (cv_rule == "one_se") {
    m_opt <- min(which(mse_cv <= mse_cv[m_min] + se_cv[m_min]))
  }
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
    se_cv = se_cv,
    m_min = m_min,
    m_opt = m_opt,
    cv_rule = cv_rule,
    fold_ids = fold_ids
  )
}
