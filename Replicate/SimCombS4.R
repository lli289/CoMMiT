# SimCombS4.R
# Purpose:
#   Compare CoMMiT performance across auxiliary-outcome choices when the
#   candidate pool contains two informative auxiliaries and ten uninformative
#   auxiliaries.
#
# Auxiliary strategies:
#   1. y1 only
#   2. y2 only
#   3. y1 + y2
#   4. all candidates: y1 + y2 + ... + y12
#   5. selected candidates from ISelect()
#
# Outputs:
#   Selection frequencies:
#     ../Results/Sd123selection10_Sim_RawResults.csv
#     ../Results/Sd123selection10_Sim_Summary.csv
#     ../Results/Sd123selection10_Sim_Summary_AveragedTheta2.csv
#
#   MSE:
#     ../Results/Sd123MSE_AuxCOMB10_r01_n{n}_sigma0_{sigma0}.csv
#     Columns are y1.0, y2.0, y1y2.0, all.0, selected.0,
#                 y1.02, y2.02, y1y2.02, all.02, selected.02
#
#   Type-I error and power:
#     ../Results/Sd123Type1_CoMMiTCOMB10_sigma0_{sigma0}.csv
#     ../Results/Sd123Power_CoMMiTCOMB10_sigma0_{sigma0}.csv
#     Columns are {combo}.{n}, e.g. y1.100, y1y2.200, selected.150

setwd("Code")
output_dir <- "../Results"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

source("Simdata.R")
source("CoMMiT.R")
source("CoMMiTinfer.R")
source("ISelect.R")

personal_lib <- file.path(Sys.getenv("HOME"), "R", "library")
dir.create(personal_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(personal_lib, .libPaths()))

library(glmnet)
library(natural)

# Shared simulation parameters.
p <- 300
s <- 20
rho <- 0.3
n_uninformative <- 10

# Auxiliary-selection thresholds.
r0_select <- 0.1
p0_select <- 0.05
K_select <- 5

# MSE settings.
theta1_mse <- 0.3
theta2_mse_values <- c(0, 0.2)
sigma1_mse <- 0.1
sigma2_mse <- 0.1
sigma_uninformative_mse <- rep(0.1, n_uninformative)
sigma0_mse_values <- c(0.2, 1, 2)
n_mse_values <- c(100, 150, 200)

# Type-I error and power settings.
theta1_infer <- 1
theta2_infer <- 0.4
sigma1_infer <- 1
sigma2_infer <- 1
sigma_uninformative_infer <- rep(1, n_uninformative)
sigma0_infer_values <- c(0.2, 1, 2)
n_infer_values <- c(100, 150, 200)

# Number of simulation replications.
n_sim <- 100
slurm_cpus <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))
n_cores <- if (!is.na(slurm_cpus) && slurm_cpus > 0L) {
  slurm_cpus
} else {
  max(1L, parallel::detectCores() - 1L)
}

combo_names <- c("y1", "y2", "y1y2", "all", "selected")
aux_names <- paste0("y", seq_len(2 + n_uninformative))
uninformative_names <- paste0("y", 3:(2 + n_uninformative))

run_parallel <- function(X, FUN, ..., n_cores = 1L) {
  if (.Platform$OS.type == "windows" || n_cores <= 1L) {
    lapply(X, FUN, ...)
  } else {
    parallel::mclapply(X, FUN, ..., mc.cores = n_cores, mc.set.seed = TRUE)
  }
}

theta2_tag <- function(theta2) {
  if (theta2 == 0) "0" else gsub("\\.", "", as.character(theta2))
}

simulate_data_v2 <- function(n, theta1, theta2, sigma0,
                             sigma1, sigma2, sigma_uninformative) {
  sim_dataV2(
    n = n,
    p = p,
    s = s,
    rho = rho,
    theta1 = theta1,
    theta2 = theta2,
    sigma0 = sigma0,
    sigma1 = sigma1,
    sigma2 = sigma2,
    n_uninformative = n_uninformative,
    sigma_uninformative = sigma_uninformative
  )
}

make_aux_list <- function(Y_pool) {
  list(
    y1 = Y_pool[, "y1", drop = FALSE],
    y2 = Y_pool[, "y2", drop = FALSE],
    y1y2 = Y_pool[, c("y1", "y2"), drop = FALSE],
    all = Y_pool,
    selected = NULL
  )
}

select_aux_matrix <- function(X, y0, Y_pool,
                              r0 = r0_select,
                              p0 = p0_select,
                              K_folds = K_select) {
  sel <- tryCatch(
    ISelect(
      X = X,
      y0 = y0,
      Y_pool = Y_pool,
      r0 = r0,
      p0 = p0,
      K_folds = K_folds
    ),
    error = function(e) NULL
  )

  if (is.null(sel) || length(sel$selected_idx) == 0) {
    return(NULL)
  }

  Y_pool[, sel$selected_idx, drop = FALSE]
}

run_selection <- function(X, y0, Y_pool,
                          r0 = r0_select,
                          p0 = p0_select,
                          K_folds = K_select) {
  tryCatch(
    ISelect(
      X = X,
      y0 = y0,
      Y_pool = Y_pool,
      r0 = r0,
      p0 = p0,
      K_folds = K_folds
    ),
    error = function(e) NULL
  )
}

selection_one_rep <- function(rep_id, n_val, theta2, sigma0) {
  dat <- simulate_data_v2(
    n = n_val,
    theta1 = theta1_mse,
    theta2 = theta2,
    sigma0 = sigma0,
    sigma1 = sigma1_mse,
    sigma2 = sigma2_mse,
    sigma_uninformative = sigma_uninformative_mse
  )

  Y_pool <- as.matrix(dat$Y_aux)
  sel <- run_selection(dat$X, dat$y0, Y_pool)

  if (is.null(sel)) {
    return(data.frame(
      rep = rep_id,
      n = n_val,
      sigma0 = sigma0,
      theta2 = theta2,
      t(setNames(rep(NA_real_, length(aux_names)), paste0("rho_", aux_names))),
      t(setNames(rep(NA_real_, length(aux_names)), paste0("pval_", aux_names))),
      t(setNames(rep(FALSE, length(aux_names)), paste0(aux_names, "_in_S"))),
      t(setNames(rep(FALSE, length(aux_names)), paste0(aux_names, "_sel"))),
      set_y1_only = FALSE,
      set_y2_only = FALSE,
      set_y1_y2 = FALSE,
      set_all = FALSE,
      selected_any_uninformative = FALSE,
      selected_n_uninformative = NA_integer_,
      m_opt = NA_integer_,
      selected_names = NA_character_,
      converged = FALSE,
      check.names = FALSE
    ))
  }

  selected_idx <- as.integer(sel$selected_idx)
  ranked_idx <- as.integer(sel$ranked_idx)
  selected_uninformative <- intersect(selected_idx, seq(3, length(aux_names)))

  data.frame(
    rep = rep_id,
    n = n_val,
    sigma0 = sigma0,
    theta2 = theta2,
    t(setNames(sel$rho_hat, paste0("rho_", aux_names))),
    t(setNames(sel$p_value, paste0("pval_", aux_names))),
    t(setNames(seq_along(aux_names) %in% ranked_idx, paste0(aux_names, "_in_S"))),
    t(setNames(seq_along(aux_names) %in% selected_idx, paste0(aux_names, "_sel"))),
    set_y1_only = setequal(selected_idx, 1),
    set_y2_only = setequal(selected_idx, 2),
    set_y1_y2 = setequal(selected_idx, c(1, 2)),
    set_all = setequal(selected_idx, seq_along(aux_names)),
    selected_any_uninformative = length(selected_uninformative) > 0,
    selected_n_uninformative = length(selected_uninformative),
    m_opt = sel$m_opt,
    selected_names = paste(sel$selected_names, collapse = ";"),
    converged = TRUE,
    check.names = FALSE
  )
}

summarize_selection <- function(d) {
  d_ok <- d[d$converged, , drop = FALSE]

  if (nrow(d_ok) == 0) {
    return(data.frame(
      n = d$n[1],
      sigma0 = d$sigma0[1],
      theta2 = d$theta2[1],
      y1_selected_pct = NA_real_,
      y2_selected_pct = NA_real_,
      y1_y2_exact_pct = NA_real_,
      y1_only_exact_pct = NA_real_,
      y2_only_exact_pct = NA_real_,
      all_exact_pct = NA_real_,
      any_uninformative_selected_pct = NA_real_,
      avg_n_uninformative_selected = NA_real_,
      n_success = 0L
    ))
  }

  uninformative_sel_cols <- paste0(uninformative_names, "_sel")
  uninformative_in_S_cols <- paste0(uninformative_names, "_in_S")

  data.frame(
    n = d$n[1],
    sigma0 = d$sigma0[1],
    theta2 = d$theta2[1],
    y1_selected_pct = 100 * mean(d_ok$y1_sel),
    y2_selected_pct = 100 * mean(d_ok$y2_sel),
    y1_y2_exact_pct = 100 * mean(d_ok$set_y1_y2),
    y1_only_exact_pct = 100 * mean(d_ok$set_y1_only),
    y2_only_exact_pct = 100 * mean(d_ok$set_y2_only),
    all_exact_pct = 100 * mean(d_ok$set_all),
    any_uninformative_selected_pct = 100 * mean(d_ok$selected_any_uninformative),
    avg_n_uninformative_selected = mean(d_ok$selected_n_uninformative),
    avg_uninformative_selected_pct = 100 * mean(as.matrix(d_ok[, uninformative_sel_cols, drop = FALSE])),
    avg_uninformative_in_S_pct = 100 * mean(as.matrix(d_ok[, uninformative_in_S_cols, drop = FALSE])),
    n_success = nrow(d_ok)
  )
}

fit_commit <- function(X, y0, Y_aux) {
  if (is.null(Y_aux) || ncol(Y_aux) < 1) {
    return(NULL)
  }

  tryCatch(
    CoMMiT(
      X = X,
      y_0 = y0,
      Y_aux = Y_aux,
      alpha = 4
    ),
    error = function(e) NULL
  )
}

infer_commit <- function(X, y0, Y_aux) {
  if (is.null(Y_aux) || ncol(Y_aux) < 1) {
    return(NULL)
  }

  tryCatch(
    CoMMiT_infer(
      X = X,
      y_0 = y0,
      Y_aux = Y_aux,
      alpha = 4,
      res.debias = TRUE
    ),
    error = function(e) NULL
  )
}

mse_commit_fixed <- function(X, y0, Y_aux, K_outer = 5) {
  n <- nrow(X)
  fold_ids <- sample(rep(seq_len(K_outer), length.out = n))
  sq_err <- rep(NA_real_, n)

  for (k in seq_len(K_outer)) {
    tr <- which(fold_ids != k)
    te <- which(fold_ids == k)

    fit <- fit_commit(
      X = X[tr, , drop = FALSE],
      y0 = y0[tr],
      Y_aux = Y_aux[tr, , drop = FALSE]
    )

    if (is.null(fit)) {
      next
    }

    yhat <- as.numeric(X[te, , drop = FALSE] %*% fit$beta_est + fit$intercept_est)
    sq_err[te] <- (y0[te] - yhat)^2
  }

  if (anyNA(sq_err)) NA_real_ else mean(sq_err)
}

mse_commit_selected <- function(X, y0, Y_pool, K_outer = 5) {
  n <- nrow(X)
  fold_ids <- sample(rep(seq_len(K_outer), length.out = n))
  sq_err <- rep(NA_real_, n)

  for (k in seq_len(K_outer)) {
    tr <- which(fold_ids != k)
    te <- which(fold_ids == k)

    Y_aux_tr <- select_aux_matrix(
      X = X[tr, , drop = FALSE],
      y0 = y0[tr],
      Y_pool = Y_pool[tr, , drop = FALSE]
    )

    fit <- fit_commit(
      X = X[tr, , drop = FALSE],
      y0 = y0[tr],
      Y_aux = Y_aux_tr
    )

    if (is.null(fit)) {
      next
    }

    yhat <- as.numeric(X[te, , drop = FALSE] %*% fit$beta_est + fit$intercept_est)
    sq_err[te] <- (y0[te] - yhat)^2
  }

  if (anyNA(sq_err)) NA_real_ else mean(sq_err)
}

mse_one_rep <- function(rep_id, n_val, theta2, sigma0) {
  dat <- simulate_data_v2(
    n = n_val,
    theta1 = theta1_mse,
    theta2 = theta2,
    sigma0 = sigma0,
    sigma1 = sigma1_mse,
    sigma2 = sigma2_mse,
    sigma_uninformative = sigma_uninformative_mse
  )

  X <- as.matrix(dat$X)
  y0 <- as.numeric(dat$y0)
  Y_pool <- as.matrix(dat$Y_aux)

  aux_list <- make_aux_list(Y_pool)

  c(
    y1 = mse_commit_fixed(X, y0, aux_list$y1),
    y2 = mse_commit_fixed(X, y0, aux_list$y2),
    y1y2 = mse_commit_fixed(X, y0, aux_list$y1y2),
    all = mse_commit_fixed(X, y0, aux_list$all),
    selected = mse_commit_selected(X, y0, Y_pool)
  )
}

infer_one_rep <- function(rep_id, n_val, sigma0) {
  dat <- simulate_data_v2(
    n = n_val,
    theta1 = theta1_infer,
    theta2 = theta2_infer,
    sigma0 = sigma0,
    sigma1 = sigma1_infer,
    sigma2 = sigma2_infer,
    sigma_uninformative = sigma_uninformative_infer
  )

  X <- as.matrix(dat$X)
  y0 <- as.numeric(dat$y0)
  Y_pool <- as.matrix(dat$Y_aux)
  aux_list <- make_aux_list(Y_pool)
  aux_list$selected <- select_aux_matrix(X, y0, Y_pool)

  beta0_true <- as.numeric(dat$beta0)
  non_null <- which(beta0_true != 0)
  null <- which(beta0_true == 0)

  out <- lapply(combo_names, function(combo) {
    fit <- infer_commit(X, y0, aux_list[[combo]])

    if (is.null(fit)) {
      return(c(power = NA_real_, type1 = NA_real_))
    }

    c(
      power = mean(fit$p_value1[non_null] < 0.05),
      type1 = mean(fit$p_value1[null] < 0.05)
    )
  })

  names(out) <- combo_names
  out
}

# Selection frequency simulation.
all_selection_results <- list()

for (sigma0 in sigma0_mse_values) {
  for (n_val in n_mse_values) {
    for (theta2 in theta2_mse_values) {
      tag <- paste0("n", n_val, "_s", sigma0, "_t", theta2_tag(theta2))

      set.seed(123, kind = "L'Ecuyer-CMRG")
      res <- run_parallel(
        seq_len(n_sim),
        FUN = selection_one_rep,
        n_val = n_val,
        theta2 = theta2,
        sigma0 = sigma0,
        n_cores = n_cores
      )

      all_selection_results[[tag]] <- do.call(rbind, res)
    }
  }
}

selection_sim_df <- do.call(rbind, all_selection_results)
rownames(selection_sim_df) <- NULL

write.csv(
  selection_sim_df,
  file.path(output_dir, "Sd123selection10_Sim_RawResults.csv"),
  row.names = FALSE
)

selection_summary_df <- do.call(rbind, lapply(all_selection_results, summarize_selection))
rownames(selection_summary_df) <- NULL

write.csv(
  selection_summary_df,
  file.path(output_dir, "Sd123selection10_Sim_Summary.csv"),
  row.names = FALSE
)

selection_summary_avg_theta2 <- do.call(
  rbind,
  lapply(
    split(
      selection_sim_df[selection_sim_df$converged, , drop = FALSE],
      list(
        selection_sim_df$n[selection_sim_df$converged],
        selection_sim_df$sigma0[selection_sim_df$converged]
      ),
      drop = TRUE
    ),
    function(d) {
      out <- summarize_selection(d)
      out$theta2 <- NA_real_
      out
    }
  )
)
rownames(selection_summary_avg_theta2) <- NULL

write.csv(
  selection_summary_avg_theta2,
  file.path(output_dir, "Sd123selection10_Sim_Summary_AveragedTheta2.csv"),
  row.names = FALSE
)

print(selection_summary_df, row.names = FALSE)
print(selection_summary_avg_theta2, row.names = FALSE)

# MSE simulation.
for (sigma0 in sigma0_mse_values) {
  for (n_val in n_mse_values) {
    mse_cols <- list()

    for (theta2 in theta2_mse_values) {
      tag <- theta2_tag(theta2)
      set.seed(123, kind = "L'Ecuyer-CMRG")
      res <- run_parallel(
        seq_len(n_sim),
        FUN = mse_one_rep,
        n_val = n_val,
        theta2 = theta2,
        sigma0 = sigma0,
        n_cores = n_cores
      )

      mat <- do.call(rbind, res)
      for (combo in combo_names) {
        mse_cols[[paste0(combo, ".", tag)]] <- mat[, combo]
      }
    }

    df_mse <- as.data.frame(mse_cols, check.names = FALSE)
    write.csv(
      df_mse,
      file.path(
        output_dir,
        sprintf("Sd123MSE_AuxCOMB10_r01_n%d_sigma0_%.1f.csv", n_val, sigma0)
      ),
      row.names = FALSE
    )
  }
}

# Type-I error and power simulation.
for (sigma0 in sigma0_infer_values) {
  power_cols <- list()
  type1_cols <- list()

  for (n_val in n_infer_values) {
    set.seed(123, kind = "L'Ecuyer-CMRG")
    res <- run_parallel(
      seq_len(n_sim),
      FUN = infer_one_rep,
      n_val = n_val,
      sigma0 = sigma0,
      n_cores = n_cores
    )

    for (combo in combo_names) {
      power_cols[[paste0(combo, ".", n_val)]] <- sapply(res, function(x) x[[combo]]["power"])
      type1_cols[[paste0(combo, ".", n_val)]] <- sapply(res, function(x) x[[combo]]["type1"])
    }
  }

  write.csv(
    as.data.frame(power_cols, check.names = FALSE),
    file.path(output_dir, sprintf("Sd123Power_CoMMiTCOMB10_sigma0_%.1f.csv", sigma0)),
    row.names = FALSE
  )

  write.csv(
    as.data.frame(type1_cols, check.names = FALSE),
    file.path(output_dir, sprintf("Sd123Type1_CoMMiTCOMB10_sigma0_%.1f.csv", sigma0)),
    row.names = FALSE
  )
}
