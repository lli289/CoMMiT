# Simulate one target outcome and two informative auxiliary outcomes.
sim_data <- function(n, p, s, rho,
                     theta1, theta2,
                     sigma0, sigma1, sigma2) {
  Sigma <- matrix((rho)^(abs(outer(1:p, 1:p, "-"))), nrow = p, ncol = p)
  X <- as.matrix(MASS::mvrnorm(n, rep(0, p), Sigma))

  beta <- matrix(0, nrow = p, ncol = 3)
  colnames(beta) <- c("beta0", "beta1", "beta2")
  for (i in seq_len(p)) {
    beta[i, 2] <- c(rep(theta1, s), rep(0, p - 2 * s), rep(theta1, s))[i]
    beta[i, 3] <- c(rep(0, s), rep(theta1, 2 * s), rep(0, p - 3 * s))[i]
    delta <- c(rep(0, 3 * s), rep(theta2, s), rep(0, p - 4 * s))[i]
    beta[i, 1] <- beta[i, 2] - 0.5 * beta[i, 3] + delta
  }

  beta0 <- as.matrix(beta[, 1])
  beta1 <- as.matrix(beta[, 2])
  beta2 <- as.matrix(beta[, 3])

  y1 <- X %*% beta1 + stats::rnorm(n, 0, sigma1)
  y2 <- X %*% beta2 + stats::rnorm(n, 0, sigma2)
  y0 <- X %*% beta0 + stats::rnorm(n, 0, sigma0)

  list(
    X = X,
    y0 = y0, y1 = y1, y2 = y2,
    beta = beta,
    beta0 = beta0, beta1 = beta1, beta2 = beta2
  )
}

# Simulate one target outcome, two informative auxiliary outcomes, and any
# number of completely uninformative auxiliary outcomes.
sim_dataV2 <- function(n, p, s, rho,
                       theta1, theta2,
                       sigma0, sigma1, sigma2, sigma3 = NULL,
                       n_uninformative = 1,
                       sigma_uninformative = sigma3,
                       theta_uninformative = theta1) {
  if (n_uninformative < 0 || n_uninformative != as.integer(n_uninformative)) {
    stop("n_uninformative must be a non-negative integer.")
  }
  n_uninformative <- as.integer(n_uninformative)

  if (n_uninformative > 0) {
    if (is.null(sigma_uninformative)) {
      stop("Provide sigma3 or sigma_uninformative when n_uninformative > 0.")
    }
    if (length(sigma_uninformative) == 1) {
      sigma_uninformative <- rep(sigma_uninformative, n_uninformative)
    }
    if (length(sigma_uninformative) != n_uninformative) {
      stop("sigma_uninformative must have length 1 or n_uninformative.")
    }
    if (length(theta_uninformative) == 1) {
      theta_uninformative <- rep(theta_uninformative, n_uninformative)
    }
    if (length(theta_uninformative) != n_uninformative) {
      stop("theta_uninformative must have length 1 or n_uninformative.")
    }
  } else {
    sigma_uninformative <- numeric(0)
    theta_uninformative <- numeric(0)
  }

  min_p <- (5 + n_uninformative) * s
  if (p < min_p) {
    stop("p must be at least (5 + n_uninformative) * s.")
  }

  Sigma <- matrix((rho)^(abs(outer(1:p, 1:p, "-"))), nrow = p, ncol = p)
  X <- as.matrix(MASS::mvrnorm(n, rep(0, p), Sigma))

  n_aux <- 2 + n_uninformative
  beta <- matrix(0, nrow = p, ncol = 1 + n_aux)
  colnames(beta) <- paste0("beta", 0:n_aux)

  beta[, 2] <- c(rep(theta1, s), rep(0, p - 2 * s), rep(theta1, s))
  beta[, 3] <- c(rep(0, s), rep(theta1, 2 * s), rep(0, p - 3 * s))
  delta <- c(rep(0, 3 * s), rep(theta2, s), rep(0, p - 4 * s))
  beta[, 1] <- beta[, 2] - 0.5 * beta[, 3] + delta

  if (n_uninformative > 0) {
    for (m in seq_len(n_uninformative)) {
      aux_index <- 2 + m
      block_start <- (3 + m) * s + 1
      block_end <- (4 + m) * s
      beta[block_start:block_end, aux_index + 1] <- theta_uninformative[m]
    }
  }

  beta_list <- stats::setNames(
    lapply(seq_len(ncol(beta)), function(j) as.matrix(beta[, j])),
    colnames(beta)
  )

  aux_sigma <- c(sigma1, sigma2, sigma_uninformative)
  y_list <- vector("list", n_aux)
  for (j in seq_len(n_aux)) {
    eps_j <- stats::rnorm(n, 0, aux_sigma[j])
    y_list[[j]] <- X %*% beta_list[[j + 1]] + eps_j
  }
  names(y_list) <- paste0("y", seq_len(n_aux))
  Y_aux <- do.call(cbind, y_list)
  colnames(Y_aux) <- names(y_list)

  y0 <- X %*% beta_list$beta0 + stats::rnorm(n, 0, sigma0)

  c(list(
    X = X,
    y0 = y0,
    Y_aux = Y_aux,
    beta = beta,
    Beta_aux = beta[, -1, drop = FALSE]
  ), y_list, beta_list)
}
