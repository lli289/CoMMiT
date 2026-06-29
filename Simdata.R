# Simulate one target outcome and two informative auxiliary outcomes.
#
# Inputs:
#   n: sample size, i.e., number of subjects.
#   p: number of covariates/microbial features.
#   s: sparsity block size. Each nonzero signal block has length s.
#   rho: correlation parameter in the AR(1) covariance matrix for X, where
#        Sigma[j, k] = rho^abs(j - k).
#   theta1: signal size for the informative auxiliary coefficient vectors
#           beta1 and beta2.
#   theta2: signal size for the residual target component omega. When theta2 = 0,
#           beta0 lies exactly in the span of beta1 and beta2.
#   sigma0: noise standard deviation for the target outcome y0.
#   sigma1: noise standard deviation for the first auxiliary outcome y1.
#   sigma2: noise standard deviation for the second auxiliary outcome y2.
#
# Outputs:
#   A list containing the design matrix X, outcomes y0/y1/y2, the coefficient
#   matrix beta, and individual coefficient vectors beta0/beta1/beta2.
sim_data <- function(n, p, s, rho,
                     theta1, theta2,
                     sigma0, sigma1, sigma2){
  # step 1: generate covariance matrix
  Sigma <- matrix((rho)^(abs(outer(1:p, 1:p, "-"))), nrow = p, ncol = p)
  
  # step 2: generate coariates
  X <- as.matrix(MASS::mvrnorm(n, rep(0,p), Sigma))
  
  # step 3: generate beta0, beta1, beta2
  beta <- matrix(0, nrow = p, ncol = 3)
  colnames(beta) <- c("beta0", "beta1", "beta2")
  beta0 <- beta1 <- beta2 <- c()
  for (i in 1:dim(beta)[1]) {
    beta[i,2] <- c(rep(theta1, s), rep(0,p-2*s), rep(theta1,s))[i]
    beta[i,3] <- c(rep(0,s), rep(theta1, 2*s), rep(0, p-3*s))[i]
    delta <- c(rep(0,3*s), rep(theta2,s), rep(0,p-4*s))[i]
    beta[i,1] <- beta[i,2] - 0.5*beta[i,3]+ delta
  }
  beta0 <- as.matrix(beta[,1])
  beta1 <- as.matrix(beta[,2])
  beta2 <- as.matrix(beta[,3])
  
  # step 4: generate k = 1,2 auxiliary outcomes
  eps1 <- rnorm(n, 0, sqrt(sigma1)^2)
  eps2 <- rnorm(n, 0, sqrt(sigma2)^2)
  y1 <- X %*% beta1 + eps1
  y2 <- X %*% beta2 + eps2
  
  # step 5: generate primary outcome
  eps0 <- rnorm(n, 0, sqrt(sigma0)^2)
  y0 <- X %*% beta0 + eps0
  
  # return
  list(
    X = X,
    y0 = y0, y1 = y1, y2 = y2,
    beta = beta,
    beta0 = beta0, beta1 = beta1, beta2 = beta2
  )
}

# Simulate one target outcome, two informative auxiliary outcomes, and any
# number of completely uninformative auxiliary outcomes.
#
# This function is useful for illustrating auxiliary-selection performance:
# y1 and y2 are informative because beta0 is constructed from beta1 and beta2,
# while y3, y4, ... are unrelated auxiliaries whose coefficient vectors are
# supported on separate blocks. These extra beta vectors are orthogonal to
# beta0, beta1, and beta2 by construction.
#
# Inputs:
#   n: sample size, i.e., number of subjects.
#   p: number of covariates/microbial features. This must be large enough to
#      hold all non-overlapping signal blocks. Specifically,
#      p >= (5 + n_uninformative) * s.
#   s: sparsity block size. Each nonzero signal block has length s.
#   rho: correlation parameter in the AR(1) covariance matrix for X, where
#        Sigma[j, k] = rho^abs(j - k).
#   theta1: signal size for beta1 and beta2, the two informative auxiliary
#           coefficient vectors.
#   theta2: signal size for the residual target component omega. The target
#           coefficient is beta0 = beta1 - 0.5 * beta2 + omega. When theta2 = 0,
#           beta0 lies exactly in span(beta1, beta2); larger theta2 makes the
#           target less perfectly explained by the informative auxiliaries.
#   sigma0: noise standard deviation for the target outcome y0.
#   sigma1: noise standard deviation for the first informative auxiliary y1.
#   sigma2: noise standard deviation for the second informative auxiliary y2.
#   sigma3: optional backward-compatible noise standard deviation for y3. If
#           sigma_uninformative is not supplied, sigma3 is used for the
#           uninformative auxiliaries.
#   n_uninformative: number of unrelated auxiliary outcomes to generate.
#                    For example, n_uninformative = 10 creates y3, ..., y12.
#   sigma_uninformative: noise standard deviation(s) for the unrelated
#                        auxiliaries. Use a single number to apply the same
#                        noise level to all unrelated auxiliaries, or a vector
#                        of length n_uninformative for outcome-specific noise.
#   theta_uninformative: signal size(s) for beta3, beta4, ... . Use a single
#                        number for all unrelated auxiliaries, or a vector of
#                        length n_uninformative.
#
# Outputs:
#   A list containing:
#     X: n by p design matrix.
#     y0: target outcome.
#     Y_aux: n by (2 + n_uninformative) matrix containing all auxiliaries.
#            The columns are y1, y2, y3, ...
#     beta: p by (3 + n_uninformative) coefficient matrix containing beta0,
#           beta1, beta2, beta3, ...
#     Beta_aux: p by (2 + n_uninformative) matrix containing beta1, beta2,
#               beta3, ...
#     y1, y2, y3, ...: individual auxiliary outcome vectors.
#     beta0, beta1, beta2, beta3, ...: individual coefficient vectors.
#
# Example:
#   dat <- sim_dataV2(
#     n = 100, p = 200, s = 5, rho = 0.3,
#     theta1 = 0.5, theta2 = 0.2,
#     sigma0 = 1, sigma1 = 1, sigma2 = 1,
#     n_uninformative = 10,
#     sigma_uninformative = rep(1, 10)
#   )
#
#   # Candidate auxiliary matrix for selection:
#   Y_aux <- dat$Y_aux

sim_dataV2 <- function(n, p, s, rho,
                     theta1, theta2,
                     sigma0, sigma1, sigma2, sigma3 = NULL,
                     n_uninformative = 1,
                     sigma_uninformative = sigma3,
                     theta_uninformative = theta1){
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
    stop("p must be at least (5 + n_uninformative) * s so unrelated auxiliaries do not overlap beta0, beta1, or beta2.")
  }

  # step 1: generate covariance matrix
  Sigma <- matrix((rho)^(abs(outer(1:p, 1:p, "-"))), nrow = p, ncol = p)
  
  # step 2: generate covariates
  X <- as.matrix(MASS::mvrnorm(n, rep(0,p), Sigma))
  
  # step 3: generate beta0, beta1, beta2, beta3, ...
  n_aux <- 2 + n_uninformative
  beta <- matrix(0, nrow = p, ncol = 1 + n_aux)
  colnames(beta) <- paste0("beta", 0:n_aux)

  beta[, 2] <- c(rep(theta1, s), rep(0, p - 2*s), rep(theta1, s))           # beta1
  beta[, 3] <- c(rep(0, s), rep(theta1, 2*s), rep(0, p - 3*s))              # beta2
  delta <- c(rep(0, 3*s), rep(theta2, s), rep(0, p - 4*s))                  # omega
  beta[, 1] <- beta[, 2] - 0.5*beta[, 3] + delta                            # beta0 = beta1 - 0.5*beta2 + omega

  if (n_uninformative > 0) {
    for (m in seq_len(n_uninformative)) {
      aux_index <- 2 + m
      block_start <- (3 + m) * s + 1
      block_end <- (4 + m) * s
      beta[block_start:block_end, aux_index + 1] <- theta_uninformative[m]
    }
  }

  beta_list <- setNames(
    lapply(seq_len(ncol(beta)), function(j) as.matrix(beta[, j])),
    colnames(beta)
  )
  
  # step 4: generate auxiliary outcomes
  aux_sigma <- c(sigma1, sigma2, sigma_uninformative)
  y_list <- vector("list", n_aux)
  for (j in seq_len(n_aux)) {
    eps_j <- rnorm(n, 0, aux_sigma[j])
    y_list[[j]] <- X %*% beta_list[[j + 1]] + eps_j
  }
  names(y_list) <- paste0("y", seq_len(n_aux))
  Y_aux <- do.call(cbind, y_list)
  colnames(Y_aux) <- names(y_list)
  
  # step 5: generate primary outcome
  eps0 <- rnorm(n, 0, sigma0)
  y0 <- X %*% beta_list$beta0 + eps0
  
  # return
  c(list(
    X = X,
    y0 = y0,
    Y_aux = Y_aux,
    beta = beta,
    Beta_aux = beta[, -1, drop = FALSE]
  ), y_list, beta_list)
}
