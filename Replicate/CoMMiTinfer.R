# CoMMiT inference.
#
# This function implements the manuscript-consistent de-biased CoMMiT
# estimator and p-values when alpha = 4 and res.debias = TRUE.
#
# Inputs:
#   X: n by p design matrix of microbial features.
#   y_0: length-n target outcome vector.
#   Y_aux: n by K matrix of auxiliary outcomes.
#   alpha: same computational option as in CoMMiT(). Use alpha = 4 for the
#          manuscript estimator. Options 1, 2, and 3 are retained only for
#          sensitivity simulations and are not the manuscript estimator.
#   res.debias: logical. If TRUE, de-bias both the auxiliary regression
#               estimates and the residual coefficient w, matching the
#               manuscript. If FALSE, only the auxiliary regression estimates
#               are de-biased; this is a sensitivity option and is not the
#               manuscript inference procedure.
#   alpha.true: numeric vector of length K. Used only when alpha = 3.
#   verbose: logical. If TRUE, print the estimated target noise variance.
#
# Outputs:
#   A list containing:
#     beta_debiased1: de-biased estimate of beta^(0).
#     p_value1: two-sided p-values based on the natural-lasso estimate of
#               sigma0^2. This is the p-value used for the manuscript.
#     beta_est: initial CoMMiT estimate before de-biasing.
CoMMiT_infer <- function(X, y_0, Y_aux, alpha = 4, res.debias = TRUE,
                         alpha.true = NULL, verbose = FALSE){
  
  if (!alpha %in% 1:4) {
    stop("alpha must be one of 1, 2, 3, or 4. Use alpha = 4 for the manuscript estimator.")
  }

  Y_aux <- as.matrix(Y_aux)
  n = length(y_0)
  p = dim(X)[2]
  K = dim(Y_aux)[2]
  
  y_0 = scale(y_0, center = T, scale = F)
  Y_aux = scale(Y_aux, center = T, scale = F)
  
  # Step 1: run CoMMiT to get an estimate of beta
  beta_est.list <- CoMMiT(X, y_0, Y_aux, alpha, alpha.true = alpha.true)
  alpha_est <- beta_est.list$alpha_est
  gamma_est <- beta_est.list$gamma_est
  w_est <- beta_est.list$w_est
  beta_est <- beta_est.list$beta_est
  res <- beta_est.list$res
  
  # Step 2: estimate the precision-related matrix used for de-biasing.
  C_mat <- diag(p)
  T_vec <- rep(0,p)
  for(j in 1:p){
    
    outcome <- X[,j]
    design <- X[,-j]
    fit1.lasso.cv <- cv.glmnet(design, outcome, family = 'gaussian', alpha=1, standardize = F, intercept = F, nfolds=3)
    fit1.lasso <- glmnet(design, outcome, family = 'gaussian', alpha = 1, lambda = fit1.lasso.cv$lambda.min, standardize = F, intercept = F)
    C_mat[j, -j] <- -as.numeric(fit1.lasso$beta)
    T_vec[j] <- sum((outcome - design%*%as.numeric(fit1.lasso$beta))^2)/n + 2*fit1.lasso.cv$lambda.min*sum(abs(as.numeric(fit1.lasso$beta)))
  }
  Theta_est = diag((1/T_vec)^2)%*%C_mat
  
  # Step 3: de-bias the auxiliary regression estimates.
  r_est <- matrix(0, p, K)
  for(j in 1:K){
    
    r_est[,j] <- gamma_est[,j] + Theta_est%*%t(X)%*%(Y_aux[,j] - X%*%gamma_est[,j])/n
    
  }

  # Step 4: de-bias w and combine according to
  # beta_de = sum_j alpha_est[j] * beta_de_aux[, j] + w_de.
  if(res.debias == TRUE){
    nu <- w_est + Theta_est %*% t(X[1:n,]) %*% (res - X[1:n,] %*% w_est) / n
    beta_debiased1 <- nu + r_est%*%alpha_est
  }
  
  if(res.debias == FALSE) {
    beta_debiased1 <- w_est + r_est%*%alpha_est
  }
  
  # Step 5: estimate sigma0^2 by the natural lasso estimator used in the
  # manuscript.
  y0.c <- scale(y_0, center = T, scale = F)
  nlasso_fit <- nlasso_cv(X[1:n,], y0.c)
  sigma0.1 <- nlasso_fit$sig_obj^2
  if (verbose) {
    print(paste0("Sigma 0 = ", sigma0.1))
  }

  # Step 6: compute two-sided p-values for H0,l: beta_l^(0) = 0.
  p_value1 <- rep(0,p)
  for(j in 1:p){
    
    Zj <- X[,j] + X[,-j]%*%C_mat[j,-j] # C_mat is (-1)*beta coefficient
    tau_j_inv <- (t(Zj)%*%X[,j])^2/(sum(as.numeric(Zj)^2)) # no missing data
    p_value1[j] = 2*pnorm(q = abs(beta_debiased1[j])/sqrt(sigma0.1)*sqrt(tau_j_inv), lower.tail = F)
    
  }
  
  
  return(list(beta_debiased1 = beta_debiased1, p_value1 = p_value1,
              beta_est = beta_est, sigma0 = sigma0.1))
  
}
