# CoMMiT estimation.
#
# This function implements the estimator described in the manuscript when
# alpha = 4. In this code, the input named "alpha" is a computational option
# for how to estimate the coefficient vector alpha_est; it is not the vector
# of alpha_j coefficients itself.
#
# Manuscript setting: alpha = 4
#
# Inputs:
#   X: n by p design matrix of microbial features.
#   y_0: length-n target outcome vector.
#   Y_aux: n by K matrix of auxiliary outcomes. Each column is one auxiliary
#          outcome y^(j), j = 1, ..., K.
#   alpha: method used to estimate alpha_est and w_est.
#          4 = manuscript estimator. First estimates each auxiliary regression,
#              then jointly estimates alpha and sparse w by regressing y_0 on
#              cbind(X %*% gamma_est, X), with no penalty on alpha and an L1
#              penalty on w.
#          1 = legacy sensitivity option. Estimate alpha by ordinary least
#              squares of y_0 on predicted auxiliary outcomes X %*% gamma_est,
#              then estimate w from the residual by lasso.
#          2 = legacy sensitivity option. Estimate alpha by ordinary least
#              squares of y_0 on observed auxiliary outcomes Y_aux, then
#              estimate w from the residual by lasso.
#          3 = oracle/simulation option. Use user-supplied alpha.true, then
#              estimate w from the residual by lasso.
#   alpha.true: numeric vector of length K. Used only when alpha = 3.
#
# Outputs:
#   A list containing:
#     alpha_est: estimated K-vector of alpha_j coefficients.
#     gamma_est: p by K matrix of lasso estimates for auxiliary regressions.
#     w_est: estimated sparse residual coefficient vector w.
#     beta_est: estimated target coefficient beta^(0).
#     res: residual used to estimate/de-bias w. For alpha = 4, this is
#          y_0 - sum_j alpha_est[j] * X %*% gamma_est[, j].
#     intercept_est: intercept after centering y_0 and Y_aux.
CoMMiT <- function(X, y_0, Y_aux, alpha = 4, alpha.true = NULL){
  
  if (!alpha %in% 1:4) {
    stop("alpha must be one of 1, 2, 3, or 4. Use alpha = 4 for the manuscript estimator.")
  }
  if (alpha == 3 && is.null(alpha.true)) {
    stop("alpha.true must be supplied when alpha = 3.")
  }

  Y_aux <- as.matrix(Y_aux)
  n = length(y_0)
  p = dim(X)[2]
  K = dim(Y_aux)[2]
  
  y_0 = scale(y_0, center = T, scale = F)
  Y_aux = scale(Y_aux, center = T, scale = F)
  
  gamma_est <- matrix(0, p, K)
  for(j in 1:K){
    fit1.lasso.cv <- cv.glmnet(X, Y_aux[,j], family = 'gaussian', alpha=1,
                               standardize = F, intercept = F, nfolds = 3)
    fit1.lasso <- glmnet(X, Y_aux[,j], family = 'gaussian', alpha = 1,
                         lambda = fit1.lasso.cv$lambda.min,
                         standardize = F, intercept = F)
    gamma_est[,j] <- as.numeric(fit1.lasso$beta)
  }
  
  Y_aux_pred <- X %*% gamma_est
  
  if(alpha == 1){
    fit1 <- lm(y_0 ~ -1 + Y_aux_pred[1:n,])
    alpha_est <- fit1$coef
    res <- fit1$res
  }
  
  if(alpha == 2){
    fit1 <- lm(y_0 ~ -1 + Y_aux[1:n,])
    alpha_est <- fit1$coef
    res <- fit1$res
  }
  
  if(alpha == 3){
    alpha_est = alpha.true
    res <- y_0 - as.matrix(Y_aux[1:n,]) %*% alpha_est
  }
  
  if(alpha < 4){
    fit.res.cv <- cv.glmnet(X[1:n,], res, family = 'gaussian', alpha=1,
                            standardize = F, intercept = F, nfolds=3)
    fit.res.lasso <- glmnet(X[1:n,], res, family = 'gaussian', alpha = 1,
                            lambda = fit.res.cv$lambda.min,
                            standardize = F, intercept = F)
    w_est <- as.numeric(fit.res.lasso$beta)
  }
  
  if(alpha == 4){
    joint_mat <- cbind(Y_aux_pred, X)
    fit.joint.cv <- cv.glmnet(joint_mat, y_0, family = 'gaussian', alpha=1,
                              standardize = F, intercept = F, nfolds=3,
                              penalty.factor = c(rep(0,K), rep(1,p)))
    fit.joint.lasso <- glmnet(joint_mat, y_0, family = 'gaussian', alpha = 1,
                              lambda = fit.joint.cv$lambda.min,
                              standardize = F, intercept = F,
                              penalty.factor = c(rep(0,K), rep(1,p)))
    est.joint <- as.numeric(fit.joint.lasso$beta)
    alpha_est <- est.joint[1:K]
    w_est <- est.joint[-(1:K)]

    res <- as.numeric(y_0 - Y_aux_pred[1:n, , drop = FALSE] %*% alpha_est)
  }
  
  beta_est <- w_est + gamma_est %*% alpha_est
  intercept_est <- mean(y_0 - X %*% beta_est)
  
  return(list(alpha_est = alpha_est, gamma_est = gamma_est, w_est = w_est,
              beta_est = beta_est, res = as.numeric(res),
              intercept_est = intercept_est))
}

