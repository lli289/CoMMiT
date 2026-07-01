# SimInferTransLassoS4.R
# Purpose  : Power and Type I Error rates of Trans-Lasso
#            Section 4 Figure 3 C and D. 
#
# Methods  : Trans-Lasso
# Settings : p=300, theta1=1, s=20, rho=0.3, sigma1=sigma2=1
#            theta2 = 0.4, n in {100, 150, 200}. 
#            sigma0 in {0.2, 1, 2}
#
# Outputs  : For each sigma0 and n value, one CSV file: 
#            Sd123Power_TransLasso_sigma0_%.1f.csv and Sd123Type1_TransLasso_sigma0_%.1f.csv
#            Columns: TransLasso.100,TransLasso.150,TransLasso.200
#            Rows: 100 replications

setwd("Code")
output_dir <- "../Results"
source("Simdata.R")

personal_lib <- file.path(Sys.getenv("HOME"), "R", "library")
dir.create(personal_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(personal_lib, .libPaths()))

# Load Libraries 
library(glmtrans)
library(MASS)
library(parallel)

# Global parameters 
p <- 300
theta1 <- 1
theta2 <- 0.4
s <- 20
sigma1 <- sigma2 <- 1
rho <- 0.3
sigma0_values <- c(0.2, 1, 2)
n_values <- c(100, 150, 200)
slurm_cpus <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))
n_cores <- if (!is.na(slurm_cpus) && slurm_cpus > 0L) slurm_cpus else max(1L, detectCores() - 1L)

# Trans-Lasso
transb <- function(rep){
  power.transb <- type1.transb <- c()
  for (m in 1:rep) {
    data <- sim_data(n, p, s, rho, 
                     theta1, theta2,
                     sigma0, sigma1, sigma2)
    X <- as.matrix(data$X)
    y0 <- data$y0
    y1 <- data$y1
    y2 <- data$y2
    mytarget <- list(x = X, y = y0)
    A <- list(x = X, y = as.numeric(y1))
    B <- list(x = X, y = as.numeric(y2))
    mysource <- list(A,B)
    out <- glmtrans(target = list(x = X, y = y0), 
                    source = list(list(x=mysource[[1]]$x, y=mysource[[1]]$y), list(x=mysource[[2]]$x, y=mysource[[2]]$y)),
                    family = "gaussian", standardize = FALSE, nfolds = 3)
    betaestrans <- as.matrix(out$beta)
    trans_infer <- glmtrans::glmtrans_inf(target = mytarget, source =
    mysource, family = "gaussian", beta.hat = betaestrans)
    # pvalue
    se <- sqrt(trans_infer$var.est[-1] / n)
    z_stat <- trans_infer$b.hat[-1] / se
    pval <- 2 * pnorm(abs(z_stat), lower.tail = FALSE)
    beta0_true <- as.numeric(data$beta0)
    null_idx <- which(beta0_true == 0)
    nonnull_idx <- which(beta0_true != 0)
    power.transb[m] <- mean(pval[nonnull_idx] < 0.05)
    type1.transb[m] <- mean(pval[null_idx] < 0.05)
  }
  return(list(power.transb = power.transb,
              type1.transb = type1.transb))
}

# MAIN LOOP
for (s0 in sigma0_values) {
  sigma0 <<- s0
  
  all_power <- list()
  all_type1 <- list()
  
  for (n_val in n_values) {
    n <<- n_val
    
    set.seed(123, kind = "L'Ecuyer-CMRG")
    resulttrb <- mclapply(rep(1,100), FUN = transb, mc.set.seed = TRUE, mc.cores = n_cores)
    
    power.transb <- sapply(resulttrb, function(x) x$power.transb)
    type1.transb <- sapply(resulttrb, function(x) x$type1.transb)
    
    tag <- as.character(n_val)
    all_power[[paste0("Trans-Lasso.", tag)]] <- power.transb
    all_type1[[paste0("Trans-Lasso.", tag)]] <- type1.transb
  }
  
  df_power <- as.data.frame(all_power, check.names = FALSE)
  df_type1 <- as.data.frame(all_type1, check.names = FALSE)
  
  write.csv(df_power,
            file.path(output_dir, sprintf("Sd123Power_TransLasso_sigma0_%.1f.csv", s0)),
            row.names = FALSE)
  write.csv(df_type1,
            file.path(output_dir, sprintf("Sd123Type1_TransLasso_sigma0_%.1f.csv", s0)),
            row.names = FALSE)
}


