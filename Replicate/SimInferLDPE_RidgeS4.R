# SimInferLDPE_RidgeS4.R
# Purpose  : Power and Type I Error rates of LDPE and Ridge
#            Section 4 Figure 3 C and D. 
#
# Methods  : Lasso, Ridge
# Settings : p=300, theta1=1, s=20, rho=0.3, sigma1=sigma2=1
#            theta2 = 0.4, n in {100, 150, 200}. 
#            sigma0 in {0.2, 1, 2}
#
# Outputs  : For each sigma0 and n value, one CSV file: 
#            Sd123Power_LDPE_Ridge_sigma0_%.1f.csv and Sd123Type1_LDPE_Ridge_sigma0_%.1f.csv
#            Columns: LDPE.100,Ridge.100,LDPE.150,Ridge.150,LDPE.200,Ridge.200
#            Rows: 100 replications

setwd("Code")
output_dir <- "../Results"
source("Simdata.R")

personal_lib <- file.path(Sys.getenv("HOME"), "R", "library")
dir.create(personal_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(personal_lib, .libPaths()))

# Load Libraries 
library(hdi)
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

# LDPE
lasso <- function(rep){
  power.lasso <- type1.lasso <- c()
  for (m in 1:rep) {
    data <- sim_data(n, p, s, rho, 
                     theta1, theta2,
                     sigma0, sigma1, sigma2)
    X <- as.matrix(data$X)
    y0 <- data$y0
    out <- hdi::lasso.proj(x=as.matrix(X), y = c(y0))
    beta0_true <- as.numeric(data$beta0)
    null_idx <- which(beta0_true == 0)
    nonnull_idx <- which(beta0_true != 0)
    power.lasso[m] <- mean(out$pval[nonnull_idx] < 0.05)
    type1.lasso[m] <- mean(out$pval[null_idx] < 0.05)
  }
  return(list(power.lasso = power.lasso,
              type1.lasso = type1.lasso))
}

# Ridge
ridge <- function(rep){
  power.ridge <- type1.ridge <- c()
  for (m in 1:rep) {
    data <- sim_data(n, p, s, rho, 
                     theta1, theta2,
                     sigma0, sigma1, sigma2)
    X <- as.matrix(data$X)
    y0 <- data$y0
    out <- hdi::ridge.proj(x=as.matrix(X), y = c(y0))
    beta0_true <- as.numeric(data$beta0)
    null_idx <- which(beta0_true == 0)
    nonnull_idx <- which(beta0_true != 0)
    power.ridge[m] <- mean(out$pval[nonnull_idx] < 0.05)
    type1.ridge[m] <- mean(out$pval[null_idx] < 0.05)
  }
  return(list(power.ridge = power.ridge,
              type1.ridge = type1.ridge))
}


# MAIN LOOP
for (s0 in sigma0_values) {
  sigma0 <<- s0
  
  all_power <- list()
  all_type1 <- list()
  
  for (n_val in n_values) {
    n <<- n_val
    
    set.seed(123, kind = "L'Ecuyer-CMRG")
    resultl <- mclapply(rep(1,100), FUN = lasso, mc.set.seed = TRUE, mc.cores = n_cores)
    resultr <- mclapply(rep(1,100), FUN = ridge, mc.set.seed = TRUE, mc.cores = n_cores)
    
    power.lasso <- sapply(resultl, function(x) x$power.lasso)
    power.ridge <- sapply(resultr, function(x) x$power.ridge)
    type1.lasso <- sapply(resultl, function(x) x$type1.lasso)
    type1.ridge <- sapply(resultr, function(x) x$type1.ridge)
    
    tag <- as.character(n_val)
    all_power[[paste0("LDPE.",  tag)]] <- power.lasso
    all_power[[paste0("Ridge.", tag)]] <- power.ridge
    all_type1[[paste0("LDPE.",  tag)]] <- type1.lasso
    all_type1[[paste0("Ridge.", tag)]] <- type1.ridge
  }
  
  df_power <- as.data.frame(all_power, check.names = FALSE)
  df_type1 <- as.data.frame(all_type1, check.names = FALSE)
  
  write.csv(df_power,
            file.path(output_dir, sprintf("Sd123Power_LDPE_Ridge_sigma0_%.1f.csv", s0)),
            row.names = FALSE)
  write.csv(df_type1,
            file.path(output_dir, sprintf("Sd123Type1_LDPE_Ridge_sigma0_%.1f.csv", s0)),
            row.names = FALSE)
}