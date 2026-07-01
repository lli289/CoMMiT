# SimInferS4.R
# Purpose  : Power and Type I Error rates of CoMMiT
#            Section 4 Figure 3 C and D. 
#
# Methods  : Lasso, Ridge, CoMMiT, Trans-Lasso  
# Settings : p=300, theta1=1, s=20, rho=0.3, sigma1=sigma2=1
#            theta2 = 0.4, n in {100, 150, 200}. 
#            sigma0 in {0.2, 1, 2}
#
# Outputs  : For each sigma0 and n value, one CSV file: 
#            Sd123Power_CoMMiT_sigma0_%.1f.csv and Sd123Type1_CoMMiT_sigma0_%.1f.csv
#            Columns: CoMMiT.100,CoMMiT.150,CoMMiT.200
#            Rows: 100 replications

setwd("Code")
output_dir <- "../Results"
source("Simdata.R")
source("CoMMiT.R")
source("CoMMiTinfer.R")

personal_lib <- file.path(Sys.getenv("HOME"), "R", "library")
dir.create(personal_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(personal_lib, .libPaths()))

# Load Libraries 
library(hdi)
library(glmnet)
library(natural)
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

# CoMMiT
CoMMiTb <- function(rep){
  power.CoMMiTb.p1 <- type1.CoMMiTb.p1 <-c()
  for (m in 1:rep) {
    data <- sim_data(n, p, s, rho, 
                     theta1, theta2,
                     sigma0, sigma1, sigma2)
    X <- as.matrix(data$X)
    y0 <- data$y0
    y1 <- data$y1
    y2 <- data$y2
    out <-  CoMMiT_infer(X, y_0 = c(y0), Y_aux = as.matrix(cbind(y1,y2)), alpha = 4, res.debias = TRUE)
    beta0_true <- as.numeric(data$beta0)
    null_idx <- which(beta0_true == 0)
    nonnull_idx <- which(beta0_true != 0)
    power.CoMMiTb.p1[m] <- mean(out$p_value1[nonnull_idx] < 0.05)
    type1.CoMMiTb.p1[m] <- mean(out$p_value1[null_idx] < 0.05)
  }
  return(list(power.CoMMiTb.p1 = power.CoMMiTb.p1,
              type1.CoMMiTb.p1 = type1.CoMMiTb.p1))
}

# MAIN LOOP
for (s0 in sigma0_values) {
  n_cores <- 1
  sigma0 <<- s0
  
  all_power <- all_type1 <- list()
  
  for (n_val in n_values) {
    n <<- n_val

    set.seed(123, kind = "L'Ecuyer-CMRG")
    resulttb <- mclapply(rep(1,100), FUN = CoMMiTb, mc.set.seed = TRUE, mc.cores = n_cores)
    
    power.CoMMiTb.p1 <- sapply(resulttb, function(x) x$power.CoMMiTb.p1)
    type1.CoMMiTb.p1 <- sapply(resulttb, function(x) x$type1.CoMMiTb.p1)
    
    tag <- as.character(n_val)
    all_power[[paste0("CoMMiT.", tag)]] <- power.CoMMiTb.p1
    all_type1[[paste0("CoMMiT.", tag)]] <- type1.CoMMiTb.p1
  }
  
  df_power <- as.data.frame(all_power, check.names = FALSE)
  df_type1 <- as.data.frame(all_type1, check.names = FALSE)

  write.csv(df_power,
            file.path(output_dir, sprintf("Sd123Power_CoMMiT_sigma0_%.1f.csv", s0)),
            row.names = FALSE)
  write.csv(df_type1,
            file.path(output_dir, sprintf("Sd123Type1_CoMMiT_sigma0_%.1f.csv", s0)),
            row.names = FALSE)
}
