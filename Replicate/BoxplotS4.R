# Boxplot_CoMMiT_SNR.R
results_dir <- "Results"
output_dir <- "Plots"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

personal_lib <- file.path(Sys.getenv("HOME"), "R", "library")
dir.create(personal_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(personal_lib, .libPaths()))

# Load Libraries 
library(ggplot2)
library(gridExtra)
library(grid)
library(readr)

# MSE panels : CoMMiT first, then Lasso, Ridge, Trans-Lasso, AngleTL
# Inference  : CoMMiT first, then LDPE, Ridge, Trans-Lasso
# CSVs are in .../Results
mse_methods <- c("CoMMiT", "Lasso", "Ridge", "Trans-Lasso", "AngleTL")
inf_methods  <- c("CoMMiT", "LDPE",  "Ridge", "Trans-Lasso")

method_colors <- c(
  "CoMMiT"      = "#00BE67",
  "Lasso"       = "#F8766D",
  "LDPE"        = "#F8766D",
  "Ridge"       = "#7CAE00",
  "Trans-Lasso" = "#00A9FF",
  "AngleTL"     = "#C77CFF"
)

theme_clean <- theme_bw() +
  theme(
    panel.border     = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "transparent"),
    axis.line        = element_line(colour = "black"),
    legend.position  = "none",
    plot.title       = element_text(size = 16, face = "bold")
  )

g_legend <- function(a.gplot) {
  tmp <- ggplot_gtable(ggplot_build(a.gplot))
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box")
  tmp$grobs[[leg]]
}

settings <- list(
  list(suffix  = "",
       label   = "",
       pdf_tag = "main",
       sigma0s = c(0.2, 1.0, 2.0))
)

make_figure <- function(s0, commit_suffix, page_title) {

  s0_str <- formatC(s0, format = "f", digits = 1)  

  # file existence checks (helps debug missing file for sigma0=3.0)
  needed_files <- c(
    file.path(results_dir, sprintf("Sd123MSE_n100_sigma0_%s.csv", s0_str)), # plot A 
    file.path(results_dir, sprintf("Sd123ATLMSE_n100_sigma0_%s.csv", s0_str)), # plot A
    file.path(results_dir, sprintf("Sd123MSE_n200_sigma0_%s.csv", s0_str)), # plot B
    file.path(results_dir, sprintf("Sd123ATLMSE_n200_sigma0_%s.csv", s0_str)), # Plot B
    file.path(results_dir, sprintf("Sd123Type1_CoMMiT%s_sigma0_%s.csv", commit_suffix, s0_str)), # Plot C
    file.path(results_dir, sprintf("Sd123Type1_LDPE_Ridge_sigma0_%s.csv", s0_str)), # Plot C
    file.path(results_dir, sprintf("Sd123Type1_TransLasso_sigma0_%s.csv", s0_str)), # Plot C
    file.path(results_dir, sprintf("Sd123Power_CoMMiT%s_sigma0_%s.csv", commit_suffix, s0_str)), # Plot D
    file.path(results_dir, sprintf("Sd123Power_LDPE_Ridge_sigma0_%s.csv", s0_str)), # Plot D
    file.path(results_dir, sprintf("Sd123Power_TransLasso_sigma0_%s.csv", s0_str)) # Plot D
  )

  # Panel A: MSE  n = 100
 mse100 <- read.csv(
  file.path(results_dir, sprintf("Sd123MSE_n100_sigma0_%s.csv", s0_str)),
  check.names = FALSE
)
  atl100 <- read.csv(
    file.path(results_dir, sprintf("Sd123ATLMSE_n100_sigma0_%s.csv", s0_str)),
    check.names = FALSE
  )
  n_rep  <- nrow(mse100)

  df_mse100 <- data.frame(
    mse = c(
      mse100[["CoMMiT.0"]],     mse100[["Lasso.0"]],     mse100[["Ridge.0"]],
      mse100[["Trans-Lasso.0"]], atl100[["AngleTL.0"]],
      mse100[["CoMMiT.02"]],    mse100[["Lasso.02"]],    mse100[["Ridge.02"]],
      mse100[["Trans-Lasso.02"]], atl100[["AngleTL.02"]]
    ),
    Method = factor(rep(rep(mse_methods, each = n_rep), 2), levels = mse_methods),
    theta2 = factor(rep(c(rep("0", n_rep * 5), rep("0.2", n_rep * 5))))
  )

  p_A <- ggplot(df_mse100, aes(x = theta2, y = mse, fill = Method)) +
    geom_boxplot(outlier.size = 0.8) +
    labs(title = "A", y = "Mean Squared Error",
         x = expression(theta[2])) +
    scale_fill_manual(values = method_colors, drop = FALSE) +
    theme_clean

  # Panel B: MSE  n = 200
  mse200 <- read.csv(
    file.path(results_dir, sprintf("Sd123MSE_n200_sigma0_%s.csv",    s0_str)),
    check.names = FALSE
  )
  atl200 <- read.csv(
    file.path(results_dir, sprintf("Sd123ATLMSE_n200_sigma0_%s.csv", s0_str)),
    check.names = FALSE
  )
  n_rep2 <- nrow(mse200)

  df_mse200 <- data.frame(
    mse = c(
      mse200[["CoMMiT.0"]],     mse200[["Lasso.0"]],     mse200[["Ridge.0"]],
      mse200[["Trans-Lasso.0"]], atl200[["AngleTL.0"]],
      mse200[["CoMMiT.02"]],    mse200[["Lasso.02"]],    mse200[["Ridge.02"]],
      mse200[["Trans-Lasso.02"]], atl200[["AngleTL.02"]]
    ),
    Method = factor(rep(rep(mse_methods, each = n_rep2), 2), levels = mse_methods),
    theta2 = factor(rep(c(rep("0", n_rep2 * 5), rep("0.2", n_rep2 * 5))))
  )

  p_B <- ggplot(df_mse200, aes(x = theta2, y = mse, fill = Method)) +
    geom_boxplot(outlier.size = 0.8) +
    labs(title = "B", y = "Mean Squared Error",
         x = expression(theta[2])) +
    scale_fill_manual(values = method_colors, drop = FALSE) +
    theme_clean

  #  Panel C: Type-I error 
  t1_commit <- read.csv(
    file.path(results_dir, sprintf("Sd123Type1_CoMMiT%s_sigma0_%s.csv", commit_suffix, s0_str)), 
    check.names = FALSE)
  t1_lr <- read.csv(
    file.path(results_dir, sprintf("Sd123Type1_LDPE_Ridge_sigma0_%s.csv", s0_str)),
    check.names = FALSE)
  t1_tl <- read.csv(
    file.path(results_dir, sprintf("Sd123Type1_TransLasso_sigma0_%s.csv", s0_str)),
    check.names = FALSE)
  n_inf <- nrow(t1_commit)

  df_t1 <- data.frame(
    Type1Error = c(
      t1_commit[["CoMMiT.100"]], t1_lr[["LDPE.100"]],
      t1_lr[["Ridge.100"]],      t1_tl[["Trans-Lasso.100"]],
      t1_commit[["CoMMiT.150"]], t1_lr[["LDPE.150"]],
      t1_lr[["Ridge.150"]],      t1_tl[["Trans-Lasso.150"]],
      t1_commit[["CoMMiT.200"]], t1_lr[["LDPE.200"]],
      t1_lr[["Ridge.200"]],      t1_tl[["Trans-Lasso.200"]]
    ),
    Method = factor(rep(rep(inf_methods, each = n_inf), 3), levels = inf_methods),
    n      = factor(rep(c(rep(100, n_inf * 4),
                          rep(150, n_inf * 4),
                          rep(200, n_inf * 4))))
  )

  p_C <- ggplot(df_t1, aes(x = n, y = Type1Error, fill = Method)) +
    geom_boxplot(outlier.size = 0.8) +
    geom_hline(yintercept = 0.05, linetype = "dashed", color = "red") +
    labs(title = "C", y = "Type-I Error", x = expression(n)) +
    scale_fill_manual(values = method_colors, drop = FALSE) +
    theme_clean

  # Panel D: Power
  pw_commit <- read.csv(
    file.path(results_dir, sprintf("Sd123Power_CoMMiT%s_sigma0_%s.csv", commit_suffix, s0_str)),
    check.names = FALSE)
  pw_lr <- read.csv(
    file.path(results_dir, sprintf("Sd123Power_LDPE_Ridge_sigma0_%s.csv", s0_str)),
    check.names = FALSE)
  pw_tl <- read.csv(
    file.path(results_dir, sprintf("Sd123Power_TransLasso_sigma0_%s.csv", s0_str)),
    check.names = FALSE)
  n_pw <- nrow(pw_commit)

  df_pw <- data.frame(
    Power = c(
      pw_commit[["CoMMiT.100"]], pw_lr[["LDPE.100"]],
      pw_lr[["Ridge.100"]],      pw_tl[["Trans-Lasso.100"]],
      pw_commit[["CoMMiT.150"]], pw_lr[["LDPE.150"]],
      pw_lr[["Ridge.150"]],      pw_tl[["Trans-Lasso.150"]],
      pw_commit[["CoMMiT.200"]], pw_lr[["LDPE.200"]],
      pw_lr[["Ridge.200"]],      pw_tl[["Trans-Lasso.200"]]
    ),
    Method = factor(rep(rep(inf_methods, each = n_pw), 3), levels = inf_methods),
    n      = factor(rep(c(rep(100, n_pw * 4),
                          rep(150, n_pw * 4),
                          rep(200, n_pw * 4))))
  )

  p_D <- ggplot(df_pw, aes(x = n, y = Power, fill = Method)) +
    geom_boxplot(outlier.size = 0.8) +
    labs(title = "D", y = "Power", x = expression(n)) +
    scale_fill_manual(values = method_colors, drop = FALSE) +
    theme_clean

  # Shared legend 
  p_legend_src <- ggplot(df_mse100, aes(x = theta2, y = mse, fill = Method)) +
    geom_boxplot() +
    scale_fill_manual(values = method_colors) +
    guides(fill = guide_legend(nrow = 1, title = "Method")) +
    theme(
      legend.position  = "bottom",
      legend.direction = "horizontal",
      legend.title     = element_text(size = 15, face = "bold"),
      legend.text      = element_text(size = 15),
      legend.key.size  = unit(0.5, "cm")
    )
  shared_legend <- g_legend(p_legend_src)

  # Assemble 2×2 grid with page title
  title_grob <- textGrob(
    page_title,
    gp = gpar(fontsize = 15, fontface = "bold")
  )

  grid.arrange(
    arrangeGrob(
      p_A + theme(legend.position = "none"),
      p_C + theme(legend.position = "none"),
      p_B + theme(legend.position = "none"),
      p_D + theme(legend.position = "none"),
      nrow = 2, ncol = 2
    ),
    shared_legend,
    top     = title_grob,
    nrow    = 2,
    heights = c(6, 0.7)
  )
}

#  MAIN LOOP
for (st in settings) {

  pdf_fname <- file.path(output_dir, sprintf("OutFig_CoMMiT_%s.pdf", st$pdf_tag))
  pdf(pdf_fname, width = 14, height = 11)

  for (s0 in st$sigma0s) {
    page_title <- sprintf("%s ", st$label, s0)
    tryCatch(
      make_figure(s0, st$suffix, page_title),
      error = function(e) {
        message(sprintf("  [ERROR] sigma0 = %.1f: %s", s0, conditionMessage(e)))
        grid.newpage()
        grid.text(sprintf("Error for sigma0 = %.1f:\n%s", s0, conditionMessage(e)),
                  gp = gpar(fontsize = 15, col = "red"))
      }
    )
  }

  dev.off()
}
