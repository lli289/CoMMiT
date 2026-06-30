\name{CoMMiT_infer}
\alias{CoMMiT_infer}
\title{Run De-Biased CoMMiT Inference}
\description{
Compute the de-biased CoMMiT estimator and two-sided p-values for testing
microbiome-metabolome associations.
}
\usage{
CoMMiT_infer(
  X,
  y_0,
  Y_aux,
  alpha = 4,
  res.debias = TRUE,
  alpha.true = NULL,
  verbose = FALSE
)
}
\arguments{
\item{X}{Numeric \code{n} by \code{p} design matrix of microbial features.}
\item{y_0}{Numeric length-\code{n} target outcome vector.}
\item{Y_aux}{Numeric \code{n} by \code{K} matrix of selected auxiliary
outcomes.}
\item{alpha}{Integer option passed to \code{\link{CoMMiT}}. Use
\code{alpha = 4} for the manuscript-consistent estimator.}
\item{res.debias}{Logical. If \code{TRUE}, de-bias both the auxiliary
regression estimates and the sparse residual component \code{w}; this is the
manuscript-consistent inference procedure.}
\item{alpha.true}{Optional numeric vector of length \code{K}. Required only when
\code{alpha = 3}.}
\item{verbose}{Logical. If \code{TRUE}, print the estimated target noise
variance.}
}
\value{
A list with:
\item{beta_debiased1}{De-biased estimate of the target coefficient vector.}
\item{p_value1}{Two-sided p-values based on the natural-lasso estimate of
\code{sigma0^2}. These are the manuscript p-values.}
\item{beta_est}{Initial CoMMiT estimate before de-biasing.}
\item{sigma0}{Estimated target noise variance component.}
}
\details{
This function uses \code{natural::nlasso_cv()} to estimate the target noise
variance. The default settings \code{alpha = 4} and \code{res.debias = TRUE}
match the manuscript procedure.
}
\examples{
\dontrun{
set.seed(1)
dat <- sim_dataV2(
  n = 80, p = 100, s = 5, rho = 0.3,
  theta1 = 0.5, theta2 = 0.2,
  sigma0 = 1, sigma1 = 1, sigma2 = 1,
  n_uninformative = 2,
  sigma_uninformative = 1
)
infer <- CoMMiT_infer(dat$X, dat$y0, dat$Y_aux)
head(infer$p_value1)
}
}
