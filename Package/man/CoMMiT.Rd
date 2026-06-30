\name{CoMMiT}
\alias{CoMMiT}
\title{Estimate the Target Coefficient with CoMMiT}
\description{
Run the CoMMiT estimator for a target outcome using one or more auxiliary
outcomes.
}
\usage{
CoMMiT(X, y_0, Y_aux, alpha = 4, alpha.true = NULL)
}
\arguments{
\item{X}{Numeric \code{n} by \code{p} design matrix of microbial features.}
\item{y_0}{Numeric length-\code{n} target outcome vector.}
\item{Y_aux}{Numeric \code{n} by \code{K} matrix of auxiliary outcomes. Each
column is one auxiliary outcome.}
\item{alpha}{Integer option controlling how the auxiliary weights are estimated.
Use \code{alpha = 4} for the manuscript-consistent estimator. Options
\code{1}, \code{2}, and \code{3} are retained for sensitivity or oracle
simulation checks.}
\item{alpha.true}{Optional numeric vector of length \code{K}. Required only when
\code{alpha = 3}.}
}
\value{
A list with:
\item{alpha_est}{Estimated auxiliary weight vector.}
\item{gamma_est}{\code{p} by \code{K} matrix of auxiliary regression
coefficient estimates.}
\item{w_est}{Estimated sparse residual coefficient vector.}
\item{beta_est}{Estimated target coefficient vector.}
\item{res}{Residual used to estimate and de-bias \code{w}.}
\item{intercept_est}{Estimated intercept for prediction after centering.}
}
\details{
For \code{alpha = 4}, the function first estimates each auxiliary regression,
then jointly estimates the auxiliary weights and sparse residual component by
regressing \code{y_0} on \code{cbind(X \%*\% gamma_est, X)} with no penalty on
the auxiliary weights and an L1 penalty on the residual component. This is the
estimator used in the manuscript.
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
fit <- CoMMiT(dat$X, dat$y0, dat$Y_aux)
names(fit)
}
}
