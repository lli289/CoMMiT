\name{sim_dataV2}
\alias{sim_dataV2}
\title{Simulate CoMMiT Data with Uninformative Auxiliary Outcomes}
\description{
Generate one target outcome, two informative auxiliary outcomes, and an
arbitrary number of unrelated auxiliary outcomes.
}
\usage{
sim_dataV2(
  n,
  p,
  s,
  rho,
  theta1,
  theta2,
  sigma0,
  sigma1,
  sigma2,
  sigma3 = NULL,
  n_uninformative = 1,
  sigma_uninformative = sigma3,
  theta_uninformative = theta1
)
}
\arguments{
\item{n}{Integer sample size, i.e., the number of subjects.}
\item{p}{Integer number of covariates or microbial features. Must satisfy
\code{p >= (5 + n_uninformative) * s} so unrelated auxiliary support blocks do
not overlap with the informative or target signal blocks.}
\item{s}{Integer sparsity block size. Each nonzero signal block has length
\code{s}.}
\item{rho}{Numeric AR(1) correlation parameter for the design covariance matrix.}
\item{theta1}{Numeric signal size for the informative auxiliary coefficient
vectors \code{beta1} and \code{beta2}.}
\item{theta2}{Numeric signal size for the residual target component.}
\item{sigma0}{Numeric noise standard deviation for the target outcome \code{y0}.}
\item{sigma1}{Numeric noise standard deviation for the first informative
auxiliary outcome \code{y1}.}
\item{sigma2}{Numeric noise standard deviation for the second informative
auxiliary outcome \code{y2}.}
\item{sigma3}{Optional numeric noise standard deviation for \code{y3}. This
argument is retained for backward compatibility. If \code{sigma_uninformative}
is not supplied, \code{sigma3} is used.}
\item{n_uninformative}{Integer number of unrelated auxiliary outcomes to
generate. For example, \code{n_uninformative = 10} creates \code{y3}, ...,
\code{y12}.}
\item{sigma_uninformative}{Numeric scalar or vector of noise standard deviations
for unrelated auxiliary outcomes. Use a scalar for a shared noise level or a
vector of length \code{n_uninformative}.}
\item{theta_uninformative}{Numeric scalar or vector of signal sizes for
\code{beta3}, \code{beta4}, and later unrelated auxiliary coefficient vectors.}
}
\value{
A list containing \code{X}, target outcome \code{y0}, auxiliary outcome matrix
\code{Y_aux}, coefficient matrix \code{beta}, auxiliary coefficient matrix
\code{Beta_aux}, individual auxiliary outcomes \code{y1}, \code{y2},
\code{y3}, ..., and individual coefficient vectors \code{beta0}, \code{beta1},
\code{beta2}, \code{beta3}, ....
}
\details{
The unrelated auxiliary coefficient vectors are supported on disjoint blocks and
are orthogonal to \code{beta0}, \code{beta1}, and \code{beta2} by construction.
This design is useful for evaluating whether the auxiliary selection procedure
can reject uninformative candidates.
}
\examples{
\dontrun{
set.seed(1)
dat <- sim_dataV2(
  n = 100, p = 200, s = 5, rho = 0.3,
  theta1 = 0.5, theta2 = 0.2,
  sigma0 = 1, sigma1 = 1, sigma2 = 1,
  n_uninformative = 10,
  sigma_uninformative = rep(1, 10)
)
colnames(dat$Y_aux)
}
}
