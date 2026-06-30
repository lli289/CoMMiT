\name{sim_data}
\alias{sim_data}
\title{Simulate CoMMiT Data with Two Informative Auxiliary Outcomes}
\description{
Generate one target outcome and two informative auxiliary outcomes under the
simulation design used for the CoMMiT manuscript.
}
\usage{
sim_data(n, p, s, rho, theta1, theta2, sigma0, sigma1, sigma2)
}
\arguments{
\item{n}{Integer sample size, i.e., the number of subjects.}
\item{p}{Integer number of covariates or microbial features.}
\item{s}{Integer sparsity block size. Each nonzero signal block has length \code{s}.}
\item{rho}{Numeric AR(1) correlation parameter for the design covariance matrix,
where \code{Sigma[j, k] = rho^abs(j - k)}.}
\item{theta1}{Numeric signal size for the two informative auxiliary coefficient
vectors \code{beta1} and \code{beta2}.}
\item{theta2}{Numeric signal size for the residual target component. When
\code{theta2 = 0}, the target coefficient vector lies exactly in the span of
\code{beta1} and \code{beta2}.}
\item{sigma0}{Numeric noise standard deviation for the target outcome \code{y0}.}
\item{sigma1}{Numeric noise standard deviation for the first auxiliary outcome
\code{y1}.}
\item{sigma2}{Numeric noise standard deviation for the second auxiliary outcome
\code{y2}.}
}
\value{
A list with \code{X}, \code{y0}, \code{y1}, \code{y2}, the coefficient matrix
\code{beta}, and individual coefficient vectors \code{beta0}, \code{beta1}, and
\code{beta2}.
}
\details{
The target coefficient is constructed as
\code{beta0 = beta1 - 0.5 * beta2 + omega}, where \code{omega} is controlled by
\code{theta2}. The design matrix is generated from a multivariate normal
distribution with AR(1) covariance.
}
\examples{
\dontrun{
set.seed(1)
dat <- sim_data(
  n = 100, p = 300, s = 20, rho = 0.3,
  theta1 = 0.3, theta2 = 0.2,
  sigma0 = 1, sigma1 = 0.1, sigma2 = 0.1
)
str(dat)
}
}
