\name{ISelect}
\alias{ISelect}
\title{Select Informative Auxiliary Outcomes}
\description{
Select an informative subset of auxiliary outcomes using the microbial
correlation and cross-validation procedure described in the CoMMiT manuscript.
}
\usage{
ISelect(
  X, y0, Y_pool,
  r0 = 0.2, p0 = 0.05,
  K_folds = 5, seed = NULL,
  cv_rule = c("minimum", "one_se")
)
}
\arguments{
\item{X}{Numeric \code{n} by \code{p} design matrix of microbial features.}
\item{y0}{Numeric length-\code{n} target outcome vector.}
\item{Y_pool}{Numeric \code{n} by \code{q} matrix of candidate auxiliary
outcomes. Each column is one candidate auxiliary metabolite.}
\item{r0}{Numeric threshold for absolute microbial correlation. Candidates are
kept if \code{abs(rho_hat) > r0}.}
\item{p0}{Numeric p-value threshold for the microbial-correlation test.
Candidates are kept if \code{p_value < p0}.}
\item{K_folds}{Integer number of cross-validation folds used to choose
the number of ranked auxiliaries.}
\item{seed}{Optional integer random seed for reproducible fold assignment.}
\item{cv_rule}{Rule for choosing the nested-set size. \code{"minimum"}
uses the set with minimum CV MSE. \code{"one_se"} chooses the smallest set
whose CV MSE is within one standard error of the minimum.}
}
\value{
A list with:
\item{selected_idx}{Column indices of \code{Y_pool} selected by the procedure.}
\item{selected_names}{Column names of selected auxiliaries.}
\item{ranked_idx}{Retained candidate indices ordered by decreasing
\code{abs(rho_hat)}.}
\item{ranked_candidates}{Retained candidate names in ranked order.}
\item{rho_hat}{Signed microbial correlations for all candidate auxiliaries.}
\item{r_hat}{Absolute microbial correlations for all candidate auxiliaries.}
\item{p_value}{P-values for all microbial-correlation tests.}
\item{pval}{Same as \code{p_value}, retained for compatibility with older
scripts.}
\item{mse_cv}{K-fold prediction MSE for using the first \code{m} ranked
auxiliaries.}
\item{se_cv}{Standard errors of the fold-specific MSE values.}
\item{m_min}{Number of auxiliaries that minimizes CV MSE.}
\item{m_opt}{Selected number of ranked auxiliaries, or \code{NA} if no
candidates pass the screening thresholds.}
\item{cv_rule}{The CV selection rule used.}
\item{fold_ids}{Fold assignments used in cross-validation.}
}
\details{
The procedure first computes the correlation between each metabolite and each
microbe, then compares the target and auxiliary microbe-correlation profiles.
Candidates passing \code{abs(rho_hat) > r0} and \code{p_value < p0} are ranked
by \code{abs(rho_hat)}. CoMMiT prediction MSE is then evaluated by K-fold
cross-validation for nested sets of ranked auxiliaries.
}
\examples{
\dontrun{
set.seed(1)
dat <- sim_dataV2(
  n = 80, p = 100, s = 5, rho = 0.3,
  theta1 = 0.5, theta2 = 0.2,
  sigma0 = 1, sigma1 = 1, sigma2 = 1,
  n_uninformative = 5,
  sigma_uninformative = 1
)
selection <- ISelect(
  dat$X, dat$y0, dat$Y_aux,
  r0 = 0.2, p0 = 0.05,
  seed = 1, cv_rule = "minimum"
)
selection$selected_names
}
}
