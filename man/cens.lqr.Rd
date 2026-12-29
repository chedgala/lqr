\name{cens.lqr}
\alias{cens.lqr}
\title{Skew-t quantile regression for censored and missing data}
\description{
It fits a linear quantile regression model where the error term follows a skewed Student's t (SKT) distribution (Wichitaksorn et al., 2014). The model handles missing and left-, right-, or interval-censored observations simultaneously. Degrees of freedom can be estimated or supplied by the user.
}
\usage{
cens.lqr(y, x, cc, LL, UL, p = 0.5, nu = NULL,
         precision = 1e-6, envelope = FALSE, max.iter = 500)
}
\arguments{
  \item{y}{response vector of length \eqn{n}. Censored/missing observations may be \code{NA}/\code{NaN}.}
  \item{x}{numeric design matrix of dimension \eqn{n \times d}.}
  \item{cc}{binary indicator vector (0 = observed, 1 = censored/missing).}
  \item{LL}{lower limit vector of length \eqn{n} (use \code{-Inf} for left-censored or missing).}
  \item{UL}{upper limit vector of length \eqn{n} (use \code{Inf} for right-censored or missing).}
  \item{p}{single quantile of interest in \code{(0, 1)}.}
  \item{nu}{degrees of freedom (\eqn{> 1}). Estimated via profile likelihood when \code{NULL}.}
  \item{precision}{relative log-likelihood convergence tolerance (default \code{1e-6}).}
  \item{envelope}{logical; if \code{TRUE}, plots a simulated envelope (default \code{FALSE}).}
  \item{max.iter}{maximum number of EM iterations (default \code{500}).}
}
\details{
For censored/missing observations (\code{cc == 1}), \code{LL} must be strictly less than \code{UL} and neither may be \code{NA}. Left-censoring uses \code{LL = -Inf}, right-censoring uses \code{UL = Inf}, interval-censoring uses finite bounds, and missing values use \code{LL = -Inf, UL = Inf}.
}
\value{
An object of class \code{c("lqr", "qr")} containing:
\item{iter}{number of EM iterations.}
\item{criteria}{attained relative convergence criterion.}
\item{beta}{fixed effects estimates.}
\item{sigma}{scale parameter estimate.}
\item{nu}{degrees of freedom (fixed or estimated).}
\item{SE}{standard error estimates.}
\item{table}{inference table for fixed effects.}
\item{loglik}{log-likelihood value.}
\item{AIC, BIC, HQ}{information criteria (counting \code{nu} when estimated).}
\item{npar}{total number of estimated parameters.}
\item{fitted.values}{fitted values.}
\item{imputed.values}{response vector with censored/missing entries imputed.}
\item{residuals}{residuals (\code{imputed.values - fitted.values}).}
}
\author{Christian E. Galarza <\email{cgalarza88@gmail.com}>, Marcelo Bourguignon <\email{m.p.bourguignon@gmail.com}> and
Victor H. Lachos <\email{hlachos@uconn.edu}>

Maintainer: Christian E. Galarza <\email{cgalarza88@gmail.com}>
}
\examples{
\donttest{
data(ais)
y <- ais$BMI
x <- cbind(1, ais$LBM, ais$Sex)
cc <- rep(0, length(y))
LL <- UL <- rep(NA, length(y))
set.seed(1)
ind1 <- sample(seq_along(y), size = 10)
cc[ind1] <- 1
LL[ind1] <- y[ind1] - 10
UL[ind1] <- y[ind1] + 10
y[ind1] <- NA

out <- cens.lqr(y, x, cc, LL, UL, p = 0.5, nu = NULL, envelope = FALSE)
summary(out)
}
}
\references{
Galarza, C., Lachos, V. H. & Bourguignon, M. (2021). A skew-t quantile regression for censored and missing data. Stat, 10(1), e379. \doi{10.1002/sta4.379}.

Wichitaksorn, N., Choy, S. B., & Gerlach, R. (2014). A generalized class of skew distributions and associated robust quantile regression models. Canadian Journal of Statistics, 42(4), 579-596.
}
\keyword{quantile}
\keyword{regression}
\keyword{skew}
\seealso{\code{\link{lqr}}, \code{\link{best.lqr}}, \code{\link{Log.lqr}}, \code{\link{dSKD}}, \code{\link{lqr-methods}}}
