\name{logit.lqr}
\alias{logit.lqr}
\alias{Log.lqr}
\title{Robust Logistic Linear Quantile Regression}
\description{
It performs the logistic transformation in Galarza, Zhang and Lachos (2020) for estimating quantiles of a bounded response in \eqn{(a, b)}. \code{Log.lqr()} is retained as a backward-compatible alias for \code{logit.lqr()}. Log-likelihood and information criteria include the exact change-of-variables Jacobian so they are on the original response scale.
}
\usage{
logit.lqr(formula, data = NULL, subset = NULL,
          p = 0.5, a = 0, b = 1, dist = "normal",
          nu = NULL, gamma = NULL, precision = 1e-6,
          epsilon = 0.001, CI = 0.95, silent = FALSE,
          max.iter = 500)

Log.lqr(formula, data = NULL, subset = NULL,
        p = 0.5, a = 0, b = 1, dist = "normal",
        nu = NULL, gamma = NULL, precision = 1e-6,
        epsilon = 0.001, CI = 0.95, silent = FALSE,
        max.iter = 500)
}
\arguments{
  \item{formula}{an object of class \code{"formula"} describing the model.}
  \item{data}{optional data frame containing the variables in the model.}
  \item{subset}{optional string (e.g., \code{"(type=='A')"}) or logical vector specifying a subset.}
  \item{p}{a single quantile or vector of quantiles in \code{(0, 1)}.}
  \item{a}{lower bound for the response (default \code{0}).}
  \item{b}{upper bound for the response (default \code{1}).}
  \item{dist}{distribution for the transformed error term: \code{"normal"}, \code{"t"}, \code{"laplace"}, \code{"slash"} or \code{"cont"}.}
  \item{nu}{shape parameter (estimated when \code{NULL}).}
  \item{gamma}{contamination scale factor for \code{"cont"} (estimated when \code{NULL}).}
  \item{precision}{convergence tolerance (default \code{1e-6}).}
  \item{epsilon}{non-negative shift ensuring the logistic transform is finite on \eqn{[a, b]} (default \code{0.001}).}
  \item{CI}{confidence level for multi-quantile bands (default \code{0.95}).}
  \item{silent}{logical; if \code{TRUE}, suppresses console output and plots (default \code{FALSE}).}
  \item{max.iter}{maximum number of EM iterations (default \code{500}).}
}
\value{
An invisible object of class \code{c("lqr", "qr")} (or \code{c("lqr_list", "lqr", "qr")} for multiple quantiles). Fitted values and residuals are returned on the original bounded scale \eqn{(a, b)}, and \code{loglik}, \code{AIC}, \code{BIC}, and \code{HQ} include the transformation Jacobian. See \code{\link{lqr}} and \code{\link{lqr-methods}}.
}
\author{Christian E. Galarza <\email{cgalarza88@gmail.com}>, Luis Benites <\email{lbenitess@pucp.edu.pe}> and
Victor H. Lachos <\email{hlachos@uconn.edu}>

Maintainer: Christian E. Galarza <\email{cgalarza88@gmail.com}>
}
\references{
Galarza, C. E., Zhang, P. and Lachos, V. H. (2020). Logistic Quantile Regression for Bounded Outcomes Using a Family of Heavy-Tailed Distributions. Sankhya B. \doi{10.1007/s13571-020-00231-0}.
}
\examples{
\donttest{
data(resistance)
res <- logit.lqr(score ~ type, data = resistance, a = 0, b = 4, dist = "t", silent = TRUE)
summary(res)
exp(coef(res)[2])
}
}
\keyword{bounded}
\keyword{logistic}
\keyword{quantile}
\keyword{regression}
\keyword{skew}
\seealso{\code{\link{logit.best.lqr}}, \code{\link{lqr}}, \code{\link{dSKD}}, \code{\link{lqr-methods}}}
