\name{logit.best.lqr}
\alias{logit.best.lqr}
\alias{Log.best.lqr}
\title{Best Fit in Robust Logistic Linear Quantile Regression}
\description{
Performs the logistic transformation in Galarza, Zhang and Lachos (2020) for a bounded response in \eqn{(a, b)} and selects the best-fitting error distribution among Normal, Student's t, Laplace, Slash, and Contaminated Normal using Jacobian-adjusted information criteria on the original scale. \code{Log.best.lqr()} is retained as a backward-compatible alias for \code{logit.best.lqr()}.
}
\usage{
logit.best.lqr(formula, data = NULL, subset = NULL,
               p = 0.5, a = 0, b = 1, epsilon = 0.001,
               precision = 1e-6, criterion = "AIC",
               max.iter = 500, plot = TRUE, silent = FALSE)

Log.best.lqr(formula, data = NULL, subset = NULL,
             p = 0.5, a = 0, b = 1, epsilon = 0.001,
             precision = 1e-6, criterion = "AIC",
             max.iter = 500, plot = TRUE, silent = FALSE)
}
\arguments{
  \item{formula}{an object of class \code{"formula"} describing the model.}
  \item{data}{optional data frame containing the variables in the model.}
  \item{subset}{optional string or logical vector specifying a subset.}
  \item{p}{a single quantile in \code{(0, 1)}.}
  \item{a}{lower bound for the response (default \code{0}).}
  \item{b}{upper bound for the response (default \code{1}).}
  \item{epsilon}{non-negative shift ensuring the logistic transform is finite on \eqn{[a, b]} (default \code{0.001}).}
  \item{precision}{convergence tolerance (default \code{1e-6}).}
  \item{criterion}{criterion: \code{"AIC"} (default), \code{"BIC"}, \code{"HQ"} or \code{"loglik"}.}
  \item{max.iter}{maximum number of EM iterations per distribution (default \code{500}).}
  \item{plot}{logical; if \code{TRUE} (default), draws envelope and histogram plots.}
  \item{silent}{logical; if \code{TRUE}, suppresses console output (default \code{FALSE}).}
}
\value{
An invisible object of class \code{c("lqr", "qr")} for the best-fitting model on the original bounded scale (with the full 4x5 comparison matrix in \code{attr(fit, "comparison")}). See \code{\link{logit.lqr}} and \code{\link{lqr-methods}}.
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
res <- logit.best.lqr(score ~ type, data = resistance, a = 0, b = 4, plot = FALSE)
summary(res)
}
}
\keyword{bounded}
\keyword{logistic}
\keyword{quantile}
\keyword{regression}
\keyword{skew}
\seealso{\code{\link{logit.lqr}}, \code{\link{best.lqr}}, \code{\link{dSKD}}, \code{\link{lqr-methods}}}
