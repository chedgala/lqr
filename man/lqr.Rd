\name{lqr}
\alias{lqr}
\title{
Robust Linear Quantile Regression
}
\description{
It fits a robust linear quantile regression model using a family of zero-quantile distributions for the error term. This family includes skewed versions of the Normal, Student's t, Laplace, Slash and Contaminated Normal distributions. It provides estimates and full inference, envelope plots for assessing the fit, and confidence bands when several quantiles are provided simultaneously.
}
\usage{
lqr(formula, data = NULL, subset = NULL,
    p = 0.5, dist = "normal",
    nu = NULL, gamma = NULL,
    precision = 1e-6, envelope = FALSE,
    CI = 0.95, silent = FALSE, max.iter = 500)
}
\arguments{
\item{formula}{
an object of class \code{"formula"} (or one that can be coerced to that class): a symbolic description of the model to be fitted.
}
\item{data}{
an optional data frame, list or environment (or object coercible by \code{as.data.frame} to a data frame) containing the variables in the model. If not found in \code{data}, the variables are taken from \code{environment(formula)}.
}
\item{subset}{
an optional string (e.g., \code{"(Sex==1)"}) or logical vector specifying a subset of observations to be used in the fitting process.
}
\item{p}{
a unique quantile or a vector of quantiles in \code{(0, 1)}.
}
\item{dist}{
distribution for the error term: \code{"normal"}, \code{"t"}, \code{"laplace"}, \code{"slash"} or \code{"cont"}.
}
\item{nu}{
degrees of freedom when \code{dist = "t"}, shape parameter \eqn{\nu > 0} for \code{dist = "slash"}, or outlier proportion \eqn{\nu \in (0, 1)} for \code{dist = "cont"}. Estimated via MLE when \code{NULL}.
}
\item{gamma}{
scale factor \eqn{\gamma \in (0, 1)} for the contaminated normal distribution. Estimated via MLE when \code{NULL}.
}
\item{precision}{
convergence tolerance (default \code{1e-6}).
}
\item{envelope}{
logical; if \code{TRUE}, draws a simulated envelope plot. Default is \code{FALSE}.
}
\item{CI}{
confidence level for confidence bands when a grid of quantiles is provided (default \code{0.95}).
}
\item{silent}{
logical; if \code{TRUE}, suppresses printed output and multi-quantile band plots (default \code{FALSE}).
}
\item{max.iter}{
maximum number of EM iterations (default \code{500}).
}
}
\details{
When a grid of quantiles is provided and \code{silent = FALSE}, a graphical summary with point estimates and confidence bands for model parameters is displayed. Fitted objects support standard S3 methods documented in \code{\link{lqr-methods}}.
}
\value{
An invisible object of class \code{c("lqr", "qr")} (or \code{c("lqr_list", "lqr", "qr")} for multiple quantiles, where each element has the structure below):
\item{iter}{number of iterations.}
\item{criteria}{attained convergence criterion value.}
\item{beta}{fixed effects estimates.}
\item{sigma}{scale parameter estimate for the error term.}
\item{nu}{estimate of \code{nu} parameter (when applicable).}
\item{gamma}{estimate of \code{gamma} parameter (when applicable).}
\item{SE}{Standard Error estimates.}
\item{table}{table containing the inference for the fixed effects parameters.}
\item{loglik}{log-likelihood value.}
\item{AIC}{Akaike information criterion (counting estimated shape parameters).}
\item{BIC}{Bayesian information criterion.}
\item{HQ}{Hannan-Quinn information criterion.}
\item{npar}{total number of estimated parameters.}
\item{fitted.values}{vector containing the fitted values.}
\item{residuals}{vector containing the residuals.}
}
\author{Christian E. Galarza <\email{cgalarza88@gmail.com}>, Luis Benites <\email{lbenitess@pucp.edu.pe}> and
Victor H. Lachos <\email{hlachos@uconn.edu}>

Maintainer: Christian E. Galarza <\email{cgalarza88@gmail.com}>
}
\examples{
\donttest{
data(ais)

## Fitting a median regression with Normal errors
modelF <- lqr(BMI ~ LBM, data = ais, subset = "(Sex==1)")
modelM <- lqr(BMI ~ LBM, data = ais, subset = "(Sex==0)")

plot(ais$LBM, ais$BMI, col = ais$Sex * 2 + 1,
     xlab = "Lean Body Mass", ylab = "Body Mass Index",
     main = "Quantile Regression")
abline(a = modelF$beta[1], b = modelF$beta[2], lwd = 2, col = 3)
abline(a = modelM$beta[1], b = modelM$beta[2], lwd = 2, col = 1)
legend("topleft", legend = c("Male", "Female"), lwd = 2, col = c(1, 3))

## Comparing models for median regression
modelN <- lqr(BMI ~ LBM, data = ais, dist = "normal", silent = TRUE)
modelT <- lqr(BMI ~ LBM, data = ais, dist = "t", silent = TRUE)
modelL <- lqr(BMI ~ LBM, data = ais, dist = "laplace", silent = TRUE)
c(Normal = AIC(modelN), t = AIC(modelT), Laplace = AIC(modelL))
}
}
\references{
Galarza, C., Lachos, V. H., Cabral, C. R. B., & Castro, C. L. (2017). Robust quantile regression using a generalized class of skewed distributions. Stat, 6(1), 113-130. \doi{10.1002/sta4.140}.

Wichitaksorn, N., Choy, S. T., & Gerlach, R. (2014). A generalized class of skew distributions and associated robust quantile regression models. Canadian Journal of Statistics, 42(4), 579-596.
}
\keyword{package}
\keyword{quantile}
\keyword{regression}
\keyword{skew}
\seealso{\code{\link{cens.lqr}}, \code{\link{best.lqr}}, \code{\link{Log.lqr}}, \code{\link{Log.best.lqr}}, \code{\link{dSKD}}, \code{\link{lqr-methods}}}
