\name{best.lqr}
\alias{best.lqr}
\title{Best Fit in Robust Linear Quantile Regression}
\description{
It finds the best fit distribution in robust linear quantile regression by fitting the Normal, Student's t, Laplace, Slash and Contaminated Normal models. It optionally shows a summary table, envelope plots, and residual histograms with fitted densities for all models.
}
\usage{
best.lqr(formula, data = NULL, subset = NULL,
         p = 0.5, precision = 1e-6, criterion = "AIC",
         max.iter = 500, plot = TRUE, silent = FALSE)
}
\arguments{
\item{formula}{an object of class \code{"formula"} describing the model.}
\item{data}{optional data frame containing the variables in the model.}
\item{subset}{optional string (e.g., \code{"(sex=='F')"}) or logical vector specifying a subset.}
\item{p}{a single quantile in \code{(0, 1)}.}
\item{precision}{convergence tolerance (default \code{1e-6}).}
\item{criterion}{model selection criterion: \code{"AIC"} (default), \code{"BIC"}, \code{"HQ"} or \code{"loglik"}.}
\item{max.iter}{maximum number of EM iterations per distribution (default \code{500}).}
\item{plot}{logical; if \code{TRUE} (default), draws envelope and histogram diagnostic plots.}
\item{silent}{logical; if \code{TRUE}, suppresses console output (default \code{FALSE}).}
}
\details{
The \code{best.lqr()} function finds the best model for one quantile. For fitting a grid of quantiles, use \code{\link{lqr}}.
}
\value{
An invisible object of class \code{c("lqr", "qr")} for the best-fitting model (with the full 4x5 comparison matrix stored in \code{attr(fit, "comparison")}). See \code{\link{lqr}} and \code{\link{lqr-methods}}.
}
\references{
Galarza, C., Lachos, V. H., Cabral, C. R. B., & Castro, C. L. (2017). Robust quantile regression using a generalized class of skewed distributions. Stat, 6(1), 113-130. \doi{10.1002/sta4.140}.
}
\author{Christian E. Galarza <\email{cgalarza88@gmail.com}>, Luis Benites <\email{lbenitess@pucp.edu.pe}> and
Victor H. Lachos <\email{hlachos@uconn.edu}>

Maintainer: Christian E. Galarza <\email{cgalarza88@gmail.com}>
}
\keyword{quantile}
\keyword{regression}
\keyword{skew}
\seealso{\code{\link{lqr}}, \code{\link{Log.lqr}}, \code{\link{Log.best.lqr}}, \code{\link{dSKD}}, \code{\link{lqr-methods}}}
\examples{
\donttest{
data(crabs, package = "MASS")
best.lqr(BD ~ FL, data = crabs, p = 0.75, criterion = "BIC")
}
}
