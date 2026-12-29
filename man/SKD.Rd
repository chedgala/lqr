\name{SKD}
\alias{SKD}
\alias{dSKD}
\alias{pSKD}
\alias{qSKD}
\alias{rSKD}
\title{Skew Family Distributions}
\description{
Density, distribution function, quantile function and random generation for a Skew Family Distribution useful for quantile regression. This family includes skewed versions of the Normal, Student's t, Laplace, Slash and Contaminated Normal distributions, all with location parameter \code{mu}, scale parameter \code{sigma} and skewness parameter \code{p}.
}
\usage{
dSKD(y, mu = 0, sigma = 1, p = 0.5, dist = "normal",
     nu = "", gamma = "", log = FALSE)
pSKD(q, mu = 0, sigma = 1, p = 0.5, dist = "normal",
     nu = "", gamma = "", lower.tail = TRUE)
qSKD(prob, mu = 0, sigma = 1, p = 0.5, dist = "normal",
     nu = "", gamma = "", lower.tail = TRUE)
rSKD(n, mu = 0, sigma = 1, p = 0.5, dist = "normal",
     nu = "", gamma = "")
}
\arguments{
  \item{y, q}{vector of quantiles.}
  \item{prob}{vector of probabilities in \code{[0, 1]}.}
  \item{n}{sample size (positive integer).}
  \item{mu}{location parameter.}
  \item{sigma}{positive scale parameter.}
  \item{p}{skewness parameter in \code{(0, 1)}.}
  \item{dist}{distribution: \code{"normal"}, \code{"t"}, \code{"laplace"}, \code{"slash"} or \code{"cont"}.}
  \item{nu}{degrees of freedom for \code{"t"} (\eqn{\ge 2}), shape parameter for \code{"slash"} (\eqn{> 0}), or outlier proportion for \code{"cont"} (\eqn{\in (0, 1)}). Defaults are used when \code{""} or \code{NULL}.}
  \item{gamma}{scale factor for \code{"cont"} (\eqn{\in (0, 1)}). Defaults to \code{0.1} when \code{""} or \code{NULL}.}
  \item{log}{logical; if \code{TRUE}, returns the log-density.}
  \item{lower.tail}{logical; if \code{TRUE} (default), probabilities are \eqn{P[X \le x]}; otherwise \eqn{P[X > x]}.}
}
\details{
Exact closed-form expressions are used for the density, CDF, and quantile functions of \code{"normal"}, \code{"t"}, and \code{"laplace"}, exact closed-form density and CDF (plus fast bracketed inversion) for \code{"cont"}, and an exact deterministic closed-form density (plus smooth bounded integration and inversion) for \code{"slash"}.
}
\value{
\code{dSKD} gives the (log-)density, \code{pSKD} gives the distribution function, \code{qSKD} gives the quantile function (full double precision), and \code{rSKD} generates random deviates.
}
\references{
Galarza, C., Lachos, V. H., Cabral, C. R. B., & Castro, C. L. (2017). Robust quantile regression using a generalized class of skewed distributions. Stat, 6(1), 113-130. \doi{10.1002/sta4.140}.
}
\author{Christian E. Galarza <\email{cgalarza88@gmail.com}>, Luis Benites <\email{lbenitess@pucp.edu.pe}> and
Victor H. Lachos <\email{hlachos@uconn.edu}>

Maintainer: Christian E. Galarza <\email{cgalarza88@gmail.com}>
}
\seealso{\code{\link{lqr}}, \code{\link{ais}}}
\examples{
\donttest{
sseq <- seq(15, 65, length.out = 500)
dens <- dSKD(y = sseq, mu = 50, sigma = 3, p = 0.75)
plot(sseq, dens, type = "l", lwd = 2, col = "red",
     xlab = "x", ylab = "f(x)", main = "Normal vs. t(4) densities")
lines(sseq, dSKD(y = sseq, mu = 50, sigma = 3, p = 0.75, dist = "t", nu = 4),
      lwd = 2, col = "blue", lty = 2)

prob <- seq(0.001, 0.999, length.out = 200)
idf <- qSKD(prob = prob, mu = 50, sigma = 3, p = 0.25, dist = "cont", nu = 0.3, gamma = 0.1)
plot(prob, idf, type = "l", lwd = 2, col = "gray30",
     xlab = "p", ylab = expression(F^{-1}(p)), main = "Skew Cont. Normal Quantiles")
}
}
\keyword{quantile}
\keyword{distribution}
\keyword{skew}
