\name{lqr-methods}
\alias{lqr-methods}
\alias{print.lqr}
\alias{summary.lqr}
\alias{coef.lqr}
\alias{fitted.lqr}
\alias{residuals.lqr}
\alias{logLik.lqr}
\alias{AIC.lqr}
\alias{BIC.lqr}
\alias{extractAIC.lqr}
\alias{nobs.lqr}
\alias{predict.lqr}
\title{S3 Methods for \code{lqr} Objects}
\description{
Standard S3 extractor, summary, information-criterion, and prediction methods for fitted objects of class \code{"lqr"} (and multi-quantile \code{"lqr_list"}) returned by \code{\link{lqr}}, \code{\link{best.lqr}}, \code{\link{logit.lqr}} (\code{Log.lqr}), \code{\link{logit.best.lqr}} (\code{Log.best.lqr}), and \code{\link{cens.lqr}}.
}
\usage{
\method{print}{lqr}(x, digits = 4, ...)
\method{summary}{lqr}(object, ...)
\method{coef}{lqr}(object, ...)
\method{fitted}{lqr}(object, ...)
\method{residuals}{lqr}(object, ...)
\method{logLik}{lqr}(object, ...)
\method{AIC}{lqr}(object, ..., k = 2)
\method{BIC}{lqr}(object, ...)
\method{extractAIC}{lqr}(fit, scale = 0, k = 2, ...)
\method{nobs}{lqr}(object, ...)
\method{predict}{lqr}(object, newdata = NULL, ...)
}
\arguments{
  \item{x, object, fit}{an object of class \code{"lqr"} (or \code{"lqr_list"} where supported).}
  \item{digits}{number of digits to print.}
  \item{scale}{unused; included for consistency with \code{\link[stats]{extractAIC}}.}
  \item{k}{numeric penalty per parameter (default \code{2} for AIC).}
  \item{newdata}{optional data frame for out-of-sample predictions. When omitted, fitted values are returned. For \code{\link{logit.lqr}} and \code{\link{logit.best.lqr}} objects, predictions are automatically transformed back to the bounded interval \eqn{(a, b)}.}
  \item{...}{additional arguments (currently unused).}
}
\value{
\code{logLik.lqr} returns an object of class \code{"logLik"} with attributes \code{df} (number of estimated parameters, including estimated shape parameters \code{nu}/\code{gamma}) and \code{nobs}. \code{extractAIC.lqr} returns a named numeric vector \code{c(edf, AIC)}. \code{AIC.lqr}, \code{BIC.lqr}, and \code{nobs.lqr} return numeric/integer values (or named vectors/lists for multi-quantile fits). \code{predict.lqr}, \code{fitted.lqr}, \code{residuals.lqr}, and \code{coef.lqr} return vectors (single quantile) or matrices (multiple quantiles).
}
\note{
Fitted objects carry class \code{c("lqr", "qr")} (or \code{c("lqr_list", "lqr", "qr")}) to preserve backward compatibility with \code{inherits(fit, "qr")} without colliding with \code{\link[base]{qr}} matrix decompositions.
}
\seealso{\code{\link{lqr}}, \code{\link{best.lqr}}, \code{\link{logit.lqr}}, \code{\link{logit.best.lqr}}, \code{\link{cens.lqr}}}
