###########################################################################
# Truncated Distribution                                                  #
#                                                                         #
# Based on Nadarajah, S. and Kotz, S. (2006). R Programs for Computing    #
# Truncated Distributions. Journal of Statistical Software, 16(2), 1-8.   #
###########################################################################

dtrunc <- function(x, spec, a = -Inf, b = Inf, log = FALSE, ...) {
  if (a >= b) stop("Lower bound a is not less than upper bound b.", call. = FALSE)
  if (any(x < a) || any(x > b)) {
    stop("At least one instance of (x < a) or (x > b) found.", call. = FALSE)
  }
  g <- get(paste0("d", spec), mode = "function")
  G <- get(paste0("p", spec), mode = "function")
  denom <- G(b, ...) - G(a, ...)
  if (isTRUE(log)) {
    g(x, log = TRUE, ...) - log(denom)
  } else {
    g(x, ...) / denom
  }
}

extrunc <- function(spec, a = -Inf, b = Inf, ...) {
  f <- function(x) x * dtrunc(x, spec, a = a, b = b, log = FALSE, ...)
  integrate(f, lower = a, upper = b)$value
}

ptrunc <- function(x, spec, a = -Inf, b = Inf, ...) {
  if (a >= b) stop("Lower bound a is not less than upper bound b.", call. = FALSE)
  if (any(x < a) || any(x > b)) {
    stop("At least one instance of (x < a) or (x > b) found.", call. = FALSE)
  }
  G <- get(paste0("p", spec), mode = "function")
  xx <- pmin(pmax(x, a), b)
  Ga <- G(a, ...)
  (G(xx, ...) - Ga) / (G(b, ...) - Ga)
}

qtrunc <- function(p, spec, a = -Inf, b = Inf, ...) {
  if (any(p < 0) || any(p > 1)) stop("p must be in [0,1].", call. = FALSE)
  if (a >= b) stop("Lower bound a is not less than upper bound b.", call. = FALSE)
  G <- get(paste0("p", spec), mode = "function")
  Gin <- get(paste0("q", spec), mode = "function")
  Ga <- G(a, ...)
  Gin(Ga + p * (G(b, ...) - Ga), ...)
}

rtrunc <- function(n, spec, a = -Inf, b = Inf, ...) {
  if (a >= b) stop("Lower bound a is not less than upper bound b.", call. = FALSE)
  qtrunc(runif(n), spec, a = a, b = b, ...)
}

vartrunc <- function(spec, a = -Inf, b = Inf, ...) {
  ex <- extrunc(spec, a = a, b = b, ...)
  f <- function(x) (x - ex)^2 * dtrunc(x, spec, a = a, b = b, log = FALSE, ...)
  sigma2 <- integrate(f, lower = a, upper = b)$value
  list(mean = ex, Ey2 = sigma2 + ex^2, var = sigma2)
}
