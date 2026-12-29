##########################################################################################
# SKEW FAMILY OF DISTRIBUTIONS (SKD: internal densities, logliks, RNG & exported d/p/q/r)
##########################################################################################

rinvgamma <- function(n, shape = 1, scale = 1) {
  1 / rgamma(n = n, shape = shape, rate = scale)
}

# Log-sum-exp helper for two equal-length vectors
.logsumexp2 <- function(a, b) {
  m <- pmax(a, b)
  out <- rep(-Inf, length(m))
  fin <- is.finite(m)
  if (any(fin)) {
    out[fin] <- m[fin] + log(exp(a[fin] - m[fin]) + exp(b[fin] - m[fin]))
  }
  out
}

# Internal exact densities (log-safe) ----------------------------------------------------

densN <- function(x, mu = 0, sigma = 1, p = 0.5, log = FALSE) {
  w <- ifelse(x <= mu, 1 - p, p)
  sd_i <- sigma / (2 * w)
  ld <- log(2 * ifelse(x <= mu, p, 1 - p)) + dnorm(x, mean = mu, sd = sd_i, log = TRUE)
  if (log) ld else exp(ld)
}

densT <- function(x, mu = 0, sigma = 1, nu = 4, p = 0.5, log = FALSE) {
  w <- ifelse(x < mu, 1 - p, p)
  z2 <- (4 * ((x - mu)^2) / (nu * (sigma^2))) * (w^2)
  log_c <- log(4) + log(p) + log1p(-p) + lgamma((nu + 1) / 2) -
    lgamma(nu / 2) - log(sigma) - 0.5 * log(nu * pi)
  ld <- log_c - 0.5 * (nu + 1) * log1p(z2)
  if (log) ld else exp(ld)
}

densL <- function(x, mu = 0, sigma = 1, p = 0.5, log = FALSE) {
  w <- ifelse(x < mu, 1 - p, p)
  ld <- log(2) + log(p) + log1p(-p) - log(sigma) - 2 * w * abs(x - mu) / sigma
  if (log) ld else exp(ld)
}

densSl <- function(x, mu = 0, sigma = 1, nu = 2, p = 0.5, log = FALSE) {
  # Exact deterministic closed-form density for the skewed slash distribution
  # f(x) = 4*p*(1-p)*nu/(sigma*sqrt(2*pi)) * \int_0^1 u^(nu - 1/2) * exp(-z*u) du
  # where z = 2 * w^2 * ((x - mu)/sigma)^2
  n <- max(length(x), length(mu), length(sigma), length(nu), length(p))
  x <- rep_len(x, n)
  mu <- rep_len(mu, n)
  sigma <- rep_len(sigma, n)
  nu <- rep_len(nu, n)
  p <- rep_len(p, n)

  w <- ifelse(x <= mu, 1 - p, p)
  z <- 2 * (((x - mu) / sigma)^2) * (w^2)
  log_c0 <- log(4) + log(p) + log1p(-p) + log(nu) - log(sigma) - 0.5 * log(2 * pi)
  shape <- nu + 0.5

  ld <- numeric(n)
  inf_x <- is.infinite(z)
  small <- (!inf_x) & (z < 1e-12)
  reg <- (!inf_x) & (!small)

  ld[inf_x] <- -Inf
  if (any(small)) {
    ld[small] <- log_c0[small] - log(shape[small])
  }
  if (any(reg)) {
    zs <- z[reg]
    sh <- shape[reg]
    ld[reg] <- log_c0[reg] + lgamma(sh) - sh * log(zs) +
      pgamma(1, shape = sh, rate = zs, log.p = TRUE)
  }
  if (log) ld else exp(ld)
}

densNC <- function(x, mu = 0, sigma = 1, nu = 0.1, gamma = 0.1, p = 0.5, log = FALSE) {
  ld1 <- log(nu) + densN(x, mu = mu, sigma = sigma / sqrt(gamma), p = p, log = TRUE)
  ld2 <- log1p(-nu) + densN(x, mu = mu, sigma = sigma, p = p, log = TRUE)
  ld <- .logsumexp2(ld1, ld2)
  if (log) ld else exp(ld)
}

# Log-likelihood helpers (exact, log-space) ----------------------------------------------

loglikN <- function(x, mu, sigma, p) {
  sum(densN(x, mu = mu, sigma = sigma, p = p, log = TRUE))
}

loglikT <- function(x, mu, sigma, nu, p) {
  sum(densT(x, mu = mu, sigma = sigma, nu = nu, p = p, log = TRUE))
}

loglikL <- function(x, mu, sigma, p) {
  sum(densL(x, mu = mu, sigma = sigma, p = p, log = TRUE))
}

loglikSl <- function(x, mu, sigma, nu, p) {
  sum(densSl(x, mu = mu, sigma = sigma, nu = nu, p = p, log = TRUE))
}

loglikNC <- function(x, mu, sigma, nu, gamma, p) {
  sum(densNC(x, mu = mu, sigma = sigma, nu = nu, gamma = gamma, p = p, log = TRUE))
}

AUXloglikNC <- function(x, mu, sigma, par, p) {
  sum(densNC(x, mu = mu, sigma = sigma, nu = par[1L], gamma = par[2L], p = p, log = TRUE))
}

# Internal RNG & envelope helpers --------------------------------------------------------

genSLK <- function(n, mu = 0, sigma = 1, p = 0.5, dist = "normal", nu = "", gamma = "") {
  dist <- .normalize_dist(dist)
  if (.is_missing_param(nu)) {
    if (dist == "t") nu <- 4
    if (dist == "slash") nu <- 2
    if (dist == "cont") nu <- 0.1
  }
  if (.is_missing_param(gamma) && dist == "cont") {
    gamma <- 0.1
  }

  rhn <- abs(rnorm(n, mean = 0, sd = 1))
  if (dist == "normal") K <- 1
  if (dist == "t") K <- rinvgamma(n, shape = nu / 2, scale = nu / 2)
  if (dist == "laplace") K <- rexp(n, rate = 1 / 2)
  if (dist == "slash") K <- 1 / rbeta(n, nu, 1)
  if (dist == "cont") K <- 1 / sample(x = c(gamma, 1), size = n, replace = TRUE, prob = c(nu, 1 - nu))

  ind <- ifelse(runif(n) < p, -(1 / (2 * (1 - p))), 1 / (2 * p))
  mu + sigma * sqrt(K) * ind * rhn
}

gendistSLK <- function(n, dist = "normal", nu = "", gamma = "") {
  dist <- .normalize_dist(dist)
  if (.is_missing_param(nu)) {
    if (dist == "t") nu <- 4
    if (dist == "slash") nu <- 2
    if (dist == "cont") nu <- 0.1
  }
  if (.is_missing_param(gamma) && dist == "cont") {
    gamma <- 0.1
  }

  if (dist == "normal") K <- 1
  if (dist == "t") K <- rinvgamma(n, shape = nu / 2, scale = nu / 2)
  if (dist == "laplace") K <- rexp(n, rate = 1 / 2)
  if (dist == "slash") K <- 1 / rbeta(n, nu, 1)
  if (dist == "cont") K <- 1 / sample(x = c(gamma, 1), size = n, replace = TRUE, prob = c(nu, 1 - nu))

  0.5 * sqrt(K) * abs(rnorm(n, mean = 0, sd = 1))
}

densdist <- function(di, dens, ...) {
  mu <- 0; sigma <- 1; p <- 0.5
  a1 <- -(1 - p) / sigma
  b1 <- (1 - p) * mu / sigma
  a2 <- p / sigma
  b2 <- -p * mu / sigma
  abs(1 / a1) * dens(x = (di - b1) / a1, ...) + abs(1 / a2) * dens(x = (di - b2) / a2, ...)
}

# Exact closed-form CDF / quantile helpers -----------------------------------------------

.pSKN_scalar_or_vec <- function(q, mu, sigma, p, lower.tail = TRUE) {
  left <- q <= mu
  res <- numeric(length(q))
  if (any(left)) {
    sd1 <- sigma[left] / (2 * (1 - p[left]))
    cdf <- 2 * p[left] * pnorm(q[left], mean = mu[left], sd = sd1, lower.tail = TRUE)
    res[left] <- if (lower.tail) cdf else 1 - cdf
  }
  if (any(!left)) {
    sd2 <- sigma[!left] / (2 * p[!left])
    surv <- 2 * (1 - p[!left]) * pnorm(q[!left], mean = mu[!left], sd = sd2, lower.tail = FALSE)
    res[!left] <- if (lower.tail) 1 - surv else surv
  }
  pmin(pmax(res, 0), 1)
}

.pSKT_vec <- function(q, mu, sigma, nu, p, lower.tail = TRUE) {
  left <- q <= mu
  res <- numeric(length(q))
  if (any(left)) {
    z1 <- (q[left] - mu[left]) * (2 * (1 - p[left]) / sigma[left])
    cdf <- 2 * p[left] * pt(z1, df = nu[left], lower.tail = TRUE)
    res[left] <- if (lower.tail) cdf else 1 - cdf
  }
  if (any(!left)) {
    z2 <- (q[!left] - mu[!left]) * (2 * p[!left] / sigma[!left])
    surv <- 2 * (1 - p[!left]) * pt(z2, df = nu[!left], lower.tail = FALSE)
    res[!left] <- if (lower.tail) 1 - surv else surv
  }
  pmin(pmax(res, 0), 1)
}

.pSKL_vec <- function(q, mu, sigma, p, lower.tail = TRUE) {
  left <- q < mu
  res <- numeric(length(q))
  if (any(left)) {
    cdf <- p[left] * exp(2 * (1 - p[left]) * (q[left] - mu[left]) / sigma[left])
    res[left] <- if (lower.tail) cdf else 1 - cdf
  }
  if (any(!left)) {
    surv <- (1 - p[!left]) * exp(-2 * p[!left] * (q[!left] - mu[!left]) / sigma[!left])
    res[!left] <- if (lower.tail) 1 - surv else surv
  }
  pmin(pmax(res, 0), 1)
}

.pSKSl_one <- function(q, mu, sigma, nu, p, lower.tail = TRUE) {
  if (is.infinite(q)) {
    if (q < 0) return(if (lower.tail) 0 else 1)
    return(if (lower.tail) 1 else 0)
  }
  if (q == mu) return(if (lower.tail) p else 1 - p)
  # Smooth singularity-free substitution v = u^nu => u = v^(1/nu) in (0, 1)
  if (q < mu) {
    c1 <- 2 * (1 - p) * (q - mu) / sigma
    f <- function(v) pnorm(c1 * v^(0.5 / nu))
    cdf <- 2 * p * integrate(f, lower = 0, upper = 1, rel.tol = 1e-8)$value
    val <- if (lower.tail) cdf else 1 - cdf
  } else {
    c2 <- 2 * p * (q - mu) / sigma
    f <- function(v) pnorm(-c2 * v^(0.5 / nu))
    surv <- 2 * (1 - p) * integrate(f, lower = 0, upper = 1, rel.tol = 1e-8)$value
    val <- if (lower.tail) 1 - surv else surv
  }
  min(max(val, 0), 1)
}

.qSKN_vec <- function(u_low, u_high, mu, sigma, p) {
  res <- numeric(length(u_low))
  is0 <- u_low == 0
  is1 <- u_high == 0
  left <- (!is0) & (!is1) & (u_low < p)
  right <- (!is0) & (!is1) & (u_low >= p)
  res[is0] <- -Inf
  res[is1] <- Inf
  if (any(left)) {
    res[left] <- mu[left] + (sigma[left] / (2 * (1 - p[left]))) *
      qnorm(u_low[left] / (2 * p[left]), lower.tail = TRUE)
  }
  if (any(right)) {
    res[right] <- mu[right] + (sigma[right] / (2 * p[right])) *
      qnorm(u_high[right] / (2 * (1 - p[right])), lower.tail = FALSE)
  }
  res
}

.qSKT_vec <- function(u_low, u_high, mu, sigma, nu, p) {
  res <- numeric(length(u_low))
  is0 <- u_low == 0
  is1 <- u_high == 0
  left <- (!is0) & (!is1) & (u_low < p)
  right <- (!is0) & (!is1) & (u_low >= p)
  res[is0] <- -Inf
  res[is1] <- Inf
  if (any(left)) {
    res[left] <- mu[left] + (sigma[left] / (2 * (1 - p[left]))) *
      qt(u_low[left] / (2 * p[left]), df = nu[left], lower.tail = TRUE)
  }
  if (any(right)) {
    res[right] <- mu[right] + (sigma[right] / (2 * p[right])) *
      qt(u_high[right] / (2 * (1 - p[right])), df = nu[right], lower.tail = FALSE)
  }
  res
}

.qSKL_vec <- function(u_low, u_high, mu, sigma, p) {
  res <- numeric(length(u_low))
  is0 <- u_low == 0
  is1 <- u_high == 0
  left <- (!is0) & (!is1) & (u_low < p)
  right <- (!is0) & (!is1) & (u_low >= p)
  res[is0] <- -Inf
  res[is1] <- Inf
  if (any(left)) {
    res[left] <- mu[left] + (sigma[left] / (2 * (1 - p[left]))) *
      log(u_low[left] / p[left])
  }
  if (any(right)) {
    res[right] <- mu[right] - (sigma[right] / (2 * p[right])) *
      log(u_high[right] / (1 - p[right]))
  }
  res
}

.qSK_uniroot_one <- function(u_low, u_high, mu, sigma, p, dist, nu, gamma) {
  if (u_low == 0) return(-Inf)
  if (u_high == 0) return(Inf)
  if (u_low == p) return(mu)

  if (u_low < p) {
    target_fn <- function(x) {
      val <- if (dist == "cont") {
        nu * .pSKN_scalar_or_vec(x, mu, sigma / sqrt(gamma), p, TRUE) +
          (1 - nu) * .pSKN_scalar_or_vec(x, mu, sigma, p, TRUE)
      } else {
        .pSKSl_one(x, mu, sigma, nu, p, TRUE)
      }
      val - u_low
    }
    hi <- mu
    step <- if (dist == "cont") sigma / sqrt(gamma) else sigma
    lo <- mu - step
    while (target_fn(lo) > 0 && is.finite(lo)) {
      step <- step * 2
      lo <- mu - step
      if (step > 1e12 * sigma) break
    }
    uniroot(target_fn, lower = lo, upper = hi, tol = 1e-10)$root
  } else {
    target_fn <- function(x) {
      val <- if (dist == "cont") {
        nu * .pSKN_scalar_or_vec(x, mu, sigma / sqrt(gamma), p, FALSE) +
          (1 - nu) * .pSKN_scalar_or_vec(x, mu, sigma, p, FALSE)
      } else {
        .pSKSl_one(x, mu, sigma, nu, p, FALSE)
      }
      val - u_high
    }
    lo <- mu
    step <- if (dist == "cont") sigma / sqrt(gamma) else sigma
    hi <- mu + step
    while (target_fn(hi) > 0 && is.finite(hi)) {
      step <- step * 2
      hi <- mu + step
      if (step > 1e12 * sigma) break
    }
    uniroot(target_fn, lower = lo, upper = hi, tol = 1e-10)$root
  }
}

# Exported d/p/q/r SKD API ---------------------------------------------------------------

dSKD <- function(y, mu = 0, sigma = 1, p = 0.5, dist = "normal",
                 nu = "", gamma = "", log = FALSE) {
  dist <- .normalize_dist(dist)
  if (!is.numeric(y) || length(y) == 0L || anyNA(y)) {
    stop("y must be a non-empty numeric vector without NA/NaN.", call. = FALSE)
  }
  if (!is.numeric(sigma) || length(sigma) == 0L || anyNA(sigma) || any(!is.finite(sigma) | sigma <= 0)) {
    stop("sigma must be a positive finite number.", call. = FALSE)
  }
  if (!is.numeric(p) || length(p) == 0L || anyNA(p) || any(!is.finite(p) | p <= 0 | p >= 1)) {
    stop("p must be a real number in (0,1).", call. = FALSE)
  }
  if (!is.numeric(mu) || length(mu) == 0L || anyNA(mu) || any(!is.finite(mu))) {
    stop("mu must be a finite real number.", call. = FALSE)
  }
  if (!is.logical(log) || length(log) != 1L || is.na(log)) {
    stop("log must be TRUE or FALSE.", call. = FALSE)
  }
  .validate_skd_params(dist, nu = nu, gamma = gamma, allow_large_t = TRUE)

  if (.is_missing_param(nu)) {
    if (dist == "t") nu <- 4
    if (dist == "slash") nu <- 2
    if (dist == "cont") nu <- 0.1
  }
  if (.is_missing_param(gamma) && dist == "cont") gamma <- 0.1

  rec <- .recycle_vec(y, mu, sigma, p)
  y <- rec[[1L]]; mu <- rec[[2L]]; sigma <- rec[[3L]]; p <- rec[[4L]]

  if (dist == "normal") return(densN(y, mu = mu, sigma = sigma, p = p, log = log))
  if (dist == "t") return(densT(y, mu = mu, sigma = sigma, nu = rep_len(nu, length(y)), p = p, log = log))
  if (dist == "laplace") return(densL(y, mu = mu, sigma = sigma, p = p, log = log))
  if (dist == "slash") return(densSl(y, mu = mu, sigma = sigma, nu = rep_len(nu, length(y)), p = p, log = log))
  densNC(y, mu = mu, sigma = sigma, nu = rep_len(nu, length(y)),
         gamma = rep_len(gamma, length(y)), p = p, log = log)
}

pSKD <- function(q, mu = 0, sigma = 1, p = 0.5, dist = "normal",
                 nu = "", gamma = "", lower.tail = TRUE) {
  dist <- .normalize_dist(dist)
  if (!is.numeric(q) || length(q) == 0L || anyNA(q)) {
    stop("q must be a non-empty numeric vector without NA/NaN.", call. = FALSE)
  }
  if (!is.numeric(sigma) || length(sigma) == 0L || anyNA(sigma) || any(!is.finite(sigma) | sigma <= 0)) {
    stop("sigma must be a positive finite number.", call. = FALSE)
  }
  if (!is.numeric(p) || length(p) == 0L || anyNA(p) || any(!is.finite(p) | p <= 0 | p >= 1)) {
    stop("p must be a real number in (0,1).", call. = FALSE)
  }
  if (!is.numeric(mu) || length(mu) == 0L || anyNA(mu) || any(!is.finite(mu))) {
    stop("mu must be a finite real number.", call. = FALSE)
  }
  if (!is.logical(lower.tail) || length(lower.tail) != 1L || is.na(lower.tail)) {
    stop("lower.tail must be TRUE or FALSE.", call. = FALSE)
  }
  .validate_skd_params(dist, nu = nu, gamma = gamma, allow_large_t = TRUE)

  if (.is_missing_param(nu)) {
    if (dist == "t") nu <- 4
    if (dist == "slash") nu <- 2
    if (dist == "cont") nu <- 0.1
  }
  if (.is_missing_param(gamma) && dist == "cont") gamma <- 0.1

  rec <- .recycle_vec(q, mu, sigma, p)
  q <- rec[[1L]]; mu <- rec[[2L]]; sigma <- rec[[3L]]; p <- rec[[4L]]
  n <- length(q)

  if (dist == "normal") {
    return(.pSKN_scalar_or_vec(q, mu, sigma, p, lower.tail = lower.tail))
  }
  if (dist == "t") {
    return(.pSKT_vec(q, mu, sigma, rep_len(nu, n), p, lower.tail = lower.tail))
  }
  if (dist == "laplace") {
    return(.pSKL_vec(q, mu, sigma, p, lower.tail = lower.tail))
  }
  if (dist == "cont") {
    nu_v <- rep_len(nu, n)
    gm_v <- rep_len(gamma, n)
    out <- nu_v * .pSKN_scalar_or_vec(q, mu, sigma / sqrt(gm_v), p, lower.tail = lower.tail) +
      (1 - nu_v) * .pSKN_scalar_or_vec(q, mu, sigma, p, lower.tail = lower.tail)
    return(pmin(pmax(out, 0), 1))
  }
  nu_v <- rep_len(nu, n)
  vapply(seq_len(n), function(i) {
    .pSKSl_one(q[i], mu[i], sigma[i], nu_v[i], p[i], lower.tail = lower.tail)
  }, numeric(1L))
}

qSKD <- function(prob, mu = 0, sigma = 1, p = 0.5, dist = "normal",
                 nu = "", gamma = "", lower.tail = TRUE) {
  dist <- .normalize_dist(dist)
  if (!is.numeric(prob) || length(prob) == 0L || anyNA(prob) || any(prob < 0 | prob > 1)) {
    stop("prob must be a real number in [0,1].", call. = FALSE)
  }
  if (!is.numeric(sigma) || length(sigma) == 0L || anyNA(sigma) || any(!is.finite(sigma) | sigma <= 0)) {
    stop("sigma must be a positive finite number.", call. = FALSE)
  }
  if (!is.numeric(p) || length(p) == 0L || anyNA(p) || any(!is.finite(p) | p <= 0 | p >= 1)) {
    stop("p must be a real number in (0,1).", call. = FALSE)
  }
  if (!is.numeric(mu) || length(mu) == 0L || anyNA(mu) || any(!is.finite(mu))) {
    stop("mu must be a finite real number.", call. = FALSE)
  }
  if (!is.logical(lower.tail) || length(lower.tail) != 1L || is.na(lower.tail)) {
    stop("lower.tail must be TRUE or FALSE.", call. = FALSE)
  }
  .validate_skd_params(dist, nu = nu, gamma = gamma, allow_large_t = TRUE)

  if (.is_missing_param(nu)) {
    if (dist == "t") nu <- 4
    if (dist == "slash") nu <- 2
    if (dist == "cont") nu <- 0.1
  }
  if (.is_missing_param(gamma) && dist == "cont") gamma <- 0.1

  u_low <- if (lower.tail) prob else 1 - prob
  u_high <- if (lower.tail) 1 - prob else prob
  rec <- .recycle_vec(u_low, u_high, mu, sigma, p)
  u_low <- rec[[1L]]; u_high <- rec[[2L]]; mu <- rec[[3L]]; sigma <- rec[[4L]]; p <- rec[[5L]]
  n <- length(u_low)

  if (dist == "normal") return(.qSKN_vec(u_low, u_high, mu, sigma, p))
  if (dist == "t") return(.qSKT_vec(u_low, u_high, mu, sigma, rep_len(nu, n), p))
  if (dist == "laplace") return(.qSKL_vec(u_low, u_high, mu, sigma, p))

  nu_v <- rep_len(nu, n)
  gm_v <- if (dist == "cont") rep_len(gamma, n) else rep(NA_real_, n)
  vapply(seq_len(n), function(i) {
    .qSK_uniroot_one(u_low[i], u_high[i], mu[i], sigma[i], p[i], dist, nu_v[i], gm_v[i])
  }, numeric(1L))
}

rSKD <- function(n, mu = 0, sigma = 1, p = 0.5, dist = "normal",
                 nu = "", gamma = "") {
  dist <- .normalize_dist(dist)
  if (length(n) != 1L || !is.numeric(n) || is.na(n) || !is.finite(n) || n <= 0 || n %% 1 != 0) {
    stop("The sample size n must be a positive integer value.", call. = FALSE)
  }
  if (!is.numeric(sigma) || length(sigma) == 0L || anyNA(sigma) || any(!is.finite(sigma) | sigma <= 0)) {
    stop("sigma must be a positive finite number.", call. = FALSE)
  }
  if (!is.numeric(p) || length(p) == 0L || anyNA(p) || any(!is.finite(p) | p <= 0 | p >= 1)) {
    stop("p must be a real number in (0,1).", call. = FALSE)
  }
  if (!is.numeric(mu) || length(mu) == 0L || anyNA(mu) || any(!is.finite(mu))) {
    stop("mu must be a finite real number.", call. = FALSE)
  }
  .validate_skd_params(dist, nu = nu, gamma = gamma, allow_large_t = TRUE)

  genSLK(as.integer(n), mu = mu, sigma = sigma, p = p, dist = dist, nu = nu, gamma = gamma)
}
