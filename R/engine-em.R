########################################################################
# EM ALGORITHM FOR SKEW FAMILY QUANTILE REGRESSION (lqr)
########################################################################

.plot_lqr_envelope <- function(y, x, beta, sigma, p, dist, nu, gamma, short_title = FALSE) {
  n <- length(y)
  res <- y - as.numeric(x %*% beta)
  ind <- as.numeric(res < 0)
  d2s <- sort((res / sigma) * (p - ind))

  if (dist == "normal") {
    xq2 <- qnorm(seq(from = 0.525, to = 0.975, length.out = n), sd = 0.5)
    Xsim <- matrix(abs(rnorm(200L * n, sd = 0.5)), nrow = 200L, ncol = n)
    xlab <- expression(paste("Theoretical ", HN(0.5), " quantiles"))
    main <- if (short_title) "Normal" else paste("Normal model for p =", p, "quantile")
  } else if (dist == "t") {
    xq2 <- qt(seq(from = 0.525, to = 0.975, length.out = n), df = nu) * 0.5
    Xsim <- matrix(abs(rt(200L * n, df = nu)) * 0.5, nrow = 200L, ncol = n)
    xlab <- expression(paste("Theoretical ", HT(0.5, nu), " quantiles"))
    main <- if (short_title) "Student-t" else paste("Student's t model for p =", p, "quantile")
  } else if (dist == "laplace") {
    xq2 <- qexp(ppoints(n), 2)
    Xsim <- matrix(rexp(200L * n, 2), nrow = 200L, ncol = n)
    xlab <- expression(paste("Theoretical ", Exp(0.5), " quantiles"))
    main <- if (short_title) "Laplace" else paste("Laplace model for p =", p, "quantile")
  } else if (dist == "slash") {
    a1 <- ewcdf(gendistSLK(n = 50000L, dist = "slash", nu = nu))
    xq2 <- quantile(a1, ppoints(n))
    Xsim <- matrix(gendistSLK(n = 500L * n, dist = "slash", nu = nu), nrow = 500L, ncol = n)
    xlab <- expression(paste("Theoretical ", HSl(0.5, nu), " quantiles"))
    main <- if (short_title) "Slash" else paste("Slash model for p =", p, "quantile")
  } else {
    sec <- seq(from = 0, to = 6, length.out = 50000L)
    dd <- densdist(di = sec, dens = densNC, nu = nu, gamma = gamma)
    a1 <- ewcdf(x = sec, weights = dd / sum(dd))
    xq2 <- quantile(a1, ppoints(n))
    Xsim <- matrix(gendistSLK(n = 200L * n, dist = "cont", nu = nu, gamma = gamma), nrow = 200L, ncol = n)
    xlab <- expression(paste("Theoretical ", HCN(0.5, nu, gamma), " quantiles"))
    main <- if (short_title) "Cont. Normal" else paste("Contaminated Normal model for p =", p, "quantile")
  }

  Xsim2 <- apply(Xsim, 1L, sort)
  d21 <- apply(Xsim2, 1L, quantile, probs = 0.05)
  d22 <- apply(Xsim2, 1L, quantile, probs = 0.95)
  d2med <- rowMeans(Xsim2)

  fy <- range(d2s, d21, d22, finite = TRUE)
  plot(xq2, d2s, xlab = xlab, ylim = fy,
       ylab = if (short_title) "Sample values" else "Sample values and envelope",
       pch = 20, cex = 0.8, type = "n", main = main)
  polygon(c(rev(xq2), xq2), c(rev(d22), d21), col = "grey80", border = NA)
  points(xq2, d2s, pch = 20, cex = 0.8)
  lines(xq2, d21, lwd = 0.5)
  lines(xq2, d2med)
  lines(xq2, d22, lwd = 0.5)
}

.lqr_em <- function(y, x, p = 0.5, dist = "normal", nu = "", gamma = "",
                    precision = 1e-6, max.iter = 500L,
                    envelope = FALSE, short_title = FALSE) {
  y <- as.numeric(y)
  x <- as.matrix(x)
  n <- length(y)
  d <- ncol(x)
  dist <- .normalize_dist(dist)

  beta <- as.numeric(.solve_safe(crossprod(x), crossprod(x, y)))
  res <- y - as.numeric(x %*% beta)
  sigma2 <- sum(res^2) / max(1L, n - d)
  if (!is.finite(sigma2) || sigma2 < .Machine$double.eps) {
    sigma2 <- .Machine$double.eps
  }
  teta <- c(beta, sqrt(sigma2))

  nu_est <- .is_missing_param(nu)
  gamma_est <- .is_missing_param(gamma)
  if (nu_est && dist == "t") nu <- 4
  if (nu_est && dist == "slash") nu <- 2
  if (nu_est && dist == "cont") nu <- 0.1
  if (gamma_est && dist == "cont") gamma <- 0.1

  E <- rep(1, n)
  criterio <- Inf
  count <- 0L

  while (criterio > precision && count < max.iter) {
    count <- count + 1L
    res <- y - as.numeric(x %*% beta)
    neg <- res <= 0
    w_side <- ifelse(neg, 1 - p, p)
    pvec <- w_side^2

    # E-step
    if (dist == "t") {
      E <- (nu + 1) / (nu + (4 * pvec / sigma2) * (res^2))
    } else if (dist == "laplace") {
      gi <- (res / sqrt(sigma2))^2
      chi <- pmax(2 * gi * pvec, 1e-8)
      E <- Egig(lambda = 0.5, chi = chi, psi = 0.5, func = "1/x")
      E[!is.finite(E)] <- 1
    } else if (dist == "slash") {
      gi <- (res / sqrt(sigma2))^2
      aux1 <- nu + 1.5
      aux3 <- nu + 0.5
      aux2 <- 2 * gi * pvec
      small <- aux2 < 1e-12
      E[small] <- aux3 / aux1
      if (any(!small)) {
        a2 <- aux2[!small]
        lp1 <- pgamma(q = 1, shape = aux1, rate = a2, log.p = TRUE)
        lp3 <- pgamma(q = 1, shape = aux3, rate = a2, log.p = TRUE)
        E[!small] <- (aux3 / a2) * exp(lp1 - lp3)
      }
      E[!is.finite(E)] <- 1
    } else if (dist == "cont") {
      sd_base <- sqrt(sigma2) / (2 * w_side)
      log_a <- log(nu) + dnorm(res, mean = 0, sd = sd_base / sqrt(gamma), log = TRUE)
      log_b <- log1p(-nu) + dnorm(res, mean = 0, sd = sd_base, log = TRUE)
      log_den <- .logsumexp2(log_a, log_b)
      p_a <- exp(log_a - log_den)
      E <- gamma * p_a + (1 - p_a)
      E[!is.finite(E)] <- 1
    }

    # M-step: O(n d^2) without allocating n x n diagonal matrix
    wt <- E * pvec
    den <- crossprod(x, x * wt)
    num <- crossprod(x, y * wt)
    beta <- as.numeric(.solve_safe(den, num))
    res <- y - as.numeric(x %*% beta)
    neg <- res <= 0
    w_side <- ifelse(neg, 1 - p, p)
    pvec <- w_side^2
    wt <- E * pvec
    sigma2 <- 4 * sum(wt * (res^2)) / n
    if (!is.finite(sigma2) || sigma2 < .Machine$double.eps) {
      sigma2 <- .Machine$double.eps
    }
    sigma <- sqrt(sigma2)
    mu_hat <- as.numeric(x %*% beta)

    # Update shape parameters when estimated
    if (nu_est && dist == "t") {
      optnu <- optimize(f = loglikT, interval = c(2, 100), maximum = TRUE,
                        x = y, mu = mu_hat, sigma = sigma, p = p)
      nu <- optnu$maximum
    } else if (nu_est && dist == "slash") {
      optnu <- optimize(f = loglikSl, interval = c(0.05, 10), maximum = TRUE,
                        x = y, mu = mu_hat, sigma = sigma, p = p)
      nu <- optnu$maximum
    } else if (!nu_est && gamma_est && dist == "cont") {
      optgamma <- optimize(f = loglikNC, interval = c(0.001, 0.999), maximum = TRUE,
                           x = y, mu = mu_hat, sigma = sigma, nu = nu, p = p)
      gamma <- optgamma$maximum
    } else if (nu_est && !gamma_est && dist == "cont") {
      optnu <- optimize(f = loglikNC, interval = c(0.001, 0.999), maximum = TRUE,
                        x = y, mu = mu_hat, sigma = sigma, gamma = gamma, p = p)
      nu <- optnu$maximum
    } else if (nu_est && gamma_est && dist == "cont") {
      opt <- optim(par = c(nu, gamma), fn = AUXloglikNC,
                   control = list(fnscale = -1), method = "L-BFGS-B",
                   lower = c(0.001, 0.001), upper = c(0.999, 0.999),
                   x = y, mu = mu_hat, sigma = sigma, p = p)
      nu <- opt$par[1L]
      gamma <- opt$par[2L]
    }

    param <- teta
    teta <- c(beta, sigma)
    criterio <- sqrt(sum((teta - param)^2))
    if (!is.finite(criterio)) {
      criterio <- 0
    }
  }

  sigma <- teta[d + 1L]
  mu_hat <- as.numeric(x %*% beta)
  loglik <- if (dist == "normal") {
    loglikN(y, mu_hat, sigma = sigma, p = p)
  } else if (dist == "t") {
    loglikT(y, mu_hat, sigma = sigma, nu = nu, p = p)
  } else if (dist == "laplace") {
    loglikL(y, mu_hat, sigma = sigma, p = p)
  } else if (dist == "slash") {
    loglikSl(y, mu_hat, sigma = sigma, nu = nu, p = p)
  } else {
    loglikNC(y, mu_hat, sigma = sigma, nu = nu, gamma = gamma, p = p)
  }

  # Mathematically consistent parameter count including estimated shape params
  npar <- d + 1L
  if (dist %in% c("t", "slash") && nu_est) npar <- npar + 1L
  if (dist == "cont") {
    if (nu_est) npar <- npar + 1L
    if (gamma_est) npar <- npar + 1L
  }
  AIC <- -2 * loglik + 2 * npar
  BIC <- -2 * loglik + log(n) * npar
  HQ <- -2 * loglik + 2 * log(log(n)) * npar

  # Empirical Fisher information O(n d^2) without n x n diag()
  res <- y - mu_hat
  w_side <- ifelse(res <= 0, 1 - p, p)
  pvec <- w_side^2
  wt <- E * pvec
  derbetai <- x * ((2 / sigma2) * wt * res)
  dersigmai <- (2 / sigma2) * wt * (res^2) - 1
  gradi <- cbind(derbetai, dersigmai)
  IEI <- crossprod(gradi)
  cov_mat <- .solve_safe(IEI)
  d_cov <- diag(cov_mat)
  SE <- ifelse(is.finite(d_cov) & d_cov >= 0, sqrt(d_cov), NA_real_)
  names(SE) <- c(colnames(x), "sigma")

  zval <- beta / SE[seq_len(d)]
  pval <- 2 * pnorm(abs(zval), lower.tail = FALSE)
  asteriscos <- vapply(pval, defast, character(1L))
  table <- data.frame(beta, SE[seq_len(d)], zval, pval, asteriscos, stringsAsFactors = FALSE)
  rownames(table) <- colnames(x)
  colnames(table) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)", "")

  if (envelope) {
    .plot_lqr_envelope(y, x, beta, sigma, p, dist, nu, gamma, short_title = short_title)
  }

  fitted.values <- mu_hat
  residuals <- y - fitted.values

  out <- list(
    iter = count,
    criterio = criterio,
    theta = teta,
    table = table,
    SE = SE,
    loglik = loglik,
    AIC = AIC,
    BIC = BIC,
    HQ = HQ,
    npar = npar,
    fitted.values = fitted.values,
    residuals = residuals
  )
  if (dist %in% c("t", "slash")) out$nu <- nu
  if (dist == "cont") {
    out$nu <- nu
    out$gamma <- gamma
  }
  out
}
