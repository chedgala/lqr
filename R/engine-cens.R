########################################################################
# EM ALGORITHM FOR CENSORED / MISSING SKEW-T QUANTILE REGRESSION
########################################################################

.expSKT_one <- function(a, b, mu, sigma, nu, p) {
  sd1 <- sigma / (2 * (1 - p))
  sd2 <- sigma / (2 * p)
  b1 <- min(mu, b)
  a2 <- max(mu, a)

  L1 <- if (a < b1) {
    max(0, pt((b1 - mu) / sd1, df = nu) - pt((a - mu) / sd1, df = nu))
  } else {
    0
  }
  L2 <- if (a2 < b) {
    max(0, pt((b - mu) / sd2, df = nu) - pt((a2 - mu) / sd2, df = nu))
  } else {
    0
  }

  L <- 2 * p * L1 + 2 * (1 - p) * L2
  if (!is.finite(L) || L <= .Machine$double.xmin) {
    return(list(L = 0, E1 = NA_real_, E2 = NA_real_))
  }

  if (a < b1 && L1 > .Machine$double.xmin) {
    E1 <- meanvarTMD(lower = a, upper = b1, mu = mu, Sigma = sd1^2, nu = nu, dist = "t")
  } else {
    E1 <- list(mean = 0, EYY = 0, varcov = 0)
  }

  if (a2 < b && L2 > .Machine$double.xmin) {
    E2 <- meanvarTMD(lower = a2, upper = b, mu = mu, Sigma = sd2^2, nu = nu, dist = "t")
  } else {
    E2 <- list(mean = 0, EYY = 0, varcov = 0)
  }

  m1 <- (2 / L) * (p * L1 * as.numeric(E1$mean) + (1 - p) * L2 * as.numeric(E2$mean))
  m2 <- (2 / L) * (p * L1 * as.numeric(E1$EYY) + (1 - p) * L2 * as.numeric(E2$EYY))
  list(L = L, E1 = m1, E2 = m2)
}

.meanSKT_one <- function(a, b, mu, sigma, nu, p) {
  sd1 <- sigma / (2 * (1 - p))
  sd2 <- sigma / (2 * p)
  b1 <- min(mu, b)
  a2 <- max(mu, a)

  L1 <- if (a < b1) {
    max(0, pt((b1 - mu) / sd1, df = nu) - pt((a - mu) / sd1, df = nu))
  } else {
    0
  }
  L2 <- if (a2 < b) {
    max(0, pt((b - mu) / sd2, df = nu) - pt((a2 - mu) / sd2, df = nu))
  } else {
    0
  }

  L <- 2 * p * L1 + 2 * (1 - p) * L2
  if (!is.finite(L) || L <= .Machine$double.xmin) {
    if (is.finite(a) && is.finite(b)) return(0.5 * (a + b))
    if (is.finite(a)) return(max(mu, a))
    if (is.finite(b)) return(min(mu, b))
    return(mu)
  }

  E1 <- if (a < b1 && L1 > .Machine$double.xmin) {
    as.numeric(onlymeanTMD(lower = a, upper = b1, mu = mu, Sigma = sd1^2, nu = nu, dist = "t"))
  } else {
    0
  }
  E2 <- if (a2 < b && L2 > .Machine$double.xmin) {
    as.numeric(onlymeanTMD(lower = a2, upper = b, mu = mu, Sigma = sd2^2, nu = nu, dist = "t"))
  } else {
    0
  }

  (2 / L) * (p * L1 * E1 + (1 - p) * L2 * E2)
}

.pSKT_interval_one <- function(a, b, mu, sigma, nu, p) {
  sd1 <- sigma / (2 * (1 - p))
  sd2 <- sigma / (2 * p)
  b1 <- min(mu, b)
  a2 <- max(mu, a)

  L1 <- if (a < b1) {
    max(0, pt((b1 - mu) / sd1, df = nu) - pt((a - mu) / sd1, df = nu))
  } else {
    0
  }
  L2 <- if (a2 < b) {
    max(0, pt((b - mu) / sd2, df = nu) - pt((a2 - mu) / sd2, df = nu))
  } else {
    0
  }

  min(max(2 * p * L1 + 2 * (1 - p) * L2, 0), 1)
}

.vecpSKT_int <- function(a, b, mu, sigma, nu, p) {
  m <- length(mu)
  vapply(seq_len(m), function(i) {
    .pSKT_interval_one(a[i], b[i], mu[i], sigma, nu, p)
  }, numeric(1L))
}

.vecmeanSKT_int <- function(a, b, mu, sigma, nu, p) {
  m <- length(mu)
  vapply(seq_len(m), function(i) {
    .meanSKT_one(a[i], b[i], mu[i], sigma, nu, p)
  }, numeric(1L))
}

.vecexpSKT_int <- function(a, b, mu, sigma, nu, p) {
  m <- length(mu)
  out <- matrix(NA_real_, nrow = m, ncol = 3L)
  for (i in seq_len(m)) {
    ei <- .expSKT_one(a[i], b[i], mu[i], sigma, nu, p)
    out[i, 1L] <- ei$L
    out[i, 2L] <- ei$E1
    out[i, 3L] <- ei$E2
  }
  out
}

# Keep legacy internal symbol names if referenced internally
pSKT <- .pSKT_interval_one
meanSKT <- .meanSKT_one
expSKT <- .expSKT_one
vecpSKT <- Vectorize(.pSKT_interval_one)
vecmeanSKT <- Vectorize(.meanSKT_one)
vecexpSKT <- Vectorize(.expSKT_one)

cens.lqr <- function(y, x, cc, LL, UL, p = 0.5, nu = NULL,
                     precision = 1e-6, envelope = FALSE, max.iter = 500) {
  cl <- match.call()
  y <- as.numeric(y)
  x <- as.matrix(x)
  cc <- as.numeric(cc)
  LL <- as.numeric(LL)
  UL <- as.numeric(UL)
  n <- length(y)
  d <- ncol(x)

  if (n == 0L || d == 0L) stop("y and x must be non-empty.", call. = FALSE)
  if (!is.numeric(x) || anyNA(x) || any(!is.finite(x))) {
    stop("x must contain only finite numeric values without NA.", call. = FALSE)
  }
  if (nrow(x) != n) stop("x must have the same number of rows as length(y).", call. = FALSE)
  if (length(cc) != n || anyNA(cc) || !all(cc %in% c(0, 1))) {
    stop("cc must be a binary (0/1) vector of length(y) without NA.", call. = FALSE)
  }
  if (length(LL) != n || length(UL) != n) {
    stop("LL and UL must have length equal to length(y).", call. = FALSE)
  }
  if (!is.numeric(p) || length(p) != 1L || is.na(p) || !is.finite(p) || p <= 0 || p >= 1) {
    stop("p must be a real number in (0,1).", call. = FALSE)
  }
  if (!is.null(nu) && (!is.numeric(nu) || length(nu) != 1L || is.na(nu) || !is.finite(nu) || nu <= 1)) {
    stop("nu must be a finite real number greater than 1.", call. = FALSE)
  }
  if (!is.numeric(precision) || length(precision) != 1L || is.na(precision) ||
      !is.finite(precision) || precision <= 0) {
    stop("precision must be a positive finite value.", call. = FALSE)
  }
  if (!is.logical(envelope) || length(envelope) != 1L || is.na(envelope)) {
    stop("envelope must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(max.iter) || length(max.iter) != 1L || is.na(max.iter) ||
      !is.finite(max.iter) || max.iter < 1 || max.iter %% 1 != 0) {
    stop("max.iter must be a positive integer.", call. = FALSE)
  }
  max.iter <- as.integer(max.iter)

  ind1 <- (cc == 1)
  n_cens <- sum(ind1)
  n_obs <- n - n_cens
  if (n_obs <= d) {
    stop("Number of uncensored observations must exceed the number of columns in x.", call. = FALSE)
  }
  if (anyNA(y[!ind1]) || any(!is.finite(y[!ind1]))) {
    stop("Uncensored observations (cc == 0) in y must be finite without NA.", call. = FALSE)
  }
  if (n_cens > 0L) {
    if (anyNA(LL[ind1]) || anyNA(UL[ind1])) {
      stop("LL and UL must not contain NA for censored/missing observations (cc == 1).", call. = FALSE)
    }
    if (any(LL[ind1] >= UL[ind1])) {
      stop("LL must be strictly less than UL for all censored/missing observations.", call. = FALSE)
    }
  }

  LI <- LL
  LS <- UL
  x_obs <- x[!ind1, , drop = FALSE]
  y_obs <- y[!ind1]
  x_cens <- if (n_cens > 0L) x[ind1, , drop = FALSE] else NULL

  likefun <- function(nu_val, beta_cur, sigma_cur) {
    ll_obs <- loglikT(y_obs, as.numeric(x_obs %*% beta_cur), sigma = sigma_cur, nu = nu_val, p = p)
    if (n_cens > 0L) {
      Lvec <- .vecpSKT_int(LI[ind1], LS[ind1], as.numeric(x_cens %*% beta_cur), sigma_cur, nu_val, p)
      Lvec <- pmax(Lvec, .Machine$double.xmin)
      ll_obs + sum(log(Lvec))
    } else {
      ll_obs
    }
  }

  # Initial values via quantile regression on uncensored observations
  rq_fit <- suppressWarnings(tryCatch(
    quantreg::rq(y_obs ~ x_obs - 1, tau = p)$coefficients,
    error = function(e) NULL
  ))
  if (is.null(rq_fit) || any(!is.finite(rq_fit))) {
    beta <- as.numeric(.solve_safe(crossprod(x_obs), crossprod(x_obs, y_obs)))
  } else {
    beta <- as.numeric(rq_fit)
  }
  sigma2 <- sum((y_obs - as.numeric(x_obs %*% beta))^2) / max(1L, n_obs - d)
  if (!is.finite(sigma2) || sigma2 < .Machine$double.eps) sigma2 <- .Machine$double.eps
  sigma <- sqrt(sigma2)

  nu.old <- nu
  if (is.null(nu.old)) nu <- 4

  yest <- y
  ypred <- y
  ypred2 <- y^2
  if (n_cens > 0L) {
    yest[ind1] <- .vecmeanSKT_int(LI[ind1], LS[ind1], as.numeric(x_cens %*% beta), sigma, nu, p)
  }

  criterio <- Inf
  like.old <- likefun(nu, beta, sigma)
  like <- like.old
  count <- 0L
  EU <- rep(1, n)
  xi <- rep(0.5, n)

  while (criterio > precision && count < max.iter) {
    count <- count + 1L

    # E-step
    mu_all <- as.numeric(x %*% beta)
    if (n_cens > 0L) {
      yest[ind1] <- .vecmeanSKT_int(LI[ind1], LS[ind1], mu_all[ind1], sigma, nu, p)
    }
    izq <- (yest - mu_all) <= 0
    xi[izq] <- 1 - p
    xi[!izq] <- p
    zi <- (yest - mu_all) / sigma
    EU <- (nu + 1) / (nu + 4 * (xi^2) * (zi^2))
    ypred[!ind1] <- y_obs
    ypred2[!ind1] <- y_obs^2

    if (n_cens > 0L) {
      nnu2 <- nu / (nu + 2)
      Lvec <- .vecpSKT_int(LI[ind1], LS[ind1], mu_all[ind1], sigma, nu, p)
      Lvec2 <- .vecexpSKT_int(LI[ind1], LS[ind1], mu_all[ind1], sqrt(nnu2) * sigma, nu + 2, p)
      valid <- is.finite(Lvec) & (Lvec > .Machine$double.xmin) &
        is.finite(Lvec2[, 1L]) & is.finite(Lvec2[, 2L]) & is.finite(Lvec2[, 3L]) &
        (Lvec2[, 1L] > 0)
      if (any(valid)) {
        idx_v <- which(ind1)[valid]
        EU[idx_v] <- Lvec2[valid, 1L] / Lvec[valid]
        ypred[idx_v] <- Lvec2[valid, 2L]
        ypred2[idx_v] <- Lvec2[valid, 3L]
      }
      if (any(!valid)) {
        idx_b <- which(ind1)[!valid]
        ypred[idx_b] <- yest[idx_b]
        ypred2[idx_b] <- yest[idx_b]^2
      }
    }

    # M-step (O(n d^2), no n x n matrix allocation)
    pvec <- xi^2
    wt <- EU * pvec
    wt[!is.finite(wt) | wt < 0] <- 0
    den <- crossprod(x, x * wt)
    num <- crossprod(x, ypred * wt)
    beta_new <- as.numeric(.solve_safe(den, num))
    if (all(is.finite(beta_new))) beta <- beta_new

    mu_all <- as.numeric(x %*% beta)
    quad_vec <- pmax(0, ypred2 - 2 * ypred * mu_all + mu_all^2)
    sigma2_new <- (4 / n) * sum(wt * quad_vec)
    if (is.finite(sigma2_new) && sigma2_new > .Machine$double.eps) {
      sigma2 <- sigma2_new
      sigma <- sqrt(sigma2)
    }

    # Profile update for nu (starts at nu = 2 so meanvarTMD/onlymeanTMD always have nu > 1)
    if (is.null(nu.old)) {
      l10 <- likefun(10, beta, sigma)
      l11 <- likefun(11, beta, sigma)
      if (is.finite(l10) && is.finite(l11) && (l10 - l11 > 0)) {
        grid0 <- 2:10
      } else {
        l20 <- likefun(20, beta, sigma)
        l21 <- likefun(21, beta, sigma)
        if (is.finite(l20) && is.finite(l21) && (l20 - l21 > 0)) {
          grid0 <- 11:20
        } else {
          l30 <- likefun(30, beta, sigma)
          l31 <- likefun(31, beta, sigma)
          if (is.finite(l30) && is.finite(l31) && (l30 - l31 > 0)) {
            grid0 <- 21:30
          } else {
            grid0 <- c(seq(30, 60, by = 5), seq(70, 100, by = 10), 200, 300)
          }
        }
      }
      likeseq <- vapply(grid0, likefun, numeric(1L), beta_cur = beta, sigma_cur = sigma)
      if (any(is.finite(likeseq))) {
        best_i <- which.max(likeseq)
        like <- likeseq[best_i]
        nu <- grid0[best_i]
      }
    } else {
      like <- likefun(nu, beta, sigma)
    }

    if (!is.finite(like) || !is.finite(like.old)) {
      criterio <- 0
    } else {
      criterio <- abs(like - like.old) / max(1, abs(like.old))
    }
    like.old <- like
  }

  # Refine decimal nu
  if (is.null(nu.old)) {
    lo_nu <- max(1.05, nu - 0.7)
    hi_nu <- min(300, nu + 0.7)
    optnu <- optimize(f = likefun, interval = c(lo_nu, hi_nu), maximum = TRUE,
                      beta_cur = beta, sigma_cur = sigma)
    if (is.finite(optnu$objective)) {
      like <- optnu$objective
      nu <- round(optnu$maximum, 2)
    }
  }

  npar <- d + 1L + if (is.null(nu.old)) 1L else 0L
  AIC <- -2 * like + 2 * npar
  BIC <- -2 * like + log(n) * npar
  HQ <- -2 * like + 2 * log(log(n)) * npar

  fitted.values <- as.numeric(x %*% beta)
  imputed.values <- y
  if (n_cens > 0L) {
    imputed.values[ind1] <- .vecmeanSKT_int(LI[ind1], LS[ind1], fitted.values[ind1], sigma, nu, p)
  }
  residuals <- imputed.values - fitted.values

  # Empirical Fisher information O(n d^2)
  pvec <- xi^2
  wt <- EU * pvec
  wt[!is.finite(wt) | wt < 0] <- 0
  derbetai <- x * ((4 / sigma2) * wt * (ypred - fitted.values))
  quad_vec <- ypred2 - 2 * ypred * fitted.values + fitted.values^2
  dersigmai <- -1 / sigma + (4 / sigma^3) * wt * quad_vec
  gradi <- cbind(derbetai, dersigmai)
  gradi[!is.finite(gradi)] <- 0
  IEI <- crossprod(gradi)
  cov_mat <- .solve_safe(IEI)
  d_cov <- diag(cov_mat)
  SE <- ifelse(is.finite(d_cov) & d_cov >= 0, sqrt(d_cov), NA_real_)
  coef_names <- if (!is.null(colnames(x))) colnames(x) else paste0("beta", seq_len(d))
  names(SE) <- c(coef_names, "sigma")
  names(beta) <- coef_names

  zval <- beta / SE[seq_len(d)]
  pval <- 2 * pnorm(abs(zval), lower.tail = FALSE)
  asteriscos <- vapply(pval, defast, character(1L))
  table <- data.frame(
    round(beta, 5),
    round(SE[seq_len(d)], 5),
    round(zval, 5),
    round(pval, 5),
    asteriscos,
    stringsAsFactors = FALSE
  )
  rownames(table) <- coef_names
  colnames(table) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)", "")

  if (envelope) {
    muc <- imputed.values - fitted.values
    Ind <- as.numeric(muc < 0)
    d2_raw <- (muc / sigma) * (p - Ind)
    ord <- order(d2_raw)
    d2s <- d2_raw[ord]
    cens_ord <- ind1[ord]

    qseq <- seq(1 / n, 0.99, length.out = n)
    xq2 <- qt(qseq / 2 + 0.5, df = nu) * 0.5
    Xsim <- matrix(abs(rt(500L * n, df = nu)) * 0.5, nrow = 500L, ncol = n)
    Xsim2 <- apply(Xsim, 1L, sort)
    d21 <- apply(Xsim2, 1L, quantile, probs = 0.05)
    d22 <- apply(Xsim2, 1L, quantile, probs = 0.95)
    d2med <- apply(Xsim2, 1L, median)

    fy <- range(d2s, d21, d22, finite = TRUE)
    exp2 <- bquote("Theoretical HT(0.5," * nu == .(nu) * ") quantiles")
    plot(xq2, d2s, xlab = exp2, ylim = fy,
         ylab = "Sample values and envelope", pch = 20, cex = 0.8, type = "n",
         main = paste0("Student's t censored QR model (p = ", p, ")"))
    polygon(c(rev(xq2), xq2), c(rev(d22), d21), col = "grey80", border = NA)
    pchs <- ifelse(cens_ord, 4L, 1L)
    cols <- ifelse(cens_ord, 4L, 1L)
    points(xq2, d2s, pch = pchs, cex = 1, col = cols)
    lines(xq2, d21, lwd = 0.5)
    lines(xq2, d2med)
    lines(xq2, d22, lwd = 0.5)
  }

  out <- list(
    iter = count,
    criteria = criterio,
    beta = beta,
    sigma = sigma,
    nu = nu,
    SE = SE,
    table = table,
    loglik = like,
    AIC = AIC,
    BIC = BIC,
    HQ = HQ,
    npar = npar,
    fitted.values = fitted.values,
    imputed.values = imputed.values,
    residuals = residuals
  )
  class(out) <- c("lqr", "qr")
  attr(out, "dist") <- "t"
  attr(out, "p") <- p
  attr(out, "n") <- n
  attr(out, "npar") <- npar
  attr(out, "censored") <- TRUE
  attr(out, "call") <- cl
  out
}
