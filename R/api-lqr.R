########################################################################
# PUBLIC API: lqr, best.lqr, Log.lqr, Log.best.lqr
########################################################################

.build_lqr_object <- function(out, x, dist, p, n, call = NULL,
                              terms_obj = NULL, xlevels = NULL,
                              logistic = NULL, best_table = NULL) {
  d <- ncol(x)
  beta <- out$theta[seq_len(d)]
  names(beta) <- colnames(x)
  sigma <- out$theta[d + 1L]

  obj <- list(
    iter = out$iter,
    criteria = out$criterio,
    beta = beta,
    sigma = sigma
  )
  if (dist %in% c("t", "slash")) obj$nu <- out$nu
  if (dist == "cont") {
    obj$nu <- out$nu
    obj$gamma <- out$gamma
  }
  obj$SE <- out$SE
  obj$table <- out$table
  obj$loglik <- out$loglik
  obj$AIC <- out$AIC
  obj$BIC <- out$BIC
  obj$HQ <- out$HQ
  obj$npar <- out$npar
  obj$fitted.values <- out$fitted.values
  obj$residuals <- out$residuals

  class(obj) <- c("lqr", "qr")
  attr(obj, "dist") <- dist
  attr(obj, "p") <- p
  attr(obj, "n") <- n
  attr(obj, "npar") <- out$npar
  attr(obj, "call") <- call
  attr(obj, "terms") <- terms_obj
  attr(obj, "xlevels") <- xlevels
  attr(obj, "logistic") <- logistic
  if (!is.null(best_table)) attr(obj, "comparison") <- best_table
  obj
}

.print_fit_body <- function(out, dist, p, x, compact = FALSE) {
  if (compact) {
    cat("\n-------------\n")
    cat("Quantile:", p, "\n\n")
    cat("sigma =", round(out$theta[ncol(x) + 1L], 5), "\n")
  } else {
    cat("Distribution:", dist, "\n")
    cat("Quantile:", p, "\n\n")
    cat("Estimates:\n\n")
    print(out$table)
    cat("---\n")
    cat("Signif. codes:  0 \"***\" 0.001 \"**\" 0.01 \"*\" 0.05 \".\" 0.1 \" \" 1\n\n")
    cat("sigma =", out$theta[ncol(x) + 1L], "\n")
  }
  if (dist %in% c("t", "slash")) {
    cat("nu    =", out$nu, "\n")
  } else if (dist == "cont") {
    cat("nu    =", out$nu, "\n")
    cat("gamma =", out$gamma, "\n")
  }
  cat("\nModel selection criteria:\n\n")
  critFin <- round(matrix(c(out$loglik, out$AIC, out$BIC, out$HQ), nrow = 1L), digits = 3)
  dimnames(critFin) <- list("Value", c("Loglik", "AIC", "BIC", "HQ"))
  print(critFin)
  cat("\n")
}

.plot_multi_p_bands <- function(obj_list, p, x, CI) {
  d <- length(obj_list[[1L]]$beta)
  betas <- matrix(NA_real_, nrow = length(p), ncol = d + 1L)
  eps <- matrix(NA_real_, nrow = length(p), ncol = d + 1L)
  for (i in seq_along(p)) {
    betas[i, ] <- c(obj_list[[i]]$beta, obj_list[[i]]$sigma)
    eps[i, ] <- obj_list[[i]]$SE[seq_len(d + 1L)]
  }
  z_crit <- qnorm(1 - (1 - CI) / 2)
  LIMSUP <- t(betas + z_crit * eps)
  LIMINF <- t(betas - z_crit * eps)

  labels <- vector("list", d + 1L)
  for (i in seq_len(d)) labels[[i]] <- colnames(x)[i]
  labels[[d + 1L]] <- bquote(sigma)

  nrows <- if ((d + 1L) %% 2L == 0L) (d + 1L) %/% 2L else ((d + 1L) %/% 2L) + 1L
  op <- par(mfrow = c(nrows, 2L), mar = c(4, 4.5, 1, 0.5), oma = c(0, 0, 2, 0))
  on.exit(par(op), add = TRUE)

  for (i in seq_len(d + 1L)) {
    if (length(p) < 4L) {
      ymin <- min(betas[, i], LIMSUP[i, ], LIMINF[i, ], na.rm = TRUE)
      ymax <- max(betas[, i], LIMSUP[i, ], LIMINF[i, ], na.rm = TRUE)
      pad <- 2 * mean(eps[, i], na.rm = TRUE)
      if (!is.finite(pad)) pad <- 0
      plot(p, betas[, i], ylim = c(ymin - pad, ymax + pad),
           xaxt = "n", type = "n", xlab = "quantiles", ylab = labels[[i]])
      axis(side = 1, at = p)
      polygon(c(p, rev(p)), c(LIMSUP[i, ], rev(LIMINF[i, ])), col = "gray50", border = NA)
      lines(p, betas[, i])
      lines(p, LIMSUP[i, ])
      lines(p, LIMINF[i, ])
      abline(h = 0, lty = 2)
    } else {
      sp <- smooth.spline(p, betas[, i], spar = 0.1)
      spU <- smooth.spline(p, betas[, i] + z_crit * eps[, i], spar = 0.1)
      spL <- smooth.spline(p, betas[, i] - z_crit * eps[, i], spar = 0.1)
      pad <- 2 * mean(eps[, i], na.rm = TRUE)
      if (!is.finite(pad)) pad <- 0
      plot(p, betas[, i], type = "n", xaxt = "n", xlab = "quantiles", lwd = 2,
           ylim = c(min(spL$y) - pad, max(spU$y) + pad), ylab = labels[[i]])
      axis(side = 1, at = p)
      polygon(c(spL$x, rev(spU$x)), c(spU$y, rev(spL$y)), col = "gray50", border = NA)
      lines(p, betas[, i], type = "l", lwd = 1)
      lines(spU, lwd = 1)
      lines(spL, lwd = 1)
      abline(h = 0, lty = 2)
    }
  }
  title(sprintf("Point estimates and %s%% CI for model parameters", format(round(CI * 100, 1))),
        outer = TRUE)
}

lqr <- function(formula, data = NULL, subset = NULL, p = 0.5,
                dist = "normal", nu = NULL, gamma = NULL,
                precision = 1e-6, envelope = FALSE, CI = 0.95,
                silent = FALSE, max.iter = 500) {
  cl <- match.call()
  xy <- get_xy(formula0 = formula, data0 = data, subset0 = subset)
  val <- .validate_lqr_inputs(xy$y, xy$x, p = p, dist = dist, nu = nu, gamma = gamma,
                              precision = precision, CI = CI, envelope = envelope,
                              max.iter = max.iter, allow_multi_p = TRUE, silent = silent)
  y <- val$y; x <- val$x; dist <- val$dist; max.iter <- val$max.iter
  nu_in <- if (is.null(nu)) "" else nu
  gm_in <- if (is.null(gamma)) "" else gamma

  if (!silent) {
    cat("\nCall:\n")
    print(cl)
    cat("\n")
  }

  if (length(p) == 1L) {
    if (envelope) {
      op <- par(mfrow = c(1, 1))
      on.exit(par(op), add = TRUE)
    }
    out <- .lqr_em(y, x, p = p, dist = dist, nu = nu_in, gamma = gm_in,
                   precision = precision, max.iter = max.iter, envelope = envelope)
    if (!silent) {
      .print_fit_body(out, dist, p, x, compact = FALSE)
    }
    obj <- .build_lqr_object(out, x, dist, p, length(y), call = cl,
                             terms_obj = xy$terms, xlevels = xy$xlevels)
    return(invisible(obj))
  }

  p <- sort(p)
  obj_list <- vector("list", length(p))
  for (k in seq_along(p)) {
    out <- .lqr_em(y, x, p = p[k], dist = dist, nu = nu_in, gamma = gm_in,
                   precision = precision, max.iter = max.iter, envelope = envelope)
    if (!silent) {
      .print_fit_body(out, dist, p[k], x, compact = TRUE)
    }
    obj_list[[k]] <- .build_lqr_object(out, x, dist, p[k], length(y), call = cl,
                                       terms_obj = xy$terms, xlevels = xy$xlevels)
  }

  if (!silent) {
    .plot_multi_p_bands(obj_list, p, x, CI)
  }

  class(obj_list) <- c("lqr_list", "lqr", "qr")
  attr(obj_list, "dist") <- dist
  attr(obj_list, "p") <- p
  attr(obj_list, "n") <- length(y)
  attr(obj_list, "call") <- cl
  attr(obj_list, "terms") <- xy$terms
  attr(obj_list, "xlevels") <- xy$xlevels
  invisible(obj_list)
}

best.lqr <- function(formula, data = NULL, subset = NULL,
                     p = 0.5, precision = 1e-6, criterion = "AIC",
                     max.iter = 500, plot = TRUE, silent = FALSE) {
  cl <- match.call()
  criterion <- .validate_criterion(criterion)
  xy <- get_xy(formula0 = formula, data0 = data, subset0 = subset)
  val <- .validate_lqr_inputs(xy$y, xy$x, p = p, dist = "normal",
                              precision = precision, max.iter = max.iter,
                              allow_multi_p = FALSE, silent = silent)
  y <- val$y; x <- val$x; max.iter <- val$max.iter

  vdist <- c("normal", "t", "laplace", "slash", "cont")
  vDIST <- c("Normal", "Student-t", "Laplace", "Slash", "Cont. Normal")
  obj.out <- vector("list", 5L)

  if (!silent) {
    cat("\nCall:\n")
    print(cl)
    cat("\n")
  }

  if (plot) {
    op <- par(mfrow = c(2, 3), oma = c(0, 1, 1, 0), mar = c(5, 4, 4, 2.5))
    on.exit(par(op), add = TRUE)
  }

  for (k in seq_len(5L)) {
    obj.out[[k]] <- .lqr_em(y = y, x = x, p = p, dist = vdist[k],
                            precision = precision, max.iter = max.iter,
                            envelope = plot, short_title = TRUE)
  }

  if (plot) {
    plot.new()
    par(mfrow = c(2, 3), oma = c(0, 1, 0, 1), mar = c(5, 4, 5, 0.5))
    resall <- unlist(lapply(obj.out, `[[`, "residuals"))
    seqq <- seq(from = min(resall), to = max(resall), length.out = 500L)
    for (k in seq_len(5L)) {
      rk <- obj.out[[k]]$residuals
      h <- hist(rk, plot = FALSE, breaks = max(5L, as.integer(sqrt(length(y)))))
      dens <- dSKD(y = seqq, mu = 0, sigma = obj.out[[k]]$theta[ncol(x) + 1L],
                   p = p, dist = vdist[k],
                   nu = if (is.null(obj.out[[k]]$nu)) "" else obj.out[[k]]$nu,
                   gamma = if (is.null(obj.out[[k]]$gamma)) "" else obj.out[[k]]$gamma)
      ymax <- 1.1 * max(h$density, dens, na.rm = TRUE)
      hist(rk, freq = FALSE, breaks = max(5L, as.integer(sqrt(length(y)))),
           xlab = "residuals", main = vDIST[k], cex.main = 1.3, ylim = c(0, ymax))
      lines(seqq, dens, lwd = 1.5, col = "blue")
    }
    plot.new()
  }

  RES <- matrix(NA_real_, nrow = 4L, ncol = 5L)
  for (k in seq_len(5L)) {
    RES[1L, k] <- obj.out[[k]]$AIC
    RES[2L, k] <- obj.out[[k]]$BIC
    RES[3L, k] <- obj.out[[k]]$HQ
    RES[4L, k] <- obj.out[[k]]$loglik
  }
  colnames(RES) <- c(vDIST[1:4], "C. Normal")
  rownames(RES) <- c("AIC", "BIC", "HQ", "loglik")

  index <- if (criterion == "AIC") {
    which.min(RES[1L, ])
  } else if (criterion == "BIC") {
    which.min(RES[2L, ])
  } else if (criterion == "HQ") {
    which.min(RES[3L, ])
  } else {
    which.max(RES[4L, ])
  }

  out <- obj.out[[index]]
  dist <- vdist[index]

  if (!silent) {
    cat("\nCriterion:", criterion, "\n")
    cat("Best fit:", vDIST[index], "\n")
    cat("Quantile:", p, "\n\n")
    cat("Model Likelihood-Based criteria:\n\n")
    print(RES)
    cat("\nEstimates:\n\n")
    print(out$table)
    cat("---\n")
    cat("Signif. codes:  0 \"***\" 0.001 \"**\" 0.01 \"*\" 0.05 \".\" 0.1 \" \" 1\n\n")
    cat("sigma =", out$theta[ncol(x) + 1L], "\n")
    if (dist %in% c("t", "slash")) cat("nu    =", out$nu, "\n")
    if (dist == "cont") {
      cat("nu    =", out$nu, "\n")
      cat("gamma =", out$gamma, "\n")
    }
    cat("\n")
  }

  obj <- .build_lqr_object(out, x, dist, p, length(y), call = cl,
                           terms_obj = xy$terms, xlevels = xy$xlevels,
                           best_table = RES)
  invisible(obj)
}

logit.lqr <- function(formula, data = NULL, subset = NULL,
                      p = 0.5, a = 0, b = 1, dist = "normal",
                      nu = NULL, gamma = NULL, precision = 1e-6,
                      epsilon = 0.001, CI = 0.95, silent = FALSE,
                      max.iter = 500) {
  cl <- match.call()
  xy <- get_xy(formula0 = formula, data0 = data, subset0 = subset)
  tr <- .logit_transform(xy$y, a = a, b = b, epsilon = epsilon)
  val <- .validate_lqr_inputs(tr$y, xy$x, p = p, dist = dist, nu = nu, gamma = gamma,
                              precision = precision, CI = CI, envelope = FALSE,
                              max.iter = max.iter, allow_multi_p = TRUE, silent = silent)
  y <- val$y; y.original <- as.numeric(xy$y); x <- val$x; dist <- val$dist
  max.iter <- val$max.iter
  nu_in <- if (is.null(nu)) "" else nu
  gm_in <- if (is.null(gamma)) "" else gamma
  log_meta <- list(a = a, b = b, epsilon = epsilon)
  n <- length(y)

  if (!silent) {
    cat("\nCall:\n")
    print(cl)
    cat("\n")
  }

  apply_jacobian <- function(out) {
    out$loglik <- out$loglik + tr$jacobian
    out$AIC <- -2 * out$loglik + 2 * out$npar
    out$BIC <- -2 * out$loglik + log(n) * out$npar
    out$HQ <- -2 * out$loglik + 2 * log(log(n)) * out$npar
    out$fitted.values <- .inv_logit_bounds(out$fitted.values, a = a, b = b)
    out$residuals <- y.original - out$fitted.values
    out
  }

  if (length(p) == 1L) {
    out <- .lqr_em(y, x, p = p, dist = dist, nu = nu_in, gamma = gm_in,
                   precision = precision, max.iter = max.iter, envelope = FALSE)
    out <- apply_jacobian(out)
    if (!silent) {
      .print_fit_body(out, dist, p, x, compact = FALSE)
    }
    obj <- .build_lqr_object(out, x, dist, p, n, call = cl,
                             terms_obj = xy$terms, xlevels = xy$xlevels,
                             logistic = log_meta)
    return(invisible(obj))
  }

  p <- sort(p)
  obj_list <- vector("list", length(p))
  for (k in seq_along(p)) {
    out <- .lqr_em(y, x, p = p[k], dist = dist, nu = nu_in, gamma = gm_in,
                   precision = precision, max.iter = max.iter, envelope = FALSE)
    out <- apply_jacobian(out)
    if (!silent) {
      .print_fit_body(out, dist, p[k], x, compact = TRUE)
    }
    obj_list[[k]] <- .build_lqr_object(out, x, dist, p[k], n, call = cl,
                                       terms_obj = xy$terms, xlevels = xy$xlevels,
                                       logistic = log_meta)
  }

  if (!silent) {
    .plot_multi_p_bands(obj_list, p, x, CI)
  }

  class(obj_list) <- c("lqr_list", "lqr", "qr")
  attr(obj_list, "dist") <- dist
  attr(obj_list, "p") <- p
  attr(obj_list, "n") <- n
  attr(obj_list, "call") <- cl
  attr(obj_list, "terms") <- xy$terms
  attr(obj_list, "xlevels") <- xy$xlevels
  attr(obj_list, "logistic") <- log_meta
  invisible(obj_list)
}

Log.lqr <- logit.lqr

logit.best.lqr <- function(formula, data = NULL, subset = NULL,
                           p = 0.5, a = 0, b = 1, epsilon = 0.001,
                           precision = 1e-6, criterion = "AIC",
                           max.iter = 500, plot = TRUE, silent = FALSE) {
  cl <- match.call()
  criterion <- .validate_criterion(criterion)
  xy <- get_xy(formula0 = formula, data0 = data, subset0 = subset)
  tr <- .logit_transform(xy$y, a = a, b = b, epsilon = epsilon)
  val <- .validate_lqr_inputs(tr$y, xy$x, p = p, dist = "normal",
                              precision = precision, max.iter = max.iter,
                              allow_multi_p = FALSE, silent = silent)
  y <- val$y; y.original <- as.numeric(xy$y); x <- val$x; max.iter <- val$max.iter
  n <- length(y)
  log_meta <- list(a = a, b = b, epsilon = epsilon)

  vdist <- c("normal", "t", "laplace", "slash", "cont")
  vDIST <- c("Normal", "Student-t", "Laplace", "Slash", "Cont. Normal")
  obj.out <- vector("list", 5L)

  if (!silent) {
    cat("\nCall:\n")
    print(cl)
    cat("\n")
  }

  if (plot) {
    op <- par(mfrow = c(2, 3), oma = c(0, 1, 1, 0), mar = c(5, 4, 4, 2.5))
    on.exit(par(op), add = TRUE)
  }

  for (k in seq_len(5L)) {
    out_k <- .lqr_em(y = y, x = x, p = p, dist = vdist[k],
                     precision = precision, max.iter = max.iter,
                     envelope = plot, short_title = TRUE)
    # Apply change-of-variables Jacobian so criteria are on original bounded scale
    out_k$loglik_trans <- out_k$loglik
    out_k$loglik <- out_k$loglik + tr$jacobian
    out_k$AIC <- -2 * out_k$loglik + 2 * out_k$npar
    out_k$BIC <- -2 * out_k$loglik + log(n) * out_k$npar
    out_k$HQ <- -2 * out_k$loglik + 2 * log(log(n)) * out_k$npar
    obj.out[[k]] <- out_k
  }

  if (plot) {
    plot.new()
    par(mfrow = c(2, 3), oma = c(0, 1, 0, 1), mar = c(5, 4, 5, 0.5))
    resall <- unlist(lapply(obj.out, `[[`, "residuals"))
    seqq <- seq(from = min(resall), to = max(resall), length.out = 500L)
    for (k in seq_len(5L)) {
      rk <- obj.out[[k]]$residuals
      h <- hist(rk, plot = FALSE, breaks = max(5L, as.integer(sqrt(n))))
      dens <- dSKD(y = seqq, mu = 0, sigma = obj.out[[k]]$theta[ncol(x) + 1L],
                   p = p, dist = vdist[k],
                   nu = if (is.null(obj.out[[k]]$nu)) "" else obj.out[[k]]$nu,
                   gamma = if (is.null(obj.out[[k]]$gamma)) "" else obj.out[[k]]$gamma)
      ymax <- 1.1 * max(h$density, dens, na.rm = TRUE)
      hist(rk, freq = FALSE, breaks = max(5L, as.integer(sqrt(n))),
           xlab = "residuals", main = vDIST[k], cex.main = 1.3, ylim = c(0, ymax))
      lines(seqq, dens, lwd = 1.5, col = "blue")
    }
    plot.new()
  }

  RES <- matrix(NA_real_, nrow = 4L, ncol = 5L)
  for (k in seq_len(5L)) {
    RES[1L, k] <- obj.out[[k]]$AIC
    RES[2L, k] <- obj.out[[k]]$BIC
    RES[3L, k] <- obj.out[[k]]$HQ
    RES[4L, k] <- obj.out[[k]]$loglik
  }
  colnames(RES) <- c(vDIST[1:4], "C. Normal")
  rownames(RES) <- c("AIC", "BIC", "HQ", "loglik")

  index <- if (criterion == "AIC") {
    which.min(RES[1L, ])
  } else if (criterion == "BIC") {
    which.min(RES[2L, ])
  } else if (criterion == "HQ") {
    which.min(RES[3L, ])
  } else {
    which.max(RES[4L, ])
  }

  out <- obj.out[[index]]
  dist <- vdist[index]
  out$fitted.values <- .inv_logit_bounds(out$fitted.values, a = a, b = b)
  out$residuals <- y.original - out$fitted.values

  if (!silent) {
    cat("\nCriterion:", criterion, "\n")
    cat("Best fit:", vDIST[index], "\n")
    cat("Quantile:", p, "\n\n")
    cat("Model Likelihood-Based criteria:\n\n")
    print(RES)
    cat("\nEstimates:\n\n")
    print(out$table)
    cat("---\n")
    cat("Signif. codes:  0 \"***\" 0.001 \"**\" 0.01 \"*\" 0.05 \".\" 0.1 \" \" 1\n\n")
    cat("sigma =", out$theta[ncol(x) + 1L], "\n")
    if (dist %in% c("t", "slash")) cat("nu    =", out$nu, "\n")
    if (dist == "cont") {
      cat("nu    =", out$nu, "\n")
      cat("gamma =", out$gamma, "\n")
    }
    cat("\n")
  }

  obj <- .build_lqr_object(out, x, dist, p, n, call = cl,
                           terms_obj = xy$terms, xlevels = xy$xlevels,
                           logistic = log_meta, best_table = RES)
  invisible(obj)
}

Log.best.lqr <- logit.best.lqr
