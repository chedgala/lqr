########################################################################
# S3 METHODS FOR "lqr" OBJECTS (SAFE: DOES NOT COLLIDE WITH base::qr)
########################################################################

.is_lqr_list <- function(object) {
  inherits(object, "lqr_list")
}

print.lqr <- function(x, digits = 4, ...) {
  if (.is_lqr_list(x)) {
    ps <- attr(x, "p")
    dist <- attr(x, "dist")
    cat("\nRobust Linear Quantile Regression (multiple quantiles)\n")
    cat("Distribution:", dist, "\n")
    cat("Quantiles:", paste(ps, collapse = ", "), "\n")
    cat("Fits:", length(x), "\n\n")
    coefs <- do.call(cbind, lapply(x, `[[`, "beta"))
    colnames(coefs) <- paste0("p=", ps)
    print(round(coefs, digits))
    return(invisible(x))
  }

  cl <- attr(x, "call")
  dist <- attr(x, "dist")
  p <- attr(x, "p")
  is_cens <- isTRUE(attr(x, "censored"))
  log_meta <- attr(x, "logistic")

  cat("\n")
  if (!is.null(cl)) {
    cat("Call:\n")
    print(cl)
    cat("\n")
  }
  header <- if (is_cens) {
    "Censored Skew-t Quantile Regression"
  } else if (!is.null(log_meta)) {
    "Robust Logistic Linear Quantile Regression"
  } else {
    "Robust Linear Quantile Regression"
  }
  cat(header, "\n")
  if (!is.null(dist)) cat("Distribution:", dist, "\n")
  if (!is.null(p)) cat("Quantile:", p, "\n")
  cat("\nCoefficients:\n")
  print(round(x$beta, digits))
  cat("\nsigma =", round(x$sigma, digits))
  if (!is.null(x$nu)) cat(", nu =", round(x$nu, digits))
  if (!is.null(x$gamma)) cat(", gamma =", round(x$gamma, digits))
  cat("\nLog-lik =", round(x$loglik, 3), " AIC =", round(x$AIC, 3),
      " BIC =", round(x$BIC, 3), " HQ =", round(x$HQ, 3), "\n")
  invisible(x)
}

summary.lqr <- function(object, ...) {
  if (.is_lqr_list(object)) {
    return(lapply(object, summary.lqr))
  }
  print.lqr(object)
  cat("\nInference:\n")
  print(object$table)
  cat("---\n")
  cat("Signif. codes:  0 \"***\" 0.001 \"**\" 0.01 \"*\" 0.05 \".\" 0.1 \" \" 1\n")
  invisible(object)
}

coef.lqr <- function(object, ...) {
  if (.is_lqr_list(object)) {
    m <- do.call(cbind, lapply(object, `[[`, "beta"))
    colnames(m) <- paste0("p=", attr(object, "p"))
    return(m)
  }
  object$beta
}

fitted.lqr <- function(object, ...) {
  if (.is_lqr_list(object)) {
    m <- do.call(cbind, lapply(object, `[[`, "fitted.values"))
    colnames(m) <- paste0("p=", attr(object, "p"))
    return(m)
  }
  object$fitted.values
}

residuals.lqr <- function(object, ...) {
  if (.is_lqr_list(object)) {
    m <- do.call(cbind, lapply(object, `[[`, "residuals"))
    colnames(m) <- paste0("p=", attr(object, "p"))
    return(m)
  }
  object$residuals
}

nobs.lqr <- function(object, ...) {
  if (.is_lqr_list(object)) {
    return(as.integer(attr(object, "n")))
  }
  n <- attr(object, "n")
  if (!is.null(n)) return(as.integer(n))
  length(object$residuals)
}

logLik.lqr <- function(object, ...) {
  if (.is_lqr_list(object)) {
    res <- lapply(object, logLik.lqr)
    names(res) <- paste0("p=", attr(object, "p"))
    return(res)
  }
  df <- if (!is.null(object$npar)) {
    as.integer(object$npar)
  } else if (!is.null(attr(object, "npar"))) {
    as.integer(attr(object, "npar"))
  } else {
    length(object$beta) + 1L + as.integer(!is.null(object$nu)) + as.integer(!is.null(object$gamma))
  }
  val <- as.numeric(object$loglik)
  attr(val, "df") <- df
  attr(val, "nobs") <- nobs.lqr(object)
  class(val) <- "logLik"
  val
}

AIC.lqr <- function(object, ..., k = 2) {
  if (.is_lqr_list(object)) {
    vals <- vapply(object, AIC.lqr, numeric(1L), k = k)
    names(vals) <- paste0("p=", attr(object, "p"))
    return(vals)
  }
  ll <- logLik.lqr(object)
  -2 * as.numeric(ll) + k * attr(ll, "df")
}

BIC.lqr <- function(object, ...) {
  if (.is_lqr_list(object)) {
    vals <- vapply(object, BIC.lqr, numeric(1L))
    names(vals) <- paste0("p=", attr(object, "p"))
    return(vals)
  }
  AIC.lqr(object, k = log(nobs.lqr(object)))
}

extractAIC.lqr <- function(fit, scale = 0, k = 2, ...) {
  if (.is_lqr_list(fit)) {
    stop("extractAIC() is only defined for single-quantile lqr fits.", call. = FALSE)
  }
  ll <- logLik.lqr(fit)
  edf <- attr(ll, "df")
  c(edf = edf, AIC = -2 * as.numeric(ll) + k * edf)
}

predict.lqr <- function(object, newdata = NULL, ...) {
  if (is.null(newdata)) {
    return(fitted.lqr(object))
  }

  trms <- attr(object, "terms")
  if (is.null(trms)) {
    stop("Predictions on newdata require a formula-based lqr fit (not cens.lqr).", call. = FALSE)
  }
  xlev <- attr(object, "xlevels")
  log_meta <- attr(object, "logistic")
  tt <- delete.response(trms)
  mf <- model.frame(tt, data = as.data.frame(newdata), xlev = xlev, na.action = stats::na.pass)
  X_new <- model.matrix(tt, data = mf)

  if (.is_lqr_list(object)) {
    preds <- do.call(cbind, lapply(object, function(fit) {
      eta <- as.numeric(X_new %*% fit$beta)
      if (!is.null(log_meta)) .inv_logit_bounds(eta, a = log_meta$a, b = log_meta$b) else eta
    }))
    colnames(preds) <- paste0("p=", attr(object, "p"))
    return(preds)
  }

  eta <- as.numeric(X_new %*% object$beta)
  if (!is.null(log_meta)) {
    .inv_logit_bounds(eta, a = log_meta$a, b = log_meta$b)
  } else {
    eta
  }
}
