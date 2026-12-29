# Internal validation, design-matrix, and numerical helpers for lqr

get_xy <- function(formula0, data0 = NULL, subset0 = NULL) {
  f <- formula(formula0)
  has_subset <- !is.null(subset0) && !(is.character(subset0) && length(subset0) == 1L && !nzchar(trimws(subset0)))

  if (is.null(data0)) {
    mf <- model.frame(formula = f, na.action = stats::na.pass)
    if (has_subset) {
      keep <- if (is.character(subset0)) eval(parse(text = subset0), envir = environment(f)) else subset0
      if (!is.logical(keep) || length(keep) != nrow(mf)) {
        stop("subset must evaluate to a logical vector matching the number of observations.", call. = FALSE)
      }
      keep[is.na(keep)] <- FALSE
      mf <- mf[keep, , drop = FALSE]
    }
  } else {
    if (!is.data.frame(data0)) {
      data0 <- as.data.frame(data0)
    }
    if (has_subset) {
      keep <- if (is.character(subset0)) {
        eval(parse(text = subset0), envir = data0, enclos = environment(f))
      } else {
        subset0
      }
      if (!is.logical(keep) || length(keep) != nrow(data0)) {
        stop("subset must evaluate to a logical vector matching nrow(data).", call. = FALSE)
      }
      keep[is.na(keep)] <- FALSE
      data0 <- data0[keep, , drop = FALSE]
    }
    mf <- model.frame(formula = f, data = data0, na.action = stats::na.pass)
  }

  trms <- terms(mf)
  y <- model.response(mf)
  x <- model.matrix(trms, data = mf)
  xlevels <- .getXlevels(trms, mf)
  list(x = x, y = y, terms = trms, xlevels = xlevels, mf = mf)
}

.getXlevels <- function(Terms, m) {
  xvars <- vapply(attr(Terms, "variables"), deparse, "")[-1L]
  if ((yvar <- attr(Terms, "response")) > 0L) {
    xvars <- xvars[-yvar]
  }
  if (!length(xvars)) {
    return(NULL)
  }
  xlev <- lapply(xvars, function(v) {
    val <- m[[v]]
    if (is.factor(val)) levels(val) else NULL
  })
  names(xlev) <- xvars
  xlev <- xlev[!vapply(xlev, is.null, logical(1L))]
  if (length(xlev)) xlev else NULL
}

.solve_safe <- function(A, b = NULL) {
  A <- as.matrix(A)
  res <- tryCatch(
    if (is.null(b)) solve(A) else solve(A, b),
    error = function(e) NULL
  )
  if (!is.null(res) && all(is.finite(res))) {
    return(res)
  }
  Ai <- MASS::ginv(A)
  if (is.null(b)) Ai else Ai %*% b
}

defast <- function(x) {
  if (is.na(x) || !is.finite(x)) return("")
  if (x > 0.1) return(" ")
  if (x > 0.05) return(".")
  if (x > 0.01) return("*")
  if (x > 0.001) return("**")
  "***"
}

.is_missing_param <- function(val) {
  is.null(val) || (is.character(val) && length(val) == 1L && !nzchar(val))
}

.normalize_dist <- function(dist) {
  if (.is_missing_param(dist)) return("normal")
  if (!is.character(dist) || length(dist) != 1L || is.na(dist)) {
    stop("The dist values are normal, t, laplace, slash or cont.", call. = FALSE)
  }
  if (!(dist %in% c("normal", "t", "laplace", "slash", "cont"))) {
    stop("The dist values are normal, t, laplace, slash or cont.", call. = FALSE)
  }
  dist
}

.validate_skd_params <- function(dist, nu = "", gamma = "", allow_large_t = TRUE) {
  dist <- .normalize_dist(dist)
  nu_miss <- .is_missing_param(nu)
  gamma_miss <- .is_missing_param(gamma)

  if (!nu_miss) {
    if (!is.numeric(nu) || length(nu) != 1L || is.na(nu) || !is.finite(nu)) {
      stop("nu must be a finite numeric scalar.", call. = FALSE)
    }
    if (dist == "t") {
      if (nu < 2 || (!allow_large_t && nu >= 100)) {
        stop("nu must be a positive real number at least 2.", call. = FALSE)
      }
    } else if (dist == "slash") {
      if (nu <= 0) {
        stop("nu must be a positive real number.", call. = FALSE)
      }
    } else if (dist == "cont") {
      if (nu <= 0 || nu >= 1) {
        stop("nu must be a real number in (0,1).", call. = FALSE)
      }
    }
  }

  if (!gamma_miss) {
    if (!is.numeric(gamma) || length(gamma) != 1L || is.na(gamma) || !is.finite(gamma)) {
      stop("gamma must be a finite numeric scalar.", call. = FALSE)
    }
    if (dist == "cont" && (gamma <= 0 || gamma >= 1)) {
      stop("gamma must be a real number in (0,1).", call. = FALSE)
    }
  }

  invisible(TRUE)
}

.validate_lqr_inputs <- function(y, x, p, dist, nu = NULL, gamma = NULL,
                                 precision = 1e-6, CI = 0.95,
                                 envelope = FALSE, max.iter = 500,
                                 allow_multi_p = TRUE, silent = FALSE) {
  dist <- .normalize_dist(dist)

  if (length(y) == 0L || length(x) == 0L) {
    stop("All parameters must be provided.", call. = FALSE)
  }
  if (!is.numeric(y) || !is.null(dim(y)) && ncol(as.matrix(y)) > 1L) {
    stop("y must be a numeric vector with just one column.", call. = FALSE)
  }
  y <- as.numeric(y)
  x <- as.matrix(x)
  if (!is.numeric(x)) {
    stop("x must be numeric.", call. = FALSE)
  }
  if (anyNA(y)) stop("There are some NA's values in y.", call. = FALSE)
  if (anyNA(x)) stop("There are some NA's values in x.", call. = FALSE)
  if (any(!is.finite(y))) stop("y must contain only finite values.", call. = FALSE)
  if (any(!is.finite(x))) stop("x must contain only finite values.", call. = FALSE)
  if (length(y) != nrow(x)) {
    stop("x variable does not have the same number of rows as y.", call. = FALSE)
  }
  if (nrow(x) <= ncol(x)) {
    stop("Number of observations must exceed the number of parameters.", call. = FALSE)
  }

  if (!is.numeric(p) || length(p) == 0L || anyNA(p) || any(!is.finite(p) | p <= 0 | p >= 1)) {
    stop("p must be a real number (or vector) in (0,1).", call. = FALSE)
  }
  if (!allow_multi_p && length(p) > 1L) {
    stop("Only one quantile is allowed for this function.", call. = FALSE)
  }

  .validate_skd_params(dist, nu = if (is.null(nu)) "" else nu,
                       gamma = if (is.null(gamma)) "" else gamma,
                       allow_large_t = TRUE)

  if (!is.numeric(precision) || length(precision) != 1L || is.na(precision) ||
      !is.finite(precision) || precision <= 0) {
    stop("precision must be a positive finite value.", call. = FALSE)
  }
  if (!is.numeric(CI) || length(CI) != 1L || is.na(CI) || !is.finite(CI) ||
      CI <= 0 || CI >= 1) {
    stop("CI must be a real number in (0,1).", call. = FALSE)
  }
  if (!is.logical(envelope) || length(envelope) != 1L || is.na(envelope)) {
    stop("envelope must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(silent) || length(silent) != 1L || is.na(silent)) {
    stop("silent must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(max.iter) || length(max.iter) != 1L || is.na(max.iter) ||
      !is.finite(max.iter) || max.iter < 1 || max.iter %% 1 != 0) {
    stop("max.iter must be a positive integer.", call. = FALSE)
  }

  list(y = y, x = x, dist = dist, max.iter = as.integer(max.iter))
}

.validate_criterion <- function(criterion) {
  if (.is_missing_param(criterion)) return("AIC")
  if (!is.character(criterion) || length(criterion) != 1L ||
      !(criterion %in% c("AIC", "BIC", "HQ", "loglik"))) {
    stop("The criterion must be AIC, BIC, HQ or loglik.", call. = FALSE)
  }
  criterion
}

.logit_transform <- function(y, a, b, epsilon) {
  if (!is.numeric(a) || length(a) != 1L || !is.finite(a) ||
      !is.numeric(b) || length(b) != 1L || !is.finite(b) || a >= b) {
    stop("Bounds must satisfy finite a < b.", call. = FALSE)
  }
  if (!is.numeric(epsilon) || length(epsilon) != 1L || !is.finite(epsilon) || epsilon < 0) {
    stop("epsilon must be a non-negative finite number.", call. = FALSE)
  }
  if (anyNA(y)) stop("There are some NA's values in y.", call. = FALSE)
  num <- y - a + epsilon
  den <- b - y + epsilon
  if (any(num <= 0 | den <= 0)) {
    stop("All values of y must lie strictly inside (a - epsilon, b + epsilon).", call. = FALSE)
  }
  y_trans <- log(num / den)
  # Jacobian sum log |dy_trans / dy|
  jac <- sum(log(b - a + 2 * epsilon) - log(num) - log(den))
  list(y = y_trans, jacobian = jac)
}

.inv_logit_bounds <- function(eta, a, b) {
  # Numerically stable (b * exp(eta) + a) / (1 + exp(eta))
  out <- numeric(length(eta))
  pos <- eta >= 0
  if (any(pos)) {
    ep <- exp(-eta[pos])
    out[pos] <- (b + a * ep) / (1 + ep)
  }
  if (any(!pos)) {
    en <- exp(eta[!pos])
    out[!pos] <- (b * en + a) / (1 + en)
  }
  out
}

.recycle_vec <- function(...) {
  args <- list(...)
  lens <- lengths(args)
  if (any(lens == 0L)) return(lapply(args, `[`, integer(0L)))
  n <- max(lens)
  if (any(n %% lens != 0L)) {
    warning("Longer object length is not a multiple of shorter object length.", call. = FALSE)
  }
  lapply(args, rep_len, length.out = n)
}
