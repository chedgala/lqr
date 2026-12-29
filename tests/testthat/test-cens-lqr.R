test_that("cens.lqr handles Tobit left-censoring simulations reliably (Wang Mian regression)", {
  set.seed(2026)
  n <- 50
  for (rep_i in 1:5) {
    x1 <- rnorm(n)
    x <- cbind(Intercept = 1, x1 = x1)
    y_true <- 1.5 + 1.2 * x1 + rSKD(n, mu = 0, sigma = 0.8, p = 0.5, dist = "t", nu = 5)
    cc <- as.numeric(y_true < 0)
    LL <- ifelse(cc == 1, -Inf, NA_real_)
    UL <- ifelse(cc == 1, 0, NA_real_)
    y <- y_true
    y[cc == 1] <- NA_real_

    fit <- cens.lqr(y, x, cc, LL, UL, p = 0.5, nu = NULL, max.iter = 50)
    expect_s3_class(fit, "lqr")
    expect_true(all(is.finite(c(fit$beta, fit$sigma, fit$nu, fit$loglik))))
    expect_true(fit$nu >= 1.05 && fit$nu <= 300)
    expect_equal(fit$npar, ncol(x) + 2L)
    if (sum(cc) > 0) {
      expect_true(all(fit$imputed.values[cc == 1] <= 0))
    }
  }
})

test_that("cens.lqr handles zero censoring, single censoring, and validates inputs", {
  set.seed(99)
  n <- 40
  x <- cbind(1, rnorm(n))
  y <- 2 + x[, 2] + rSKD(n, 0, 1, 0.5, "t", nu = 4)

  # sum(cc) == 0
  f0 <- cens.lqr(y, x, rep(0, n), rep(NA, n), rep(NA, n), p = 0.5, nu = 4, max.iter = 30)
  expect_true(all(is.finite(f0$beta)))
  expect_equal(f0$npar, 3L) # fixed nu

  # sum(cc) == 1 (drop = FALSE regression)
  cc1 <- rep(0, n); cc1[1] <- 1
  LL1 <- rep(NA_real_, n); UL1 <- rep(NA_real_, n)
  LL1[1] <- y[1] - 2; UL1[1] <- y[1] + 2
  y1 <- y; y1[1] <- NA_real_
  f1 <- cens.lqr(y1, x, cc1, LL1, UL1, p = 0.5, nu = 4, max.iter = 30)
  expect_true(is.finite(f1$imputed.values[1]))
  expect_true(f1$imputed.values[1] >= LL1[1] && f1$imputed.values[1] <= UL1[1])

  # Input validation
  expect_error(cens.lqr(y1, x, cc1, c(5, LL1[-1]), c(2, UL1[-1])), "strictly less")
  expect_error(cens.lqr(y, x, rep(0, n), rep(NA, n), rep(NA, n), nu = 0.5), "greater than 1")
})
