test_that("lqr fits all 5 distributions cleanly with exact loglik and npar", {
  set.seed(123)
  n <- 80
  x1 <- rnorm(n)
  y <- 1 + 2 * x1 + rSKD(n, mu = 0, sigma = 1, p = 0.5, dist = "normal")
  df <- data.frame(y = y, x1 = x1)

  # Normal
  fN <- lqr(y ~ x1, data = df, p = 0.5, dist = "normal", silent = TRUE)
  expect_s3_class(fN, "lqr")
  expect_true(inherits(fN, "qr"))
  expect_equal(fN$npar, 3L)
  expect_equal(fN$loglik, sum(dSKD(y, fN$fitted.values, fN$sigma, 0.5, "normal", log = TRUE)), tolerance = 1e-8)

  # Contaminated Normal (regression: dist == "cn" bug left weights == 1)
  fC <- lqr(y ~ x1, data = df, p = 0.5, dist = "cont", nu = 0.2, gamma = 0.1, silent = TRUE)
  expect_equal(fC$npar, 3L) # fixed nu & gamma
  expect_false(isTRUE(all.equal(fC$beta, fN$beta)))
  # Free nu with user-specified gamma must preserve user's gamma
  fC_g <- lqr(y ~ x1, data = df, p = 0.5, dist = "cont", nu = NULL, gamma = 0.25, silent = TRUE)
  expect_equal(fC_g$gamma, 0.25)
  expect_equal(fC_g$npar, 4L)

  # t with free nu counts nu in npar
  fT <- lqr(y ~ x1, data = df, p = 0.5, dist = "t", silent = TRUE)
  expect_equal(fT$npar, 4L)

  # Single-column intercept-only model (drop = FALSE regression)
  f1 <- lqr(y ~ 1, data = df, p = 0.5, dist = "t", nu = 4, silent = TRUE)
  expect_length(f1$beta, 1L)
  expect_true(all(is.finite(f1$SE)))

  # Exact zero residual for laplace & slash
  y0 <- c(0, 0, -2, -1, 1, 2, 3, -3, 0.5, -0.5, 1.5, -1.5)
  fL0 <- lqr(y0 ~ 1, p = 0.5, dist = "laplace", silent = TRUE)
  expect_true(all(is.finite(c(fL0$beta, fL0$sigma, fL0$loglik))))
  fS0 <- lqr(y0 ~ 1, p = 0.5, dist = "slash", nu = 2, silent = TRUE)
  expect_true(all(is.finite(c(fS0$beta, fS0$sigma, fS0$loglik))))
})

test_that("best.lqr works without plotting and Log.lqr includes Jacobian", {
  set.seed(7)
  data(ais)
  sub_ais <- ais[1:60, ]
  best <- best.lqr(BMI ~ LBM, data = sub_ais, p = 0.5, criterion = "AIC",
                   plot = FALSE, silent = TRUE)
  expect_s3_class(best, "lqr")
  comp <- attr(best, "comparison")
  expect_equal(dim(comp), c(4L, 5L))
  expect_equal(unname(best$AIC), unname(min(comp["AIC", ])), tolerance = 1e-10)

  # Log.lqr Jacobian check on resistance dataset
  data(resistance)
  res_sub <- resistance[1:40, ]
  a <- 0; b <- 4; eps <- 0.001
  fl <- Log.lqr(score ~ type, data = res_sub, p = 0.5, a = a, b = b,
                epsilon = eps, dist = "normal", silent = TRUE)
  y_tr <- log((res_sub$score - a + eps) / (b - res_sub$score + eps))
  jac <- sum(log(b - a + 2 * eps) - log(res_sub$score - a + eps) - log(b - res_sub$score + eps))
  ft <- lqr(y_tr ~ res_sub$type, p = 0.5, dist = "normal", silent = TRUE)
  expect_equal(fl$loglik, ft$loglik + jac, tolerance = 1e-6)
  expect_true(all(fitted(fl) > a & fitted(fl) < b))
})

test_that("subset works with both string and logical vector, NA checks work", {
  data(ais)
  f_str <- lqr(BMI ~ LBM, data = ais, subset = "(Sex==1)", dist = "normal", silent = TRUE)
  f_log <- lqr(BMI ~ LBM, data = ais, subset = ais$Sex == 1, dist = "normal", silent = TRUE)
  expect_equal(f_str$beta, f_log$beta, tolerance = 1e-10)

  # Input validation
  bad_y <- ais$BMI[1:20]; bad_y[3] <- NA
  bad_x <- ais$LBM[1:20]
  expect_error(lqr(bad_y ~ bad_x, silent = TRUE), "NA")
})

test_that("lowercase API aliases match legacy capitalized functions identically", {
  data(resistance)
  sub <- resistance[1:35, ]
  f_new <- logit.lqr(score ~ type, data = sub, a = 0, b = 4, dist = "normal", silent = TRUE)
  f_old <- Log.lqr(score ~ type, data = sub, a = 0, b = 4, dist = "normal", silent = TRUE)
  expect_equal(f_new$beta, f_old$beta, tolerance = 1e-12)
  expect_equal(f_new$loglik, f_old$loglik, tolerance = 1e-12)

  b_new <- logit.best.lqr(score ~ type, data = sub, a = 0, b = 4, plot = FALSE, silent = TRUE)
  b_old <- Log.best.lqr(score ~ type, data = sub, a = 0, b = 4, plot = FALSE, silent = TRUE)
  expect_equal(b_new$beta, b_old$beta, tolerance = 1e-12)
  expect_equal(b_new$loglik, b_old$loglik, tolerance = 1e-12)

  expect_identical(egig(lambda = 10, chi = 1, psi = 1, func = "x"),
                   Egig(lambda = 10, chi = 1, psi = 1, func = "x"))
  expect_identical(egig(lambda = 0.5, chi = 2, psi = 0.5, func = "1/x"),
                   Egig(lambda = 0.5, chi = 2, psi = 0.5, func = "1/x"))
})
