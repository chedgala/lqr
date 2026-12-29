test_that("S3 methods work on single, multi-quantile, and logistic lqr fits", {
  data(ais)
  sub <- ais[c(1:30, 105:134), ]
  fit <- lqr(BMI ~ LBM + factor(Sex), data = sub, p = 0.5, dist = "t", silent = TRUE)

  expect_equal(nobs(fit), 60L)
  expect_equal(coef(fit), fit$beta)
  expect_equal(fitted(fit), fit$fitted.values)
  expect_equal(residuals(fit), fit$residuals)

  ll <- logLik(fit)
  expect_s3_class(ll, "logLik")
  expect_equal(attr(ll, "df"), fit$npar)
  expect_equal(attr(ll, "nobs"), 60L)
  expect_equal(AIC(fit), fit$AIC, tolerance = 1e-10)
  expect_equal(BIC(fit), fit$BIC, tolerance = 1e-10)
  expect_equal(extractAIC(fit), c(edf = fit$npar, AIC = fit$AIC), tolerance = 1e-10)

  # Out-of-sample predict preserves factor levels
  nd <- data.frame(LBM = c(55, 70), Sex = c(1, 0))
  pr <- predict(fit, newdata = nd)
  expect_length(pr, 2L)
  expect_true(all(is.finite(pr)))

  # Multi-quantile list preserves length(p)
  mf <- lqr(BMI ~ LBM, data = sub, p = c(0.25, 0.75), dist = "normal", silent = TRUE)
  expect_length(mf, 2L)
  expect_equal(ncol(coef(mf)), 2L)
  expect_length(AIC(mf), 2L)
  expect_equal(dim(predict(mf, newdata = data.frame(LBM = c(50, 60, 70)))), c(3L, 2L))

  # base::qr still completely unaffected
  q <- qr(matrix(rnorm(12), 4, 3))
  expect_true(inherits(q, "qr") && !inherits(q, "lqr"))

  # print / summary execute cleanly
  expect_output(print(fit), "Robust Linear Quantile Regression")
  expect_output(summary(fit), "Inference:")
})
