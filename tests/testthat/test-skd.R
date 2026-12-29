test_that("dSKD densities are deterministic, integrate to 1, and handle x == mu", {
  # Slash is now deterministic and finite at x == mu
  d0 <- dSKD(0, mu = 0, sigma = 1, p = 0.3, dist = "slash", nu = 2.5)
  d0_b <- dSKD(0, mu = 0, sigma = 1, p = 0.3, dist = "slash", nu = 2.5)
  expect_true(is.finite(d0) && d0 > 0)
  expect_identical(d0, d0_b)

  # All 5 distributions integrate to 1 (split at cusp x == mu)
  specs <- list(
    list(dist = "normal", nu = "", gamma = ""),
    list(dist = "t", nu = 4, gamma = ""),
    list(dist = "laplace", nu = "", gamma = ""),
    list(dist = "slash", nu = 2.5, gamma = ""),
    list(dist = "cont", nu = 0.2, gamma = 0.1)
  )
  mu <- 2.5; sigma <- 1.4; p <- 0.35
  for (sp in specs) {
    v1 <- integrate(function(x) dSKD(x, mu, sigma, p, sp$dist, sp$nu, sp$gamma),
                    -Inf, mu, rel.tol = 1e-6)$value
    v2 <- integrate(function(x) dSKD(x, mu, sigma, p, sp$dist, sp$nu, sp$gamma),
                    mu, Inf, rel.tol = 1e-6)$value
    expect_equal(v1 + v2, 1, tolerance = 1e-4)
    expect_equal(pSKD(mu, mu, sigma, p, sp$dist, sp$nu, sp$gamma), p, tolerance = 1e-6)
    expect_equal(dSKD(c(-1, mu, 4), mu, sigma, p, sp$dist, sp$nu, sp$gamma, log = TRUE),
                 log(dSKD(c(-1, mu, 4), mu, sigma, p, sp$dist, sp$nu, sp$gamma)),
                 tolerance = 1e-12)
  }
})

test_that("pSKD and qSKD round-trip accurately across all 5 distributions", {
  probs <- c(0.05, 0.25, 0.5, 0.75, 0.95)
  mu <- 5; sigma <- 2; p <- 0.7
  specs <- list(
    list(dist = "normal", nu = "", gamma = ""),
    list(dist = "t", nu = 4, gamma = ""),
    list(dist = "laplace", nu = "", gamma = ""),
    list(dist = "slash", nu = 2.5, gamma = ""),
    list(dist = "cont", nu = 0.2, gamma = 0.1)
  )
  for (sp in specs) {
    q <- qSKD(probs, mu, sigma, p, sp$dist, sp$nu, sp$gamma)
    p_back <- pSKD(q, mu, sigma, p, sp$dist, sp$nu, sp$gamma)
    expect_equal(p_back, probs, tolerance = 1e-6)

    q_hi <- qSKD(1 - probs, mu, sigma, p, sp$dist, sp$nu, sp$gamma, lower.tail = FALSE)
    expect_equal(q_hi, q, tolerance = 1e-6)

    expect_equal(qSKD(c(0, 1), mu, sigma, p, sp$dist, sp$nu, sp$gamma), c(-Inf, Inf))
  }

  # Large nu does not overflow gamma()
  d_big <- dSKD(0, mu = 0, sigma = 1, p = 0.5, dist = "t", nu = 300)
  expect_true(is.finite(d_big) && d_big > 0)
  expect_equal(d_big, dSKD(0, 0, 1, 0.5, dist = "normal"), tolerance = 1e-2)
})

test_that("loglikN matches sum(log(densN)) (no missing factor of 2)", {
  set.seed(1)
  x <- rnorm(50)
  expect_equal(
    lqr:::loglikN(x, mu = 0.2, sigma = 1.5, p = 0.4),
    sum(dSKD(x, mu = 0.2, sigma = 1.5, p = 0.4, dist = "normal", log = TRUE)),
    tolerance = 1e-12
  )
})
