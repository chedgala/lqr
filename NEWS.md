# lqr 5.3

## Major bug fixes
* **Contaminated Normal EM (`dist = "cont"`):** Fixed the E-step condition that checked `dist == "cn"` instead of `dist == "cont"`, which previously left observation weights stuck at 1 across all EM iterations. Also fixed the `nu = NULL, gamma = fixed` case to respect the user's `gamma` value rather than hardcoding `0.1`.
* **Normal log-likelihood (`loglikN`):** Restored the missing factor of `2` so `loglikN()` matches `densN()` (which integrates to 1), eliminating the `-n * log(2)` bias that penalized Normal models in `best.lqr()` and `Log.best.lqr()`.
* **Slash density (`densSl`):** Replaced the stochastic `rtrunc(n = 1, ...)` Monte Carlo draw (which returned `NaN` at `x == mu` and failed on vectors) with the exact deterministic closed-form expression using `lgamma()` and `pgamma(..., log.p = TRUE)`.
* **Censored/missing Tobit quantile regression (`cens.lqr`):**
  * Replaced `gamma((nu + 1)/2) / gamma(nu / 2)` with `lgamma()` (and hardcoded `pi = 3.14159` with exact `pi`), eliminating `Inf/Inf = NaN` crashes for `nu = 200, 300`.
  * Added `max.iter = 500`, relative log-likelihood convergence check, and safe fallbacks (`MASS::ginv`) for singular matrices and extreme censoring (`Lvec == 0`), fixing hangs/errors reported in Tobit left-censored simulations.
  * Started the profile grid for `nu` at `2` (avoiding invalid `nu <= 1` calls in `onlymeanTMD` and `optimize()`), updated imputed `yest` inside the EM loop, handled `sum(cc) == 0` and `sum(cc) == 1` (`drop = FALSE`), and properly aligned censored envelope markers after sorting residuals.
* **EM numerical stability & performance:** Handled exact-zero residuals for `laplace` (`chi >= 1e-8`) and `slash` (`aux2 < 1e-12`), fixed single-column design matrices, replaced `n x n` `diag()` allocations with `crossprod()`, and added `max.iter` across all fitting functions.
* **Logistic quantile regression (`Log.lqr`, `Log.best.lqr`):** Added the exact change-of-variables Jacobian to `loglik`, `AIC`, `BIC`, and `HQ`, fixed double `Call:` printing and `silent = TRUE` handling, and stabilized the inverse-logit transform for large `eta`.
* **Information criteria (`npar`):** Counted estimated shape parameters (`nu`, `gamma`) consistently across `lqr()`, `best.lqr()`, `Log.lqr()`, `Log.best.lqr()`, and `cens.lqr()`.
* **Graphics & validation:** Removed unconditional `par(mfrow = c(1, 1))` calls, restored graphics parameters with `on.exit(par(op))`, fixed dynamic `CI` plot titles, fixed `NA` checks (`anyNA()`), corrected error messages, removed duplicate `genSLK()` and top-level `densT()` execution, and removed dead unexported files (`bestlqrrange.R`, `lqr.print.R`).

## New features & improvements
* **Consistent lowercase API (with full backward compatibility):** Added `logit.lqr()`, `logit.best.lqr()`, and `egig()` as the primary lowercase function names (avoiding conflict with `base::log()` S3 dispatch), while keeping `Log.lqr()`, `Log.best.lqr()`, and `Egig()` exported as exact aliases for full backward compatibility with reverse dependencies.
* **Exact & fast `pSKD()` / `qSKD()`:** Replaced slow `MomTrunc` approximations and `1e6`-draw quantile fallbacks with exact closed-form CDF/quantile formulas for `"normal"`, `"t"`, and `"laplace"`, exact mixture CDF + fast bracketed `uniroot()` for `"cont"`, and singularity-free bounded integration + inversion for `"slash"`. Added `log = FALSE` to `dSKD()`.
* **Standard S3 methods (`lqr-methods`):** Added `print()`, `summary()`, `coef()`, `fitted()`, `residuals()`, `logLik()`, `AIC()`, `BIC()`, `extractAIC()`, `nobs()`, and `predict(..., newdata = ...)` for `"lqr"` objects (with class `c("lqr", "qr")` so `inherits(fit, "qr")` remains true without colliding with `base::qr()`).
* **Documentation & testing:** Added `Authors@R`, DOIs, `URL`/`BugReports`, `NEWS.md`, tutorial `README.md`, and a comprehensive `testthat` (edition 3) test suite.
