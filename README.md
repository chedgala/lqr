# lqr: Robust Linear Quantile Regression

`lqr` fits robust linear quantile regression models using a flexible family of zero-quantile **Skew Family Distributions (SKD)** for the error term, including skewed versions of the **Normal**, **Student's t**, **Laplace**, **Slash**, and **Contaminated Normal** distributions (Galarza et al., 2017). It also supports:

- **Logistic quantile regression** (`logit.lqr()`, `logit.best.lqr()`; aliases `Log.lqr()`, `Log.best.lqr()`) for bounded responses in $(a, b)$ (Galarza et al., 2020).
- **Censored & missing skew-t quantile regression** (`cens.lqr()`) handling left-, right-, and interval-censored observations simultaneously (Galarza et al., 2021).
- **Automatic distribution selection** (`best.lqr()`, `Log.best.lqr()`) via `AIC`, `BIC`, `HQ`, or `loglik`.
- **Standard S3 methods:** `print()`, `summary()`, `coef()`, `fitted()`, `residuals()`, `logLik()`, `AIC()`, `BIC()`, `extractAIC()`, `nobs()`, and `predict(..., newdata = ...)`.

## Installation

```r
# From CRAN
install.packages("lqr")

# Development version from GitHub
# remotes::install_github("chedgala/lqr")
```

## Quick Tutorial

### 1. Robust Linear Quantile Regression (`ais` dataset)

```r
library(lqr)
data(ais)

# Fit median regression with Student's t errors
fit_t <- lqr(BMI ~ LBM + Sex, data = ais, p = 0.5, dist = "t", silent = TRUE)
summary(fit_t)

# Standard S3 extractors and out-of-sample prediction
coef(fit_t)
logLik(fit_t)
c(AIC = AIC(fit_t), BIC = BIC(fit_t))
predict(fit_t, newdata = data.frame(LBM = c(50, 70), Sex = c(1, 0)))

# Compare all 5 distributions automatically
best <- best.lqr(BMI ~ LBM + Sex, data = ais, p = 0.75, criterion = "AIC", plot = FALSE)
attr(best, "comparison")

# Fit a grid of quantiles
fits <- lqr(BMI ~ LBM, data = ais, p = c(0.25, 0.5, 0.75), dist = "normal", silent = TRUE)
coef(fits)
```

### 2. Bounded Outcomes — Logistic Quantile Regression (`resistance` dataset)

```r
data(resistance)

# Response 'score' is bounded in [0, 4]
fit_log <- logit.lqr(score ~ poly(dose, 2) + type, data = resistance,
                     p = 0.5, a = 0, b = 4, dist = "t", silent = TRUE)

# Predictions are automatically transformed back to (0, 4)
range(fitted(fit_log))
predict(fit_log, newdata = data.frame(dose = c(0.5, 2.0), type = c("A", "B")))

# Log-likelihood and AIC include the exact change-of-variables Jacobian
logLik(fit_log)
AIC(fit_log)
```

### 3. Censored & Missing Data (`cens.lqr`)

```r
data(ais)
y <- ais$BMI
x <- cbind(Intercept = 1, LBM = ais$LBM, Sex = ais$Sex)

# Left-censored (Tobit) example at threshold 20
cc <- as.numeric(y < 20)
LL <- ifelse(cc == 1, -Inf, NA)
UL <- ifelse(cc == 1, 20, NA)
y[cc == 1] <- NA

fit_c <- cens.lqr(y, x, cc, LL, UL, p = 0.5, nu = NULL)
summary(fit_c)
head(fit_c$imputed.values[cc == 1])
```

### 4. Skew Family Distributions (`dSKD`, `pSKD`, `qSKD`, `rSKD`)

```r
x <- seq(-6, 6, length.out = 200)
d <- dSKD(x, mu = 0, sigma = 1, p = 0.75, dist = "slash", nu = 2.5)
F_val <- pSKD(0, mu = 0, sigma = 1, p = 0.75, dist = "t", nu = 4) # == 0.75
q_val <- qSKD(c(0.1, 0.75, 0.9), mu = 0, sigma = 1, p = 0.75, dist = "cont", nu = 0.2, gamma = 0.1)
samp <- rSKD(1000, mu = 0, sigma = 1, p = 0.75, dist = "laplace")
```

## References

- Galarza, C. E., Lachos, V. H., Cabral, C. R. B., & Castro, C. L. (2017). Robust quantile regression using a generalized class of skewed distributions. *Stat*, 6(1), 113–130. <https://doi.org/10.1002/sta4.140>
- Galarza, C. E., Zhang, P., & Lachos, V. H. (2020). Logistic quantile regression for bounded outcomes using a family of heavy-tailed distributions. *Sankhya B*. <https://doi.org/10.1007/s13571-020-00231-0>
- Galarza, C. E., Lachos, V. H., & Bourguignon, M. (2021). A skew-t quantile regression for censored and missing data. *Stat*, 10(1), e379. <https://doi.org/10.1002/sta4.379>
