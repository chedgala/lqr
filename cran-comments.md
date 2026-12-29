## R CMD check results

### Win-Builder (`R-devel`)
- `R Under development (unstable) (2026-12-27 r91164 ucrt)`, Windows Server 2022 x64 (build 20348)
- Checked: `2026-12-29 13:49:16 UTC`
- Log: `https://win-builder.r-project.org/ojQHSM0E6n8s/00check.log`
- `0 errors | 0 warnings | 1 note`
- Note:
  ```
  Possibly misspelled words in DESCRIPTION:
    Bourguignon (30:51)
    Lachos (29:5, 30:40)
    Zhang (28:68)
  ```
  These are author surnames from the cited methodological papers: Galarza, Zhang and Lachos (2020) `<doi:10.1007/s13571-020-00231-0>` and Galarza, Lachos and Bourguignon (2021) `<doi:10.1002/sta4.379>`.

### Local (`R CMD check --as-cran --run-donttest`)
- Windows 11 x64 (build 26300), R 4.5.0 (2025-04-11 ucrt)
- `0 errors | 0 warnings | 3 notes` (local environment only: unable to verify clock, `pandoc` not installed for `NEWS.md`/`README.md`, `V8` not installed for HTML math check; none appear on Win-Builder).

## Reverse dependencies
Checked both CRAN reverse dependencies against `ald 1.4` and `lqr 5.3` using `R CMD check --no-manual`:
- `qrLMM 2.4`: `Status: OK` (`testthat.R` passed)
- `qrNLMM 4.1`: `Status: OK` (`testthat.R` passed)

## Summary of changes in 5.3
- Added consistent lowercase primary API functions `logit.lqr()`, `logit.best.lqr()`, and `egig()` while retaining `Log.lqr()`, `Log.best.lqr()`, and `Egig()` as exact backward-compatible aliases (avoiding S3 conflict with `base::log()`).
- Fixed Contaminated Normal EM (`dist == "cn"` -> `dist == "cont"` and user-specified `gamma`), missing factor of `2` in `loglikN()`, deterministic closed-form `densSl()`, and `cens.lqr()` stability/convergence for Tobit left-censored models (`lgamma()`, `max.iter`, `nu >= 2` grid, singular/extreme censoring guards, sorted envelope markers).
- Replaced slow `pSKD()`/`qSKD()` approximations with exact closed forms for `"normal"`, `"t"`, and `"laplace"`, exact mixture CDF + fast bracketed `uniroot()` for `"cont"`, and smooth bounded integration + inversion for `"slash"`.
- Added the exact change-of-variables Jacobian to `logit.lqr()`/`logit.best.lqr()` log-likelihood and information criteria, counted estimated shape parameters consistently in `npar`, fixed graphics `par()` leaks and validation bugs, added standard S3 methods (`print`, `summary`, `coef`, `fitted`, `residuals`, `logLik`, `AIC`, `BIC`, `extractAIC`, `nobs`, `predict`) on `c("lqr", "qr")`, migrated `DESCRIPTION` to `Authors@R`, added `NEWS.md`, and added a `testthat` (edition 3) test suite (111 passing assertions).
