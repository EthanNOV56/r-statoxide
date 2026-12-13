# statoxide (R Package — `r-statoxide`)

Native R bindings to **StatOxide**, a first-principles statistical computing ecosystem written in pure Rust (`kernel` -> `domain` -> `surface`).

`r-statoxide` exposes zero-copy R numeric vectors, natively column-major R matrices (`faer::MatRef`), `data.frame`/`tibble`/`data.table` columns, and optional `{nanoarrow}` Arrow C Data Interface tables directly to StatOxide's pure-Rust numerical kernels via [`savvy`](https://yutannihilation.github.io/savvy/) — with zero statistical algorithms re-implemented in R or C.

## Installation

### Prebuilt Binaries (No Rust Toolchain Required)

**Via R-multiverse:**

```r
install.packages(
  "statoxide",
  repos = c("https://community.r-multiverse.org", getOption("repos"))
)
```

**Via R-universe:**

```r
install.packages(
  "statoxide",
  repos = c("https://ethannov56.r-universe.dev", getOption("repos"))
)
```

**Via `pak` (uses verified prebuilt static libraries when `NOT_CRAN=true`):**

```r
Sys.setenv(NOT_CRAN = "true")
pak::pak("EthanNOV56/r-statoxide")
```

### Building From Source (Requires Rust `rustc >= 1.97`)

```r
Sys.setenv(LIBSTATOXIDE_BUILD = "true")
pak::pak("EthanNOV56/r-statoxide")
```

## Quickstart

`statoxide` provides a **dual-layer R API**:
1. **Idiomatic top-level `so_*()` estimators** returning typed S3 objects (`so_ols`, `so_glm`, `so_feols`, `so_arima`, `so_penalized`, `so_htest`) supporting `print()`, `summary()`, `coef()`, `vcov()`, `confint()`, `predict()`, `residuals()`, `fitted()`, `nobs()`, `logLik()`, and optional `broom::tidy()` / `broom::glance()`.
2. **Structured `so$<module>$<fn>()` namespace** mirroring the Rust (`statoxide`) and Python (`so-py`) API surfaces.

```r
library(statoxide)

# 1. Formula OLS with robust HC3 standard errors and zero-leakage prediction
fit <- so_ols(mpg ~ wt + hp + wt:hp, data = mtcars, vcov = "HC3")
summary(fit)
coef(fit)
vcov(fit, type = "HC1")
confint(fit)
predict(fit, newdata = mtcars[1:5, ], interval = "confidence")

# 2. Matrix escape hatch (zero-copy column-major R matrix -> faer::MatRef)
X <- model.matrix(mpg ~ wt + hp, data = mtcars)
fit_mat <- so_ols_fit(X, mtcars$mpg, vcov = "HC3")

# 3. Generalized Linear Models (Gaussian, Binomial, Poisson, Gamma)
glm_fit <- so_glm(am ~ wt + hp, data = mtcars, family = "binomial")
summary(glm_fit)

# 4. High-Dimensional Fixed Effects Panel OLS
fe_fit <- so_feols(mpg ~ wt + hp | cyl, data = mtcars)
summary(fe_fit)

# 5. Time Series (Exact Kalman MLE ARIMA, ADF, ACF/PACF)
ts_fit <- so_arima(as.numeric(lh), order = c(1L, 0L, 0L))
so_forecast(ts_fit, h = 5L)
so_adf_test(as.numeric(lh))

# 6. Structured `so` namespace (special functions, distributions, stats, ...)
so$version()
so$special$lgamma(c(1, 2, 5))
so$dist$norm_cdf(c(-1.96, 0, 1.96))
so$stats$t_test_two_sample(mtcars$mpg[mtcars$am == 0], mtcars$mpg[mtcars$am == 1])
```

## Wave Coverage Status

| Wave | Domains | Status |
| :--- | :--- | :--- |
| **Wave 1** | Core (`na_bridge`, zero-copy matrix/table, `{nanoarrow}` helper), `so$special`, `so$dist`, `so$linalg`, `so$formula`, `so$stats`, `so$reg` (`so_ols`, `so_glm`, `so_ridge`, `so_lasso`), `so$panel` (`so_feols`), `so$tsa` (`so_arima`, `so_adf_test`, `so_acf`, `so_pacf`) | **Shipped (`0.4.0`)** |
| **Waves 2–5** | `so$optim`, `so$survival`, `so$multivar`, `so$learners`, `so$causal`, `so$bayes` and expanded panel/TSA/regression estimators | Planned (`0.5.0` track) |

## License

Dual-licensed under **MIT** ([LICENSE-MIT](LICENSE-MIT)) or **Apache License 2.0** ([LICENSE-APACHE](LICENSE-APACHE)), at your option.
