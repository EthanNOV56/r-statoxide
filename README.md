# statoxide (`r-statoxide`)

[![R-universe](https://ethannov56.r-universe.dev/badges/statoxide)](https://ethannov56.r-universe.dev/statoxide)
[![R-CMD-check & Rust CI](https://github.com/EthanNOV56/r-statoxide/actions/workflows/ci.yml/badge.svg)](https://github.com/EthanNOV56/r-statoxide/actions/workflows/ci.yml)
[![Release Prebuilt Static Libraries](https://github.com/EthanNOV56/r-statoxide/actions/workflows/release-binaries.yml/badge.svg)](https://github.com/EthanNOV56/r-statoxide/actions/workflows/release-binaries.yml)
[![License: MIT OR Apache-2.0](https://img.shields.io/badge/License-MIT%20OR%20Apache--2.0-blue.svg)](#license)
[![StatOxide Rust Core](https://img.shields.io/badge/StatOxide%20Rust%20Core-0.4.0-orange.svg)](https://github.com/EthanNOV56/StatOxide)

Native R bindings to **[StatOxide](https://github.com/EthanNOV56/StatOxide)** (`0.4.0` shipped core + implemented &amp; verified unreleased `so-infer`), a first-principles statistical computing ecosystem written in pure Rust (`kernel` -> `domain` -> `surface`), delivering **all 15/15 StatOxide domains** in a single R package.

`statoxide` bridges base R numeric vectors, natively column-major R matrices (`faer::MatRef`), `data.frame` / `{tibble}` / `{data.table}` columns, and `{nanoarrow}` S3 streams directly into StatOxide's pure-Rust numerical kernels via [`savvy`](https://yutannihilation.github.io/savvy/) — with **zero statistical algorithms re-implemented in R or C**.

---

## Installation

### R-universe (Recommended — Zero Rust Toolchain Needed)

```r
install.packages(
  "statoxide",
  repos = c("https://ethannov56.r-universe.dev", "https://cloud.r-project.org")
)
```

### GitHub + Prebuilt Static Libraries (`pak`, fast ~3s link once release binaries are published)

```r
Sys.setenv(NOT_CRAN = "true")
pak::pak("EthanNOV56/r-statoxide")
```

When `NOT_CRAN = "true"`, the Polars-style `configure` / `configure.win` build scripts fetch the matching prebuilt `libstatoxide_r.a` static archive from GitHub Releases and verify its SHA-256 digest against [`tools/lib-sums.tsv`](tools/lib-sums.tsv) across Linux (`x86_64`, `aarch64`), macOS (`x86_64`, `arm64`), and Windows (`x86_64-pc-windows-gnu`).

### Build from Source (Local Rust Toolchain, `rustc >= 1.97`)

```r
Sys.setenv(LIBSTATOXIDE_BUILD = "true")
pak::pak("EthanNOV56/r-statoxide")
```

### R-multiverse (Planned)

Community binary distribution via [R-multiverse](https://community.r-multiverse.org) is planned once community registration completes.

---

## Dual-Layer API & Quickstarts

`statoxide` ships a **dual-layer R API** (**119** exported symbols in `NAMESPACE` on the development tree; **109** in shipped `0.4.0` before unreleased multi-stage `so$infer` additions):

1. **Idiomatic top-level `so_*()` estimators (117 functions + `as_so_table()`):** Return typed S3 objects (`so_ols`, `so_glm`, `so_feols`, `so_arima`, `so_penalized`, `so_causal`, `so_linear_dml`, `so_cox`, `so_aft`, `so_fine_gray`, `so_km`, `so_na`, `so_aj`, `so_learner`, `so_multivar`, `so_bayes_model`, `so_bayes_idata`, `so_causal_graph`, `so_forecast`, `so_htest`, `so_infer_sample`, `so_infer_ols_stage`, `so_infer_logit_stage`, `so_infer_generated`, `so_infer_estimate`, `so_infer_result`, `so_infer_explanation`) with base S3 generics (`print()`, `summary()`, `coef()`, `vcov()`, `confint()`, `predict()`, `residuals()`, `fitted()`, `nobs()`, `logLik()`, `Ops`, `as_so_table()`), standalone `so_tidy()` / `so_glance()`, and lazy `{broom}` / `{generics}` registration.
2. **Structured `so$<domain>$<fn>()` locked namespace:** Exposes **151** domain bindings across all **15** active domains (**14** shipped in `0.4.0` + unreleased `so$infer`) plus **3** core helpers (`so$version()`, `so$info()`, `so$ingest_table_summary()`), with both environment and individual binding locks enforced on load (`.onLoad`), mirroring the Rust (`statoxide`) and Python (`so-py`) API surfaces.

### 1. OLS with HC3 Robust Standard Errors & Prediction Intervals

```r
library(statoxide)

fit <- so_ols(mpg ~ wt + hp + wt:hp, data = mtcars, vcov = "HC3")
summary(fit)
predict(fit, newdata = mtcars[1:5, ], interval = "confidence")
so_tidy(fit, conf.int = TRUE)
```

### 2. High-Dimensional Fixed Effects (Two-Way HDFE Panel OLS)

```r
set.seed(42)
panel <- expand.grid(firm = 1:20, year = 1:6)
panel$x <- rnorm(nrow(panel))
panel$y <- 1.5 * panel$x + panel$firm * 0.2 + panel$year * 0.5 + rnorm(nrow(panel))

fe_fit <- so_feols(y ~ x | firm + year, data = panel, vcov = "Cluster", cluster = "firm")
summary(fe_fit)
```

### 3. Survival Analysis (Cox Proportional Hazards & Schoenfeld PH Test)

```r
cox_fit <- so_cox_ph(Surv(futime, fustat) ~ age + rx + resid.ds, data = survival::ovarian)
summary(cox_fit)
so_cox_zph(cox_fit)
predict(cox_fit, newdata = survival::ovarian[1:5, ], type = "risk")
```

### 4. Causal Inference (Cross-Fitted DoubleML PLR & ADMG Identification)

```r
set.seed(42)
n <- 300L
X <- matrix(rnorm(n * 3L), nrow = n, ncol = 3L)
d <- 0.7 * X[, 1L] - 0.4 * X[, 2L] + rnorm(n, sd = 0.8)
y <- 1.0 + 1.5 * X[, 1L] - 0.8 * X[, 2L] + 2.0 * d + rnorm(n, sd = 0.4)

dml <- so_dml_plr(y, d, X, ml_l = "ridge", ml_m = "ridge", n_folds = 5L, seed = 42L)
summary(dml)

g <- so_causal_graph(directed = list(c("Z", "X"), c("Z", "Y"), c("X", "Y")))
g$identify("X", "Y")
```

### 5. Native Rust Bayesian Probabilistic Programming (NUTS MCMC & PSIS-LOO)

```r
m <- so_bayes_model()
m$normal("mu", 0, 10)
m$observe_normal("y", mu = "mu", sigma = 1.0, y = c(2.1, 1.9, 2.3, 1.8, 2.2))

idata <- so_sample_nuts(
  m,
  n_chains = 2L,
  n_warmup = 300L,
  n_draws = 300L,
  compute_log_lik = TRUE,
  seed = 42L
)
summary(idata)
so_psis_loo(idata)
```

### 6. Composable First-Order Inference (`so$infer`, Implemented &amp; Verified, Pending Release)

```r
df <- data.frame(
  id = c(41L, 9L, 70L, 18L, 23L, 88L, 4L, 55L),
  site = c(8L, 8L, 2L, 2L, 7L, 7L, 3L, 3L),
  t = c(0, 1, 0, 1, 0, 1, 0, 1),
  y7 = c(4, 5, 8, 9, 6, 10, 10, 12),
  late = c(2, 4, 6, 5, 4, 9, 4, 6)
)
df$y30 <- df$y7 + df$late
df$control <- df$t == 0

s <- so$infer$sample(df, unit = "id", cluster = "site")
a <- so$infer$ols(s, y7 ~ t, term = "t")
b <- so$infer$ols(s, y30 ~ t, term = "t")
m <- so$infer$mean(s, "late", where = "control")

lift <- (b - a) / m
so$infer$infer(lift, vcov = "hc0")    # raw HC0 normal inference (no refit)
so$infer$infer(lift, vcov = "cr0")    # uncorrected one-way CR0 (no refit)
so$infer$explain(lift, vcov = "cr0")  # support, leaves, denominator checks, diagnostics
```

`so$infer` requires an explicit `vcov` (`"hc0"` or `"cr0"`, pointwise first-order normal inference without finite-sample corrections), uses 1-based column indices in `ols_xy`, returns `NULL` for absent optional fields, validates full table shapes before row indexing, and projects referenced columns on selected rows after verifying unit IDs and logical `where` masks.

---

## Zero-Copy Data Ingestion & Explicit `NA` Sentinel Safety

- **Zero-copy tabular & matrix views:** `as_so_table()` dispatches across base R `data.frame`, `{tibble}`, `{data.table}`, numeric `matrix`, named column `list`, and `{nanoarrow}` `nanoarrow_array` / `nanoarrow_array_stream` (plus Arrow C Data Interface duck-typing). Clean R numeric columns and natively column-major R matrices borrow directly into `so_core::ColumnView::F64` and `so_linalg::MatRef<'_, f64>` without duplicating buffers.
- **Explicit R sentinel validation (`na_bridge`, `#![forbid(unsafe_code)]`):**
  - `NA_integer_` and `NA_logical_` (`i32::MIN`) are checked *before* any numeric or boolean cast, preventing silent `-2147483648` or `TRUE` corruption.
  - `NA_real_` (R's IEEE-754 quiet-NaN payload `1954`) is distinguished from arithmetic `NaN` and handled deterministically under explicit `missing = c("omit", "raise", "propagate")` policies.
  - Non-finite `Inf` / `-Inf` values are always rejected across every missing policy rather than silently dropped.
  - Inspect how any table is ingested with `so_ingest_table_summary(data, missing = "omit")`.

---

## Domain Coverage (14 / 14 Shipped in `0.4.0` + Unreleased `so$infer` = 15 / 15)

| Tier | Domain | `so$` Namespace (`n`) | Exported `so_*()` Functions / Bindings |
| :--- | :--- | :--- | :--- |
| Kernel | **Special Functions** | `so$special` (16) | `so$special$`: `gamma`, `lgamma`, `digamma`, `trigamma`, `beta`, `lbeta`, `betainc`, `gammainc`, `erf`, `erfc`, `erfinv`, `ndtr`, `ndtri`, `log_ndtr`, `expit`, `logit` |
| Kernel | **Distributions** | `so$dist` (12) | `so$dist$`: `norm_pdf`, `norm_cdf`, `norm_ppf`, `t_pdf`, `t_cdf`, `t_ppf`, `chisq_pdf`, `chisq_cdf`, `chisq_ppf`, `f_pdf`, `f_cdf`, `f_ppf` |
| Kernel | **Linear Algebra** | `so$linalg` (3) | `so$linalg$`: `col_piv_qr_ls`, `svd`, `cholesky_solve` |
| Kernel | **Formula Engine** | `so$formula` (1) | `so_materialize_formula` (`so$formula$materialize`) |
| Kernel | **Optimization** | `so$optim` (11) | `so_brent_root`, `so_brent_min`, `so_lbfgs_b`, `so_nelder_mead`, `so_solve_qp` (also `so$optim$qp`), `so_solve_lp`, `so_nnls`, `so_elastic_net_cd`, `so_project_simplex`, `so_solve_quantile_lp` |
| Kernel | **Composable Inference** *(unreleased)* | `so$infer` (21) | `so_infer_sample`, `so_infer_sample_from_ids`, `so_infer_select`, `so_infer_filter`, `so_infer_ols`, `so_infer_ols_xy`, `so_infer_fit_ols`, `so_infer_fit_ols_xy`, `so_infer_fit_logit`, `so_infer_fit_logit_xy`, `so_infer_predict`, `so_infer_predict_table`, `so_infer_mean`, `so_infer_mean_values`, `so_infer_mean_generated`, `so_infer_residual_mean`, `so_infer_residual_mean_values`, `so_infer_ols_columns`, `so_infer_from_contributions`, `so_infer_infer`, `so_infer_explain` (+ `Ops`/`coef`/`print` S3 methods) |
| Domain | **Statistics** | `so$stats` (8) | `so_t_test` (`t_test_one_sample`, `t_test_two_sample`, `t_test_paired`), `so_ks_test`, `so_pearson_corr`, `so_spearman_corr`, `so_shapiro_test`, `so_describe` |
| Domain | **Regression** | `so$reg` (6) | `so_ols`, `so_ols_fit`, `so_glm`, `so_glm_fit`, `so_ridge`, `so_lasso` |
| Domain | **Panel Econometrics** | `so$panel` (7) | `so_feols`, `so_feols_fit` (plus shared `so_iv_2sls`, `so_did_twfe`, `so_did_cs`, `so_rd_sharp`, `so_synth_control`) |
| Domain | **Time Series** | `so$tsa` (5) | `so_arima`, `so_forecast`, `so_adf_test`, `so_acf`, `so_pacf` |
| Domain | **ML Learners** | `so$learners` (7) | `so_decision_tree_reg`, `so_decision_tree_clf`, `so_random_forest_reg`, `so_random_forest_clf`, `so_hist_gbdt_reg`, `so_hist_gbdt_clf`, `so_causal_forest` |
| Domain | **Causal Inference** | `so$causal` (12) | `so_dml_plr`, `so_dml_irm`, `so_ipw`, `so_aipw`, `so_psm`, `so_iv_2sls`, `so_did_twfe`, `so_did_cs`, `so_rd_sharp`, `so_synth_control`, `so_linear_dml`, `so_causal_graph` |
| Domain | **Survival Analysis** | `so$survival` (11) | `so_kaplan_meier`, `so_nelson_aalen`, `so_logrank_test`, `so_cox_ph`, `so_cox_ph_fit`, `so_cox_zph`, `so_aft`, `so_concordance_index`, `so_uno_c_index`, `so_aalen_johansen`, `so_fine_gray` |
| Domain | **Multivariate** | `so$multivar` (15) | `so_pca`, `so_fa`, `so_cca`, `so_gmm`, `so_lda`, `so_qda`, `so_manova`, `so_hotelling_t2`, `so_pls`, `so_fast_ica`, `so_ledoit_wolf`, `so_graphical_lasso`, `so_mardia_test`, `so_box_m`, `so_sem` |
| Domain | **Bayesian PPL** | `so$bayes` (16) | `so_bayes_model`, `so_sample_nuts`, `so_sample_hmc`, `so_fit_advi`, `so_fit_laplace`, `so_fit_pathfinder`, `so_sample_smc`, `so_rhat`, `so_ess_bulk`, `so_ess_tail`, `so_psis_loo`, `so_waic`, `so_bayes_summary`, `so_bayes_draws`, `so_bayes_lm`, `so_bayes_logit` |

**Core & S3 Utilities (7 additional exports):** `so`, `as_so_table`, `so_version`, `so_info`, `so_ingest_table_summary`, `so_tidy`, `so_glance` (**119** total exported symbols; **154** callable entries in `so` including `so$version`, `so$info`, `so$ingest_table_summary`).

**S3 Generics (14 generics, 43 user-facing methods):** `print()`, `summary()`, `coef()`, `vcov()`, `confint()`, `predict()`, `residuals()`, `fitted()`, `nobs()`, `logLik()`, `Ops`, `as_so_table()`, plus locked `$<-` / `[[<-` guards and lazy `broom::tidy()` / `broom::glance()` dispatch.

---

## Contributing & Extending StatOxide

- **Building new estimators from R's perspective?** Check out [`so-r2`](https://crates.io/crates/so-r2) on crates.io for R researchers wanting to author and contribute new statistical estimators directly into StatOxide's pure-Rust core.
- **Core Rust workspace:** [github.com/EthanNOV56/StatOxide](https://github.com/EthanNOV56/StatOxide)
- **Bug reports & feature requests:** [github.com/EthanNOV56/r-statoxide/issues](https://github.com/EthanNOV56/r-statoxide/issues)
- **Release notes:** See [NEWS.md](NEWS.md).

---

## License

Dual-licensed under **MIT** ([LICENSE-MIT](LICENSE-MIT)) or **Apache License 2.0** ([LICENSE-APACHE](LICENSE-APACHE)), at your option.
