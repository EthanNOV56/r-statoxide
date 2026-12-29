# statoxide (`r-statoxide`)

[![R-universe](https://ethannov56.r-universe.dev/badges/statoxide)](https://ethannov56.r-universe.dev/statoxide)
[![R-CMD-check & Rust CI](https://github.com/EthanNOV56/r-statoxide/actions/workflows/ci.yml/badge.svg)](https://github.com/EthanNOV56/r-statoxide/actions/workflows/ci.yml)
[![Release Prebuilt Static Libraries](https://github.com/EthanNOV56/r-statoxide/actions/workflows/release-binaries.yml/badge.svg)](https://github.com/EthanNOV56/r-statoxide/actions/workflows/release-binaries.yml)
[![License: MIT OR Apache-2.0](https://img.shields.io/badge/License-MIT%20OR%20Apache--2.0-blue.svg)](#license)
[![StatOxide Rust Core](https://img.shields.io/badge/StatOxide%20Rust%20Core-0.8.1-orange.svg)](https://github.com/EthanNOV56/StatOxide)

Native R bindings to **[StatOxide](https://github.com/EthanNOV56/StatOxide)** (`0.8.1`), a pure-Rust statistical computing library (`kernel` -> `domain` -> `surface`), delivering **all 16/16 StatOxide domains** in a single R package. See the **[StatOxide Documentation Site](https://statoxide.ethannov56.dev)** for guides, architecture docs, and the Verification Corpus (V1–V18).

`statoxide` bridges base R numeric vectors, natively column-major R matrices (`so_linalg::MatRef`), `data.frame` / `{tibble}` / `{data.table}` columns, and `{nanoarrow}` S3 streams directly into StatOxide's pure-Rust numerical kernels via [`savvy`](https://yutannihilation.github.io/savvy/) — with **zero statistical algorithms re-implemented in R or C**.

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

`statoxide` (`0.8.1`) ships a **dual-layer R API** (**672** exported symbols in `NAMESPACE`, **0** Tier-A parity gaps vs. StatOxide Rust `0.8.1`):

1. **Idiomatic top-level `so_*()` estimators & utilities (670 functions + `as_so_table()` + `so`):** Return typed S3 objects across regression, HDFE panel (`so_feols`, `so_feglm`, `so_fepois`, `so_fenegbin`, `FixestMulti`, `so_ritest`), exact-AD post-estimation (`so_post_result`, `so_hypothesis_result`), multi-model tables (`so_etable`), time series, learners, causal inference, survival, multivariate, composable inference (`so_infer_*`), and Bayesian PPL (`so_bayes_model`, `so_bayes_formula_model`, `so_bayes_idata`) with base S3 generics (`print()`, `summary()`, `coef()`, `vcov()`, `confint()`, `predict()`, `residuals()`, `fitted()`, `nobs()`, `logLik()`, `Ops`, `as.data.frame()`, `as_so_table()`, indexing), standalone `so_tidy()` / `so_glance()`, and lazy `{broom}` / `{generics}` registration.
2. **Structured `so$<domain>$<fn>()` locked namespace:** Exposes **704** domain bindings across all **16** active domains (including `so$post`) plus **4** core helpers (`so$version()`, `so$info()`, `so$etable()`, `so$ingest_table_summary()` — **708** callable entries in `so`), with both environment and individual binding locks enforced on load (`.onLoad`), mirroring the Rust (`statoxide`) and Python (`so-py`) API surfaces.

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

### 6. Composable Multi-Stage Inference, HAC, Paired Bootstrap & `EvidenceReport` (`so$infer`)

```r
# 1) Multi-stage OLS/Logit & composable HC0/CR0/HAC/Driscoll-Kraay inference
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
st <- so$infer$fit_ols(s, y30 ~ t)
a <- so$infer$ols(s, y7 ~ t, term = "t")
b <- so$infer$stage_term(st, "t")
m <- so$infer$mean(s, "late", where = "control")

lift <- (b - a) / m
so$infer$infer(lift, vcov = "hc0")               # raw HC0 normal inference (no refit)
so$infer$infer(lift, vcov = "cr0")               # uncorrected one-way CR0 (no refit)
so$infer$infer_coefs(st, vcov = "cr0")           # same-fit batch coefficient inference
ev_fo <- so$infer$evidence(lift, vcov = "cr0")   # structured EvidenceReport (schema v1)

# 2) Time-indexed HAC (Bartlett / Parzen / QS, NW94 / Andrews) & panel Driscoll-Kraay
ts_df <- data.frame(id = 1:60, time = 1:60, y = sin(seq_len(60) / 4))
s_ts <- so$infer$sample(ts_df, unit = "id", time = "time")
mu_ts <- so$infer$mean(s_ts, "y")
so$infer$infer(mu_ts, vcov = "hac", kernel = "qs", auto = "andrews")

# 3) Cross-domain paired bootstrap (shared nominal ResamplingPlan + BCa)
plan <- so$infer$resampling_plan(s, scheme = "cluster", n_replicates = 500L, seed = 42L)
b_delta <- so$infer$bootstrap_ols(plan, y30 ~ t, "t") - so$infer$bootstrap_ols(plan, y7 ~ t, "t")
so$infer$bootstrap_ci(b_delta, method = "bca")
so$infer$evidence(b_delta, method = "bca", format = "json")

# 4) Joint Bayesian posterior pairing preserving 2D (n_chains, n_draws) diagnostics
# p_diff <- so$infer$posterior(idata, "b1") - so$bayes$posterior_estimate(idata, "b0")
# so$infer$posterior_summary(p_diff)
# so$infer$evidence(p_diff, kind = "shortest_hpd", prob = 0.95)
```

`so$infer` requires an explicit `vcov` (`"hc0"`, `"cr0"`, `"hac"`, or `"driscoll_kraay"`), uses 1-based column indices in `ols_xy`, `stage_coef`, `ols_columns`, and `bootstrap_ols_xy`, returns `NULL` for absent or withheld fields, validates full table shapes before row indexing, and emits structured `EvidenceReport` lists or JSON strings (`schema_version == 1L`) separating mechanically verified checks from unverified assumptions without requiring `{jsonlite}`.

---

## Zero-Copy Data Ingestion & Explicit `NA` Sentinel Safety

- **Zero-copy tabular & matrix views:** `as_so_table()` dispatches across base R `data.frame`, `{tibble}`, `{data.table}`, numeric `matrix`, named column `list`, and `{nanoarrow}` `nanoarrow_array` / `nanoarrow_array_stream` (plus Arrow C Data Interface duck-typing). Clean R numeric columns and natively column-major R matrices borrow directly into `so_core::ColumnView::F64` and `so_linalg::MatRef<'_, f64>` without duplicating buffers.
- **Explicit R sentinel validation (`na_bridge`, `#![forbid(unsafe_code)]`):**
  - `NA_integer_` and `NA_logical_` (`i32::MIN`) are checked *before* any numeric or boolean cast, preventing silent `-2147483648` or `TRUE` corruption.
  - `NA_real_` (R's IEEE-754 quiet-NaN payload `1954`) is distinguished from arithmetic `NaN` and handled deterministically under explicit `missing = c("omit", "raise", "propagate")` policies.
  - Non-finite `Inf` / `-Inf` values are always rejected across every missing policy rather than silently dropped.
  - Inspect how any table is ingested with `so_ingest_table_summary(data, missing = "omit")`.

---

## Domain Coverage (All 16 / 16 StatOxide Domains)

| Tier | Domain | `so$` Namespace (`n`) | Representative Exported `so_*()` Functions / Highlights |
| :--- | :--- | :--- | :--- |
| Kernel | **Special Functions** | `so$special` (86) | Gamma/Beta/Error/Normal/Bessel (`j0`–`kv`)/Lambert W/Wright Omega/Zeta/Hypergeometric (`hyp1f1`, `hyp2f1`), noncentral CDFs (`nchisq`, `nct`, `ncf`), log-domain transforms (`logsumexp`, `softplus`, `boxcox`), quadrature, FFT/IFFT |
| Kernel | **Distributions** | `so$dist` (21) | Continuous, discrete, and multivariate distributions (`norm`, `t`, `chisq`, `f`, `beta`, `gamma`, `exp`, `weibull`, `lognorm`, `poisson`, `binom`, `nbinom`, `mvnorm`, `wishart`, `dirichlet`, copulas) |
| Kernel | **Linear Algebra** | `so$linalg` (44) | Column-pivoted QR, SVD, Cholesky/LDLT/LU, SymEig, banded/Toeplitz/Woodbury/sparse Cholesky & `so_sparse_spd_trace_ainv_b`, HDFE demeaning, group reductions |
| Kernel | **Formula Engine** | `so$formula` (13) | Wilkinson-Rogers & `fixest` formula compilation (`so_materialize_formula`, `so_parse_multi`, `i()`, `sunab()`, varying slopes `fe[z]`/`fe[[z]]`/`fe1^fe2`, splines, interactions) |
| Kernel | **Optimization** | `so$optim` (26) | Brent root/min, L-BFGS-B, BFGS, Nelder-Mead, Newton/Trust-Region, QP, Woodbury-ADMM QP, Log-Barrier QP, LP, NNLS, Elastic Net CD, box-simplex projection, quantile LP |
| Kernel | **Composable Inference** | `so$infer` (63) | Root `Sample`/`Rows`, multi-stage OLS/Logit pullbacks, HC0/CR0/HAC/Driscoll-Kraay, paired i.i.d./block/panel bootstrap (BCa/Percentile/Basic/Normal), cross-domain DoubleML/HDFE/Cox bridges, joint Bayesian posterior pairing, `so_infer_weighted_mean_estimate`, structured `EvidenceReport` |
| Kernel | **Post-Estimation** | `so$post` (8) | Exact-AD model-agnostic marginal effects & hypotheses: `so_datagrid`, `so_predictions`, `so_avg_predictions`, `so_comparisons`, `so_avg_comparisons`, `so_slopes`, `so_avg_slopes`, `so_hypotheses` (with Schuirmann TOST) |
| Domain | **Statistics** | `so$stats` (123) | Parametric & nonparametric hypothesis tests (`t`, KS, Wilcoxon, Mann-Whitney, Kruskal-Wallis, Shapiro-Wilk, Jarque-Bera, Levene), correlations (`pearson`, `spearman`, `kendall`), `so_weighted_stats`, quantiles, rolling/streaming moments, multiple testing, power analysis |
| Domain | **Regression** | `so$reg` (56) | OLS/WLS/GLS/RLM/Quantile/Tobit/Mixed Models (`so_ols`, `so_glm`, `so_ridge`, `so_lasso`, Elastic Net paths, Negative Binomial, ZIP/ZINB/Hurdle, Beta/Ordered/Multinomial Logit) with typed `Weights` and classical/HC0–HC4/HAC/Cluster SEs |
| Domain | **Panel Econometrics** | `so$panel` (40) | `fixest`-parity HDFE OLS/GLM/PPML/NegBin (`so_feols`, `so_feglm`, `so_fepois`, `so_fenegbin`), `FixestMulti` (`so_feols_multi`–`so_fenegbin_multi`), `so_ritest_feols`/`so_ritest_ols`, IV (`IvHandle`), Arellano-Bond/Blundell-Bond GMM, Event Study, Borusyak-Jaravel-Spiess, Mundlak/Hausman |
| Domain | **Time Series** | `so$tsa` (61) | Exact Kalman-filter ARIMA/SARIMAX/ETS/UCM, VAR/SVAR, GARCH/EGARCH/GJR-GARCH, HP/BK/Hamilton filters, ADF/KPSS/PP/Johansen tests, ACF/PACF, SPA/MCS, CSCV overfitting test, forecasting |
| Domain | **ML Learners** | `so$learners` (15) | Pure-Rust `ArborSum 0.3.0`-backed Decision Trees, Random Forests, Honest Forests, Histogram GBDT (`f64`), GRF Causal Forests, calibration & cross-validation utilities |
| Domain | **Causal Inference** | `so$causal` (45) | DoubleML (PLR, IRM, LinearDML, CausalForestDML), IPW/AIPW/TMLE, PSM, IV (2SLS/LIML/GMM), TWFE & Callaway-Sant'Anna/Sun-Abraham DiD, Sharp/Fuzzy RDD, Synthetic Control/SDID, Policy Trees, ADMG `so_causal_graph` |
| Domain | **Survival Analysis** | `so$survival` (18) | Kaplan-Meier, Nelson-Aalen, weighted K-sample Log-Rank, Cox PH (`Surv(time, event) ~ ...` & time-varying) with Schoenfeld PH diagnostics (`so_cox_zph`), parametric AFT, Harrell & Uno C-index, Aalen-Johansen CIF, Fine-Gray competing risks |
| Domain | **Multivariate** | `so$multivar` (38) | PCA, Probabilistic PCA, EFA, CCA, GMM, K-Means, Hierarchical Clustering, LDA/QDA, MANOVA, Hotelling's T-squared, PLS, FastICA, Ledoit-Wolf/OAS/EWMA shrinkage, Graphical Lasso, EVT (GPD/GEV), Mardia/Box's M, SEM |
| Domain | **Bayesian PPL** | `so$bayes` (47) | Compiled AD `so_bayes_model` & `so_bayes_formula`/`so_fit_bayes_formula`, NUTS (`FisherDiag`/`LowRank`), `so_sample_walnuts`, `so_sample_mclmc`, HMC, ADVI, Laplace, TMB Sparse Marginal Laplace (`so_eval_marginal_laplace`/`so_fit_marginal_laplace`), Pathfinder, SMC, SBC/LOO-PIT/ESS-BH calibration, PSIS-LOO, WAIC, zero-copy `{nanoarrow}` export (`so_idata_to_arrow`) |

**Core & S3 Utilities:** `so`, `as_so_table`, `so_version`, `so_info`, `so_etable`, `so_ingest_table_summary`, `so_tidy`, `so_glance` (**672** total exported symbols in `NAMESPACE`; **708** callable entries in `so` = **704** domain bindings across **16** domains + **4** core helpers `so$version`, `so$info`, `so$etable`, `so$ingest_table_summary`).

**S3 Generics (19 generics, 184 methods):** `print()`, `summary()`, `coef()`, `vcov()`, `confint()`, `predict()`, `residuals()`, `fitted()`, `nobs()`, `logLik()`, `Ops`, `as.data.frame()`, `as_so_table()`, `length()`, `names()`, `[`, `[[`, plus locked `$<-` / `[[<-` guards and lazy `broom::tidy()` / `broom::glance()` dispatch.

---

## Contributing & Extending StatOxide

- **Documentation Site:** [statoxide.ethannov56.dev](https://statoxide.ethannov56.dev)
- **Building new estimators from R's perspective?** Check out [`so-r2`](https://crates.io/crates/so-r2) on crates.io for R researchers wanting to author and contribute new statistical estimators directly into StatOxide's pure-Rust core.
- **Core Rust workspace:** [github.com/EthanNOV56/StatOxide](https://github.com/EthanNOV56/StatOxide)
- **Bug reports & feature requests:** [github.com/EthanNOV56/r-statoxide/issues](https://github.com/EthanNOV56/r-statoxide/issues)
- **Release notes:** See [NEWS.md](NEWS.md).

---

## License

Dual-licensed under **MIT** ([LICENSE-MIT](LICENSE-MIT)) or **Apache License 2.0** ([LICENSE-APACHE](LICENSE-APACHE)), at your option.
