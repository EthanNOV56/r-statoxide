# statoxide (R Package — `r-statoxide`)

Native R bindings to **StatOxide** (`0.4.0`), a first-principles statistical computing ecosystem written in pure Rust (`kernel` -> `domain` -> `surface`), covering **all 14/14 StatOxide domains**.

`r-statoxide` exposes zero-copy R numeric vectors, natively column-major R matrices (`faer::MatRef`), `data.frame`/`tibble`/`data.table` columns, and `{nanoarrow}` S3 interoperability directly to StatOxide's pure-Rust numerical kernels via [`savvy`](https://yutannihilation.github.io/savvy/) — with zero statistical algorithms re-implemented in R or C.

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
1. **Idiomatic top-level `so_*()` estimators** returning typed S3 objects (`so_ols`, `so_glm`, `so_feols`, `so_arima`, `so_penalized`, `so_cox`, `so_aft`, `so_km`, `so_causal`, `so_multivar`, `so_learner`, `so_bayes_idata`, `so_htest`) supporting `print()`, `summary()`, `coef()`, `vcov()`, `confint()`, `predict()`, `residuals()`, `fitted()`, `nobs()`, `logLik()`, `so_tidy()`, `so_glance()`, and optional `broom::tidy()` / `broom::glance()`.
2. **Structured `so$<module>$<fn>()` locked namespace** mirroring the Rust (`statoxide`) and Python (`so-py`) API surfaces across all 14 domains.

```r
library(statoxide)

# 1. Regression (Formula OLS with HC3 SEs & zero-leakage prediction, GLM)
fit <- so_ols(mpg ~ wt + hp + wt:hp, data = mtcars, vcov = "HC3")
summary(fit)
predict(fit, newdata = mtcars[1:5, ], interval = "confidence")

glm_fit <- so_glm(am ~ wt + hp, data = mtcars, family = "binomial")
summary(glm_fit)

# 2. Panel Econometrics (HDFE Fixed Effects) & Time Series (Exact Kalman ARIMA)
fe_fit <- so_feols(mpg ~ wt + hp | cyl, data = mtcars)
ts_fit <- so_arima(as.numeric(lh), order = c(1L, 0L, 0L))
so_forecast(ts_fit, h = 5L)

# 3. Survival Analysis (Kaplan-Meier, Log-Rank, Cox PH, AFT, Competing Risks)
km <- so_kaplan_meier(time = c(2, 4, 5, 7, 9), event = c(1, 1, 0, 1, 1))
cox_fit <- so_cox_ph(Surv(time, status) ~ age + ph.ecog, data = survival::lung)
summary(cox_fit)

# 4. Causal Inference (DoubleML, IPW/AIPW, 2SLS IV, Staggered DiD, RDD, SCM, ADMG ID)
g <- so_causal_graph(directed = list(c("Z", "X"), c("Z", "Y"), c("X", "Y")))
g$identify("X", "Y")

# 5. Multivariate Statistics (PCA, EFA, CCA, GMM, LDA/QDA, MANOVA, PLS, SEM)
pca_fit <- so_pca(as.matrix(iris[, 1:4]), n_components = 2L)
lda_fit <- so_lda(as.matrix(iris[, 1:4]), iris$Species)

# 6. Native Rust Bayesian Probabilistic Programming (NUTS, HMC, ADVI, Laplace, Pathfinder, SMC)
m <- so_bayes_model()
m$normal("mu", 0, 10)
m$observe_normal("y", mu = "mu", sigma = 1.0, y = c(2.1, 1.9, 2.3, 1.8, 2.2))
idata <- so_sample_nuts(m, n_chains = 2L, n_warmup = 300L, n_draws = 300L, compute_log_lik = TRUE)
summary(idata)
so_psis_loo(idata)
```

## Domain Coverage (14 / 14 Shipped in `0.4.0`)

| Domain | Namespace | Shipped Highlights |
| :--- | :--- | :--- |
| **Special Functions** | `so$special` | `gamma`, `lgamma`, `digamma`, `trigamma`, `beta`, `lbeta`, `betainc`, `gammainc`, `erf`, `erfc`, `erfinv`, `ndtr`, `ndtri`, `log_ndtr`, `expit`, `logit` |
| **Distributions** | `so$dist` | Normal, Student-t, Chi-Squared, Fisher-F (`pdf`, `cdf`, `ppf`) |
| **Linear Algebra** | `so$linalg` | `col_piv_qr_ls`, `svd`, `cholesky_solve` |
| **Formula Engine** | `so$formula` | Wilkinson-Rogers formula compiler (`so_materialize_formula`) |
| **Optimization** | `so$optim` | `so_brent_root`, `so_brent_min`, `so_lbfgs_b`, `so_nelder_mead`, `so_solve_qp`, `so_solve_lp`, `so_nnls`, `so_elastic_net_cd`, `so_project_simplex`, `so_solve_quantile_lp` |
| **Statistics** | `so$stats` | `so_t_test`, `so_ks_test`, `so_pearson_corr`, `so_spearman_corr`, `so_shapiro_test`, `so_describe` |
| **Regression** | `so$reg` | `so_ols`, `so_ols_fit`, `so_glm`, `so_glm_fit`, `so_ridge`, `so_lasso` |
| **Panel Econometrics** | `so$panel` | `so_feols`, `so_feols_fit`, `so_iv_2sls`, `so_did_twfe`, `so_did_cs`, `so_rd_sharp`, `so_synth_control` |
| **Time Series** | `so$tsa` | `so_arima`, `so_forecast`, `so_adf_test`, `so_acf`, `so_pacf` |
| **ML Learners** | `so$learners` | `so_decision_tree_reg`, `so_decision_tree_clf`, `so_random_forest_reg`, `so_random_forest_clf`, `so_hist_gbdt_reg`, `so_hist_gbdt_clf`, `so_causal_forest` |
| **Causal Inference** | `so$causal` | `so_dml_plr`, `so_dml_irm`, `so_ipw`, `so_aipw`, `so_psm`, `so_iv_2sls`, `so_did_twfe`, `so_did_cs`, `so_rd_sharp`, `so_synth_control`, `so_linear_dml`, `so_causal_graph` |
| **Survival Analysis** | `so$survival` | `so_kaplan_meier`, `so_nelson_aalen`, `so_logrank_test`, `so_cox_ph`, `so_cox_ph_fit`, `so_cox_zph`, `so_aft`, `so_concordance_index`, `so_uno_c_index`, `so_aalen_johansen`, `so_fine_gray` |
| **Multivariate** | `so$multivar` | `so_pca`, `so_fa`, `so_cca`, `so_gmm`, `so_lda`, `so_qda`, `so_manova`, `so_hotelling_t2`, `so_pls`, `so_fast_ica`, `so_ledoit_wolf`, `so_graphical_lasso`, `so_mardia_test`, `so_box_m`, `so_sem` |
| **Bayesian PPL** | `so$bayes` | `so_bayes_model`, `so_sample_nuts`, `so_sample_hmc`, `so_fit_advi`, `so_fit_laplace`, `so_fit_pathfinder`, `so_sample_smc`, `so_rhat`, `so_ess_bulk`, `so_ess_tail`, `so_psis_loo`, `so_waic`, `so_bayes_summary`, `so_bayes_draws`, `so_bayes_lm`, `so_bayes_logit` |

## License

Dual-licensed under **MIT** ([LICENSE-MIT](LICENSE-MIT)) or **Apache License 2.0** ([LICENSE-APACHE](LICENSE-APACHE)), at your option.
