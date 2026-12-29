# statoxide 0.8.1 (2026-12-29)

* **Upgraded Pure-Rust StatOxide Core to `0.8.1` (crates.io):**
  * Bumped all 17 crates.io `so-*` dependencies (`so-core` through `so-bayes`) to `0.8.1`, bringing in analytical LM-damped Newton-Raphson AFT (`5.6x` Weibull/LogNormal/LogLogistic speedup, `10.99x` vs R `survival::survreg`), portable safe SIMD `so-stats` (`12.7x` `t_test_ind`, `7.9x` $O(n)$ `levene_test`, `1.7x` radix `adjust_pvalues`), zero-allocation `weighted_mean_estimate` (`4.1x`), Cluster-Gram OLS bootstrap (`10.4x` 4T / `39.6x` 1T), and parallel single-pass Sterbenz-anchored LOWESS (`21.7x` 4T).
* **Zero-Copy `so_ols_fit()` Matrix Borrowing (GH `#1`):**
  * Eliminated eager `8.4 MB` design-matrix and response copies plus redundant finiteness pre-scans in `so_ols_fit()` under `missing = "raise"` by borrowing R's column-major `SEXP` buffers directly as `MatRef` and forwarding `.x_mat` on demand to post-fit VCOV overrides (`vcov`, `summary`, `confint`, `so_tidy`, `so$post`) and zero-copy `predict()`.
  * Quiet-host `50k x 20` matrix OLS speedup: `12.61 -> 4.63 ms` (**`2.72x`**, **`3.28x`** vs `stats::lm.fit`) at 4T and `14.37 -> 7.40 ms` (**`1.94x`**, **`2.07x`** vs `stats::lm.fit`) at 1T (`1.95x` faster than `so_ols()` at 4T).
* **Windows Rust `>= 1.101` + Rtools45 Compatibility Fix:**
  * Updated `configure.win` and `src/Makevars.win.in` to detect `x86_64-pc-windows-gnu` with `rustc >= 1.101` and Rtools GNU `ld < 2.44` (native Windows PE `.tls$`/`SECREL` bug, sourceware 31092) and automatically link with Rust's bundled `ld.lld.exe`, while pinning prebuilt Windows staticlibs in `release-binaries.yml` to Rust `1.100.1` so users without Rust/lld can still link via Rtools45.
  * Archived `v0.8.0` Windows `x86_64` 4T & 1T R-vs-R benchmark baselines under `benches/results/`.

# statoxide 0.8.0 (2026-12-28)

* **Upgraded Pure-Rust StatOxide Core to `0.8.0` (`LinearSpan 0.1.6` + `ArborSum 0.3.0`):**
  * Bumped all 17 crates.io `so-*` dependencies (`so-core` through `so-bayes`) to `0.8.0`, upgrading to `LinearSpan 0.1.6` (zero duplicate `linearspan-*` versions; `ValidatedMat` zero-rescan GEMV, gradual dot/GEMV finiteness guards, 4T Cholesky/Cox scaling fixes, upfront `SparseSelInv` preallocation) and `ArborSum 0.3.0`.
  * Achieved full **0-gap Tier-A R surface parity** across **16/16** locked domains (**672** exported symbols in `NAMESPACE`, **184** S3 methods across **19** generics, **704** domain bindings + **4** core helpers = **708** callable entries in `so`).
* **Wave A1 — Typed Observation Weights & `MissingPolicy` Parity (ADR-005):**
  * Added typed `Weights` (`"frequency"`, `"analytic"`, `"sampling"`) and unified `MissingPolicy` parity across regression (`so_ols`, `so_glm`), panel (`so_feols`, `IvHandle` S3 methods), survival (`so_cox_ph`, `so_aft`), multivariate, statistics (`so_weighted_stats`), and `so$infer` (`so_infer_weighted_mean_estimate`), enforcing the full `Weights x VcovKind` covariance and explicit refusal matrix.
* **Wave A2 — Multi-Model `so_etable()` & Exact-AD Post-Estimation Engine (`so$post`, 16th Locked Domain; ADR-006):**
  * Added `so_etable()` / `so$etable()` multi-model publication tables with refit-free `vcov` switching and 5 escaped renderers (`console`, `markdown`, `latex`, `html`, `typst`).
  * Added **`so$post`** as the **16th active locked domain** (`so_datagrid()`, `so_predictions()`, `so_avg_predictions()`, `so_comparisons()`, `so_avg_comparisons()`, `so_slopes()`, `so_avg_slopes()`, `so_hypotheses()` with exact-AD `Dual` / `HyperDual` delta-method SEs, Schuirmann TOST equivalence testing, and S3 `tidy`/`confint`/`vcov` support).
* **Wave A3 — `fixest` Parity: HDFE GLM/PPML/NegBin, Varying Slopes, Multi-Estimation & `ritest` (ADR-007):**
  * Added concentrated HDFE-IRLS estimators (`so_feglm()`, `so_feglm_fit()`, `so_fepois()`, `so_fepois_fit()`, `so_fenegbin()`, `so_fenegbin_fit()`) with 2-stage Correia-Guimaraes-Zylkin separation detection, EIM sandwich SEs, and explicit refusal for absorbed-FE `HC2`-`HC4`.
  * Added `fixest` formula grammar (`i()`, `sunab()`, varying slopes `fe[z]`/`fe[[z]]`/`fe1^fe2`, `so_parse_multi()`), `FixestMulti` multi-estimation (`so_feols_multi()`, `so_feglm_multi()`, `so_fepois_multi()`, `so_fenegbin_multi()`), and fast FWL randomization inference (`so_ritest_feols()`, `so_ritest_ols()`).
* **Wave A4 — Bayesian Algorithmic Leap, Calibration & `{nanoarrow}` Export (ADR-008):**
  * Added `FisherDiag` (new default) and `LowRank` mass matrices, `so_sample_walnuts()` (WALNUTS), and `so_sample_mclmc()` (isokinetic MCLMC with `max_eevpd` refusal).
  * Added sparse SPD trace (`so_sparse_spd_trace_ainv_b()`), TMB Sparse Marginal Laplace (`so_eval_marginal_laplace()`, `so_fit_marginal_laplace()`), and `BayesFormulaModel` (`so_bayes_formula()`, `so_fit_bayes_formula()`, `so_eval_pointwise_log_lik()`, `so_sample_posterior_predictive()`).
  * Added simulation-based and posterior-predictive calibration diagnostics (`so_sbc_check()`, `so_sbc_from_draws()`, `so_sbc_from_ranks()`, `so_loo_pit()`, `so_loo_pit_continuous()`, `so_loo_pit_discrete()`, `so_loo_pit_discrete_cdf()`, `so_ess_adjusted_bh_test()`) and zero-copy `{nanoarrow}` posterior export (`so_idata_to_arrow()`).

# statoxide 0.7.0 (2026-12-21)

* **Upgraded Pure-Rust StatOxide Core to `0.7.0` (`LinearSpan 0.1.4` + `ArborSum 0.2.1`):**
  * Bumped all 17 crates.io `so-*` dependencies (`so-core` through `so-bayes`) to `0.7.0`, replacing `faer` with `LinearSpan 0.1.4` behind `so-linalg` and delegating CART, Random Forests, GRF, and native `f64` HistGBDT to `ArborSum 0.2.1` behind `so-learners` (cutting external Rust dependencies from 137 to 52 while keeping the R API unchanged).
  * Inherits all `0.7.0` numerical hardening fixes across `so-special`, `so-linalg`, `so-optim`, `so-reg`, `so-panel`, `so-tsa`, `so-survival`, and `so-multivar`, plus AVX2 split-scanning / 4-buffer histogram / hybrid `FlatArrayTree` inference improvements from `ArborSum 0.2.1`.

# statoxide 0.6.0 (2026-12-17)

* **Upgraded Pure-Rust StatOxide Core to `0.6.0` (crates.io, zero `rand` crates):**
  * Bumped all 17 crates.io `so-*` dependencies (`so-core` through `so-bayes`) to `0.6.0`, bringing in TOMS 708 / Temme tail-accurate `betainc` & `StudentT` asymptotics up to `df = 1e200`, 3-regime saddlepoint `NoncentralF`, power-of-two equilibrated `so-stats` & `so-multivar` covariance shrinkage, continuous SVD rank truncation in `RidgeModel`, explicit-`Par` `so-linalg` decompositions with outer-Rayon nesting guard, 31 legacy numerical boundary fixes across 12 crates, and hot-loop primitives.
* **Paired Panel/Time-Block Bootstrap & Time-Series Resampling (`so$infer`):**
  * Extended `so_infer_resampling_plan()` with Goncalves (2011) panel time-block schemes (`"panel_moving_block"`, `"panel_circular_block"`, `"panel_stationary_block"`) and `$n_time_periods()`, plus unconditional rejection of i.i.d. BCa on serially dependent block plans.
  * Added paired bootstrap producers `so_infer_bootstrap_sd()`, `so_infer_bootstrap_sd_values()`, `so_infer_bootstrap_sharpe()`, `so_infer_bootstrap_sharpe_values()`, Kuensch Blocks-of-Blocks `so_infer_bootstrap_acf()`, `so_infer_bootstrap_acf_values()`, and `so_infer_bootstrap_replicates()` (all bound in `so$infer`).
* **Cross-Domain Composable Inference Bridges (`so$infer`):**
  * Added thin `Sample` bridges for DoubleML (`so_infer_dml_plr()`, `so_infer_dml_irm()` with cluster-grouped folds and ATTE treatment-probability orthogonality), multi-way HDFE Panel OLS (`so_infer_fe_ols()`, `so_infer_fe_ols_xy()` with Conley-Taber guards), and Cox Proportional Hazards / Andersen-Gill counting-process models (`so_infer_cox_ph()`, `so_infer_cox_ph_formula()`, `so_infer_cox_time_varying()` with exact Efron & Breslow Lin-Wei score residuals matching `survival::coxph` to `< 1e-12`).
  * Expanded `NAMESPACE` to **149** exports and locked `so$infer` to **51** bindings (**182** domain bindings across 15 domains; **185** callable entries in `so`).

# statoxide 0.5.0 (2026-12-16)

* **Upgraded Pure-Rust StatOxide Core to `0.5.0`:**
  * Bumped all 17 crates.io `so-*` dependencies (`so-core` through `so-bayes`, including `so-infer`) to `0.5.0`, bringing in bit-frozen pure-Rust RFC-8439 ChaCha8 `SoRng` (zero external `rand` crates), pole-guarded BCa intervals, full-lag Bochner-PSD Quadratic Spectral HAC, and hardened OLS/HDFE/rolling/recursive kernels.
* **Composable Inference (`so$infer` & `so$bayes$posterior_estimate`, Phases 1–4):**
  * Added `#![forbid(unsafe_code)]` `savvy` bindings for `so-infer` root samples (with optional integer `time` / `time_ids` `TimeAxis` and strict S3/sentinel guards), composable `Ops` arithmetic (`+`, `-`, `*`, `/` with reverse scalar forms), raw `hc0`, uncorrected one-way `cr0`, time-series `hac` (`bartlett`, `parzen`, `quadratic_spectral`/`qs`, fixed `lags`, fixed `bandwidth`, `auto = "nw94"` / `"andrews"`), and panel `driscoll_kraay` variance reductions, structured `explain()` audit trails, ragged-list protection, and selection-first `where` projection.
  * Added zero-math multi-stage reverse-mode pullback bindings (`so_infer_fit_ols()`, `so_infer_fit_ols_xy()`, `so_infer_fit_logit()`, `so_infer_fit_logit_xy()`, `so_infer_predict()`, `so_infer_predict_table()`, `so_infer_mean_generated()`, `so_infer_residual_mean()`, `so_infer_residual_mean_values()`, `so_infer_ols_columns()`) plus same-fit multi-contrast reuse (`so_infer_stage_coef()`, `so_infer_stage_term()`, `so_infer_stage_contrast()`, `so_infer_stage_infer_contrasts()`, `so_infer_stage_infer_coefs()`, with 1-based R column indexing and locked `so$infer$*` bindings).
  * Added cross-domain paired bootstrap resampling (`so_infer_resampling_plan()`, `so_infer_bootstrap_mean()`, `so_infer_bootstrap_mean_values()`, `so_infer_bootstrap_ols()`, `so_infer_bootstrap_ols_xy()`, `so_infer_bootstrap_ci()`, `Ops.so_infer_bootstrap()`, `print.so_infer_resampling_plan()`, `print.so_infer_bootstrap()`) with nominal `ResamplingPlan` identity, lossless 64-bit R seed extraction up to `2^53`, subgroup `where` support, and BCa/Percentile/Basic/Normal/NormalBC intervals.
  * Added joint Bayesian posterior pairing (`so_infer_posterior()` / `so$bayes$posterior_estimate()`, `so_infer_posterior_ci()`, `so_infer_posterior_draws()`, `so_infer_posterior_summary()`, `Ops.so_infer_posterior()`, `print.so_infer_posterior()`) bridging `so_bayes_idata` with 0-ULP column-major 2D chain matrix transposition, Vehtari et al. (2021) split R-hat/ESS/MCSE diagnostics, and zero-straddling ratio Cauchy-tail withholding.
  * Added unified structured `EvidenceReport` generation (`so_infer_evidence(..., format = c("list", "json"))`, `print.so_infer_evidence()`, `schema_version == 1L`) spanning `so_infer_estimate`, `so_infer_explanation`, `so_infer_bootstrap`, and `so_infer_posterior` with zero additional R dependencies.

# statoxide 0.4.0

Inaugural `0.4.0` public release of **statoxide** (`r-statoxide`), bringing all **14/14 StatOxide pure-Rust statistical computing domains** to R with zero statistical algorithms re-implemented in R or C.

## Complete 14/14 Domain Coverage

* **Kernel (`so$special`, `so$dist`, `so$linalg`, `so$formula`, `so$optim`):** Special functions (16 functions), probability distributions (`norm`, `t`, `chisq`, `f` PDF/CDF/PPF), rank-revealing column-pivoted QR / SVD / Cholesky linear algebra, Wilkinson-Rogers formula compilation (`so_materialize_formula()`), and numerical optimization (Brent root/minimization, L-BFGS-B, Nelder-Mead, QP, LP, NNLS, Elastic Net coordinate descent, simplex projection, quantile LP).
* **Classical Statistics, Regression, Panel HDFE & Time Series (`so$stats`, `so$reg`, `so$panel`, `so$tsa`):** One-/two-sample/paired t-tests, two-sample KS, Pearson/Spearman correlation, Shapiro-Wilk, descriptive statistics; OLS/GLM with classical, HC0-HC4, HAC (Newey-West), and cluster-robust SEs plus Ridge/Lasso; `fixest`-style high-dimensional fixed-effects (`so_feols()`, `so_feols_fit()`); exact Kalman-filter ARIMA, forecasting, ADF unit-root test, ACF, and PACF.
* **Pure-Rust ML Learners & Causal Inference (`so$learners`, `so$causal`):** Decision trees, Random Forests, Histogram GBDT, and GRF Causal Forests; DoubleML (PLR, IRM, LinearDML), IPW, Doubly Robust AIPW, Propensity Score Matching, 2SLS/LIML/GMM IV, TWFE & Callaway-Sant'Anna staggered DiD, Sharp RDD, Synthetic Control, and ADMG graphical causal identification (`so_causal_graph()`).
* **Survival Analysis & Multivariate Statistics (`so$survival`, `so$multivar`):** Kaplan-Meier, Nelson-Aalen, weighted K-sample Log-Rank, Cox PH (`Surv(time, event) ~ ...` & matrix) with Schoenfeld PH diagnostics (`so_cox_zph()`), parametric AFT (Weibull, Log-Normal, Log-Logistic), Harrell & Uno C-index, Aalen-Johansen CIF, and Fine-Gray competing risks; PCA, EFA, CCA, GMM, LDA/QDA, MANOVA, Hotelling's T-squared, PLS, FastICA, Ledoit-Wolf shrinkage, Graphical Lasso, Mardia's test, Box's M, and SEM.
* **Native Rust Bayesian PPL (`so$bayes`):** Compiled reverse-mode AD (`so-autodiff`) probabilistic model builder (`so_bayes_model()`), NUTS, HMC, ADVI, exact-Hessian Laplace, Pathfinder, SMC, ArviZ-grade diagnostics (`so_rhat()`, `so_ess_bulk()`, `so_ess_tail()`, `so_psis_loo()`, `so_waic()`), and high-level `so_bayes_lm()` / `so_bayes_logit()`.

## Dual-Layer S3 & `so$` Namespace API

* **98 exported symbols** (`96` top-level `so_*()` functions, `as_so_table()` S3 generic, and locked `so` environment containing `130` domain bindings across all 14 domains plus `3` core helpers).
* **11 S3 generics (31 user-facing S3 methods):** `print()`, `summary()`, `coef()`, `vcov()`, `confint()`, `predict()`, `residuals()`, `fitted()`, `nobs()`, `logLik()`, and `as_so_table()`.
* Standalone `so_tidy()` and `so_glance()` helpers plus lazy S3 registration for `{broom}` and `{generics}` when installed.

## Zero-Copy `savvy` + `{nanoarrow}` Bridge & Explicit `NA` Sentinel Safety

* Zero-copy borrowing of base R numeric vectors, column-major R matrices (`faer::MatRef`), and `data.frame` / `{tibble}` / `{data.table}` columns into StatOxide's pure-Rust kernels via `savvy` `0.11`.
* `{nanoarrow}` S3 interoperability via `as_so_table.nanoarrow_array()`, `as_so_table.nanoarrow_array_stream()`, and Arrow C Data Interface duck-typing.
* `#![forbid(unsafe_code)]` R sentinel validator (`na_bridge`) checking `NA_integer_` / `NA_logical_` (`i32::MIN`) before any cast, distinguishing `NA_real_` (payload `1954`) from `NaN`, enforcing explicit `missing = c("omit", "raise", "propagate")` policies, and rejecting non-finite `Inf` / `-Inf`.

## Distribution, Licensing & Verification

* Polars-style `configure` / `configure.win` prebuilt static library resolution with SHA-256 verification against `tools/lib-sums.tsv` and a 5-target GitHub Actions release pipeline (Linux `x86_64`/`aarch64`, macOS `x86_64`/`arm64`, Windows `x86_64-pc-windows-gnu`).
* Dual-licensed under **MIT OR Apache-2.0**.
* Verified across **545/545** passing `testthat` assertions, including live CRAN reference oracle comparisons against `stats`, `MASS`, and `survival`.
