# Layer 2 API: Locked `so` environment mirroring the 14-module StatOxide namespace
# (`special`, `dist`, `linalg`, `formula`, `stats`, `reg`, `panel`, `tsa`,
# plus explicit Wave 2-5 discovery placeholders for `optim`, `learners`,
# `causal`, `survival`, `multivar`, `bayes`).

make_locked_env <- function(entries) {
  env <- list2env(entries, parent = emptyenv())
  lockEnvironment(env, bindings = TRUE)
  env
}

make_planned_module <- function(domain_name, target_wave) {
  make_locked_env(list(
    domain = domain_name,
    status = paste0("planned (", target_wave, ")"),
    available = function() FALSE
  ))
}

#' Structured StatOxide Module Namespace (`so$<module>$<fn>()`)
#'
#' A locked environment providing structured access to StatOxide's Rust kernel
#' and modeling domains with 1:1 naming parity across Rust (`statoxide`),
#' Python (`so-py`), and R (`statoxide`):
#'
#' - **Wave 1 (active):** `so$special`, `so$dist`, `so$linalg`, `so$formula`,
#'   `so$stats`, `so$reg`, `so$panel`, `so$tsa`, plus `so$version()`,
#'   `so$info()`, and `so$ingest_table_summary()`.
#' - **Waves 2-5 (planned discovery placeholders):** `so$optim`, `so$learners`,
#'   `so$causal`, `so$survival`, `so$multivar`, `so$bayes`.
#'
#' @format A locked R environment.
#' @export
so <- make_locked_env(list(
  version = function() so_version(),
  info = function() so_info(),
  ingest_table_summary = function(data, missing = c("omit", "raise", "propagate")) {
    so_ingest_table_summary(data, missing = match.arg(missing))
  },

  special = make_locked_env(list(
    gamma = function(x) rs_special_gamma(ensure_real_vec(x, "x")),
    lgamma = function(x) rs_special_lgamma(ensure_real_vec(x, "x")),
    digamma = function(x) rs_special_digamma(ensure_real_vec(x, "x")),
    trigamma = function(x) rs_special_trigamma(ensure_real_vec(x, "x")),
    beta = function(a, b) rs_special_beta(ensure_real_vec(a, "a"), ensure_real_vec(b, "b")),
    lbeta = function(a, b) rs_special_lbeta(ensure_real_vec(a, "a"), ensure_real_vec(b, "b")),
    betainc = function(a, b, x) {
      rs_special_betainc(as.double(a)[1L], as.double(b)[1L], ensure_real_vec(x, "x"))
    },
    gammainc = function(a, x) {
      rs_special_gammainc(as.double(a)[1L], ensure_real_vec(x, "x"))
    },
    erf = function(x) rs_special_erf(ensure_real_vec(x, "x")),
    erfc = function(x) rs_special_erfc(ensure_real_vec(x, "x")),
    erfinv = function(x) rs_special_erfinv(ensure_real_vec(x, "x")),
    ndtr = function(x) rs_special_ndtr(ensure_real_vec(x, "x")),
    ndtri = function(p) rs_special_ndtri(ensure_real_vec(p, "p")),
    log_ndtr = function(x) rs_special_log_ndtr(ensure_real_vec(x, "x")),
    expit = function(x) rs_special_expit(ensure_real_vec(x, "x")),
    logit = function(p) rs_special_logit(ensure_real_vec(p, "p"))
  )),

  dist = make_locked_env(list(
    norm_pdf = function(x, mean = 0, sd = 1, log = FALSE) {
      rs_dist_norm_pdf(ensure_real_vec(x, "x"), as.double(mean)[1L], as.double(sd)[1L], isTRUE(log))
    },
    norm_cdf = function(q, mean = 0, sd = 1, lower.tail = TRUE) {
      rs_dist_norm_cdf(
        ensure_real_vec(q, "q"),
        as.double(mean)[1L],
        as.double(sd)[1L],
        isTRUE(lower.tail)
      )
    },
    norm_ppf = function(p, mean = 0, sd = 1, lower.tail = TRUE) {
      rs_dist_norm_ppf(
        ensure_real_vec(p, "p"),
        as.double(mean)[1L],
        as.double(sd)[1L],
        isTRUE(lower.tail)
      )
    },
    t_pdf = function(x, df, log = FALSE) {
      rs_dist_t_pdf(ensure_real_vec(x, "x"), as.double(df)[1L], isTRUE(log))
    },
    t_cdf = function(q, df, lower.tail = TRUE) {
      rs_dist_t_cdf(ensure_real_vec(q, "q"), as.double(df)[1L], isTRUE(lower.tail))
    },
    t_ppf = function(p, df, lower.tail = TRUE) {
      rs_dist_t_ppf(ensure_real_vec(p, "p"), as.double(df)[1L], isTRUE(lower.tail))
    },
    chisq_pdf = function(x, df, log = FALSE) {
      rs_dist_chisq_pdf(ensure_real_vec(x, "x"), as.double(df)[1L], isTRUE(log))
    },
    chisq_cdf = function(q, df, lower.tail = TRUE) {
      rs_dist_chisq_cdf(ensure_real_vec(q, "q"), as.double(df)[1L], isTRUE(lower.tail))
    },
    chisq_ppf = function(p, df, lower.tail = TRUE) {
      rs_dist_chisq_ppf(ensure_real_vec(p, "p"), as.double(df)[1L], isTRUE(lower.tail))
    },
    f_pdf = function(x, df1, df2, log = FALSE) {
      rs_dist_f_pdf(ensure_real_vec(x, "x"), as.double(df1)[1L], as.double(df2)[1L], isTRUE(log))
    },
    f_cdf = function(q, df1, df2, lower.tail = TRUE) {
      rs_dist_f_cdf(
        ensure_real_vec(q, "q"),
        as.double(df1)[1L],
        as.double(df2)[1L],
        isTRUE(lower.tail)
      )
    },
    f_ppf = function(p, df1, df2, lower.tail = TRUE) {
      rs_dist_f_ppf(
        ensure_real_vec(p, "p"),
        as.double(df1)[1L],
        as.double(df2)[1L],
        isTRUE(lower.tail)
      )
    }
  )),

  linalg = make_locked_env(list(
    col_piv_qr_ls = function(x, y) {
      rs_linalg_col_piv_qr_ls(ensure_real_matrix(x, "x"), ensure_real_vec(y, "y"))
    },
    svd = function(x) rs_linalg_svd(ensure_real_matrix(x, "x")),
    cholesky_solve = function(a, b) {
      rs_linalg_cholesky_solve(ensure_real_matrix(a, "a"), ensure_real_vec(b, "b"))
    }
  )),

  formula = make_locked_env(list(
    materialize = function(formula, data, missing = c("omit", "raise", "propagate")) {
      so_materialize_formula(formula, data, missing = match.arg(missing))
    }
  )),

  stats = make_locked_env(list(
    t_test_one_sample = function(x, mu = 0, alternative = c("two.sided", "less", "greater")) {
      so_t_test(x, mu = mu, alternative = match.arg(alternative))
    },
    t_test_two_sample = function(
      x,
      y,
      var_equal = FALSE,
      alternative = c("two.sided", "less", "greater")
    ) {
      so_t_test(x, y, var.equal = var_equal, alternative = match.arg(alternative))
    },
    t_test_paired = function(x, y, alternative = c("two.sided", "less", "greater")) {
      so_t_test(x, y, paired = TRUE, alternative = match.arg(alternative))
    },
    ks_test_two_sample = function(x, y, alternative = c("two.sided", "less", "greater")) {
      so_ks_test(x, y, alternative = match.arg(alternative))
    },
    pearson_corr = function(x, y, alternative = c("two.sided", "less", "greater")) {
      so_pearson_corr(x, y, alternative = match.arg(alternative))
    },
    spearman_corr = function(x, y, alternative = c("two.sided", "less", "greater")) {
      so_spearman_corr(x, y, alternative = match.arg(alternative))
    },
    shapiro_wilk = function(x) so_shapiro_test(x),
    describe = function(x) so_describe(x)
  )),

  reg = make_locked_env(list(
    ols = function(
      formula,
      data,
      vcov = "OLS",
      cluster = NULL,
      lags = NULL,
      missing = c("omit", "raise", "propagate")
    ) {
      so_ols(formula, data, vcov = vcov, cluster = cluster, lags = lags, missing = match.arg(missing))
    },
    ols_fit = function(x, y, vcov = "OLS", cluster = NULL, lags = NULL, col_names = NULL) {
      so_ols_fit(x, y, vcov = vcov, cluster = cluster, lags = lags, col_names = col_names)
    },
    glm = function(
      formula,
      data,
      family = "gaussian",
      link = NULL,
      vcov = "OLS",
      missing = c("omit", "raise", "propagate")
    ) {
      so_glm(formula, data, family = family, link = link, vcov = vcov, missing = match.arg(missing))
    },
    glm_fit = function(x, y, family = "gaussian", link = NULL, vcov = "OLS", col_names = NULL) {
      so_glm_fit(x, y, family = family, link = link, vcov = vcov, col_names = col_names)
    },
    ridge = function(x, y, lambda = 1.0, fit_intercept = TRUE, col_names = NULL) {
      so_ridge(x, y, lambda = lambda, fit_intercept = fit_intercept, col_names = col_names)
    },
    lasso = function(x, y, lambda = 0.1, alpha = 1.0, fit_intercept = TRUE, col_names = NULL) {
      so_lasso(x, y, lambda = lambda, alpha = alpha, fit_intercept = fit_intercept, col_names = col_names)
    }
  )),

  panel = make_locked_env(list(
    feols = function(
      formula,
      data,
      vcov = "OLS",
      cluster = NULL,
      lags = NULL,
      drop_singletons = TRUE,
      missing = c("omit", "raise", "propagate")
    ) {
      so_feols(
        formula,
        data,
        vcov = vcov,
        cluster = cluster,
        lags = lags,
        drop_singletons = drop_singletons,
        missing = match.arg(missing)
      )
    },
    feols_fit = function(
      y,
      x,
      fe_groups,
      vcov = "OLS",
      cluster = NULL,
      lags = NULL,
      drop_singletons = TRUE,
      col_names = NULL
    ) {
      so_feols_fit(
        y,
        x,
        fe_groups,
        vcov = vcov,
        cluster = cluster,
        lags = lags,
        drop_singletons = drop_singletons,
        col_names = col_names
      )
    }
  )),

  tsa = make_locked_env(list(
    arima = function(
      y,
      order = c(1L, 0L, 0L),
      seasonal = c(0L, 0L, 0L, 0L),
      include_constant = NULL,
      enforce_stationarity = TRUE
    ) {
      so_arima(
        y,
        order = order,
        seasonal = seasonal,
        include_constant = include_constant,
        enforce_stationarity = enforce_stationarity
      )
    },
    forecast = function(object, h = 1L, level = 0.95) so_forecast(object, h = h, level = level),
    adf_test = function(
      x,
      trend = c("c", "n", "ct"),
      lag_rule = c("aic", "bic", "tstat"),
      max_lags = NULL,
      lags = NULL
    ) {
      so_adf_test(
        x,
        trend = match.arg(trend),
        lag_rule = match.arg(lag_rule),
        max_lags = max_lags,
        lags = lags
      )
    },
    acf = function(x, nlags = NULL, adjusted = FALSE) so_acf(x, nlags = nlags, adjusted = adjusted),
    pacf = function(x, nlags = NULL) so_pacf(x, nlags = nlags)
  )),

  # Planned Waves 2-5 discovery placeholders (honest status, never fake stubs)
  optim = make_planned_module("so-optim", "Waves 2-5"),
  learners = make_planned_module("so-learners", "Waves 2-5"),
  causal = make_planned_module("so-causal", "Waves 2-5"),
  survival = make_planned_module("so-survival", "Waves 2-5"),
  multivar = make_planned_module("so-multivar", "Waves 2-5"),
  bayes = make_planned_module("so-bayes", "Waves 2-5")
))
