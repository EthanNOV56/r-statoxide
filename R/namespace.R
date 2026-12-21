# Layer 2 API: Locked `so` environment mirroring ALL 15 StatOxide domains
# (`special`, `dist`, `linalg`, `formula`, `optim`, `infer`, `stats`, `reg`,
# `panel`, `tsa`, `learners`, `causal`, `survival`, `multivar`, `bayes`).

make_locked_env <- function(entries) {
  env <- list2env(entries, parent = emptyenv())
  lockEnvironment(env, bindings = TRUE)
  env
}

#' Structured StatOxide Module Namespace (`so$<module>$<fn>()`)
#'
#' A locked environment providing structured access to all 15 StatOxide kernel
#' and modeling domains with 1:1 naming parity across Rust (`statoxide`),
#' Python (`so-py`), and R (`statoxide`):
#'
#' - **Kernel:** `so$special`, `so$dist`, `so$linalg`, `so$formula`, `so$optim`, `so$infer`
#' - **Domains:** `so$stats`, `so$reg`, `so$panel`, `so$tsa`, `so$learners`,
#'   `so$causal`, `so$survival`, `so$multivar`, `so$bayes`
#' - **Core helpers:** `so$version()`, `so$info()`, `so$ingest_table_summary()`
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

  optim = make_locked_env(list(
    brent_root = function(f, lower, upper, tol = 1e-12, max_iter = 200L) {
      so_brent_root(f, lower, upper, tol = tol, max_iter = max_iter)
    },
    brent_min = function(f, lower, upper, tol = 1e-12, max_iter = 500L) {
      so_brent_min(f, lower, upper, tol = tol, max_iter = max_iter)
    },
    lbfgs_b = function(
      par,
      fn,
      gr = NULL,
      lower = NULL,
      upper = NULL,
      max_iter = 500L,
      grad_tol = 1e-8
    ) {
      so_lbfgs_b(par, fn, gr = gr, lower = lower, upper = upper, max_iter = max_iter, grad_tol = grad_tol)
    },
    nelder_mead = function(
      par,
      fn,
      max_iter = NULL,
      f_tol = 1e-12,
      x_tol = 1e-12,
      adaptive = TRUE
    ) {
      so_nelder_mead(par, fn, max_iter = max_iter, f_tol = f_tol, x_tol = x_tol, adaptive = adaptive)
    },
    solve_qp = function(H, c, A = NULL, b = NULL, G = NULL, h = NULL, max_iter = 200L, tol = 1e-10) {
      so_solve_qp(H, c, A = A, b = b, G = G, h = h, max_iter = max_iter, tol = tol)
    },
    qp = function(H, c, A = NULL, b = NULL, G = NULL, h = NULL, max_iter = 200L, tol = 1e-10) {
      so_solve_qp(H, c, A = A, b = b, G = G, h = h, max_iter = max_iter, tol = tol)
    },
    solve_lp = function(c, A, b, max_iter = 200L, tol = 1e-10) {
      so_solve_lp(c, A, b, max_iter = max_iter, tol = tol)
    },
    nnls = function(x, y, max_iter = 10000L, tol = 1e-10) {
      so_nnls(x, y, max_iter = max_iter, tol = tol)
    },
    elastic_net_cd = function(
      x,
      y,
      lambda = 0.1,
      alpha = 1.0,
      fit_intercept = TRUE,
      non_negative = FALSE,
      weights = NULL,
      max_iter = 10000L,
      tol = 1e-10
    ) {
      so_elastic_net_cd(
        x, y, lambda = lambda, alpha = alpha, fit_intercept = fit_intercept,
        non_negative = non_negative, weights = weights, max_iter = max_iter, tol = tol
      )
    },
    project_simplex = function(v, radius = 1.0) so_project_simplex(v, radius = radius),
    solve_quantile_lp = function(x, y, tau = 0.5, max_iter = 200L, tol = 1e-10) {
      so_solve_quantile_lp(x, y, tau = tau, max_iter = max_iter, tol = tol)
    }
  )),

  infer = make_locked_env(list(
    sample = function(data, unit, cluster = NULL, time = NULL) {
      so_infer_sample(data, unit = unit, cluster = cluster, time = time)
    },
    sample_from_ids = function(unit_ids, cluster_ids = NULL, time_ids = NULL) {
      so_infer_sample_from_ids(unit_ids, cluster_ids = cluster_ids, time_ids = time_ids)
    },
    select = function(sample, ids, data = NULL, unit = NULL) {
      so_infer_select(sample, ids = ids, data = data, unit = unit)
    },
    filter = function(sample, mask) {
      so_infer_filter(sample, mask = mask)
    },
    ols = function(sample, formula, term, data = NULL, where = NULL, unit = NULL) {
      so_infer_ols(sample, formula = formula, term = term, data = data, where = where, unit = unit)
    },
    ols_xy = function(sample, x, y, term_index) {
      so_infer_ols_xy(sample, x = x, y = y, term_index = term_index)
    },
    mean = function(sample, column, where = NULL, data = NULL, unit = NULL) {
      so_infer_mean(sample, column = column, where = where, data = data, unit = unit)
    },
    mean_values = function(sample, y) {
      so_infer_mean_values(sample, y = y)
    },
    fit_ols = function(sample, formula, data = NULL, where = NULL, unit = NULL) {
      so_infer_fit_ols(sample, formula = formula, data = data, where = where, unit = unit)
    },
    fit_ols_xy = function(sample, x, y, label = "ols_stage") {
      so_infer_fit_ols_xy(sample, x = x, y = y, label = label)
    },
    fit_logit = function(sample, formula, data = NULL, where = NULL, unit = NULL) {
      so_infer_fit_logit(sample, formula = formula, data = data, where = where, unit = unit)
    },
    fit_logit_xy = function(sample, x, y, label = "logit_stage") {
      so_infer_fit_logit_xy(sample, x = x, y = y, label = label)
    },
    predict = function(stage, sample, x) {
      so_infer_predict(stage, sample = sample, x = x)
    },
    predict_table = function(stage, sample, data = NULL, where = NULL, unit = NULL) {
      so_infer_predict_table(stage, sample = sample, data = data, where = where, unit = unit)
    },
    stage_coef = function(stage, col_index) {
      so_infer_stage_coef(stage, col_index = col_index)
    },
    stage_term = function(stage, term) {
      so_infer_stage_term(stage, term = term)
    },
    stage_contrast = function(stage, contrast) {
      so_infer_stage_contrast(stage, contrast = contrast)
    },
    infer_contrasts = function(
      stage,
      contrasts,
      vcov = "hc0",
      alpha = 0.05,
      null = 0.0,
      kernel = NULL,
      lags = NULL,
      bandwidth = NULL,
      auto = NULL
    ) {
      so_infer_stage_infer_contrasts(
        stage,
        contrasts = contrasts,
        vcov = vcov,
        alpha = alpha,
        null = null,
        kernel = kernel,
        lags = lags,
        bandwidth = bandwidth,
        auto = auto
      )
    },
    infer_coefs = function(
      stage,
      vcov = "hc0",
      alpha = 0.05,
      null = 0.0,
      kernel = NULL,
      lags = NULL,
      bandwidth = NULL,
      auto = NULL
    ) {
      so_infer_stage_infer_coefs(
        stage,
        vcov = vcov,
        alpha = alpha,
        null = null,
        kernel = kernel,
        lags = lags,
        bandwidth = bandwidth,
        auto = auto
      )
    },
    mean_generated = function(predicted) {
      so_infer_mean_generated(predicted)
    },
    residual_mean = function(sample, predicted, column, where = NULL, data = NULL, unit = NULL) {
      so_infer_residual_mean(
        sample,
        predicted = predicted,
        column = column,
        where = where,
        data = data,
        unit = unit
      )
    },
    residual_mean_values = function(predicted, y) {
      so_infer_residual_mean_values(predicted, y = y)
    },
    ols_columns = function(sample, columns, y, term_index, label = NULL) {
      so_infer_ols_columns(sample, columns = columns, y = y, term_index = term_index, label = label)
    },
    from_contributions = function(sample, value, signed, label = "custom") {
      so_infer_from_contributions(sample, value = value, signed = signed, label = label)
    },
    infer = function(
      estimate,
      vcov,
      alpha = 0.05,
      null = 0.0,
      kernel = NULL,
      lags = NULL,
      bandwidth = NULL,
      auto = NULL
    ) {
      so_infer_infer(
        estimate,
        vcov = vcov,
        alpha = alpha,
        null = null,
        kernel = kernel,
        lags = lags,
        bandwidth = bandwidth,
        auto = auto
      )
    },
    explain = function(
      estimate,
      vcov,
      alpha = 0.05,
      null = 0.0,
      kernel = NULL,
      lags = NULL,
      bandwidth = NULL,
      auto = NULL
    ) {
      so_infer_explain(
        estimate,
        vcov = vcov,
        alpha = alpha,
        null = null,
        kernel = kernel,
        lags = lags,
        bandwidth = bandwidth,
        auto = auto
      )
    },
    resampling_plan = function(
      sample,
      scheme = "iid",
      n_replicates = 1000L,
      seed = 0,
      block_length = NULL,
      avg_block_len = NULL
    ) {
      so_infer_resampling_plan(
        sample,
        scheme = scheme,
        n_replicates = n_replicates,
        seed = seed,
        block_length = block_length,
        avg_block_len = avg_block_len
      )
    },
    bootstrap_mean = function(plan, column, where = NULL, data = NULL, unit = NULL) {
      so_infer_bootstrap_mean(plan, column = column, where = where, data = data, unit = unit)
    },
    bootstrap_mean_values = function(plan, y) {
      so_infer_bootstrap_mean_values(plan, y = y)
    },
    bootstrap_sd = function(plan, column, where = NULL, data = NULL, unit = NULL) {
      so_infer_bootstrap_sd(plan, column = column, where = where, data = data, unit = unit)
    },
    bootstrap_sd_values = function(plan, y) {
      so_infer_bootstrap_sd_values(plan, y = y)
    },
    bootstrap_sharpe = function(
      plan,
      column,
      risk_free = 0.0,
      periods_per_year = 1.0,
      where = NULL,
      data = NULL,
      unit = NULL
    ) {
      so_infer_bootstrap_sharpe(
        plan,
        column = column,
        risk_free = risk_free,
        periods_per_year = periods_per_year,
        where = where,
        data = data,
        unit = unit
      )
    },
    bootstrap_sharpe_values = function(plan, returns, risk_free = 0.0, periods_per_year = 1.0) {
      so_infer_bootstrap_sharpe_values(
        plan,
        returns = returns,
        risk_free = risk_free,
        periods_per_year = periods_per_year
      )
    },
    bootstrap_acf = function(plan, column, lag = 1L, where = NULL, data = NULL, unit = NULL) {
      so_infer_bootstrap_acf(
        plan,
        column = column,
        lag = lag,
        where = where,
        data = data,
        unit = unit
      )
    },
    bootstrap_acf_values = function(plan, series, lag = 1L) {
      so_infer_bootstrap_acf_values(plan, series = series, lag = lag)
    },
    bootstrap_ols = function(plan, formula, term, data = NULL, where = NULL, unit = NULL) {
      so_infer_bootstrap_ols(
        plan,
        formula = formula,
        term = term,
        data = data,
        where = where,
        unit = unit
      )
    },
    bootstrap_ols_xy = function(plan, x, y, term_index) {
      so_infer_bootstrap_ols_xy(plan, x = x, y = y, term_index = term_index)
    },
    bootstrap_ci = function(bootstrap, method = "bca", conf_level = 0.95) {
      so_infer_bootstrap_ci(bootstrap, method = method, conf_level = conf_level)
    },
    bootstrap_replicates = function(bootstrap) {
      so_infer_bootstrap_replicates(bootstrap)
    },
    dml_plr = function(
      sample,
      y,
      d,
      x,
      target_col = 1L,
      ml_l = "ridge",
      ml_m = "ridge",
      score = "partialling_out",
      n_folds = 5L,
      seed = 42
    ) {
      so_infer_dml_plr(
        sample,
        y = y,
        d = d,
        x = x,
        target_col = target_col,
        ml_l = ml_l,
        ml_m = ml_m,
        score = score,
        n_folds = n_folds,
        seed = seed
      )
    },
    dml_irm = function(
      sample,
      y,
      d,
      x,
      ml_g = "ridge",
      ml_m = "logit",
      score = "ate",
      trim = 0.01,
      n_folds = 5L,
      seed = 42
    ) {
      so_infer_dml_irm(
        sample,
        y = y,
        d = d,
        x = x,
        ml_g = ml_g,
        ml_m = ml_m,
        score = score,
        trim = trim,
        n_folds = n_folds,
        seed = seed
      )
    },
    fe_ols = function(
      sample,
      formula,
      term,
      data = NULL,
      where = NULL,
      unit = NULL,
      weights = NULL,
      drop_singletons = TRUE,
      hdfe_tol = 1e-10,
      hdfe_max_iter = 10000L
    ) {
      so_infer_fe_ols(
        sample,
        formula = formula,
        term = term,
        data = data,
        where = where,
        unit = unit,
        weights = weights,
        drop_singletons = drop_singletons,
        hdfe_tol = hdfe_tol,
        hdfe_max_iter = hdfe_max_iter
      )
    },
    fe_ols_xy = function(
      sample,
      y,
      x,
      fe_groups,
      target_col = 1L,
      weights = NULL,
      drop_singletons = TRUE,
      hdfe_tol = 1e-10,
      hdfe_max_iter = 10000L
    ) {
      so_infer_fe_ols_xy(
        sample,
        y = y,
        x = x,
        fe_groups = fe_groups,
        target_col = target_col,
        weights = weights,
        drop_singletons = drop_singletons,
        hdfe_tol = hdfe_tol,
        hdfe_max_iter = hdfe_max_iter
      )
    },
    cox_ph = function(
      sample,
      time,
      event,
      x,
      target_col = 1L,
      ties = "efron",
      strata = NULL,
      weights = NULL,
      max_iter = 100L,
      tol = 1e-9
    ) {
      so_infer_cox_ph(
        sample,
        time = time,
        event = event,
        x = x,
        target_col = target_col,
        ties = ties,
        strata = strata,
        weights = weights,
        max_iter = max_iter,
        tol = tol
      )
    },
    cox_ph_formula = function(
      sample,
      formula,
      duration_col,
      event_col,
      term,
      data = NULL,
      where = NULL,
      unit = NULL,
      ties = "efron",
      strata = NULL,
      weights = NULL,
      max_iter = 100L,
      tol = 1e-9
    ) {
      so_infer_cox_ph_formula(
        sample,
        formula = formula,
        duration_col = duration_col,
        event_col = event_col,
        term = term,
        data = data,
        where = where,
        unit = unit,
        ties = ties,
        strata = strata,
        weights = weights,
        max_iter = max_iter,
        tol = tol
      )
    },
    cox_time_varying = function(
      sample,
      start,
      stop,
      event,
      x,
      subject_ids,
      target_col = 1L,
      ties = "efron",
      strata = NULL,
      weights = NULL,
      max_iter = 100L,
      tol = 1e-9
    ) {
      so_infer_cox_time_varying(
        sample,
        start = start,
        stop = stop,
        event = event,
        x = x,
        subject_ids = subject_ids,
        target_col = target_col,
        ties = ties,
        strata = strata,
        weights = weights,
        max_iter = max_iter,
        tol = tol
      )
    },
    posterior = function(idata, param) {
      so_infer_posterior(idata, param = param)
    },
    posterior_ci = function(posterior, kind = "equal_tailed", prob = 0.95) {
      so_infer_posterior_ci(posterior, kind = kind, prob = prob)
    },
    posterior_draws = function(posterior) {
      so_infer_posterior_draws(posterior)
    },
    posterior_summary = function(posterior) {
      so_infer_posterior_summary(posterior)
    },
    evidence = function(x, ..., format = c("list", "json")) {
      so_infer_evidence(x, ..., format = match.arg(format))
    },
    prepare_fe_ols = function(...) so_infer_prepare_fe_ols(...),
    prepared_fe_ols_estimate = function(...) so_infer_prepared_fe_ols_estimate(...),
    prepared_fe_ols_estimate_all = function(...) so_infer_prepared_fe_ols_estimate_all(...),
    bootstrap_ols_joint_xy = function(...) so_infer_bootstrap_ols_joint_xy(...),
    bootstrap_joint_from_replicates = function(...) so_infer_bootstrap_joint_from_replicates(...),
    bootstrap_joint_vcov = function(...) so_infer_bootstrap_joint_vcov(...),
    bootstrap_joint_std_errors = function(...) so_infer_bootstrap_joint_std_errors(...),
    bootstrap_joint_component = function(...) so_infer_bootstrap_joint_component(...),
    bootstrap_joint_contrast = function(...) so_infer_bootstrap_joint_contrast(...),
    ess_basic_matrix = function(...) so_infer_ess_basic_matrix(...),
    hac_mean_test = function(...) so_infer_hac_mean_test(...)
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
      missing = c("omit", "raise", "propagate"),
      ...
    ) {
      so_glm(
        formula, data, family = family, link = link, vcov = vcov,
        missing = match.arg(missing), ...
      )
    },
    glm_fit = function(x, y, family = "gaussian", link = NULL, vcov = "OLS", col_names = NULL, ...) {
      so_glm_fit(x, y, family = family, link = link, vcov = vcov, col_names = col_names, ...)
    },
    ridge = function(x, y, lambda = 1.0, fit_intercept = TRUE, col_names = NULL, ...) {
      so_ridge(x, y, lambda = lambda, fit_intercept = fit_intercept, col_names = col_names, ...)
    },
    lasso = function(x, y, lambda = 0.1, alpha = 1.0, fit_intercept = TRUE, col_names = NULL, ...) {
      so_lasso(
        x, y, lambda = lambda, alpha = alpha, fit_intercept = fit_intercept,
        col_names = col_names, ...
      )
    },
    wls = function(...) so_wls(...),
    gls = function(...) so_gls(...),
    glsar = function(...) so_glsar(...),
    restricted_ls = function(...) so_restricted_ls(...),
    rolling_ols = function(...) so_rolling_ols(...),
    recursive_ls = function(...) so_recursive_ls(...),
    compute_sandwich_vcov = function(...) so_compute_sandwich_vcov(...),
    compute_sandwich_vcov_from_scores = function(...) so_compute_sandwich_vcov_from_scores(...),
    compute_cr2_vcov = function(...) so_compute_cr2_vcov(...),
    wild_cluster_bootstrap = function(...) so_wild_cluster_bootstrap(...),
    breusch_pagan_test = function(...) so_breusch_pagan_test(...),
    white_test = function(...) so_white_test(...),
    durbin_watson = function(...) so_durbin_watson(...),
    breusch_godfrey_test = function(...) so_breusch_godfrey_test(...),
    ramsey_reset_test = function(...) so_ramsey_reset_test(...),
    chow_test = function(...) so_chow_test(...),
    goldfeld_quandt_test = function(...) so_goldfeld_quandt_test(...),
    likelihood_ratio_test = function(...) so_likelihood_ratio_test(...),
    delta_method = function(...) so_delta_method(...),
    ols_influence = function(...) so_ols_influence(...),
    anova_lm_nested = function(...) so_anova_lm_nested(...),
    gee = function(...) so_gee(...),
    beta_reg = function(...) so_beta_reg(...),
    logit = function(...) so_logit(...),
    probit = function(...) so_probit(...),
    mnlogit = function(...) so_mnlogit(...),
    ordered = function(...) so_ordered(...),
    negbin = function(...) so_negbin(...),
    zip = function(...) so_zip(...),
    zinb = function(...) so_zinb(...),
    hurdle = function(...) so_hurdle(...),
    tobit = function(...) so_tobit(...),
    heckman = function(...) so_heckman(...),
    rlm = function(...) so_rlm(...),
    mm = function(...) so_mm(...),
    theil_sen_1d = function(...) so_theil_sen_1d(...),
    quantreg = function(...) so_quantreg(...),
    quantreg_multi = function(...) so_quantreg_multi(...),
    lmm = function(...) so_lmm(...),
    glmm = function(...) so_glmm(...),
    ridge_cv = function(...) so_ridge_cv(...),
    solve_ridge_gram = function(...) so_solve_ridge_gram(...),
    solve_ridge_gram_path = function(...) so_solve_ridge_gram_path(...),
    elastic_net_cv = function(...) so_elastic_net_cv(...),
    penalized_logit = function(...) so_penalized_logit(...),
    debiased_lasso = function(...) so_debiased_lasso(...),
    lowess = function(...) so_lowess(...),
    kernel_reg = function(...) so_kernel_reg(...),
    smoothing_spline = function(...) so_smoothing_spline(...),
    gam = function(...) so_gam(...)
  )),

  panel = make_locked_env(list(
    feols = function(
      formula,
      data,
      vcov = "OLS",
      cluster = NULL,
      lags = NULL,
      drop_singletons = TRUE,
      missing = c("omit", "raise", "propagate"),
      ...
    ) {
      so_feols(
        formula, data, vcov = vcov, cluster = cluster, lags = lags,
        drop_singletons = drop_singletons, missing = match.arg(missing), ...
      )
    },
    feols_fit = function(
      y,
      x,
      fe_groups = NULL,
      vcov = "OLS",
      cluster = NULL,
      lags = NULL,
      drop_singletons = TRUE,
      col_names = NULL,
      ...
    ) {
      so_feols_fit(
        y, x, fe_groups, vcov = vcov, cluster = cluster, lags = lags,
        drop_singletons = drop_singletons, col_names = col_names, ...
      )
    },
    iv_2sls = function(...) so_iv_2sls(...),
    did_twfe = function(...) so_did_twfe(...),
    did_cs = function(...) so_did_cs(...),
    rd_sharp = function(...) so_rd_sharp(...),
    synth_control = function(...) so_synth_control(...),
    feols_multi = function(...) so_feols_multi(...),
    feols_prepare = function(...) so_feols_prepare(...),
    pooled_ols = function(...) so_pooled_ols(...),
    random_effects = function(...) so_random_effects(...),
    between = function(...) so_between(...),
    first_difference = function(...) so_first_difference(...),
    dynamic_panel_gmm = function(...) so_dynamic_panel_gmm(...),
    sur = function(...) so_sur(...),
    three_sls = function(...) so_three_sls(...),
    fama_macbeth = function(...) so_fama_macbeth(...),
    event_study = function(...) so_event_study(...),
    sun_abraham = function(...) so_sun_abraham(...),
    borusyak_imputation = function(...) so_borusyak_imputation(...),
    synthetic_did = function(...) so_synthetic_did(...),
    augmented_synth = function(...) so_augmented_synth(...),
    honest_did = function(...) so_honest_did(...),
    hausman_test = function(...) so_hausman_test(...),
    pesaran_cd_test = function(...) so_pesaran_cd_test(...),
    rdd_density_test = function(...) so_rdd_density_test(...),
    iv_c_statistic = function(...) so_iv_c_statistic(...),
    iv_endogeneity_c_statistic = function(...) so_iv_endogeneity_c_statistic(...)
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
        y, order = order, seasonal = seasonal, include_constant = include_constant,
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
      so_adf_test(x, trend = match.arg(trend), lag_rule = match.arg(lag_rule), max_lags = max_lags, lags = lags)
    },
    acf = function(x, nlags = NULL, adjusted = FALSE) so_acf(x, nlags = nlags, adjusted = adjusted),
    pacf = function(x, nlags = NULL) so_pacf(x, nlags = nlags)
  )),

  learners = make_locked_env(list(
    decision_tree_reg = function(...) so_decision_tree_reg(...),
    decision_tree_clf = function(...) so_decision_tree_clf(...),
    random_forest_reg = function(...) so_random_forest_reg(...),
    random_forest_clf = function(...) so_random_forest_clf(...),
    hist_gbdt_reg = function(...) so_hist_gbdt_reg(...),
    hist_gbdt_clf = function(...) so_hist_gbdt_clf(...),
    causal_forest = function(...) so_causal_forest(...),
    grf_regression_forest = function(...) so_grf_regression_forest(...),
    grf_quantile_forest = function(...) so_grf_quantile_forest(...),
    grf_iv_forest = function(...) so_grf_iv_forest(...),
    ridge_learner = function(...) so_ridge_learner(...),
    elastic_net_learner = function(...) so_elastic_net_learner(...),
    penalized_logit_learner = function(...) so_penalized_logit_learner(...),
    spline_gam_reg = function(...) so_spline_gam_reg(...),
    spline_gam_clf = function(...) so_spline_gam_clf(...)
  )),

  causal = make_locked_env(list(
    dml_plr = function(...) so_dml_plr(...),
    dml_irm = function(...) so_dml_irm(...),
    ipw = function(...) so_ipw(...),
    aipw = function(...) so_aipw(...),
    psm = function(...) so_psm(...),
    iv_2sls = function(...) so_iv_2sls(...),
    did_twfe = function(...) so_did_twfe(...),
    did_cs = function(...) so_did_cs(...),
    rd_sharp = function(...) so_rd_sharp(...),
    synth_control = function(...) so_synth_control(...),
    linear_dml = function(...) so_linear_dml(...),
    causal_graph = function(...) so_causal_graph(...)
  )),

  survival = make_locked_env(list(
    kaplan_meier = function(...) so_kaplan_meier(...),
    nelson_aalen = function(...) so_nelson_aalen(...),
    logrank_test = function(...) so_logrank_test(...),
    cox_ph = function(...) so_cox_ph(...),
    cox_ph_fit = function(...) so_cox_ph_fit(...),
    cox_zph = function(...) so_cox_zph(...),
    aft = function(...) so_aft(...),
    concordance_index = function(...) so_concordance_index(...),
    uno_c_index = function(...) so_uno_c_index(...),
    aalen_johansen = function(...) so_aalen_johansen(...),
    fine_gray = function(...) so_fine_gray(...),
    km_life_table = function(...) so_km_life_table(...),
    fleming_harrington = function(...) so_fleming_harrington(...),
    logrank_trend_test = function(...) so_logrank_trend_test(...),
    royston_parmar = function(...) so_royston_parmar(...),
    ipcw_brier_score = function(...) so_ipcw_brier_score(...),
    integrated_brier_score = function(...) so_integrated_brier_score(...),
    time_dependent_auc = function(...) so_time_dependent_auc(...)
  )),

  multivar = make_locked_env(list(
    pca = function(...) so_pca(...),
    fa = function(...) so_fa(...),
    cca = function(...) so_cca(...),
    gmm = function(...) so_gmm(...),
    lda = function(...) so_lda(...),
    qda = function(...) so_qda(...),
    manova = function(...) so_manova(...),
    hotelling_t2 = function(...) so_hotelling_t2(...),
    pls = function(...) so_pls(...),
    fast_ica = function(...) so_fast_ica(...),
    ledoit_wolf = function(...) so_ledoit_wolf(...),
    graphical_lasso = function(...) so_graphical_lasso(...),
    mardia_test = function(...) so_mardia_test(...),
    box_m = function(...) so_box_m(...),
    sem = function(...) so_sem(...)
  )),

  bayes = make_locked_env(list(
    model = function() so_bayes_model(),
    sample_nuts = function(...) so_sample_nuts(...),
    sample_hmc = function(...) so_sample_hmc(...),
    fit_advi = function(...) so_fit_advi(...),
    fit_laplace = function(...) so_fit_laplace(...),
    fit_pathfinder = function(...) so_fit_pathfinder(...),
    sample_smc = function(...) so_sample_smc(...),
    rhat = function(...) so_rhat(...),
    ess_bulk = function(...) so_ess_bulk(...),
    ess_tail = function(...) so_ess_tail(...),
    psis_loo = function(...) so_psis_loo(...),
    waic = function(...) so_waic(...),
    summary = function(...) so_bayes_summary(...),
    draws = function(...) so_bayes_draws(...),
    posterior_estimate = function(idata, param) so_infer_posterior(idata, param = param),
    lm = function(...) so_bayes_lm(...),
    logit = function(...) so_bayes_logit(...),
    sample_slice = function(...) so_sample_slice(...),
    sample_metropolis = function(...) so_sample_metropolis(...),
    fit_hierarchical_normal = function(...) so_fit_hierarchical_normal(...),
    hierarchical_normal_model = function(...) so_hierarchical_normal_model(...),
    compare_models = function(...) so_compare_models(...),
    bayes_factor = function(...) so_bayes_factor(...),
    savage_dickey_bf = function(...) so_savage_dickey_bf(...),
    bfmi_per_chain = function(...) so_bfmi_per_chain(...),
    mcse_mean = function(...) so_mcse_mean(...),
    mcse_sd = function(...) so_mcse_sd(...),
    hdi = function(...) so_hdi(...),
    eti = function(...) so_eti(...),
    psis_smooth_log_weights = function(...) so_psis_smooth_log_weights(...)
  ))
))
