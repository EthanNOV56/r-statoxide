# Layer 2 API: Locked `so` environment mirroring ALL 18 StatOxide domains
# (`special`, `dist`, `linalg`, `formula`, `optim`, `infer`, `post`, `stats`,
# `reg`, `panel`, `tsa`, `learners`, `causal`, `survival`, `multivar`, `bayes`,
# `survey`, `spatial`).

make_locked_env <- function(entries) {
  env <- list2env(entries, parent = emptyenv())
  lockEnvironment(env, bindings = TRUE)
  env
}

#' Structured StatOxide Module Namespace (`so$<module>$<fn>()`)
#'
#' A locked environment providing structured access to all 18 StatOxide kernel
#' and modeling domains with 1:1 naming parity across Rust (`statoxide`),
#' Python (`so-py`), and R (`statoxide`):
#'
#' - **Kernel:** `so$special`, `so$dist`, `so$linalg`, `so$formula`, `so$optim`, `so$infer`, `so$post`
#' - **Domains:** `so$stats`, `so$reg`, `so$panel`, `so$tsa`, `so$learners`,
#'   `so$causal`, `so$survival`, `so$multivar`, `so$bayes`, `so$survey`, `so$spatial`
#' - **Core helpers:** `so$version()`, `so$info()`, `so$etable()`, `so$ingest_table_summary()`
#'
#' @format A locked R environment.
#' @export
so <- make_locked_env(list(
  version = function() so_version(),
  info = function() so_info(),
  etable = function(...) so_etable(...),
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
    norm_ppf = function(...) so_norm_ppf(...),
    log_ndtr = function(x) rs_special_log_ndtr(ensure_real_vec(x, "x")),
    expit = function(x) rs_special_expit(ensure_real_vec(x, "x")),
    logit = function(p) rs_special_logit(ensure_real_vec(p, "p")),
    lgamma_sign = function(...) so_lgamma_sign(...),
    ln_factorial = function(...) so_ln_factorial(...),
    ln_binomial = function(...) so_ln_binomial(...),
    polygamma = function(...) so_polygamma(...),
    gammaincc = function(...) so_gammaincc(...),
    gammaincinv = function(...) so_gammaincinv(...),
    gammainccinv = function(...) so_gammainccinv(...),
    betaincc = function(...) so_betaincc(...),
    betaincinv = function(...) so_betaincinv(...),
    betainccinv = function(...) so_betainccinv(...),
    erfcx = function(...) so_erfcx(...),
    erfcinv = function(...) so_erfcinv(...),
    norm_pdf = function(...) so_norm_pdf(...),
    norm_sf = function(...) so_norm_sf(...),
    norm_isf = function(...) so_norm_isf(...),
    log_norm_sf = function(...) so_log_norm_sf(...),
    ndtri_exp = function(...) so_ndtri_exp(...),
    owens_t = function(...) so_owens_t(...),
    bessel_j0 = function(...) so_bessel_j0(...),
    bessel_j1 = function(...) so_bessel_j1(...),
    bessel_jn = function(...) so_bessel_jn(...),
    bessel_y0 = function(...) so_bessel_y0(...),
    bessel_y1 = function(...) so_bessel_y1(...),
    bessel_yn = function(...) so_bessel_yn(...),
    bessel_i0 = function(...) so_bessel_i0(...),
    bessel_i0e = function(...) so_bessel_i0e(...),
    bessel_i1 = function(...) so_bessel_i1(...),
    bessel_i1e = function(...) so_bessel_i1e(...),
    bessel_iv = function(...) so_bessel_iv(...),
    bessel_ive = function(...) so_bessel_ive(...),
    bessel_k0 = function(...) so_bessel_k0(...),
    bessel_k0e = function(...) so_bessel_k0e(...),
    bessel_k1 = function(...) so_bessel_k1(...),
    bessel_k1e = function(...) so_bessel_k1e(...),
    bessel_kv = function(...) so_bessel_kv(...),
    bessel_kve = function(...) so_bessel_kve(...),
    lambert_w0 = function(...) so_lambert_w0(...),
    lambert_wm1 = function(...) so_lambert_wm1(...),
    wright_omega = function(...) so_wright_omega(...),
    exp1 = function(...) so_exp1(...),
    expi = function(...) so_expi(...),
    zeta = function(...) so_zeta(...),
    hurwitz_zeta = function(...) so_hurwitz_zeta(...),
    spence = function(...) so_spence(...),
    nchisq_cdf = function(...) so_nchisq_cdf(...),
    nchisq_sf = function(...) so_nchisq_sf(...),
    nct_cdf = function(...) so_nct_cdf(...),
    student_t_cdf = function(...) so_student_t_cdf(...),
    ncf_cdf = function(...) so_ncf_cdf(...),
    ncf_sf = function(...) so_ncf_sf(...),
    ncf_log_pdf = function(...) so_ncf_log_pdf(...),
    hyp1f1 = function(...) so_hyp1f1(...),
    hyp2f1 = function(...) so_hyp2f1(...),
    softplus = function(...) so_softplus(...),
    log1mexp = function(...) so_log1mexp(...),
    logaddexp = function(...) so_logaddexp(...),
    logsubexp = function(...) so_logsubexp(...),
    logsumexp = function(...) so_logsumexp(...),
    xlogy = function(...) so_xlogy(...),
    xlog1py = function(...) so_xlog1py(...),
    boxcox = function(...) so_boxcox(...),
    boxcox1p = function(...) so_boxcox1p(...),
    gauss_legendre_nodes_weights = function(...) so_gauss_legendre_nodes_weights(...),
    gauss_hermite_nodes_weights = function(...) so_gauss_hermite_nodes_weights(...),
    quad_adaptive = function(...) so_quad_adaptive(...),
    fft = function(...) so_fft(...),
    ifft = function(...) so_ifft(...),
    rfft = function(...) so_rfft(...),
    autocovariance_fft = function(...) so_autocovariance_fft(...)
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
    },
    eval_continuous = function(...) so_eval_continuous(...),
    sample_continuous = function(...) so_sample_continuous(...),
    eval_discrete = function(...) so_eval_discrete(...),
    sample_discrete = function(...) so_sample_discrete(...),
    eval_multivariate = function(...) so_eval_multivariate(...),
    sample_multivariate = function(...) so_sample_multivariate(...),
    bijector_forward = function(...) so_bijector_forward(...),
    bijector_inverse = function(...) so_bijector_inverse(...),
    lkj_log_normalizer = function(...) so_lkj_log_normalizer(...),
    eval_truncated = function(...) so_eval_truncated(...),
    sample_truncated = function(...) so_sample_truncated(...),
    eval_censored = function(...) so_eval_censored(...),
    sample_censored = function(...) so_sample_censored(...),
    eval_mixture = function(...) so_eval_mixture(...),
    sample_mixture = function(...) so_sample_mixture(...)
  )),

  linalg = make_locked_env(list(
    col_piv_qr_ls = function(x, y) {
      rs_linalg_col_piv_qr_ls(ensure_real_matrix(x, "x"), ensure_real_vec(y, "y"))
    },
    svd = function(x) rs_linalg_svd(ensure_real_matrix(x, "x")),
    cholesky_solve = function(a, b) {
      rs_linalg_cholesky_solve(ensure_real_matrix(a, "a"), ensure_real_vec(b, "b"))
    },
    lu_solve = function(...) so_lu_solve(...),
    lu_inverse = function(...) so_lu_inverse(...),
    lu_det = function(...) so_lu_det(...),
    cholesky_logdet = function(...) so_cholesky_logdet(...),
    cholesky_inverse = function(...) so_cholesky_inverse(...),
    cholesky_with_jitter = function(...) so_cholesky_with_jitter(...),
    equilibrated_cholesky_solve = function(...) so_equilibrated_cholesky_solve(...),
    equilibrated_lu_solve = function(...) so_equilibrated_lu_solve(...),
    factor_equilibrated_qr_mat = function(...) so_factor_equilibrated_qr_mat(...),
    svd_pinv = function(...) so_svd_pinv(...),
    svd_solve_ls = function(...) so_svd_solve_ls(...),
    svd_cond = function(...) so_svd_cond(...),
    svd_rank = function(...) so_svd_rank(...),
    sym_eig = function(...) so_sym_eig(...),
    sym_eig_participation_ratio = function(...) so_sym_eig_participation_ratio(...),
    shrink_off_diagonal = function(...) so_shrink_off_diagonal(...),
    sym_eig_sqrt_psd = function(...) so_sym_eig_sqrt_psd(...),
    inv_sqrt_psd = function(...) so_inv_sqrt_psd(...),
    nearest_psd = function(...) so_nearest_psd(...),
    psd_pinv = function(...) so_psd_pinv(...),
    gen_sym_eig = function(...) so_gen_sym_eig(...),
    generalized_eigenvalues = function(...) so_generalized_eigenvalues(...),
    real_eigenvalues = function(...) so_real_eigenvalues(...),
    symmetric_inverse_or_pinv = function(...) so_symmetric_inverse_or_pinv(...),
    gram_xtx = function(...) so_gram_xtx(...),
    gram_xtwx = function(...) so_gram_xtwx(...),
    low_rank_plus_diag_matvec = function(...) so_low_rank_plus_diag_matvec(...),
    low_rank_plus_diag_quad_form = function(...) so_low_rank_plus_diag_quad_form(...),
    kronecker = function(...) so_kronecker(...),
    khatri_rao = function(...) so_khatri_rao(...),
    woodbury_update = function(...) so_woodbury_update(...),
    solve_discrete_lyapunov = function(...) so_solve_discrete_lyapunov(...),
    solve_discrete_sylvester = function(...) so_solve_discrete_sylvester(...),
    solve_symmetric_toeplitz = function(...) so_solve_symmetric_toeplitz(...),
    solve_banded_spd = function(...) so_solve_banded_spd(...),
    banded_spd_trace_ainv_b = function(...) so_banded_spd_trace_ainv_b(...),
    sparse_csc_spmv = function(...) so_sparse_csc_spmv(...),
    sparse_csc_solve_spd_cg = function(...) so_sparse_csc_solve_spd_cg(...),
    sparse_csc_solve_spd_cholesky = function(...) so_sparse_csc_solve_spd_cholesky(...),
    sparse_spd_trace_ainv_b = function(...) so_sparse_spd_trace_ainv_b(...),
    hdfe_demean = function(...) so_hdfe_demean(...)
  )),

  formula = make_locked_env(list(
    materialize = function(formula, data, missing = c("omit", "raise", "propagate")) {
      so_materialize_formula(formula, data, missing = match.arg(missing))
    },
    parse_multi = function(...) so_parse_multi(...),
    bspline_basis = function(...) so_bspline_basis(...),
    fit_bspline_basis = function(...) so_fit_bspline_basis(...),
    eval_bspline_basis = function(...) so_eval_bspline_basis(...),
    natural_spline_basis = function(...) so_natural_spline_basis(...),
    fit_natural_spline_basis = function(...) so_fit_natural_spline_basis(...),
    eval_natural_spline_basis = function(...) so_eval_natural_spline_basis(...),
    eval_natural_spline_second_deriv = function(...) so_eval_natural_spline_second_deriv(...),
    poly_basis = function(...) so_poly_basis(...),
    fit_poly_basis = function(...) so_fit_poly_basis(...),
    eval_poly_basis = function(...) so_eval_poly_basis(...),
    contrast_matrix = function(...) so_contrast_matrix(...)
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
    },
    golden_section_min = function(...) so_golden_section_min(...),
    powell = function(...) so_powell(...),
    bfgs = function(...) so_bfgs(...),
    lbfgs = function(...) so_lbfgs(...),
    trust_region_ncg = function(...) so_trust_region_ncg(...),
    levenberg_marquardt = function(...) so_levenberg_marquardt(...),
    fista = function(...) so_fista(...),
    project_box_simplex = function(...) so_project_box_simplex(...),
    compute_lambda_max = function(...) so_compute_lambda_max(...),
    elastic_net_path = function(...) so_elastic_net_path(...),
    elastic_net_gram_cd = function(...) so_elastic_net_gram_cd(...),
    elastic_net_gram_path = function(...) so_elastic_net_gram_path(...),
    nn_gram_ridge_active_set = function(...) so_nn_gram_ridge_active_set(...),
    solve_woodbury_admm_qp = function(...) so_solve_woodbury_admm_qp(...),
    solve_log_barrier_qp = function(...) so_solve_log_barrier_qp(...)
  )),

  infer = make_locked_env(list(
    sample = function(data, unit = NULL, cluster = NULL, second_cluster = NULL, time = NULL) {
      so_infer_sample(
        data,
        unit = unit,
        cluster = cluster,
        second_cluster = second_cluster,
        time = time
      )
    },
    sample_from_ids = function(
      unit_ids,
      cluster_ids = NULL,
      second_cluster_ids = NULL,
      time_ids = NULL
    ) {
      so_infer_sample_from_ids(
        unit_ids,
        cluster_ids = cluster_ids,
        second_cluster_ids = second_cluster_ids,
        time_ids = time_ids
      )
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
      auto = NULL,
      psd_policy = "clip_zero"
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
        auto = auto,
        psd_policy = psd_policy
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
      auto = NULL,
      psd_policy = "clip_zero"
    ) {
      so_infer_stage_infer_coefs(
        stage,
        vcov = vcov,
        alpha = alpha,
        null = null,
        kernel = kernel,
        lags = lags,
        bandwidth = bandwidth,
        auto = auto,
        psd_policy = psd_policy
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
      auto = NULL,
      psd_policy = "clip_zero"
    ) {
      so_infer_infer(
        estimate,
        vcov = vcov,
        alpha = alpha,
        null = null,
        kernel = kernel,
        lags = lags,
        bandwidth = bandwidth,
        auto = auto,
        psd_policy = psd_policy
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
      auto = NULL,
      psd_policy = "clip_zero"
    ) {
      so_infer_explain(
        estimate,
        vcov = vcov,
        alpha = alpha,
        null = null,
        kernel = kernel,
        lags = lags,
        bandwidth = bandwidth,
        auto = auto,
        psd_policy = psd_policy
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
    cox_ph = function(...) so_infer_cox_ph(...),
    cox_ph_formula = function(...) so_infer_cox_ph_formula(...),
    cox_time_varying = function(...) so_infer_cox_time_varying(...),
    weighted_mean_estimate = function(...) so_weighted_mean_estimate(...),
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
    hac_mean_test = function(...) so_infer_hac_mean_test(...),
    estimate_vec = function(...) so_infer_estimate_vec(...),
    vcov = function(...) so_infer_vcov(...),
    wald_test = function(...) so_infer_wald_test(...),
    simultaneous_ci = function(...) so_infer_simultaneous_ci(...),
    linear_contrast = function(...) so_infer_linear_contrast(...),
    linear_contrasts = function(...) so_infer_linear_contrasts(...),
    pointwise = function(...) so_infer_pointwise(...),
    compare = function(...) so_infer_compare(...),
    pool_rubin = function(...) so_pool_rubin(...),
    pool_rubin_scalar = function(...) so_pool_rubin_scalar(...),
    pool_rubin_estimates = function(...) so_pool_rubin_estimates(...),
    pool_rubin_multivar = function(...) so_pool_rubin_multivar(...),
    pool_rubin_estimate_vecs = function(...) so_pool_rubin_estimate_vecs(...),
    pool_rubin_d1 = function(...) so_pool_rubin_d1(...),
    pool_rubin_d1_contrast = function(...) so_pool_rubin_d1_contrast(...),
    pool_rubin_d2 = function(...) so_pool_rubin_d2(...),
    pool_rubin_d2_estimate_vecs = function(...) so_pool_rubin_d2_estimate_vecs(...)
  )),

  post = make_locked_env(list(
    predictions = function(...) so_predictions(...),
    avg_predictions = function(...) so_avg_predictions(...),
    comparisons = function(...) so_comparisons(...),
    avg_comparisons = function(...) so_avg_comparisons(...),
    slopes = function(...) so_slopes(...),
    avg_slopes = function(...) so_avg_slopes(...),
    hypotheses = function(...) so_hypotheses(...),
    datagrid = function(...) so_datagrid(...)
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
    describe = function(x) so_describe(x),
    mean = function(...) so_mean(...),
    weighted_mean = function(...) so_weighted_mean(...),
    variance = function(...) so_variance(...),
    std_dev = function(...) so_std_dev(...),
    weighted_variance = function(...) so_weighted_variance(...),
    weighted_stats = function(...) so_weighted_stats(...),
    skewness = function(...) so_skewness(...),
    kurtosis = function(...) so_kurtosis(...),
    quantile = function(...) so_quantile(...),
    quantile_sorted = function(...) so_quantile_sorted(...),
    quantiles = function(...) so_quantiles(...),
    median = function(...) so_median(...),
    iqr = function(...) so_iqr(...),
    mad = function(...) so_mad(...),
    mean_abs_dev = function(...) so_mean_abs_dev(...),
    trimmed_mean = function(...) so_trimmed_mean(...),
    winsorize = function(...) so_winsorize(...),
    winsorize_bounds = function(...) so_winsorize_bounds(...),
    zscore = function(...) so_zscore(...),
    weighted_zscore = function(...) so_weighted_zscore(...),
    huber_location = function(...) so_huber_location(...),
    sn_scale = function(...) so_sn_scale(...),
    qn_scale = function(...) so_qn_scale(...),
    rank_data = function(...) so_rank_data(...),
    rank_gauss = function(...) so_rank_gauss(...),
    ecdf = function(...) so_ecdf(...),
    covariance = function(...) so_covariance(...),
    cov_matrix = function(...) so_cov_matrix(...),
    corr_matrix = function(...) so_corr_matrix(...),
    spearman_corr_matrix = function(...) so_spearman_corr_matrix(...),
    spearman_corr_from_ranks = function(...) so_spearman_corr_from_ranks(...),
    pearson_corr_nan = function(...) so_pearson_corr_nan(...),
    spearman_corr_nan = function(...) so_spearman_corr_nan(...),
    kendall_tau = function(...) so_kendall_tau(...),
    distance_correlation = function(...) so_distance_correlation(...),
    distance_correlation_u = function(...) so_distance_correlation_u(...),
    hsic = function(...) so_hsic(...),
    partial_correlation = function(...) so_partial_correlation(...),
    ols_1d = function(...) so_ols_1d(...),
    wls_1d = function(...) so_wls_1d(...),
    z_test_1samp = function(...) so_z_test_1samp(...),
    z_test_2samp = function(...) so_z_test_2samp(...),
    f_test_var = function(...) so_f_test_var(...),
    levene_test = function(...) so_levene_test(...),
    bartlett_test = function(...) so_bartlett_test(...),
    fligner_killeen_test = function(...) so_fligner_killeen_test(...),
    jarque_bera = function(...) so_jarque_bera(...),
    dagostino_pearson = function(...) so_dagostino_pearson(...),
    anderson_darling_normal = function(...) so_anderson_darling_normal(...),
    ks_1samp = function(...) so_ks_1samp(...),
    cramer_von_mises_1samp = function(...) so_cramer_von_mises_1samp(...),
    cramer_von_mises_2samp = function(...) so_cramer_von_mises_2samp(...),
    anova_oneway = function(...) so_anova_oneway(...),
    welch_anova = function(...) so_welch_anova(...),
    studentized_range_sf = function(...) so_studentized_range_sf(...),
    tukey_hsd = function(...) so_tukey_hsd(...),
    games_howell = function(...) so_games_howell(...),
    mann_whitney_u = function(...) so_mann_whitney_u(...),
    wilcoxon_signed_rank = function(...) so_wilcoxon_signed_rank(...),
    kruskal_wallis = function(...) so_kruskal_wallis(...),
    friedman_test = function(...) so_friedman_test(...),
    brunner_munzel = function(...) so_brunner_munzel(...),
    mood_median_test = function(...) so_mood_median_test(...),
    sign_test = function(...) so_sign_test(...),
    runs_test = function(...) so_runs_test(...),
    chi2_gof = function(...) so_chi2_gof(...),
    chi2_contingency = function(...) so_chi2_contingency(...),
    fisher_exact_2x2 = function(...) so_fisher_exact_2x2(...),
    mcnemar_test = function(...) so_mcnemar_test(...),
    cochran_q = function(...) so_cochran_q(...),
    binomial_test = function(...) so_binomial_test(...),
    ansari_bradley_test = function(...) so_ansari_bradley_test(...),
    mood_scale_test = function(...) so_mood_scale_test(...),
    epps_singleton_2samp = function(...) so_epps_singleton_2samp(...),
    bws_test = function(...) so_bws_test(...),
    anderson_ksamp = function(...) so_anderson_ksamp(...),
    anderson_darling_test = function(...) so_anderson_darling_test(...),
    lilliefors_test = function(...) so_lilliefors_test(...),
    dunnett_test = function(...) so_dunnett_test(...),
    somers_d = function(...) so_somers_d(...),
    chatterjee_xi = function(...) so_chatterjee_xi(...),
    odds_ratio_2x2 = function(...) so_odds_ratio_2x2(...),
    relative_risk_2x2 = function(...) so_relative_risk_2x2(...),
    proportion_confint = function(...) so_proportion_confint(...),
    proportions_ztest = function(...) so_proportions_ztest(...),
    tost_ind = function(...) so_tost_ind(...),
    cohens_kappa = function(...) so_cohens_kappa(...),
    fleiss_kappa = function(...) so_fleiss_kappa(...),
    meta_analysis = function(...) so_meta_analysis(...),
    adjust_pvalues = function(...) so_adjust_pvalues(...),
    adjust_pvalues_dd = function(...) so_adjust_pvalues_dd(...),
    romano_wolf_stepdown = function(...) so_romano_wolf_stepdown(...),
    shannon_entropy = function(...) so_shannon_entropy(...),
    differential_entropy = function(...) so_differential_entropy(...),
    boxcox_llf = function(...) so_boxcox_llf(...),
    boxcox_transform = function(...) so_boxcox_transform(...),
    yeojohnson_llf = function(...) so_yeojohnson_llf(...),
    yeojohnson_transform = function(...) so_yeojohnson_transform(...),
    bootstrap_ci = function(...) so_bootstrap_ci(...),
    jackknife = function(...) so_jackknife(...),
    permutation_test = function(...) so_permutation_test(...),
    statistical_power = function(...) so_statistical_power(...),
    power_two_sample_mean = function(...) so_power_two_sample_mean(...),
    sample_size_two_sample_mean = function(...) so_sample_size_two_sample_mean(...),
    power_two_proportions = function(...) so_power_two_proportions(...),
    sample_size_two_proportions = function(...) so_sample_size_two_proportions(...),
    sample_size_log_rank = function(...) so_sample_size_log_rank(...),
    cuped_ab_test = function(...) so_cuped_ab_test(...),
    cupac_lin_ab_test = function(...) so_cupac_lin_ab_test(...),
    ratio_metric_ab_test = function(...) so_ratio_metric_ab_test(...),
    msprt_normal = function(...) so_msprt_normal(...),
    msprt_stream = function(...) so_msprt_stream(...),
    group_sequential_bounds = function(...) so_group_sequential_bounds(...),
    split_conformal_regression = function(...) so_split_conformal_regression(...),
    cqr_intervals = function(...) so_cqr_intervals(...),
    jackknife_plus_intervals = function(...) so_jackknife_plus_intervals(...),
    adaptive_prediction_sets = function(...) so_adaptive_prediction_sets(...),
    kde1d = function(...) so_kde1d(...),
    kdend = function(...) so_kdend(...),
    r2_oos = function(...) so_r2_oos(...),
    cv_plus_intervals = function(...) so_cv_plus_intervals(...),
    jackknife_plus_after_bootstrap = function(...) so_jackknife_plus_after_bootstrap(...),
    raps_prediction_sets = function(...) so_raps_prediction_sets(...),
    mondrian_conformal_regression = function(...) so_mondrian_conformal_regression(...),
    mondrian_aps = function(...) so_mondrian_aps(...),
    weighted_conformal_regression = function(...) so_weighted_conformal_regression(...),
    enbpi_intervals = function(...) so_enbpi_intervals(...),
    aci_conformal = function(...) so_aci_conformal(...),
    ag_aci_conformal = function(...) so_ag_aci_conformal(...),
    conformal_predictive_system = function(...) so_conformal_predictive_system(...),
    rcps_threshold = function(...) so_rcps_threshold(...),
    sobol_sequence = function(...) so_sobol_sequence(...),
    halton_sequence = function(...) so_halton_sequence(...),
    latin_hypercube = function(...) so_latin_hypercube(...),
    qmc_scale = function(...) so_qmc_scale(...),
    centered_discrepancy = function(...) so_centered_discrepancy(...),
    qmc_integrate = function(...) so_qmc_integrate(...),
    sobol_sensitivity_indices = function(...) so_sobol_sensitivity_indices(...),
    mice_impute = function(...) so_mice_impute(...),
    online_mean_var = function(...) so_online_mean_var(...),
    online_cov = function(...) so_online_cov(...),
    p2_quantile = function(...) so_p2_quantile(...),
    online_qr = function(...) so_online_qr(...),
    online_ols = function(...) so_online_ols(...),
    barnard_exact_2x2 = function(...) so_barnard_exact_2x2(...),
    boschloo_exact_2x2 = function(...) so_boschloo_exact_2x2(...),
    jonckheere_terpstra_test = function(...) so_jonckheere_terpstra_test(...),
    page_trend_test = function(...) so_page_trend_test(...),
    tost_1samp = function(...) so_tost_1samp(...),
    tost_paired = function(...) so_tost_paired(...),
    tost_two_proportions = function(...) so_tost_two_proportions(...),
    tost_correlation = function(...) so_tost_correlation(...),
    power_one_sample_mean = function(...) so_power_one_sample_mean(...),
    power_paired_mean = function(...) so_power_paired_mean(...),
    power_anova_oneway = function(...) so_power_anova_oneway(...),
    power_chi2_gof = function(...) so_power_chi2_gof(...),
    power_correlation = function(...) so_power_correlation(...),
    sample_size_one_sample_mean = function(...) so_sample_size_one_sample_mean(...),
    sample_size_paired_mean = function(...) so_sample_size_paired_mean(...),
    sample_size_anova_oneway = function(...) so_sample_size_anova_oneway(...),
    sample_size_chi2_gof = function(...) so_sample_size_chi2_gof(...),
    sample_size_correlation = function(...) so_sample_size_correlation(...),
    icc = function(...) so_icc(...),
    cronbach_alpha = function(...) so_cronbach_alpha(...),
    krippendorff_alpha = function(...) so_krippendorff_alpha(...),
    rm_anova = function(...) so_rm_anova(...),
    oaxaca_blinder = function(...) so_oaxaca_blinder(...),
    circular_mean = function(...) so_circular_mean(...),
    circular_resultant_length = function(...) so_circular_resultant_length(...),
    rayleigh_test = function(...) so_rayleigh_test(...),
    watson_williams_test = function(...) so_watson_williams_test(...),
    roc_curve = function(...) so_roc_curve(...),
    delong_roc_ci = function(...) so_delong_roc_ci(...),
    delong_covariance_matrix = function(...) so_delong_covariance_matrix(...),
    delong_test_paired = function(...) so_delong_test_paired(...),
    delong_test_unpaired = function(...) so_delong_test_unpaired(...),
    delong_roc_test = function(...) so_delong_roc_test(...),
    partial_auc = function(...) so_partial_auc(...),
    prc_curve = function(...) so_prc_curve(...),
    prc_auc = function(...) so_prc_auc(...),
    optimal_roc_cutoff = function(...) so_optimal_roc_cutoff(...),
    nri_idi = function(...) so_nri_idi(...),
    meta_analysis_hksj = function(...) so_meta_analysis_hksj(...),
    meta_regression = function(...) so_meta_regression(...),
    egger_test = function(...) so_egger_test(...),
    begg_mazumdar_test = function(...) so_begg_mazumdar_test(...),
    trim_and_fill = function(...) so_trim_and_fill(...),
    nma = function(...) so_nma(...),
    full_factorial = function(...) so_full_factorial(...),
    full_factorial_2level = function(...) so_full_factorial_2level(...),
    fractional_factorial = function(...) so_fractional_factorial(...),
    plackett_burman = function(...) so_plackett_burman(...),
    central_composite = function(...) so_central_composite(...),
    box_behnken = function(...) so_box_behnken(...),
    expand_design_model = function(...) so_expand_design_model(...),
    optimal_design = function(...) so_optimal_design(...),
    spc_constants = function(...) so_spc_constants(...),
    evaluate_spc_rules = function(...) so_evaluate_spc_rules(...),
    xbar_r_chart = function(...) so_xbar_r_chart(...),
    xbar_s_chart = function(...) so_xbar_s_chart(...),
    i_mr_chart = function(...) so_i_mr_chart(...),
    p_chart = function(...) so_p_chart(...),
    np_chart = function(...) so_np_chart(...),
    c_chart = function(...) so_c_chart(...),
    u_chart = function(...) so_u_chart(...),
    ewma_chart = function(...) so_ewma_chart(...),
    cusum_chart = function(...) so_cusum_chart(...),
    hotelling_t2_chart = function(...) so_hotelling_t2_chart(...),
    mewma_chart = function(...) so_mewma_chart(...),
    process_capability = function(...) so_process_capability(...),
    gage_rr_anova = function(...) so_gage_rr_anova(...),
    energy_distance_1d = function(...) so_energy_distance_1d(...),
    energy_distance_test = function(...) so_energy_distance_test(...),
    mmd_u2 = function(...) so_mmd_u2(...),
    mmd_test = function(...) so_mmd_test(...),
    wasserstein_1d = function(...) so_wasserstein_1d(...),
    sinkhorn_ot = function(...) so_sinkhorn_ot(...),
    sinkhorn_divergence = function(...) so_sinkhorn_divergence(...)
  )),

  reg = make_locked_env(list(
    ols = function(
      formula,
      data,
      vcov = "OLS",
      cluster = NULL,
      lags = NULL,
      missing = c("omit", "raise", "propagate"),
      small_sample_correction = NULL,
      ...
    ) {
      so_ols(
        formula,
        data,
        vcov = vcov,
        cluster = cluster,
        lags = lags,
        missing = match.arg(missing),
        small_sample_correction = small_sample_correction,
        ...
      )
    },
    ols_fit = function(
      x,
      y,
      vcov = "OLS",
      cluster = NULL,
      lags = NULL,
      col_names = NULL,
      small_sample_correction = NULL,
      ...
    ) {
      so_ols_fit(
        x,
        y,
        vcov = vcov,
        cluster = cluster,
        lags = lags,
        col_names = col_names,
        small_sample_correction = small_sample_correction,
        ...
      )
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
    gam = function(...) so_gam(...),
    nls = function(...) so_nls(...),
    nls_profile_ci = function(...) so_nls_profile_ci(...),
    nlme = function(...) so_nlme(...),
    gamlss = function(...) so_gamlss(...),
    gamlss_rq_residuals = function(...) so_gamlss_rq_residuals(...),
    gamlss_gaic = function(...) so_gamlss_gaic(...),
    nested_logit = function(...) so_nested_logit(...),
    mixed_logit = function(...) so_mixed_logit(...),
    mixed_logit_wtp = function(...) so_mixed_logit_wtp(...),
    bam = function(...) so_bam(...),
    bam_predict_terms = function(...) so_bam_predict_terms(...),
    flsa_1d = function(...) so_flsa_1d(...),
    group_lasso = function(...) so_group_lasso(...),
    sparse_group_lasso = function(...) so_sparse_group_lasso(...),
    fused_lasso = function(...) so_fused_lasso(...),
    scad = function(...) so_scad(...),
    mcp = function(...) so_mcp(...),
    knockoff_threshold = function(...) so_knockoff_threshold(...),
    solve_knockoff_s = function(...) so_solve_knockoff_s(...),
    fixed_x_knockoffs = function(...) so_fixed_x_knockoffs(...),
    model_x_knockoffs = function(...) so_model_x_knockoffs(...),
    selective_inference_lasso = function(...) so_selective_inference_lasso(...),
    selective_inference_polyhedral = function(...) so_selective_inference_polyhedral(...),
    quadrature_weights = function(...) so_quadrature_weights(...),
    modified_band_depth = function(...) so_modified_band_depth(...),
    fraiman_muniz_depth = function(...) so_fraiman_muniz_depth(...),
    register_landmark = function(...) so_register_landmark(...),
    register_srvf = function(...) so_register_srvf(...),
    fpca = function(...) so_fpca(...),
    fpca_pace = function(...) so_fpca_pace(...),
    sofr = function(...) so_sofr(...),
    fosr = function(...) so_fosr(...)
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
    iv = function(...) so_iv(...),
    iv_2sls = function(...) so_iv_2sls(...),
    did_twfe = function(...) so_did_twfe(...),
    did_cs = function(...) so_did_cs(...),
    rd_sharp = function(...) so_rd_sharp(...),
    synth_control = function(...) so_synth_control(...),
    feols_multi = function(...) so_feols_multi(...),
    feols_prepare = function(...) so_feols_prepare(...),
    feglm = function(...) so_feglm(...),
    feglm_fit = function(...) so_feglm_fit(...),
    fepois = function(...) so_fepois(...),
    fepois_fit = function(...) so_fepois_fit(...),
    fenegbin = function(...) so_fenegbin(...),
    fenegbin_fit = function(...) so_fenegbin_fit(...),
    feglm_multi = function(...) so_feglm_multi(...),
    fepois_multi = function(...) so_fepois_multi(...),
    fenegbin_multi = function(...) so_fenegbin_multi(...),
    ritest_feols = function(...) so_ritest_feols(...),
    ritest_ols = function(...) so_ritest_ols(...),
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
    iv_endogeneity_c_statistic = function(...) so_iv_endogeneity_c_statistic(...),
    nonlinear_gmm = function(...) so_nonlinear_gmm(...),
    nonlinear_gmm_c_test = function(...) so_nonlinear_gmm_c_test(...),
    el_estimating_eq = function(...) so_el_estimating_eq(...),
    el_mean = function(...) so_el_mean(...),
    el_mean_1d = function(...) so_el_mean_1d(...),
    el_mean_ci = function(...) so_el_mean_ci(...)
  )),

  tsa = make_locked_env(list(
    arima = function(
      y,
      order = c(1L, 0L, 0L),
      seasonal = c(0L, 0L, 0L, 0L),
      include_constant = NULL,
      enforce_stationarity = TRUE,
      ...
    ) {
      so_arima(
        y, order = order, seasonal = seasonal, include_constant = include_constant,
        enforce_stationarity = enforce_stationarity, ...
      )
    },
    forecast = function(object, h = 1L, level = 0.95, ...) {
      so_forecast(object, h = h, level = level, ...)
    },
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
    pacf = function(x, nlags = NULL) so_pacf(x, nlags = nlags),
    auto_arima = function(...) so_auto_arima(...),
    is_ar_stationary = function(...) so_is_ar_stationary(...),
    hannan_rissanen_arma = function(...) so_hannan_rissanen_arma(...),
    ets = function(...) so_ets(...),
    theta = function(...) so_theta(...),
    ccf = function(...) so_ccf(...),
    ljung_box_test = function(...) so_ljung_box_test(...),
    box_pierce_test = function(...) so_box_pierce_test(...),
    arch_lm_test = function(...) so_arch_lm_test(...),
    kpss_test = function(...) so_kpss_test(...),
    phillips_perron_test = function(...) so_phillips_perron_test(...),
    df_gls_test = function(...) so_df_gls_test(...),
    zivot_andrews_test = function(...) so_zivot_andrews_test(...),
    variance_ratio_test = function(...) so_variance_ratio_test(...),
    engle_granger_test = function(...) so_engle_granger_test(...),
    bds_test = function(...) so_bds_test(...),
    yule_walker = function(...) so_yule_walker(...),
    burg = function(...) so_burg(...),
    andrews_bandwidth = function(...) so_andrews_bandwidth(...),
    phillips_ouliaris_test = function(...) so_phillips_ouliaris_test(...),
    dols = function(...) so_dols(...),
    fmols = function(...) so_fmols(...),
    ccr = function(...) so_ccr(...),
    classical_decompose = function(...) so_classical_decompose(...),
    stl_decompose = function(...) so_stl_decompose(...),
    mstl_decompose = function(...) so_mstl_decompose(...),
    hp_filter = function(...) so_hp_filter(...),
    bk_filter = function(...) so_bk_filter(...),
    cf_filter = function(...) so_cf_filter(...),
    hamilton_filter = function(...) so_hamilton_filter(...),
    periodogram = function(...) so_periodogram(...),
    welch_psd = function(...) so_welch_psd(...),
    kalman_filter = function(...) so_kalman_filter(...),
    kalman_smoother = function(...) so_kalman_smoother(...),
    simulation_smoother = function(...) so_simulation_smoother(...),
    ucm = function(...) so_ucm(...),
    dfm = function(...) so_dfm(...),
    var = function(...) so_var(...),
    select_var_order = function(...) so_select_var_order(...),
    svar = function(...) so_svar(...),
    johansen_test = function(...) so_johansen_test(...),
    vecm = function(...) so_vecm(...),
    local_projections = function(...) so_local_projections(...),
    markov_switching = function(...) so_markov_switching(...),
    garch = function(...) so_garch(...),
    dcc_garch = function(...) so_dcc_garch(...),
    realized_variance = function(...) so_realized_variance(...),
    bipower_variation = function(...) so_bipower_variation(...),
    bns_jump_test = function(...) so_bns_jump_test(...),
    realized_kernel = function(...) so_realized_kernel(...),
    circular_block_bootstrap = function(...) so_circular_block_bootstrap(...),
    moving_block_bootstrap = function(...) so_moving_block_bootstrap(...),
    stationary_bootstrap = function(...) so_stationary_bootstrap(...),
    spa_test = function(...) so_spa_test(...),
    model_confidence_set = function(...) so_model_confidence_set(...),
    cscv_overfitting_test = function(...) so_cscv_overfitting_test(...),
    pelt_detect = function(...) so_pelt_detect(...),
    binseg_detect = function(...) so_binseg_detect(...),
    kernel_cpd_detect = function(...) so_kernel_cpd_detect(...),
    bocpd_detect = function(...) so_bocpd_detect(...),
    reconcile_forecasts = function(...) so_reconcile_forecasts(...),
    reconcile_permbu = function(...) so_reconcile_permbu(...),
    midas = function(...) so_midas(...),
    ardl = function(...) so_ardl(...),
    politis_white_block_length = function(...) so_politis_white_block_length(...),
    diebold_mariano_test = function(...) so_diebold_mariano_test(...),
    clark_west_test = function(...) so_clark_west_test(...),
    var_kupiec_test = function(...) so_var_kupiec_test(...),
    var_christoffersen_test = function(...) so_var_christoffersen_test(...),
    es_mcneil_frey_test = function(...) so_es_mcneil_frey_test(...),
    es_acerbi_szekely_test = function(...) so_es_acerbi_szekely_test(...),
    dfm_mq = function(...) so_dfm_mq(...),
    hmm = function(...) so_hmm(...),
    hmm_score = function(...) so_hmm_score(...),
    hmm_viterbi = function(...) so_hmm_viterbi(...),
    hmm_posterior = function(...) so_hmm_posterior(...),
    hmm_sample = function(...) so_hmm_sample(...),
    hawkes = function(...) so_hawkes(...),
    hawkes_intensity = function(...) so_hawkes_intensity(...),
    hawkes_gof = function(...) so_hawkes_gof(...),
    hawkes_compensator = function(...) so_hawkes_compensator(...),
    hawkes_loglik = function(...) so_hawkes_loglik(...),
    hawkes_simulate = function(...) so_hawkes_simulate(...),
    hawkes_loglik_grad = function(...) so_hawkes_loglik_grad(...),
    seasonal_naive_forecast = function(...) so_seasonal_naive_forecast(...),
    croston_classic = function(...) so_croston_classic(...),
    croston_sba = function(...) so_croston_sba(...),
    tsb = function(...) so_tsb(...),
    adida = function(...) so_adida(...),
    imapa = function(...) so_imapa(...),
    auto_ces = function(...) so_auto_ces(...),
    tbats = function(...) so_tbats(...),
    forecast_runner = function(...) so_forecast_runner(...)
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
    spline_gam_clf = function(...) so_spline_gam_clf(...),
    hist_gbdt_survival_cox = function(...) so_hist_gbdt_survival_cox(...),
    hist_gbdt_survival_aft = function(...) so_hist_gbdt_survival_aft(...),
    hist_gbdt_survival_c_index = function(...) so_hist_gbdt_survival_c_index(...),
    tree_shap_explainer = function(...) so_tree_shap_explainer(...),
    interventional_tree_shap_explainer = function(...) so_interventional_tree_shap_explainer(...),
    shap_values = function(...) so_shap_values(...),
    shap_interaction_values = function(...) so_shap_interaction_values(...),
    isotonic = function(...) so_isotonic(...),
    isotonic_calibrator = function(...) so_isotonic_calibrator(...)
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
    causal_graph = function(...) so_causal_graph(...),
    covariate_balance_smd = function(...) so_covariate_balance_smd(...),
    crump_overlap_mask = function(...) so_crump_overlap_mask(...),
    tmle = function(...) so_tmle(...),
    dml_pliv = function(...) so_dml_pliv(...),
    dml_iivm = function(...) so_dml_iivm(...),
    dml_did = function(...) so_dml_did(...),
    dml_did_cs = function(...) so_dml_did_cs(...),
    dml_ssm = function(...) so_dml_ssm(...),
    dml_apo = function(...) so_dml_apo(...),
    dml_apo_contrast = function(...) so_dml_apo_contrast(...),
    dml_sensitivity_bounds = function(...) so_dml_sensitivity_bounds(...),
    multiplier_bootstrap = function(...) so_multiplier_bootstrap(...),
    sparse_linear_dml = function(...) so_sparse_linear_dml(...),
    nonparam_dml = function(...) so_nonparam_dml(...),
    causal_forest_dml = function(...) so_causal_forest_dml(...),
    dr_learner = function(...) so_dr_learner(...),
    s_learner = function(...) so_s_learner(...),
    t_learner = function(...) so_t_learner(...),
    x_learner = function(...) so_x_learner(...),
    r_learner = function(...) so_r_learner(...),
    blp_test = function(...) so_blp_test(...),
    gates_test = function(...) so_gates_test(...),
    uplift_qini_autoc = function(...) so_uplift_qini_autoc(...),
    policy_tree = function(...) so_policy_tree(...),
    evaluate_policy = function(...) so_evaluate_policy(...),
    placebo_treatment_refuter = function(...) so_placebo_treatment_refuter(...),
    random_common_cause_refuter = function(...) so_random_common_cause_refuter(...),
    data_subset_refuter = function(...) so_data_subset_refuter(...),
    bootstrap_refuter = function(...) so_bootstrap_refuter(...),
    dummy_outcome_refuter = function(...) so_dummy_outcome_refuter(...),
    e_value = function(...) so_e_value(...),
    cinelli_hazlett_sensitivity = function(...) so_cinelli_hazlett_sensitivity(...),
    benchmark_confounder = function(...) so_benchmark_confounder(...),
    process_propensity = function(...) so_process_propensity(...),
    dml_lplr = function(...) so_dml_lplr(...),
    dml_plpr = function(...) so_dml_plpr(...),
    dml_pq = function(...) so_dml_pq(...),
    dml_lpq = function(...) so_dml_lpq(...),
    dml_cvar = function(...) so_dml_cvar(...),
    dml_qte = function(...) so_dml_qte(...),
    dml_apos = function(...) so_dml_apos(...),
    dml_apos_contrast = function(...) so_dml_apos_contrast(...),
    dml_did_multi = function(...) so_dml_did_multi(...),
    dml_did_multi_aggregate = function(...) so_dml_did_multi_aggregate(...),
    ortho_iv = function(...) so_ortho_iv(...),
    dynamic_dml = function(...) so_dynamic_dml(...),
    r_scorer = function(...) so_r_scorer(...),
    ci_test = function(...) so_ci_test(...),
    discover_pc = function(...) so_discover_pc(...),
    discover_fci = function(...) so_discover_fci(...),
    discover_ges = function(...) so_discover_ges(...),
    discover_direct_lingam = function(...) so_discover_direct_lingam(...),
    discover_dagma = function(...) so_discover_dagma(...),
    varsortability = function(...) so_varsortability(...),
    structural_hamming_distance = function(...) so_structural_hamming_distance(...),
    skeleton_f1 = function(...) so_skeleton_f1(...),
    orientation_f1 = function(...) so_orientation_f1(...),
    scm = function(...) so_scm(...),
    attribute_anomalies = function(...) so_attribute_anomalies(...),
    distribution_change_attribution = function(...) so_distribution_change_attribution(...),
    intrinsic_causal_influence = function(...) so_intrinsic_causal_influence(...)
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
    time_dependent_auc = function(...) so_time_dependent_auc(...),
    rsf = function(...) so_rsf(...),
    rsf_vimp = function(...) so_rsf_vimp(...),
    coxnet = function(...) so_coxnet(...),
    cv_coxnet = function(...) so_cv_coxnet(...),
    mixture_cure = function(...) so_mixture_cure(...),
    shared_frailty_cox = function(...) so_shared_frailty_cox(...),
    aalen_additive = function(...) so_aalen_additive(...),
    turnbull = function(...) so_turnbull(...),
    survival_calibration = function(...) so_survival_calibration(...),
    multistate_aj = function(...) so_multistate_aj(...),
    multistate_state_occupation = function(...) so_multistate_state_occupation(...),
    multistate_rmst = function(...) so_multistate_rmst(...),
    multistate_cox = function(...) so_multistate_cox(...),
    recurrent_events = function(...) so_recurrent_events(...),
    mcf_nelson_aalen = function(...) so_mcf_nelson_aalen(...),
    mcf_ghosh_lin = function(...) so_mcf_ghosh_lin(...)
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
    sem = function(...) so_sem(...),
    gmm_score_samples = function(...) so_gmm_score_samples(...),
    pls_transform = function(...) so_pls_transform(...),
    pls_transform_y = function(...) so_pls_transform_y(...),
    randomized_pca = function(...) so_randomized_pca(...),
    probabilistic_pca = function(...) so_probabilistic_pca(...),
    sparse_pca = function(...) so_sparse_pca(...),
    pseudo_observations = function(...) so_pseudo_observations(...),
    bivariate_copula = function(...) so_bivariate_copula(...),
    fit_bivariate_copula = function(...) so_fit_bivariate_copula(...),
    gaussian_copula = function(...) so_gaussian_copula(...),
    student_t_copula = function(...) so_student_t_copula(...),
    vine_copula = function(...) so_vine_copula(...),
    gev_fit = function(...) so_gev_fit(...),
    gpd_fit = function(...) so_gpd_fit(...),
    mean_residual_life = function(...) so_mean_residual_life(...),
    hill_estimator = function(...) so_hill_estimator(...),
    pickands_estimator = function(...) so_pickands_estimator(...),
    henze_zirkler_test = function(...) so_henze_zirkler_test(...),
    ewma_cov = function(...) so_ewma_cov(...),
    oas_cov = function(...) so_oas_cov(...),
    ledoit_wolf_low_rank = function(...) so_ledoit_wolf_low_rank(...),
    ledoit_wolf_pairwise_nan = function(...) so_ledoit_wolf_pairwise_nan(...),
    sample_cov_low_rank = function(...) so_sample_cov_low_rank(...),
    sem_wlsmv = function(...) so_sem_wlsmv(...),
    sem_fiml = function(...) so_sem_fiml(...),
    bivariate_normal_cdf = function(...) so_bivariate_normal_cdf(...),
    polychoric_corr = function(...) so_polychoric_corr(...),
    tetrachoric_corr = function(...) so_tetrachoric_corr(...),
    polyserial_corr = function(...) so_polyserial_corr(...),
    polychoric_matrix = function(...) so_polychoric_matrix(...),
    mirt = function(...) so_mirt(...),
    mantel_haenszel_dif = function(...) so_mantel_haenszel_dif(...),
    lr_dif = function(...) so_lr_dif(...),
    lca = function(...) so_lca(...),
    lca_blrt = function(...) so_lca_blrt(...),
    lpa = function(...) so_lpa(...),
    lpa_blrt = function(...) so_lpa_blrt(...),
    closure = function(...) so_coda_closure(...),
    replace_zeros_multiplicative = function(...) so_coda_replace_zeros(...),
    clr = function(...) so_coda_clr(...),
    inv_clr = function(...) so_coda_inv_clr(...),
    alr = function(...) so_coda_alr(...),
    inv_alr = function(...) so_coda_inv_alr(...),
    ilr_basis_matrix = function(...) so_coda_ilr_basis_matrix(...),
    ilr = function(...) so_coda_ilr(...),
    inv_ilr = function(...) so_coda_inv_ilr(...),
    aitchison_distance = function(...) so_coda_aitchison_distance(...),
    aitchison_center = function(...) so_coda_aitchison_center(...),
    variation_matrix = function(...) so_coda_variation_matrix(...),
    compositional_regression = function(...) so_compositional_regression(...),
    compositional_predictor_regression = function(...) so_compositional_predictor_regression(...),
    ca = function(...) so_ca(...),
    mca = function(...) so_mca(...),
    mds = function(...) so_mds(...)
  )),

  bayes = make_locked_env(list(
    model = function() so_bayes_model(),
    sample_nuts = function(...) so_sample_nuts(...),
    sample_hmc = function(...) so_sample_hmc(...),
    sample_walnuts = function(...) so_sample_walnuts(...),
    sample_mclmc = function(...) so_sample_mclmc(...),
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
    psis_smooth_log_weights = function(...) so_psis_smooth_log_weights(...),
    eval_marginal_laplace = function(...) so_eval_marginal_laplace(...),
    fit_marginal_laplace = function(...) so_fit_marginal_laplace(...),
    formula = function(...) so_bayes_formula(...),
    fit_formula = function(...) so_fit_bayes_formula(...),
    eval_pointwise_log_lik = function(...) so_eval_pointwise_log_lik(...),
    sample_posterior_predictive = function(...) so_sample_posterior_predictive(...),
    sbc_from_ranks = function(...) so_sbc_from_ranks(...),
    sbc_from_draws = function(...) so_sbc_from_draws(...),
    sbc_check = function(...) so_sbc_check(...),
    loo_pit = function(...) so_loo_pit(...),
    loo_pit_continuous = function(...) so_loo_pit_continuous(...),
    loo_pit_discrete = function(...) so_loo_pit_discrete(...),
    loo_pit_discrete_cdf = function(...) so_loo_pit_discrete_cdf(...),
    ess_adjusted_bh_test = function(...) so_ess_adjusted_bh_test(...),
    idata_to_arrow = function(...) so_idata_to_arrow(...),
    gp_kernel_rbf = function(...) so_gp_kernel_rbf(...),
    gp_kernel_matern12 = function(...) so_gp_kernel_matern12(...),
    gp_kernel_matern32 = function(...) so_gp_kernel_matern32(...),
    gp_kernel_matern52 = function(...) so_gp_kernel_matern52(...),
    gp_kernel_rational_quadratic = function(...) so_gp_kernel_rational_quadratic(...),
    gp_kernel_periodic = function(...) so_gp_kernel_periodic(...),
    gp_kernel_linear = function(...) so_gp_kernel_linear(...),
    gp_kernel_white_noise = function(...) so_gp_kernel_white_noise(...),
    gp_kernel_constant = function(...) so_gp_kernel_constant(...),
    gp_kernel_ard = function(...) so_gp_kernel_ard(...),
    gp_kernel_scale = function(...) so_gp_kernel_scale(...),
    gp_kernel_add = function(...) so_gp_kernel_add(...),
    gp_kernel_mul = function(...) so_gp_kernel_mul(...),
    markov_kernel_matern12 = function(...) so_markov_kernel_matern12(...),
    markov_kernel_matern32 = function(...) so_markov_kernel_matern32(...),
    markov_kernel_matern52 = function(...) so_markov_kernel_matern52(...),
    markov_kernel_from_gp = function(...) so_markov_kernel_from_gp(...),
    exact_gp = function(...) so_exact_gp(...),
    exact_gp_lml_and_grad = function(...) so_exact_gp_lml_and_grad(...),
    hsgp = function(...) so_hsgp(...),
    hsgp_spectral_density = function(...) so_hsgp_spectral_density(...),
    hsgp_rq_spectral_density_quad = function(...) so_hsgp_rq_spectral_density_quad(...),
    quasiseparable_gp1d = function(...) so_quasiseparable_gp1d(...),
    quasiseparable_gp1d_lml_and_grad = function(...) so_quasiseparable_gp1d_lml_and_grad(...),
    sparse_gp = function(...) so_sparse_gp(...),
    sparse_gp_objective_and_grad = function(...) so_sparse_gp_objective_and_grad(...),
    sample_smc_abc = function(...) so_sample_smc_abc(...),
    sample_discrete_gibbs = function(...) so_sample_discrete_gibbs(...),
    sample_compound_nuts_gibbs = function(...) so_sample_compound_nuts_gibbs(...),
    quad_gk15 = function(...) so_quad_gk15(...),
    quad_gk15_adaptive = function(...) so_quad_gk15_adaptive(...),
    ode_rk45 = function(...) so_ode_rk45(...),
    ode_rk45_forward_sens = function(...) so_ode_rk45_forward_sens(...),
    ode_rk45_adjoint = function(...) so_ode_rk45_adjoint(...),
    bart = function(...) so_bart(...)
  )),

  survey = make_locked_env(list(
    design = function(...) so_survey_design(...),
    srs = function(...) so_survey_srs(...),
    subset = function(...) so_svy_subset(...),
    taylor_vcov = function(...) so_svy_taylor_vcov(...),
    infer_linearized = function(...) so_svy_infer_linearized(...),
    linear_contrast = function(...) so_svy_linear_contrast(...),
    replicate_design = function(...) so_replicate_design(...),
    post_stratify = function(...) so_svy_post_stratify(...),
    rake = function(...) so_svy_rake(...),
    calibrate_greg = function(...) so_svy_calibrate_greg(...),
    post_stratify_replicates = function(...) so_svy_post_stratify_replicates(...),
    rake_replicates = function(...) so_svy_rake_replicates(...),
    calibrate_greg_replicates = function(...) so_svy_calibrate_greg_replicates(...),
    mean = function(...) so_svy_mean(...),
    total = function(...) so_svy_total(...),
    ratio = function(...) so_svy_ratio(...),
    quantile = function(...) so_svy_quantile(...),
    glm = function(...) so_svy_glm(...),
    glm_formula = function(...) so_svy_glm_formula(...),
    rao_scott_test = function(...) so_svy_rao_scott_test(...),
    km = function(...) so_svy_km(...),
    coxph = function(...) so_svy_coxph(...),
    fay_herriot = function(...) so_sae_fay_herriot(...),
    to_infer = function(...) so_svy_to_infer(...)
  )),

  spatial = make_locked_env(list(
    weights_grid = function(...) so_spatial_weights_grid(...),
    weights_polygons = function(...) so_spatial_weights_polygons(...),
    weights_knn = function(...) so_spatial_weights_knn(...),
    weights_distance_band = function(...) so_spatial_weights_distance_band(...),
    weights_idw = function(...) so_spatial_weights_idw(...),
    weights_csr = function(...) so_spatial_weights_csr(...),
    weights_standardize = function(...) so_spatial_weights_standardize(...),
    weights_self = function(...) so_spatial_weights_self(...),
    lag = function(...) so_spatial_lag(...),
    lag_transpose = function(...) so_spatial_lag_transpose(...),
    log_det = function(...) so_spatial_log_det(...),
    moran_i = function(...) so_moran_i(...),
    local_moran_lisa = function(...) so_local_moran_lisa(...),
    bivariate_moran = function(...) so_bivariate_moran(...),
    geary_c = function(...) so_geary_c(...),
    getis_ord_g = function(...) so_getis_ord_g(...),
    getis_ord_gi_star = function(...) so_getis_ord_gi_star(...),
    join_counts = function(...) so_join_counts(...),
    lm_tests = function(...) so_spatial_lm_tests(...),
    slx = function(...) so_slx(...),
    slx_formula = function(...) so_slx_formula(...),
    sar = function(...) so_sar(...),
    sar_formula = function(...) so_sar_formula(...),
    sdm = function(...) so_sdm(...),
    sdm_formula = function(...) so_sdm_formula(...),
    sem = function(...) so_spatial_sem(...),
    sem_formula = function(...) so_spatial_sem_formula(...),
    sarar = function(...) so_sarar(...),
    sarar_formula = function(...) so_sarar_formula(...),
    gm = function(...) so_spatial_gm(...),
    gm_formula = function(...) so_spatial_gm_formula(...),
    impacts = function(...) so_spatial_impacts(...),
    to_infer = function(...) so_spatial_to_infer(...),
    gwr = function(...) so_gwr(...),
    gwr_formula = function(...) so_gwr_formula(...),
    mgwr = function(...) so_mgwr(...),
    mgwr_formula = function(...) so_mgwr_formula(...),
    empirical_variogram = function(...) so_empirical_variogram(...),
    fit_variogram = function(...) so_fit_variogram(...),
    variogram = function(...) so_variogram(...),
    variogram_eval = function(...) so_variogram_eval(...),
    ordinary_kriging = function(...) so_ordinary_kriging(...),
    universal_kriging = function(...) so_universal_kriging(...),
    kriging_loo_cv = function(...) so_kriging_loo_cv(...),
    triangular_mesh = function(...) so_triangular_mesh(...),
    triangular_mesh_grid = function(...) so_triangular_mesh_grid(...),
    mesh_locate = function(...) so_mesh_locate(...),
    mesh_observation_matrix = function(...) so_mesh_observation_matrix(...),
    fem_spde = function(...) so_fem_spde(...),
    fem_spde_update = function(...) so_fem_spde_update(...),
    fem_spde_log_det = function(...) so_fem_spde_log_det(...),
    fem_spde_prior_variances = function(...) so_fem_spde_prior_variances(...),
    fem_spde_precision = function(...) so_fem_spde_precision(...),
    fem_spde_posterior = function(...) so_fem_spde_posterior(...),
    ripley_k = function(...) so_ripley_k(...),
    ripley_l = function(...) so_ripley_l(...),
    pair_correlation_g = function(...) so_pair_correlation_g(...),
    csr_envelope = function(...) so_csr_envelope(...)
  ))
))
