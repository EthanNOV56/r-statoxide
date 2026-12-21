# Comprehensive unit & oracle tests for Milestone 5 Track 5B Phase 2 Kernel Slice:
# so-special (69 in 0.7.0), so-dist (52), so-linalg (23), so-optim (13), so-formula (4).

test_that("so-formula B-spline, natural spline, polynomial bases, and contrasts match R stats/splines", {
  x <- seq(0, 10, length.out = 30L)
  x_new <- seq(1, 9, length.out = 10L)

  # B-spline basis (stateless & stateful)
  bs_mat <- so_bspline_basis(x, df = 5L, degree = 3L, include_intercept = FALSE)
  expect_equal(dim(bs_mat), c(30L, 5L))
  bs_fit <- so_fit_bspline_basis(x, df = 5L, degree = 3L, include_intercept = FALSE)
  expect_s3_class(bs_fit, "so_bspline_basis")
  expect_equal(bs_fit$df, 5L)
  expect_equal(bs_fit$degree, 3L)
  expect_equal(so_eval_bspline_basis(bs_fit, x), bs_mat, tolerance = 1e-12)
  bs_new <- so_eval_bspline_basis(bs_fit, x_new)
  expect_equal(dim(bs_new), c(10L, 5L))
  bs_int <- so_bspline_basis(x, df = 5L, degree = 3L, include_intercept = TRUE)
  expect_equal(rowSums(bs_int), rep(1.0, 30L), tolerance = 1e-12)

  # Natural cubic spline basis + analytic second derivative
  ns_mat <- so_natural_spline_basis(x, df = 4L, include_intercept = FALSE)
  expect_equal(dim(ns_mat), c(30L, 4L))
  ns_fit <- so_fit_natural_spline_basis(x, df = 4L, include_intercept = FALSE)
  expect_s3_class(ns_fit, "so_natural_spline_basis")
  expect_equal(so_eval_natural_spline_basis(ns_fit, x), ns_mat, tolerance = 1e-12)
  ns_d2 <- so_eval_natural_spline_second_deriv(ns_fit, c(0.0, 5.0, 10.0))
  expect_equal(dim(ns_d2), c(3L, 4L))
  expect_equal(as.numeric(ns_d2[1L, ]), rep(0.0, 4L), tolerance = 1e-10)
  expect_equal(as.numeric(ns_d2[3L, ]), rep(0.0, 4L), tolerance = 1e-10)

  # Orthogonal and raw polynomial basis vs stats::poly
  p_orth <- so_poly_basis(x, degree = 3L, raw = FALSE)
  p_ref <- stats::poly(x, degree = 3L, raw = FALSE)
  expect_equal(dim(p_orth), c(30L, 3L))
  expect_equal(crossprod(p_orth), diag(3L), tolerance = 1e-12)
  expect_equal(abs(p_orth), abs(unclass(p_ref)), tolerance = 1e-11, ignore_attr = TRUE)
  p_fit <- so_fit_poly_basis(x, degree = 3L, raw = FALSE)
  expect_s3_class(p_fit, "so_poly_basis")
  expect_equal(
    abs(so_eval_poly_basis(p_fit, x_new)),
    abs(unclass(stats::predict(p_ref, newdata = x_new))),
    tolerance = 1e-11,
    ignore_attr = TRUE
  )

  # All 4 ContrastKind schemes
  for (kind in c("treatment", "sum", "helmert", "poly")) {
    cm <- so_contrast_matrix(kind, n_levels = 4L, ref_level = 1L, levels = c("a", "b", "c", "d"))
    expect_equal(dim(cm$matrix), c(4L, 3L))
    expect_length(cm$names, 3L)
  }
  cm_treat <- so_contrast_matrix("treatment", n_levels = 3L, ref_level = 2L)
  expect_equal(as.numeric(cm_treat$matrix[2L, ]), c(0, 0), tolerance = 1e-12)
  cm_sum <- so_contrast_matrix("sum", n_levels = 4L)
  expect_equal(unname(colSums(cm_sum$matrix)), rep(0.0, 3L), tolerance = 1e-12)
})

test_that("so-special covers gamma/beta/erf/bessel/analytic/noncentral/numerics/quadrature/FFT accurately", {
  # Gamma, combinatorial, polygamma, incomplete gamma/beta + inverses
  lgs <- so_lgamma_sign(c(5.0, -2.5, NA_real_))
  expect_equal(lgs$lgamma[1L], lgamma(5.0), tolerance = 1e-13)
  expect_equal(lgs$sign[1L:2L], c(1L, -1L))
  expect_true(is.na(lgs$lgamma[3L]) && is.na(lgs$sign[3L]))
  expect_equal(exp(so_ln_factorial(c(0, 5, 10))), c(1, 120, 3628800), tolerance = 1e-11)
  expect_equal(exp(so_ln_binomial(10, 3)), 120, tolerance = 1e-11)
  expect_equal(so_polygamma(2L, 1.5), psigamma(1.5, deriv = 2L), tolerance = 1e-12)
  expect_equal(so_gammaincc(2.5, 1.7), pgamma(1.7, shape = 2.5, lower.tail = FALSE), tolerance = 1e-12)
  expect_equal(so_gammaincinv(2.5, 0.4), qgamma(0.4, shape = 2.5), tolerance = 1e-11)
  expect_equal(so_gammainccinv(2.5, 0.2), qgamma(0.2, shape = 2.5, lower.tail = FALSE), tolerance = 1e-11)
  expect_equal(so_betaincc(2.0, 3.0, 0.4), pbeta(0.4, 2.0, 3.0, lower.tail = FALSE), tolerance = 1e-12)
  expect_equal(so_betaincinv(2.0, 3.0, 0.4), qbeta(0.4, 2.0, 3.0), tolerance = 1e-11)
  expect_equal(so_betainccinv(2.0, 3.0, 0.2), qbeta(0.2, 2.0, 3.0, lower.tail = FALSE), tolerance = 1e-11)

  # Erf, normal tails, Owen's T
  expect_equal(so_erfcx(2.0), exp(4.0) * 2.0 * pnorm(-2.0 * sqrt(2.0)), tolerance = 1e-12)
  expect_equal(so_erfcinv(0.5), qnorm(0.75) / sqrt(2.0), tolerance = 1e-12)
  expect_equal(so_norm_pdf(c(-1.0, 0.0, 2.0)), dnorm(c(-1.0, 0.0, 2.0)), tolerance = 1e-14)
  expect_equal(so_norm_sf(2.5), pnorm(2.5, lower.tail = FALSE), tolerance = 1e-14)
  expect_equal(so_norm_isf(0.025), qnorm(0.025, lower.tail = FALSE), tolerance = 1e-12)
  expect_equal(so_log_norm_sf(5.0), pnorm(5.0, lower.tail = FALSE, log.p = TRUE), tolerance = 1e-12)
  expect_equal(so_ndtri_exp(pnorm(-4.0, log.p = TRUE)), -4.0, tolerance = 1e-11)
  expect_equal(so_owens_t(0.0, 1.5), atan(1.5) / (2.0 * pi), tolerance = 1e-13)

  # Bessel J, Y, I, K (unscaled & scaled) + Lambert W + Wright Omega
  expect_equal(so_bessel_j0(2.0), besselJ(2.0, 0), tolerance = 1e-13)
  expect_equal(so_bessel_j1(2.0), besselJ(2.0, 1), tolerance = 1e-13)
  expect_equal(so_bessel_jn(3L, 2.0), besselJ(2.0, 3), tolerance = 1e-13)
  expect_equal(so_bessel_y0(2.0), besselY(2.0, 0), tolerance = 1e-13)
  expect_equal(so_bessel_y1(2.0), besselY(2.0, 1), tolerance = 1e-13)
  expect_equal(so_bessel_yn(3L, 2.0), besselY(2.0, 3), tolerance = 1e-13)
  expect_equal(so_bessel_i0(2.0), besselI(2.0, 0), tolerance = 1e-13)
  expect_equal(so_bessel_i0e(2.0), besselI(2.0, 0, expon.scaled = TRUE), tolerance = 1e-13)
  expect_equal(so_bessel_i1(2.0), besselI(2.0, 1), tolerance = 1e-13)
  expect_equal(so_bessel_i1e(2.0), besselI(2.0, 1, expon.scaled = TRUE), tolerance = 1e-13)
  expect_equal(so_bessel_iv(1.5, 2.0), besselI(2.0, 1.5), tolerance = 1e-12)
  expect_equal(so_bessel_ive(1.5, 2.0), besselI(2.0, 1.5, expon.scaled = TRUE), tolerance = 1e-12)
  expect_equal(so_bessel_k0(2.0), besselK(2.0, 0), tolerance = 1e-13)
  expect_equal(so_bessel_k0e(2.0), besselK(2.0, 0, expon.scaled = TRUE), tolerance = 1e-13)
  expect_equal(so_bessel_k1(2.0), besselK(2.0, 1), tolerance = 1e-13)
  expect_equal(so_bessel_k1e(2.0), besselK(2.0, 1, expon.scaled = TRUE), tolerance = 1e-13)
  expect_equal(so_bessel_kv(1.5, 2.0), besselK(2.0, 1.5), tolerance = 1e-12)
  expect_equal(so_bessel_kve(1.5, 2.0), besselK(2.0, 1.5, expon.scaled = TRUE), tolerance = 1e-12)
  w0 <- so_lambert_w0(2.0)
  expect_equal(w0 * exp(w0), 2.0, tolerance = 1e-13)
  wm1 <- so_lambert_wm1(-0.2)
  expect_equal(wm1 * exp(wm1), -0.2, tolerance = 1e-13)
  wo <- so_wright_omega(3.0)
  expect_equal(wo + log(wo), 3.0, tolerance = 1e-13)

  # Analytic, noncentral, hypergeometric
  expect_gt(so_exp1(1.0), 0.21)
  expect_gt(so_expi(1.0), 1.89)
  expect_equal(so_zeta(2.0), pi^2 / 6.0, tolerance = 1e-13)
  expect_equal(so_hurwitz_zeta(2.0, 1.0), pi^2 / 6.0, tolerance = 1e-13)
  expect_equal(so_spence(0.0), pi^2 / 6.0, tolerance = 1e-13)
  expect_equal(so_nchisq_cdf(5.0, 4.0, 2.0), pchisq(5.0, df = 4.0, ncp = 2.0), tolerance = 1e-10)
  expect_equal(so_nchisq_sf(5.0, 4.0, 2.0), pchisq(5.0, df = 4.0, ncp = 2.0, lower.tail = FALSE), tolerance = 1e-10)
  expect_equal(so_nct_cdf(2.0, 10.0, 1.5), pt(2.0, df = 10.0, ncp = 1.5), tolerance = 1e-10)
  expect_equal(so_student_t_cdf(1.5, 8.0), pt(1.5, df = 8.0), tolerance = 1e-13)
  expect_equal(so_ncf_cdf(2.5, 4.0, 10.0, 3.0), pf(2.5, 4.0, 10.0, ncp = 3.0), tolerance = 1e-9)
  expect_equal(so_ncf_sf(2.5, 4.0, 10.0, 3.0), pf(2.5, 4.0, 10.0, ncp = 3.0, lower.tail = FALSE), tolerance = 1e-9)
  expect_equal(so_ncf_log_pdf(2.5, 4.0, 10.0, 3.0), df(2.5, 4.0, 10.0, ncp = 3.0, log = TRUE), tolerance = 1e-10)
  expect_equal(so_hyp1f1(1.0, 2.0, 1.5), expm1(1.5) / 1.5, tolerance = 1e-13)
  expect_equal(so_hyp2f1(1.0, 1.0, 2.0, 0.5), -log(0.5) / 0.5, tolerance = 1e-12)

  # Numerics, quadrature, FFT
  expect_equal(so_softplus(100.0), 100.0, tolerance = 1e-13)
  expect_equal(so_log1mexp(-1.0), log(1.0 - exp(-1.0)), tolerance = 1e-13)
  expect_true(is.nan(so_log1mexp(1.0)))
  expect_equal(so_logaddexp(1000.0, 1000.0), 1000.0 + log(2.0), tolerance = 1e-13)
  expect_equal(so_logsubexp(log(5.0), log(2.0)), log(3.0), tolerance = 1e-13)
  expect_equal(so_logsumexp(c(1000.0, 1000.0)), 1000.0 + log(2.0), tolerance = 1e-13)
  expect_equal(so_xlogy(c(0.0, 2.0), c(0.0, 3.0)), c(0.0, 2.0 * log(3.0)), tolerance = 1e-14)
  expect_equal(so_xlog1py(c(0.0, 2.0), c(-1.0, 0.5)), c(0.0, 2.0 * log1p(0.5)), tolerance = 1e-14)
  expect_equal(so_boxcox(2.0, 0.0), log(2.0), tolerance = 1e-14)
  expect_equal(so_boxcox1p(0.5, 2.0), ((1.5^2) - 1.0) / 2.0, tolerance = 1e-14)

  gl <- so_gauss_legendre_nodes_weights(8L)
  expect_equal(sum(gl$weights), 2.0, tolerance = 1e-13)
  gh <- so_gauss_hermite_nodes_weights(8L)
  expect_equal(sum(gh$weights), sqrt(pi), tolerance = 1e-13)
  qa <- so_quad_adaptive(sin, 0.0, pi)
  expect_equal(qa$value, 2.0, tolerance = 1e-11)

  sig <- complex(real = c(1, 2, 3, 4, 5), imaginary = c(0, -1, 0.5, 2, -0.5))
  spec <- so_fft(sig)
  expect_equal(spec, stats::fft(sig), tolerance = 1e-11)
  expect_equal(so_ifft(spec), sig, tolerance = 1e-11)
  rsig <- c(1.0, -0.5, 2.0, 0.5, -1.5, 0.8)
  expect_equal(so_rfft(rsig), stats::fft(rsig)[1:4], tolerance = 1e-11)
  ac <- so_autocovariance_fft(rsig)
  expect_equal(ac[1L], mean((rsig - mean(rsig))^2), tolerance = 1e-12)
})

test_that("so-dist covers all continuous, discrete, multivariate families and all 9 bijectors", {
  # Representative continuous families + moments + deterministic sampling
  ev_norm <- so_eval_continuous("normal", list(mu = 1.0, sigma = 2.0), x = c(1.0, 3.0), probs = c(0.25, 0.75))
  expect_equal(ev_norm$pdf, dnorm(c(1.0, 3.0), 1.0, 2.0), tolerance = 1e-13)
  expect_equal(ev_norm$ppf, qnorm(c(0.25, 0.75), 1.0, 2.0), tolerance = 1e-12)
  expect_equal(ev_norm$mean, 1.0)
  expect_equal(ev_norm$variance, 4.0)

  cont_specs <- list(
    list("lognormal", list(mu = 0.2, sigma = 0.5), 1.5),
    list("half_normal", list(sigma = 1.2), 0.8),
    list("truncated_normal", list(mu = 0.0, sigma = 1.0, low = -1.0, high = 2.0), 0.5),
    list("noncentral_t", list(df = 8.0, nc = 1.0), 1.2),
    list("cauchy", list(loc = 0.0, scale = 1.0), 0.5),
    list("laplace", list(loc = 0.0, scale = 1.0), 0.5),
    list("logistic", list(loc = 0.0, scale = 1.0), 0.5),
    list("uniform", list(low = 0.0, high = 2.0), 0.8),
    list("exponential", list(rate = 1.5), 0.7),
    list("gamma", list(shape = 2.5, rate = 1.2), 1.4),
    list("invgamma", list(shape = 3.0, scale = 2.0), 1.1),
    list("noncentral_chi2", list(df = 4.0, nc = 2.0), 5.0),
    list("noncentral_f", list(df1 = 4.0, df2 = 10.0, nc = 2.0), 1.8),
    list("beta", list(alpha = 2.0, beta = 3.0), 0.4),
    list("beta_prime", list(alpha = 2.0, beta = 3.0), 1.2),
    list("skewnorm", list(loc = 0.0, scale = 1.0, alpha = 2.0), 0.6),
    list("hansen_skew_t", list(nu = 6.0, lambda = 0.2), 0.3),
    list("ged", list(loc = 0.0, scale = 1.0, beta = 1.5), 0.5),
    list("weibull", list(shape = 1.8, scale = 2.0), 1.3),
    list("loglogistic", list(shape = 2.5, scale = 1.5), 1.2),
    list("invgauss", list(mu = 1.5, lambda = 2.0), 1.0),
    list("gompertz", list(shape = 0.5, scale = 1.2), 0.9),
    list("generalized_gamma", list(scale = 1.0, d = 2.0, p = 1.5), 1.1),
    list("rayleigh", list(scale = 1.5), 1.2),
    list("gumbel", list(loc = 0.0, scale = 1.0), 0.5),
    list("gev", list(loc = 0.0, scale = 1.0, shape = 0.2), 0.5),
    list("gpd", list(loc = 0.0, scale = 1.0, shape = 0.2), 0.5),
    list("pareto", list(scale = 1.0, shape = 3.0), 1.8),
    list("vonmises", list(mu = 0.0, kappa = 2.0), 0.4)
  )
  for (sp in cont_specs) {
    res <- so_eval_continuous(sp[[1L]], sp[[2L]], x = sp[[3L]], probs = 0.5)
    expect_true(is.finite(res$pdf) && res$pdf > 0)
    expect_equal(res$cdf + res$sf, 1.0, tolerance = 1e-12)
  }
  s1 <- so_sample_continuous("gamma", list(shape = 2.0, rate = 1.0), n = 10L, seed = 7L)
  s2 <- so_sample_continuous("gamma", list(shape = 2.0, rate = 1.0), n = 10L, seed = 7L)
  expect_identical(s1, s2)

  # All 14 discrete families
  disc_specs <- list(
    list("bernoulli", list(p = 0.3), c(0, 1)),
    list("binomial", list(n = 10, p = 0.4), c(2, 4)),
    list("betabinom", list(n = 10, alpha = 2.0, beta = 3.0), c(2, 5)),
    list("poisson", list(lambda = 3.5), c(0, 3)),
    list("negbin", list(r = 4.0, p = 0.4), c(1, 3)),
    list("zip", list(pi = 0.2, lambda = 2.5), c(0, 2)),
    list("zinb", list(pi = 0.2, r = 3.0, p = 0.5), c(0, 2)),
    list("geometric", list(p = 0.3), c(0, 2)),
    list("hypergeom", list(population = 20, successes = 7, draws = 5), c(1, 2)),
    list("discrete_uniform", list(low = 1, high = 6), c(1, 4)),
    list("categorical", list(probs = c(0.2, 0.5, 0.3)), c(0, 1, 2)),
    list("skellam", list(mu1 = 3.0, mu2 = 2.0), c(-1, 0, 1)),
    list("zipf", list(a = 2.5), c(1, 2)),
    list("cmp", list(lambda = 2.0, nu = 1.5), c(0, 1, 2))
  )
  for (sp in disc_specs) {
    res <- so_eval_discrete(sp[[1L]], sp[[2L]], k = sp[[3L]], probs = 0.5)
    expect_true(all(is.finite(res$pmf) & res$pmf >= 0))
    expect_equal(res$cdf + res$sf, rep(1.0, length(sp[[3L]])), tolerance = 1e-12)
  }
  ds <- so_sample_discrete("poisson", list(lambda = 3.0), n = 8L, seed = 11L)
  expect_length(ds, 8L)

  # All 8 multivariate / matrix-variate families
  sig2 <- matrix(c(2.0, 0.5, 0.5, 1.5), 2L, 2L)
  mv_n <- so_eval_multivariate("mvn", list(mean = c(0.0, 1.0), cov = sig2), x = c(0.5, 0.5))
  expect_true(is.finite(mv_n$log_pdf))
  expect_equal(dim(so_sample_multivariate("mvn", list(mean = c(0, 0), cov = sig2), n = 5L, seed = 3L)), c(5L, 2L))
  expect_true(is.finite(so_eval_multivariate("mvt", list(loc = c(0, 0), scale = sig2, df = 5.0), x = c(0.2, -0.3))$log_pdf))
  expect_true(is.finite(so_eval_multivariate("dirichlet", list(alpha = c(2, 3, 4)), x = c(0.2, 0.3, 0.5))$log_pdf))
  expect_true(is.finite(so_eval_multivariate("multinomial", list(n = 10, probs = c(0.2, 0.5, 0.3)), x = c(2, 5, 3))$log_pdf))
  expect_true(is.finite(so_eval_multivariate("wishart", list(df = 5.0, scale = sig2), x = sig2)$log_pdf))
  expect_true(is.finite(so_eval_multivariate("invwishart", list(df = 6.0, scale = sig2), x = sig2)$log_pdf))
  expect_equal(dim(so_sample_multivariate("wishart", list(df = 5.0, scale = sig2), n = 3L, seed = 9L)), c(2L, 2L, 3L))
  r_corr <- matrix(c(1.0, 0.3, 0.3, 1.0), 2L, 2L)
  expect_true(is.finite(so_eval_multivariate("lkj_corr", list(dim = 2L, eta = 2.0), x = r_corr)$log_pdf))
  l_corr <- t(chol(r_corr))
  expect_true(is.finite(so_eval_multivariate("lkj_cholesky", list(dim = 2L, eta = 2.0), x = l_corr)$log_pdf))
  expect_true(is.finite(so_lkj_log_normalizer(3L, 2.0)))
  expect_true(is.finite(so_eval_multivariate(
    "matrix_normal",
    list(mean = matrix(0, 2L, 2L), row_cov = diag(2L), col_cov = diag(2L)),
    x = diag(2L)
  )$log_pdf))

  # All 9 Bijector variants roundtrip forward <-> inverse
  bij_cases <- list(
    list("identity", c(-1.0, 2.0), NULL, NULL, NULL),
    list("exp", c(-0.5, 0.7), NULL, NULL, NULL),
    list("lower_bound", c(0.2, -0.3), -2.0, NULL, NULL),
    list("upper_bound", c(0.2, -0.3), NULL, 5.0, NULL),
    list("interval", c(-0.4, 0.8), -1.0, 3.0, NULL),
    list("simplex", c(0.3, -0.5), NULL, NULL, NULL),
    list("ordered", c(0.5, -0.2, 0.4), NULL, NULL, NULL),
    list("cholesky_corr", c(0.2, -0.3, 0.4), NULL, NULL, 3L),
    list("lower_cholesky_pos_diag", c(0.1, 0.2, -0.1, 0.3, 0.0, 0.4), NULL, NULL, 3L)
  )
  for (bc in bij_cases) {
    fw <- so_bijector_forward(bc[[1L]], bc[[2L]], low = bc[[3L]], high = bc[[4L]], dim = bc[[5L]])
    expect_true(is.finite(fw$log_det_jacobian))
    inv <- so_bijector_inverse(bc[[1L]], fw$constrained, low = bc[[3L]], high = bc[[4L]], dim = bc[[5L]])
    expect_equal(inv, bc[[2L]], tolerance = 1e-10)
  }
})

test_that("so-linalg covers all dense, eigen, Gram, matrix-equation, banded, sparse CSC & HDFE solvers", {
  A <- matrix(c(4.0, 1.0, 1.0, 3.0), 2L, 2L)
  b <- c(1.0, 2.0)

  expect_equal(so_lu_solve(A, b), solve(A, b), tolerance = 1e-12)
  expect_equal(so_lu_inverse(A), solve(A), tolerance = 1e-12)
  ld <- so_lu_det(A)
  expect_equal(ld$det, det(A), tolerance = 1e-12)
  expect_equal(so_cholesky_logdet(A), log(det(A)), tolerance = 1e-12)
  expect_equal(so_cholesky_inverse(A), solve(A), tolerance = 1e-12)
  cj <- so_cholesky_with_jitter(A, scale_floor = 0.0)
  expect_equal(cj$lower %*% t(cj$lower), A, tolerance = 1e-12)
  expect_equal(so_equilibrated_cholesky_solve(A, b, FALSE), solve(A, b), tolerance = 1e-12)
  expect_equal(so_equilibrated_cholesky_solve(A, b, TRUE), solve(A, b), tolerance = 1e-12)
  expect_equal(so_equilibrated_lu_solve(A, b), solve(A, b), tolerance = 1e-12)

  X <- matrix(c(1, 2, 3, 4, 2, 1, 0, 3), 4L, 2L)
  eqr <- so_factor_equilibrated_qr_mat(X)
  expect_equal(eqr$rank, 2L)
  expect_equal(so_svd_pinv(X) %*% X, diag(2L), tolerance = 1e-12)
  expect_equal(so_svd_solve_ls(X, c(1, 2, 3, 4)), as.numeric(lm.fit(X, c(1, 2, 3, 4))$coefficients), tolerance = 1e-12)
  expect_gt(so_svd_cond(X), 1.0)
  expect_equal(so_svd_rank(X), 2L)

  se <- so_sym_eig(A)
  expect_equal(se$values, sort(eigen(A, symmetric = TRUE)$values), tolerance = 1e-12)
  sq <- so_sym_eig_sqrt_psd(A)
  expect_equal(sq %*% sq, A, tolerance = 1e-12)
  isq <- so_inv_sqrt_psd(A)
  expect_equal(isq %*% A %*% isq, diag(2L), tolerance = 1e-12)
  expect_equal(so_nearest_psd(diag(c(2.0, -0.5)), min_eig = 0.0), diag(c(2.0, 0.0)), tolerance = 1e-12)
  pp <- so_psd_pinv(diag(c(2.0, 0.0)))
  expect_equal(pp$rank, 1L)
  expect_equal(pp$pinv, diag(c(0.5, 0.0)), tolerance = 1e-12)

  B <- diag(c(2.0, 5.0))
  ge <- so_gen_sym_eig(A, B)
  expect_equal(ge$values, so_generalized_eigenvalues(A, B), tolerance = 1e-12)
  rot <- matrix(c(0.0, 1.0, -1.0, 0.0), 2L, 2L)
  reigs <- so_real_eigenvalues(rot)
  expect_equal(sort(Mod(reigs)), c(1.0, 1.0), tolerance = 1e-12)
  expect_equal(so_symmetric_inverse_or_pinv(A), solve(A), tolerance = 1e-12)

  # Gram, LowRankPlusDiag, Kronecker, Khatri-Rao, Woodbury, Lyapunov, Sylvester, Toeplitz
  expect_equal(so_gram_xtx(X), crossprod(X), tolerance = 1e-12)
  w <- c(1.0, 2.0, 0.5, 1.5)
  expect_equal(so_gram_xtwx(X, w), t(X) %*% diag(w) %*% X, tolerance = 1e-12)
  v <- c(1.5, -0.5)
  expect_equal(
    so_low_rank_plus_diag_matvec(2.0, X, 3.0, v),
    as.numeric((2.0 * crossprod(X) + 3.0 * diag(2L)) %*% v),
    tolerance = 1e-12
  )
  expect_equal(
    so_low_rank_plus_diag_quad_form(2.0, X, 3.0, v),
    as.numeric(t(v) %*% (2.0 * crossprod(X) + 3.0 * diag(2L)) %*% v),
    tolerance = 1e-12
  )
  expect_equal(so_kronecker(A, B), kronecker(A, B), tolerance = 1e-12)
  expect_equal(dim(so_khatri_rao(A, B)), c(4L, 2L))
  U <- matrix(c(1.0, 0.5), 2L, 1L)
  expect_equal(
    so_woodbury_update(solve(A), U, matrix(1.0, 1L, 1L), t(U)),
    solve(A + U %*% t(U)),
    tolerance = 1e-12
  )
  Fmat <- matrix(c(0.5, 0.1, 0.0, 0.4), 2L, 2L)
  Qmat <- diag(2L)
  Pmat <- so_solve_discrete_lyapunov(Fmat, Qmat)
  expect_equal(Pmat - Fmat %*% Pmat %*% t(Fmat), Qmat, tolerance = 1e-12)
  Smat <- so_solve_discrete_sylvester(Fmat, t(Fmat), Qmat)
  expect_equal(Smat - Fmat %*% Smat %*% t(Fmat), Qmat, tolerance = 1e-12)
  Tmat <- toeplitz(c(4.0, 1.0, 0.25))
  expect_equal(so_solve_symmetric_toeplitz(c(4.0, 1.0, 0.25), c(1.0, 2.0, 3.0)), solve(Tmat, c(1.0, 2.0, 3.0)), tolerance = 1e-12)

  # Banded SPD, Sparse CSC, HDFE
  bands <- rbind(c(4.0, 4.0, 4.0), c(1.0, 1.0, 0.0))
  A_band <- matrix(c(4, 1, 0, 1, 4, 1, 0, 1, 4), 3L, 3L)
  expect_equal(so_solve_banded_spd(bands, c(1.0, 2.0, 3.0)), solve(A_band, c(1.0, 2.0, 3.0)), tolerance = 1e-12)
  expect_equal(so_banded_spd_trace_ainv_b(bands, bands), 3.0, tolerance = 1e-12)

  # 3x3 tridiagonal CSC (0-based col_ptr and row_idx)
  col_ptr <- c(0L, 2L, 5L, 7L)
  row_idx <- c(0L, 1L, 0L, 1L, 2L, 1L, 2L)
  vals <- c(4.0, 1.0, 1.0, 4.0, 1.0, 1.0, 4.0)
  rhs3 <- c(1.0, 2.0, 3.0)
  expect_equal(so_sparse_csc_spmv(3L, 3L, col_ptr, row_idx, vals, rhs3), as.numeric(A_band %*% rhs3), tolerance = 1e-12)
  expect_equal(so_sparse_csc_solve_spd_cg(3L, 3L, col_ptr, row_idx, vals, rhs3), solve(A_band, rhs3), tolerance = 1e-9)
  expect_equal(so_sparse_csc_solve_spd_cholesky(3L, 3L, col_ptr, row_idx, vals, rhs3), solve(A_band, rhs3), tolerance = 1e-12)

  hd <- so_hdfe_demean(c(1.0, 3.0, 10.0, 14.0), list(c(1L, 1L, 2L, 2L)))
  expect_equal(as.numeric(hd$demeaned), c(-1.0, 1.0, -2.0, 2.0), tolerance = 1e-11)
  expect_equal(hd$absorbed_dof, 2L)
})

test_that("so-optim Phase-2 solvers converge accurately on smooth, NLS, proximal & Gram problems", {
  # Golden section min
  gs <- so_golden_section_min(function(x) (x - 2.3)^2 + 1.0, 0.0, 5.0)
  expect_equal(gs$minimum, 2.3, tolerance = 1e-7)

  # Powell, BFGS, L-BFGS, Trust-Region Newton-CG
  quad_fn <- function(x) 0.5 * ((x[1L] - 2.0)^2 + 3.0 * (x[2L] + 1.0)^2)
  quad_gr <- function(x) c(x[1L] - 2.0, 3.0 * (x[2L] + 1.0))
  quad_hvp <- function(x, v) c(v[1L], 3.0 * v[2L])

  expect_equal(so_powell(c(0.0, 0.0), quad_fn)$par, c(2.0, -1.0), tolerance = 1e-6)
  bf <- so_bfgs(c(0.0, 0.0), quad_fn, gr = quad_gr)
  expect_true(bf$converged)
  expect_equal(bf$par, c(2.0, -1.0), tolerance = 1e-7)
  lb <- so_lbfgs(c(0.0, 0.0), quad_fn, gr = quad_gr)
  expect_true(lb$converged)
  expect_equal(lb$par, c(2.0, -1.0), tolerance = 1e-7)
  tr <- so_trust_region_ncg(c(0.0, 0.0), quad_fn, gr = quad_gr, hvp = quad_hvp)
  expect_true(tr$converged)
  expect_equal(tr$par, c(2.0, -1.0), tolerance = 1e-7)

  # Levenberg-Marquardt nonlinear least squares
  t_grid <- seq(0.0, 2.0, length.out = 10L)
  y_obs <- 2.5 * exp(-0.8 * t_grid)
  res_fn <- function(p) p[1L] * exp(-p[2L] * t_grid) - y_obs
  lm_fit <- so_levenberg_marquardt(c(1.0, 0.2), res_fn)
  expect_true(lm_fit$converged)
  expect_equal(lm_fit$par, c(2.5, 0.8), tolerance = 1e-6)

  # FISTA with simplex projection prox
  fi <- so_fista(
    c(0.5, 0.5),
    fn = function(x) 0.5 * sum((x - c(0.8, 0.2))^2),
    prox = function(v, step) so_project_simplex(v, 1.0),
    gr = function(x) x - c(0.8, 0.2),
    step_size = 0.5
  )
  expect_true(fi$converged)
  expect_equal(fi$par, c(0.8, 0.2), tolerance = 1e-6)

  # Box-simplex projection
  pbs <- so_project_box_simplex(c(0.9, 0.5, -0.2), lb = c(0.1, 0.1, 0.1), ub = c(0.6, 0.6, 0.6), target_sum = 1.0)
  expect_equal(sum(pbs), 1.0, tolerance = 1e-12)
  expect_true(all(pbs >= 0.1 - 1e-12 & pbs <= 0.6 + 1e-12))

  # ElasticNet lambda_max, path, Gram CD, Gram path, and NN Gram Ridge active set
  set.seed(123)
  X <- matrix(rnorm(60L), nrow = 20L, ncol = 3L)
  y <- as.numeric(1.0 + X %*% c(2.0, 0.0, -1.5))
  lmax <- so_compute_lambda_max(X, y, alpha = 1.0)
  expect_true(is.finite(lmax) && lmax > 0)
  lams <- c(lmax, 0.5 * lmax, 0.1 * lmax)
  ep <- so_elastic_net_path(X, y, lams, alpha = 1.0)
  expect_equal(dim(ep$coefs), c(3L, 3L))
  expect_true(all(ep$converged))

  Xc <- scale(X, center = TRUE, scale = FALSE)
  yc <- y - mean(y)
  G <- crossprod(Xc)
  cvec <- as.numeric(crossprod(Xc, yc))
  gcd <- so_elastic_net_gram_cd(
    G, cvec, n = 20L, lambda = 0.1 * lmax, alpha = 1.0,
    x_mean = colMeans(X), y_mean = mean(y)
  )
  expect_true(gcd$converged)
  expect_equal(gcd$coef, as.numeric(ep$coefs[3L, ]), tolerance = 1e-6)
  gp <- so_elastic_net_gram_path(
    G, cvec, n = 20L, lambdas = lams, alpha = 1.0,
    x_mean = colMeans(X), y_mean = mean(y)
  )
  expect_equal(gp$coefs, ep$coefs, tolerance = 1e-6)

  nn_g <- so_nn_gram_ridge_active_set(crossprod(X), as.numeric(crossprod(X, y)), n = 20L, lambda = 0.1)
  expect_true(all(nn_g >= -1e-12))
})
