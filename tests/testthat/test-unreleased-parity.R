# Tests for unreleased 0.7.0 Tier-A R parity bindings & options:
# - so_norm_ppf / so$special$ndtri (norm_ppf_slice)
# - so_shrink_off_diagonal, so_sym_eig_participation_ratio, LowRankPlusDiag vector diag
# - so_solve_woodbury_admm_qp & so_solve_log_barrier_qp
# - so_r2_oos
# - so_cscv_overfitting_test
# - PcaConfig (center, zero_pad_rank_deficient) & VcovKind::HAC small_sample_correction

test_that("so_norm_ppf and so$special$ndtri match stats::qnorm across blocks and preserve NA/NaN", {
  # > 64 elements to exercise the 64-element block SIMD fast path + tail remainder
  p_grid <- c(
    1e-12, 1e-8, 1e-4,
    seq(0.01, 0.99, length.out = 140L),
    1 - 1e-4, 1 - 1e-8, 1 - 1e-12
  )
  res <- so_norm_ppf(p_grid)
  ref <- stats::qnorm(p_grid)
  expect_equal(res, ref, tolerance = 1e-13)
  expect_identical(so$special$norm_ppf(p_grid), res)
  expect_identical(so$special$ndtri(p_grid), res)

  # Scalar length-1 fast path and empty length-0 input
  expect_equal(so_norm_ppf(0.975), stats::qnorm(0.975), tolerance = 1e-14)
  expect_length(so_norm_ppf(numeric(0)), 0L)

  # Boundary values and NA_real_ vs NaN payload preservation
  edge <- c(0.0, 1.0, -0.1, 1.1, NA_real_, NaN, 0.5)
  out <- so_norm_ppf(edge)
  expect_identical(out[1L], -Inf)
  expect_identical(out[2L], Inf)
  expect_true(is.nan(out[3L]))
  expect_true(is.nan(out[4L]))
  expect_true(is.na(out[5L]) && !is.nan(out[5L]))
  expect_true(is.nan(out[6L]))
  expect_equal(out[7L], 0.0, tolerance = 1e-15)

  # Scalar NA_real_ vs NaN
  out_na <- so_norm_ppf(NA_real_)
  expect_true(is.na(out_na) && !is.nan(out_na))
  out_nan <- so_norm_ppf(NaN)
  expect_true(is.nan(out_nan))
})

test_that("so_shrink_off_diagonal, so_sym_eig_participation_ratio, and LowRankPlusDiag vector diag work", {
  # 1. so_shrink_off_diagonal
  m <- matrix(c(4.0, 1.2, -0.6, 1.2, 9.0, 2.4, -0.6, 2.4, 16.0), nrow = 3L)
  m_orig <- m + 0.0
  shrunk <- so_shrink_off_diagonal(m, 0.25)
  expected <- m
  expected[row(expected) != col(expected)] <- 0.75 * expected[row(expected) != col(expected)]
  expect_equal(shrunk, expected, tolerance = 1e-15)
  expect_identical(diag(shrunk), diag(m))
  expect_identical(m, m_orig) # Input matrix must never be mutated in place
  expect_equal(so$linalg$shrink_off_diagonal(m, 0.0), m, tolerance = 0.0)
  expect_equal(so_shrink_off_diagonal(m, 1.0), diag(diag(m)), tolerance = 0.0)

  # Error validation
  expect_error(so_shrink_off_diagonal(matrix(1:6, nrow = 2L), 0.5))
  expect_error(so_shrink_off_diagonal(m, -0.1))
  expect_error(so_shrink_off_diagonal(m, 1.1))
  expect_error(so_shrink_off_diagonal(m, NA_real_))
  expect_error(so_shrink_off_diagonal(m, Inf))
  m_bad <- m
  m_bad[1L, 2L] <- NA_real_
  expect_error(so_shrink_off_diagonal(m_bad, 0.2))
  m_bad[1L, 2L] <- NaN
  expect_error(so_shrink_off_diagonal(m_bad, 0.2))
  m_bad[1L, 2L] <- Inf
  expect_error(so_shrink_off_diagonal(m_bad, 0.2))

  # 2. so_sym_eig_participation_ratio & SymEig$participation_ratio
  expect_equal(so_sym_eig_participation_ratio(diag(5L)), 5.0, tolerance = 1e-14)
  u <- c(1.0, 2.0, -1.0)
  expect_equal(so_sym_eig_participation_ratio(tcrossprod(u)), 1.0, tolerance = 1e-13)
  d_mat <- diag(c(4.0, 2.0, 0.0))
  pr_expected <- (4.0 + 2.0)^2 / (4.0^2 + 2.0^2)
  expect_equal(so_sym_eig_participation_ratio(d_mat), pr_expected, tolerance = 1e-14)
  expect_equal(so$linalg$sym_eig_participation_ratio(d_mat), pr_expected, tolerance = 1e-14)
  expect_equal(so_sym_eig(d_mat)$participation_ratio, pr_expected, tolerance = 1e-14)
  expect_equal(so_sym_eig_participation_ratio(-diag(3L)), 0.0, tolerance = 1e-15)
  # Dyadic scale invariance
  expect_equal(
    so_sym_eig_participation_ratio(d_mat * 2^80),
    pr_expected,
    tolerance = 1e-14
  )
  expect_error(so_sym_eig_participation_ratio(m_bad))

  # 3. LowRankPlusDiag with coordinate-wise diagonal vector
  B <- matrix(c(1.0, -0.5, 0.2, 0.4, 0.8, -0.3, 0.7, 0.1), nrow = 2L, ncol = 4L)
  d_vec <- c(0.5, 1.5, 2.5, 3.5)
  v <- c(1.0, -2.0, 0.5, 3.0)
  alpha <- 2.25
  H_dense <- alpha * crossprod(B) + diag(d_vec)
  expect_equal(
    so_low_rank_plus_diag_matvec(alpha, B, d_vec, v),
    as.numeric(H_dense %*% v),
    tolerance = 1e-13
  )
  expect_equal(
    so_low_rank_plus_diag_quad_form(alpha, B, d_vec, v),
    as.numeric(crossprod(v, H_dense %*% v)),
    tolerance = 1e-13
  )
  # Scalar diagonal backward compatibility
  H_scalar <- alpha * crossprod(B) + 1.5 * diag(4L)
  expect_equal(
    so$linalg$low_rank_plus_diag_matvec(alpha, B, 1.5, v),
    as.numeric(H_scalar %*% v),
    tolerance = 1e-13
  )
  expect_error(so_low_rank_plus_diag_matvec(alpha, B, c(1.0, 2.0), v))
  expect_error(so_low_rank_plus_diag_matvec(alpha, B, c(1.0, NA_real_, 2.0, 3.0), v))
})

test_that("so_solve_woodbury_admm_qp matches exact QP, L1 KKT, warm-start, and error guards", {
  # 1. Low-rank-plus-diagonal QP with box & simplex equality band vs so_solve_qp
  diag_q <- c(0.4, 0.6, 0.8, 1.0)
  B <- matrix(c(0.5, -0.2, 0.3, 0.4, -0.1, 0.6, 0.2, -0.5), nrow = 2L, ncol = 4L)
  gamma <- 1.5
  c_vec <- c(-0.8, -0.3, -1.1, -0.2)
  H_full <- diag(diag_q) + gamma * crossprod(B)
  A_eq <- matrix(1.0, nrow = 1L, ncol = 4L)

  admm <- so_solve_woodbury_admm_qp(
    diag_q = diag_q,
    c = c_vec,
    low_rank_b = B,
    gamma = gamma,
    lb = 0.0,
    ub = 0.6,
    a_mat = A_eq,
    a_lo = 1.0,
    a_hi = 1.0,
    tol = 1e-9
  )
  G_box <- rbind(-diag(4L), diag(4L))
  h_box <- c(rep(0.0, 4L), rep(0.6, 4L))
  ipm <- so_solve_qp(H_full, c_vec, A = A_eq, b = 1.0, G = G_box, h = h_box, tol = 1e-11)

  expect_true(admm$converged)
  expect_identical(admm$status, "converged")
  expect_equal(admm$x, ipm$x, tolerance = 1e-6)
  expect_equal(admm$objective, ipm$objective, tolerance = 1e-6)
  expect_lt(admm$max_constraint_violation, 1e-7)
  expect_true(is.list(admm$warm_start))

  # Warm-start reuse converges to the same optimum cleanly
  admm_ws <- so$optim$solve_woodbury_admm_qp(
    diag_q = diag_q,
    c = c_vec,
    low_rank_b = B,
    gamma = gamma,
    lb = 0.0,
    ub = 0.6,
    a_mat = A_eq,
    a_lo = 1.0,
    a_hi = 1.0,
    tol = 1e-9,
    warm_start = admm$warm_start
  )
  expect_true(admm_ws$converged)
  expect_equal(admm_ws$x, admm$x, tolerance = 1e-7)
  expect_lte(admm_ws$iterations, admm$iterations)

  # 2. Separable L1 center regularization (analytical soft-thresholding for diagonal Q)
  # min 0.5 * sum(d_i * x_i^2) + sum(c_i * x_i) + sum(lam_i * |x_i - x0_i|)
  d_sep <- c(2.0, 2.0, 2.0)
  c_sep <- c(-4.0, -0.5, 3.0)
  x0 <- c(0.5, 0.0, -0.2)
  lam <- c(0.5, 1.0, 0.2)
  res_l1 <- so_solve_woodbury_admm_qp(
    diag_q = d_sep,
    c = c_sep,
    l1_weight = lam,
    l1_center = x0,
    tol = 1e-10
  )
  expect_true(res_l1$converged)
  # Check subgradient KKT at solution: g_i = d_i * x_i + c_i
  g <- d_sep * res_l1$x + c_sep
  for (i in seq_along(d_sep)) {
    if (res_l1$x[i] > x0[i] + 1e-6) {
      expect_equal(g[i] + lam[i], 0.0, tolerance = 1e-6)
    } else if (res_l1$x[i] < x0[i] - 1e-6) {
      expect_equal(g[i] - lam[i], 0.0, tolerance = 1e-6)
    } else {
      expect_lte(abs(g[i]), lam[i] + 1e-6)
    }
  }

  # 3. Primal-infeasible detection (sum(x) = 3 with 0 <= x_i <= 0.5 for n = 4)
  infeas <- so_solve_woodbury_admm_qp(
    diag_q = rep(1.0, 4L),
    c = rep(0.0, 4L),
    lb = 0.0,
    ub = 0.5,
    a_mat = A_eq,
    a_lo = 3.0,
    a_hi = 3.0
  )
  expect_false(infeas$converged)
  expect_identical(infeas$status, "primal_infeasible")

  # 4. NA / NaN / Inf / contract validation
  expect_error(so_solve_woodbury_admm_qp(c(1.0, NA_real_), c(0.0, 0.0)))
  expect_error(so_solve_woodbury_admm_qp(c(1.0, 1.0), c(0.0, Inf)))
  expect_error(so_solve_woodbury_admm_qp(c(1.0, 1.0), c(0.0, 0.0), lb = c(0.0, NA_real_)))
  expect_error(so_solve_woodbury_admm_qp(c(1.0, 1.0), c(0.0, 0.0), a_lo = 1.0))
})

test_that("so_solve_log_barrier_qp satisfies exact KKT, CCD fallback, scale invariance, and guards", {
  Q <- matrix(
    c(
      1.0, 0.3, 0.1,
      0.3, 2.0, 0.4,
      0.1, 0.4, 3.0
    ),
    nrow = 3L
  )
  b <- c(0.2, 0.3, 0.5)
  res <- so_solve_log_barrier_qp(Q, b, tol = 1e-12)
  expect_true(res$converged)
  expect_identical(res$status, "converged")
  expect_true(all(res$y > 0.0))
  expect_equal(sum(res$weights), 1.0, tolerance = 1e-14)
  expect_equal(res$weights, res$y / sum(res$y), tolerance = 1e-14)

  # First-order KKT: y_i * (Q y)_i == b_i and normalized contributions == b / sum(b)
  qy <- as.numeric(Q %*% res$y)
  expect_equal(res$y * qy, b, tolerance = 1e-11)
  expect_equal(res$contributions, b / sum(b), tolerance = 1e-11)
  expect_lt(res$max_kkt_error, 1e-11)

  # CCD fallback mode (max_newton_iter = 0L) matches Newton solution
  res_ccd <- so$optim$solve_log_barrier_qp(
    Q, b, tol = 1e-10, max_newton_iter = 0L, max_ccd_iter = 5000L
  )
  expect_true(res_ccd$converged)
  expect_true(res_ccd$used_ccd_fallback)
  expect_equal(res_ccd$y, res$y, tolerance = 1e-8)
  expect_equal(res_ccd$weights, res$weights, tolerance = 1e-9)

  # Dyadic scale invariance of simplex weights & contributions
  res_scaled <- so_solve_log_barrier_qp(Q * 2^80, b, tol = 1e-12)
  expect_true(res_scaled$converged)
  expect_equal(res_scaled$weights, res$weights, tolerance = 1e-12)
  expect_equal(res_scaled$contributions, res$contributions, tolerance = 1e-12)

  # Validation guards
  expect_error(so_solve_log_barrier_qp(Q, c(0.5, 0.0, 0.5)))
  expect_error(so_solve_log_barrier_qp(Q, c(0.5, -0.1, 0.5)))
  expect_error(so_solve_log_barrier_qp(Q, c(0.5, NA_real_, 0.5)))
  Q_asym <- Q
  Q_asym[1L, 2L] <- 0.9
  expect_error(so_solve_log_barrier_qp(Q_asym, b))
  Q_bad <- Q
  Q_bad[2L, 2L] <- Inf
  expect_error(so_solve_log_barrier_qp(Q_bad, b))
})

test_that("so_r2_oos matches exact mean & zero benchmarks and rejects non-finite/degenerate inputs", {
  y_true <- c(1.2, -0.5, 2.3, 0.8, -1.1, 3.0)
  y_pred <- c(1.0, -0.3, 2.1, 0.9, -0.8, 2.7)

  sse <- sum((y_true - y_pred)^2)
  ref_mean <- 1.0 - sse / sum((y_true - mean(y_true))^2)
  ref_zero <- 1.0 - sse / sum(y_true^2)

  expect_equal(so_r2_oos(y_true, y_pred), ref_mean, tolerance = 1e-14)
  expect_equal(so$stats$r2_oos(y_true, y_pred, zero_benchmark = TRUE), ref_zero, tolerance = 1e-14)

  # Exact benchmark identities
  expect_equal(so_r2_oos(y_true, y_true), 1.0, tolerance = 1e-15)
  expect_equal(so_r2_oos(y_true, rep(mean(y_true), length(y_true))), 0.0, tolerance = 1e-14)
  expect_equal(
    so_r2_oos(y_true, rep(0.0, length(y_true)), zero_benchmark = TRUE),
    0.0,
    tolerance = 1e-14
  )

  # Extreme scale & large constant shift stability (exact binary-representable values)
  expect_equal(so_r2_oos(y_true * 1e100, y_pred * 1e100), ref_mean, tolerance = 1e-13)
  expect_equal(so_r2_oos(y_true * 1e-100, y_pred * 1e-100), ref_mean, tolerance = 1e-13)
  yi_true <- c(1.0, -1.0, 2.0, 0.0, -2.0, 3.0)
  yi_pred <- c(1.0, -0.5, 2.0, 0.5, -1.5, 2.5)
  ref_int <- 1.0 - sum((yi_true - yi_pred)^2) / sum((yi_true - mean(yi_true))^2)
  expect_equal(so_r2_oos(yi_true + 2^30, yi_pred + 2^30), ref_int, tolerance = 1e-13)

  # Strict rejection of NA, NaN, ±Inf, degenerate benchmarks, length mismatch
  expect_error(so_r2_oos(c(1.0, NA_real_, 2.0), c(1.0, 1.0, 2.0)))
  expect_error(so_r2_oos(c(1.0, NaN, 2.0), c(1.0, 1.0, 2.0)))
  expect_error(so_r2_oos(c(1.0, 2.0, 3.0), c(1.0, Inf, 3.0)))
  expect_error(so_r2_oos(c(5.0, 5.0, 5.0), c(4.0, 5.0, 6.0)))
  expect_error(so_r2_oos(c(0.0, 0.0, 0.0), c(0.1, 0.2, 0.3), zero_benchmark = TRUE))
  expect_error(so_r2_oos(c(1.0), c(1.0)))
  expect_error(so_r2_oos(c(1.0, 2.0), c(1.0, 2.0, 3.0)))
})

test_that("so_cscv_overfitting_test computes exact splits, 1-based indices, studentized metric, and subsampling", {
  # Construct 24 x 4 score matrix where column 3 strictly dominates on every block
  set.seed(101)
  n_obs <- 24L
  scores <- matrix(rnorm(n_obs * 4L, mean = 0.0, sd = 0.2), nrow = n_obs, ncol = 4L)
  scores[, 3L] <- scores[, 3L] + 5.0

  res <- so_cscv_overfitting_test(scores, n_blocks = 4L, metric = "mean")
  expect_s3_class(res, "so_cscv")
  expect_identical(res$n_combinations, 6L) # choose(4, 2)
  expect_identical(res$n_blocks, 4L)
  expect_identical(res$block_len, 6L)
  expect_identical(res$n_obs, n_obs)
  expect_identical(res$n_models, 4L)
  expect_false(res$subsampled)
  expect_equal(res$p_overfit, 0.0, tolerance = 1e-15)
  # 1-based winning column index must be 3L across all 6 balanced splits
  expect_identical(res$selected_models, rep(3L, 6L))
  expect_length(res$logits, 6L)
  expect_length(res$relative_ranks, 6L)

  # Studentized metric with ddof = 1 and ddof = 0
  res_stud <- so$tsa$cscv_overfitting_test(
    scores, n_blocks = 4L, metric = "studentized", ddof = 1L, oos_threshold = 1.0
  )
  expect_equal(res_stud$p_overfit, 0.0, tolerance = 1e-15)
  expect_equal(res_stud$prob_oos_below_threshold, 0.0, tolerance = 1e-15)
  expect_identical(res_stud$selected_models, rep(3L, 6L))

  # Deterministic subsampling when choose(S, S/2) > max_combinations
  scores_sub <- matrix(rnorm(32L * 3L), nrow = 32L, ncol = 3L)
  sub1 <- so_cscv_overfitting_test(
    scores_sub, n_blocks = 8L, max_combinations = 20L, seed = 77L
  )
  sub2 <- so_cscv_overfitting_test(
    scores_sub, n_blocks = 8L, max_combinations = 20L, seed = 77L
  )
  expect_true(sub1$subsampled)
  expect_identical(sub1$n_combinations, 20L)
  expect_true(all(sub1$selected_models >= 1L & sub1$selected_models <= 3L))
  expect_identical(sub1$logits, sub2$logits)
  expect_identical(sub1$selected_models, sub2$selected_models)

  # Validation guards
  expect_error(so_cscv_overfitting_test(scores, n_blocks = 3L)) # odd n_blocks
  expect_error(so_cscv_overfitting_test(scores, n_blocks = 10L)) # 24 not divisible by 10
  expect_error(so_cscv_overfitting_test(scores[, 1L, drop = FALSE], n_blocks = 4L))
  bad_scores <- scores
  bad_scores[5L, 2L] <- NA_real_
  expect_error(so_cscv_overfitting_test(bad_scores, n_blocks = 4L))
  bad_scores[5L, 2L] <- Inf
  expect_error(so_cscv_overfitting_test(bad_scores, n_blocks = 4L))
})

test_that("PcaConfig options (center, zero_pad_rank_deficient) and VcovKind::HAC small_sample_correction work", {
  # 1. PCA with center = FALSE, standardize = TRUE matches stats::prcomp(..., center = FALSE, scale. = TRUE)
  set.seed(202)
  x <- matrix(rnorm(40L, mean = 3.0, sd = 2.0), nrow = 10L, ncol = 4L)
  p_nc <- so_pca(x, center = FALSE, standardize = TRUE)
  ref_nc <- stats::prcomp(x, center = FALSE, scale. = TRUE)
  expect_false(p_nc$centered)
  expect_true(p_nc$standardized)
  expect_equal(p_nc$sdev, ref_nc$sdev, tolerance = 1e-11)
  expect_equal(unname(abs(p_nc$rotation)), abs(unname(ref_nc$rotation)), tolerance = 1e-10)
  expect_equal(unname(p_nc$.handle$inverse_transform(p_nc$scores)), x, tolerance = 1e-10)

  # 2. PCA with zero_pad_rank_deficient = TRUE when n < p
  x_wide <- matrix(rnorm(15L), nrow = 3L, ncol = 5L)
  expect_error(so_pca(x_wide, n_components = 4L, zero_pad_rank_deficient = FALSE))
  p_pad <- so_pca(x_wide, n_components = 4L, zero_pad_rank_deficient = TRUE)
  expect_identical(p_pad$n_components, 4L)
  expect_length(p_pad$singular_values, 4L)
  expect_equal(p_pad$singular_values[4L], 0.0, tolerance = 1e-14)
  expect_equal(p_pad$explained_variance[4L], 0.0, tolerance = 1e-14)
  expect_equal(ncol(p_pad$scores), 4L)
  expect_equal(ncol(p_pad$rotation), 4L)

  # 3. VcovKind::HAC small_sample_correction = FALSE (default) vs TRUE scales by n / df_resid
  set.seed(303)
  n <- 30L
  df <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  df$y <- 1.0 + 2.0 * df$x1 - 0.5 * df$x2 + as.numeric(stats::arima.sim(list(ar = 0.5), n = n))
  p <- 3L
  scale_ratio <- n / (n - p)

  fit_default <- so_ols(y ~ x1 + x2, data = df, vcov = "HAC", lags = 2L)
  fit_false <- so_ols(y ~ x1 + x2, data = df, vcov = "HAC", lags = 2L, small_sample_correction = FALSE)
  fit_true <- so_ols(y ~ x1 + x2, data = df, vcov = "HAC", lags = 2L, small_sample_correction = TRUE)

  v_def <- vcov(fit_default)
  v_false <- vcov(fit_false)
  v_true <- vcov(fit_true)
  expect_equal(v_def, v_false, tolerance = 1e-15)
  expect_equal(v_true, v_false * scale_ratio, tolerance = 1e-13)

  # S3 vcov() override on OLS fit
  expect_equal(
    vcov(fit_default, type = "HAC", lags = 2L, small_sample_correction = TRUE),
    v_true,
    tolerance = 1e-13
  )

  # Direct sandwich helper & GLM
  X_mat <- cbind(1.0, df$x1, df$x2)
  res_vec <- residuals(fit_default)
  sw_def <- so_compute_sandwich_vcov(X_mat, res_vec, vcov = "HAC", lags = 2L)
  sw_true <- so_compute_sandwich_vcov(
    X_mat, res_vec, vcov = "HAC", lags = 2L, small_sample_correction = TRUE
  )
  expect_equal(unname(sw_def), unname(v_false), tolerance = 1e-13)
  expect_equal(sw_true, sw_def * scale_ratio, tolerance = 1e-13)

  g_def <- so_glm(y ~ x1 + x2, data = df, family = "gaussian", vcov = "HAC")
  g_true <- so_glm(
    y ~ x1 + x2, data = df, family = "gaussian", vcov = "HAC", small_sample_correction = TRUE
  )
  expect_equal(vcov(g_true), vcov(g_def) * scale_ratio, tolerance = 1e-12)

  # Explicit NA_logical_ rejection
  expect_error(so_ols(y ~ x1 + x2, data = df, vcov = "HAC", small_sample_correction = NA))
})
