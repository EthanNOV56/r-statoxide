eight_row_df <- function() {
  t <- c(0, 1, 0, 1, 0, 1, 0, 1)
  y7 <- c(4, 5, 8, 9, 6, 10, 10, 12)
  late <- c(2, 4, 6, 5, 4, 9, 4, 6)
  data.frame(
    id = c(41L, 9L, 70L, 18L, 23L, 88L, 4L, 55L),
    site = c(8L, 8L, 2L, 2L, 7L, 7L, 3L, 3L),
    t = t,
    y7 = y7,
    late = late,
    y30 = y7 + late,
    control = t == 0,
    treated = t == 1
  )
}

infer_var <- function(est, vcov) {
  out <- so$infer$infer(est, vcov = vcov)
  expect_equal(out$status, "ok")
  out$std_error^2
}

cov_polar <- function(a, b, vcov) {
  0.5 * (infer_var(a + b, vcov) - infer_var(a, vcov) - infer_var(b, vcov))
}

test_that("8-row lift fixture reproduces exact HC0/CR0 variances, joint cov, and survives source drop", {
  build_handles <- function() {
    df <- eight_row_df()
    s <- so$infer$sample(df, unit = "id", cluster = "site")
    a <- so$infer$ols(s, y7 ~ t, term = "t")
    b <- so$infer$ols(s, y30 ~ t, term = "t")
    direct_late <- so$infer$ols(s, late ~ t, term = "t")
    m_ctrl <- so$infer$mean(s, "late", where = "control")
    m_trt <- so$infer$mean(s, "late", where = "treated")

    expect_equal(a$.handle$value(), 2.0, tolerance = 1e-12)
    expect_equal(b$.handle$value(), 4.0, tolerance = 1e-12)
    expect_equal(m_ctrl$.handle$value(), 4.0, tolerance = 1e-12)

    expect_equal(infer_var(a, "hc0"), 46 / 16, tolerance = 1e-12)
    expect_equal(infer_var(b, "hc0"), 106 / 16, tolerance = 1e-12)
    expect_equal(infer_var(m_ctrl, "hc0"), 8 / 16, tolerance = 1e-12)
    expect_equal(cov_polar(a, b, "hc0"), 65 / 16, tolerance = 1e-12)
    expect_equal(cov_polar(a, m_ctrl, "hc0"), -8 / 16, tolerance = 1e-12)
    expect_equal(cov_polar(b, m_ctrl, "hc0"), -16 / 16, tolerance = 1e-12)

    expect_equal(infer_var(a, "cr0"), 6 / 16, tolerance = 1e-12)
    expect_equal(infer_var(b, "cr0"), 42 / 16, tolerance = 1e-12)
    expect_equal(infer_var(m_ctrl, "cr0"), 8 / 16, tolerance = 1e-12)
    expect_equal(cov_polar(a, b, "cr0"), 15 / 16, tolerance = 1e-12)
    expect_equal(cov_polar(a, m_ctrl, "cr0"), 0.0, tolerance = 1e-12)
    expect_equal(cov_polar(b, m_ctrl, "cr0"), -6 / 16, tolerance = 1e-12)

    delta <- b - a
    lift <- delta / m_ctrl
    list(lift = lift, delta = delta, direct_late = direct_late, m_ctrl = m_ctrl, m_trt = m_trt)
  }

  res <- build_handles()
  gc() # Source data.frame and sample wrapper have been dropped.

  hc0 <- so$infer$infer(res$lift, vcov = "hc0", alpha = 0.05)
  cr0 <- so$infer$infer(res$lift, vcov = "cr0", alpha = 0.05)
  audit <- so$infer$explain(res$lift, vcov = "cr0")

  expect_s3_class(hc0, "so_infer_result")
  expect_s3_class(audit, "so_infer_explanation")
  expect_equal(hc0$status, "ok")
  expect_equal(cr0$status, "ok")
  expect_equal(hc0$estimate, 0.5, tolerance = 1e-12)
  expect_equal(cr0$estimate, 0.5, tolerance = 1e-12)
  expect_equal(hc0$std_error^2, 1 / 8, tolerance = 1e-12)
  expect_equal(cr0$std_error^2, 13 / 128, tolerance = 1e-12)
  expect_false(hc0$ci_resolution_loss)
  expect_false(hc0$p_value_underflow)
  expect_equal(hc0$conf_int$upper - hc0$conf_int$lower, 2 * hc0$half_width, tolerance = 1e-14)

  expect_equal(audit$n_root, 8L)
  expect_equal(audit$union_support_len, 8L)
  expect_equal(audit$union_active_clusters, 4L)
  expect_length(audit$leaves, 3L)
  expect_length(audit$denominator_checks, 1L)
  expect_true(audit$denominator_checks[[1L]]$stable)

  expect_equal(infer_var(res$delta, "hc0"), 11 / 8, tolerance = 1e-12)
  expect_equal(infer_var(res$delta, "cr0"), 9 / 8, tolerance = 1e-12)
  expect_equal(infer_var(res$direct_late, "hc0"), 11 / 8, tolerance = 1e-12)
  expect_equal(infer_var(res$direct_late, "cr0"), 9 / 8, tolerance = 1e-12)
  expect_equal(cov_polar(res$m_ctrl, res$m_trt, "hc0"), 0.0, tolerance = 1e-12)
  expect_equal(cov_polar(res$m_ctrl, res$m_trt, "cr0"), 1 / 8, tolerance = 1e-12)
})

test_that("partial-overlap shuffled subsets, 1-based ols_xy, and verify_table_ids guard work", {
  df <- eight_row_df()
  s <- so$infer$sample(df, unit = "id", cluster = "site")

  df_a <- df[1:6, , drop = FALSE]
  s_a <- so$infer$select(s, df_a$id, data = df_a)
  u <- so$infer$ols(s_a, y7 ~ t, term = "t")

  perm7 <- c(8L, 3L, 1L, 6L, 7L, 4L, 5L)
  keep <- c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE)
  kept_idx <- perm7[keep]
  s_b <- so$infer$filter(so$infer$select(s, df$id[perm7]), keep)
  df_b <- df[kept_idx, , drop = FALSE]

  v_parent <- so$infer$ols(s_b, y30 ~ t + y7, term = "t")
  v_explicit <- so$infer$ols(s_b, y30 ~ t + y7, term = "t", data = df_b)

  # 1-based column index 2 corresponds to predictor `t` in [1, t, y7].
  x_b <- cbind(1, df_b$t, df_b$y7)
  v_xy <- so$infer$ols_xy(s_b, x_b, df_b$y30, term_index = 2L)

  for (v in list(v_parent, v_explicit, v_xy)) {
    expect_equal(v$.handle$value(), 221 / 114, tolerance = 1e-12)
    expect_equal(infer_var(v, "hc0"), 61932271 / 28149336, tolerance = 1e-12)
    expect_equal(infer_var(v, "cr0"), 83914903 / 28149336, tolerance = 1e-12)
  }

  diff <- v_explicit - u
  expect_equal(diff$.handle$value(), -7 / 114, tolerance = 1e-12)
  expect_equal(infer_var(diff, "hc0"), 97087895 / 28149336, tolerance = 1e-12)
  expect_equal(infer_var(diff, "cr0"), 42723359 / 28149336, tolerance = 1e-12)

  # Swapped IDs in `data` rejected by verify_table_ids before fitting.
  df_wrong <- df_b
  df_wrong$id[1:2] <- df_wrong$id[2:1]
  expect_error(so$infer$ols(s_b, y30 ~ t + y7, term = "t", data = df_wrong))

  # 0-based or non-positive term_index rejected explicitly in R.
  expect_error(so$infer$ols_xy(s_b, x_b, df_b$y30, term_index = 0L))
  expect_error(so$infer$ols_xy(s_b, x_b, df_b$y30, term_index = -1L))
})

test_that("q = 2^-53 fixture preserves two-part z=8, CI, half_width, and diagnostics verbatim", {
  q <- 2^(-53)
  ids <- seq_len(128L)
  clusters <- (ids - 1L) %/% 2L
  x <- rep(c(0.875, 1.125, 0.875, 1.125 + 4 * q), 32L)
  y <- rep(c(0.875, 1.125, 0.875, 1.125), 32L)
  df <- data.frame(id = ids, g = clusters, x = x, y = y, d = x - y)

  s <- so$infer$sample(df, unit = "id", cluster = "g")
  mx <- so$infer$mean(s, "x")
  my <- so$infer$mean(s, "y")
  md <- so$infer$mean(s, "d")

  out_cr <- so$infer$infer(mx, vcov = "cr0", alpha = 0.05, null = 1.0)
  exp_cr <- so$infer$explain(mx, vcov = "cr0", alpha = 0.05, null = 1.0)
  expect_equal(out_cr$status, "ok")
  expect_identical(out_cr$estimate, 1.0)
  expect_identical(out_cr$null, 1.0)
  expect_equal(out_cr$std_error, q / 8, tolerance = 1e-28)
  expect_equal(out_cr$statistic, 8.0, tolerance = 1e-12)
  expect_equal(out_cr$p_value, 1.2441921148543513e-15, tolerance = 1e-26)
  expect_identical(out_cr$conf_int$lower, 1.0)
  expect_identical(out_cr$conf_int$upper, 1.0 + 2^(-52))
  expect_false(out_cr$ci_resolution_loss)
  expect_true(is.numeric(out_cr$half_width) && out_cr$half_width > 0)
  expect_true(any(grepl("two-part center", out_cr$diagnostics, fixed = TRUE)))
  expect_true(any(grepl("two-part center", exp_cr$diagnostics, fixed = TRUE)))

  # Ordinary HC0 control has |z| < 1e-12 and no spurious low-limb warning.
  out_hc <- so$infer$infer(mx, vcov = "hc0", alpha = 0.05, null = 1.0)
  expect_equal(out_hc$status, "ok")
  expect_lt(abs(out_hc$statistic), 1e-12)
  expect_false(any(grepl("two-part center", out_hc$diagnostics, fixed = TRUE)))

  # Composed forms match direct mean(x - y).
  for (expr in list(md, mx - my, (md + 1) - 1)) {
    expect_identical(expr$.handle$value(), q)
    expect_equal(so$infer$infer(expr, vcov = "hc0")$statistic, sqrt(128 / 3), tolerance = 1e-12)
    expect_equal(so$infer$infer(expr, vcov = "cr0")$statistic, 8.0, tolerance = 1e-12)
  }
  for (expr in list(mx - 1, -(1 - mx))) {
    expect_identical(expr$.handle$value(), q)
    expect_equal(so$infer$infer(expr, vcov = "cr0")$statistic, 8.0, tolerance = 1e-12)
  }
})

test_that("S3 Ops, denominator stability, degeneracy, single-cluster arms, paired OLS, and failures match Rust", {
  df <- eight_row_df()
  s1 <- so$infer$sample(df, unit = "id", cluster = "site")
  s2 <- so$infer$sample(df, unit = "id", cluster = "site")
  a1 <- so$infer$ols(s1, y7 ~ t, term = "t")
  a2 <- so$infer$ols(s2, y7 ~ t, term = "t")
  m1 <- so$infer$mean(s1, "late", where = "control")

  # Mixed roots fail explicitly.
  expect_error(a1 - a2)

  # Unary & reverse scalar arithmetic.
  expect_equal((10 - a1)$.handle$value(), 8.0, tolerance = 1e-12)
  expect_equal((10 + a1)$.handle$value(), 12.0, tolerance = 1e-12)
  expect_equal((3 * a1)$.handle$value(), 6.0, tolerance = 1e-12)
  expect_equal((-a1)$.handle$value(), -2.0, tolerance = 1e-12)
  expect_equal((+a1)$.handle$value(), 2.0, tolerance = 1e-12)
  expect_equal((a1 / 2)$.handle$value(), 1.0, tolerance = 1e-12)
  inv_m <- 1 / m1
  expect_equal(inv_m$.handle$value(), 0.25, tolerance = 1e-12)
  expect_equal(infer_var(inv_m, "hc0"), (8 / 16) / (4^4), tolerance = 1e-12)

  # Exact cancellation -> Degenerate with NULL for absent fields.
  zero <- a1 - a1
  deg <- so$infer$infer(zero, vcov = "hc0")
  expect_equal(deg$status, "degenerate")
  expect_identical(deg$std_error, 0.0)
  expect_null(deg$conf_int)
  expect_null(deg$half_width)
  expect_null(deg$statistic)
  expect_null(deg$p_value)
  expect_null(deg$log_p_value)

  # Exact zero division, NA/NaN/Inf constants, logical constants, unsupported ops fail.
  expect_error(a1 / 0)
  expect_error(1 / zero)
  expect_error(a1 + NA_real_)
  expect_error(a1 + NaN)
  expect_error(a1 + TRUE)
  expect_error(a1^2)

  # Denominator crossing zero -> UnstableDenominator with NULL absent fields + cancellation priority.
  s4 <- so$infer$sample_from_ids(1:4, c(0L, 0L, 1L, 1L))
  x_leaf <- so$infer$mean_values(s4, c(1.25, 1.25, 1.25, 1.25))
  y_leaf <- so$infer$mean_values(s4, c(2.25, 2.25, 0.25, 0.25))
  ratio <- x_leaf / y_leaf
  expect_equal(so$infer$infer(ratio, vcov = "hc0", alpha = 0.05)$status, "ok")
  for (bad in list(
    so$infer$infer(ratio, vcov = "cr0", alpha = 0.05),
    so$infer$infer(ratio, vcov = "hc0", alpha = 0.01)
  )) {
    expect_equal(bad$status, "unstable_denominator")
    expect_null(bad$std_error)
    expect_null(bad$conf_int)
    expect_null(bad$statistic)
    expect_null(bad$p_value)
    expect_false(bad$denominator_checks[[1L]]$stable)
  }
  expect_equal(so$infer$infer(ratio - ratio, vcov = "cr0")$status, "unstable_denominator")
  expect_equal(so$infer$infer(0 * ratio, vcov = "cr0")$status, "unstable_denominator")

  # Single-cluster arm: HC0 ok (var = 10/9), CR0 fails on both OLS & mean diff.
  df_arm <- data.frame(
    id = 1:8,
    g = c(0L, 0L, 1L, 1L, 2L, 2L, 3L, 3L),
    t = c(0, 0, 1, 1, 1, 1, 1, 1),
    y = c(1, 3, 3, 5, 5, 7, 7, 9),
    ctrl = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE),
    trt = c(FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE)
  )
  s_arm <- so$infer$sample(df_arm, unit = "id", cluster = "g")
  ols_arm <- so$infer$ols(s_arm, y ~ t, term = "t")
  mean_arm <- so$infer$mean(s_arm, "y", where = "trt") - so$infer$mean(s_arm, "y", where = "ctrl")
  for (est in list(ols_arm, mean_arm)) {
    expect_equal(est$.handle$value(), 4.0, tolerance = 1e-12)
    expect_equal(infer_var(est, "hc0"), 10 / 9, tolerance = 1e-12)
    expect_error(so$infer$infer(est, vcov = "cr0"))
    expect_error(so$infer$explain(est, vcov = "cr0"))
  }

  # Paired binary OLS row-order CR0 invariance (n = 64).
  n <- 64L
  p_ids <- seq_len(n)
  p_g <- (p_ids - 1L) %/% 2L
  s_pair <- so$infer$sample_from_ids(p_ids, p_g)
  ord <- integer(n)
  t_rev <- numeric(n)
  y_rev <- numeric(n)
  for (pair in seq_len(n / 2L)) {
    i1 <- 2L * pair - 1L
    i2 <- 2L * pair
    ord[i1] <- i2
    ord[i2] <- i1
    t_rev[i1] <- 1.0
    t_rev[i2] <- 0.0
    y_rev[i1] <- pair + 2.0
    y_rev[i2] <- pair
  }
  s_rev <- so$infer$select(s_pair, ord)
  e_rev <- so$infer$ols_xy(s_rev, cbind(1, t_rev), y_rev, term_index = 2L)
  expect_equal(e_rev$.handle$value(), 2.0, tolerance = 1e-12)
  cr_rev <- so$infer$infer(e_rev, vcov = "cr0")
  expect_equal(cr_rev$status, "degenerate")
  expect_identical(cr_rev$std_error, 0.0)

  # Missing vcov, unsupported vcov, NA IDs, fractional IDs, non-logical where rejected.
  expect_error(so$infer$infer(a1))
  expect_error(so$infer$infer(a1, vcov = "hc1"))
  expect_error(so$infer$infer(a1, vcov = "ols"))
  expect_error(so$infer$sample_from_ids(c(1L, NA_integer_, 3L)))
  expect_error(so$infer$sample_from_ids(c(1.5, 2.0, 3.0)))
  expect_error(so$infer$mean(s1, "late", where = "t"))

  # Custom from_contributions composed with native OLS matches native ratio - OLS.
  x_bar <- mean(df$late)
  y_bar <- mean(df$y7)
  r_hat <- x_bar / y_bar
  signed <- (df$late - r_hat * df$y7) / (nrow(df) * y_bar)
  custom <- so$infer$from_contributions(s1, r_hat, signed, label = "custom_ratio")
  native <- so$infer$mean(s1, "late") / so$infer$mean(s1, "y7")
  for (v in c("hc0", "cr0")) {
    expect_equal(infer_var(custom - a1, v), infer_var(native - a1, v), tolerance = 1e-12)
  }

  # Same-leaf CR0 restriction precedence holds regardless of attachment order.
  r_base <- so$infer$from_contributions(s1, 1.0, rep(c(-0.25, 0.25), 4L), label = "same_leaf")
  r_struct <- r_base$.handle$with_cr0_restriction("structural single-cluster gap", 1L)
  r_num <- r_base$.handle$with_cr0_numerical_uncertainty("numerical rank ambiguity")
  comb_a <- structure(list(.handle = r_struct), class = "so_infer_estimate") +
    structure(list(.handle = r_num), class = "so_infer_estimate")
  comb_b <- structure(list(.handle = r_num), class = "so_infer_estimate") +
    structure(list(.handle = r_struct), class = "so_infer_estimate")
  for (comb in list(comb_a, comb_b)) {
    expect_equal(so$infer$infer(comb, vcov = "hc0")$status, "ok")
    expect_error(so$infer$infer(comb, vcov = "cr0"), "InsufficientObservations|structural")
    expect_error(so$infer$explain(comb, vcov = "cr0"), "InsufficientObservations|structural")
  }

  # ci_resolution_loss = TRUE passthrough when endpoints collapse in IEEE-754.
  huge <- so$infer$from_contributions(s4, 1e16, c(-1e-4, 1e-4, -1e-4, 1e-4), label = "huge")
  huge_inf <- so$infer$infer(huge, vcov = "hc0")
  expect_equal(huge_inf$status, "ok")
  expect_true(huge_inf$ci_resolution_loss)
  expect_identical(huge_inf$conf_int$lower, huge_inf$conf_int$upper)
  expect_gt(huge_inf$half_width, 0)

  # Exact double integer IDs (including > 2^31 within ±2^53) and out-of-range term_index guard.
  big_ids <- c(1099511627776, 1099511627777, 1099511627778, 1099511627779)
  s_big <- so$infer$sample(
    data.frame(id = big_ids, g = c(10, 10, 20, 20), y = c(1, 3, 5, 7)),
    unit = "id",
    cluster = "g"
  )
  expect_equal(so$infer$mean(s_big, "y")$.handle$value(), 4.0, tolerance = 1e-12)
  expect_error(so$infer$ols_xy(s_big, cbind(1, c(0, 1, 0, 1)), c(1, 3, 5, 7), term_index = 1e12))

  # Print methods handle ok, degenerate, and unstable_denominator without recomputation.
  expect_output(print(s1), "so_infer_sample")
  expect_output(print(a1), "so_infer_estimate")
  expect_output(print(so$infer$infer(a1, vcov = "hc0")), "StatOxide Inference")
  expect_output(print(deg), "status=degenerate")
  expect_output(print(so$infer$explain(a1, vcov = "hc0")), "StatOxide Explanation")
})

test_that("10,000-row data.frame workflow computes lift HC0 and CR0 cleanly", {
  n <- 10000L
  idx <- seq_len(n) - 1L
  g <- idx %/% 20L
  t <- as.numeric(idx %% 2L)
  noise <- sin(idx * 0.13)
  y7 <- 10.0 + 2.0 * t + noise
  late <- 4.0 + 1.0 * t + 0.5 * cos(idx * 0.07) + 0.25 * (g %% 7L)
  df <- data.frame(
    id = seq_len(n),
    cluster = g,
    t = t,
    y7 = y7,
    late = late,
    y30 = y7 + late,
    control = t == 0
  )
  s <- so$infer$sample(df, unit = "id", cluster = "cluster")
  lift <- (so$infer$ols(s, y30 ~ t, term = "t") - so$infer$ols(s, y7 ~ t, term = "t")) /
    so$infer$mean(s, "late", where = "control")
  hc0 <- so$infer$infer(lift, vcov = "hc0")
  cr0 <- so$infer$infer(lift, vcov = "cr0")
  expect_equal(hc0$status, "ok")
  expect_equal(cr0$status, "ok")
  expect_identical(hc0$estimate, cr0$estimate)
  expect_true(is.finite(hc0$std_error) && hc0$std_error > 0)
  expect_true(is.finite(cr0$std_error) && cr0$std_error > 0)
})

test_that("ragged named lists are rejected with catchable errors across all table entries", {
  # Short response with active last row must raise catchable error (never abort).
  d_short_active <- list(id = 1:4, keep = c(TRUE, FALSE, TRUE, TRUE), y = 1:3)
  expect_error(
    so$infer$mean(so$infer$sample(d_short_active, "id"), "y", where = "keep"),
    "y.*3.*4"
  )

  # Short response with masked last row and long response both fail equal-length validation.
  d_short_masked <- list(id = 1:4, keep = c(TRUE, TRUE, TRUE, FALSE), y = 1:3)
  expect_error(
    so$infer$mean(so$infer$sample(d_short_masked, "id"), "y", where = "keep"),
    "y.*3.*4"
  )
  d_long <- list(id = 1:4, keep = c(TRUE, TRUE, TRUE, FALSE), y = 1:5)
  expect_error(
    so$infer$mean(so$infer$sample(d_long, "id"), "y", where = "keep"),
    "y.*5.*4"
  )

  # Explicit ragged data= override against an array-only sample is also caught in Rust.
  s_ids <- so$infer$sample_from_ids(1:4)
  expect_error(
    so$infer$mean(s_ids, "y", where = "keep", data = d_short_active, unit = "id"),
    "y.*3.*4"
  )
  expect_error(
    so$infer$ols(s_ids, y ~ 1, "(Intercept)", where = "keep", data = d_short_active, unit = "id"),
    "y.*3.*4"
  )
  expect_error(
    so$infer$select(s_ids, 1:4, data = d_short_active, unit = "id"),
    "y.*3.*4"
  )

  # Equal-length named list works cleanly.
  d_ok <- list(id = 1:4, keep = c(TRUE, TRUE, TRUE, FALSE), y = 1:4)
  est_ok <- so$infer$mean(so$infer$sample(d_ok, "id"), "y", where = "keep")
  expect_equal(so$infer$infer(est_ok, "hc0")$estimate, 2.0, tolerance = 1e-12)
})

test_that("where matches filter selection order, projects referenced columns, and rejects bool scalars", {
  d <- data.frame(
    id = 1:4,
    keep = c(TRUE, TRUE, TRUE, FALSE),
    y = c(1, 2, 3, NA_real_),
    note = c("a", "b", "c", NA_character_)
  )
  s <- so$infer$sample(d, "id")
  s3 <- so$infer$filter(s, "keep")

  # Explicit filter and column/vector where all agree (and ignore unrelated NA `note`).
  expect_equal(so$infer$infer(so$infer$mean(s3, "y"), "hc0")$estimate, 2.0, tolerance = 1e-12)
  expect_equal(so$infer$infer(so$infer$ols(s3, y ~ 1, "(Intercept)"), "hc0")$estimate, 2.0, tolerance = 1e-12)
  expect_equal(so$infer$infer(so$infer$mean(s, "y", where = "keep"), "hc0")$estimate, 2.0, tolerance = 1e-12)
  expect_equal(so$infer$infer(so$infer$ols(s, y ~ 1, "(Intercept)", where = "keep"), "hc0")$estimate, 2.0, tolerance = 1e-12)
  expect_equal(so$infer$infer(so$infer$mean(s, "y", where = d$keep), "hc0")$estimate, 2.0, tolerance = 1e-12)
  expect_equal(so$infer$infer(so$infer$ols(s, y ~ 1, "(Intercept)", where = d$keep), "hc0")$estimate, 2.0, tolerance = 1e-12)

  # Selecting the missing row fails under Raise for both mean and OLS.
  expect_error(so$infer$mean(s, "y", where = c(TRUE, TRUE, FALSE, TRUE)), "NA_real_")
  expect_error(so$infer$ols(s, y ~ 1, "(Intercept)", where = c(TRUE, TRUE, FALSE, TRUE)), "NA_real_")

  # Missing mask and misordered ID even outside the where subset fail immediately.
  expect_error(so$infer$mean(s, "y", where = c(TRUE, TRUE, FALSE, NA)), "NA_logical_")
  expect_error(
    so$infer$mean(s, "y", where = "keep", data = transform(d, id = c(1L, 2L, 3L, 5L)))
  )

  # Unrelated column with NA does not break full-sample y ~ 1 when y is complete.
  d_complete_y <- data.frame(id = 1:4, y = c(1, 2, 3, 4), note = c("a", NA_character_, "c", "d"))
  expect_equal(
    so$infer$infer(so$infer$ols(so$infer$sample(d_complete_y, "id"), y ~ 1, "(Intercept)"), "hc0")$estimate,
    2.5,
    tolerance = 1e-12
  )

  # Logical scalars rejected for term_index, alpha, and null.
  expect_error(so$infer$ols_xy(s, matrix(1, 4, 1), 1:4, TRUE))
  expect_error(so$infer$infer(so$infer$mean_values(s, 1:4), "hc0", null = TRUE))
  expect_error(so$infer$infer(so$infer$mean_values(s, 1:4), "hc0", alpha = TRUE))
  expect_error(so$infer$explain(so$infer$mean_values(s, 1:4), "hc0", null = TRUE))
})


# ============================================================================
# Phase 2 Multi-Stage Inference Tests (M1-M4)
# ============================================================================

dyadic48_r_data <- function() {
  n <- 48L
  idx0 <- 0:(n - 1L)
  ids <- 100L + 7L * idx0
  cluster <- idx0 %/% 6L
  t_val <- as.double((5L * idx0 + (idx0 %/% 6L)) %% 2L)
  x1 <- (((7L * idx0 + 3L) %% 11L) - 5.0) / 4.0
  z <- (((13L * idx0 + 1L) %% 9L) - 4.0) / 4.0
  innov <- (((19L * idx0 + 7L) %% 13L) - 6.0) / 4.0
  y_bin <- as.double((-0.35 + 1.10 * t_val + 0.85 * x1 - 0.55 * z + innov) > 0.0)
  noise2 <- (((11L * idx0 + 2L) %% 7L) - 3.0) / 8.0
  y2 <- 1.25 + 1.75 * y_bin - 0.50 * z + 0.25 * x1 + noise2

  fit_idx <- which((idx0 %% 7L) != 2L)
  b_sub <- which((idx0 %% 3L) != 1L)
  sub_idx <- c(b_sub[seq(1L, length(b_sub), by = 2L)], rev(b_sub[seq(2L, length(b_sub), by = 2L)]))
  c_cf <- which((idx0 %% 4L) != 3L)
  cf_idx <- c(c_cf[seq(2L, length(c_cf), by = 2L)], rev(c_cf[seq(1L, length(c_cf), by = 2L)]))
  ols_idx <- rev(which((idx0 %% 5L) != 0L))

  list(
    df = data.frame(
      id = ids,
      cluster = cluster,
      t = t_val,
      x1 = x1,
      z = z,
      y_bin = y_bin,
      y2 = y2
    ),
    fit_idx = fit_idx,
    sub_idx = sub_idx,
    cf_idx = cf_idx,
    ols_idx = ols_idx
  )
}

phase2b_m2_csv_text <- "unit,cluster,x1,x2,d,z,y,fit_order,a_order,b_order,m_order
7,0,0.983223006264088,-0.08609171420097082,3.167548155584534,-0.566152688330285,1.693009231229227,0,-1,76,0
20,1,0.22944813245413703,-1.7848118816245262,6.729650381792292,-0.541752929031435,2.8100650998318217,-1,0,-1,-1
33,2,-1.3169523418441427,-0.13966088490936454,1.9149439251819729,1.8503075879404713,3.3289894329380383,1,1,75,-1
46,3,0.8403395861749731,0.9843811336906866,2.9709797495336514,-0.6530438436527233,2.2700829759285814,2,2,74,1
59,4,0.21983324653051198,-2.0816164835527555,5.099979258876024,0.26498986705636873,2.537468669866251,3,-1,73,-1
72,5,0.5074681005713751,-0.4677772862422553,5.440543302572118,1.8606995557681887,6.121496907926117,4,3,72,-1
85,6,-0.15300500547566925,1.0343264692357785,3.2361272764854063,0.5521409053730579,2.8058208458351435,5,4,-1,2
98,7,0.11271984698192583,1.042608867084028,3.476765290629684,0.8280901009420014,4.216631546283411,6,5,71,-1
111,8,1.3427823057517287,0.04325120110686835,5.035712823793814,0.4313397633857244,3.8370305398485884,-1,-1,70,-1
124,9,0.9310299286171455,-2.108121956346784,6.175982427157363,-0.9527482585300614,3.4854135442945973,7,6,69,3
137,10,0.32171492247944,-1.0382444291013309,3.8832937332100848,-0.9903510355391751,0.5715301289161845,8,7,68,-1
150,11,-1.134911620150469,0.1892537130026308,4.622986772835413,-1.466715140918227,2.6648713680041567,9,8,-1,-1
163,0,-0.7421485760230412,0.4782122401979417,0.5035391739462607,-1.1761509490534372,-0.9375388133299215,10,-1,67,4
176,1,0.3372073232226345,-0.9936573478991226,2.787762285544332,1.0103213693504647,2.1754756612201542,11,9,66,-1
189,2,0.9895663989775147,0.5756412821554117,4.3385198959502205,-0.2821439160786885,2.27793946647345,12,10,65,-1
202,3,1.0976886501265004,0.7568056514663588,4.503415393117513,-1.122810660837484,0.508870539909813,-1,11,64,5
215,4,-0.5949118408039787,1.2596666712164677,1.8276725990696292,0.0432279193899106,1.0010303204556412,13,-1,-1,-1
228,5,0.05296654724261374,-1.3983061086312587,4.885615992210987,0.25686557412199695,4.761672845333607,14,12,63,-1
241,6,1.2894803144336557,1.4921584397370071,4.394649787540403,-0.7818441591739099,3.5757960933713546,15,13,62,6
254,7,0.5644328685904031,-2.758132052806994,6.210528318216627,1.6637043676558947,5.668466163016418,16,14,61,-1
267,8,-1.1943602423318156,1.4538290763410355,0.0334671912317232,0.12306849942205174,1.820262941836603,17,-1,60,-1
280,9,2.242762342890404,-0.3706228952234247,6.790228927955717,0.6743176958074233,4.015498527787616,18,15,-1,7
293,10,0.611233944823594,0.5595847185618052,4.213611191195903,-0.45710330478699873,2.957325542181878,-1,16,59,-1
306,11,0.6415585871689846,1.829380913540143,1.7528446701466582,1.1077410103740566,1.6918462668549443,19,17,58,-1
319,0,-0.8732324553954361,-2.3863053025714382,3.095518067667831,-1.5638452006631542,0.5156947193015445,20,-1,57,8
332,1,-0.12495353535399083,0.31486094675608367,3.5271694905958446,-1.3675835651160764,1.9220820652754835,21,18,56,-1
345,2,-1.0749674198136938,0.7273601918278986,0.43719190198040137,-0.5668391978717382,2.2796238653851297,22,19,-1,-1
358,3,-0.3188756298227703,1.013998196260273,1.6875115974631074,-0.6724126520250872,0.4775391510063046,23,20,55,9
371,4,-2.2225676214758456,-1.4782843109244639,0.45957834665399133,0.14993099421423553,0.17915927194052714,24,-1,54,-1
384,5,-0.39617992060080687,0.16341539268785402,2.4959888104334356,-0.5128230588423248,3.1332213095348473,-1,21,53,-1
397,6,0.4962108922798814,-0.1036563581563612,3.690405950051739,0.4134344081327478,3.6071843334284726,25,22,52,10
410,7,-1.3525964224386386,0.4870557742251253,-0.4513080019539756,-0.898132842724435,0.42975960475685593,26,23,-1,-1
423,8,1.6380349795768157,0.8884753916820368,5.431110610402635,1.0711120068222717,4.872242740947895,27,-1,51,-1
436,9,0.9666322717538586,-0.15952897459740964,4.563474931115555,0.3094656615230532,3.2794633937304165,28,24,50,11
449,10,1.674329916382512,-0.8602637132363744,4.216191477136604,0.05151267867379422,1.9879443909064012,29,25,49,-1
462,11,-0.989777330393319,-0.9838306920166155,2.1680346362890734,-2.4716263606998874,0.31843472387986715,30,26,48,-1
475,0,0.29064291887544064,-0.8276884023680623,3.302399050430386,-0.3517535785686435,1.243449389778278,-1,-1,-1,12
488,1,-1.7878990302436983,-0.16859386592241965,1.8430737085331748,0.13814579280260042,2.4256556036139236,31,27,47,-1
501,2,1.281127817878947,2.0385044436992303,3.984440045161371,-0.33627727527498125,1.8224904126465578,32,28,46,-1
514,3,-1.6439074130630706,0.3716792717987861,-1.34318616887691,0.1829405423485692,-1.753507101634066,33,29,45,13
527,4,0.5797410833335526,0.3257171555747093,2.4232409094531873,0.3691381095968952,2.2257609600433392,34,-1,44,-1
540,5,-1.7126972835659764,1.4637212628954037,-0.6535100233814766,1.3935553680623574,-0.8201824631757048,35,30,-1,-1
553,6,0.39305441778696454,-1.136085614702407,4.142966839448942,-0.5750635523237166,2.134410050015697,36,31,43,14
566,7,1.4296133273957685,-0.11947685701821503,4.24784304658563,-1.9828117375112873,2.6145852094350053,-1,32,42,-1
579,8,2.2622150977763753,2.2911178931956937,3.569040262498547,0.8378555378315783,2.3078453976315267,37,-1,41,-1
592,9,-0.989577338778491,-1.0462200844716658,2.738913932523769,-2.5262692872125907,-0.08039486692174591,38,33,40,15
605,10,-0.760953839898035,0.12536753636299863,1.6897924117413659,-0.7691931680178452,0.841543045743565,39,34,-1,-1
618,11,-0.05053750112113059,1.0738809044232471,3.3167517915891667,-1.926968242403498,2.0422259473961946,40,35,39,-1
631,0,-1.7156642360175327,-0.9867663809905655,0.6123428381834712,-1.1193040768806974,0.8849111414045809,41,-1,38,16
644,1,-1.2192310161539683,0.30072540127881064,-0.12714152028624626,-0.1764757970365475,-2.081538262376105,42,36,37,-1
657,2,-0.5294548983422436,1.483257906582073,-0.36128649963211923,-0.8059254700278548,-0.6475766029138698,-1,37,36,-1
670,3,-0.01545260150650772,-0.475119874282273,3.4517245312280167,0.48354209222145667,2.150129139268162,43,38,-1,17
683,4,0.7797179438719051,-0.4918051037933995,3.3019168522715567,-0.21408351477082255,0.9633288551665287,44,-1,35,-1
696,5,0.46078177350595106,0.029145038300811898,1.9866568559666369,0.09381716838442324,1.699321207821053,45,39,34,-1
709,6,-0.09040041594332174,0.8263350121114788,3.2266859729120605,0.9728623283379485,1.556580794331694,46,40,33,18
722,7,-0.1393372988910821,-0.7664058546480844,4.575812884603461,0.3164083846810161,2.9130612304577377,47,41,32,-1
735,8,0.729595005402934,0.7595498566551149,5.986300464988243,-1.2497046757176042,3.8270319445847263,48,-1,-1,-1
748,9,-1.3468277818162977,1.214452009279943,1.5243173553634002,-1.2642883634307782,0.8388467138452167,-1,42,31,19
761,10,-1.5743033344374804,-1.39183100156086,3.536723201795694,0.6860769908946551,3.0074771863763634,49,43,30,-1
774,11,-0.29481903385472225,-0.8728352389713688,3.15966291915893,-0.42585382007877215,1.9697031781508478,50,44,29,-1
787,0,-1.688136873185619,-0.658408940231718,-0.09682415628253893,1.2526576626827604,0.21620346116507919,51,-1,28,20
800,1,-1.0802699990964477,-0.21346857283832624,0.6959348267014029,-0.5775520710530359,2.5321165361429148,52,45,-1,-1
813,2,-1.0193856970771793,0.37194589698398156,1.0659608653726171,1.3562381537273374,1.051265763970077,53,46,27,-1
826,3,-0.5766830726761619,-1.6414979816418456,3.1944075651096835,-0.5044964898441416,1.6154499292240145,54,47,26,21
839,4,0.36827796106560023,-1.958395082107872,4.2833741910588445,1.7684053028794695,3.167727600714851,-1,-1,25,-1
852,5,-1.6212369926991603,-0.8518689145397873,1.4000718212694296,0.8464332568073804,2.1850991657243775,55,48,24,-1
865,6,-0.4246723865302761,-0.93816977357405,1.6513704872655672,1.2056102625591985,1.1575752485640893,56,49,-1,22
878,7,0.8408099229849896,0.2729882092383219,2.9569896371998827,-0.2844213476272727,0.5837662065131843,57,50,23,-1
891,8,0.469987309376295,1.2279278252527643,1.921172638887974,0.08606237835674949,1.217074313723356,58,-1,22,-1
904,9,-1.931938867463344,-0.25198120707479593,0.053090570076612775,-0.5962451173423474,0.7551280669365856,59,51,21,23
917,10,-0.8795442540311348,1.0141292154495485,-0.6661624648595064,-0.45012293275002174,-0.2432006371074905,60,52,20,-1
930,11,-0.3119538160886354,-1.5165467611479608,4.900051241642484,-0.07639924606587124,1.9928742255679028,-1,53,-1,-1
943,0,0.3273734688166114,0.6942295249352729,4.323674672424735,-0.9063235199673655,1.4916869123481762,61,-1,19,24
956,1,0.5358246551228785,2.079430768414807,0.8342815315956684,0.6448497845109534,2.0771275112993606,62,54,18,-1
969,2,1.1558148497199863,0.746624764338407,2.9840848537440285,-0.24825512775874545,1.8368120207322411,63,55,17,-1
982,3,1.9356617166525756,0.30616528684934474,2.763679071481252,-0.04915581543686599,1.5069370348496525,64,56,16,25
995,4,0.21524389697207924,-0.24477528669706194,3.8622785369016186,1.4876541589892378,1.7224955241766522,65,-1,-1,-1
1008,5,1.6922824938099694,-1.0539224347045626,5.9043860169034135,-0.5800988669797057,4.4121967346950965,66,57,15,-1
1021,6,-1.6380597379999342,-0.47683461457481496,1.177014113758464,0.37890735579620843,1.1726311865982355,-1,58,14,26
1034,7,-0.733418415089347,0.05479321490299187,2.0731557771631555,1.9732443445011547,1.3632777234268147,67,59,13,-1
1047,8,1.0934054800673043,1.9105422460484014,3.625281016136889,1.4930434357741396,2.316996407775481,68,-1,12,-1
1060,9,1.303850629676954,0.07478291163404847,4.753929833269063,-0.29489284492721984,2.629984013553921,69,60,-1,27
1073,10,-0.35995347710650966,1.3155731070818082,1.913120879545178,1.537156479843595,1.2404442993422156,70,61,11,-1
1086,11,0.9307694310576579,-0.1388559609604225,4.251287112192068,-0.06011698632044196,3.0993448579073823,71,62,10,-1
1099,0,-0.22597541814781133,-2.0860454413630305,4.797963595146235,-0.7299755604249659,2.2875800387167557,72,-1,9,28
1112,1,0.7554109095690272,-1.5426713694192398,4.77253238553404,0.3485604675154221,2.6237087454659456,-1,63,8,-1
1125,2,0.33516780846064814,0.8955861654065779,2.483008851486478,-0.8367282585621043,0.4772251872765949,73,64,-1,-1
1138,3,0.02051386583955854,-0.811324893850136,3.6910188604989975,-0.34442230968934934,1.8728521084430771,74,65,7,29
1151,4,0.13858461234358768,-1.3260724033676132,5.258596219964121,-0.8726798529220261,3.9329848218476355,75,-1,6,-1
1164,5,0.5686372598685342,-1.3524932059890833,4.732628414740338,0.9771734514097199,4.25451452829918,76,66,5,-1
1177,6,0.2931583960357748,-0.03051390852160289,3.1507745501263367,0.821779362889453,2.5147658830343183,77,67,4,30
1190,7,1.1903002872365884,0.6730284122913663,2.2428010377885137,-1.2719560582008573,0.05024939431130471,78,68,-1,-1
1203,8,-0.32957377422770107,-0.21088694734289448,2.753884833580993,-1.013525477680563,2.668929031147896,-1,-1,3,-1
1216,9,-0.35087874796050705,-1.834513025500779,3.6094761254792473,1.1048161562988608,2.7391968768387254,79,69,2,31
1229,10,-0.2073856081017859,-0.8789784067675307,3.106751495604824,-0.0435779459620881,3.0216610736183984,80,70,1,-1
1242,11,1.3564438545870323,-0.5061273547987808,5.646736961725315,1.745850349480014,4.2679644258720275,81,71,0,-1"

test_that("Phase 2 M1: 8-row exact rational residual-mean table, permutations, and 2^53 offset", {
  df <- eight_row_df()
  s <- so$infer$sample(df, unit = "id", cluster = "site")

  # Row 1: full-sample formula & array stages -> exact Degenerate (0.0) under HC0 & CR0.
  st_f <- so$infer$fit_ols(s, y7 ~ t)
  st_f_refit <- so$infer$fit_ols(s, y7 ~ t)
  expect_s3_class(st_f, "so_infer_ols_stage")
  expect_true(st_f$.handle$same_stage(st_f$.handle))
  expect_false(st_f$.handle$same_stage(st_f_refit$.handle))
  expect_identical(st_f$.handle$predictor_columns(), "t")
  expect_equal(coef(st_f), c(7.0, 2.0), tolerance = 1e-13)
  expect_output(print(st_f), "so_infer_ols_stage")

  # Intercept-only formula predict_table keeps exact row count via projected unit IDs.
  st_int <- so$infer$fit_ols(s, y7 ~ 1)
  expect_length(st_int$.handle$predictor_columns(), 0L)
  p_int <- so$infer$predict_table(st_int, s)
  expect_equal(p_int$.handle$values(), rep(mean(df$y7), 8L), tolerance = 1e-13)

  x_full <- cbind(1, df$t)
  st_xy <- so$infer$fit_ols_xy(s, x_full, df$y7, label = "ols_xy")
  expect_null(st_xy$.handle$predictor_columns())
  expect_equal(coef(st_xy), coef(st_f), tolerance = 1e-13)

  p_full_tbl <- so$infer$predict_table(st_f, s)
  p_full_arr <- so$infer$predict(st_xy, s, x_full)
  expect_s3_class(p_full_tbl, "so_infer_generated")
  expect_output(print(p_full_tbl), "so_infer_generated")
  expect_equal(p_full_tbl$.handle$n_selected(), 8L)
  expect_equal(p_full_tbl$.handle$n_root(), 8L)
  expect_equal(p_full_tbl$.handle$values(), p_full_arr$.handle$values(), tolerance = 1e-14)

  q_full <- so$infer$residual_mean(s, p_full_tbl, "y7")
  q_full_arr <- so$infer$residual_mean_values(p_full_arr, df$y7)
  for (q_est in list(q_full, q_full_arr)) {
    for (vcov in c("hc0", "cr0")) {
      inf <- so$infer$infer(q_est, vcov = vcov)
      expect_equal(inf$status, "degenerate")
      expect_identical(inf$estimate, 0.0)
      expect_identical(inf$std_error, 0.0)
      expect_null(inf$conf_int)
      expect_null(inf$statistic)
      expect_null(inf$p_value)
    }
  }
  audit_full <- so$infer$explain(q_full, vcov = "cr0")
  expect_length(audit_full$leaves, 2L)
  expect_equal(audit_full$n_root, 8L)
  expect_equal(audit_full$union_support_len, 8L)
  expect_equal(audit_full$union_active_clusters, 4L)

  # No-threshold guard: 1e-13 perturbation breaks exact cancellation -> status == "ok".
  y_pert <- df$y7
  y_pert[1L] <- y_pert[1L] + 1e-13
  inf_pert <- so$infer$infer(so$infer$residual_mean_values(p_full_arr, y_pert), vcov = "hc0")
  expect_equal(inf_pert$status, "ok")
  expect_gt(inf_pert$std_error, 0.0)

  # Row 2: shuffled subset [18, 9, 70, 41] -> exact rational variances & 8 root contributions.
  sub_ids <- c(18L, 9L, 70L, 41L)
  s_sub <- so$infer$select(s, sub_ids)
  p_sub <- so$infer$predict_table(st_f, s_sub)
  q_sub <- so$infer$residual_mean(s_sub, p_sub, "y7")
  expect_equal(q_sub$.handle$value(), -1.5, tolerance = 1e-12)
  expect_equal(infer_var(q_sub, "hc0"), 23 / 32, tolerance = 1e-12)
  expect_equal(infer_var(q_sub, "cr0"), 43 / 32, tolerance = 1e-12)

  expected_8c <- c(0, -1, 4, 3, 1, -1, -3, -3)
  for (r in seq_len(8L)) {
    basis <- numeric(8L)
    basis[r] <- 1.0
    probe <- so$infer$from_contributions(s, 0.0, basis, label = paste0("e_", r))
    expect_equal(8.0 * cov_polar(q_sub, probe, "hc0"), expected_8c[r], tolerance = 1e-12)
  }

  audit_sub <- so$infer$explain(q_sub, vcov = "cr0")
  expect_length(audit_sub$leaves, 2L)
  sel_counts <- sort(vapply(audit_sub$leaves, function(l) l$selected_count, integer(1L)))
  cl_counts <- sort(vapply(audit_sub$leaves, function(l) l$active_clusters, integer(1L)))
  expect_identical(sel_counts, c(4L, 8L))
  expect_identical(cl_counts, c(2L, 4L))

  for (perm_ids in list(c(41L, 9L, 70L, 18L), c(70L, 41L, 18L, 9L), c(9L, 18L, 41L, 70L))) {
    s_p <- so$infer$select(s, perm_ids)
    q_p <- so$infer$residual_mean(s_p, so$infer$predict_table(st_f, s_p), "y7")
    expect_equal(q_p$.handle$value(), -1.5, tolerance = 1e-13)
    expect_equal(infer_var(q_p, "hc0"), 23 / 32, tolerance = 1e-12)
    expect_equal(infer_var(q_p, "cr0"), 43 / 32, tolerance = 1e-12)
  }

  # Row 3: frozen Stage-1 negative control gives identical point (-1.5) but wrong variances.
  y_sub <- df$y7[match(sub_ids, df$id)]
  q_frozen <- so$infer$mean_values(s_sub, y_sub - p_sub$.handle$values())
  expect_equal(q_frozen$.handle$value(), -1.5, tolerance = 1e-12)
  expect_equal(infer_var(q_frozen, "hc0"), 17 / 16, tolerance = 1e-12)
  expect_equal(infer_var(q_frozen, "cr0"), 2.0, tolerance = 1e-12)

  # Two-part 2^53 offset precision preservation.
  b53 <- 2^53
  y4 <- c(b53, b53 + 2.0, b53, b53 + 2.0)
  s4 <- so$infer$sample_from_ids(1:4, c(0L, 0L, 1L, 1L))
  x4 <- matrix(1.0, nrow = 4L, ncol = 1L)
  st4 <- so$infer$fit_ols_xy(s4, x4, y4, label = "offset_stage")
  pred4 <- so$infer$predict(st4, s4, x4)
  expect_true(pred4$.handle$has_two_part())
  expect_gte(pred4$.handle$err_bound(), 0.0)

  deg4 <- so$infer$infer(so$infer$residual_mean_values(pred4, y4), vcov = "hc0")
  expect_equal(deg4$status, "degenerate")
  expect_identical(deg4$estimate, 0.0)
  expect_identical(deg4$std_error, 0.0)

  s4_sub <- so$infer$select(s4, c(1L, 3L))
  pred4_sub <- so$infer$predict(st4, s4_sub, matrix(1.0, nrow = 2L, ncol = 1L))
  res4_sub <- so$infer$infer(so$infer$residual_mean_values(pred4_sub, c(b53, b53)), vcov = "hc0")
  expect_equal(res4_sub$status, "ok")
  expect_equal(res4_sub$estimate, -1.0, tolerance = 1e-13)
  expect_equal(res4_sub$std_error, 0.5, tolerance = 1e-13)
  expect_equal(res4_sub$statistic, -2.0, tolerance = 1e-13)

  mg4 <- so$infer$infer(so$infer$mean_generated(pred4), vcov = "hc0", null = b53)
  expect_true(any(grepl("two-part center", mg4$diagnostics, fixed = TRUE)))
})

test_that("Phase 2 M2: 96-unit 3-branch generated-regressor lift, 4-leaf dedup, and UnstableDenominator", {
  raw <- utils::read.csv(text = phase2b_m2_csv_text)
  expect_equal(nrow(raw), 96L)

  order_idx <- function(col) {
    keep <- which(raw[[col]] >= 0L)
    keep[order(raw[[col]][keep])]
  }
  fit_idx <- order_idx("fit_order")
  a_idx <- order_idx("a_order")
  b_idx <- order_idx("b_order")
  m_idx <- order_idx("m_order")

  df <- data.frame(
    unit = as.integer(raw$unit),
    cluster = as.integer(raw$cluster),
    x1 = raw$x1,
    x2 = raw$x2,
    d = raw$d,
    z = raw$z,
    y = raw$y
  )
  s <- so$infer$sample(df, unit = "unit", cluster = "cluster")
  s_fit <- so$infer$select(s, df$unit[fit_idx])
  s_a <- so$infer$select(s, df$unit[a_idx])
  s_b <- so$infer$select(s, df$unit[b_idx])
  s_m <- so$infer$select(s, df$unit[m_idx])

  st1 <- so$infer$fit_ols(s_fit, d ~ x1 + x2)
  p_a <- so$infer$predict_table(st1, s_a)
  p_b <- so$infer$predict_table(st1, s_b)
  p_m <- so$infer$predict_table(st1, s_m)

  # 1-based term_index = 2L selects the generated column in [1, p, z].
  a <- so$infer$ols_columns(s_a, list(rep(1.0, length(a_idx)), p_a, df$z[a_idx]), df$y[a_idx], 2L, label = "branch_a")
  b <- so$infer$ols_columns(s_b, list(rep(1.0, length(b_idx)), p_b, df$z[b_idx]), df$y[b_idx], 2L, label = "branch_b")
  m <- so$infer$mean_generated(p_m)
  delta <- b - a
  lift <- delta / m

  refs <- list(
    a = list(est = a, pt = 0.5384047274645756, hc0 = 0.07695707164761938, cr0 = 0.07715647627164537),
    b = list(est = b, pt = 0.5805020491969887, hc0 = 0.07676141135806307, cr0 = 0.05585667140425119),
    m = list(est = m, pt = 3.063945397421258, hc0 = 0.2957323631007807, cr0 = 0.1730974558510573),
    delta = list(est = delta, pt = 0.042097321732413095, hc0 = 0.06485606513248722, cr0 = 0.05656976815158547),
    lift = list(est = lift, pt = 0.013739579617784287, hc0 = 0.02123910346148244, cr0 = 0.018668869127869154)
  )
  for (nm in names(refs)) {
    r <- refs[[nm]]
    h <- so$infer$infer(r$est, vcov = "hc0")
    c_out <- so$infer$infer(r$est, vcov = "cr0")
    expect_equal(h$status, "ok", info = nm)
    expect_equal(c_out$status, "ok", info = nm)
    expect_equal(h$estimate, r$pt, tolerance = 1e-12, info = nm)
    expect_equal(h$std_error, r$hc0, tolerance = 1e-12, info = nm)
    expect_equal(c_out$std_error, r$cr0, tolerance = 1e-12, info = nm)
  }

  audit <- so$infer$explain(lift, vcov = "cr0")
  expect_length(audit$leaves, 4L)
  expect_equal(audit$n_root, 96L)
  expect_length(audit$denominator_checks, 1L)
  expect_true(audit$denominator_checks[[1L]]$stable)

  # UnstableDenominator takes precedence over Degenerate on r - r and 0 * r.
  m_small <- m - m$.handle$value() + 0.01
  r_est <- delta / m_small
  for (expr in list(r_est - r_est, 0.0 * r_est)) {
    out <- so$infer$infer(expr, vcov = "cr0")
    expect_equal(out$status, "unstable_denominator")
    expect_null(out$std_error)
    expect_null(out$conf_int)
    expect_null(out$statistic)
    expect_null(out$p_value)
  }
})

test_that("Phase 2 M3: Dyadic48 Logit score identity, counterfactual ATE/RR, Stage-2 OLS, and post-GC drop", {
  d48 <- dyadic48_r_data()
  df <- d48$df
  fit_idx <- d48$fit_idx
  cf_idx <- d48$cf_idx
  ols_idx <- d48$ols_idx
  x_all <- cbind(1, df$t, df$x1, df$z)

  # Build via array path inside a closure and drop df, sample, stage, and generated handles before GC.
  build_arr <- function() {
    s <- so$infer$sample(df, unit = "id", cluster = "cluster")
    s_fit <- so$infer$select(s, df$id[fit_idx])
    s_cf <- so$infer$select(s, df$id[cf_idx])
    s_ols <- so$infer$select(s, df$id[ols_idx])

    st <- so$infer$fit_logit_xy(s_fit, x_all[fit_idx, , drop = FALSE], df$y_bin[fit_idx], label = "logit_xy")
    expect_s3_class(st, "so_infer_logit_stage")
    expect_null(st$.handle$predictor_columns())
    expect_output(print(st), "so_infer_logit_stage")

    p_fit <- so$infer$predict(st, s_fit, x_all[fit_idx, , drop = FALSE])
    train_p <- so$infer$mean_generated(p_fit)
    train_y <- so$infer$mean(s_fit, "y_bin")
    train_res <- so$infer$residual_mean_values(p_fit, df$y_bin[fit_idx])

    x_cf1 <- x_all[cf_idx, , drop = FALSE]; x_cf1[, 2L] <- 1.0
    x_cf0 <- x_all[cf_idx, , drop = FALSE]; x_cf0[, 2L] <- 0.0
    mu1 <- so$infer$mean_generated(so$infer$predict(st, s_cf, x_cf1))
    mu0 <- so$infer$mean_generated(so$infer$predict(st, s_cf, x_cf0))
    ate <- mu1 - mu0
    rr <- mu1 / mu0

    p_ols <- so$infer$predict(st, s_ols, x_all[ols_idx, , drop = FALSE])
    gp <- so$infer$ols_columns(s_ols, list(rep(1.0, length(ols_idx)), p_ols, df$z[ols_idx]), df$y2[ols_idx], 2L, "gp")
    gz <- so$infer$ols_columns(s_ols, list(rep(1.0, length(ols_idx)), p_ols, df$z[ols_idx]), df$y2[ols_idx], 3L, "gz")
    list(train_p = train_p, train_y = train_y, train_res = train_res, mu1 = mu1, ate = ate, rr = rr, gp = gp, gz = gz, beta = coef(st))
  }
  res_arr <- build_arr()
  gc()

  # Training-sample canonical score identity (general iterative Logit: <= 1e-12 residual).
  for (vcov in c("hc0", "cr0")) {
    ip <- so$infer$infer(res_arr$train_p, vcov = vcov)
    iy <- so$infer$infer(res_arr$train_y, vcov = vcov)
    expect_equal(ip$status, "ok")
    expect_equal(iy$status, "ok")
    expect_equal(ip$estimate, iy$estimate, tolerance = 1e-12)
    expect_equal(ip$std_error, iy$std_error, tolerance = 1e-12)
    ir <- so$infer$infer(res_arr$train_res, vcov = vcov)
    expect_lte(abs(ir$estimate), 1e-12)
    expect_lte(ir$std_error, 1e-12)
  }

  # Exact Phase 2C reference values.
  refs <- list(
    mu1 = list(est = res_arr$mu1, pt = 0.79185920647115, hc0 = 0.08930405404373, cr0 = 0.11813610907843),
    ate = list(est = res_arr$ate, pt = 0.49747768095305, hc0 = 0.11971096917509, cr0 = 0.17770376875622),
    rr = list(est = res_arr$rr, pt = 2.68990795219745, hc0 = 0.85009772010962, cr0 = 1.06357088891579),
    gp = list(est = res_arr$gp, pt = 2.44010114121828, hc0 = 0.22311958429709, cr0 = 0.27283042016049),
    gz = list(est = res_arr$gz, pt = -0.62112616692507, hc0 = 0.13505690042100, cr0 = 0.15423694223449)
  )
  for (nm in names(refs)) {
    r <- refs[[nm]]
    h <- so$infer$infer(r$est, vcov = "hc0")
    c_out <- so$infer$infer(r$est, vcov = "cr0")
    expect_equal(h$status, "ok", info = nm)
    expect_equal(c_out$status, "ok", info = nm)
    expect_equal(h$estimate, r$pt, tolerance = 1e-10, info = nm)
    expect_equal(h$std_error, r$hc0, tolerance = 1e-10, info = nm)
    expect_equal(c_out$std_error, r$cr0, tolerance = 1e-10, info = nm)
  }

  # Shared LogitStage deduplication: 1 shared LogitStage + 2 downstream mean_generated leaves = 3.
  exp_ate <- so$infer$explain(res_arr$ate, vcov = "cr0")
  exp_rr <- so$infer$explain(res_arr$rr, vcov = "cr0")
  expect_length(exp_ate$leaves, 3L)
  expect_length(exp_rr$leaves, 3L)
  expect_length(exp_rr$denominator_checks, 1L)
  expect_true(exp_rr$denominator_checks[[1L]]$stable)

  # Counterfactual predict_table with `y_bin` omitted AND unrelated NA column untouched!
  s <- so$infer$sample(df, unit = "id", cluster = "cluster")
  s_fit <- so$infer$select(s, df$id[fit_idx])
  s_cf <- so$infer$select(s, df$id[cf_idx])
  s_ols <- so$infer$select(s, df$id[ols_idx])
  st_f <- so$infer$fit_logit(s_fit, y_bin ~ t + x1 + z)
  expect_identical(st_f$.handle$predictor_columns(), c("t", "x1", "z"))
  expect_true(st_f$.handle$same_stage(st_f$.handle))
  expect_equal(coef(st_f), res_arr$beta, tolerance = 1e-13)

  cf1_df <- data.frame(
    id = df$id[cf_idx],
    t = rep(1.0, length(cf_idx)),
    x1 = df$x1[cf_idx],
    z = df$z[cf_idx],
    unused_na = rep(NA_character_, length(cf_idx))
  )
  cf0_df <- data.frame(
    id = df$id[cf_idx],
    t = rep(0.0, length(cf_idx)),
    x1 = df$x1[cf_idx],
    z = df$z[cf_idx],
    y_bin = rep(NA_real_, length(cf_idx))
  )
  mu1_t <- so$infer$mean_generated(so$infer$predict_table(st_f, s_cf, data = cf1_df))
  mu0_t <- so$infer$mean_generated(so$infer$predict_table(st_f, s_cf, data = cf0_df))
  ate_t <- mu1_t - mu0_t
  rr_t <- mu1_t / mu0_t
  p_ols_t <- so$infer$predict_table(st_f, s_ols)
  gp_t <- so$infer$ols_columns(s_ols, list(rep(1.0, length(ols_idx)), p_ols_t, df$z[ols_idx]), df$y2[ols_idx], 2L)
  for (vcov in c("hc0", "cr0")) {
    expect_equal(so$infer$infer(ate_t, vcov)$estimate, so$infer$infer(res_arr$ate, vcov)$estimate, tolerance = 1e-13)
    expect_equal(so$infer$infer(ate_t, vcov)$std_error, so$infer$infer(res_arr$ate, vcov)$std_error, tolerance = 1e-13)
    expect_equal(so$infer$infer(rr_t, vcov)$estimate, so$infer$infer(res_arr$rr, vcov)$estimate, tolerance = 1e-13)
    expect_equal(so$infer$infer(rr_t, vcov)$std_error, so$infer$infer(res_arr$rr, vcov)$std_error, tolerance = 1e-13)
    expect_equal(so$infer$infer(gp_t, vcov)$std_error, so$infer$infer(res_arr$gp, vcov)$std_error, tolerance = 1e-13)
  }

  # Frozen Stage-1 negative control diverges materially.
  frozen_gp <- so$infer$ols_xy(s_ols, cbind(1, p_ols_t$.handle$values(), df$z[ols_idx]), df$y2[ols_idx], 2L)
  expect_equal(so$infer$infer(frozen_gp, "hc0")$std_error, 0.310108966981, tolerance = 1e-9)

  # Covariate rescaling invariance (c(1, 1e4, 1e-4, 250)).
  sc <- c(1.0, 1e4, 1e-4, 250.0)
  x_sc <- sweep(x_all, 2L, sc, "*")
  st_sc <- so$infer$fit_logit_xy(s_fit, x_sc[fit_idx, , drop = FALSE], df$y_bin[fit_idx])
  xcf1 <- x_all[cf_idx, , drop = FALSE]; xcf1[, 2L] <- 1.0
  xcf0 <- x_all[cf_idx, , drop = FALSE]; xcf0[, 2L] <- 0.0
  ate_sc <- so$infer$mean_generated(so$infer$predict(st_sc, s_cf, sweep(xcf1, 2L, sc, "*"))) -
    so$infer$mean_generated(so$infer$predict(st_sc, s_cf, sweep(xcf0, 2L, sc, "*")))
  for (vcov in c("hc0", "cr0")) {
    expect_equal(so$infer$infer(ate_sc, vcov)$estimate, so$infer$infer(res_arr$ate, vcov)$estimate, tolerance = 1e-11)
    expect_equal(so$infer$infer(ate_sc, vcov)$std_error, so$infer$infer(res_arr$ate, vcov)$std_error, tolerance = 1e-11)
  }
})

test_that("Phase 2 M4: negative, alignment, 1-based index, selection-first where, CR0, separation, and R FFI traps", {
  df <- eight_row_df()
  s1 <- so$infer$sample(df, unit = "id", cluster = "site")
  s2 <- so$infer$sample(df, unit = "id", cluster = "site")
  st_ols <- so$infer$fit_ols(s1, y7 ~ t)
  x8 <- cbind(1, df$t)
  st_ols_xy <- so$infer$fit_ols_xy(s1, x8, df$y7)
  p_all <- so$infer$predict_table(st_ols, s1)

  # 1. Cross-root predict / predict_table, array-fitted predict_table, and same_selection mismatch.
  expect_error(so$infer$predict(st_ols, s2, x8))
  expect_error(so$infer$predict_table(st_ols, s2))
  expect_error(so$infer$predict_table(st_ols_xy, s1))

  s_sub <- so$infer$select(s1, c(41L, 9L, 70L, 18L))
  s_sub_rev <- so$infer$select(s1, c(18L, 70L, 9L, 41L))
  p_sub <- so$infer$predict_table(st_ols, s_sub)
  expect_error(so$infer$residual_mean(s_sub_rev, p_sub, "y7"))
  expect_error(so$infer$residual_mean(s1, p_sub, "y7"))
  expect_error(so$infer$ols_columns(s_sub_rev, list(rep(1, 4L), p_sub), df$y30[1:4], 2L))

  # 2. Use-site column & selection-first `where` guards.
  expect_error(so$infer$predict_table(st_ols, s1, data = data.frame(id = df$id, y7 = df$y7)))
  df_na_y <- data.frame(id = df$id, t = df$t, y7 = rep(NA_real_, 8L))
  p_ok <- so$infer$predict_table(st_ols, s1, data = df_na_y)
  expect_equal(p_ok$.handle$n_selected(), 8L)
  expect_error(so$infer$residual_mean(s1, p_ok, "y7", data = df_na_y), "NA_real_")
  expect_error(so$infer$residual_mean(s1, p_ok, "control"))

  df10 <- data.frame(
    id = 1:10,
    g = c(0L, 0L, 1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L),
    keep = c(FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE),
    t = c(NA_real_, 0, 1, 0, 1, 0, 1, 0, 1, 0),
    x = c(0, -1, -1, 0.5, 0.5, -0.5, -0.5, 1, 1, NA_real_),
    y = c(NA_real_, 1, 3, 2, 4, 1.5, 5, 2.5, 3.5, NA_real_),
    yb = c(NA_real_, 0, 1, 1, 0, 1, 0, 0, 1, NA_real_)
  )
  s10 <- so$infer$sample(df10, unit = "id", cluster = "g")
  st10_o <- so$infer$fit_ols(s10, y ~ t + x, where = "keep")
  st10_l <- so$infer$fit_logit(s10, yb ~ t + x, where = "keep")
  p10_o <- so$infer$predict_table(st10_o, s10, where = "keep")
  p10_l <- so$infer$predict_table(st10_l, s10, where = "keep")
  expect_equal(so$infer$residual_mean(s10, p10_o, "y", where = "keep")$.handle$value(), 0.0, tolerance = 1e-12)
  expect_equal(so$infer$residual_mean(s10, p10_l, "yb", where = "keep")$.handle$value(), 0.0, tolerance = 1e-12)

  # 3. 1-based term_index and columns container guards in ols_columns.
  expect_error(so$infer$ols_columns(s1, x8, df$y30, 2L))
  expect_error(so$infer$ols_columns(s1, df, df$y30, 2L))
  expect_error(so$infer$ols_columns(s1, list(), df$y30, 1L))
  expect_error(so$infer$ols_columns(s1, p_all, df$y30, 1L))
  for (bad_idx in list(0L, -1L, 3L, NA_integer_, NA_real_, 1.5, TRUE, FALSE, "1")) {
    expect_error(so$infer$ols_columns(s1, list(rep(1, 8L), p_all), df$y30, bad_idx))
  }

  # 4. R sentinels (NA_integer_, NA_logical_, NA_real_, NaN, ±Inf), factor/char/logical, ragged list.
  expect_error(so$infer$ols_columns(s1, list(rep(1, 8L), factor(df$t)), df$y30, 2L))
  expect_error(so$infer$ols_columns(s1, list(rep(1, 8L), df$control), df$y30, 2L))
  expect_error(so$infer$ols_columns(s1, list(rep(1, 8L), c(1L, NA_integer_, 3:8)), df$y30, 2L))
  expect_error(so$infer$residual_mean_values(p_all, factor(df$y7)))
  expect_error(so$infer$residual_mean_values(p_all, c(NA_real_, df$y7[-1L])), "NA_real_")
  expect_error(so$infer$residual_mean_values(p_all, c(NaN, df$y7[-1L])), "NaN")
  expect_error(so$infer$residual_mean_values(p_all, c(Inf, df$y7[-1L])), "Inf")
  expect_error(so$infer$residual_mean_values(p_all, c(-Inf, df$y7[-1L])), "Inf")
  expect_error(so$infer$fit_ols_xy(s1, cbind(1, c(1L, NA_integer_, 3:8)), df$y7))

  ragged <- list(id = 1:4, t = 1:3, y = 1:4)
  s_ids4 <- so$infer$sample_from_ids(1:4)
  expect_error(so$infer$fit_ols(s_ids4, y ~ t, data = ragged, unit = "id"), "t.*3.*4")
  expect_error(so$infer$fit_logit(s_ids4, y ~ t, data = ragged, unit = "id"), "t.*3.*4")
  expect_error(so$infer$predict_table(st_ols, s1, data = list(id = df$id, t = 1:3)), "t.*3.*8")
  expect_error(so$infer$residual_mean(s1, p_all, "y7", data = list(id = df$id, y7 = 1:3)), "y7.*3.*8")

  # 5. Single-cluster & direction-wise CR0 guards (OLS & Logit).
  s_1c <- so$infer$select(s1, c(41L, 9L))
  st_1c <- so$infer$fit_ols(s_1c, y7 ~ 1)
  e_1c <- so$infer$mean_generated(so$infer$predict_table(st_1c, s_1c))
  expect_equal(so$infer$infer(e_1c, "hc0")$status, "ok")
  expect_error(so$infer$infer(e_1c, "cr0"))

  cl_ids <- 1:10
  cl_g <- c(0L, 0L, 1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L)
  t_cl <- c(0, 0, 0, 0, 0, 0, 1, 1, 1, 1)
  d0_cl <- c(1, 1, 0, 0, 0, 0, 0, 0, 0, 0)
  y_cl <- c(0, 1, 0, 1, 0, 0, 1, 1, 0, 1)
  x_cl <- cbind(1, t_cl, d0_cl)
  s_cl <- so$infer$sample_from_ids(cl_ids, cl_g)
  s_cl_out <- so$infer$select(s_cl, cl_ids[3:10])
  s_cl_c0 <- so$infer$select(s_cl, cl_ids[1:2])
  for (st_dir in list(so$infer$fit_ols_xy(s_cl, x_cl, y_cl), so$infer$fit_logit_xy(s_cl, x_cl, y_cl))) {
    expect_equal(so$infer$infer(so$infer$mean_generated(so$infer$predict(st_dir, s_cl_out, x_cl[3:10, , drop = FALSE])), "cr0")$status, "ok")
    c0_est <- so$infer$mean_generated(so$infer$predict(st_dir, s_cl_c0, x_cl[1:2, , drop = FALSE]))
    expect_equal(so$infer$infer(c0_est, "hc0")$status, "ok")
    expect_error(so$infer$infer(c0_est, "cr0"))
  }

  # 6. Model failure contracts: collinearity, non-binary/constant y, complete separation.
  expect_error(so$infer$ols_columns(s1, list(rep(1, 8L), p_all, p_all), df$y30, 2L))
  expect_error(so$infer$fit_logit_xy(s1, x8, c(0, 0.5, 1, 0, 1, 0, 1, 0)))
  expect_error(so$infer$fit_logit_xy(s1, x8, rep(1, 8L)))
  expect_error(so$infer$fit_logit_xy(s1, cbind(1, c(-4, -3, -2, -1, 1, 2, 3, 4)), c(0, 0, 0, 0, 1, 1, 1, 1)))

  # 7. Locked Phase 2 bindings inside `so$infer` refuse mutation.
  expect_error(so$infer$fit_ols <- NULL)
  expect_error(so$infer$ols_columns <- NULL)
})

test_that("so$infer rejects S3-classed atomic vectors (integer64/Date/POSIXct/difftime) and >=3D arrays", {
  # Simulated bit64::integer64 storing raw 64-bit integer bits inside REALSXP:
  # -0.0 represents NA_integer64_ (0x8000_0000_0000_0000) and 4.94e-324 is 1_i64.
  int64_vec <- structure(
    c(-0.0, 4.9406564584124654e-324, 9.8813129168249309e-324, 1.4821969375237396e-323),
    class = "integer64"
  )
  int64_scalar <- structure(4.9406564584124654e-324, class = "integer64")
  date_vec <- as.Date(c("2026-01-01", "2026-01-02", "2026-01-03", "2026-01-04"))
  posix_vec <- as.POSIXct(
    c("2026-01-01 00:00:00", "2026-01-02 00:00:00", "2026-01-03 00:00:00", "2026-01-04 00:00:00"),
    tz = "UTC"
  )
  diff_vec <- as.difftime(c(1, 2, 3, 4), units = "days")
  classed_lgl <- structure(c(TRUE, FALSE, TRUE, FALSE), class = "custom_lgl")
  classed_int <- structure(1:4, class = "custom_int")
  arr_3d <- array(as.double(1:8), dim = c(2L, 2L, 2L))
  arr_3d_4 <- array(as.double(1:4), dim = c(2L, 1L, 2L))
  classed_mat <- structure(cbind(1.0, c(0.0, 1.0, 0.0, 1.0)), class = "integer64")

  df_base <- data.frame(
    id = 1:4,
    t = c(0.0, 1.0, 0.0, 1.0),
    y = c(1.0, 3.0, 2.0, 4.0),
    yb = c(0.0, 1.0, 0.0, 1.0)
  )
  s <- so$infer$sample(df_base, unit = "id")
  x_mat <- cbind(1.0, df_base$t)
  st_ols <- so$infer$fit_ols_xy(s, x_mat, df_base$y)
  st_ols_f <- so$infer$fit_ols(s, y ~ t)
  p_gen <- so$infer$predict(st_ols, s, x_mat)
  est <- so$infer$mean_values(s, df_base$y)

  # 1. Vector, matrix, and scalar entry points reject S3-classed atomic objects & >=3D arrays.
  for (bad_vec in list(int64_vec, date_vec, posix_vec, diff_vec, classed_int, arr_3d, arr_3d_4)) {
    expect_error(so$infer$mean_values(s, bad_vec))
    expect_error(so$infer$residual_mean_values(p_gen, bad_vec))
    expect_error(so$infer$ols_xy(s, x_mat, bad_vec, 2L))
    expect_error(so$infer$fit_ols_xy(s, x_mat, bad_vec))
    expect_error(so$infer$fit_logit_xy(s, x_mat, bad_vec))
    expect_error(so$infer$ols_columns(s, list(rep(1.0, 4L), bad_vec), df_base$y, 2L))
    expect_error(so$infer$ols_columns(s, list(rep(1.0, 4L), p_gen), bad_vec, 2L))
    expect_error(so$infer$from_contributions(s, 0.0, bad_vec))
  }

  for (bad_mat in list(classed_mat, arr_3d)) {
    expect_error(so$infer$ols_xy(s, bad_mat, df_base$y, 2L))
    expect_error(so$infer$fit_ols_xy(s, bad_mat, df_base$y))
    expect_error(so$infer$fit_logit_xy(s, bad_mat, df_base$yb))
    expect_error(so$infer$predict(st_ols, s, bad_mat))
  }

  # Scalar slots (Ops, term_index, alpha, null, from_contributions value).
  # Use `[1L]` so S3 classes such as `difftime` are preserved (`[[1L]]` strips `difftime`).
  for (bad_sc in list(int64_scalar, matrix(1.0, 1L, 1L))) {
    expect_error(est + bad_sc)
    expect_error(bad_sc + est)
    expect_error(so$infer$infer(est, "hc0", null = bad_sc))
    expect_error(so$infer$from_contributions(s, bad_sc, rep(0.0, 4L)))
  }
  for (bad_ops_sc in list(date_vec[1L], posix_vec[1L], diff_vec[1L])) {
    # Date/POSIXt/difftime define their own S3 Ops methods, so R warns on incompatible
    # S3 group-generic dispatch before erroring.
    suppressWarnings(expect_error(est + bad_ops_sc))
    suppressWarnings(expect_error(bad_ops_sc + est))
    expect_error(so$infer$infer(est, "hc0", null = bad_ops_sc))
    expect_error(so$infer$from_contributions(s, bad_ops_sc, rep(0.0, 4L)))
  }
  expect_error(so$infer$ols_columns(s, list(rep(1.0, 4L), p_gen), df_base$y, int64_scalar))
  expect_error(so$infer$ols_columns(s, list(rep(1.0, 4L), p_gen), df_base$y, date_vec[1L]))
  expect_error(so$infer$ols_columns(s, list(rep(1.0, 4L), p_gen), df_base$y, diff_vec[1L]))

  # ID and mask slots reject S3-classed atomic vectors and multi-dimensional arrays.
  for (bad_id in list(int64_vec, date_vec, posix_vec, classed_int, matrix(1:4, 2L, 2L))) {
    expect_error(so$infer$sample_from_ids(bad_id))
    expect_error(so$infer$select(s, bad_id))
  }
  expect_error(so$infer$filter(s, classed_lgl))
  expect_error(so$infer$filter(s, matrix(c(TRUE, FALSE, TRUE, FALSE), 2L, 2L)))

  # 2. Table entry points reject S3-classed columns when referenced...
  df_s3 <- data.frame(
    id = 1:4,
    t = c(0.0, 1.0, 0.0, 1.0),
    y = c(1.0, 3.0, 2.0, 4.0),
    yb = c(0.0, 1.0, 0.0, 1.0)
  )
  df_s3$i64 <- int64_vec
  df_s3$dt <- date_vec
  df_s3$ts <- posix_vec
  df_s3$df_t <- diff_vec
  df_s3$cl_lgl <- classed_lgl
  df_s3$cl_int <- classed_int

  expect_error(so$infer$sample(df_s3, unit = "i64"))
  expect_error(so$infer$sample(df_s3, unit = "dt"))
  expect_error(so$infer$sample(df_s3, unit = "id", cluster = "i64"))
  expect_error(so$infer$sample(df_s3, unit = "id", cluster = "ts"))

  s_s3 <- so$infer$sample(df_s3, unit = "id")
  st_s3 <- so$infer$fit_ols(s_s3, y ~ t)
  p_s3 <- so$infer$predict_table(st_s3, s_s3)

  for (col_nm in c("i64", "dt", "ts", "df_t", "cl_int")) {
    expect_error(so$infer$mean(s_s3, col_nm))
    expect_error(so$infer$residual_mean(s_s3, p_s3, col_nm))
    expect_error(so$infer$ols(s_s3, stats::as.formula(paste("y ~", col_nm)), term = col_nm))
    expect_error(so$infer$fit_ols(s_s3, stats::as.formula(paste("y ~", col_nm))))
    expect_error(so$infer$fit_logit(s_s3, stats::as.formula(paste("yb ~", col_nm))))
  }
  expect_error(so$infer$mean(s_s3, "y", where = "cl_lgl"))

  df_bad_pred <- df_s3
  df_bad_pred$t <- int64_vec
  expect_error(so$infer$predict_table(st_s3, s_s3, data = df_bad_pred))
  df_bad_pred$t <- date_vec
  expect_error(so$infer$predict_table(st_s3, s_s3, data = df_bad_pred))

  # ...while unreferenced S3 columns (integer64, Date, POSIXct) in the same table are ignored.
  expect_equal(so$infer$mean(s_s3, "y")$.handle$value(), 2.5, tolerance = 1e-14)
  expect_equal(coef(st_s3), c(1.5, 2.0), tolerance = 1e-13)
  expect_equal(so$infer$residual_mean(s_s3, p_s3, "y")$.handle$value(), 0.0, tolerance = 1e-14)
})


# ============================================================================
# Phase 3B + 4A + 4B + 4C Parity Tests (TimeAxis, HAC/DK, Stage Contrasts,
# Paired Resampling, Joint Bayesian Posterior, Unified EvidenceReport)
# ============================================================================

test_that("TimeAxis enforces strict S3/sentinel/dim guards and propagates across select and filter", {
  df <- data.frame(
    id = c(10L, 20L, 30L, 40L),
    t_ok = c(1L, 2L, 3L, 4L),
    keep = c(TRUE, FALSE, TRUE, TRUE),
    y = c(1.0, 2.0, 3.0, 4.0)
  )
  s_no_time <- so$infer$sample(df, unit = "id")
  expect_false(s_no_time$.handle$has_time_axis())
  expect_output(print(s_no_time), "time_axis=none")

  s_time <- so$infer$sample(df, unit = "id", time = "t_ok")
  expect_true(s_time$.handle$has_time_axis())
  expect_output(print(s_time), "time_axis=yes")

  # Propagates across scrambled select() and filter().
  s_sel <- so$infer$select(s_time, c(40L, 10L, 30L))
  expect_true(s_sel$.handle$has_time_axis())
  s_flt <- so$infer$filter(s_time, "keep")
  expect_true(s_flt$.handle$has_time_axis())

  # Array-only constructor accepts exact integer/double time_ids and rejects invalid forms.
  s_ids_ok <- so$infer$sample_from_ids(1:4, time_ids = c(10, 11, 12, 13))
  expect_true(s_ids_ok$.handle$has_time_axis())

  bad_times <- list(
    c(1L, NA_integer_, 3L, 4L),
    c(1.0, NA_real_, 3.0, 4.0),
    c(1.0, NaN, 3.0, 4.0),
    c(1.0, Inf, 3.0, 4.0),
    c(1.0, -Inf, 3.0, 4.0),
    c(1.0, 2.5, 3.0, 4.0),
    c(1.0, 2.0, 3.0, 2^53 + 2),
    factor(c("t1", "t2", "t3", "t4")),
    as.Date("2025-01-01") + 0:3,
    as.POSIXct("2025-01-01 00:00:00", tz = "UTC") + 0:3,
    structure(c(1, 2, 3, 4), class = "integer64"),
    c(1L, 2L, 3L),
    matrix(1:4, nrow = 2L, ncol = 2L)
  )
  for (bt in bad_times) {
    expect_error(so$infer$sample_from_ids(1:4, time_ids = bt))
  }

  # Same guards on table-backed `time =` column.
  for (bt in list(
    c(1L, NA_integer_, 3L, 4L),
    c(1.0, 2.5, 3.0, 4.0),
    c(1.0, 2.0, 3.0, 2^53 + 2),
    factor(c("a", "b", "c", "d")),
    as.Date("2025-01-01") + 0:3,
    as.POSIXct("2025-01-01 00:00:00", tz = "UTC") + 0:3,
    structure(c(1, 2, 3, 4), class = "integer64")
  )) {
    df_bad <- df
    df_bad$t_bad <- bt
    expect_error(so$infer$sample(df_bad, unit = "id", time = "t_bad"))
  }
})

test_that("HAC and Driscoll-Kraay match analytical formulas, HC0/CR0 at lag 0, permutation invariance, and guards", {
  # 1. 1D regular time series (T = 48) with strong AR(1) serial correlation.
  n_t <- 48L
  tt <- seq_len(n_t)
  x <- sin(tt * 0.35) + 0.4 * cos(tt * 0.17)
  e <- numeric(n_t)
  e[1L] <- 0.5
  for (k in 2:n_t) {
    e[k] <- 0.65 * e[k - 1L] + sin(k * 1.1) * 0.4
  }
  y <- 1.5 + 2.0 * x + e
  ts_df <- data.frame(id = 1000L + tt, time = tt, x = x, y = y)

  s_ts <- so$infer$sample(ts_df, unit = "id", time = "time")
  mu_y <- so$infer$mean(s_ts, "y")
  slope_x <- so$infer$ols(s_ts, y ~ x, term = "x")

  # lags = 0L matches raw HC0 to < 1e-14.
  hc0_mu <- so$infer$infer(mu_y, vcov = "hc0")
  hac0_mu <- so$infer$infer(mu_y, vcov = "hac", lags = 0L)
  expect_equal(hac0_mu$vcov, "hac")
  expect_equal(hac0_mu$std_error, hc0_mu$std_error, tolerance = 1e-14)
  expect_equal(hac0_mu$statistic, hc0_mu$statistic, tolerance = 1e-14)

  # Exact analytical Bartlett(lags = 3L) variance for sample mean contributions c_t = (y_t - ybar) / T.
  c_t <- (y - mean(y)) / n_t
  l_max <- 3L
  v_nw <- sum(c_t^2)
  for (ell in seq_len(l_max)) {
    w_ell <- 1.0 - ell / (l_max + 1.0)
    v_nw <- v_nw + 2.0 * w_ell * sum(c_t[(ell + 1L):n_t] * c_t[seq_len(n_t - ell)])
  }
  hac3_mu <- so$infer$infer(mu_y, vcov = "hac", kernel = "bartlett", lags = 3L)
  expect_equal(hac3_mu$status, "ok")
  expect_equal(hac3_mu$std_error, sqrt(v_nw), tolerance = 1e-13)

  # Parzen, QuadraticSpectral, NW94, Andrews all produce finite positive SEs.
  for (res_hac in list(
    so$infer$infer(slope_x, vcov = "hac", kernel = "bartlett", auto = "nw94"),
    so$infer$infer(slope_x, vcov = "hac", kernel = "parzen", lags = 3L),
    so$infer$infer(slope_x, vcov = "hac", kernel = "parzen", auto = "andrews"),
    so$infer$infer(slope_x, vcov = "hac", kernel = "qs", bandwidth = 3.5),
    so$infer$infer(slope_x, vcov = "hac", kernel = "quadratic_spectral", auto = "andrews")
  )) {
    expect_equal(res_hac$status, "ok")
    expect_equal(res_hac$vcov, "hac")
    expect_true(is.finite(res_hac$std_error) && res_hac$std_error > 0)
  }

  # Root row permutation produces 0-ULP identical HAC SEs.
  perm_ts <- c(seq(n_t, 1L, by = -2L), seq(1L, n_t - 1L, by = 2L))
  ts_perm_df <- ts_df[perm_ts, , drop = FALSE]
  s_ts_perm <- so$infer$sample(ts_perm_df, unit = "id", time = "time")
  slope_perm <- so$infer$ols(s_ts_perm, y ~ x, term = "x")
  expect_identical(
    so$infer$infer(slope_x, vcov = "hac", kernel = "qs", auto = "andrews")$std_error,
    so$infer$infer(slope_perm, vcov = "hac", kernel = "qs", auto = "andrews")$std_error
  )

  # Optional live CRAN {sandwich} oracle check (never skips native assertions above).
  if (requireNamespace("sandwich", quietly = TRUE)) {
    fit_lm <- stats::lm(y ~ x, data = ts_df)
    nw_r <- sqrt(diag(sandwich::NeweyWest(fit_lm, lag = 3L, prewhite = FALSE, adjust = FALSE)))[["x"]]
    nw_so <- so$infer$infer(slope_x, vcov = "hac", kernel = "bartlett", lags = 3L)$std_error
    expect_equal(nw_so, nw_r, tolerance = 1e-12)

    qs_r <- sqrt(diag(sandwich::kernHAC(
      fit_lm,
      kernel = "Quadratic Spectral",
      bw = 3.5,
      prewhite = FALSE,
      adjust = FALSE
    )))[["x"]]
    qs_so <- so$infer$infer(slope_x, vcov = "hac", kernel = "qs", bandwidth = 3.5)$std_error
    expect_equal(qs_so, qs_r, tolerance = 1e-12)
  }

  # 2. Panel Driscoll-Kraay (4 entities x 10 time periods = 40 rows).
  n_ent <- 4L
  n_per <- 10L
  panel_df <- expand.grid(entity = seq_len(n_ent), time = seq_len(n_per))
  panel_df$id <- seq_len(nrow(panel_df))
  panel_df$x <- sin(panel_df$time * 0.5 + panel_df$entity * 0.3)
  shock_t <- cos(panel_df$time * 0.7) * 0.8
  panel_df$y <- 1.0 + 1.5 * panel_df$x + shock_t + 0.2 * panel_df$entity

  s_panel <- so$infer$sample(panel_df, unit = "id", cluster = "time", time = "time")
  est_panel <- so$infer$ols(s_panel, y ~ x, term = "x")

  # 1D HAC on duplicate panel timestamps fails loudly directing caller to driscoll_kraay.
  expect_error(
    so$infer$infer(est_panel, vcov = "hac", lags = 2L),
    "driscoll_kraay|duplicate|Driscoll"
  )

  # Driscoll-Kraay at lags = 0L matches one-way time CR0 to < 1e-14.
  cr0_time <- so$infer$infer(est_panel, vcov = "cr0")
  dk0 <- so$infer$infer(est_panel, vcov = "driscoll_kraay", lags = 0L)
  expect_equal(dk0$vcov, "driscoll_kraay")
  expect_equal(dk0$std_error, cr0_time$std_error, tolerance = 1e-14)

  # Driscoll-Kraay Bartlett(lags = 2L) matches period-aggregated analytical Newey-West formula.
  mu_panel <- so$infer$mean(s_panel, "y")
  c_panel <- (panel_df$y - mean(panel_df$y)) / nrow(panel_df)
  period_scores <- as.numeric(tapply(c_panel, panel_df$time, sum))
  v_dk <- sum(period_scores^2)
  for (ell in 1:2) {
    w_ell <- 1.0 - ell / 3.0
    v_dk <- v_dk + 2.0 * w_ell * sum(period_scores[(ell + 1L):n_per] * period_scores[seq_len(n_per - ell)])
  }
  dk2_mu <- so$infer$infer(mu_panel, vcov = "driscoll_kraay", kernel = "bartlett", lags = 2L)
  expect_equal(dk2_mu$std_error, sqrt(v_dk), tolerance = 1e-13)

  # Period-order permutation yields 0-ULP identical Driscoll-Kraay SEs; arbitrary full-row
  # permutation with OLS refit agrees to < 1e-14 (within QR/within-period summation ULP).
  perm_periods <- order(-panel_df$time, panel_df$entity)
  s_panel_pperm <- so$infer$sample(panel_df[perm_periods, , drop = FALSE], unit = "id", time = "time")
  mu_panel_pperm <- so$infer$mean(s_panel_pperm, "y")
  expect_identical(
    so$infer$infer(mu_panel, vcov = "driscoll_kraay", kernel = "bartlett", auto = "nw94")$std_error,
    so$infer$infer(mu_panel_pperm, vcov = "driscoll_kraay", kernel = "bartlett", auto = "nw94")$std_error
  )
  perm_p <- rev(seq_len(nrow(panel_df)))
  s_panel_perm <- so$infer$sample(panel_df[perm_p, , drop = FALSE], unit = "id", time = "time")
  est_panel_perm <- so$infer$ols(s_panel_perm, y ~ x, term = "x")
  expect_equal(
    so$infer$infer(est_panel, vcov = "driscoll_kraay", kernel = "bartlett", auto = "nw94")$std_error,
    so$infer$infer(est_panel_perm, vcov = "driscoll_kraay", kernel = "bartlett", auto = "nw94")$std_error,
    tolerance = 1e-14
  )

  # 3. Mutual exclusion & invalid parameter guards.
  expect_error(so$infer$infer(mu_y, vcov = "hc0", lags = 2L))
  expect_error(so$infer$infer(mu_y, vcov = "hc0", kernel = "bartlett"))
  expect_error(so$infer$infer(mu_y, vcov = "hc0", bandwidth = 2.0))
  expect_error(so$infer$infer(mu_y, vcov = "hc0", auto = "nw94"))
  expect_error(so$infer$infer(est_panel, vcov = "cr0", lags = 1L))
  expect_error(so$infer$infer(mu_y, vcov = "hac"))
  expect_error(so$infer$infer(mu_y, vcov = "hac", lags = 2L, auto = "nw94"))
  expect_error(so$infer$infer(mu_y, vcov = "hac", lags = 2L, bandwidth = 3.0))
  expect_error(so$infer$infer(mu_y, vcov = "hac", bandwidth = 3.0, auto = "andrews"))
  expect_error(so$infer$infer(mu_y, vcov = "hac", lags = -1L))
  expect_error(so$infer$infer(mu_y, vcov = "hac", lags = 1.5))
  expect_error(so$infer$infer(mu_y, vcov = "hac", lags = TRUE))
  expect_error(so$infer$infer(mu_y, vcov = "hac", lags = NA_integer_))
  expect_error(so$infer$infer(mu_y, vcov = "hac", bandwidth = NA_real_))
  expect_error(so$infer$infer(mu_y, vcov = "hac", bandwidth = -1.0))
})

test_that("Phase 3B stage multi-contrast reuse matches individual Estimates across HC0, CR0, HAC, and DK", {
  d48 <- dyadic48_r_data()
  df <- d48$df
  df$time_1d <- seq_len(nrow(df))
  df$time_panel <- ((seq_len(nrow(df)) - 1L) %% 12L) + 1L

  s_1d <- so$infer$sample(df, unit = "id", cluster = "cluster", time = "time_1d")
  st_ols <- so$infer$fit_ols(s_1d, y2 ~ t + x1 + z)
  st_logit <- so$infer$fit_logit(s_1d, y_bin ~ t + x1 + z)

  # 1-based stage_coef and stage_term match each other and direct Ops contrast.
  c_t <- so$infer$stage_coef(st_ols, 2L)
  t_t <- so$infer$stage_term(st_ols, "t")
  c_x1 <- so$infer$stage_term(st_ols, "x1")
  contrast_diff <- so$infer$stage_contrast(st_ols, c(0, 1, -1, 0))
  expect_equal(c_t$.handle$value(), t_t$.handle$value(), tolerance = 1e-14)
  expect_equal(contrast_diff$.handle$value(), (t_t - c_x1)$.handle$value(), tolerance = 1e-14)

  c_mat <- cbind(c(1, 0, 0, 0), c(0, 1, -1, 0), c(0, 0, 1, 1))

  for (st in list(st_ols, st_logit)) {
    # Formula-fitted stage infer_coefs is named by design terms.
    for (cfg in list(
      list(vcov = "hc0", lags = NULL, kernel = NULL),
      list(vcov = "cr0", lags = NULL, kernel = NULL),
      list(vcov = "hac", lags = 2L, kernel = "bartlett")
    )) {
      coefs_res <- so$infer$infer_coefs(
        st,
        vcov = cfg$vcov,
        lags = cfg$lags,
        kernel = cfg$kernel
      )
      expect_identical(names(coefs_res), c("(Intercept)", "t", "x1", "z"))
      for (j in seq_along(coefs_res)) {
        expect_s3_class(coefs_res[[j]], "so_infer_result")
        indiv <- so$infer$infer(
          so$infer$stage_coef(st, j),
          vcov = cfg$vcov,
          lags = cfg$lags,
          kernel = cfg$kernel
        )
        expect_equal(coefs_res[[j]]$estimate, indiv$estimate, tolerance = 1e-14)
        expect_equal(coefs_res[[j]]$std_error, indiv$std_error, tolerance = 1e-13)
      }

      contr_res <- so$infer$infer_contrasts(
        st,
        c_mat,
        vcov = cfg$vcov,
        lags = cfg$lags,
        kernel = cfg$kernel
      )
      expect_length(contr_res, 3L)
      for (k in seq_len(3L)) {
        expect_s3_class(contr_res[[k]], "so_infer_result")
        indiv_c <- so$infer$infer(
          so$infer$stage_contrast(st, c_mat[, k]),
          vcov = cfg$vcov,
          lags = cfg$lags,
          kernel = cfg$kernel
        )
        expect_equal(contr_res[[k]]$estimate, indiv_c$estimate, tolerance = 1e-14)
        expect_equal(contr_res[[k]]$std_error, indiv_c$std_error, tolerance = 1e-13)
      }
    }
  }

  # Panel Driscoll-Kraay on array-fitted stage returns unnamed list of length p.
  s_dk <- so$infer$sample(df, unit = "id", time = "time_panel")
  x_mat <- cbind(1, df$t, df$x1, df$z)
  st_ols_xy <- so$infer$fit_ols_xy(s_dk, x_mat, df$y2)
  coefs_dk <- so$infer$infer_coefs(st_ols_xy, vcov = "driscoll_kraay", lags = 2L)
  expect_null(names(coefs_dk))
  expect_length(coefs_dk, 4L)
  indiv_dk2 <- so$infer$infer(
    so$infer$stage_coef(st_ols_xy, 2L),
    vcov = "driscoll_kraay",
    lags = 2L
  )
  expect_equal(coefs_dk[[2L]]$std_error, indiv_dk2$std_error, tolerance = 1e-14)

  # Invalid 1-based indices rejected loudly.
  expect_error(so$infer$stage_coef(st_ols, 0L))
  expect_error(so$infer$stage_coef(st_ols, -1L))
  expect_error(so$infer$stage_coef(st_ols, NA_integer_))
  expect_error(so$infer$stage_coef(st_ols, 99L))
  expect_error(so$infer$stage_term(st_ols_xy, "t"))
})

test_that("Phase 4A ResamplingPlan and BootstrapEstimate enforce nominal pairing, subgroup NA safety, BCa, and 64-bit seeds", {
  # Build a rich 40-row clustered dataset with out-of-subgroup NA in `late`.
  n <- 40L
  idx <- seq_len(n)
  df <- data.frame(
    id = 100L + idx,
    site = c(rep(1L, 6L), rep(2L, 8L), rep(3L, 10L), rep(4L, 6L), rep(5L, 10L)),
    time = idx,
    t = as.double(idx %% 2L),
    x = sin(idx * 0.4),
    y7 = 10.0 + 2.0 * (idx %% 2L) + 0.5 * cos(idx * 0.3),
    late = 4.0 + 1.5 * (idx %% 2L) + 0.3 * sin(idx * 0.7)
  )
  df$y30 <- df$y7 + df$late
  df$control <- df$t == 0
  df_with_oos_na <- df
  df_with_oos_na$late[!df_with_oos_na$control] <- NA_real_

  s <- so$infer$sample(df, unit = "id", cluster = "site", time = "time")
  plan1 <- so$infer$resampling_plan(s, scheme = "iid", n_replicates = 200L, seed = 42L)
  plan2 <- so$infer$resampling_plan(s, scheme = "iid", n_replicates = 200L, seed = 42L)
  expect_s3_class(plan1, "so_infer_resampling_plan")
  expect_output(print(plan1), "so_infer_resampling_plan")
  expect_true(plan1$.handle$same_plan(plan1$.handle))
  expect_false(plan1$.handle$same_plan(plan2$.handle))

  # Nominal plan identity: identical config on distinct plan instances cannot be paired.
  b_p1 <- so$infer$bootstrap_mean(plan1, "y7")
  b_p2 <- so$infer$bootstrap_mean(plan2, "y7")
  expect_s3_class(b_p1, "so_infer_bootstrap")
  expect_output(print(b_p1), "so_infer_bootstrap")
  expect_false(b_p1$.handle$same_plan(b_p2$.handle))
  expect_error(b_p1 - b_p2)

  # Subgroup bootstrap_mean tolerates out-of-subgroup NA_real_ in `late`.
  s_na <- so$infer$sample(df_with_oos_na, unit = "id", cluster = "site")
  plan_na <- so$infer$resampling_plan(s_na, scheme = "iid", n_replicates = 200L, seed = 42L)
  a <- so$infer$bootstrap_ols(plan_na, y7 ~ t, term = "t")
  b <- so$infer$bootstrap_ols(plan_na, y30 ~ t, term = "t")
  m_ctrl <- so$infer$bootstrap_mean(plan_na, "late", where = "control")
  expect_true(a$.handle$same_plan(m_ctrl$.handle))

  # Paired Ops algebra including unary and reverse scalar operations.
  lift <- (b - a) / m_ctrl
  expect_equal(lift$.handle$estimate(), (b$.handle$estimate() - a$.handle$estimate()) / m_ctrl$.handle$estimate(), tolerance = 1e-14)
  expect_equal((1 - b)$.handle$estimate(), 1.0 - b$.handle$estimate(), tolerance = 1e-14)
  expect_equal((1 / m_ctrl)$.handle$estimate(), 1.0 / m_ctrl$.handle$estimate(), tolerance = 1e-14)
  expect_equal((2 + a)$.handle$estimate(), 2.0 + a$.handle$estimate(), tolerance = 1e-14)
  expect_equal((3 * a)$.handle$estimate(), 3.0 * a$.handle$estimate(), tolerance = 1e-14)
  expect_equal((-a)$.handle$estimate(), -a$.handle$estimate(), tolerance = 1e-14)
  expect_equal((+a)$.handle$estimate(), a$.handle$estimate(), tolerance = 1e-14)

  # All 5 CI methods succeed on iid paired lift.
  for (m_ci in c("bca", "percentile", "basic", "normal", "normal_bias_corrected")) {
    ci <- so$infer$bootstrap_ci(lift, method = m_ci, conf_level = 0.95)
    expect_true(is.list(ci) && ci$lower < ci$upper && ci$level == 0.95, info = m_ci)
  }

  # bootstrap_ols rejects strict subgroup `where`, bootstrap_ols_xy enforces 1-based term_index.
  expect_error(so$infer$bootstrap_ols(plan_na, y7 ~ t, term = "t", where = "control"), "UnsupportedOperation|filter")
  b_xy <- so$infer$bootstrap_ols_xy(plan1, cbind(1, df$t), df$y7, term_index = 2L)
  b_f <- so$infer$bootstrap_ols(plan1, y7 ~ t, term = "t")
  expect_equal(b_xy$.handle$estimate(), b_f$.handle$estimate(), tolerance = 1e-14)
  expect_equal(b_xy$.handle$std_error(), b_f$.handle$std_error(), tolerance = 1e-14)
  expect_error(so$infer$bootstrap_ols_xy(plan1, cbind(1, df$t), df$y7, term_index = 0L))

  # Unbalanced one-way cluster plan supports BCa; moving_block supports percentile but rejects BCa.
  plan_cl <- so$infer$resampling_plan(s, scheme = "cluster", n_replicates = 200L, seed = 101L)
  expect_equal(plan_cl$.handle$n_clusters(), 5L)
  b_cl <- so$infer$bootstrap_mean(plan_cl, "y7")
  ci_cl <- so$infer$bootstrap_ci(b_cl, method = "bca")
  expect_true(is.list(ci_cl) && ci_cl$lower < ci_cl$upper)

  plan_mb <- so$infer$resampling_plan(s, scheme = "moving_block", n_replicates = 150L, seed = 7L, block_length = 4L)
  b_mb <- so$infer$bootstrap_mean_values(plan_mb, df$y7)
  ci_mb_p <- so$infer$bootstrap_ci(b_mb, method = "percentile")
  expect_true(is.list(ci_mb_p) && ci_mb_p$lower < ci_mb_p$upper)
  expect_error(so$infer$bootstrap_ci(b_mb, method = "bca"), "UnsupportedOperation|BCa|TimeBlock|block")

  plan_sb <- so$infer$resampling_plan(s, scheme = "stationary_block", n_replicates = 100L, seed = 9L, avg_block_len = 4.0)
  expect_equal(plan_sb$.handle$scheme(), "stationary_block")

  # Degenerate constant & zero-straddling ratio withhold CI as NULL.
  b_deg <- b_f - b_f
  expect_equal(b_deg$.handle$status(), "degenerate")
  expect_null(so$infer$bootstrap_ci(b_deg, method = "percentile"))

  y_zero <- df$x - mean(df$x)
  b_zero_den <- so$infer$bootstrap_mean_values(plan1, y_zero)
  b_unstable <- b_f / b_zero_den
  expect_equal(b_unstable$.handle$status(), "unstable_denominator")
  expect_null(so$infer$bootstrap_ci(b_unstable, method = "percentile"))

  # Lossless 64-bit R double seed (2^40) works; invalid seeds fail loudly.
  big_seed <- 2^40
  plan_big <- so$infer$resampling_plan(s, scheme = "iid", n_replicates = 50L, seed = big_seed)
  expect_identical(plan_big$.handle$seed(), big_seed)
  expect_error(so$infer$resampling_plan(s, scheme = "iid", n_replicates = 50L, seed = -1))
  expect_error(so$infer$resampling_plan(s, scheme = "iid", n_replicates = 50L, seed = 1.5))
  expect_error(so$infer$resampling_plan(s, scheme = "iid", n_replicates = 50L, seed = 2^53 + 2))
  expect_error(so$infer$resampling_plan(s, scheme = "iid", n_replicates = 50L, seed = NA_real_))
  expect_error(so$infer$resampling_plan(s, scheme = "iid", n_replicates = 50L, seed = TRUE))
})

test_that("Phase 4B PosteriorEstimate preserves 0-ULP 2D draws, chain diagnostics, pairing, and Cauchy protection", {
  m <- so_bayes_model()
  m$normal("a", 2.0, 1.0)
  m$normal("b", 5.0, 1.0)
  m$observe_normal("ya", mu = "a", sigma = 0.5, y = c(2.1, 1.9, 2.2, 2.0, 1.8))
  m$observe_normal("yb", mu = "b", sigma = 0.5, y = c(5.2, 4.9, 5.1, 5.0, 4.8))

  idata1 <- so_sample_nuts(m, n_chains = 2L, n_warmup = 60L, n_draws = 80L, seed = 42L)
  idata2 <- so_sample_nuts(m, n_chains = 2L, n_warmup = 60L, n_draws = 80L, seed = 43L)

  p_a <- so$infer$posterior(idata1, "a")
  p_b <- so$bayes$posterior_estimate(idata1, "b")
  p_a2 <- so$infer$posterior(idata2, "a")

  expect_s3_class(p_a, "so_infer_posterior")
  expect_output(print(p_a), "so_infer_posterior")
  expect_true(p_a$.handle$same_plan(p_b$.handle))
  expect_false(p_a$.handle$same_plan(p_a2$.handle))

  # 0-ULP bit-identical column-major (n_chains x n_draws) matrix parity with so_bayes_draws().
  d_post <- so$infer$posterior_draws(p_a)
  d_bayes <- so_bayes_draws(idata1, "a")
  expect_identical(dim(d_post), c(2L, 80L))
  expect_identical(d_post, d_bayes)

  # Paired Ops algebra preserves 2D chain geometry and diagnostics.
  p_diff <- p_b - p_a
  expect_identical(dim(so$infer$posterior_draws(p_diff)), c(2L, 80L))
  expect_equal(so$infer$posterior_draws(p_diff), so_bayes_draws(idata1, "b") - d_bayes, tolerance = 1e-14)
  sum_diff <- so$infer$posterior_summary(p_diff)
  expect_equal(sum_diff$status, "ok")
  expect_identical(sum_diff$n_chains, 2L)
  expect_identical(sum_diff$n_draws, 80L)
  expect_true(is.finite(sum_diff$r_hat) && sum_diff$r_hat > 0)
  expect_true(is.finite(sum_diff$ess_bulk) && sum_diff$ess_bulk > 0)
  expect_true(is.finite(sum_diff$ess_tail) && sum_diff$ess_tail > 0)
  expect_true(is.finite(sum_diff$mcse_mean) && sum_diff$mcse_mean > 0)
  expect_true(is.finite(sum_diff$mcse_sd) && sum_diff$mcse_sd > 0)

  ci_eti <- so$infer$posterior_ci(p_diff, kind = "equal_tailed", prob = 0.95)
  ci_hpd <- so$infer$posterior_ci(p_diff, kind = "shortest_hpd", prob = 0.95)
  expect_true(ci_eti$lower < ci_eti$upper && ci_eti$level == 0.95)
  expect_true(ci_hpd$lower < ci_hpd$upper && ci_hpd$level == 0.95)

  # Reverse & unary scalar Ops.
  expect_equal((10 - p_a)$.handle$mean(), 10.0 - p_a$.handle$mean(), tolerance = 1e-12)
  expect_equal((1 / (p_a + 100))$.handle$mean(), mean(1 / (d_bayes + 100)), tolerance = 1e-12)
  expect_equal((-p_a)$.handle$mean(), -p_a$.handle$mean(), tolerance = 1e-13)
  expect_equal((+p_a)$.handle$mean(), p_a$.handle$mean(), tolerance = 1e-14)

  # Cross-run pairing fails loudly.
  expect_error(p_a - p_a2)

  # Degenerate constant chain withholds CI and reports finite r_hat = 1.0 (never NaN).
  p_deg <- p_a - p_a
  expect_equal(p_deg$.handle$status(), "degenerate")
  expect_null(so$infer$posterior_ci(p_deg))
  sum_deg <- so$infer$posterior_summary(p_deg)
  expect_equal(sum_deg$status, "degenerate")
  expect_equal(sum_deg$r_hat, 1.0, tolerance = 1e-14)
  expect_identical(sum_deg$sd, 0.0)
  expect_identical(sum_deg$mcse_mean, 0.0)
  expect_identical(sum_deg$mcse_sd, 0.0)

  # Zero-straddling ratio denominator -> unstable_denominator withholds CI, mcse_mean, mcse_sd.
  p_centered <- p_a - p_a$.handle$mean()
  p_unstable <- p_b / p_centered
  expect_equal(p_unstable$.handle$status(), "unstable_denominator")
  expect_null(so$infer$posterior_ci(p_unstable))
  sum_un <- so$infer$posterior_summary(p_unstable)
  expect_equal(sum_un$status, "unstable_denominator")
  expect_null(sum_un$mcse_mean)
  expect_null(sum_un$mcse_sd)

  # Laplace idata also bridges cleanly into PosteriorEstimate.
  lap <- so_fit_laplace(m, n_draws = 60L, seed = 7L)
  p_lap <- so$infer$posterior(lap, "a")
  expect_equal(dim(so$infer$posterior_draws(p_lap)), c(1L, 60L))
})

test_that("Phase 4C unified EvidenceReport spans all 4 inputs, enforces zero leakage, and survives gc()", {
  sentinel_uid <- 987654321L
  sentinel_cid <- 876543219L

  build_all_handles <- function() {
    n <- 24L
    idx <- seq_len(n)
    df <- data.frame(
      id = sentinel_uid + idx - 1L,
      grp = sentinel_cid + ((idx - 1L) %/% 4L),
      tm = idx,
      t = as.double(idx %% 2L),
      y = 3.0 + 1.25 * (idx %% 2L) + 0.4 * sin(idx * 0.5)
    )
    s <- so$infer$sample(df, unit = "id", cluster = "grp", time = "tm")
    est <- so$infer$ols(s, y ~ t, term = "t")
    exp_obj <- so$infer$explain(est, vcov = "hac", kernel = "bartlett", lags = 2L)

    plan <- so$infer$resampling_plan(s, scheme = "cluster", n_replicates = 120L, seed = 42L)
    boot <- so$infer$bootstrap_mean(plan, "y")

    m <- so_bayes_model()
    m$normal("mu", 0.0, 5.0)
    m$observe_normal("y", mu = "mu", sigma = 1.0, y = c(1.0, 1.2, 0.9, 1.1))
    idata <- so_sample_nuts(m, n_chains = 2L, n_warmup = 40L, n_draws = 60L, seed = 11L)
    post <- so$infer$posterior(idata, "mu")

    list(est = est, exp = exp_obj, boot = boot, post = post)
  }

  handles <- build_all_handles()
  gc() # Source data.frame, sample, plan, and idata are all dropped.

  check_ev <- function(ev, ev_json, expected_paradigm) {
    expect_s3_class(ev, "so_infer_evidence")
    expect_output(print(ev), "StatOxide EvidenceReport")
    expect_identical(ev$schema_version, 1L)
    expect_identical(ev$paradigm, expected_paradigm)
    expect_true(is.character(ev$diagnostics))
    expect_true(is.list(ev$method) && length(ev$method) > 0L)
    expect_true(length(ev$verified_checks) > 0L)
    expect_true(length(ev$unverified_assumptions) > 0L)

    chk_codes <- vapply(ev$verified_checks, function(x) x$code, character(1L))
    asm_codes <- vapply(ev$unverified_assumptions, function(x) x$code, character(1L))
    expect_length(intersect(chk_codes, asm_codes), 0L)

    expect_true(is.character(ev_json) && length(ev_json) == 1L)
    expect_true(grepl('"schema_version":1', ev_json, fixed = TRUE))
    expect_false(grepl(as.character(sentinel_uid), ev_json, fixed = TRUE))
    expect_false(grepl(as.character(sentinel_cid), ev_json, fixed = TRUE))
    expect_false(grepl('"draws"', ev_json, fixed = TRUE))
    expect_false(grepl('"replicates"', ev_json, fixed = TRUE))
  }

  # 1. Estimate -> EvidenceReport (list & json)
  ev_est <- so$infer$evidence(handles$est, vcov = "hac", kernel = "bartlett", lags = 2L, format = "list")
  ev_est_json <- so$infer$evidence(handles$est, vcov = "hac", kernel = "bartlett", lags = 2L, format = "json")
  check_ev(ev_est, ev_est_json, "first_order_asymptotic")

  # 2. Explanation -> EvidenceReport matches Estimate byte-for-byte in JSON & rejects extra args.
  ev_exp <- so$infer$evidence(handles$exp, format = "list")
  ev_exp_json <- so$infer$evidence(handles$exp, format = "json")
  check_ev(ev_exp, ev_exp_json, "first_order_asymptotic")
  expect_identical(ev_exp_json, ev_est_json)
  expect_error(so$infer$evidence(handles$exp, vcov = "hc0"))

  # 3. BootstrapEstimate -> EvidenceReport
  ev_boot <- so$infer$evidence(handles$boot, method = "bca", conf_level = 0.95, format = "list")
  ev_boot_json <- so$infer$evidence(handles$boot, method = "bca", conf_level = 0.95, format = "json")
  check_ev(ev_boot, ev_boot_json, "resampling_bootstrap")

  # 4. PosteriorEstimate -> EvidenceReport
  ev_post <- so$infer$evidence(handles$post, kind = "shortest_hpd", prob = 0.95, format = "list")
  ev_post_json <- so$infer$evidence(handles$post, kind = "shortest_hpd", prob = 0.95, format = "json")
  check_ev(ev_post, ev_post_json, "bayesian_posterior")

  # Invalid input class & invalid format rejected cleanly.
  expect_error(so$infer$evidence(list(a = 1)))
  expect_error(so$infer$evidence(handles$exp, format = "xml"))
})
