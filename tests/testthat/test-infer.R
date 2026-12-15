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
