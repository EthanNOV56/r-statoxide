test_that("Wave A2a so_etable aligns OLS/GLM/FeOls/IV/Cox/AFT across all 5 formats with proper escaping", {
  set.seed(2026)
  n <- 90L
  fe <- rep(seq_len(15L), each = 6L)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  z1 <- rnorm(n)
  z2 <- rnorm(n)
  u <- rnorm(n, sd = 0.5)
  d <- 0.8 * z1 + 0.6 * z2 + 0.3 * x1 + 0.4 * u + rnorm(n, sd = 0.3)
  y <- 1.5 + 2.0 * x1 - 0.9 * x2 + 0.3 * (fe %% 5L) + u
  y_iv <- 0.8 + 1.6 * d + 0.7 * x1 + u
  y_bin <- as.double(rbinom(n, 1L, plogis(-0.2 + 1.1 * x1 - 0.6 * x2)))
  time_s <- rexp(n, rate = exp(-0.4 + 0.5 * x1 - 0.3 * x2)) + 0.05
  event_s <- as.integer(runif(n) < 0.78)

  df <- data.frame(
    y = y,
    y_iv = y_iv,
    y_bin = y_bin,
    x1 = x1,
    x2 = x2,
    d = d,
    z1 = z1,
    z2 = z2,
    fe = fe,
    time = time_s,
    event = event_s
  )

  m_ols <- so_ols(y ~ x1 + x2, data = df, vcov = "HC1")
  m_glm <- so_glm(y_bin ~ x1 + x2, data = df, family = "binomial")
  m_fe <- so_feols(y ~ x1 + x2 | fe, data = df, vcov = "HC1")
  m_iv <- so_iv(y_iv ~ x1 | (d ~ z1 + z2), data = df, vcov = "HC1")
  m_cox <- so_cox_ph(Surv(time, event) ~ x1 + x2, data = df, robust = TRUE)
  m_aft <- so_aft(Surv(time, event) ~ x1 + x2, df, family = "weibull")

  mods <- list(
    OLS = m_ols,
    Logit = m_glm,
    `FE-OLS` = m_fe,
    IV = m_iv,
    `Cox PH` = m_cox,
    Weibull = m_aft
  )

  # All 5 output formats via both Layer-1 so_etable() and Layer-2 so$etable()
  for (fmt in c("console", "markdown", "latex", "html", "typst")) {
    out <- so_etable(
      mods,
      title = "Cross-Domain Model Comparison",
      fmt = fmt,
      digits = 3L,
      notes = c("Heterogeneous models aligned on x1 and x2.")
    )
    expect_true(is.character(out) && length(out) == 1L && nzchar(out), info = fmt)
    expect_identical(
      out,
      so$etable(
        mods,
        title = "Cross-Domain Model Comparison",
        fmt = fmt,
        digits = 3L,
        notes = c("Heterogeneous models aligned on x1 and x2.")
      )
    )
    expect_true(grepl("OLS", out, fixed = TRUE), info = fmt)
    expect_true(grepl("Logit", out, fixed = TRUE), info = fmt)
    expect_true(grepl("FE-OLS", out, fixed = TRUE), info = fmt)
    expect_true(grepl("Cox PH", out, fixed = TRUE), info = fmt)
    expect_true(grepl("Weibull", out, fixed = TRUE), info = fmt)
    expect_true(grepl("x1", out, fixed = TRUE), info = fmt)
    expect_true(grepl("x2", out, fixed = TRUE), info = fmt)
    expect_true(grepl("Concordance", out, fixed = TRUE), info = fmt)
  }

  # Format-specific structural tokens
  md_out <- so_etable(mods, fmt = "markdown")
  tex_out <- so_etable(mods, fmt = "latex")
  html_out <- so_etable(mods, fmt = "html")
  typ_out <- so_etable(mods, fmt = "typst")
  expect_true(grepl("| ---", md_out, fixed = TRUE) || grepl("|---", md_out, fixed = TRUE))
  expect_true(grepl("\\toprule", tex_out, fixed = TRUE))
  expect_true(grepl("\\bottomrule", tex_out, fixed = TRUE))
  expect_true(grepl("<table", html_out, fixed = TRUE))
  expect_true(grepl("</table>", html_out, fixed = TRUE))
  expect_true(grepl("#table(", typ_out, fixed = TRUE))

  # Single model direct input + stars / uncertainty / intercept_pos / fe_display / keep / drop / rename
  single_out <- so_etable(m_ols, stars = "econ", uncertainty = "ci", intercept_pos = "last")
  expect_true(grepl("[", single_out, fixed = TRUE))
  expect_true(grepl("p < 0.01", single_out, fixed = TRUE))
  pos_x1 <- regexpr("x1", single_out, fixed = TRUE)
  pos_int <- regexpr("(Intercept)", single_out, fixed = TRUE)
  expect_gt(as.integer(pos_int), as.integer(pos_x1))

  no_stars <- so_etable(list(m_ols, m_fe), stars = "none", uncertainty = "p", fe_display = "count")
  expect_false(grepl("Signif. codes", no_stars, fixed = TRUE))
  expect_true(grepl("p=", no_stars, fixed = TRUE))
  expect_true(grepl("Yes (15)", no_stars, fixed = TRUE))

  fe_hidden <- so_etable(list(m_ols, m_fe), fe_display = "none", uncertainty = "t")
  expect_false(grepl("FE: fe", fe_hidden, fixed = TRUE))

  filtered <- so_etable(
    list(m_ols, m_fe),
    names = c("Spec A", "Spec B"),
    keep = c("x1", "x2"),
    drop = "x2",
    rename = c(x1 = "Treatment_Effect")
  )
  expect_true(grepl("Spec A", filtered, fixed = TRUE))
  expect_true(grepl("Treatment_Effect", filtered, fixed = TRUE))
  expect_false(grepl("x2", filtered, fixed = TRUE))
  expect_false(grepl("(Intercept)", filtered, fixed = TRUE))

  # Adversarial escaping across LaTeX, Typst, Markdown, and HTML
  adv_title <- "Q1 & Q2: 50% <script>alert(1)</script> [a_b] $10 #1 | *bold*"
  adv_rename <- c(x1 = "x_1 & 100% #tag | *star* [br]")
  adv_note <- "Note: a_b & c% $x #y <tag> | *em*"

  tex_adv <- so_etable(m_ols, title = adv_title, rename = adv_rename, notes = adv_note, fmt = "latex")
  expect_true(grepl("\\_", tex_adv, fixed = TRUE))
  expect_true(grepl("\\%", tex_adv, fixed = TRUE))
  expect_true(grepl("\\&", tex_adv, fixed = TRUE))
  expect_true(grepl("\\#", tex_adv, fixed = TRUE))
  expect_true(grepl("\\$", tex_adv, fixed = TRUE))

  html_adv <- so_etable(m_ols, title = adv_title, rename = adv_rename, notes = adv_note, fmt = "html")
  expect_false(grepl("<script>", html_adv, fixed = TRUE))
  expect_true(grepl("&lt;script&gt;", html_adv, fixed = TRUE))
  expect_true(grepl("&amp;", html_adv, fixed = TRUE))

  md_adv <- so_etable(m_ols, title = adv_title, rename = adv_rename, notes = adv_note, fmt = "markdown")
  expect_true(grepl("\\|", md_adv, fixed = TRUE))

  typ_adv <- so_etable(m_ols, title = adv_title, rename = adv_rename, notes = adv_note, fmt = "typst")
  expect_true(grepl("\\#", typ_adv, fixed = TRUE))
  expect_true(grepl("\\$", typ_adv, fixed = TRUE))

  # Negative / refusal checks
  expect_error(so_etable(list()))
  expect_error(so_etable(list(m_ols), names = c("A", "B")))
  expect_error(so_etable(list(m_ols), digits = TRUE))
  expect_error(so_etable(list(m_ols), digits = 16L))
  expect_error(so_etable(list(m_ols), rename = c("Unnamed")))
  expect_error(so_etable(list(123)))
})

test_that("Wave A1c weighted Cox PH satisfies Frequency replication, Analytic/Sampling scale invariance, and Sampling !robust refusal", {
  set.seed(3001)
  n <- 40L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  # Introduce tied event times explicitly to exercise Efron frequency replication
  raw_t <- round(rexp(n, rate = exp(0.3 * x1 - 0.2 * x2)), 1L) + 0.2
  ev <- as.integer(runif(n) < 0.8)
  fw <- sample(1:4, n, replace = TRUE)
  pw <- runif(n, 0.4, 3.2)
  cl <- rep(seq_len(8L), each = 5L)

  df <- data.frame(time = raw_t, event = ev, x1 = x1, x2 = x2, fw = as.double(fw), pw = pw, cl = cl)
  idx <- rep(seq_len(n), times = fw)
  df_exp <- df[idx, , drop = FALSE]
  rownames(df_exp) <- NULL
  X <- cbind(x1 = x1, x2 = x2)
  X_exp <- X[idx, , drop = FALSE]

  # 1. Frequency weights: exact Efron row-replication identity (formula & matrix)
  c_comp <- so_cox_ph(Surv(time, event) ~ x1 + x2, data = df, ties = "efron", weights = "fw", weight_type = "frequency")
  c_exp <- so_cox_ph(Surv(time, event) ~ x1 + x2, data = df_exp, ties = "efron")
  expect_equal(coef(c_comp), coef(c_exp), tolerance = 1e-10)
  expect_equal(vcov(c_comp), vcov(c_exp), tolerance = 1e-10)
  expect_equal(as.numeric(logLik(c_comp)), as.numeric(logLik(c_exp)), tolerance = 1e-10)
  expect_equal(summary(c_comp)$diagnostics$concordance, summary(c_exp)$diagnostics$concordance, tolerance = 1e-12)
  expect_identical(summary(c_comp)$diagnostics$weight_kind, "frequency")
  expect_equal(summary(c_comp)$diagnostics$n_eff, sum(fw), tolerance = 1e-12)

  cm_comp <- so_cox_ph_fit(X, raw_t, ev, ties = "efron", weights = fw, weight_type = "frequency")
  cm_exp <- so_cox_ph_fit(X_exp, raw_t[idx], ev[idx], ties = "efron")
  expect_equal(coef(cm_comp), coef(cm_exp), tolerance = 1e-10)
  expect_equal(vcov(cm_comp), vcov(cm_exp), tolerance = 1e-10)

  # 2. Analytic scale invariance
  ca1 <- so_cox_ph(Surv(time, event) ~ x1 + x2, data = df, weights = pw, weight_type = "analytic")
  ca2 <- so_cox_ph(Surv(time, event) ~ x1 + x2, data = df, weights = 7.5 * pw, weight_type = "analytic")
  expect_equal(coef(ca1), coef(ca2), tolerance = 1e-11)
  expect_equal(vcov(ca1), vcov(ca2), tolerance = 1e-11)
  expect_identical(summary(ca1)$diagnostics$weight_kind, "analytic")

  # 3. Sampling weights: Lin-Wei robust SEs + scale invariance + mandatory !robust refusal
  expect_error(
    so_cox_ph(Surv(time, event) ~ x1 + x2, data = df, weights = "pw", weight_type = "sampling", robust = FALSE)
  )
  expect_error(
    so_cox_ph_fit(X, raw_t, ev, weights = pw, weight_type = "sampling", robust = FALSE)
  )

  cs1 <- so_cox_ph(Surv(time, event) ~ x1 + x2, data = df, weights = pw, weight_type = "sampling", robust = TRUE)
  cs2 <- so_cox_ph(Surv(time, event) ~ x1 + x2, data = df, weights = 7.5 * pw, weight_type = "sampling", robust = TRUE)
  expect_equal(coef(cs1), coef(cs2), tolerance = 1e-11)
  expect_equal(vcov(cs1), vcov(cs2), tolerance = 1e-11)
  expect_identical(summary(cs1)$diagnostics$weight_kind, "sampling")

  # Sampling + cluster succeeds automatically
  csc <- so_cox_ph(Surv(time, event) ~ x1 + x2, data = df, weights = "pw", weight_type = "sampling", cluster = "cl")
  expect_identical(summary(csc)$diagnostics$weight_kind, "sampling")
  expect_true(all(is.finite(coef(csc))))

  # 4. MissingPolicy::Omit and Propagate refusal
  df_na <- df
  df_na$x1[2L] <- NA_real_
  df_na$pw[5L] <- NA_real_
  c_omit <- so_cox_ph(Surv(time, event) ~ x1 + x2, data = df_na, weights = "pw", weight_type = "analytic", missing = "omit")
  expect_identical(summary(c_omit)$diagnostics$nobs, n - 2L)
  expect_error(so_cox_ph(Surv(time, event) ~ x1 + x2, data = df_na, missing = "propagate"))
})

test_that("Wave A1c weighted AFT supports Frequency replication, Sampling Huber-White & !robust refusal", {
  set.seed(3002)
  n <- 45L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  t_true <- exp(1.2 + 0.45 * x1 - 0.35 * x2 + 0.5 * log(rexp(n)))
  ev <- as.integer(runif(n) < 0.82)
  fw <- sample(1:3, n, replace = TRUE)
  pw <- runif(n, 0.5, 2.5)
  cl <- rep(seq_len(9L), each = 5L)

  df <- data.frame(time = t_true, event = ev, x1 = x1, x2 = x2, fw = as.double(fw), pw = pw, cl = cl)
  idx <- rep(seq_len(n), times = fw)
  df_exp <- df[idx, , drop = FALSE]
  rownames(df_exp) <- NULL
  X <- cbind(x1 = x1, x2 = x2)
  X_exp <- X[idx, , drop = FALSE]

  # Frequency row-replication identity (formula & matrix)
  a_comp <- so_aft(Surv(time, event) ~ x1 + x2, df, family = "weibull", weights = "fw", weight_type = "frequency")
  a_exp <- so_aft(Surv(time, event) ~ x1 + x2, df_exp, family = "weibull")
  expect_equal(coef(a_comp), coef(a_exp), tolerance = 1e-8)
  expect_equal(vcov(a_comp), vcov(a_exp), tolerance = 1e-7)
  expect_equal(as.numeric(logLik(a_comp)), as.numeric(logLik(a_exp)), tolerance = 1e-8)
  expect_identical(summary(a_comp)$diagnostics$weight_kind, "frequency")
  expect_equal(summary(a_comp)$diagnostics$n_eff, sum(fw), tolerance = 1e-12)

  # Formula prediction roundtrip via AftModel::fit_formula encoding
  pred_med <- predict(a_comp, newdata = df[1:5, , drop = FALSE], type = "median")
  expect_length(pred_med, 5L)
  expect_true(all(is.finite(pred_med) & pred_med > 0))

  am_comp <- so_aft(X, t_true, ev, family = "lognormal", weights = fw, weight_type = "frequency")
  am_exp <- so_aft(X_exp, t_true[idx], ev[idx], family = "lognormal")
  expect_equal(coef(am_comp), coef(am_exp), tolerance = 1e-8)
  expect_equal(vcov(am_comp), vcov(am_exp), tolerance = 1e-7)

  # Analytic scale invariance
  aa1 <- so_aft(Surv(time, event) ~ x1 + x2, df, family = "weibull", weights = pw, weight_type = "analytic")
  aa2 <- so_aft(Surv(time, event) ~ x1 + x2, df, family = "weibull", weights = 7.5 * pw, weight_type = "analytic")
  expect_equal(coef(aa1), coef(aa2), tolerance = 1e-8)
  expect_equal(vcov(aa1), vcov(aa2), tolerance = 1e-7)

  # Sampling mandatory !robust refusal & robust Huber-White scale invariance
  expect_error(
    so_aft(Surv(time, event) ~ x1 + x2, df, family = "weibull", weights = pw, weight_type = "sampling", robust = FALSE)
  )
  as1 <- so_aft(Surv(time, event) ~ x1 + x2, df, family = "weibull", weights = pw, weight_type = "sampling", robust = TRUE)
  as2 <- so_aft(Surv(time, event) ~ x1 + x2, df, family = "weibull", weights = 7.5 * pw, weight_type = "sampling", robust = TRUE)
  expect_equal(coef(as1), coef(as2), tolerance = 1e-8)
  expect_equal(vcov(as1), vcov(as2), tolerance = 1e-7)
  expect_identical(summary(as1)$diagnostics$weight_kind, "sampling")
  expect_true(isTRUE(summary(as1)$diagnostics$robust))

  # Sampling + cluster
  asc <- so_aft(Surv(time, event) ~ x1 + x2, df, family = "weibull", weights = "pw", weight_type = "sampling", cluster = "cl")
  expect_true(isTRUE(summary(asc)$diagnostics$robust))
  expect_true(all(is.finite(coef(asc))))
})

test_that("Wave A1c weighted KM, NA, and FH satisfy Frequency replication and Sampling IJ + RMST invariance", {
  set.seed(3003)
  time <- c(1, 2, 2, 3, 4, 5, 5, 6, 8, 10, 12, 14)
  event <- c(1, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1)
  fw <- c(2, 3, 1, 2, 4, 2, 1, 3, 2, 1, 2, 1)
  pw <- c(0.5, 2.5, 1.2, 0.8, 3.1, 1.7, 0.4, 2.2, 1.5, 0.9, 2.8, 1.1)

  idx <- rep(seq_along(time), times = fw)
  t_exp <- time[idx]
  e_exp <- event[idx]

  # Frequency exact row-replication identity
  km_comp <- so_kaplan_meier(time, event, weights = fw, weight_type = "frequency")
  km_exp <- so_kaplan_meier(t_exp, e_exp)
  expect_equal(km_comp$surv, km_exp$surv, tolerance = 1e-13)
  expect_equal(km_comp$std.err, km_exp$std.err, tolerance = 1e-13)
  expect_identical(km_comp$weight_kind, "frequency")
  expect_equal(km_comp$n_eff, sum(fw), tolerance = 1e-12)

  na_comp <- so_nelson_aalen(time, event, weights = fw, weight_type = "frequency")
  na_exp <- so_nelson_aalen(t_exp, e_exp)
  expect_equal(na_comp$cumhaz, na_exp$cumhaz, tolerance = 1e-13)
  expect_equal(na_comp$std.err, na_exp$std.err, tolerance = 1e-13)
  expect_identical(na_comp$weight_kind, "frequency")

  fh_comp <- so_fleming_harrington(time, event, weights = fw, weight_type = "frequency")
  fh_exp <- so_fleming_harrington(t_exp, e_exp)
  expect_equal(fh_comp$cumhaz, fh_exp$cumhaz, tolerance = 1e-13)
  expect_equal(fh_comp$std.err, fh_exp$std.err, tolerance = 1e-13)
  expect_identical(fh_comp$weight_kind, "frequency")

  # Sampling Horvitz-Thompson IJ variance & RMST scale invariance (w -> 8 * w and w -> 7.5 * w)
  km_s1 <- so_kaplan_meier(time, event, weights = pw, weight_type = "sampling")
  km_s2 <- so_kaplan_meier(time, event, weights = 8.0 * pw, weight_type = "sampling")
  km_s3 <- so_kaplan_meier(time, event, weights = 7.5 * pw, weight_type = "sampling")
  expect_equal(km_s1$surv, km_s2$surv, tolerance = 1e-14)
  expect_equal(km_s1$std.err, km_s2$std.err, tolerance = 1e-14)
  expect_equal(km_s1$std.err, km_s3$std.err, tolerance = 1e-13)
  expect_identical(km_s1$weight_kind, "sampling")

  rmst_1 <- km_s1$.handle$rmst(10.0)
  rmst_2 <- km_s2$.handle$rmst(10.0)
  expect_equal(rmst_1$rmst, rmst_2$rmst, tolerance = 1e-14)
  expect_equal(rmst_1$std_error, rmst_2$std_error, tolerance = 1e-14)
  expect_gt(rmst_1$std_error, 0)

  fh_s1 <- so_fleming_harrington(time, event, weights = pw, weight_type = "sampling")
  fh_s2 <- so_fleming_harrington(time, event, weights = 7.5 * pw, weight_type = "sampling")
  expect_equal(fh_s1$cumhaz, fh_s2$cumhaz, tolerance = 1e-13)
  expect_equal(fh_s1$std.err, fh_s2$std.err, tolerance = 1e-13)
  expect_identical(fh_s1$weight_kind, "sampling")

  na_s1 <- so_nelson_aalen(time, event, weights = pw, weight_type = "sampling")
  na_s2 <- so_nelson_aalen(time, event, weights = 7.5 * pw, weight_type = "sampling")
  expect_equal(na_s1$cumhaz, na_s2$cumhaz, tolerance = 1e-13)
  expect_equal(na_s1$std.err, na_s2$std.err, tolerance = 1e-13)

  # MissingPolicy::Omit & Propagate refusal
  t_na <- time
  t_na[3L] <- NA_real_
  km_omit <- so_kaplan_meier(t_na, event, weights = pw, weight_type = "sampling", missing = "omit")
  expect_identical(km_omit$nobs, length(time) - 1L)
  expect_identical(km_omit$n_obs_raw, length(time))
  expect_error(so_kaplan_meier(t_na, event, missing = "propagate"))
})

test_that("Wave A1c weighted PCA satisfies Frequency replication, Analytic/Sampling invariance, and MissingPolicy::Omit", {
  set.seed(3004)
  n <- 32L
  X <- matrix(rnorm(n * 4L), nrow = n, ncol = 4L)
  colnames(X) <- c("a", "b", "c", "d")
  fw <- sample(1:4, n, replace = TRUE)
  pw <- runif(n, 0.3, 3.0)
  idx <- rep(seq_len(n), times = fw)
  X_exp <- X[idx, , drop = FALSE]

  # Frequency row-replication identity
  p_comp <- so_pca(X, n_components = 3L, standardize = TRUE, weights = fw, weight_type = "frequency")
  p_exp <- so_pca(X_exp, n_components = 3L, standardize = TRUE)
  expect_equal(p_comp$sdev, p_exp$sdev, tolerance = 1e-12)
  expect_equal(p_comp$explained_variance, p_exp$explained_variance, tolerance = 1e-12)
  expect_equal(p_comp$center, p_exp$center, tolerance = 1e-12)
  expect_equal(p_comp$scale, p_exp$scale, tolerance = 1e-12)
  expect_equal(abs(p_comp$rotation), abs(p_exp$rotation), tolerance = 1e-11)
  expect_identical(p_comp$weight_kind, "frequency")
  expect_equal(p_comp$n_eff, sum(fw), tolerance = 1e-12)

  # Analytic & Sampling scale invariance
  for (wt in c("analytic", "sampling")) {
    p1 <- so_pca(X, standardize = TRUE, weights = pw, weight_type = wt)
    p2 <- so_pca(X, standardize = TRUE, weights = 7.5 * pw, weight_type = wt)
    expect_equal(p1$explained_variance, p2$explained_variance, tolerance = 1e-12, info = wt)
    expect_equal(p1$scores, p2$scores, tolerance = 1e-11, info = wt)
    expect_identical(p1$weight_kind, wt)
  }

  # MissingPolicy::Omit & Propagate refusal
  X_na <- X
  X_na[4L, 2L] <- NA_real_
  pw_na <- pw
  pw_na[9L] <- NA_real_
  p_omit <- so_pca(X_na, weights = pw_na, weight_type = "analytic", missing = "omit")
  expect_identical(p_omit$nobs, n - 2L)
  expect_identical(p_omit$n_obs_raw, n)
  expect_identical(p_omit$kept_rows, setdiff(seq_len(n), c(4L, 9L)))
  expect_error(so_pca(X_na, missing = "propagate"))
})

test_that("Wave A1c so_weighted_mean_estimate and so_weighted_stats satisfy Hajek/Taylor & ADR-005 contracts", {
  set.seed(3005)
  n <- 48L
  ids <- seq_len(n)
  cl <- rep(seq_len(8L), each = 6L)
  y1 <- 10.0 + rnorm(n, sd = 2.0)
  y2 <- 7.5 + 0.5 * y1 + rnorm(n, sd = 1.0)
  w <- runif(n, 0.5, 4.0)
  fw <- sample(1:3, n, replace = TRUE)

  samp <- so_infer_sample_from_ids(ids, cluster_ids = cl)

  # Exact Hajek weighted mean & Taylor-linearized HC0 SE
  est_s1 <- so_weighted_mean_estimate(samp, y1, weights = w, weight_type = "sampling")
  est_s2 <- so_weighted_mean_estimate(samp, y1, weights = 7.5 * w, weight_type = "sampling")
  est_ns <- so$infer$weighted_mean_estimate(samp, y1, weights = w, weight_type = "sampling")

  hajek <- sum(w * y1) / sum(w)
  c_i <- (w / sum(w)) * (y1 - hajek)
  se_hc0 <- sqrt(sum(c_i^2))

  inf1 <- so_infer_infer(est_s1, vcov = "hc0")
  inf2 <- so_infer_infer(est_s2, vcov = "hc0")
  inf_ns <- so_infer_infer(est_ns, vcov = "hc0")
  expect_equal(inf1$estimate, hajek, tolerance = 1e-13)
  expect_equal(inf1$std_error, se_hc0, tolerance = 1e-13)
  expect_equal(inf1$estimate, inf2$estimate, tolerance = 1e-13)
  expect_equal(inf1$std_error, inf2$std_error, tolerance = 1e-13)
  expect_equal(inf1$estimate, inf_ns$estimate, tolerance = 1e-15)

  # Composable difference with CR0 clustering
  est_y2 <- so_weighted_mean_estimate(samp, y2, weights = w, weight_type = "sampling")
  diff_inf <- so_infer_infer(est_s1 - est_y2, vcov = "cr0")
  expect_equal(diff_inf$estimate, hajek - sum(w * y2) / sum(w), tolerance = 1e-13)
  expect_true(is.finite(diff_inf$std_error) && diff_inf$std_error > 0)

  # Explicit refusals: Frequency weights and Propagate missing policy
  expect_error(so_weighted_mean_estimate(samp, y1, weights = as.double(fw), weight_type = "frequency"))
  expect_error(so_weighted_mean_estimate(samp, y1, weights = w, weight_type = "sampling", missing = "propagate"))

  # MissingPolicy::Omit
  y_na <- y1
  y_na[3L] <- NA_real_
  est_omit <- so_weighted_mean_estimate(samp, y_na, weights = w, weight_type = "analytic", missing = "omit")
  keep <- -3L
  expect_equal(
    so_infer_infer(est_omit, vcov = "hc0")$estimate,
    sum(w[keep] * y1[keep]) / sum(w[keep]),
    tolerance = 1e-13
  )

  # so_weighted_stats: vector & matrix across frequency, analytic, and sampling
  idx <- rep(seq_len(n), times = fw)
  ws_f <- so_weighted_stats(y1, weights = fw, weight_type = "frequency", ddof = 1L)
  expect_equal(ws_f$mean, mean(y1[idx]), tolerance = 1e-13)
  expect_equal(ws_f$variance, var(y1[idx]), tolerance = 1e-12)
  expect_equal(ws_f$std_dev, sd(y1[idx]), tolerance = 1e-12)
  expect_identical(ws_f$weight_kind, "frequency")

  ws_s1 <- so$stats$weighted_stats(y1, weights = w, weight_type = "sampling", ddof = 1L)
  ws_s2 <- so_weighted_stats(y1, weights = 7.5 * w, weight_type = "sampling", ddof = 1L)
  expect_equal(ws_s1$variance, ws_s2$variance, tolerance = 1e-13)
  svy_var <- sum(w * (y1 - hajek)^2) / (sum(w) * (n - 1) / n)
  expect_equal(ws_s1$variance, svy_var, tolerance = 1e-12)

  M <- cbind(y1 = y1, y2 = y2)
  wm_f <- so_weighted_stats(M, weights = fw, weight_type = "frequency", ddof = 1L)
  expect_equal(wm_f$cov, cov(M[idx, , drop = FALSE]), tolerance = 1e-12)
  expect_equal(wm_f$corr, cor(M[idx, , drop = FALSE]), tolerance = 1e-12)
})
