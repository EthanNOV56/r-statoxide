# Wave A3 Complete R Parity Tests (ADR-007 `fixest` Parity):
# - 15-digit Fixtures A/B/C (`so_fepois`, `so_feglm`, `so_fenegbin`, `sunab()`, `fe[z]`/`fe[[z]]`/`fe1^fe2`/`i()`)
# - CGZ separation detection (`SeparationCheck`: `fe_and_relu`, `fe_only`, `none`)
# - `so_parse_multi` & `FixestMulti` (`so_feols_multi`, `so_feglm_multi`, `so_fepois_multi`, `so_fenegbin_multi`, `I4` + `fsplit` + `so_etable`)
# - `so_ritest_feols` & `so_ritest_ols`
# - `so_post` & S3 integration on `so_feglm`/`so_fepois`/`so_fenegbin`
# - ADR-007 Invariances `I1`/`I2`/`I4`, Negative/Refusal contracts `N1`-`N8`, and strict R FFI hygiene.

make_a3_fixture_a <- function() {
  firm <- c(0L, 0L, 0L, 1L, 1L, 1L, 2L, 2L, 2L, 0L, 1L, 2L, 3L, 3L)
  year <- c(0L, 1L, 2L, 0L, 1L, 2L, 0L, 1L, 2L, 0L, 1L, 2L, 0L, 1L)
  x1 <- c(0.5, -0.2, 1.1, -0.7, 0.4, 0.9, 1.3, -0.5, 0.2, -0.1, 0.8, -0.4, 2.0, -1.5)
  x2 <- c(1.0, 0.3, -0.5, 0.2, 1.4, -0.8, -0.3, 0.7, 1.2, 0.6, -0.9, 0.5, 0.5, 0.5)
  y <- c(2, 1, 5, 0, 3, 4, 6, 1, 2, 1, 2, 3, 0, 0)
  list(
    df = data.frame(y = y, x1 = x1, x2 = x2, firm = firm, year = year),
    y = y,
    x = cbind(x1 = x1, x2 = x2),
    firm = firm,
    year = year
  )
}

make_a3_fixture_b <- function() {
  firm <- rep(0:3, each = 6L)
  year <- rep(0:5, times = 4L)
  x1 <- c(
    0.8, -0.5, 1.2, -0.3, 0.4, -0.9,
    -1.1, 0.6, -0.2, 0.9, 0.3, -0.4,
    0.5, 1.3, -0.8, 0.1, -0.6, 0.7,
    -0.4, 0.2, 0.7, -1.0, 1.1, -0.3
  )
  x2 <- c(
    -0.3, 0.9, 0.2, -0.7, 1.0, -0.4,
    0.6, -0.4, 1.1, -0.5, 0.1, 0.8,
    -0.9, 0.4, 0.8, -0.2, 0.5, -0.6,
    1.2, -0.6, -0.1, 0.7, -0.8, 0.3
  )
  y_bin <- c(1, 0, 1, 1, 0, 0, 0, 1, 1, 0, 1, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 1, 0)
  y_nb <- c(14, 0, 28, 9, 1, 0, 0, 19, 1, 2, 22, 0, 8, 35, 0, 0, 11, 1, 1, 0, 25, 6, 17, 0)
  z <- c(
    1.0, -0.5, 0.8, -1.2, 0.4, -0.3,
    -0.7, 1.3, 0.2, -0.9, 0.6, 0.5,
    0.5, -1.1, 1.4, -0.3, 0.2, -0.8,
    0.0, 0.0, 0.0, 0.0, 0.0, 0.0
  )
  data.frame(
    firm = firm,
    year = year,
    year_num = as.double(year),
    x1 = x1,
    x2 = x2,
    y_bin = y_bin,
    y_nb = y_nb,
    z = z
  )
}

make_a3_fixture_c <- function() {
  cohorts <- c(0L, 0L, 2L, 2L, 3L, 3L)
  unit <- rep(0:5, each = 5L)
  period <- rep(0:4, times = 6L)
  cohort <- rep(cohorts, each = 5L)
  y_sa <- c(
    1.0, 1.5, 2.1, 2.4, 3.0,
    0.8, 1.2, 1.9, 2.5, 2.8,
    1.2, 1.6, 4.2, 5.1, 5.9,
    0.9, 1.4, 3.8, 4.7, 5.4,
    1.1, 1.7, 2.2, 5.3, 6.2,
    1.3, 1.5, 2.4, 5.0, 6.0
  )
  data.frame(y_sa = y_sa, unit = unit, period = period, cohort = cohort)
}

test_that("Fixture A: 15-digit PPML separation, refit-free vcov, S3, etable, and so_post", {
  fa <- make_a3_fixture_a()
  fit_mat <- so_fepois_fit(
    fa$y, fa$x, fe_groups = list(fa$firm, fa$year),
    vcov = "OLS", col_names = c("x1", "x2"), tol = 1e-12
  )
  fit_frm <- so_fepois("y ~ x1 + x2 | firm + year", fa$df, vcov = "OLS", tol = 1e-12)
  fit_ns <- so$panel$fepois("y ~ x1 + x2 | firm + year", fa$df, vcov = "OLS", tol = 1e-12)

  expect_s3_class(fit_mat, c("so_fepois", "so_feglm", "so_fit"))
  expect_s3_class(fit_frm, c("so_fepois", "so_feglm", "so_fit"))
  expect_equal(coef(fit_ns), coef(fit_frm), tolerance = 1e-14)

  beta_ref <- c(x1 = 1.099729028611996, x2 = 0.142066513255790)
  se_iid_ref <- c(0.454007463739631, 0.324879659546578)
  se_hc0_ref <- c(0.279327255123001, 0.176908398240350)
  se_hc1_ref <- c(0.432731921524677, 0.274065311861720)
  se_crv1_ref <- c(0.495013068282381, 0.382514609565597)

  for (fit in list(fit_mat, fit_frm)) {
    sm <- summary(fit)
    d <- sm$diagnostics
    expect_true(d$converged)
    expect_identical(nobs(fit), 12L)
    expect_identical(d$n_obs_input, 14L)
    expect_identical(d$n_separated_dropped, 2L)
    expect_identical(d$separated_rows, c(13L, 14L))
    expect_identical(d$absorbed_dof, 5L)
    expect_equal(d$df_resid, 5.0, tolerance = 1e-12)
    expect_equal(coef(fit), beta_ref, tolerance = 1e-10)
    expect_equal(d$deviance, 2.961170632661381, tolerance = 1e-10)
    expect_equal(as.numeric(logLik(fit)), -16.594861944220007, tolerance = 1e-10)
    expect_equal(unname(sqrt(diag(vcov(fit)))), se_iid_ref, tolerance = 5e-9)

    # Refit-free vcov() & confint() overrides
    se_hc0 <- unname(sqrt(diag(vcov(fit, type = "HC0"))))
    se_hc1 <- unname(sqrt(diag(vcov(fit, type = "HC1"))))
    se_crv1 <- unname(sqrt(diag(vcov(fit, type = "Cluster", cluster = fa$firm))))
    expect_equal(se_hc0, se_hc0_ref, tolerance = 1e-9)
    expect_equal(se_hc1, se_hc1_ref, tolerance = 5e-9)
    expect_equal(se_crv1, se_crv1_ref, tolerance = 5e-9)

    ci_hc0 <- confint(fit, level = 0.95, vcov = "HC0")
    expect_equal(dim(ci_hc0), c(2L, 2L))
    expect_true(all(ci_hc0[, 1L] < coef(fit)) && all(coef(fit) < ci_hc0[, 2L]))

    # Residuals & fitted
    expect_length(fitted(fit), 12L)
    expect_length(residuals(fit), 12L)
    expect_length(residuals(fit, type = "pearson"), 12L)
    expect_length(residuals(fit, type = "working"), 12L)
  }

  # S3 print/summary/tidy/glance/etable
  expect_output(print(fit_frm), "x1")
  td <- so_tidy(fit_frm, conf.int = TRUE)
  expect_equal(td$term, c("x1", "x2"))
  expect_true(all(c("conf.low", "conf.high") %in% names(td)))
  gl <- so_glance(fit_frm)
  expect_identical(gl$nobs, 12L)
  expect_identical(gl$n.separated.dropped, 2L)
  tbl_md <- so_etable(list(Mat = fit_mat, Frm = fit_frm), fmt = "markdown")
  expect_true(grepl("x1", tbl_md, fixed = TRUE))
  expect_true(grepl("Mat", tbl_md, fixed = TRUE))

  # so_post integration: ADR-006 §3 refuses scale="response" when absorbed_dof > 0, allows "link" & hypotheses
  expect_error(so_avg_slopes(fit_frm, fa$df, "x1", scale = "response"))
  sl <- so_avg_slopes(fit_frm, fa$df, "x1", scale = "link")
  expect_equal(unname(sl$estimates), unname(coef(fit_frm)["x1"]), tolerance = 1e-11)
  sl_hc0 <- so_avg_slopes(fit_frm, fa$df, "x1", scale = "link", vcov = "HC0")
  expect_equal(unname(sl_hc0$std_errors), se_hc0_ref[1L], tolerance = 1e-9)
  hyp <- so_hypotheses(fit_frm, "x1 - x2 = 0")
  expect_equal(unname(hyp$estimates), unname(coef(fit_frm)["x1"] - coef(fit_frm)["x2"]), tolerance = 1e-11)
})

test_that("Fixture B: 15-digit Logit, Probit, NB2, varying slopes fe[z]/fe[[z]]/fe1^fe2, and i()", {
  df <- make_a3_fixture_b()
  x <- as.matrix(df[, c("x1", "x2")])

  # 1. Binomial Logit (both string and base R family object)
  logit_m <- so_feglm_fit(
    df$y_bin, x, fe_groups = list(df$firm, df$year),
    family = "binomial", link = "logit", col_names = c("x1", "x2")
  )
  logit_f <- so_feglm(
    y_bin ~ x1 + x2 | firm + year, df, family = stats::binomial("logit")
  )
  for (fit in list(logit_m, logit_f)) {
    expect_identical(nobs(fit), 20L)
    expect_equal(unname(coef(fit)), c(0.591559787515954, -1.203596266872954), tolerance = 1e-9)
    d <- summary(fit)$diagnostics
    expect_equal(d$deviance, 21.764374818806680, tolerance = 1e-9)
    expect_equal(d$log_likelihood, -10.882187409403340, tolerance = 1e-9)
    expect_equal(unname(sqrt(diag(vcov(fit)))), c(0.932526318662671, 1.065991650073793), tolerance = 1e-9)
    expect_equal(unname(sqrt(diag(vcov(fit, type = "HC0")))), c(0.918774564250271, 1.096911472066094), tolerance = 1e-9)
    expect_equal(
      unname(sqrt(diag(vcov(fit, type = "Cluster", cluster = df$firm)))),
      c(0.827325607009339, 1.626783327133961),
      tolerance = 1e-9
    )
  }

  # 2. Binomial Probit
  probit <- so_feglm("y_bin ~ x1 + x2 | firm + year", df, family = "binomial", link = "probit", tol = 1e-12)
  expect_equal(unname(coef(probit)), c(0.360418746305325, -0.738182686298960), tolerance = 1e-9)
  expect_equal(summary(probit)$diagnostics$deviance, 21.657121962880620, tolerance = 1e-9)
  expect_equal(
    unname(sqrt(diag(vcov(probit, type = "HC0")))),
    c(0.562618318272313, 0.646499984422225),
    tolerance = 2e-8
  )
  expect_equal(
    unname(sqrt(diag(vcov(probit, type = "Cluster", cluster = df$firm)))),
    c(0.531822737031876, 0.938136963708398),
    tolerance = 2e-8
  )

  # 3. Negative Binomial NB2 (`so_fenegbin` & `so_fenegbin_fit`)
  nb_m <- so_fenegbin_fit(df$y_nb, x, fe_groups = list(df$firm, df$year), col_names = c("x1", "x2"))
  nb_f <- so_fenegbin("y_nb ~ x1 + x2 | firm + year", df)
  expect_s3_class(nb_m, c("so_fenegbin", "so_fit"))
  expect_s3_class(nb_f, c("so_fenegbin", "so_fit"))

  for (fit in list(nb_m, nb_f)) {
    d <- summary(fit)$diagnostics
    expect_false(d$poisson_boundary)
    expect_equal(unname(coef(fit)), c(1.285136474369478, -0.422790923182396), tolerance = 1e-7)
    expect_equal(d$theta, 0.878890913864794, tolerance = 1e-7)
    expect_equal(d$alpha, 1.137797631338168, tolerance = 1e-7)
    expect_equal(d$log_likelihood, -61.658485595860576, tolerance = 1e-7)
    expect_equal(unname(sqrt(diag(vcov(fit)))), c(0.487582863687971, 0.532925998636098), tolerance = 1e-7)
    expect_true(is.numeric(d$theta_std_error) && d$theta_std_error > 0)
  }

  # NB2 S3 + etable + so_post integration
  expect_output(print(nb_f), "Theta")
  gl_nb <- so_glance(nb_f)
  expect_equal(gl_nb$theta, 0.878890913864794, tolerance = 1e-7)
  expect_false(gl_nb$poisson.boundary)
  expect_true(grepl("FE-NegBin", so_etable(list(nb_m, nb_f), fmt = "markdown"), fixed = TRUE))
  expect_error(so_avg_slopes(nb_f, df, "x1", scale = "response"))
  sl_nb <- so_avg_slopes(nb_f, df, "x1", scale = "link")
  expect_equal(unname(sl_nb$estimates), unname(coef(nb_f)["x1"]), tolerance = 1e-11)
  hyp_nb <- so_hypotheses(nb_f, "x1 + x2 = 0")
  expect_equal(unname(hyp_nb$estimates), unname(coef(nb_f)["x1"] + coef(nb_f)["x2"]), tolerance = 1e-11)

  # Optional live MASS::glm.nb cross-check
  if (requireNamespace("MASS", quietly = TRUE)) {
    m_mass <- MASS::glm.nb(
      y_nb ~ x1 + x2 + factor(firm) + factor(year),
      data = df,
      control = stats::glm.control(epsilon = 1e-12, maxit = 100L)
    )
    expect_equal(unname(coef(nb_f)), unname(stats::coef(m_mass)[c("x1", "x2")]), tolerance = 1e-7)
    expect_equal(summary(nb_f)$diagnostics$theta, m_mass$theta, tolerance = 1e-7)
  }

  # 4. Varying slopes fe[z], fe[[z]], fe1^fe2, and i()
  vs1 <- so_feols("y_nb ~ x1 + x2 | firm[z]", df)
  d_vs1 <- summary(vs1)$diagnostics
  expect_identical(d_vs1$absorbed_dof, 7L)
  expect_equal(d_vs1$df_resid, 15.0, tolerance = 1e-12)
  expect_equal(unname(coef(vs1)), c(10.316630276002010, 2.342393930585009), tolerance = 1e-11)
  expect_equal(unname(sqrt(diag(vcov(vs1)))), c(4.172108252349777, 3.759027335446767), tolerance = 1e-11)

  vs2 <- so_feols("y_nb ~ x1 | firm[year_num] + year", df)
  expect_identical(summary(vs2)$diagnostics$absorbed_dof, 12L)
  expect_equal(summary(vs2)$diagnostics$df_resid, 11.0, tolerance = 1e-12)
  expect_equal(unname(sqrt(diag(vcov(vs2))))[1L], 3.296673374770370, tolerance = 1e-11)

  vs_only <- so_feols("y_nb ~ x1 + x2 | firm[[z]]", df)
  expect_true("(Intercept)" %in% names(coef(vs_only)))
  expect_identical(summary(vs_only)$diagnostics$absorbed_dof, 3L)

  df_inter <- df
  df_inter$half <- df$year %/% 3L
  fe_inter <- so_feols("y_nb ~ x1 + x2 | firm^half", df_inter)
  expect_s3_class(fe_inter, "so_feols")
  expect_identical(summary(fe_inter)$diagnostics$absorbed_dof, 8L)

  i_fit <- so_feols("y_nb ~ i(firm, x1, ref=0) + x2 | year", df)
  expect_length(coef(i_fit), 4L)
  expect_true(all(is.finite(coef(i_fit))))
})

test_that("Fixture C: 15-digit sunab() and refit-free vcov() CRV1 parity", {
  df <- make_a3_fixture_c()
  fit <- so_feols(
    "y_sa ~ sunab(cohort, period, ref_p=-1, ref_c=0) | unit + period",
    df,
    vcov = "Cluster",
    cluster = "unit"
  )
  expect_identical(names(coef(fit)), c("period::-3", "period::-2", "period::0", "period::1", "period::2"))
  expect_equal(unname(coef(fit)), c(0.0, -0.025, 2.125, 2.6, 2.6), tolerance = 1e-11)
  expected_se <- c(0.0, 0.104283268073071, 0.169666628144377, 0.151754445617602, 0.159963231069260)
  se_fit <- unname(sqrt(diag(vcov(fit))))
  expect_lt(se_fit[1L], 1e-8)
  expect_equal(se_fit[-1L], expected_se[-1L], tolerance = 1e-11)

  # Refit-free vcov() on IID sunab fit reproduces exact CRV1 SEs
  fit_iid <- so_feols("y_sa ~ sunab(cohort, period, ref_p=-1, ref_c=0) | unit + period", df, vcov = "OLS")
  se_re <- unname(sqrt(diag(vcov(fit_iid, type = "Cluster", cluster = df$unit))))
  expect_lt(se_re[1L], 1e-8)
  expect_equal(se_re[-1L], expected_se[-1L], tolerance = 1e-11)
})

test_that("so_parse_multi and FixestMulti (I4 bit-identity + fsplit/split + so_etable + S3)", {
  # 1. so_parse_multi & Layer-2 so$formula$parse_multi
  parsed <- so_parse_multi("y1 + y2 ~ x1 + sw0(x2, x3) | csw0(f1, f2)")
  parsed2 <- so$formula$parse_multi("y1 + y2 ~ x1 + sw0(x2, x3) | csw0(f1, f2)")
  expect_identical(parsed$lhs_labels, c("y1", "y2"))
  expect_identical(length(parsed$formulas), 18L)
  expect_identical(length(parsed$specs), 18L)
  expect_identical(parsed$specs[[1L]]$lhs_idx, 1L)
  expect_identical(parsed$formulas, parsed2$formulas)

  # 2. I4: FixestMulti with ragged NAs under Omit + fsplit matches standalone so_feols < 1e-14
  set.seed(2026L)
  n <- 120L
  f1 <- (seq_len(n) - 1L) %% 10L
  f2 <- ((seq_len(n) - 1L) %/% 10L) %% 6L
  grp <- (seq_len(n) - 1L) %% 2L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  x3 <- rnorm(n)
  y1 <- 0.4 * f1 - 0.3 * f2 + 1.5 * x1 - 0.7 * x2 + 0.5 * x3 + 0.3 * rnorm(n)
  y2 <- -0.2 * f1 + 0.6 * f2 - 0.9 * x1 + 1.1 * x2 - 0.4 * x3 + 0.3 * rnorm(n)
  y2[4L] <- NA_real_
  x2[8L] <- NA_real_
  x3[12L] <- NA_real_
  df <- data.frame(y1 = y1, y2 = y2, x1 = x1, x2 = x2, x3 = x3, f1 = f1, f2 = f2, grp = grp)

  multi <- so_feols_multi(
    "y1 + y2 ~ x1 + sw0(x2, x3) | csw0(f1, f2)",
    df,
    fsplit = "grp",
    vcov = "HC1",
    missing = "omit"
  )
  expect_s3_class(multi, "so_fixest_multi")
  expect_identical(length(multi), 54L)
  expect_s3_class(multi[[1L]], "so_feols")
  expect_s3_class(multi[[54L]], "so_feols")
  expect_s3_class(multi[[names(multi)[1L]]], "so_feols")
  expect_length(multi[1:3], 3L)
  expect_output(print(multi), "Full sample")
  expect_s3_class(summary(multi), "so_summary")
  tbl_multi <- so_etable(multi, fmt = "markdown")
  expect_true(grepl("Full sample", tbl_multi, fixed = TRUE))

  for (i in seq_len(18L)) {
    standalone <- so_feols(multi$formulas[i], df, vcov = "HC1", missing = "omit")
    expect_equal(coef(multi[[i]]), coef(standalone), tolerance = 1e-14)
    expect_equal(sqrt(diag(vcov(multi[[i]]))), sqrt(diag(vcov(standalone))), tolerance = 1e-14)
  }

  # 3. so_fepois_multi, so_feglm_multi, so_fenegbin_multi parity vs standalone
  df_b <- make_a3_fixture_b()
  m_pois <- so_fepois_multi("y_nb ~ x1 + sw0(x2) | firm + year", df_b, vcov = "HC0")
  expect_s3_class(m_pois, "so_fixest_multi")
  expect_identical(length(m_pois), 2L)
  expect_s3_class(m_pois[[2L]], "so_fepois")
  s_pois <- so_fepois("y_nb ~ x1 + x2 | firm + year", df_b, vcov = "HC0")
  expect_equal(coef(m_pois[[2L]]), coef(s_pois), tolerance = 1e-13)
  expect_true(grepl("x2", so_etable(m_pois, fmt = "markdown"), fixed = TRUE))

  m_glm <- so_feglm_multi("y_bin ~ x1 + sw0(x2) | firm + year", df_b, family = "binomial", link = "logit")
  expect_identical(length(m_glm), 2L)
  s_glm <- so_feglm("y_bin ~ x1 + x2 | firm + year", df_b, family = "binomial", link = "logit")
  expect_equal(coef(m_glm[[2L]]), coef(s_glm), tolerance = 1e-13)

  m_nb <- so_fenegbin_multi("y_nb ~ x1 + sw0(x2) | firm + year", df_b)
  expect_identical(length(m_nb), 2L)
  expect_s3_class(m_nb[[2L]], "so_fenegbin")
  s_nb <- so_fenegbin("y_nb ~ x1 + x2 | firm + year", df_b)
  expect_equal(coef(m_nb[[2L]]), coef(s_nb), tolerance = 1e-13)
  expect_equal(summary(m_nb[[2L]])$diagnostics$theta, summary(s_nb)$diagnostics$theta, tolerance = 1e-13)

  # split mode (excluding Full sample)
  m_split <- so_feols_multi("y1 ~ x1 | f1", df, split = "grp", vcov = "HC1", missing = "omit")
  expect_identical(length(m_split), 2L)
})

test_that("so_ritest_feols and so_ritest_ols match standalone fits and invariances", {
  set.seed(77L)
  n_firms <- 10L
  n_years <- 5L
  n <- n_firms * n_years
  firm <- rep(seq_len(n_firms), each = n_years)
  year <- rep(seq_len(n_years), times = n_firms)
  d <- as.double(runif(n) > 0.5)
  x_ctrl <- rnorm(n)
  y <- 0.7 * firm - 0.4 * year + 1.2 * d + 0.5 * x_ctrl + 0.4 * rnorm(n)
  x_fe <- cbind(d = d, x_ctrl = x_ctrl)
  x_ols <- cbind(intercept = 1.0, d = d, x_ctrl = x_ctrl)

  # 1. so_ritest_feols (within_strata + HC1 + store_draws)
  ri_fe <- so_ritest_feols(
    y, x_fe, fe_groups = list(firm, year),
    target_col = 1L, n_reps = 199L, seed = 42L,
    scheme = "within_strata", strata = firm,
    stat_kind = "t_stat", vcov = "HC1", store_draws = TRUE
  )
  expect_s3_class(ri_fe, "so_ritest")
  expect_identical(ri_fe$n_reps_valid, 199L)
  expect_length(ri_fe$draws, 199L)
  expect_true(ri_fe$p_value > 0 && ri_fe$p_value <= 1)
  expect_output(print(ri_fe), "Randomization Inference")

  fe_ref <- so_feols_fit(y, x_fe, fe_groups = list(firm, year), vcov = "HC1")
  fe_ct <- summary(fe_ref)$coefficients
  expect_equal(ri_fe$observed_coef, unname(fe_ct[1L, "Estimate"]), tolerance = 1e-12)
  expect_equal(ri_fe$observed_stat, unname(fe_ct[1L, "t value"]), tolerance = 1e-12)

  # 2. so_ritest_ols (unrestricted + HC1 + target_col = 2L)
  ri_ols <- so_ritest_ols(
    y, x_ols, target_col = 2L, n_reps = 199L, seed = 99L,
    scheme = "unrestricted", stat_kind = "t_stat", vcov = "HC1", store_draws = TRUE
  )
  ols_ref <- so_ols_fit(x_ols, y, vcov = "HC1")
  ols_ct <- summary(ols_ref)$coefficients
  expect_equal(ri_ols$observed_coef, unname(ols_ct[2L, "Estimate"]), tolerance = 1e-12)
  expect_equal(ri_ols$observed_stat, unname(ols_ct[2L, "t value"]), tolerance = 1e-12)

  # 3. Cluster permutation on cluster-constant treatment
  d_cl <- rep(as.double(seq_len(n_firms) %% 2L), each = n_years)
  y_cl <- 0.3 * year + 1.5 * d_cl + 0.5 * x_ctrl + 0.5 * rnorm(n)
  x_cl <- cbind(1.0, d_cl, x_ctrl)
  ri_cl <- so_ritest_ols(
    y_cl, x_cl, target_col = 2L, n_reps = 99L, seed = 7L,
    scheme = "cluster", perm_clusters = firm, stat_kind = "coef"
  )
  expect_identical(ri_cl$n_reps_valid, 99L)
  expect_lt(ri_cl$p_value, 0.05)

  # 4. within_strata_and_cluster permutation scheme
  strata_pair <- ((firm - 1L) %/% 2L) + 1L
  ri_sc <- so_ritest_ols(
    y_cl, x_cl, target_col = 2L, n_reps = 49L, seed = 13L,
    scheme = "within_strata_and_cluster", strata = strata_pair,
    perm_clusters = firm, stat_kind = "coef"
  )
  expect_identical(ri_sc$n_reps_valid, 49L)

  # I1: Analytic weight scale invariance on so_ritest_feols
  w <- 0.5 + runif(n)
  r1 <- so_ritest_feols(y, x_fe, fe_groups = list(firm, year), target_col = 1L, n_reps = 49L, seed = 11L, vcov = "HC1", weights = w, weight_type = "analytic")
  r2 <- so_ritest_feols(y, x_fe, fe_groups = list(firm, year), target_col = 1L, n_reps = 49L, seed = 11L, vcov = "HC1", weights = 8.0 * w, weight_type = "analytic")
  expect_equal(r1$observed_stat, r2$observed_stat, tolerance = 1e-13)
  expect_identical(r1$p_value, r2$p_value)
})

test_that("ADR-007 Invariances I1/I2, Negative/Refusal contracts N1-N8, and strict R FFI hygiene", {
  fa <- make_a3_fixture_a()
  df_b <- make_a3_fixture_b()
  x_b <- as.matrix(df_b[, c("x1", "x2")])

  # I1: Analytic weight scale invariance on so_fepois_fit
  w_a <- seq(0.5, 2.0, length.out = length(fa$y))
  p1 <- so_fepois_fit(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), vcov = "HC0", weights = w_a, weight_type = "analytic")
  p2 <- so_fepois_fit(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), vcov = "HC0", weights = 8.0 * w_a, weight_type = "analytic")
  expect_equal(coef(p1), coef(p2), tolerance = 1e-14)
  expect_equal(vcov(p1), vcov(p2), tolerance = 1e-14)

  # I2: Frequency weight exact row-replication identity
  fw <- c(2, 1, 3, 1, 2, 1, 2, 1, 2, 1, 2, 1, 1, 0)
  p_fw <- so_fepois_fit(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), vcov = "HC1", weights = fw, weight_type = "frequency")
  rep_idx <- rep(seq_along(fa$y), as.integer(fw))
  p_exp <- so_fepois_fit(
    fa$y[rep_idx], fa$x[rep_idx, , drop = FALSE],
    fe_groups = list(fa$firm[rep_idx], fa$year[rep_idx]), vcov = "HC1"
  )
  expect_equal(coef(p_fw), coef(p_exp), tolerance = 1e-12)
  expect_equal(sqrt(diag(vcov(p_fw))), sqrt(diag(vcov(p_exp))), tolerance = 1e-12)

  # N1: Absorbed-FE HC2/HC3/HC4 refusal in fit and post-fit vcov()
  for (hc in c("HC2", "HC3", "HC4")) {
    expect_error(so_fepois_fit(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), vcov = hc))
    expect_error(vcov(p1, type = hc))
  }

  # N2: CGZ continuous separator df_cgz
  f_cgz <- c(0L, 0L, 1L, 1L, 2L, 2L, 0L, 1L, 2L, 0L, 1L, 2L)
  t_cgz <- c(0L, 1L, 0L, 1L, 0L, 1L, 2L, 2L, 2L, 0L, 1L, 2L)
  x_cgz <- cbind(
    x1 = c(0.4, -0.3, 0.9, -0.5, 0.2, 0.7, -0.8, 0.6, -0.1, 0.3, -0.4, 0.8),
    x2 = c(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.5, 2.7)
  )
  y_cgz <- c(3, 2, 5, 1, 4, 2, 6, 3, 1, 2, 0, 0)
  cgz_fit <- so_fepois_fit(y_cgz, x_cgz, fe_groups = list(f_cgz, t_cgz), separation_check = "fe_and_relu")
  expect_identical(summary(cgz_fit)$diagnostics$n_separated_dropped, 2L)
  expect_identical(unname(summary(cgz_fit)$diagnostics$aliased), c(FALSE, TRUE))
  expect_identical(unname(coef(cgz_fit)[2L]), 0.0)

  # N3: Slope-separated binary Logit refused
  f_sep <- rep(0:2, each = 4L)
  x_sep <- matrix(rep(c(-2.0, -1.0, 1.0, 2.0), times = 3L), ncol = 1L)
  y_sep <- rep(c(0.0, 0.0, 1.0, 1.0), times = 3L)
  expect_error(so_feglm_fit(y_sep, x_sep, fe_groups = list(f_sep), family = "binomial", link = "logit"))

  # N4: Underdispersed count data -> clean Poisson boundary
  y_under <- rep(2.0, 12L)
  x_under <- matrix(c(0.1, -0.2, 0.3, -0.4, 0.2, -0.1, 0.4, -0.3, 0.15, -0.25, 0.35, -0.05), ncol = 1L)
  nb_bd <- so_fenegbin_fit(y_under, x_under, fe_groups = list(f_sep))
  d_bd <- summary(nb_bd)$diagnostics
  expect_true(d_bd$poisson_boundary)
  expect_true(is.infinite(d_bd$theta))
  expect_null(d_bd$theta_std_error)
  expect_true(all(is.finite(coef(nb_bd))))

  # N5: Sampling + OLS and Analytic + Fixed-Dispersion + OLS refused
  expect_error(so_fepois_fit(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), vcov = "OLS", weights = w_a, weight_type = "sampling"))
  expect_error(so_fepois_fit(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), vcov = "OLS", weights = w_a, weight_type = "analytic"))

  # N6: ritest Cluster on within-cluster-varying treatment & Frequency weights refused
  expect_error(so_ritest_feols(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), scheme = "cluster", perm_clusters = fa$firm, n_reps = 19L))
  expect_error(so_ritest_feols(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), weights = fw, weight_type = "frequency", n_reps = 19L))

  # N7: sunab(cohort == min(period) without ref_c) & nested sw(a, sw(b, c)) refused
  expect_error(so_feols("y_sa ~ sunab(cohort, period) | unit + period", make_a3_fixture_c()))
  expect_error(so_parse_multi("y ~ sw(x1, sw(x2, x3))"))

  # N8: +/-Inf under omit & propagate refused
  y_inf <- fa$y
  y_inf[1L] <- Inf
  expect_error(so_fepois_fit(y_inf, fa$x, fe_groups = list(fa$firm, fa$year), missing = "omit"))
  expect_error(so_fepois_fit(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), missing = "propagate"))

  # Bool/I64 preservation under missing = "omit" in so_fepois formula
  df_bool <- df_b
  df_bool$flag <- rep(c(FALSE, TRUE), length.out = nrow(df_bool))
  df_bool$k_int <- rep(1:3, length.out = nrow(df_bool))
  df_bool$flag[2L] <- NA
  df_bool$k_int[5L] <- NA_integer_
  fit_omit_bi <- so_fepois("y_nb ~ C(flag) + C(k_int) + x1 | firm", df_bool, missing = "omit")
  expect_true(any(grepl("true", names(coef(fit_omit_bi)), fixed = TRUE)))
  expect_identical(summary(fit_omit_bi)$diagnostics$n_obs_input, nrow(df_bool))
  expect_false(summary(fit_omit_bi)$diagnostics$active_mask[2L])
  expect_false(summary(fit_omit_bi)$diagnostics$active_mask[5L])

  # Strict R FFI Hygiene guards: NA_logical_, fractional ints, +/-Inf, NA_character_, ragged lists, unknown ...
  expect_error(so_fepois_fit(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), drop_singletons = NA))
  expect_error(so_fepois_fit(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), small_sample_correction = NA))
  expect_error(so_fepois_fit(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), clip_psd = NA))
  expect_error(so_fepois_fit(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), nested_fe_dof_adjust = NA))
  expect_error(so_fepois_fit(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), max_iter = 50.5))
  expect_error(so_fepois_fit(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), hdfe_max_iter = 100.5))
  expect_error(so_fepois_fit(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), max_iter = NA_integer_))
  expect_error(so_fepois_fit(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), tol = TRUE))
  expect_error(so_fepois_fit(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), level = Inf))
  expect_error(so_fepois_fit(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), vcov = NA_character_))
  expect_error(so_feglm("y_bin ~ x1 | firm", df_b, family = NA_character_))
  expect_error(so_feglm("y_bin ~ x1 | firm", df_b, family = "binomial", link = NA_character_))
  expect_error(so_feols_multi("y_nb ~ x1 | firm", df_b, split = NA_character_))
  expect_error(so_feols_multi("y_nb ~ x1 | firm", df_b, split = "firm", fsplit = "year"))
  expect_error(so_ritest_feols(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), store_draws = NA))
  expect_error(so_ritest_feols(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), n_reps = 99.5))
  expect_error(so_ritest_feols(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), target_col = 1.5))
  expect_error(so_ritest_feols(fa$y, fa$x, fe_groups = list(fa$firm, fa$year), seed = 1.5))
  expect_error(so_ritest_ols(fa$y, fa$x, target_col = TRUE, n_reps = 19L))
  expect_error(so_ritest_ols(fa$y, fa$x, n_reps = TRUE))

  # Ragged list data rejected
  ragged <- list(y = c(1, 2, 3), x1 = c(0.1, 0.2), firm = c(1L, 1L, 2L))
  expect_error(so_fepois("y ~ x1 | firm", ragged))
  expect_error(so_feols_multi("y ~ x1 | firm", ragged))

  # Unknown `...` arguments rejected on S3 methods & logical index rejected on so_fixest_multi
  expect_error(vcov(p1, type = "HC0", bogus_arg = 123))
  expect_error(confint(p1, vcov = "HC0", bogus_arg = 123))
  m_small <- so_feols_multi("y_nb ~ x1 | firm", df_b)
  expect_error(m_small[[TRUE]])
  expect_error(m_small[[1.5]])
  expect_error(m_small[[1L, bogus = 1]])
  expect_error(summary(m_small, bogus = 1))
})

test_that("Phase C Round 1 regressions S1-S4: omit pre-slicing, chronological DK, aux stripping, post-fit VCOV", {
  df_b <- make_a3_fixture_b()

  # --- S1(a): I4 parity with Logical (NA) & non-factor Integer (NA) under missing="omit" ---
  df_bi <- df_b
  df_bi$flag <- rep(c(FALSE, TRUE), length.out = nrow(df_bi))
  df_bi$k_int <- rep(1:3, length.out = nrow(df_bi))
  df_bi$flag[2L] <- NA
  df_bi$k_int[5L] <- NA_integer_

  fe_single <- so_feols("y_nb ~ C(flag) + C(k_int) + x1 | firm", df_bi, vcov = "HC1", missing = "omit")
  expect_true("flag[T.true]" %in% names(coef(fe_single)))
  expect_false("flag[T.1]" %in% names(coef(fe_single)))
  expect_true("k_int[T.2]" %in% names(coef(fe_single)))
  fe_m <- so_feols_multi("y_nb ~ C(flag) + C(k_int) + sw0(x1) | firm", df_bi, vcov = "HC1", missing = "omit")
  expect_true("flag[T.true]" %in% names(coef(fe_m[[1L]])))
  expect_equal(coef(fe_m[[2L]]), coef(fe_single), tolerance = 1e-14)
  expect_equal(vcov(fe_m[[2L]]), vcov(fe_single), tolerance = 1e-14)

  fp_single <- so_fepois("y_nb ~ C(flag) + C(k_int) + x1 | firm", df_bi, vcov = "HC0", missing = "omit")
  fp_m <- so_fepois_multi("y_nb ~ C(flag) + C(k_int) + sw0(x1) | firm", df_bi, vcov = "HC0", missing = "omit")
  expect_true("flag[T.true]" %in% names(coef(fp_m[[1L]])))
  expect_equal(coef(fp_m[[2L]]), coef(fp_single), tolerance = 1e-13)

  fg_single <- so_feglm("y_bin ~ C(flag) + x1 | firm", df_bi, family = "binomial", link = "logit", missing = "omit")
  fg_m <- so_feglm_multi("y_bin ~ C(flag) + sw0(x1) | firm", df_bi, family = "binomial", link = "logit", missing = "omit")
  expect_true("flag[T.true]" %in% names(coef(fg_m[[1L]])))
  expect_equal(coef(fg_m[[2L]]), coef(fg_single), tolerance = 1e-13)

  fnb_single <- so_fenegbin("y_nb ~ C(flag) + x1 | firm", df_bi, missing = "omit")
  fnb_m <- so_fenegbin_multi("y_nb ~ C(flag) + sw0(x1) | firm", df_bi, missing = "omit")
  expect_true("flag[T.true]" %in% names(coef(fnb_m[[1L]])))
  expect_equal(coef(fnb_m[[2L]]), coef(fnb_single), tolerance = 1e-13)

  # split = "flag" and fsplit = "flag" with Logical NA preserve "false"/"true" labels
  m_sp_flag <- so_feols_multi("y_nb ~ x1 | firm", df_bi, split = "flag", missing = "omit")
  expect_identical(m_sp_flag$split_labels, c("flag == false", "flag == true"))
  m_fsp_flag <- so_feols_multi("y_nb ~ x1 | firm", df_bi, fsplit = "flag", missing = "omit")
  expect_identical(m_fsp_flag$split_labels, c("Full sample", "flag == false", "flag == true"))

  # --- S1(b): ~ . with Logical NA under missing = "omit" preserves Bool ---
  df_dot_lgl <- data.frame(
    y = df_b$y_nb,
    x1 = df_b$x1,
    flag = df_bi$flag,
    firm = df_b$firm
  )
  fit_dot_lgl <- so_fepois("y ~ . | firm", df_dot_lgl, missing = "omit")
  expect_identical(nobs(fit_dot_lgl), nrow(df_dot_lgl) - 1L)
  expect_false(summary(fit_dot_lgl)$diagnostics$active_mask[2L])

  # --- S1(c): Over-long weights rejected & simultaneous flag NA + weights NA omitted listwise ---
  expect_error(
    so_fepois("y_nb ~ C(flag) + x1 | firm", df_bi, weights = rep(1.0, nrow(df_bi) + 10L), vcov = "HC0", missing = "omit")
  )
  w_na <- rep(1.0, nrow(df_bi))
  w_na[4L] <- NA_real_
  fit_w_na <- so_fepois("y_nb ~ C(flag) + x1 | firm", df_bi, weights = w_na, vcov = "HC0", missing = "omit")
  expect_false(summary(fit_w_na)$diagnostics$active_mask[2L])
  expect_false(summary(fit_w_na)$diagnostics$active_mask[4L])
  expect_identical(nobs(fit_w_na), nrow(df_bi) - 2L)

  # --- S1(d): Interior Logical NA under missing = "omit" refused for HAC (fit-time & post-fit) ---
  df_int_na <- data.frame(y = df_b$y_nb, x1 = df_b$x1, flag = rep(c(FALSE, TRUE), length.out = nrow(df_b)))
  df_int_na$flag[5L] <- NA
  expect_error(so_fepois("y ~ flag + x1", df_int_na, vcov = "HAC", lags = 1L, missing = "omit"))
  fit_int_iid <- so_fepois("y ~ flag + x1", df_int_na, vcov = "OLS", missing = "omit")
  expect_error(vcov(fit_int_iid, type = "HAC", lags = 1L))
  expect_error(confint(fit_int_iid, vcov = "HAC", lags = 1L))
  fit_int_ols <- so_feols("y ~ flag + x1", df_int_na, vcov = "OLS", missing = "omit")
  expect_error(vcov(fit_int_ols, type = "HAC", lags = 1L))

  # --- S2(a): Chronological Driscoll-Kraay time_ids on descending-year shuffled panel ---
  shuf <- df_b[order(-df_b$year, df_b$firm), ]
  fp_dk_direct <- so_fepois("y_nb ~ x1 + x2 | firm", shuf, vcov = "DriscollKraay", time_ids = shuf$year, lags = 1L)
  fp_iid_shuf <- so_fepois("y_nb ~ x1 + x2 | firm", shuf, vcov = "OLS")
  expect_equal(
    vcov(fp_iid_shuf, type = "DriscollKraay", time_ids = shuf$year, lags = 1L),
    vcov(fp_dk_direct),
    tolerance = 1e-12
  )
  expect_equal(
    confint(fp_iid_shuf, vcov = "DriscollKraay", time_ids = shuf$year, lags = 1L),
    confint(fp_dk_direct),
    tolerance = 1e-12
  )
  fe_dk_direct <- so_feols("y_nb ~ x1 + x2 | firm", shuf, vcov = "DriscollKraay", time_ids = shuf$year, lags = 1L)
  fe_iid_shuf <- so_feols("y_nb ~ x1 + x2 | firm", shuf, vcov = "OLS")
  expect_equal(
    vcov(fe_iid_shuf, type = "DriscollKraay", time_ids = shuf$year, lags = 1L),
    vcov(fe_dk_direct),
    tolerance = 1e-12
  )

  # --- S2(b): cluster & time_ids with NA under missing="omit" (fit-time + post-fit active vs inactive) ---
  df_cl_na <- df_b
  df_cl_na$cl <- df_b$firm
  df_cl_na$cl[3L] <- NA_integer_
  df_cl_na$t_na <- df_b$year
  df_cl_na$t_na[3L] <- NA_integer_
  fp_cl_omit <- so_fepois("y_nb ~ x1 + x2 | firm", df_cl_na, vcov = "Cluster", cluster = "cl", missing = "omit")
  fp_cl_clean <- so_fepois("y_nb ~ x1 + x2 | firm", df_cl_na[-3L, ], vcov = "Cluster", cluster = "cl")
  expect_equal(coef(fp_cl_omit), coef(fp_cl_clean), tolerance = 1e-12)
  expect_equal(vcov(fp_cl_omit), vcov(fp_cl_clean), tolerance = 1e-12)

  fp_dk_omit <- so_fepois("y_nb ~ x1 + x2 | firm", df_cl_na, vcov = "DriscollKraay", time_ids = "t_na", lags = 1L, missing = "omit")
  fp_dk_clean <- so_fepois("y_nb ~ x1 + x2 | firm", df_cl_na[-3L, ], vcov = "DriscollKraay", time_ids = "t_na", lags = 1L)
  expect_equal(vcov(fp_dk_omit), vcov(fp_dk_clean), tolerance = 1e-12)

  # Post-fit vcov/confint/so_tidy ignore NA on omitted row 3, error loudly on active row 1
  df_y_na3 <- df_b
  df_y_na3$y_nb[3L] <- NA_real_
  fp_y_na3 <- so_fepois("y_nb ~ x1 + x2 | firm", df_y_na3, vcov = "OLS", missing = "omit")
  expect_equal(
    vcov(fp_y_na3, type = "Cluster", cluster = df_cl_na$cl),
    vcov(fp_cl_clean),
    tolerance = 1e-12
  )
  expect_equal(
    so_tidy(fp_y_na3, conf.int = TRUE, vcov = "Cluster", cluster = df_cl_na$cl)$std.error,
    so_tidy(fp_cl_clean, conf.int = TRUE)$std.error,
    tolerance = 1e-12
  )
  cl_active_na <- df_b$firm
  cl_active_na[1L] <- NA_integer_
  expect_error(vcov(fp_y_na3, type = "Cluster", cluster = cl_active_na))

  # --- S3(a): ~ . does NOT leak string-named cluster/weights/offset/time_ids, explicit mention allowed ---
  df_aux <- data.frame(
    y = df_b$y_nb,
    x1 = df_b$x1,
    x2 = df_b$x2,
    firm = df_b$firm,
    cl = df_b$firm,
    w = seq(0.8, 2.2, length.out = nrow(df_b)),
    off = rep(0.1, nrow(df_b))
  )
  fp_dot_aux <- so_fepois("y ~ . | firm", df_aux, vcov = "Cluster", cluster = "cl", weights = "w", offset = "off")
  expect_identical(sort(names(coef(fp_dot_aux))), c("x1", "x2"))
  fe_dot_aux <- so_feols("y ~ . | firm", df_aux, vcov = "Cluster", cluster = "cl", weights = "w")
  expect_identical(sort(names(coef(fe_dot_aux))), c("off", "x1", "x2"))
  fpm_dot_aux <- so_fepois_multi("y ~ . | firm", df_aux, vcov = "Cluster", cluster = "cl", weights = "w", offset = "off")
  expect_identical(sort(names(coef(fpm_dot_aux[[1L]]))), c("x1", "x2"))

  # Explicitly naming `w` in formula alongside weights = "w" remains allowed
  fp_explicit_w <- so_fepois("y ~ x1 + w | firm", df_aux, vcov = "HC0", weights = "w")
  expect_identical(names(coef(fp_explicit_w)), c("x1", "w"))

  # --- S3(b): Misspelled column names error explicitly (including 2-row data!) ---
  expect_error(so_fepois("y ~ x1 | firm", df_aux, vcov = "Cluster", cluster = "typo"), "not found")
  expect_error(so_fepois("y ~ x1 | firm", df_aux, vcov = "Cluster", cluster = c("firm", "typo")), "not found")
  expect_error(so_fepois("y ~ x1 | firm", df_aux[1:2, ], vcov = "Cluster", cluster = c("firm", "typo")), "not found")
  expect_error(so_fepois("y ~ x1 | firm", df_aux, vcov = "DriscollKraay", time_ids = "typo"), "not found")
  expect_error(so_fepois("y ~ x1 | firm", df_aux, vcov = "HC0", weights = "typo"), "not found")
  expect_error(so_fepois("y ~ x1 | firm", df_aux, offset = "typo"), "not found")

  # --- S4(a): so_tidy() & confint() post-fit vcov overrides across so_feols/so_feglm/so_fepois/so_fenegbin ---
  for (spec in list(
    list(
      iid = so_feols("y_nb ~ x1 + x2 | firm + year", df_b, vcov = "OLS"),
      cl = so_feols("y_nb ~ x1 + x2 | firm + year", df_b, vcov = "Cluster", cluster = "firm")
    ),
    list(
      iid = so_feglm("y_bin ~ x1 + x2 | firm + year", df_b, family = "binomial", link = "logit", vcov = "OLS"),
      cl = so_feglm("y_bin ~ x1 + x2 | firm + year", df_b, family = "binomial", link = "logit", vcov = "Cluster", cluster = "firm")
    ),
    list(
      iid = so_fepois("y_nb ~ x1 + x2 | firm + year", df_b, vcov = "OLS"),
      cl = so_fepois("y_nb ~ x1 + x2 | firm + year", df_b, vcov = "Cluster", cluster = "firm")
    ),
    list(
      iid = so_fenegbin("y_nb ~ x1 + x2 | firm + year", df_b, vcov = "OLS"),
      cl = so_fenegbin("y_nb ~ x1 + x2 | firm + year", df_b, vcov = "Cluster", cluster = "firm")
    )
  )) {
    td_re <- so_tidy(spec$iid, conf.int = TRUE, vcov = "Cluster", cluster = df_b$firm)
    td_cl <- so_tidy(spec$cl, conf.int = TRUE)
    expect_equal(td_re$std.error, td_cl$std.error, tolerance = 1e-12)
    expect_equal(td_re$p.value, td_cl$p.value, tolerance = 1e-12)
    expect_equal(td_re$conf.low, td_cl$conf.low, tolerance = 1e-12)
    expect_equal(td_re$conf.high, td_cl$conf.high, tolerance = 1e-12)
    expect_equal(
      confint(spec$iid, vcov = "Cluster", cluster = df_b$firm),
      confint(spec$cl),
      tolerance = 1e-12
    )
  }

  # Unsupported VCOV override on model classes without post-fit vcov recomputation rejected
  m_glm <- so_glm(y_bin ~ x1 + x2, df_b, family = "binomial")
  expect_error(vcov(m_glm, type = "HC1"))
  expect_error(confint(m_glm, vcov = "HC1"))
  expect_error(so_tidy(m_glm, vcov = "HC1"))

  # --- S4(b): Strict R FFI hygiene in so_feols & so_feols_fit ---
  expect_error(so_feols("y_nb ~ x1 | firm", df_b, drop_singletons = NA))
  expect_error(so_feols("y_nb ~ x1 | firm", df_b, hdfe_max_iter = 100.5))
  expect_error(so_feols_fit(df_b$y_nb, as.matrix(df_b[, c("x1", "x2")]), list(df_b$firm), drop_singletons = NA))
  expect_error(so_feols_fit(df_b$y_nb, as.matrix(df_b[, c("x1", "x2")]), list(df_b$firm), hdfe_max_iter = 100.5))
})

test_that("Phase C Round 2 regressions R2-S1 & R2-S2: partial-branch Bool NA & matrix/ritest aux NA", {
  df_b <- make_a3_fixture_b()
  fa <- make_a3_fixture_a()

  # --- R2-S1: Partial-branch Logical with NA under missing = "omit" ---
  df_bi <- df_b
  df_bi$flag <- rep(c(FALSE, TRUE), length.out = nrow(df_bi))
  df_bi$flag[2L] <- NA

  # 1) sw0(C(flag))
  m_c <- so_fepois_multi("y_nb ~ x1 + sw0(C(flag)) | firm", df_bi, vcov = "HC0", missing = "omit")
  ref_c1 <- so_fepois("y_nb ~ x1 | firm", df_bi, vcov = "HC0", missing = "omit")
  ref_c2 <- so_fepois("y_nb ~ x1 + C(flag) | firm", df_bi, vcov = "HC0", missing = "omit")
  expect_identical(nobs(m_c[[1L]]), nrow(df_bi))
  expect_identical(nobs(m_c[[2L]]), nrow(df_bi) - 1L)
  expect_true("flag[T.true]" %in% names(coef(m_c[[2L]])))
  expect_false("flag[T.1]" %in% names(coef(m_c[[2L]])))
  expect_equal(coef(m_c[[1L]]), coef(ref_c1), tolerance = 1e-13)
  expect_equal(vcov(m_c[[1L]]), vcov(ref_c1), tolerance = 1e-13)
  expect_equal(coef(m_c[[2L]]), coef(ref_c2), tolerance = 1e-13)
  expect_equal(vcov(m_c[[2L]]), vcov(ref_c2), tolerance = 1e-13)

  # 2) sw0(i(flag))
  m_i <- so_fepois_multi("y_nb ~ x1 + sw0(i(flag)) | firm", df_bi, vcov = "HC0", missing = "omit")
  ref_i2 <- so_fepois("y_nb ~ x1 + i(flag) | firm", df_bi, vcov = "HC0", missing = "omit")
  expect_identical(nobs(m_i[[1L]]), nrow(df_bi))
  expect_identical(nobs(m_i[[2L]]), nrow(df_bi) - 1L)
  expect_true("flag::true" %in% names(coef(m_i[[2L]])))
  expect_false("flag::1" %in% names(coef(m_i[[2L]])))
  expect_equal(coef(m_i[[1L]]), coef(ref_c1), tolerance = 1e-13)
  expect_equal(coef(m_i[[2L]]), coef(ref_i2), tolerance = 1e-13)
  expect_equal(vcov(m_i[[2L]]), vcov(ref_i2), tolerance = 1e-13)

  # 3) csw0(firm, flag) preserves all 60 rows on branches without `flag` and omits row 2 on branch 3
  m_fe_csw <- so_feols_multi("y_nb ~ x1 | csw0(firm, flag)", df_bi, vcov = "HC1", missing = "omit")
  expect_identical(nobs(m_fe_csw[[1L]]), nrow(df_bi))
  expect_identical(nobs(m_fe_csw[[2L]]), nrow(df_bi))
  expect_identical(nobs(m_fe_csw[[3L]]), nrow(df_bi) - 1L)

  # 4) split = "flag" with NA at boundary row 12 between contiguous FALSE (1..11) and TRUE (13..24)
  #    must NOT falsely trip interior-omission HAC refusal!
  df_hac_sp <- df_b
  df_hac_sp$flag <- c(rep(FALSE, 11L), NA, rep(TRUE, 12L))
  m_hac_sp <- so_feols_multi("y_nb ~ x1 | firm", df_hac_sp, split = "flag", vcov = "HAC", lags = 1L, missing = "omit")
  expect_identical(m_hac_sp$split_labels, c("flag == false", "flag == true"))
  expect_identical(nobs(m_hac_sp[[1L]]), 11L)
  expect_identical(nobs(m_hac_sp[[2L]]), 12L)

  # --- R2-S2: Matrix & ritest shims under missing = "omit" with NA in fe_groups/cluster/time_ids/strata/perm_clusters ---
  idx_keep <- setdiff(seq_along(fa$y), 3L)

  # 1) so_fepois_fit with NA in cluster, fe_groups, and time_ids
  cl_na <- fa$firm
  cl_na[3L] <- NA_integer_
  fe_na <- fa$firm
  fe_na[3L] <- NA_integer_
  t_na <- fa$year
  t_na[3L] <- NA_integer_

  fp_cl_omit <- so_fepois_fit(
    fa$y, fa$x,
    fe_groups = list(fa$firm, fa$year),
    vcov = "Cluster", cluster = cl_na,
    missing = "omit"
  )
  fp_cl_ref <- so_fepois_fit(
    fa$y[idx_keep], fa$x[idx_keep, , drop = FALSE],
    fe_groups = list(fa$firm[idx_keep], fa$year[idx_keep]),
    vcov = "Cluster", cluster = fa$firm[idx_keep],
    missing = "raise"
  )
  expect_equal(coef(fp_cl_omit), coef(fp_cl_ref), tolerance = 1e-12)
  expect_equal(vcov(fp_cl_omit), vcov(fp_cl_ref), tolerance = 1e-12)
  expect_false(summary(fp_cl_omit)$diagnostics$active_mask[3L])

  fp_fe_omit <- so_fepois_fit(
    fa$y, fa$x,
    fe_groups = list(fe_na, fa$year),
    vcov = "HC1",
    missing = "omit"
  )
  fp_fe_ref <- so_fepois_fit(
    fa$y[idx_keep], fa$x[idx_keep, , drop = FALSE],
    fe_groups = list(fa$firm[idx_keep], fa$year[idx_keep]),
    vcov = "HC1",
    missing = "raise"
  )
  expect_equal(coef(fp_fe_omit), coef(fp_fe_ref), tolerance = 1e-12)
  expect_equal(vcov(fp_fe_omit), vcov(fp_fe_ref), tolerance = 1e-12)

  fp_dk_omit <- so_fepois_fit(
    fa$y, fa$x,
    fe_groups = list(fa$firm),
    vcov = "DriscollKraay", time_ids = t_na, lags = 1L,
    missing = "omit"
  )
  fp_dk_ref <- so_fepois_fit(
    fa$y[idx_keep], fa$x[idx_keep, , drop = FALSE],
    fe_groups = list(fa$firm[idx_keep]),
    vcov = "DriscollKraay", time_ids = fa$year[idx_keep], lags = 1L,
    missing = "raise"
  )
  expect_equal(coef(fp_dk_omit), coef(fp_dk_ref), tolerance = 1e-12)
  expect_equal(vcov(fp_dk_omit), vcov(fp_dk_ref), tolerance = 1e-12)

  # Interior fe_groups NA omission refuses HAC in matrix fit
  expect_error(
    so_fepois_fit(fa$y, fa$x, fe_groups = list(fe_na), vcov = "HAC", lags = 1L, missing = "omit")
  )
  # Factor time_ids rejected in matrix fit
  expect_error(
    so_fepois_fit(fa$y, fa$x, fe_groups = list(fa$firm), vcov = "DriscollKraay", time_ids = factor(fa$year))
  )
  # NA rejected under missing = "raise"
  expect_error(
    so_fepois_fit(fa$y, fa$x, fe_groups = list(fe_na), vcov = "HC1", missing = "raise")
  )

  # 2) so_feols_fit with NA in fe_groups & cluster
  feols_omit <- so_feols_fit(
    fa$y, fa$x,
    fe_groups = list(fe_na, fa$year),
    vcov = "Cluster", cluster = cl_na,
    missing = "omit"
  )
  feols_ref <- so_feols_fit(
    fa$y[idx_keep], fa$x[idx_keep, , drop = FALSE],
    fe_groups = list(fa$firm[idx_keep], fa$year[idx_keep]),
    vcov = "Cluster", cluster = fa$firm[idx_keep],
    missing = "raise"
  )
  expect_equal(coef(feols_omit), coef(feols_ref), tolerance = 1e-12)
  expect_equal(vcov(feols_omit), vcov(feols_ref), tolerance = 1e-12)
  expect_error(
    so_feols_fit(fa$y, fa$x, fe_groups = list(fe_na), vcov = "HAC", lags = 1L, missing = "omit")
  )

  # 3) so_ritest_feols & so_ritest_ols with NA in fe_groups, strata, perm_clusters
  #    Cluster permutation requires target regressor constant within each active cluster.
  cl_perm <- fa$firm
  cl_perm_na <- cl_perm
  cl_perm_na[3L] <- NA_integer_
  x_cl_ri <- cbind(trt = as.double(cl_perm %% 2L), x2 = fa$x[, 2L])
  fe_yr_na <- fa$year
  fe_yr_na[3L] <- NA_integer_
  ri_cl_omit <- so_ritest_feols(
    fa$y, x_cl_ri, target_col = 1L,
    fe_groups = list(fe_yr_na),
    scheme = "cluster", perm_clusters = cl_perm_na,
    n_reps = 49L, seed = 42L, missing = "omit"
  )
  ri_cl_ref <- so_ritest_feols(
    fa$y[idx_keep], x_cl_ri[idx_keep, , drop = FALSE], target_col = 1L,
    fe_groups = list(fa$year[idx_keep]),
    scheme = "cluster", perm_clusters = cl_perm[idx_keep],
    n_reps = 49L, seed = 42L, missing = "raise"
  )
  expect_equal(ri_cl_omit$observed_stat, ri_cl_ref$observed_stat, tolerance = 1e-12)
  expect_equal(ri_cl_omit$p_value, ri_cl_ref$p_value, tolerance = 1e-12)

  st_na <- fa$year
  st_na[3L] <- NA_integer_
  ri_st_omit <- so_ritest_ols(
    fa$y, cbind(1.0, fa$x), target_col = 2L,
    scheme = "within_strata", strata = st_na,
    n_reps = 49L, seed = 42L, missing = "omit"
  )
  ri_st_ref <- so_ritest_ols(
    fa$y[idx_keep], cbind(1.0, fa$x[idx_keep, , drop = FALSE]), target_col = 2L,
    scheme = "within_strata", strata = fa$year[idx_keep],
    n_reps = 49L, seed = 42L, missing = "raise"
  )
  expect_equal(ri_st_omit$observed_stat, ri_st_ref$observed_stat, tolerance = 1e-12)
  expect_equal(ri_st_omit$p_value, ri_st_ref$p_value, tolerance = 1e-12)
})
