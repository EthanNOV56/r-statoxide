test_that("Kaplan-Meier, Nelson-Aalen, and Log-Rank match live CRAN survival package", {
  skip_if_not_installed("survival")

  aml <- survival::aml
  km_so <- so_kaplan_meier(aml$time, aml$status, level = 0.95, ci_method = "log_log")
  km_ref <- survival::survfit(survival::Surv(time, status) ~ 1, data = aml, conf.type = "log-log")

  expect_s3_class(km_so, "so_km")
  expect_output(print(km_so), "Kaplan-Meier")
  expect_equal(km_so$time, km_ref$time, tolerance = 1e-12)
  expect_equal(km_so$surv, km_ref$surv, tolerance = 1e-11)
  expect_equal(km_so$std.err, km_ref$std.err * km_ref$surv, tolerance = 1e-10)
  expect_equal(km_so$lower, km_ref$lower, tolerance = 1e-10)
  expect_equal(km_so$upper, km_ref$upper, tolerance = 1e-10)
  expect_equal(predict(km_so, c(0, 9, 25)), c(1.0, km_ref$surv[km_ref$time == 9], km_ref$surv[km_ref$time == 23]), tolerance = 1e-11)
  expect_true(is.data.frame(so_tidy(km_so)))

  # Nelson-Aalen cumulative hazard parity
  na_so <- so_nelson_aalen(aml$time, aml$status)
  na_ref <- survival::survfit(survival::Surv(time, status) ~ 1, data = aml, stype = 2, ctype = 1)
  expect_equal(na_so$cumhaz, na_ref$cumhaz, tolerance = 1e-11)
  expect_equal(na_so$surv, na_ref$surv, tolerance = 1e-11)

  # Log-rank test parity vs survival::survdiff
  lr_so <- so_logrank_test(aml$time, aml$status, aml$x)
  lr_ref <- survival::survdiff(survival::Surv(time, status) ~ x, data = aml)
  expect_s3_class(lr_so, "so_htest")
  expect_equal(lr_so$statistic, unname(lr_ref$chisq), tolerance = 1e-10)
  expect_equal(lr_so$p.value, stats::pchisq(lr_ref$chisq, df = 1, lower.tail = FALSE), tolerance = 1e-10)
})

test_that("Cox PH (formula & matrix) matches live CRAN survival::coxph across Efron & Breslow ties", {
  skip_if_not_installed("survival")

  ov <- survival::ovarian
  for (tie in c("efron", "breslow")) {
    cox_so <- so_cox_ph(Surv(futime, fustat) ~ age + rx + resid.ds, data = ov, ties = tie)
    cox_ref <- survival::coxph(survival::Surv(futime, fustat) ~ age + rx + resid.ds, data = ov, ties = tie)

    expect_s3_class(cox_so, "so_cox")
    expect_s3_class(cox_so, "so_fit")
    expect_equal(unname(coef(cox_so)), unname(coef(cox_ref)), tolerance = 1e-7)
    expect_equal(unname(vcov(cox_so)), unname(vcov(cox_ref)), tolerance = 1e-6)
    expect_equal(as.numeric(logLik(cox_so)), as.numeric(logLik(cox_ref)), tolerance = 1e-8)
    expect_equal(nobs(cox_so), nrow(ov))
    expect_equal(
      unname(predict(cox_so, newdata = ov, type = "risk")),
      unname(stats::predict(cox_ref, newdata = ov, type = "risk")),
      tolerance = 1e-6
    )
    expect_equal(
      residuals(cox_so, type = "martingale"),
      unname(stats::residuals(cox_ref, type = "martingale")),
      tolerance = 1e-6
    )
  }

  # Matrix interface parity + cox.zph + tidy/glance
  X_ov <- as.matrix(ov[, c("age", "rx", "resid.ds")])
  cox_mat <- so_cox_ph_fit(X_ov, ov$futime, ov$fustat, ties = "efron")
  cox_ref <- survival::coxph(survival::Surv(futime, fustat) ~ age + rx + resid.ds, data = ov, ties = "efron")
  expect_equal(unname(coef(cox_mat)), unname(coef(cox_ref)), tolerance = 1e-7)
  expect_equal(unname(confint(cox_mat)), unname(confint(cox_ref)), tolerance = 1e-6)

  zph_so <- so_cox_zph(cox_mat, transform = "km")
  expect_equal(nrow(zph_so$table), 3L)
  expect_true(is.finite(zph_so$global$p.value))

  expect_equal(nrow(so_tidy(cox_mat, conf.int = TRUE)), 3L)
  gl <- so_glance(cox_mat)
  expect_equal(gl$concordance, unname(cox_ref$concordance["concordance"]), tolerance = 1e-6)
  expect_output(print(cox_mat), "Cox")
})

test_that("Parametric AFT models match live CRAN survival::survreg", {
  skip_if_not_installed("survival")

  ov <- survival::ovarian
  X_ov <- as.matrix(ov[, c("age", "rx")])

  for (fam in c("weibull", "lognormal", "loglogistic")) {
    aft_so <- so_aft(X_ov, ov$futime, ov$fustat, family = fam)
    aft_ref <- survival::survreg(survival::Surv(futime, fustat) ~ age + rx, data = ov, dist = fam)

    expect_s3_class(aft_so, "so_aft")
    expect_s3_class(aft_so, "so_fit")
    # Match location coefficients (Intercept, age, rx) + logLik + scale
    expect_equal(
      unname(coef(aft_so)[c("(Intercept)", "age", "rx")]),
      unname(coef(aft_ref)),
      tolerance = 1e-5
    )
    expect_equal(as.numeric(logLik(aft_so)), as.numeric(logLik(aft_ref)), tolerance = 1e-5)
    expect_equal(so_glance(aft_so)$scale, aft_ref$scale, tolerance = 1e-5)
    med_pred <- predict(aft_so, newdata = X_ov[1:5, , drop = FALSE], type = "median")
    expect_true(all(med_pred > 0))
    surv_pred <- predict(aft_so, newdata = X_ov[1:3, , drop = FALSE], type = "survival", times = c(100, 300, 600))
    expect_equal(dim(surv_pred), c(3L, 3L))
    expect_true(all(surv_pred >= 0 & surv_pred <= 1))
  }

  # Formula interface check
  aft_form <- so_aft(Surv(futime, fustat) ~ age + rx, ov, family = "weibull")
  aft_ref <- survival::survreg(survival::Surv(futime, fustat) ~ age + rx, data = ov, dist = "weibull")
  expect_equal(
    unname(coef(aft_form)[c("(Intercept)", "age", "rx")]),
    unname(coef(aft_ref)),
    tolerance = 1e-5
  )
})

test_that("Harrell C-index, Uno C-index, Aalen-Johansen CIF, and Fine-Gray match exact conventions", {
  skip_if_not_installed("survival")

  ov <- survival::ovarian
  cox_ref <- survival::coxph(survival::Surv(futime, fustat) ~ age + rx, data = ov)
  eta <- as.numeric(stats::predict(cox_ref, type = "lp"))

  # Harrell C-index uses predicted_scores (higher = longer survival = -eta)
  c_so <- so_concordance_index(ov$futime, ov$fustat, predicted_scores = -eta)
  c_ref <- survival::concordance(survival::Surv(futime, fustat) ~ I(-eta), data = ov)$concordance
  expect_equal(c_so, unname(c_ref), tolerance = 1e-11)

  # Uno IPCW C-index uses risk_scores (higher = higher risk = +eta)
  uno <- so_uno_c_index(ov$futime, ov$fustat, ov$futime, ov$fustat, risk_scores = eta)
  expect_true(is.finite(uno) && uno > 0.5 && uno <= 1.0)

  # Competing risks: Aalen-Johansen CIF1 + CIF2 + S_overall == 1.0
  times_cr <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12)
  etypes <- c(1L, 2L, 0L, 1L, 1L, 2L, 0L, 2L, 1L, 0L, 2L, 1L)
  aj1 <- so_aalen_johansen(times_cr, etypes, target_cause = 1L)
  aj2 <- so_aalen_johansen(times_cr, etypes, target_cause = 2L)
  expect_s3_class(aj1, "so_aj")
  expect_equal(aj1$cif + aj2$cif + aj1$overall_surv, rep(1.0, length(aj1$time)), tolerance = 1e-11)
  expect_output(print(aj1), "Aalen-Johansen")

  # Fine-Gray subdistribution hazard model
  set.seed(404)
  n_fg <- 80L
  X_fg <- matrix(rnorm(n_fg * 2L), nrow = n_fg, ncol = 2L, dimnames = list(NULL, c("x1", "x2")))
  t_fg <- rexp(n_fg, rate = exp(0.6 * X_fg[, 1L]))
  ev_fg <- sample(c(0L, 1L, 2L), n_fg, replace = TRUE, prob = c(0.2, 0.45, 0.35))
  fg <- so_fine_gray(X_fg, t_fg, ev_fg, target_cause = 1L)
  expect_s3_class(fg, "so_fine_gray")
  expect_s3_class(fg, "so_fit")
  expect_length(coef(fg), 2L)
  expect_equal(dim(vcov(fg)), c(2L, 2L))
  cif_pred <- predict(fg, newdata = X_fg[1:4, , drop = FALSE], times = c(0.5, 1.0))
  expect_equal(dim(cif_pred), c(4L, 2L))
  expect_true(all(cif_pred >= 0 & cif_pred <= 1))
})
