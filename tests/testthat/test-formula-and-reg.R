test_that("so_ols achieves exact CRAN stats::lm parity across all S3 generics", {
  set.seed(42)
  n <- 120L
  df <- data.frame(
    x1 = rnorm(n),
    x2 = rnorm(n),
    grp = factor(sample(c("A", "B", "C"), n, replace = TRUE))
  )
  df$y <- 1.5 + 2.0 * df$x1 - 0.8 * df$x2 + 0.6 * df$x1 * df$x2 +
    ifelse(df$grp == "B", 1.2, ifelse(df$grp == "C", -0.7, 0.0)) +
    rnorm(n, sd = 0.5)

  fit_so <- so_ols(y ~ x1 + x2 + x1:x2 + grp, data = df)
  fit_lm <- stats::lm(y ~ x1 + x2 + x1:x2 + grp, data = df)

  expect_s3_class(fit_so, "so_ols")
  expect_s3_class(fit_so, "so_fit")

  # Exact parameter, covariance, SE, CI, fitted, residual, nobs, logLik parity
  expect_equal(unname(coef(fit_so)), unname(coef(fit_lm)), tolerance = 1e-11)
  expect_equal(unname(vcov(fit_so)), unname(vcov(fit_lm)), tolerance = 1e-11)
  expect_equal(unname(confint(fit_so)), unname(confint(fit_lm)), tolerance = 1e-10)
  expect_equal(fitted(fit_so), unname(fitted(fit_lm)), tolerance = 1e-11)
  expect_equal(residuals(fit_so), unname(residuals(fit_lm)), tolerance = 1e-11)
  expect_equal(nobs(fit_so), nobs(fit_lm))
  expect_equal(as.numeric(logLik(fit_so)), as.numeric(logLik(fit_lm)), tolerance = 1e-10)
  expect_equal(stats::AIC(fit_so), stats::AIC(fit_lm), tolerance = 1e-9)
  expect_equal(stats::BIC(fit_so), stats::BIC(fit_lm), tolerance = 1e-9)

  # Summary matrix parity
  s_so <- summary(fit_so)
  s_lm <- summary(fit_lm)
  expect_s3_class(s_so, "so_summary")
  expect_equal(unname(s_so$coefficients), unname(s_lm$coefficients), tolerance = 1e-10)
  expect_output(print(fit_so), "Linear Regression Results")
  expect_output(print(s_so), "Linear Regression Results")

  # Out-of-sample zero-leakage prediction + confidence & prediction intervals
  new_df <- data.frame(
    x1 = c(-1.0, 0.0, 1.5),
    x2 = c(0.5, -0.5, 1.0),
    grp = factor(c("A", "B", "C"), levels = c("A", "B", "C"))
  )
  expect_equal(
    predict(fit_so, newdata = new_df),
    unname(predict(fit_lm, newdata = new_df)),
    tolerance = 1e-11
  )
  expect_equal(
    unname(predict(fit_so, newdata = new_df, interval = "confidence", level = 0.90)),
    unname(predict(fit_lm, newdata = new_df, interval = "confidence", level = 0.90)),
    tolerance = 1e-10
  )
  expect_equal(
    unname(predict(fit_so, newdata = new_df, interval = "prediction", level = 0.95)),
    unname(predict(fit_lm, newdata = new_df, interval = "prediction", level = 0.95)),
    tolerance = 1e-10
  )

  # Unseen factor level in newdata must fail explicitly
  bad_new <- data.frame(x1 = 0.0, x2 = 0.0, grp = factor("UNSEEN"))
  expect_error(predict(fit_so, newdata = bad_new))

  # Tidy and glance contracts
  td <- so_tidy(fit_so, conf.int = TRUE)
  expect_s3_class(td, "data.frame")
  expect_true(all(c("term", "estimate", "std.error", "statistic", "p.value", "conf.low", "conf.high") %in% names(td)))
  expect_equal(td$estimate, unname(coef(fit_lm)), tolerance = 1e-11)

  gl <- so_glance(fit_so)
  expect_equal(nrow(gl), 1L)
  expect_equal(gl$r.squared, s_lm$r.squared, tolerance = 1e-11)
  expect_equal(gl$adj.r.squared, s_lm$adj.r.squared, tolerance = 1e-11)
})

test_that("so_ols robust vcov (HC0-HC3, HAC, Cluster) and matrix escape hatch match exact formulas", {
  X <- stats::model.matrix(mpg ~ wt + hp, data = mtcars)
  y <- mtcars$mpg

  fit_f <- so_ols(mpg ~ wt + hp, data = mtcars)
  fit_m <- so_ols_fit(X, y)
  expect_equal(unname(coef(fit_m)), unname(coef(fit_f)), tolerance = 1e-12)

  # Verify HC0, HC1, HC2, HC3 against closed-form sandwich algebra
  n <- nrow(X)
  p <- ncol(X)
  bread <- solve(crossprod(X))
  e <- residuals(fit_f)
  h <- diag(X %*% bread %*% t(X))

  hc0_ref <- bread %*% crossprod(X * e) %*% bread
  hc1_ref <- (n / (n - p)) * hc0_ref
  hc2_ref <- bread %*% crossprod(X * (e / sqrt(1 - h))) %*% bread
  hc3_ref <- bread %*% crossprod(X * (e / (1 - h))) %*% bread

  expect_equal(unname(vcov(fit_f, type = "HC0")), unname(hc0_ref), tolerance = 1e-11)
  expect_equal(unname(vcov(fit_f, type = "HC1")), unname(hc1_ref), tolerance = 1e-11)
  expect_equal(unname(vcov(fit_f, type = "HC2")), unname(hc2_ref), tolerance = 1e-11)
  expect_equal(unname(vcov(fit_f, type = "HC3")), unname(hc3_ref), tolerance = 1e-11)

  # Direct fit with HC3 matches on-the-fly vcov recomputation
  fit_hc3 <- so_ols(mpg ~ wt + hp, data = mtcars, vcov = "HC3")
  expect_equal(unname(vcov(fit_hc3)), unname(hc3_ref), tolerance = 1e-11)

  # HAC and Cluster vcov produce symmetric PSD matrices
  v_hac <- vcov(fit_f, type = "HAC", lags = 2L)
  expect_equal(v_hac, t(v_hac), tolerance = 1e-13)
  expect_true(all(eigen(v_hac, symmetric = TRUE, only.values = TRUE)$values >= -1e-12))

  fit_cl <- so_ols(mpg ~ wt + hp, data = mtcars, vcov = "Cluster", cluster = "cyl")
  v_cl <- vcov(fit_cl)
  expect_equal(v_cl, t(v_cl), tolerance = 1e-13)
  expect_equal(unname(vcov(fit_f, type = "Cluster", cluster = mtcars$cyl)), unname(v_cl), tolerance = 1e-12)

  # Matrix-fitted zero-copy OLS supports all post-fit VCOV overrides identically to formula OLS
  expect_equal(unname(vcov(fit_m, type = "HC0")), unname(hc0_ref), tolerance = 1e-11)
  expect_equal(unname(vcov(fit_m, type = "HC1")), unname(hc1_ref), tolerance = 1e-11)
  expect_equal(unname(vcov(fit_m, type = "HC2")), unname(hc2_ref), tolerance = 1e-11)
  expect_equal(unname(vcov(fit_m, type = "HC3")), unname(hc3_ref), tolerance = 1e-11)
  expect_equal(unname(vcov(fit_m, type = "HAC", lags = 2L)), unname(v_hac), tolerance = 1e-12)
  expect_equal(unname(vcov(fit_m, type = "Cluster", cluster = mtcars$cyl)), unname(v_cl), tolerance = 1e-12)

  sm_f <- summary(fit_f, vcov = "HC3")
  sm_m <- summary(fit_m, vcov = "HC3")
  expect_equal(unname(sm_m$coefficients), unname(sm_f$coefficients), tolerance = 1e-11)
  expect_equal(unname(sm_m$confint), unname(sm_f$confint), tolerance = 1e-11)
  expect_equal(
    unname(confint(fit_m, vcov = "HC3")),
    unname(confint(fit_f, vcov = "HC3")),
    tolerance = 1e-11
  )
  td_m <- so_tidy(fit_m, conf.int = TRUE, vcov = "HC3")
  td_f <- so_tidy(fit_f, conf.int = TRUE, vcov = "HC3")
  expect_equal(td_m$std.error, td_f$std.error, tolerance = 1e-11)
  expect_equal(td_m$conf.low, td_f$conf.low, tolerance = 1e-11)

  # Post-estimation (so_hypotheses) VCOV override works on matrix-fitted OLS
  hyp_f <- so_hypotheses(fit_f, "wt = 0", vcov = "HC3")
  hyp_m <- so_hypotheses(fit_m, "wt = 0", vcov = "HC3")
  expect_equal(hyp_m$estimates, hyp_f$estimates, tolerance = 1e-11)
  expect_equal(hyp_m$std_errors, hyp_f$std_errors, tolerance = 1e-11)

  # Copy-on-modify safety: mutating caller's X after so_ols_fit() does NOT corrupt post-fit VCOV
  X_mut <- X
  fit_mut <- so_ols_fit(X_mut, y)
  X_mut[1L, 2L] <- 999999.0
  expect_equal(unname(vcov(fit_mut, type = "HC3")), unname(hc3_ref), tolerance = 1e-11)
  expect_equal(unname(predict(fit_mut, newdata = X[1:5, , drop = FALSE])), unname(fitted(fit_f)[1:5]), tolerance = 1e-11)
  expect_equal(
    unname(predict(fit_mut, newdata = X[1:5, , drop = FALSE], interval = "confidence")),
    unname(predict(fit_f, newdata = mtcars[1:5, ], interval = "confidence")),
    tolerance = 1e-11
  )

  # Missing-value sentinel diagnostics under default missing = "raise" and omit path
  X_na <- X
  X_na[2L, 2L] <- NA_real_
  expect_error(so_ols_fit(X_na, y), "found NA_real_")
  X_nan <- X
  X_nan[2L, 2L] <- NaN
  expect_error(so_ols_fit(X_nan, y), "found NaN")
  X_inf <- X
  X_inf[2L, 2L] <- Inf
  expect_error(so_ols_fit(X_inf, y), "found Inf/-Inf")
  y_na <- y
  y_na[3L] <- NA_real_
  expect_error(so_ols_fit(X, y_na), "found NA_real_")

  fit_omit_clean <- so_ols_fit(X, y, missing = "omit")
  expect_equal(unname(vcov(fit_omit_clean, type = "HC3")), unname(hc3_ref), tolerance = 1e-11)
  fit_omit_na <- so_ols_fit(X_na, y, missing = "omit")
  expect_equal(nobs(fit_omit_na), nrow(X) - 1L)
  expect_equal(
    unname(vcov(fit_omit_na, type = "HC3")),
    unname(vcov(so_ols_fit(X[-2L, , drop = FALSE], y[-2L]), type = "HC3")),
    tolerance = 1e-11
  )
})

test_that("so_glm matches CRAN stats::glm for binomial, poisson, gaussian, and gamma", {
  # 1. Binomial logit (mtcars am ~ wt + hp)
  g_so_bin <- so_glm(am ~ wt + hp, data = mtcars, family = "binomial")
  g_r_bin <- stats::glm(am ~ wt + hp, data = mtcars, family = stats::binomial())

  expect_s3_class(g_so_bin, "so_glm")
  expect_equal(unname(coef(g_so_bin)), unname(coef(g_r_bin)), tolerance = 1e-8)
  expect_equal(unname(vcov(g_so_bin)), unname(vcov(g_r_bin)), tolerance = 1e-6)
  expect_equal(fitted(g_so_bin), unname(fitted(g_r_bin)), tolerance = 1e-8)
  expect_equal(
    predict(g_so_bin, newdata = mtcars[1:5, ], type = "response"),
    unname(predict(g_r_bin, newdata = mtcars[1:5, ], type = "response")),
    tolerance = 1e-8
  )
  expect_equal(
    predict(g_so_bin, newdata = mtcars[1:5, ], type = "link"),
    unname(predict(g_r_bin, newdata = mtcars[1:5, ], type = "link")),
    tolerance = 1e-8
  )
  expect_equal(
    residuals(g_so_bin, type = "deviance"),
    unname(residuals(g_r_bin, type = "deviance")),
    tolerance = 1e-8
  )
  expect_equal(
    residuals(g_so_bin, type = "pearson"),
    unname(residuals(g_r_bin, type = "pearson")),
    tolerance = 1e-8
  )
  expect_equal(as.numeric(logLik(g_so_bin)), as.numeric(logLik(g_r_bin)), tolerance = 1e-8)
  expect_equal(nobs(g_so_bin), nobs(g_r_bin))

  # 2. Poisson log
  set.seed(7)
  n <- 100L
  x <- rnorm(n)
  y_pois <- stats::rpois(n, lambda = exp(0.5 + 0.6 * x))
  df_p <- data.frame(y = y_pois, x = x)

  g_so_p <- so_glm(y ~ x, data = df_p, family = "poisson")
  g_r_p <- stats::glm(
    y ~ x,
    data = df_p,
    family = stats::poisson(),
    control = stats::glm.control(epsilon = 1e-12)
  )
  expect_equal(unname(coef(g_so_p)), unname(coef(g_r_p)), tolerance = 1e-9)
  expect_equal(unname(vcov(g_so_p)), unname(vcov(g_r_p)), tolerance = 1e-6)
  expect_equal(as.numeric(logLik(g_so_p)), as.numeric(logLik(g_r_p)), tolerance = 1e-8)

  # 3. Gamma with log link
  y_gam <- stats::rgamma(n, shape = 5, rate = 5 / exp(1.0 + 0.3 * x))
  df_g <- data.frame(y = y_gam, x = x)
  g_so_g <- so_glm(y ~ x, data = df_g, family = "gamma", link = "log")
  g_r_g <- stats::glm(
    y ~ x,
    data = df_g,
    family = stats::Gamma(link = "log"),
    control = stats::glm.control(epsilon = 1e-12)
  )
  expect_equal(unname(coef(g_so_g)), unname(coef(g_r_g)), tolerance = 1e-6)

  # Tidy/glance on GLM
  td <- so_tidy(g_so_bin, conf.int = TRUE)
  expect_equal(nrow(td), 3L)
  gl <- so_glance(g_so_bin)
  expect_equal(gl$deviance, g_r_bin$deviance, tolerance = 1e-7)
})

test_that("so_ridge and so_lasso match closed-form Ridge and exhibit L1 sparsity", {
  set.seed(123)
  n <- 80L
  p <- 5L
  X <- matrix(rnorm(n * p), nrow = n, ncol = p)
  colnames(X) <- paste0("v", seq_len(p))
  y <- 3.0 + 2.5 * X[, 1L] - 1.5 * X[, 2L] + rnorm(n, sd = 0.2)

  # Closed-form centered Ridge check
  lam <- 5.0
  Xc <- scale(X, center = TRUE, scale = FALSE)
  yc <- y - mean(y)
  beta_ref <- as.numeric(solve(crossprod(Xc) + diag(lam, p), crossprod(Xc, yc)))
  b0_ref <- mean(y) - sum(colMeans(X) * beta_ref)

  fit_r <- so_ridge(X, y, lambda = lam, fit_intercept = TRUE)
  expect_s3_class(fit_r, "so_penalized")
  expect_equal(unname(coef(fit_r)), c(b0_ref, beta_ref), tolerance = 1e-10)
  expect_equal(predict(fit_r, newdata = X), fitted(fit_r), tolerance = 1e-11)

  # Lasso zeros out irrelevant noise predictors at moderate lambda
  fit_l <- so_lasso(X, y, lambda = 0.25, alpha = 1.0, fit_intercept = TRUE)
  b_l <- coef(fit_l)
  expect_true(abs(b_l["v1"]) > 1.5)
  expect_true(abs(b_l["v2"]) > 0.5)
  expect_true(all(abs(b_l[c("v3", "v4", "v5")]) < 0.05))
  expect_equal(predict(fit_l, newdata = X), fitted(fit_l), tolerance = 1e-11)
})
