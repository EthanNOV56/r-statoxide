test_that("so-optim 1D Brent root/min, Nelder-Mead, and L-BFGS-B match R stats & exact optima", {
  # 1. Brent root: cos(x) - x = 0 on [0, 1]
  f_root <- function(x) cos(x) - x
  res_r <- so_brent_root(f_root, 0, 1, tol = 1e-12)
  ref_r <- stats::uniroot(f_root, c(0, 1), tol = 1e-13)
  expect_equal(res_r$root, ref_r$root, tolerance = 1e-11)
  expect_lt(abs(res_r$f_root), 1e-11)

  # 2. Brent min: (x - 2.7)^2 + 1.5 on [0, 5] (1D smooth min theoretical limit ~ sqrt(eps) ~ 1e-8)
  f_min <- function(x) (x - 2.7)^2 + 1.5
  res_m <- so_brent_min(f_min, 0, 5, tol = 1e-12)
  ref_m <- stats::optimize(f_min, c(0, 5), tol = 1e-13)
  expect_equal(res_m$minimum, 2.7, tolerance = 1e-7)
  expect_equal(res_m$objective, ref_m$objective, tolerance = 1e-11)

  # 3. L-BFGS-B with analytical gradient AND automatic finite differences on Rosenbrock
  rosen <- function(x) (1 - x[1L])^2 + 100 * (x[2L] - x[1L]^2)^2
  rosen_gr <- function(x) c(-2 * (1 - x[1L]) - 400 * x[1L] * (x[2L] - x[1L]^2), 200 * (x[2L] - x[1L]^2))

  lbfgs_exact <- so_lbfgs_b(c(-1.2, 1.0), rosen, gr = rosen_gr)
  expect_true(lbfgs_exact$converged)
  expect_equal(lbfgs_exact$par, c(1.0, 1.0), tolerance = 1e-6)

  lbfgs_fd <- so_lbfgs_b(c(-1.2, 1.0), rosen)
  expect_true(lbfgs_fd$converged)
  expect_equal(lbfgs_fd$par, c(1.0, 1.0), tolerance = 1e-4)

  # Box-constrained L-BFGS-B active bounds
  quad_fn <- function(x) (x[1L] - 3)^2 + (x[2L] + 2)^2
  quad_gr <- function(x) c(2 * (x[1L] - 3), 2 * (x[2L] + 2))
  box_res <- so_lbfgs_b(c(0.5, 0.5), quad_fn, gr = quad_gr, lower = c(0, -1), upper = c(1, 5))
  expect_true(box_res$converged)
  expect_equal(box_res$par, c(1.0, -1.0), tolerance = 1e-7)

  # 4. Nelder-Mead on Rosenbrock
  nm <- so_nelder_mead(c(-1.2, 1.0), rosen)
  expect_true(nm$converged)
  expect_equal(nm$par, c(1.0, 1.0), tolerance = 1e-5)
})

test_that("so-optim QP, LP, NNLS, ElasticNet CD, Quantile LP, and simplex projection satisfy KKT", {
  # 1. Convex QP: min 0.5 * (x1^2 + x2^2) - 2*x1 - 4*x2 s.t. x1 + x2 = 1, x >= 0
  # Strictly complementary boundary optimum at x = (0, 1), z1 = 1 > 0
  H <- diag(2)
  cc <- c(-2.0, -4.0)
  A <- matrix(c(1.0, 1.0), nrow = 1L)
  b <- 1.0
  G <- -diag(2)
  h <- c(0.0, 0.0)
  qp <- so_solve_qp(H, cc, A = A, b = b, G = G, h = h)
  expect_true(qp$converged)
  expect_equal(qp$x, c(0.0, 1.0), tolerance = 1e-8)
  expect_lt(qp$primal_residual, 1e-8)
  expect_lt(qp$dual_residual, 1e-8)

  # Interior QP optimum at x = (0.25, 0.75)
  qp_int <- so_solve_qp(H, c(-1.0, -1.5), A = A, b = b, G = G, h = h)
  expect_true(qp_int$converged)
  expect_equal(qp_int$x, c(0.25, 0.75), tolerance = 1e-8)

  # 2. Standard-form LP: min -2*x1 - 3*x2 s.t. x1 + x2 + s1 = 4, 2*x1 + x2 + s2 = 5, x >= 0
  # Optimum: x1 = 0, x2 = 4, s1 = 0, s2 = 1, obj = -12
  c_lp <- c(-2.0, -3.0, 0.0, 0.0)
  A_lp <- matrix(c(1, 2, 1, 1, 1, 0, 0, 1), nrow = 2L)
  b_lp <- c(4.0, 5.0)
  lp <- so_solve_lp(c_lp, A_lp, b_lp)
  expect_true(lp$converged)
  expect_equal(lp$x[1:2], c(0.0, 4.0), tolerance = 1e-7)
  expect_equal(lp$objective, -12.0, tolerance = 1e-7)

  # 3. NNLS: exact KKT verification
  set.seed(11)
  X <- matrix(rnorm(60), nrow = 20L, ncol = 3L)
  beta_true <- c(2.0, 0.0, 1.5)
  y <- as.numeric(X %*% beta_true) - 0.5 * X[, 2L]
  nn <- so_nnls(X, y)
  expect_true(nn$converged)
  expect_true(all(nn$coef >= -1e-12))
  expect_lt(nn$max_kkt_violation, 1e-8)
  grad_nnls <- as.numeric(crossprod(X, X %*% nn$coef - y))
  expect_true(all(grad_nnls >= -1e-6))
  expect_lt(abs(sum(nn$coef * grad_nnls)), 1e-6)

  # 4. ElasticNet CD (lambda = 0 recovers OLS)
  en0 <- so_elastic_net_cd(X, as.numeric(1.5 + X %*% c(2, -1, 0.5)), lambda = 0.0)
  expect_true(en0$converged)
  expect_equal(en0$intercept, 1.5, tolerance = 1e-7)
  expect_equal(en0$coef, c(2, -1, 0.5), tolerance = 1e-7)

  # 5. Simplex projection
  proj <- so_project_simplex(c(0.5, -0.3, 1.2), radius = 1.0)
  expect_true(all(proj >= 0))
  expect_equal(sum(proj), 1.0, tolerance = 1e-12)

  # 6. Quantile LP at tau = 0.5 (noiseless linear)
  Xq <- cbind(1, 0:4)
  yq <- c(1, 3, 5, 7, 9)
  qlp <- so_solve_quantile_lp(Xq, yq, tau = 0.5)
  expect_true(qlp$converged)
  expect_equal(qlp$coef, c(1.0, 2.0), tolerance = 1e-6)
})

test_that("so-learners trees, forests, GBDT, and GRF causal forest train accurately and reproducibly", {
  set.seed(42)
  n <- 200L
  X <- matrix(rnorm(n * 4L), nrow = n, ncol = 4L)
  y_reg <- 2.0 * X[, 1L] - 1.5 * X[, 2L] + 0.5 * X[, 1L]^2 + rnorm(n, sd = 0.2)
  y_clf <- as.integer(1.5 * X[, 1L] - 1.2 * X[, 2L] + rnorm(n, sd = 0.4) > 0)

  X_test <- matrix(rnorm(40L * 4L), nrow = 40L, ncol = 4L)
  y_test <- 2.0 * X_test[, 1L] - 1.5 * X_test[, 2L] + 0.5 * X_test[, 1L]^2

  # Decision tree reg & clf
  dt_r <- so_decision_tree_reg(X, y_reg, max_depth = 6L, seed = 7L)
  expect_s3_class(dt_r, "so_learner")
  expect_output(print(dt_r), "decision_tree_reg")
  expect_gt(cor(predict(dt_r, X_test), y_test), 0.75)

  dt_c <- so_decision_tree_clf(X, y_clf, max_depth = 5L, seed = 7L)
  p_dtc <- predict(dt_c, X_test, type = "prob")
  expect_true(all(p_dtc >= 0 & p_dtc <= 1))
  expect_true(all(predict(dt_c, X_test, type = "class") %in% c(0L, 1L)))

  # Random forest reg & clf + deterministic seed reproducibility
  rf1 <- so_random_forest_reg(X, y_reg, n_trees = 40L, seed = 99L)
  rf2 <- so_random_forest_reg(X, y_reg, n_trees = 40L, seed = 99L)
  expect_identical(predict(rf1, X_test), predict(rf2, X_test))
  expect_gt(cor(predict(rf1, X_test), y_test), 0.85)
  expect_s3_class(summary(rf1), "so_summary")

  rfc <- so_random_forest_clf(X, y_clf, n_trees = 40L, seed = 99L)
  acc_rfc <- mean(predict(rfc, X, type = "class") == y_clf)
  expect_gt(acc_rfc, 0.85)

  # Hist GBDT reg & clf + deterministic seed reproducibility
  gb1 <- so_hist_gbdt_reg(X, y_reg, n_estimators = 60L, learning_rate = 0.1, seed = 123L)
  gb2 <- so_hist_gbdt_reg(X, y_reg, n_estimators = 60L, learning_rate = 0.1, seed = 123L)
  expect_identical(predict(gb1, X_test), predict(gb2, X_test))
  expect_gt(cor(predict(gb1, X_test), y_test), 0.90)

  gbc <- so_hist_gbdt_clf(X, y_clf, n_estimators = 50L, learning_rate = 0.1, seed = 123L)
  p_gbc <- predict(gbc, X_test, type = "prob")
  expect_true(all(p_gbc > 0 & p_gbc < 1))
  expect_length(predict(gbc, X_test, type = "raw"), nrow(X_test))

  # GRF Honest Causal Forest: heterogeneous treatment effect tau(x) = 1.0 + 2.0 * (x1 > 0)
  set.seed(2026)
  n_cf <- 300L
  X_cf <- matrix(rnorm(n_cf * 3L), nrow = n_cf, ncol = 3L)
  W_cf <- rbinom(n_cf, 1L, 0.5)
  tau_true <- 1.0 + 2.0 * as.numeric(X_cf[, 1L] > 0)
  Y_cf <- 0.5 * X_cf[, 2L] + tau_true * W_cf + rnorm(n_cf, sd = 0.25)

  cf <- so_causal_forest(X_cf, Y_cf, W_cf, n_trees = 60L, honesty = TRUE, seed = 42L)
  expect_s3_class(cf, "so_causal_forest")
  expect_output(print(cf), "causal_forest")
  pred_se <- predict(cf, X_cf[1:10, , drop = FALSE], se.fit = TRUE, level = 0.95)
  expect_true(is.data.frame(pred_se))
  expect_true(all(c("estimate", "std_error", "conf_low", "conf_high") %in% names(pred_se)))
  expect_true(all(pred_se$std_error >= 0))
  # Check sign/magnitude of heterogeneous treatment effect across x1 > 0 vs x1 <= 0
  tau_hat <- predict(cf, X_cf)
  expect_gt(mean(tau_hat[X_cf[, 1L] > 0]), mean(tau_hat[X_cf[, 1L] <= 0]) + 0.8)
})
