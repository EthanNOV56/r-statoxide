test_that("so_pca, so_cca, and so_manova match live CRAN stats oracles to high precision", {
  X <- as.matrix(iris[, 1:4])

  # 1. PCA vs stats::prcomp (unstandardized & standardized)
  for (std in c(FALSE, TRUE)) {
    pca_so <- so_pca(X, n_components = 4L, standardize = std)
    pca_ref <- stats::prcomp(X, center = TRUE, scale. = std)

    expect_s3_class(pca_so, "so_pca")
    expect_equal(pca_so$sdev, pca_ref$sdev, tolerance = 1e-10)
    expect_equal(abs(unname(pca_so$rotation)), abs(unname(pca_ref$rotation)), tolerance = 1e-10)
    expect_equal(abs(unname(predict(pca_so, X[1:5, ]))), abs(unname(stats::predict(pca_ref, X[1:5, ]))), tolerance = 1e-10)
    expect_true(is.data.frame(summary(pca_so)))
    expect_true(is.data.frame(so_tidy(pca_so)))
  }

  # 2. CCA vs stats::cancor
  X_cca <- as.matrix(iris[, 1:2])
  Y_cca <- as.matrix(iris[, 3:4])
  cca_so <- so_cca(X_cca, Y_cca)
  cca_ref <- stats::cancor(X_cca, Y_cca)
  expect_equal(cca_so$cor, cca_ref$cor, tolerance = 1e-10)
  expect_lt(cca_so$wilks_p[1L], 1e-10)
  expect_true(all(cca_so$wilks_p >= 0 & cca_so$wilks_p <= 1))
  expect_true(is.data.frame(so_tidy(cca_so)))

  # 3. One-way MANOVA vs stats::manova across all 4 test statistics
  man_so <- so_manova(X, iris$Species)
  man_ref <- stats::manova(X ~ iris$Species)
  expect_equal(man_so$pillai$value, summary(man_ref, test = "Pillai")$stats[1L, "Pillai"], tolerance = 1e-9)
  expect_equal(man_so$wilks$value, summary(man_ref, test = "Wilks")$stats[1L, "Wilks"], tolerance = 1e-9)
  expect_equal(man_so$hotelling_lawley$value, summary(man_ref, test = "Hotelling-Lawley")$stats[1L, "Hotelling-Lawley"], tolerance = 1e-9)
  expect_equal(man_so$roy$value, summary(man_ref, test = "Roy")$stats[1L, "Roy"], tolerance = 1e-9)
  expect_equal(man_so$wilks$f_stat, summary(man_ref, test = "Wilks")$stats[1L, "approx F"], tolerance = 1e-7)
  expect_equal(nrow(summary(man_so)), 4L)
})

test_that("so_lda and so_qda match live CRAN MASS::lda and MASS::qda", {
  skip_if_not_installed("MASS")

  X <- as.matrix(iris[, 1:4])
  y <- iris$Species

  lda_so <- so_lda(X, y)
  lda_ref <- MASS::lda(X, y)
  expect_equal(lda_so$priors, unname(as.numeric(lda_ref$prior)), tolerance = 1e-12)
  expect_equal(unname(lda_so$means), unname(lda_ref$means), tolerance = 1e-12)
  p_lda_so <- predict(lda_so, X, type = "prob")
  p_lda_ref <- stats::predict(lda_ref, X)$posterior
  expect_equal(unname(p_lda_so), unname(p_lda_ref), tolerance = 1e-8)
  expect_equal(predict(lda_so, X, type = "class"), as.character(stats::predict(lda_ref, X)$class))

  qda_so <- so_qda(X, y)
  qda_ref <- MASS::qda(X, y)
  expect_equal(qda_so$priors, unname(as.numeric(qda_ref$prior)), tolerance = 1e-12)
  p_qda_so <- predict(qda_so, X, type = "prob")
  p_qda_ref <- stats::predict(qda_ref, X)$posterior
  expect_equal(unname(p_qda_so), unname(p_qda_ref), tolerance = 1e-8)
  expect_equal(predict(qda_so, X, type = "class"), as.character(stats::predict(qda_ref, X)$class))
})

test_that("FA, GMM, Hotelling T^2, PLS, FastICA, Ledoit-Wolf, Graphical Lasso, Mardia, Box-M, and SEM work cleanly", {
  set.seed(501)
  # 1. Hotelling's T^2 (1-sample & 2-sample exact verification)
  X1 <- matrix(rnorm(60 * 3, mean = 0.5), nrow = 60L, ncol = 3L)
  X2 <- matrix(rnorm(50 * 3, mean = 0.0), nrow = 50L, ncol = 3L)
  h1 <- so_hotelling_t2(X1, mu0 = c(0, 0, 0))
  d1 <- colMeans(X1)
  t2_ref <- nrow(X1) * as.numeric(t(d1) %*% solve(stats::cov(X1), d1))
  expect_equal(h1$t2_stat, t2_ref, tolerance = 1e-10)
  expect_lt(h1$p_value, 0.01)

  h2 <- so_hotelling_t2(X1, X2)
  expect_gt(h2$t2_stat, 0)
  expect_lt(h2$p_value, 0.05)

  # 2. GMM clustering separates well-spaced Gaussian clusters cleanly
  C1 <- matrix(rnorm(120, mean = -4), nrow = 60L, ncol = 2L)
  C2 <- matrix(rnorm(120, mean = 4), nrow = 60L, ncol = 2L)
  Xg <- rbind(C1, C2)
  gmm <- so_gmm(Xg, n_components = 2L, cov_type = "full", seed = 42L)
  expect_true(gmm$converged)
  expect_equal(length(unique(gmm$cluster[1:60])), 1L)
  expect_equal(length(unique(gmm$cluster[61:120])), 1L)
  expect_false(gmm$cluster[1L] == gmm$cluster[61L])
  expect_equal(dim(predict(gmm, Xg[1:5, ], type = "prob")), c(5L, 2L))

  # 3. Factor Analysis
  f_lat <- rnorm(200)
  X_fa <- cbind(
    0.85 * f_lat + rnorm(200, sd = 0.4),
    0.80 * f_lat + rnorm(200, sd = 0.4),
    0.75 * f_lat + rnorm(200, sd = 0.4),
    0.70 * f_lat + rnorm(200, sd = 0.4)
  )
  colnames(X_fa) <- paste0("x", 1:4)
  fa <- so_fa(X_fa, n_factors = 1L, method = "ml", rotation = "none")
  expect_true(fa$converged)
  expect_true(all(abs(fa$loadings[, 1L]) > 0.5))
  expect_equal(dim(predict(fa, X_fa[1:5, ])), c(5L, 1L))

  # 4. PLS regression
  y_pls <- 2.0 * f_lat + rnorm(200, sd = 0.2)
  pls <- so_pls(X_fa, y_pls, n_components = 2L)
  expect_gt(cor(as.numeric(predict(pls, X_fa)), y_pls), 0.9)

  # 5. FastICA, Ledoit-Wolf, Graphical Lasso, Mardia, Box-M
  ica <- so_fast_ica(as.matrix(iris[, 1:4]), n_components = 2L, seed = 42L)
  expect_equal(dim(ica$sources), c(150L, 2L))

  lw <- so_ledoit_wolf(as.matrix(iris[, 1:4]))
  expect_true(lw$shrinkage >= 0 && lw$shrinkage <= 1)

  gl <- so_graphical_lasso(stats::cov(iris[, 1:4]), alpha = 0.05)
  expect_true(gl$converged)
  expect_equal(dim(gl$precision), c(4L, 4L))

  md <- so_mardia_test(X1)
  expect_true(is.finite(md$skewness_p_value) && is.finite(md$kurtosis_p_value))

  bm <- so_box_m(list(X1, X2))
  expect_true(is.finite(bm$m_stat) && bm$p_value >= 0 && bm$p_value <= 1)

  # 6. lavaan-style SEM on 1-factor CFA
  sem <- so_sem("F =~ x1 + x2 + x3 + x4", X_fa)
  expect_s3_class(sem, "so_sem")
  expect_true(sem$converged)
  expect_gt(sem$cfi, 0.95)
  expect_output(print(sem), "SEM")
})
