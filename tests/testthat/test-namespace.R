test_that("dual-layer `so` namespace is locked and mirrors all 14 StatOxide domains", {
  expect_true(is.environment(so))
  expect_true(environmentIsLocked(so))
  expect_error(so$injected <- 123)

  expect_equal(so$version(), "0.4.0")
  expect_equal(so_version(), "0.4.0")

  info <- so$info()
  expect_equal(info$version, "0.4.0")
  expect_equal(info$wave, "Wave 1")
  expect_equal(info$binding, "savvy")
  expect_true(all(c("so-core", "so-reg", "so-panel", "so-tsa") %in% info$crates))

  # Wave 1 active submodules
  wave1_mods <- c("special", "dist", "linalg", "formula", "stats", "reg", "panel", "tsa")
  for (m in wave1_mods) {
    expect_true(exists(m, envir = so, inherits = FALSE), info = m)
    expect_true(environmentIsLocked(so[[m]]), info = m)
  }

  # Waves 2-5 planned discovery placeholders report honest status
  planned_mods <- c("optim", "learners", "causal", "survival", "multivar", "bayes")
  for (m in planned_mods) {
    expect_true(exists(m, envir = so, inherits = FALSE), info = m)
    expect_false(so[[m]]$available(), info = m)
    expect_match(so[[m]]$status, "planned")
  }

  # Layer 1 and Layer 2 parity check
  f1 <- so_ols(mpg ~ wt + hp, data = mtcars)
  f2 <- so$reg$ols(mpg ~ wt + hp, data = mtcars)
  expect_equal(coef(f1), coef(f2), tolerance = 1e-14)
})
