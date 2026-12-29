#!/usr/bin/env Rscript
# Same-Process Pure R-vs-R Fair Benchmark Suite for `r-statoxide`
#
# Base R (`Sys.time()`) + `jsonlite` ONLY (zero `bench`/`microbenchmark` deps).
# Runs every flagship estimator currently exposed in `r-statoxide` head-to-head
# in the exact same R process against installed mature R rivals on identical
# inputs and symmetrically pinned thread budgets (`RAYON_NUM_THREADS`,
# `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`,
# `VECLIB_MAXIMUM_THREADS`, `BLIS_NUM_THREADS`), reporting BOTH Speedup AND
# Max Abs Err.
#
# Usage:
#   Rscript benches/bench_r_rivals.R --threads 1
#   Rscript benches/bench_r_rivals.R --threads 4 --out results.json --markdown results.md
#   Rscript benches/bench_r_rivals.R --threads 1 --quick

options(digits.secs = 6)

THREAD_ENV_VARS <- c(
  "RAYON_NUM_THREADS",
  "OMP_NUM_THREADS",
  "OPENBLAS_NUM_THREADS",
  "MKL_NUM_THREADS",
  "VECLIB_MAXIMUM_THREADS",
  "BLIS_NUM_THREADS"
)

print_usage <- function() {
  cat(
    "bench_r_rivals.R - Same-Process Pure R-vs-R Fair Benchmark Suite for r-statoxide\n\n",
    "USAGE:\n",
    "  Rscript benches/bench_r_rivals.R [--threads <N>] [--quick]\n",
    "                                   [--out <path.json>] [--markdown <path.md>]\n\n",
    "OPTIONS:\n",
    "  --threads <N>     Symmetric thread budget for Rayon, OpenMP, and OpenBLAS (default: 1)\n",
    "  --quick           Reduced workload sizes and repeats for fast smoke runs\n",
    "  --out <json>      Write structured JSON report to <json>\n",
    "  --markdown <md>   Write OSS-clean Markdown report to <md>\n",
    "  -h, --help        Show this help text\n",
    sep = ""
  )
}

parse_cli <- function(args) {
  cfg <- list(
    threads = 1L,
    quick = FALSE,
    out = NULL,
    markdown = NULL,
    pinned_env = FALSE,
    help = FALSE
  )
  i <- 1L
  n <- length(args)
  while (i <= n) {
    a <- args[i]
    if (a %in% c("-h", "--help")) {
      cfg$help <- TRUE
      i <- i + 1L
    } else if (a == "--quick") {
      cfg$quick <- TRUE
      i <- i + 1L
    } else if (a == "--_pinned-env") {
      cfg$pinned_env <- TRUE
      i <- i + 1L
    } else if (a == "--threads") {
      if (i == n) stop("Missing value for --threads", call. = FALSE)
      val <- suppressWarnings(as.integer(args[i + 1L]))
      if (is.na(val) || val < 1L) stop("--threads must be a positive integer", call. = FALSE)
      cfg$threads <- val
      i <- i + 2L
    } else if (startsWith(a, "--threads=")) {
      val <- suppressWarnings(as.integer(sub("^--threads=", "", a)))
      if (is.na(val) || val < 1L) stop("--threads must be a positive integer", call. = FALSE)
      cfg$threads <- val
      i <- i + 1L
    } else if (a == "--out") {
      if (i == n) stop("Missing value for --out", call. = FALSE)
      cfg$out <- args[i + 1L]
      i <- i + 2L
    } else if (startsWith(a, "--out=")) {
      cfg$out <- sub("^--out=", "", a)
      i <- i + 1L
    } else if (a == "--markdown") {
      if (i == n) stop("Missing value for --markdown", call. = FALSE)
      cfg$markdown <- args[i + 1L]
      i <- i + 2L
    } else if (startsWith(a, "--markdown=")) {
      cfg$markdown <- sub("^--markdown=", "", a)
      i <- i + 1L
    } else {
      stop(sprintf("Unknown argument: %s", a), call. = FALSE)
    }
  }
  cfg
}

get_script_path <- function() {
  full_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", full_args, value = TRUE)
  if (length(file_arg) > 0L) {
    return(sub("^--file=", "", file_arg[1L]))
  }
  NULL
}

raw_args <- commandArgs(trailingOnly = TRUE)
cfg <- parse_cli(raw_args)
if (cfg$help) {
  print_usage()
  quit(save = "no", status = 0L)
}

# Re-exec Rscript with pinned thread env vars BEFORE OpenBLAS/OpenMP/Rayon initialize,
# guaranteeing genuine symmetric thread caps even when invoked without shell env prefixes.
target_t <- as.character(cfg$threads)
current_core_env <- Sys.getenv(c("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"), unset = "")
if (!cfg$pinned_env && !all(current_core_env == target_t)) {
  script_path <- get_script_path()
  if (!is.null(script_path) && file.exists(script_path)) {
    env_pairs <- paste0(THREAD_ENV_VARS, "=", target_t)
    rscript_bin <- file.path(R.home("bin"), "Rscript")
    status <- system2(
      rscript_bin,
      args = c(script_path, raw_args, "--_pinned-env"),
      env = env_pairs
    )
    quit(save = "no", status = as.integer(status))
  }
}

# Also set in-process env vars before loading native extensions.
do.call(Sys.setenv, as.list(stats::setNames(rep(target_t, length(THREAD_ENV_VARS)), THREAD_ENV_VARS)))

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("`jsonlite` is required by bench_r_rivals.R.", call. = FALSE)
}
if (!requireNamespace("statoxide", quietly = TRUE)) {
  stop("`statoxide` must be installed before running bench_r_rivals.R.", call. = FALSE)
}

suppressPackageStartupMessages(library(statoxide))

# ---------------------------------------------------------------------------
# OSS-Clean Hardware, Git, R, BLAS, and Package Metadata Collection
# ---------------------------------------------------------------------------

sanitize_oss_string <- function(x) {
  if (is.null(x) || length(x) == 0L || is.na(x)) return("unknown")
  s <- as.character(x)[1L]
  if (grepl("/(home|Users)/", s, ignore.case = TRUE) || grepl("^[A-Za-z]:[/\\\\]Users[/\\\\]", s)) {
    return(basename(s))
  }
  s
}

read_cpu_info <- function() {
  model <- "unknown"
  logical_cpus <- NA_integer_
  if (file.exists("/proc/cpuinfo")) {
    lines <- tryCatch(readLines("/proc/cpuinfo", warn = FALSE), error = function(e) character(0))
    if (length(lines) > 0L) {
      logical_cpus <- sum(grepl("^processor\\s*:", lines))
      for (key in c("model name", "Hardware", "Processor")) {
        hits <- grep(paste0("^", key, "\\s*:"), lines, ignore.case = TRUE, value = TRUE)
        if (length(hits) > 0L) {
          val <- trimws(sub("^[^:]+:", "", hits[1L]))
          if (nzchar(val)) {
            model <- val
            break
          }
        }
      }
    }
  } else if (identical(.Platform$OS.type, "windows")) {
    out <- tryCatch(
      system2(
        "powershell.exe",
        args = c(
          "-NoProfile", "-NonInteractive", "-Command",
          "(Get-CimInstance Win32_Processor | Select-Object -First 1 -ExpandProperty Name)"
        ),
        stdout = TRUE,
        stderr = FALSE
      ),
      error = function(e) character(0)
    )
    if (length(out) > 0L && nzchar(trimws(out[1L]))) {
      model <- trimws(out[1L])
    }
  }
  if (is.na(logical_cpus) || logical_cpus < 1L) {
    logical_cpus <- tryCatch(parallel::detectCores(logical = TRUE), error = function(e) NA_integer_)
  }
  list(cpu_model = model, logical_cpus = as.integer(logical_cpus))
}

read_ram_gib <- function() {
  if (file.exists("/proc/meminfo")) {
    lines <- tryCatch(readLines("/proc/meminfo", warn = FALSE), error = function(e) character(0))
    hits <- grep("^MemTotal:", lines, value = TRUE)
    if (length(hits) > 0L) {
      kb <- suppressWarnings(as.numeric(sub("^MemTotal:\\s*([0-9]+).*", "\\1", hits[1L])))
      if (is.finite(kb) && kb > 0) {
        return(round(kb / (1024 * 1024), 1))
      }
    }
  } else if (identical(.Platform$OS.type, "windows")) {
    out <- tryCatch(
      system2(
        "powershell.exe",
        args = c(
          "-NoProfile", "-NonInteractive", "-Command",
          "[math]::Round((Get-CimInstance Win32_ComputerSystem).TotalPhysicalMemory / 1GB, 1)"
        ),
        stdout = TRUE,
        stderr = FALSE
      ),
      error = function(e) character(0)
    )
    if (length(out) > 0L) {
      val <- suppressWarnings(as.numeric(trimws(out[1L])))
      if (is.finite(val) && val > 0) return(val)
    }
  }
  NA_real_
}

read_git_meta <- function(repo_dir) {
  run_git <- function(git_args) {
    tryCatch(
      {
        out <- system2("git", args = c("-C", repo_dir, git_args), stdout = TRUE, stderr = FALSE)
        status <- attr(out, "status")
        if (!is.null(status) && status != 0L) return(NULL)
        out
      },
      error = function(e) NULL
    )
  }
  sha <- run_git(c("rev-parse", "--short", "HEAD"))
  if (is.null(sha) || length(sha) == 0L || !nzchar(trimws(sha[1L]))) {
    return(list(sha = "unknown", dirty = NA))
  }
  st <- run_git(c("status", "--porcelain"))
  dirty <- !is.null(st) && length(st) > 0L
  list(sha = trimws(sha[1L]), dirty = dirty)
}

pkg_ver_or_na <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) return(NULL)
  as.character(utils::packageVersion(pkg))
}

collect_metadata <- function(cfg) {
  script_path <- get_script_path()
  repo_dir <- if (!is.null(script_path)) {
    normalizePath(file.path(dirname(script_path), ".."), mustWork = FALSE)
  } else {
    "."
  }

  cpu <- read_cpu_info()
  ram_gib <- read_ram_gib()
  git <- read_git_meta(repo_dir)
  si <- utils::sessionInfo()
  ext <- extSoftVersion()
  so_inf <- so$info()

  rival_pkgs <- c("stats", "MASS", "survival", "sandwich", "rpart", "nlme", "mgcv", "lmtest", "jsonlite")
  rival_versions <- stats::setNames(
    lapply(rival_pkgs, function(p) {
      v <- pkg_ver_or_na(p)
      if (is.null(v)) "not installed" else v
    }),
    rival_pkgs
  )

  list(
    suite = "r-statoxide same-process R-vs-R fair benchmark",
    timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    mode = if (cfg$quick) "quick" else "full",
    threads = cfg$threads,
    thread_env = as.list(Sys.getenv(THREAD_ENV_VARS, unset = "")),
    hardware = list(
      cpu_model = cpu$cpu_model,
      logical_cpus = cpu$logical_cpus,
      ram_gib = ram_gib,
      os = R.version$os,
      arch = R.version$arch,
      platform = R.version$platform
    ),
    git = list(
      sha = git$sha,
      dirty = git$dirty,
      label = if (identical(git$dirty, TRUE)) paste0(git$sha, "-dirty") else git$sha
    ),
    r_runtime = list(
      version = R.version.string,
      blas = sanitize_oss_string(si$BLAS),
      lapack = sanitize_oss_string(si$LAPACK),
      ext_blas = sanitize_oss_string(ext[["BLAS"]]),
      pcre = sanitize_oss_string(ext[["PCRE"]]),
      zlib = sanitize_oss_string(ext[["zlib"]])
    ),
    statoxide_r = list(
      package_version = as.character(utils::packageVersion("statoxide")),
      core_version = so$version(),
      build_mode = so_inf$build_mode,
      binding = so_inf$binding,
      linked_crates_note = sprintf(
        "r-statoxide %s currently links published crates.io so-* %s",
        as.character(utils::packageVersion("statoxide")),
        so$version()
      )
    ),
    installed_rivals = rival_versions,
    unbound_in_0_7_0_note = paste(
      "Estimators not yet bound in r-statoxide 0.7.0 (tracked in tools/parity_ratchet.json):",
      "kmeans, wilcox.test, kendall tau, MASS::rlm, nlme::lme."
    )
  )
}

# ---------------------------------------------------------------------------
# Timing & Comparison Utilities (Base R `Sys.time()` ONLY)
# ---------------------------------------------------------------------------

measure_ms <- function(fn, warmup = 1L, repeats = 5L) {
  last <- NULL
  if (warmup > 0L) {
    for (i in seq_len(warmup)) {
      last <- fn()
    }
  }
  gc(FALSE)
  samples <- numeric(repeats)
  for (i in seq_len(repeats)) {
    t0 <- Sys.time()
    last <- fn()
    samples[i] <- as.numeric(difftime(Sys.time(), t0, units = "secs")) * 1000.0
  }
  list(
    median_ms = stats::median(samples),
    iqr_ms = stats::IQR(samples),
    min_ms = min(samples),
    max_ms = max(samples),
    repeats = repeats,
    result = last
  )
}

max_abs_diff <- function(a, b) {
  av <- as.numeric(a)
  bv <- as.numeric(b)
  if (length(av) != length(bv)) {
    stop(sprintf("Length mismatch in error check: %d vs %d", length(av), length(bv)), call. = FALSE)
  }
  if (any(!is.finite(av)) || any(!is.finite(bv))) {
    stop("Non-finite values encountered in error check", call. = FALSE)
  }
  max(abs(av - bv))
}

make_row <- function(domain, workload, rival_name, so_timing, rival_timing, err, note = "") {
  speedup <- rival_timing$median_ms / so_timing$median_ms
  list(
    domain = domain,
    workload = workload,
    rival = rival_name,
    statoxide_ms = so_timing$median_ms,
    statoxide_iqr_ms = so_timing$iqr_ms,
    rival_ms = rival_timing$median_ms,
    rival_iqr_ms = rival_timing$iqr_ms,
    speedup = speedup,
    max_abs_err = as.numeric(err),
    status = "ok",
    note = note
  )
}

make_skip_row <- function(domain, workload, rival_name, reason) {
  list(
    domain = domain,
    workload = workload,
    rival = rival_name,
    statoxide_ms = NA_real_,
    statoxide_iqr_ms = NA_real_,
    rival_ms = NA_real_,
    rival_iqr_ms = NA_real_,
    speedup = NA_real_,
    max_abs_err = NA_real_,
    status = "skipped",
    note = reason
  )
}

run_case <- function(domain, workload, rival_name, so_fn, rival_fn, err_fn,
                     warmup, repeats, note = "") {
  so_t <- measure_ms(so_fn, warmup = warmup, repeats = repeats)
  rv_t <- measure_ms(rival_fn, warmup = warmup, repeats = repeats)
  err <- err_fn(so_t$result, rv_t$result)
  make_row(domain, workload, rival_name, so_t, rv_t, err, note = note)
}

# ---------------------------------------------------------------------------
# Benchmark Workloads (Every Bound Flagship Estimator in r-statoxide 0.7.0)
# ---------------------------------------------------------------------------

fmt_n <- function(n) {
  if (n >= 1000L && (n %% 1000L == 0L)) {
    return(sprintf("%dk", n %/% 1000L))
  }
  as.character(n)
}

run_all_benchmarks <- function(quick = FALSE) {
  warmup <- 1L
  reps <- if (quick) 3L else 7L
  slow_reps <- if (quick) 3L else 5L
  rows <- list()
  add_row <- function(r) {
    rows[[length(rows) + 1L]] <<- r
  }

  has_mass <- requireNamespace("MASS", quietly = TRUE)
  has_survival <- requireNamespace("survival", quietly = TRUE)
  has_sandwich <- requireNamespace("sandwich", quietly = TRUE)
  has_rpart <- requireNamespace("rpart", quietly = TRUE)

  # --- 1. Special & Distributions ---
  set.seed(101L)
  n_dist <- if (quick) 50000L else 250000L
  x_t <- stats::rnorm(n_dist)
  p_u <- stats::runif(n_dist, 1e-6, 1 - 1e-6)

  add_row(run_case(
    "dist", sprintf("Student-t CDF (n=%dk, df=10)", n_dist %/% 1000L), "stats::pt",
    function() so$dist$t_cdf(x_t, df = 10),
    function() stats::pt(x_t, df = 10),
    function(a, b) max_abs_diff(a, b),
    warmup = warmup, repeats = reps
  ))
  add_row(run_case(
    "dist", sprintf("Normal PPF (n=%dk)", n_dist %/% 1000L), "stats::qnorm",
    function() so$dist$norm_ppf(p_u),
    function() stats::qnorm(p_u),
    function(a, b) max_abs_diff(a, b),
    warmup = warmup, repeats = reps
  ))

  # --- 2. Linear Algebra ---
  set.seed(102L)
  n_svd <- if (quick) 250L else 600L
  p_svd <- if (quick) 40L else 80L
  X_svd <- matrix(stats::rnorm(n_svd * p_svd), nrow = n_svd, ncol = p_svd)

  add_row(run_case(
    "linalg", sprintf("Thin SVD (%dx%d)", n_svd, p_svd), "base::svd",
    function() so$linalg$svd(X_svd),
    function() base::svd(X_svd),
    function(a, b) max_abs_diff(a$d, b$d),
    warmup = warmup, repeats = slow_reps,
    note = "singular values"
  ))

  p_chol <- if (quick) 200L else 600L
  M_chol <- matrix(stats::rnorm(p_chol * p_chol), nrow = p_chol, ncol = p_chol)
  A_spd <- crossprod(M_chol) + diag(p_chol)
  b_chol <- stats::rnorm(p_chol)

  add_row(run_case(
    "linalg", sprintf("Cholesky Solve (%dx%d)", p_chol, p_chol), "base::chol+backsolve",
    function() so$linalg$cholesky_solve(A_spd, b_chol),
    function() {
      R <- base::chol(A_spd)
      backsolve(R, backsolve(R, b_chol, transpose = TRUE))
    },
    function(a, b) max_abs_diff(a, b),
    warmup = warmup, repeats = reps
  ))

  # --- 3. Stats ---
  set.seed(103L)
  n_st <- if (quick) 25000L else 200000L
  sx1 <- stats::rnorm(n_st, mean = 0.0, sd = 1.0)
  sx2 <- stats::rnorm(n_st, mean = 0.05, sd = 1.2)
  sy_corr <- 0.6 * sx1 + stats::rnorm(n_st)

  add_row(run_case(
    "stats", sprintf("Welch 2-Sample t-Test (n=%dk)", n_st %/% 1000L), "stats::t.test",
    function() so$stats$t_test_two_sample(sx1, sx2),
    function() stats::t.test(sx1, sx2),
    function(a, b) max_abs_diff(c(a$statistic, a$p.value), c(unname(b$statistic), b$p.value)),
    warmup = warmup, repeats = reps
  ))

  n_ks <- if (quick) 10000L else 50000L
  ks1 <- sx1[seq_len(n_ks)]
  ks2 <- sx2[seq_len(n_ks)]
  add_row(run_case(
    "stats", sprintf("2-Sample KS Test (n=%dk)", n_ks %/% 1000L), "stats::ks.test",
    function() so$stats$ks_test_two_sample(ks1, ks2),
    function() suppressWarnings(stats::ks.test(ks1, ks2)),
    function(a, b) max_abs_diff(c(a$statistic, a$p.value), c(unname(b$statistic), b$p.value)),
    warmup = warmup, repeats = reps
  ))

  add_row(run_case(
    "stats", sprintf("Pearson Corr Test (n=%dk)", n_st %/% 1000L), "stats::cor.test(pearson)",
    function() so$stats$pearson_corr(sx1, sy_corr),
    function() stats::cor.test(sx1, sy_corr, method = "pearson"),
    function(a, b) max_abs_diff(c(a$estimate, a$p.value), c(unname(b$estimate), b$p.value)),
    warmup = warmup, repeats = reps
  ))

  n_sp <- if (quick) 10000L else 50000L
  sp_x <- sx1[seq_len(n_sp)]
  sp_y <- sy_corr[seq_len(n_sp)]
  add_row(run_case(
    "stats", sprintf("Spearman Corr (n=%dk)", n_sp %/% 1000L), "stats::cor.test(spearman)",
    function() so$stats$spearman_corr(sp_x, sp_y),
    function() suppressWarnings(stats::cor.test(sp_x, sp_y, method = "spearman", exact = FALSE)),
    function(a, b) max_abs_diff(a$estimate, unname(b$estimate)),
    warmup = warmup, repeats = reps,
    note = "rho exact; Student-t vs AS89 p-val"
  ))

  n_sw <- if (quick) 1500L else 4500L
  sw_x <- sx1[seq_len(n_sw)]
  add_row(run_case(
    "stats", sprintf("Shapiro-Wilk Test (n=%d)", n_sw), "stats::shapiro.test",
    function() so$stats$shapiro_wilk(sw_x),
    function() stats::shapiro.test(sw_x),
    function(a, b) max_abs_diff(c(a$statistic, a$p.value), c(unname(b$statistic), b$p.value)),
    warmup = warmup, repeats = reps
  ))

  # --- 4. Regression (OLS, HC3, Cluster, GLM Logit & Poisson) ---
  set.seed(104L)
  n_ols <- if (quick) 10000L else 50000L
  p_ols <- if (quick) 10L else 20L
  X_ols_raw <- matrix(stats::rnorm(n_ols * p_ols), nrow = n_ols, ncol = p_ols)
  colnames(X_ols_raw) <- paste0("x", seq_len(p_ols))
  beta_true <- seq(-0.5, 0.5, length.out = p_ols)
  y_ols <- 1.2 + as.numeric(X_ols_raw %*% beta_true) + stats::rnorm(n_ols, sd = 0.8)
  df_ols <- as.data.frame(X_ols_raw)
  df_ols$y <- y_ols
  f_ols <- stats::as.formula(paste("y ~", paste(colnames(X_ols_raw), collapse = " + ")))
  X_ols_int <- cbind("(Intercept)" = 1.0, X_ols_raw)

  add_row(run_case(
    "reg", sprintf("OLS Formula (n=%dk, p=%d)", n_ols %/% 1000L, p_ols), "stats::lm",
    function() so$reg$ols(f_ols, df_ols),
    function() stats::lm(f_ols, data = df_ols),
    function(a, b) max_abs_diff(coef(a), coef(b)),
    warmup = warmup, repeats = reps
  ))

  add_row(run_case(
    "reg", sprintf("OLS Matrix (n=%dk, p=%d)", n_ols %/% 1000L, p_ols), "stats::lm.fit",
    function() so$reg$ols_fit(X_ols_int, y_ols),
    function() stats::lm.fit(X_ols_int, y_ols),
    function(a, b) max_abs_diff(coef(a), b$coefficients),
    warmup = warmup, repeats = reps
  ))

  n_hc <- if (quick) 5000L else 25000L
  p_hc <- if (quick) 8L else 15L
  X_hc <- X_ols_raw[seq_len(n_hc), seq_len(p_hc), drop = FALSE]
  df_hc <- as.data.frame(X_hc)
  df_hc$y <- y_ols[seq_len(n_hc)]
  f_hc <- stats::as.formula(paste("y ~", paste(colnames(X_hc), collapse = " + ")))
  n_clust <- if (quick) 50L else 200L
  clust_g <- as.integer(((seq_len(n_hc) - 1L) %% n_clust) + 1L)

  if (has_sandwich) {
    add_row(run_case(
      "reg", sprintf("OLS + HC3 vcov (n=%dk, p=%d)", n_hc %/% 1000L, p_hc), "lm+sandwich::vcovHC(HC3)",
      function() {
        fit <- so$reg$ols(f_hc, df_hc, vcov = "HC3")
        vcov(fit)
      },
      function() {
        fit <- stats::lm(f_hc, data = df_hc)
        sandwich::vcovHC(fit, type = "HC3")
      },
      function(a, b) max_abs_diff(a, b),
      warmup = warmup, repeats = slow_reps
    ))

    add_row(run_case(
      "reg", sprintf("OLS + Cluster vcov (n=%s, G=%d)", fmt_n(n_hc), n_clust), "lm+sandwich::vcovCL",
      function() {
        fit <- so$reg$ols(f_hc, df_hc, vcov = "Cluster", cluster = clust_g)
        vcov(fit)
      },
      function() {
        fit <- stats::lm(f_hc, data = df_hc)
        sandwich::vcovCL(fit, cluster = clust_g, type = "HC1", cadjust = TRUE)
      },
      function(a, b) max_abs_diff(a, b),
      warmup = warmup, repeats = slow_reps,
      note = "Stata/CR1 G/(G-1)*(n-1)/(n-k)"
    ))

    add_row(run_case(
      "reg", sprintf("OLS + HAC vcov (n=%s, L=4)", fmt_n(n_hc)), "lm+sandwich::NeweyWest",
      function() {
        fit <- so$reg$ols(f_hc, df_hc, vcov = "HAC", lags = 4L)
        vcov(fit)
      },
      function() {
        fit <- stats::lm(f_hc, data = df_hc)
        sandwich::NeweyWest(fit, lag = 4L, prewhite = FALSE, adjust = FALSE)
      },
      function(a, b) max_abs_diff(a, b),
      warmup = warmup, repeats = slow_reps,
      note = "Bartlett kernel, prewhite=F"
    ))
  } else {
    add_row(make_skip_row("reg", "OLS + HC3 vcov", "sandwich::vcovHC", "sandwich not installed"))
    add_row(make_skip_row("reg", "OLS + Cluster vcov", "sandwich::vcovCL", "sandwich not installed"))
    add_row(make_skip_row("reg", "OLS + HAC vcov", "sandwich::NeweyWest", "sandwich not installed"))
  }

  # GLM Logit & Poisson
  set.seed(105L)
  n_glm <- if (quick) 5000L else 25000L
  p_glm <- if (quick) 8L else 12L
  X_glm <- matrix(stats::rnorm(n_glm * p_glm), nrow = n_glm, ncol = p_glm)
  colnames(X_glm) <- paste0("x", seq_len(p_glm))
  b_logit <- seq(-0.4, 0.4, length.out = p_glm)
  eta_logit <- -0.2 + as.numeric(X_glm %*% b_logit)
  y_bin <- as.numeric(stats::rbinom(n_glm, 1L, stats::plogis(eta_logit)))
  b_pois <- seq(-0.15, 0.15, length.out = p_glm)
  y_pois <- as.numeric(stats::rpois(n_glm, exp(0.5 + as.numeric(X_glm %*% b_pois))))

  df_logit <- as.data.frame(X_glm)
  df_logit$y <- y_bin
  df_pois <- as.data.frame(X_glm)
  df_pois$y <- y_pois
  f_glm <- stats::as.formula(paste("y ~", paste(colnames(X_glm), collapse = " + ")))
  X_glm_int <- cbind("(Intercept)" = 1.0, X_glm)

  add_row(run_case(
    "reg", sprintf("GLM Logit Formula (n=%dk, p=%d)", n_glm %/% 1000L, p_glm), "stats::glm(binomial)",
    function() so$reg$glm(f_glm, df_logit, family = "binomial"),
    function() stats::glm(f_glm, data = df_logit, family = stats::binomial()),
    function(a, b) max_abs_diff(coef(a), coef(b)),
    warmup = warmup, repeats = slow_reps
  ))

  add_row(run_case(
    "reg", sprintf("GLM Logit Matrix (n=%dk, p=%d)", n_glm %/% 1000L, p_glm), "stats::glm.fit(binomial)",
    function() so$reg$glm_fit(X_glm_int, y_bin, family = "binomial"),
    function() stats::glm.fit(X_glm_int, y_bin, family = stats::binomial()),
    function(a, b) max_abs_diff(coef(a), b$coefficients),
    warmup = warmup, repeats = slow_reps
  ))

  add_row(run_case(
    "reg", sprintf("GLM Poisson Formula (n=%dk, p=%d)", n_glm %/% 1000L, p_glm), "stats::glm(poisson)",
    function() so$reg$glm(f_glm, df_pois, family = "poisson"),
    function() stats::glm(f_glm, data = df_pois, family = stats::poisson()),
    function(a, b) max_abs_diff(coef(a), coef(b)),
    warmup = warmup, repeats = slow_reps
  ))

  add_row(run_case(
    "reg", sprintf("GLM Poisson Matrix (n=%dk, p=%d)", n_glm %/% 1000L, p_glm), "stats::glm.fit(poisson)",
    function() so$reg$glm_fit(X_glm_int, y_pois, family = "poisson"),
    function() stats::glm.fit(X_glm_int, y_pois, family = stats::poisson()),
    function(a, b) max_abs_diff(coef(a), b$coefficients),
    warmup = warmup, repeats = slow_reps
  ))

  # --- 5. Panel (2-Way HDFE FE-OLS vs dummy lm) ---
  set.seed(106L)
  n_fe <- if (quick) 2000L else 10000L
  g1_n <- if (quick) 30L else 80L
  g2_n <- if (quick) 15L else 40L
  g1 <- sample.int(g1_n, n_fe, replace = TRUE)
  g2 <- sample.int(g2_n, n_fe, replace = TRUE)
  fe1 <- stats::rnorm(g1_n)
  fe2 <- stats::rnorm(g2_n)
  X_fe <- matrix(stats::rnorm(n_fe * 5L), nrow = n_fe, ncol = 5L)
  colnames(X_fe) <- paste0("x", 1:5)
  y_fe <- as.numeric(X_fe %*% c(0.8, -0.5, 0.3, 1.1, -0.7)) + fe1[g1] + fe2[g2] + stats::rnorm(n_fe)
  df_fe <- as.data.frame(X_fe)
  df_fe$y <- y_fe
  df_fe$g1 <- factor(g1)
  df_fe$g2 <- factor(g2)

  add_row(run_case(
    "panel", sprintf("2-Way FE-OLS (n=%dk, G=%d+%d)", n_fe %/% 1000L, g1_n, g2_n), "stats::lm(dummies)",
    function() so$panel$feols(y ~ x1 + x2 + x3 + x4 + x5 | g1 + g2, df_fe),
    function() stats::lm(y ~ x1 + x2 + x3 + x4 + x5 + g1 + g2, data = df_fe),
    function(a, b) max_abs_diff(coef(a)[paste0("x", 1:5)], coef(b)[paste0("x", 1:5)]),
    warmup = warmup, repeats = slow_reps,
    note = "HDFE projection vs dummy OLS"
  ))

  # --- 6. Time Series (ARIMA, ACF, PACF) ---
  set.seed(107L)
  n_ar <- if (quick) 400L else 1000L
  y_ar <- as.numeric(stats::arima.sim(
    model = list(ar = c(0.6, -0.2), ma = c(0.35)),
    n = n_ar
  )) + 2.5

  add_row(run_case(
    "tsa", sprintf("ARIMA(2,0,1) Exact MLE (n=%d)", n_ar), "stats::arima(ML)",
    function() so$tsa$arima(y_ar, order = c(2L, 0L, 1L)),
    function() stats::arima(y_ar, order = c(2L, 0L, 1L), method = "ML"),
    function(a, b) {
      so_c <- coef(a)
      rv_c <- coef(b)
      max_abs_diff(
        c(so_c[["ar.L1"]], so_c[["ar.L2"]], so_c[["ma.L1"]], so_c[["const"]]),
        c(rv_c[["ar1"]], rv_c[["ar2"]], rv_c[["ma1"]], rv_c[["intercept"]])
      )
    },
    warmup = warmup, repeats = slow_reps,
    note = "ar1, ar2, ma1, intercept/const"
  ))

  n_acf <- if (quick) 20000L else 100000L
  y_acf <- stats::rnorm(n_acf)
  add_row(run_case(
    "tsa", sprintf("Sample ACF (n=%dk, lags=100)", n_acf %/% 1000L), "stats::acf",
    function() so$tsa$acf(y_acf, nlags = 100L),
    function() stats::acf(y_acf, lag.max = 100L, plot = FALSE),
    function(a, b) max_abs_diff(a$values, as.numeric(b$acf)),
    warmup = warmup, repeats = reps
  ))

  add_row(run_case(
    "tsa", sprintf("Sample PACF (n=%dk, lags=50)", n_acf %/% 1000L), "stats::pacf",
    function() so$tsa$pacf(y_acf, nlags = 50L),
    function() stats::pacf(y_acf, lag.max = 50L, plot = FALSE),
    function(a, b) max_abs_diff(a[-1L], as.numeric(b$acf)),
    warmup = warmup, repeats = reps
  ))

  # --- 7. Survival Analysis ---
  if (has_survival) {
    set.seed(108L)
    n_surv <- if (quick) 5000L else 25000L
    p_cox <- if (quick) 6L else 10L
    X_cox <- matrix(stats::rnorm(n_surv * p_cox), nrow = n_surv, ncol = p_cox)
    colnames(X_cox) <- paste0("x", seq_len(p_cox))
    b_cox <- seq(-0.35, 0.35, length.out = p_cox)
    lp_cox <- as.numeric(X_cox %*% b_cox)
    t_lat <- stats::rexp(n_surv, rate = exp(lp_cox))
    c_lat <- stats::rexp(n_surv, rate = 0.6)
    s_time <- round(pmin(t_lat, c_lat), 4) + 1e-4
    s_event <- as.integer(t_lat <= c_lat)
    s_grp <- sample.int(3L, n_surv, replace = TRUE)

    add_row(run_case(
      "survival", sprintf("Kaplan-Meier (n=%dk)", n_surv %/% 1000L), "survival::survfit",
      function() so$survival$kaplan_meier(s_time, s_event),
      function() survival::survfit(survival::Surv(s_time, s_event) ~ 1),
      function(a, b) {
        idx <- match(a$time, b$time)
        max_abs_diff(a$surv, b$surv[idx])
      },
      warmup = warmup, repeats = reps
    ))

    add_row(run_case(
      "survival", sprintf("Log-Rank Test (n=%dk, K=3)", n_surv %/% 1000L), "survival::survdiff",
      function() so$survival$logrank_test(s_time, s_event, s_grp),
      function() survival::survdiff(survival::Surv(s_time, s_event) ~ s_grp),
      function(a, b) max_abs_diff(a$statistic, b$chisq),
      warmup = warmup, repeats = reps
    ))

    n_cox_fit <- if (quick) 2500L else 15000L
    Xc_sub <- X_cox[seq_len(n_cox_fit), , drop = FALSE]
    tc_sub <- s_time[seq_len(n_cox_fit)]
    ec_sub <- s_event[seq_len(n_cox_fit)]

    add_row(run_case(
      "survival", sprintf("Cox PH Efron (n=%s, p=%d)", fmt_n(n_cox_fit), p_cox), "survival::coxph(efron)",
      function() so$survival$cox_ph_fit(Xc_sub, tc_sub, ec_sub, ties = "efron"),
      function() survival::coxph(survival::Surv(tc_sub, ec_sub) ~ Xc_sub, ties = "efron"),
      function(a, b) max_abs_diff(coef(a), coef(b)),
      warmup = warmup, repeats = slow_reps
    ))

    add_row(run_case(
      "survival", sprintf("Cox PH Breslow (n=%s, p=%d)", fmt_n(n_cox_fit), p_cox), "survival::coxph(breslow)",
      function() so$survival$cox_ph_fit(Xc_sub, tc_sub, ec_sub, ties = "breslow"),
      function() survival::coxph(survival::Surv(tc_sub, ec_sub) ~ Xc_sub, ties = "breslow"),
      function(a, b) max_abs_diff(coef(a), coef(b)),
      warmup = warmup, repeats = slow_reps
    ))

    n_aft <- if (quick) 2000L else 10000L
    p_aft <- if (quick) 5L else 8L
    Xa <- X_cox[seq_len(n_aft), seq_len(p_aft), drop = FALSE]
    ta <- s_time[seq_len(n_aft)]
    ea <- s_event[seq_len(n_aft)]
    add_row(run_case(
      "survival", sprintf("Weibull AFT (n=%dk, p=%d)", n_aft %/% 1000L, p_aft), "survival::survreg(weibull)",
      function() so$survival$aft(Xa, ta, ea, family = "weibull"),
      function() survival::survreg(survival::Surv(ta, ea) ~ Xa, dist = "weibull"),
      function(a, b) {
        so_c <- coef(a)
        rv_c <- coef(b)
        max_abs_diff(so_c[seq_along(rv_c)], rv_c)
      },
      warmup = warmup, repeats = slow_reps,
      note = "intercept + covariate coefs"
    ))

    scores_c <- -lp_cox
    add_row(run_case(
      "survival", sprintf("Harrell C-Index (n=%dk)", n_surv %/% 1000L), "survival::concordance",
      function() so$survival$concordance_index(s_time, s_event, scores_c),
      function() survival::concordance(survival::Surv(s_time, s_event) ~ scores_c),
      function(a, b) max_abs_diff(a, b$concordance),
      warmup = warmup, repeats = reps
    ))

    # Competing risks: Aalen-Johansen & Fine-Gray
    set.seed(109L)
    n_aj <- if (quick) 2000L else 10000L
    t1 <- stats::rexp(n_aj, rate = 0.4)
    t2 <- stats::rexp(n_aj, rate = 0.3)
    tc <- stats::rexp(n_aj, rate = 0.3)
    aj_time <- round(pmin(t1, t2, tc), 4) + 1e-4
    aj_etype <- ifelse(t1 <= t2 & t1 <= tc, 1L, ifelse(t2 <= tc, 2L, 0L))
    aj_efac <- factor(aj_etype, levels = c(0L, 1L, 2L))

    add_row(run_case(
      "survival", sprintf("Aalen-Johansen CIF (n=%dk)", n_aj %/% 1000L), "survival::survfit(CR)",
      function() so$survival$aalen_johansen(aj_time, aj_etype, target_cause = 1L),
      function() survival::survfit(survival::Surv(aj_time, aj_efac) ~ 1),
      function(a, b) {
        idx <- match(a$time, b$time)
        c1_col <- which(b$states == "1")[1L]
        max_abs_diff(a$cif, b$pstate[idx, c1_col])
      },
      warmup = warmup, repeats = reps
    ))

    n_fg <- if (quick) 400L else 1200L
    p_fg <- 5L
    X_fg <- matrix(stats::rnorm(n_fg * p_fg), nrow = n_fg, ncol = p_fg)
    colnames(X_fg) <- paste0("x", seq_len(p_fg))
    fg_lp <- as.numeric(X_fg %*% c(0.4, -0.3, 0.2, -0.25, 0.15))
    fg_t1 <- stats::rexp(n_fg, rate = 0.4 * exp(fg_lp))
    fg_t2 <- stats::rexp(n_fg, rate = 0.3)
    fg_tc <- stats::rexp(n_fg, rate = 0.3)
    fg_time <- pmin(fg_t1, fg_t2, fg_tc)
    fg_etype <- ifelse(fg_t1 <= fg_t2 & fg_t1 <= fg_tc, 1L, ifelse(fg_t2 <= fg_tc, 2L, 0L))
    df_fg <- as.data.frame(X_fg)
    df_fg$time <- fg_time
    df_fg$etype <- factor(fg_etype, levels = c(0L, 1L, 2L))
    f_fg_cox <- stats::as.formula(paste(
      "survival::Surv(fgstart, fgstop, fgstatus) ~",
      paste(colnames(X_fg), collapse = " + ")
    ))

    add_row(run_case(
      "survival", sprintf("Fine-Gray CR (n=%d, p=%d)", n_fg, p_fg), "survival::finegray+coxph",
      function() so$survival$fine_gray(X_fg, fg_time, fg_etype, target_cause = 1L),
      function() {
        fg_dat <- survival::finegray(survival::Surv(time, etype) ~ ., data = df_fg, etype = "1")
        survival::coxph(f_fg_cox, data = fg_dat, weights = fgwt)
      },
      function(a, b) max_abs_diff(coef(a), coef(b)),
      warmup = warmup, repeats = slow_reps
    ))
  } else {
    add_row(make_skip_row("survival", "Survival Suite", "survival", "survival not installed"))
  }

  # --- 8. Multivariate (PCA, LDA, QDA, CCA, MANOVA) ---
  set.seed(110L)
  n_pca <- if (quick) 1000L else 5000L
  p_pca <- if (quick) 20L else 50L
  X_pca <- matrix(stats::rnorm(n_pca * p_pca), nrow = n_pca, ncol = p_pca)

  add_row(run_case(
    "multivar", sprintf("PCA (%dx%d)", n_pca, p_pca), "stats::prcomp",
    function() so$multivar$pca(X_pca),
    function() stats::prcomp(X_pca, center = TRUE, scale. = FALSE),
    function(a, b) max_abs_diff(a$sdev, b$sdev),
    warmup = warmup, repeats = slow_reps,
    note = "component sdev"
  ))

  n_cls <- if (quick) 3000L else 20000L
  p_cls <- if (quick) 8L else 15L
  k_cls <- 4L
  y_cls <- factor(rep(paste0("c", seq_len(k_cls)), length.out = n_cls))
  means_cls <- matrix(stats::rnorm(k_cls * p_cls, sd = 1.5), nrow = k_cls, ncol = p_cls)
  X_cls <- matrix(stats::rnorm(n_cls * p_cls), nrow = n_cls, ncol = p_cls) +
    means_cls[as.integer(y_cls), , drop = FALSE]
  X_cls_eval <- X_cls[seq_len(min(500L, n_cls)), , drop = FALSE]

  if (has_mass) {
    add_row(run_case(
      "multivar", sprintf("LDA (n=%dk, p=%d, K=%d)", n_cls %/% 1000L, p_cls, k_cls), "MASS::lda",
      function() so$multivar$lda(X_cls, y_cls),
      function() MASS::lda(X_cls, y_cls),
      function(a, b) {
        p_so <- stats::predict(a, X_cls_eval, type = "prob")
        p_rv <- stats::predict(b, X_cls_eval)$posterior
        max_abs_diff(p_so, p_rv)
      },
      warmup = warmup, repeats = reps,
      note = "posterior class probs"
    ))

    add_row(run_case(
      "multivar", sprintf("QDA (n=%dk, p=%d, K=%d)", n_cls %/% 1000L, p_cls, k_cls), "MASS::qda",
      function() so$multivar$qda(X_cls, y_cls),
      function() MASS::qda(X_cls, y_cls),
      function(a, b) {
        p_so <- stats::predict(a, X_cls_eval, type = "prob")
        p_rv <- stats::predict(b, X_cls_eval)$posterior
        max_abs_diff(p_so, p_rv)
      },
      warmup = warmup, repeats = reps,
      note = "posterior class probs"
    ))
  } else {
    add_row(make_skip_row("multivar", "LDA", "MASS::lda", "MASS not installed"))
    add_row(make_skip_row("multivar", "QDA", "MASS::qda", "MASS not installed"))
  }

  n_cca <- if (quick) 1500L else 10000L
  X_cca <- matrix(stats::rnorm(n_cca * 12L), nrow = n_cca, ncol = 12L)
  Y_cca <- X_cca[, 1:8, drop = FALSE] %*% matrix(stats::rnorm(8L * 8L), 8L, 8L) +
    matrix(stats::rnorm(n_cca * 8L, sd = 0.5), nrow = n_cca, ncol = 8L)

  add_row(run_case(
    "multivar", sprintf("CCA (n=%s, 12x8)", fmt_n(n_cca)), "stats::cancor",
    function() so$multivar$cca(X_cca, Y_cca),
    function() stats::cancor(X_cca, Y_cca),
    function(a, b) max_abs_diff(a$cor, b$cor),
    warmup = warmup, repeats = reps
  ))

  n_fa <- if (quick) 2000L else 10000L
  F_lat <- matrix(stats::rnorm(n_fa * 2L), nrow = n_fa, ncol = 2L)
  L_true <- matrix(
    c(0.8, 0.7, 0.6, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.8, 0.7, 0.6),
    nrow = 6L, ncol = 2L
  )
  X_fa <- F_lat %*% t(L_true) + matrix(stats::rnorm(n_fa * 6L, sd = 0.5), nrow = n_fa, ncol = 6L)

  add_row(run_case(
    "multivar", sprintf("Factor Analysis ML (n=%s, p=6)", fmt_n(n_fa)), "stats::factanal(varimax)",
    function() so$multivar$fa(X_fa, n_factors = 2L, method = "ml", rotation = "varimax"),
    function() stats::factanal(X_fa, factors = 2L, rotation = "varimax"),
    function(a, b) max_abs_diff(a$uniquenesses, unname(b$uniquenesses)),
    warmup = warmup, repeats = slow_reps,
    note = "uniquenesses"
  ))

  add_row(run_case(
    "multivar", sprintf("One-Way MANOVA (n=%dk, p=%d)", n_cls %/% 1000L, p_cls), "stats::manova",
    function() so$multivar$manova(X_cls, y_cls),
    function() summary(stats::manova(X_cls ~ y_cls), test = "Pillai"),
    function(a, b) max_abs_diff(a$pillai$value, b$stats[1L, "Pillai"]),
    warmup = warmup, repeats = reps,
    note = "Pillai trace"
  ))

  # --- 9. Learners (CART Regressor & Classifier vs rpart) ---
  if (has_rpart) {
    set.seed(111L)
    n_cart <- if (quick) 2000L else 10000L
    p_cart <- if (quick) 8L else 10L
    X_cart <- matrix(stats::rnorm(n_cart * p_cart), nrow = n_cart, ncol = p_cart)
    colnames(X_cart) <- paste0("x", seq_len(p_cart))
    y_cart_reg <- 2.0 * (X_cart[, 1L] > 0) - 1.5 * X_cart[, 2L] +
      X_cart[, 3L] * X_cart[, 4L] + stats::rnorm(n_cart, sd = 0.5)
    y_cart_clf <- as.integer(stats::rbinom(n_cart, 1L, stats::plogis(1.5 * X_cart[, 1L] - X_cart[, 2L])))
    df_cart_reg <- as.data.frame(X_cart)
    df_cart_reg$y <- y_cart_reg
    df_cart_clf <- as.data.frame(X_cart)
    df_cart_clf$y <- factor(y_cart_clf, levels = c(0L, 1L))
    rp_ctrl_reg <- rpart::rpart.control(
      cp = 0,
      maxdepth = 6L,
      minsplit = 20L,
      minbucket = 7L,
      xval = 0L,
      maxsurrogate = 0L,
      usesurrogate = 0L
    )
    rp_ctrl_clf <- rpart::rpart.control(
      cp = -1,
      maxdepth = 6L,
      minsplit = 20L,
      minbucket = 7L,
      xval = 0L,
      maxsurrogate = 0L,
      usesurrogate = 0L
    )

    add_row(run_case(
      "learners", sprintf("CART Regressor (n=%s, d=6)", fmt_n(n_cart)), "rpart::rpart(anova)",
      function() so$learners$decision_tree_reg(
        X_cart, y_cart_reg, max_depth = 6L, min_samples_split = 20L, min_samples_leaf = 7L
      ),
      function() rpart::rpart(y ~ ., data = df_cart_reg, method = "anova", control = rp_ctrl_reg),
      function(a, b) {
        p_so <- stats::predict(a, X_cart)
        p_rv <- as.numeric(stats::predict(b, df_cart_reg))
        max_abs_diff(p_so, p_rv)
      },
      warmup = warmup, repeats = slow_reps,
      note = "cp=0, xval=0, no surrogates"
    ))

    add_row(run_case(
      "learners", sprintf("CART Classifier (n=%s, d=6)", fmt_n(n_cart)), "rpart::rpart(class)",
      function() so$learners$decision_tree_clf(
        X_cart, y_cart_clf, max_depth = 6L, min_samples_split = 20L, min_samples_leaf = 7L
      ),
      function() rpart::rpart(y ~ ., data = df_cart_clf, method = "class", control = rp_ctrl_clf),
      function(a, b) {
        p_so <- stats::predict(a, X_cart, type = "prob")
        p_rv <- as.numeric(stats::predict(b, df_cart_clf, type = "prob")[, "1"])
        max_abs_diff(p_so, p_rv)
      },
      warmup = warmup, repeats = slow_reps,
      note = "Gini, cp=-1, xval=0"
    ))
  } else {
    add_row(make_skip_row("learners", "CART Regressor", "rpart::rpart", "rpart not installed"))
    add_row(make_skip_row("learners", "CART Classifier", "rpart::rpart", "rpart not installed"))
  }

  rows
}

# ---------------------------------------------------------------------------
# Formatting: OSS-Clean Hardware+Git Header & Markdown/Console Tables
# ---------------------------------------------------------------------------

fmt_ms <- function(v) {
  if (is.na(v)) return("-")
  if (v >= 1000.0) return(sprintf("%.1f", v))
  if (v >= 10.0) return(sprintf("%.2f", v))
  sprintf("%.3f", v)
}

fmt_speedup <- function(v) {
  if (is.na(v)) return("-")
  sprintf("%.2fx", v)
}

fmt_err <- function(v) {
  if (is.na(v)) return("-")
  if (v == 0.0) return("0.00e+00")
  sprintf("%.2e", v)
}

render_markdown <- function(meta, rows) {
  rivals_str <- paste(
    vapply(
      names(meta$installed_rivals),
      function(k) sprintf("%s=%s", k, meta$installed_rivals[[k]]),
      character(1L)
    ),
    collapse = ", "
  )
  ram_str <- if (is.na(meta$hardware$ram_gib)) "unknown" else sprintf("%.1f GiB", meta$hardware$ram_gib)

  ok_rows <- Filter(function(r) identical(r$status, "ok"), rows)
  speedups <- vapply(ok_rows, function(r) r$speedup, numeric(1L))
  geomean_su <- if (length(speedups) > 0L) exp(mean(log(speedups))) else NA_real_
  median_su <- if (length(speedups) > 0L) stats::median(speedups) else NA_real_
  wins <- sum(speedups >= 1.0)

  header_lines <- c(
    sprintf("# r-statoxide Same-Process R-vs-R Fair Benchmark (%dT, %s)", meta$threads, meta$mode),
    "",
    "## Environment & Hardware Metadata",
    "",
    sprintf("- **Timestamp (UTC):** `%s`", meta$timestamp_utc),
    sprintf(
      "- **Hardware:** `%s` | `%s` logical CPUs | RAM `%s` | `%s`",
      meta$hardware$cpu_model, meta$hardware$logical_cpus, ram_str, meta$hardware$platform
    ),
    sprintf(
      "- **Git (`r-statoxide`):** `%s` | **Package:** `statoxide %s` (`so-core %s`, `%s`, `%s`)",
      meta$git$label,
      meta$statoxide_r$package_version,
      meta$statoxide_r$core_version,
      meta$statoxide_r$build_mode,
      meta$statoxide_r$binding
    ),
    sprintf(
      "- **R Runtime:** `%s` | **BLAS:** `%s` | **LAPACK:** `%s`",
      meta$r_runtime$version, meta$r_runtime$blas, meta$r_runtime$lapack
    ),
    sprintf(
      "- **Pinned Threads:** `RAYON_NUM_THREADS=%s`, `OMP_NUM_THREADS=%s`, `OPENBLAS_NUM_THREADS=%s`",
      meta$thread_env$RAYON_NUM_THREADS,
      meta$thread_env$OMP_NUM_THREADS,
      meta$thread_env$OPENBLAS_NUM_THREADS
    ),
    sprintf("- **Installed R Rivals:** `%s`", rivals_str),
    sprintf(
      "- **Summary (%d workloads):** geometric mean speedup `%.2fx`, median `%.2fx`, wins `%d/%d`",
      length(ok_rows), geomean_su, median_su, wins, length(ok_rows)
    ),
    sprintf("- **Linking Note:** %s.", meta$statoxide_r$linked_crates_note),
    sprintf("- **Scope Note:** %s", meta$unbound_in_0_7_0_note),
    "",
    "## Head-to-Head Results (Same R Process)",
    "",
    "| Domain | Workload | R Rival | r-statoxide (ms) | Rival (ms) | Speedup | Max Abs Err | Notes |",
    "| :--- | :--- | :--- | ---: | ---: | ---: | ---: | :--- |"
  )

  table_lines <- vapply(rows, function(r) {
    sprintf(
      "| %s | %s | `%s` | %s | %s | %s | %s | %s |",
      r$domain,
      r$workload,
      r$rival,
      fmt_ms(r$statoxide_ms),
      fmt_ms(r$rival_ms),
      fmt_speedup(r$speedup),
      fmt_err(r$max_abs_err),
      r$note
    )
  }, character(1L))

  paste(c(header_lines, table_lines, ""), collapse = "\n")
}

print_console_report <- function(meta, rows) {
  ram_str <- if (is.na(meta$hardware$ram_gib)) "unknown" else sprintf("%.1f GiB", meta$hardware$ram_gib)
  cat("==========================================================================================\n")
  cat(sprintf(
    "r-statoxide Same-Process R-vs-R Fair Benchmark (v%s, so-core %s, git=%s, profile=%s)\n",
    meta$statoxide_r$package_version,
    meta$statoxide_r$core_version,
    meta$git$label,
    meta$statoxide_r$build_mode
  ))
  cat(sprintf(
    "Hardware : %s | %s logical CPUs | RAM %s | %s\n",
    meta$hardware$cpu_model, meta$hardware$logical_cpus, ram_str, meta$hardware$platform
  ))
  cat(sprintf("R / BLAS : %s | BLAS=%s\n", meta$r_runtime$version, meta$r_runtime$blas))
  cat(sprintf(
    "Threads  : %dT (RAYON=%s, OMP=%s, OPENBLAS=%s) | mode=%s\n",
    meta$threads,
    meta$thread_env$RAYON_NUM_THREADS,
    meta$thread_env$OMP_NUM_THREADS,
    meta$thread_env$OPENBLAS_NUM_THREADS,
    meta$mode
  ))
  cat(sprintf("Note     : %s.\n", meta$statoxide_r$linked_crates_note))
  cat("==========================================================================================\n")
  cat(sprintf(
    "%-9s %-34s %-24s %10s %10s %9s %10s\n",
    "Domain", "Workload", "R Rival", "SO (ms)", "Rival (ms)", "Speedup", "MaxAbsErr"
  ))
  cat(strrep("-", 112), "\n")
  for (r in rows) {
    cat(sprintf(
      "%-9s %-34s %-24s %10s %10s %9s %10s\n",
      r$domain, r$workload, r$rival,
      fmt_ms(r$statoxide_ms), fmt_ms(r$rival_ms),
      fmt_speedup(r$speedup), fmt_err(r$max_abs_err)
    ))
  }
  cat(strrep("-", 112), "\n")
}

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

meta <- collect_metadata(cfg)
rows <- run_all_benchmarks(quick = cfg$quick)
print_console_report(meta, rows)

md_text <- render_markdown(meta, rows)

if (!is.null(cfg$markdown)) {
  dir.create(dirname(cfg$markdown), recursive = TRUE, showWarnings = FALSE)
  writeLines(md_text, con = cfg$markdown, useBytes = TRUE)
  cat(sprintf("Wrote Markdown report to %s\n", cfg$markdown))
}

if (!is.null(cfg$out)) {
  dir.create(dirname(cfg$out), recursive = TRUE, showWarnings = FALSE)
  payload <- list(metadata = meta, results = rows)
  json_txt <- jsonlite::toJSON(payload, auto_unbox = TRUE, pretty = TRUE, digits = 12, na = "null")
  writeLines(json_txt, con = cfg$out, useBytes = TRUE)
  cat(sprintf("Wrote JSON report to %s\n", cfg$out))
}
