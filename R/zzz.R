# Package load hook: delayed S3 registration for optional `{broom}` / `{generics}`
# and default thread option wiring.

register_s3_method <- function(pkg, generic, class, fun = NULL) {
  stopifnot(is.character(pkg), length(pkg) == 1L)
  stopifnot(is.character(generic), length(generic) == 1L)
  stopifnot(is.character(class), length(class) == 1L)

  if (is.null(fun)) {
    fun <- get(paste0(generic, ".", class), envir = parent.frame())
  }

  if (isNamespaceLoaded(pkg)) {
    registerS3method(generic, class, fun, envir = asNamespace(pkg))
  }

  setHook(
    packageEvent(pkg, "onLoad"),
    function(...) {
      registerS3method(generic, class, fun, envir = asNamespace(pkg))
    }
  )
}

.onLoad <- function(libname, pkgname) {
  if (is.null(getOption("statoxide.threads"))) {
    env_threads <- Sys.getenv("RAYON_NUM_THREADS", unset = "")
    if (nzchar(env_threads) && !is.na(suppressWarnings(as.integer(env_threads)))) {
      options(statoxide.threads = as.integer(env_threads))
    }
  }

  # Lazy S3 registration keeps `broom` / `generics` strictly in Suggests.
  for (target_pkg in c("generics", "broom")) {
    register_s3_method(target_pkg, "tidy", "so_fit", tidy.so_fit)
    register_s3_method(target_pkg, "glance", "so_fit", glance.so_fit)
    register_s3_method(target_pkg, "tidy", "so_htest", tidy.so_htest)
    register_s3_method(target_pkg, "glance", "so_htest", glance.so_htest)
    register_s3_method(target_pkg, "tidy", "so_survival", tidy.so_survival)
    register_s3_method(target_pkg, "tidy", "so_multivar", tidy.so_multivar)
    register_s3_method(target_pkg, "tidy", "so_bayes_idata", tidy.so_bayes_idata)
  }

  invisible(NULL)
}
