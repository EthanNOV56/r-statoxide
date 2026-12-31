# Contributing to `r-statoxide`

Welcome! **`r-statoxide`** is the native R interface to the pure-Rust [StatOxide](https://github.com/EthanNOV56/StatOxide) statistical computing engine (`18` locked domains, `1,069` exported `so_*` functions, `464` S3 methods).

---

## Only Know R? You Can Contribute Immediately (Zero Rust Required!)

You do **not** need Rust, Cargo, or `savvy` installed to contribute to `r-statoxide`:

1. **Cross-Ecosystem CRAN Oracle Tests (`tests/testthat/`):**
   - Submit `testthat` tests comparing `statoxide` estimators against established CRAN packages (`mgcv`, `lme4`, `glmmTMB`, `survey`, `spatialreg`, `lavaan`, `mirt`, `survival`, `mstate`, `metafor`, `netmeta`, `pROC`, `dbarts`, `refund`, `gamlss`, `fixest`) on classic datasets or tricky numerical boundaries.
2. **R Ergonomics, Formula UX & S3 Methods (`R/*.R`):**
   - Improve S3 `print`, `summary`, `coef`, `vcov`, `confint`, `predict`, `so_tidy`, and `so_glance` outputs, argument defaults, input validation error messages, and R documentation (`man/` / roxygen comments).
3. **Submit a New Statistical Method Using Pure R:**
   - Have a new method or paper implemented in pure R? Open a [Submit an R Statistical Method / Paper](https://github.com/EthanNOV56/StatOxide/issues/new?template=submit-r-method.yml) issue in `StatOxide` (or drop your `.R` file into `StatOxide/contrib/r-methods/`). Our `so-r2` 2.0 compiler audits and translates pure R into safe, multi-threaded Rust with exact autodiff — or scaffolds your *own* standalone CRAN/R-universe package via `so-r2 scaffold-rpkg --emit-savvy`!
   - See the full guide: [Contributing for R Statisticians](https://statoxide.ethannov56.dev/docs/user-guide/contributing-for-r-statisticians.html).
4. **Numerical & Statistical Edge-Case Reports:**
   - Open a [Bug Report](https://github.com/EthanNOV56/r-statoxide/issues/new?template=bug_report.yml) with a minimal 10-line R `reprex` and `sessionInfo()`.

---

## Clean-Room License Rule

`r-statoxide` is dual-licensed **`MIT OR Apache-2.0`**. Never paste GPL/LGPL source code from other CRAN packages into `R/` or `src/`. External GPL CRAN packages may be called strictly as black-box test oracles inside `tests/testthat/` (guarded with `skip_if_not_installed(...)`).

---

## Rust / `savvy` Binding Contributors

If you are editing `src/rust/src/**/*.rs`, `NAMESPACE`, or `R/namespace.R`:

1. Keep `#![forbid(unsafe_code)]` with zero `.unwrap()` / `.expect()` / `panic!()` / bare `#[allow(...)]` / `.mul_add()`.
2. Place all `Option<T>` parameters at the end of every `#[savvy]` function/method parameter list.
3. After Rust FFI changes, regenerate wrappers with `savvy-cli update .` and run the full parity & package verification gate:

```bash
# 1. Regenerate savvy wrappers (R/000-wrappers.R, src/init.c, src/rust/api.h)
savvy-cli update .

# 2. Rust formatting & strict Clippy
cargo fmt --manifest-path src/rust/Cargo.toml -- --check
cargo clippy --manifest-path src/rust/Cargo.toml --lib -- -D warnings

# 3. 5-check parity, namespace, safety & OSS-hygiene gate
python tools/check_r_parity.py --verify --so-dev ../StatOxide

# 4. Install & run full testthat suite
R CMD INSTALL --no-multiarch .
Rscript -e "testthat::test_local(reporter = 'summary')"
```

---

## Citation

Inside R, run `citation("statoxide")`, or see [`CITATION.cff`](CITATION.cff).
