# AGENTS.md — `r-statoxide` Engineering & Contributor Guidelines

This document defines the architectural invariants, R/Rust FFI safety contracts, Cargo release hygiene, documentation discipline, and verification gates for **`statoxide` (`EthanNOV56/r-statoxide`)**, the companion native R package for **[StatOxide](https://github.com/EthanNOV56/StatOxide)**.

> **Scope separation:** This file governs package engineering and automated-contributor execution. User-facing documentation lives in [README.md](README.md), [NEWS.md](NEWS.md), and `man/*.Rd` and must remain free of contributor coordination chatter.

---

## 1. Repository Identity & Thin-Facade Rule

- **Companion R package:** Polars-style standalone R package (`DESCRIPTION` at repository root, Rust staticlib crate `statoxide_r` under `src/rust/`) binding directly to StatOxide's pure-Rust `so-*` crates via [`savvy`](https://yutannihilation.github.io/savvy/) (`0.11`) and `{nanoarrow}`.
- **License:** Dual-licensed under `MIT OR Apache-2.0` (`LICENSE-MIT`, `LICENSE-APACHE`, `DESCRIPTION`).
- **Zero duplicated statistical math:** `r-statoxide` must contain **zero statistical algorithms** in R or Rust adapter code. Every estimator, distribution, optimization routine, matrix decomposition, resampling engine, Bayesian sampler, and composable inference reduction executes inside the pure-Rust `so-*` crates.
- **Single-truth formula engine (`so-formula`):** R formulas are canonicalized in R (`canonicalize_formula()` in `R/utils.R`) and parsed/materialized directly in Rust via `so-formula` (`rs_formula_materialize` and domain formula entry points). Never re-implement Wilkinson-Rogers parsing or silently substitute `stats::model.matrix()` inside Rust adapters.
- **Dual-layer R API:**
  1. **Top-level `so_*()` functions & `as_so_table()` S3 generic** returning typed S3 objects with standard generics (`print`, `summary`, `coef`, `vcov`, `confint`, `predict`, `residuals`, `fitted`, `nobs`, `logLik`, `Ops`, `as_so_table`), standalone `so_tidy()` / `so_glance()`, and lazy `{broom}` / `{generics}` registration.
  2. **Locked `so$<domain>$<fn>()` namespace** (`R/namespace.R`) mirroring StatOxide's `kernel` and `domain` crates.
- **Replace, don't append:** Never leave deprecated compatibility shims, unused wrappers, or parallel adapter paths.

---

## 2. Architectural & Safety Invariants

### 2.1 Explicit R `NA` / `NaN` / `Inf` Sentinel Validation (`src/rust/src/na_bridge.rs`)
- `src/rust/src/na_bridge.rs` enforces `#![forbid(unsafe_code)]`.
- **Pre-cast integer & logical sentinel checks:** Raw `i32` values from `INTSXP` (`NA_integer_`) and `LGLSXP` (`NA_logical_`) MUST be checked against `i32::MIN` (`is_r_na_int` / `is_r_na_logical`) *before* any cast to `i64`, `f64`, or `bool`, preventing silent `-2147483648` or `TRUE` corruption.
- **Distinguish `NA_real_` from `NaN`:** `classify_real()` distinguishes R's IEEE-754 quiet-NaN payload (`1954` / `0x07a2`, via `is_r_na_real`) from arithmetic `NaN` and enforces explicit `missing = c("omit", "raise", "propagate")` policies.
- **Reject non-finite `±Inf` everywhere:** Infinite values are numerical errors, not missing data, and MUST be rejected under every missing policy.

### 2.2 `unsafe` Isolation & Single-File `arrow_bridge.rs` Rule
- Core Rust bridge modules (`src/rust/src/na_bridge.rs`, `src/rust/src/convert.rs`, `src/rust/src/modules/infer.rs`) enforce `#![forbid(unsafe_code)]`.
- `src/rust/Cargo.toml` locks strict Rust and Clippy lints (`unsafe_op_in_unsafe_fn`, `unreachable_pub`, `unused_crate_dependencies`, `unwrap_used`, `expect_used`, `panic`, `panic_in_result_fn`, `todo`, `unimplemented`, `print_stdout`, `print_stderr`, `allow_attributes_without_reason`, `lossy_float_literal`, etc.). Never weaken these lints; every justified `#[allow(...)]` requires an explicit `reason = "..."`.
- `{nanoarrow}` S3 interoperability (`as_so_table.nanoarrow_array()`, `as_so_table.nanoarrow_array_stream()`, and Arrow C Data Interface duck-typing) currently lives in `R/utils.R`. If low-level Rust Arrow C Data Interface FFI `unsafe` code is ever introduced, **all** `unsafe` blocks MUST be isolated inside a single audited `src/rust/src/arrow_bridge.rs` file with an explicit `// SAFETY:` justification on every block.
- All Rust failures must surface cleanly as catchable R errors via `savvy::Error` (`so_err` in `src/rust/src/convert.rs`) — never panic across the FFI boundary.

### 2.3 Zero-Copy Column-Major `faer::MatRef` & Tabular Views
- R matrices (`REALSXP` with 2D `dim` attribute) are natively column-major. Borrow them zero-copy into `so_linalg::MatRef<'_, f64>` via `real_matrix_as_mat_ref()` (`so_linalg::mat_ref_col_major`) after validating positive 2D dimensions and finite/sentinel constraints — never transpose or copy clean buffers unnecessarily.
- Clean numeric columns from `data.frame`, `{tibble}`, `{data.table}`, and named column `list` inputs borrow directly into `so_core::ColumnView::F64` via `na_bridge`.

### 2.4 `.onLoad` Namespace Binding Locks (`R/zzz.R`)
- R's lazy-load database preserves environment locks, but individual binding locks inside serialized environments must be re-established at package load time.
- `.onLoad()` in `R/zzz.R` MUST lock every nested domain environment inside `so` and lock `so` itself with `lockEnvironment(..., bindings = TRUE)`.
- `.onLoad()` initializes `options(statoxide.threads)` from `RAYON_NUM_THREADS` when unset and registers `{broom}` / `{generics}` S3 methods lazily so both remain strictly in `Suggests`.

### 2.5 Ragged-List Shape Safety & Selection-First `where` Semantics (`src/rust/src/modules/infer.rs`)
- **Ragged-list protection (`validate_r_table_shape`):** Before any row indexing or subsetting on an R `data.frame` or named column `list`, validate that the table is non-empty, every column has a unique non-empty name, every column is a supported vector type, and every column has exact length `expected_len`.
- **Selection-first `where` semantics (`so$infer`):**
  1. Validate full table shape (`validate_r_table_shape`) and verify unit ID alignment against `so_infer::Rows` (`verify_r_table_ids` -> `Rows::verify_table_ids`).
  2. Resolve and length-check the optional `where` selector (`resolve_where_mask`, rejecting `NA_logical_` and non-logical types) against the full selection length, then filter `Rows` and re-verify active unit IDs (`apply_verified_where`).
  3. Only after unit IDs and `where` masks are verified, project and strictly validate referenced numeric/formula columns on the active selected rows (`extract_projected_numeric_raise`), ensuring out-of-subset `NA`s do not spuriously break valid subset queries while malformed shapes always fail loudly.
- Maintain strict R-idiomatic contracts in `so$infer`: explicit `vcov` (`"hc0"` or `"cr0"`), 1-based column indices in `ols_xy`, `NULL` for absent optional fields, and purely Rust-owned `InferEstimateHandle` state independent of R table lifetimes.

---

## 3. Cargo, Build Budget & Release Hygiene

- **Published crates.io dependencies:** `src/rust/Cargo.toml` must declare published crates.io `so-*` versions (matching `rust-version = "1.97"` and `DESCRIPTION` `SystemRequirements`).
- **No committed local path overrides:** Temporary `[patch.crates-io]` or `path = "..."` overrides used while developing against unreleased upstream `StatOxide` changes MUST NEVER be committed into public releases (nor left in `src/rust/Cargo.toml` or `src/rust/Cargo.lock`). Never commit absolute local paths anywhere in the repository.
- **CPU & RAM build budget:** Always run local Cargo builds/tests with `CARGO_BUILD_JOBS=4` and `RAYON_NUM_THREADS=4` (CI uses `CARGO_BUILD_JOBS=2` and `RAYON_NUM_THREADS=2`). Never run two Cargo invocations concurrently against the same `src/rust/target/` directory.
- **Prebuilt staticlib manifest (`tools/lib-sums.tsv`):** `configure` and `configure.win` resolve `libstatoxide_r.a` in order: (1) `LIBSTATOXIDE_BUILD=true` (source build), (2) `LIBSTATOXIDE_ARCHIVE=...` (SHA-256 verified against `tools/lib-sums.tsv`), (3) `NOT_CRAN=true` or `MY_UNIVERSE` set (GitHub Releases download verified against `tools/lib-sums.tsv`), (4) fallback source build. Update `tools/lib-sums.tsv` across all 5 release targets (`x86_64-unknown-linux-gnu`, `aarch64-unknown-linux-gnu`, `x86_64-apple-darwin`, `aarch64-apple-darwin`, `x86_64-pc-windows-gnu`) when cutting binary releases.
- **`savvy-cli` wrapper synchronization:** Whenever any `#[savvy]` Rust function or struct signature changes, run `savvy-cli update .` (pinned to `0.11.0`, matching `savvy = "0.11"`) and verify `src/init.c`, `src/rust/api.h`, and `R/000-wrappers.R` are cleanly synchronized.

---

## 4. Documentation & `R CMD check` Discipline

- **0 errors / 0 warnings / 0 notes:** Keep `.Rbuildignore` accurate (including `^AGENTS\.md$`, `^\.github$`, `^src/rust/target$`, `^.*\.Rcheck$`, `^statoxide_.*\.tar\.gz$`, and generated `src/Makevars*`) so `R CMD check --no-manual` stays completely clean.
- **Exports & Rd sync:** Whenever public R functions, arguments, or S3 methods change, regenerate `man/*.Rd` and `NAMESPACE` via `roxygen2::roxygenise(".")` (preserving `DESCRIPTION` `RoxygenNote`), update `NEWS.md`, and keep `README.md` export counts and shipped-vs-unreleased status strictly accurate.
- **Clean working tree:** Remove local build tarballs (`statoxide_*.tar.gz`) and `statoxide.Rcheck/` directories before committing. Never commit credentials, personal paths, or generated `src/Makevars` files.

---

## 5. Verification Commands

Run all gates sequentially (never launch concurrent Cargo builds against `src/rust/target/`). These commands mirror [.github/workflows/ci.yml](.github/workflows/ci.yml):

```bash
# 1. Rust formatting, strict clippy (-D warnings), and pure-Rust unit tests
CARGO_BUILD_JOBS=4 cargo fmt --manifest-path src/rust/Cargo.toml -- --check
CARGO_BUILD_JOBS=4 cargo clippy --manifest-path src/rust/Cargo.toml --lib -- -D warnings
CARGO_BUILD_JOBS=4 RAYON_NUM_THREADS=4 cargo test --manifest-path src/rust/Cargo.toml --lib

# 2. Verify savvy-cli generated C/R wrappers are synchronized (required after #[savvy] changes)
savvy-cli update .
git diff --exit-code src/init.c src/rust/api.h R/000-wrappers.R

# 3. Full R package source build & R CMD check (must pass 0 errors / 0 warnings / 0 notes)
CARGO_BUILD_JOBS=4 RAYON_NUM_THREADS=4 LIBSTATOXIDE_BUILD=true R CMD build --no-manual .
CARGO_BUILD_JOBS=4 RAYON_NUM_THREADS=4 LIBSTATOXIDE_BUILD=true R CMD check --no-manual statoxide_*.tar.gz
rm -rf statoxide_*.tar.gz statoxide.Rcheck

# 4. Fast local R install + testthat suite during development
CARGO_BUILD_JOBS=4 RAYON_NUM_THREADS=4 LIBSTATOXIDE_BUILD=true R CMD INSTALL --no-multiarch .
RAYON_NUM_THREADS=4 Rscript -e 'testthat::test_local(".")'

# 5. Regenerate man/*.Rd and NAMESPACE when R exports or roxygen docs change
Rscript -e 'roxygen2::roxygenise(".")'
```
