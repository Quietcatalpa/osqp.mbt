# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.3] - 2026-12-28

### Added

- CI also runs the quick start, the reviewer script and the tests on Windows and on ARM Linux, native backend included.

### Documentation

- Every documented command now works as the first one on a fresh clone: the quick start includes `moon update`, and commands no longer pass `--frozen`, which fails until the dependencies have been installed.
- The README lists every third-party project in one table, with its link, license, and what it is used for.

## [0.1.2] - 2026-12-22

### Added

- `OsqpError`, `CscError`, `QpsError`, `QdldlError` and `AmdError` implement `Show`: `"\{error}"` prints the reason, such as `l[0] = 1 > u[0] = 0`, instead of the bare variant name.
- `tools/fuzz_osqp.py` solves fresh random problems, updates included, with this port and with the original C solver and compares all results bit for bit, for any seed. CI runs it on Linux.
- CI requires the test suite to pass on the `native` backend as well.

### Changed

- The CLI message for a non-convex problem is now the message of `OsqpError::NonConvexProblem`.

## [0.1.1] - 2026-12-14

### Fixed

- Include the complete GTSAM BSD-3-Clause notice with all seven QPS benchmarks and verify the packaged files in CI.
- Capture the PowerShell fixture through a temporary file to avoid named-pipe failures.
- Exit with status 2 for CLI usage and input errors.
- Suppress the primal vector when an infeasibility certificate replaces the iterate.
- Reject non-finite costs, matrix values and initial iterates before setup or mutation. Infinite bounds remain supported.

### Changed

- Exercise the real CLI and an in-memory JS export in CI, including changed inputs.
- Added a Chinese guide with a tested reviewer workflow and benchmark details.
- Documented installation and package imports for external MoonBit projects,
  including an offline local checkout. Verified the Quick start, indexed
  matrix updates with warm starting, and QPS parsing and solving from a
  separate project.

## [0.1.0] - 2026-12-12

### Added

- **Core ADMM solver (`Quietcatalpa/osqp`)**: `Solver::setup`, `Solver::solve`,
  `Solver::warm_start`, `Solver::cold_start`, `Solver::update_data_vec`,
  `Solver::update_data_mat` (full and indexed `P`/`A` updates), and
  `Solver::update_rho`; Ruiz equilibration scaling, per-constraint `rho`,
  iteration-based and KKT-error adaptive `rho`, primal and dual infeasibility
  detection with certificates, solution polishing (`status_polish`), and
  optional termination-checkpoint recording (`Settings::record_history`,
  `Info::iteration_history`).
- **Sparse matrix and linear algebra packages**:
  - `csc`: compressed sparse column matrices (`CscMatrix`) with dense, triplet,
    and raw constructors, transpose, upper-triangle extraction, symmetric
    permutation, diagonal scaling, and matrix-vector operations.
  - `qdldl`: symbolic elimination tree (`etree`) and numeric `LDL'`
    factorisation (`factor`, `LdlFactorization`) with pattern-preserving
    refactorisation and in-place triangular solves.
  - `amd`: SuiteSparse approximate minimum degree fill-reducing ordering
    (`valid`, `order`).
- **QPS reader and CLI (`qps`, `cli`, `cmd/main`)**: free-MPS QPS parser
  (`ROWS`, `COLUMNS`, `RHS`, `RANGES`, `BOUNDS`, `QUADOBJ`, `QMATRIX`) with
  `QpsProblem::to_osqp`, CLI runner supporting `--eps`, `--polish`,
  `--max-iter`, `--rho`, `--no-scaling`, and `--show-x`, plus a reproducible
  reviewer quickstart (`examples/quickstart`).
- **Domain examples**:
  - Markowitz efficient frontier (`examples/portfolio`, `examples/frontier`).
  - Index tracking with a two-way turnover limit (`examples/tracking`).
  - Warm-started Lasso regression path (`examples/lasso`).
  - Linear soft-margin SVM dual solver and primal fit recovery (`examples/svm`).
  - One-dimensional cart MPC comparing warm- and cold-started solves
    (`examples/mpc`).
- **Verification, benchmarks, and documentation**:
  - Golden test generator (`tools/gen_golden.py`) verifying bit-for-bit
    agreement against OSQP 1.1.3 and QDLDL 0.1.9.post1 alongside NumPy and
    SciPy independent checks.
  - Maros–Mészáros solver benchmark (`tools/maros_meszaros`,
    `tools/gen_maros_table.py`) and QPS parser benchmark
    (`tools/qps_parse_bench`).
  - Apache-2.0 license, `NOTICE`, and `THIRD_PARTY_LICENSES`.
  - Complete `///` API documentation across all public packages with runnable
    `mbt check` doc tests, Keep a Changelog `CHANGELOG.md`, and restructured
    `README.md`.

### Changed

- Aligned setup, vector, bound, and matrix update validation with OSQP 1.1.3:
  report the specific offending input, reject `NaN` settings/bounds and bounds
  reversed by infinity clamping, and keep solver state intact on rejected
  vector updates and warm starts.
- Refactored `qps::parse` into streaming line-view scanning, section parsing,
  and CSC assembly; separated `cli::run` into argument parsing, solving, and
  report rendering; consolidated golden generation and shared solver test
  fixtures; named internal polishing status constants and clarified public API contracts.
