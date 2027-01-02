# Changelog

## AWESolvers v0.1.1 2027-01-02

### Changed

- KiteUtils.jl 0.15 is required, instead of 0.14.2 or a later 0.14 version
- KiteGeometry.jl 0.8.4 or a later 0.8 version is required, the first one that allows KiteUtils.jl 0.15

## AWESolvers v0.1.0 2026-12-28

First release, split off from ComposableAWEModels.jl, which was called SymbolicAWEModels2.jl then.

### Added

- `SchurLU`, a sparse linear solver for models of point masses, which factors the Schur complement of the positions with
  blocks of 3 × 3 numbers
- `implicit_problem` and `set_start_rates!`, which make a `DAEProblem` for `DNordsieckBDF` from an `ODEProblem`
- `keep_stored_zeros!`, a workaround for [LinearSolve.jl issue 1596](https://github.com/SciML/LinearSolve.jl/issues/1596)
