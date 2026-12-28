# Changelog

## AWESolvers v0.1.0 2026-12-28

First release, split off from SymbolicAWEModels2.jl.

### Added

- `SchurLU`, a sparse linear solver for models of point masses, which factors the Schur complement of the positions with
  blocks of 3 × 3 numbers
- `implicit_problem` and `set_start_rates!`, which make a `DAEProblem` for `DNordsieckBDF` from an `ODEProblem`
- `keep_stored_zeros!`, a workaround for [LinearSolve.jl issue 1596](https://github.com/SciML/LinearSolve.jl/issues/1596)
