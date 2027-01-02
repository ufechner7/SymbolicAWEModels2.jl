# Changelog

## ComposableAWEModels v0.1.0 2027-01-02

First release. The package simulates airborne wind energy systems with the first part of the API of
[SymbolicAWEModels.jl](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl), 1.8 to 3.9 times faster at an equal error in
our benchmarks. What differs, and what is not supported yet, is listed in the
[documentation](https://ufechner7.github.io/ComposableAWEModels.jl/dev/differences/).

### Added

- Systems of points, segments, pulleys, tethers and torque-controlled winches, from a YAML file with `load_authoring` or in
  code with `system_definition`
- Wings of points with flat plates (`AeroPlate`) or with the vortex step method (`ContinuousAero`)
- `init!` and `next_step!` to simulate a `SymbolicAWEModel`, `run_value` and `set_run_value!` to read and change its values
  during a run
- `reposition!` to turn a flying kite to another elevation, azimuth and heading
- Logs in the format of KiteUtils.jl, and `update_from_sysstate!` to continue from a state of a log
- The solvers `fbdf`, `rodas5p` and `dnordsieckbdf`, each also with `_schur`, which uses the faster linear solver of AWESolvers.jl

Julia 1.13 or 1.14 is required.
