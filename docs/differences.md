# Differences from SymbolicAWEModels.jl

This package has the first part of the API of
[SymbolicAWEModels.jl](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl), for systems of points: `load_authoring`,
`SymbolicAWEModel`, `init!`, `next_step!`, `run_value`, `set_run_value!`, `SysState`, `update_sys_state!`, `Logger`,
`log!`, `save_log` and `load_log`. A script that uses only these functions, with free and fixed points, should need no
change except the name of the package, unless one of the differences below matters to it.

Compared with version 0.20.0 of SymbolicAWEModels.jl, commit `92fa5bdb`, called "the original" here.

## Different behavior

| | SymbolicAWEModels.jl | this package |
|---|---|---|
| `set_run_value!` of `pos_w` or `vel_w` during a run | Has an effect only if `init!` follows. The next `next_step!` overwrites the value. | The point jumps at once, and the solver restarts with the next step. |
| Start of `init!` | The current state of the run. `place!` brings the points back to the definition. | The definition, except the positions and velocities that were set with `set_run_value!`: these points start with the values set. |
| `set_run_value!` for a fixed point | Allowed for some quantities, such as `pos_w`. | An error: change the point in the definition, then call `init!`. |
| `set_run_value!` of `drag_force`, `force` or `wind_vec` | Allowed, but the next step overwrites the value. With `PerPointWind`, `wind_vec` sets the wind at the point. | An error: they follow from the other values. |
| `drag_force`, `force` and `wind_vec` in `run_value` and `SysState` | Stored after `init!` and each step. | Calculated when they are read, so they include a change by `set_run_value!`. |
| `set.solver` | `FBDF`. For any other name except `QNDF`, a warning, and `FBDF` is used. | `fbdf`, `rodas5p` or `dnordsieckbdf`, each also with `_schur`, in upper or lower case. Any other name is an error. |
| Options of `init!` | Many, such as `solver`, `remake` and `reload`. | Only `prn`. The model is built anew each time, and not saved to a file. |
| Options of `next_step!` | `set_values`, `dt`, `vsm_interval` and others. | `dt`, and `vsm_interval`, which has no effect without a wing. |
| `profile_law` 6 (`CUSTOM_JET`) | The fit of the jet in AtmosphericModels.jl starts from one guess, and often does not find the jet, see [issue 70](https://github.com/OpenSourceAWE/AtmosphericModels.jl/issues/70). | The fit starts from several heights and widths of the jet. Where the fit of the original finds the jet, both should give the same wind. |

To continue a run from its current state in this package, do not call `init!`. To start a new run from the state of
another one, set `pos_w` and `vel_w` of each free point, then call `init!`.

As in the original, `extra_mass`, `area`, `drag_coeff` and `world_frame_damping` can be set only after `init!`, and
hold until the next one, which takes them from the definition.

## Not supported yet

These are errors, and never ignored silently:

- a definition with segments, tethers, pulleys, winches, wings, bodies or tubes
- points with `fix_sphere`, `fix_static` or an `apparent_mass`
- free points without an `extra_mass`: there are no segments that could give them a mass
- `profile_law` 4 and 5 (`CUSTOM_LOG` and `CUSTOM_EXP`), if there is wind
- a change of the wind profile during a run, that is of `profile_law`, `h_ref`, `alpha` or `z0`, and for the law 6 of
  `heights` or `speeds`: call `init!` again. The wind itself and `g_earth` can change during a run.

These functions and options of the original do not exist here, among others: `update_from_sysstate!`, `place!`,
`reinit!`, `sim!`, `find_steady_state!`, `linearize!`, `PerPointWind`, the external force on a point (`ext_force_w`),
and the choice of a backend.

`body_frame_damping` can be read, but has no effect, because it needs a wing. To set it during a run is an error.
