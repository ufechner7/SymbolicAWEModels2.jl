# Differences from SymbolicAWEModels.jl

This package has the first part of the API of
[SymbolicAWEModels.jl](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl), for systems of points, segments and pulleys: `load_authoring`,
`system_definition`, `SymbolicAWEModel`, `init!`, `next_step!`, `run_value`, `set_run_value!`, `SysState`, `update_sys_state!`, `Logger`,
`log!`, `save_log` and `load_log`. A script that uses only these functions, with free and fixed points, segments and pulleys, should need no
change except the name of the package, unless one of the differences below matters to it.

Compared with version 0.20.0 of SymbolicAWEModels.jl, commit `92fa5bdb`, called "the original" here.

## Different behavior

| | SymbolicAWEModels.jl | this package |
|---|---|---|
| `set_run_value!` of `pos_w` or `vel_w` during a run | Has an effect only if `init!` follows. The next `next_step!` overwrites the value. | The point jumps at once, and the solver restarts with the next step. |
| Start of `init!` | The current state of the run. `place!` brings the points back to the definition. | The definition, except the positions and velocities that were set with `set_run_value!`: these points start with the values set. |
| `set_run_value!` for a fixed point | Allowed for some quantities, such as `pos_w`. | An error: change the point in the definition, then call `init!`. |
| `set_run_value!` of the `force` of a segment | Allowed, but the next step overwrites the value. | An error: it follows from the other values. |
| `set_run_value!` of `drag_force`, `force` or `wind_vec` | Allowed, but the next step overwrites the value. With `PerPointWind`, `wind_vec` sets the wind at the point. | An error: they follow from the other values. |
| `drag_force`, `force` and `wind_vec` of a point and the `force` of a segment in `run_value` and `SysState` | Stored after `init!` and each step. | Calculated when they are read, so they include a change by `set_run_value!`. |
| `set_run_value!` of `len` or `vel` of a pulley | Has an effect only if `init!` follows. The next `next_step!` overwrites the value. | Allowed only after `init!`: the rope moves at once, and the solver restarts with the next step. |
| Pulleys after another `init!` | Start with the present `len` and `vel`. | Start with the rest length of the first segment, and at rest. |
| `brake` of a pulley, set during a run | Its rope stops, but `vel` keeps its last value, with which the rope moves on when the brake is released. | `vel` is 0 at once. While the pulley is braked, it is an error to set `vel` to another value. |
| `set.solver` | `FBDF`. For any other name except `QNDF`, a warning, and `FBDF` is used. | `fbdf`, `rodas5p` or `dnordsieckbdf`, each also with `_schur`, in upper or lower case. Any other name is an error. |
| Options of `init!` | Many, such as `solver`, `remake` and `reload`. | Only `prn`. The model is built anew each time, and not saved to a file. |
| Options of `next_step!` | `set_values`, `dt`, `vsm_interval` and others. | `dt`, and `vsm_interval`, which has no effect without a wing. |
| `profile_law` 6 (`CUSTOM_JET`) | The fit of the jet in AtmosphericModels.jl starts from one guess, and often does not find the jet, see [issue 70](https://github.com/OpenSourceAWE/AtmosphericModels.jl/issues/70). | The fit starts from several heights and widths of the jet. Where the fit of the original finds the jet, both should give the same wind. |

To continue a run from its current state in this package, do not call `init!`. To start a new run from the state of
another one, set `pos_w` and `vel_w` of each free point, then call `init!`.

As in the original, the other quantities can be set only after `init!`, and hold until the next one, which takes them
from the definition. These are `extra_mass`, `area`, `drag_coeff` and `world_frame_damping` of a point, and
`unit_stiffness`, `unit_damping`, `rest_length`, `diameter`, `density`, `compression_frac` and
`compression_damping_frac` of a segment. The forces of a segment are the same as in the original: its spring and
damper, also in compression, its air drag with the wind at its middle, and half of its mass at each end.

A pulley has the same model as in the original: its two segments trade rope, driven by the difference of their tensions
less the friction, and stiffness, damping and mass of each segment follow its present length. `efficiency`, `damping`,
`brake` and `friction_epsilon` can be set during a run. `examples/pulley.jl` is that of the original; at a tolerance of
1e-8, the positions of both packages differ by less than 1e-7 m.

## Not supported yet

These are errors, and never ignored silently:

- a definition with tethers, winches, wings, bodies or tubes, or with a block of an unknown name
- points with a negative `area` or `drag_coeff`
- points with `fix_sphere`, `fix_static` or an `apparent_mass`
- free points without any mass, neither an `extra_mass` nor a segment with a density
- segments with a force law, that is a function as `unit_stiffness`
- pulleys of another type than `DYNAMIC`, two pulleys that share a segment, and a rope over a pulley without any mass
- segments without a diameter or with a rest length of zero
- `profile_law` 4 and 5 (`CUSTOM_LOG` and `CUSTOM_EXP`), if there is wind
- a change of the wind profile during a run, that is of `profile_law`, `h_ref`, `alpha` or `z0`, and for the law 6 of
  `heights` or `speeds`: call `init!` again. The wind itself and `g_earth` can change during a run.

These functions and options of the original do not exist here, among others: `update_from_sysstate!`, `place!`,
`reinit!`, `sim!`, `find_steady_state!`, `linearize!`, `PerPointWind`, the external force on a point (`ext_force_w`),
and the choice of a backend.

`body_frame_damping` can be read, but has no effect, because it needs a wing. To set it during a run is an error.
