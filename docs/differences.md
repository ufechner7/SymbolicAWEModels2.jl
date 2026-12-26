# Differences from SymbolicAWEModels.jl

This package has the first part of the API of
[SymbolicAWEModels.jl](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl), for systems of points, segments, pulleys, tethers, winches and wings of points, with flat plates or `ContinuousAero`: `load_authoring`,
`system_definition`, `SymbolicAWEModel`, `init!`, `next_step!`, `run_value`, `set_run_value!`, `SysState`, `update_sys_state!`, `Logger`,
`log!`, `save_log`, `load_log`, `set_unstretched_length!`, `unstretched_length`, `tether_length`,
`winch_force` and `calc_steady_torque`. A script that uses only these
functions, with free and fixed points, segments, pulleys, tethers, winches and such wings, should need no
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
| `set.solver` | `FBDF`. For any other name except `QNDF`, a warning, and `FBDF` is used. | `fbdf`, `rodas5p` or `dnordsieckbdf`, each also with `_schur`, in upper or lower case. Any other name is an error. |
| Options of `init!` | Many, such as `solver`, `remake` and `reload`. | Only `prn`, `remake_vsm` and `vsm_min_wind`. The model is built anew each time, and not saved to a file. |
| Start of the circulation with `init!` (`ContinuousAero`) | From the last one of the run. | From the VSM settings, as in the first run. |
| Relative `geometry_file` in the VSM settings | Only the name of the file counts, in the data path. | The path in the data path. Only if there is no such file, the name of the file counts. |
| `vsm_interval` of `next_step!` | Counts all steps of the model. | Counts the steps since `init!`. It has no effect on flat plates, whose forces are always up to date. |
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

A tether without a winch has the same model as in the original: its segments share its unstretched length equally, and
stiffness, damping and mass of each segment follow. The `len` of a tether can be set before and after `init!`, and later
calls of `init!` keep it. To set the `rest_length` of one of its segments is an error.

A winch has the model of the `TorqueWinch` of the original, and reels all its tethers with the same speed. At a tolerance
of 1e-8, two winches with three tethers, one of them braked for a while, gave the same positions as in the original within
1e-6 m after 2 s. `set_run_value!` of the `vel` of a winch, and of the `len` of a tether on a winch, acts at once, and the
solver restarts with the next step. The other values of a winch, also the `set_values` of
`next_step!`, hold until the next `init!`, after which the torque is 0. The original
keeps the torque. After `init!`, a winch starts with its `init_vel`.

A wing with `AeroPlate` has the plates of the original: one force on the point of each station, from the wind at this
point and the same tables. At the same state, the forces agree within a relative error of 1e-10, apart from the density of
the air: the original approximates the exponential function in it, which gives 1.5e-7 less at a height of 150 m. As there,
segments between two points of stations have no air drag. The `twist` of a station can be set before and after `init!`, acts
from the next step on, and later calls of `init!` keep it. A change of `sam.aero[w].drag_corr` also acts from the next step
on; any other change of `sam.aero` needs a new `init!`, else the next step is an error. `run_value` has the pose, the
motion, the forces and the angles of a wing, with the same values as in the original, but not all of its quantities, for
example not `turn_acc`, `elevation_acc` and `azimuth_acc`. `SysState` has the same positions as in the original: after the
points four corners for each plate or panel, then the origin of each wing.

The model of a wing with `ContinuousAero` has the same sections and panels as in the original, in `vsm_wing`, `vsm_aero` and
`vsm_solver` of `sam.aero[w]`. It does not change the `vsm_set` that it is made from, while the original writes the path of
the geometry file into it. At the same state, circulation, induced velocity
and `chord_weight` agree within a relative error of 1e-12. If the wing in the definition has changed, `init!` needs
`remake_vsm = true`, else it is an error. The initial pose of the wing follows from its reference points, in the original from its body;
both are the same after `load_authoring`.

The forces of the panels between two solves are those of the original, from the same functions of VortexStepMethod.jl: at the
same state and with the same induced velocity, the force on each point agrees within a relative error of 1e-9, if the
approximate density of the air in the original is corrected. After `init!`, `run_value` has the forces with the induced
velocity of the solve in it. In the original, they are still those from before this solve. The circulation is in `gamma` of
`sam.aero[w]`, and as in the original in the `gamma_distribution` of a `SysState`. The coefficients of the panels
are copied by `init!`: a later change of the panels in `sam.aero[w].vsm_aero` has no effect on the forces before the next
`init!`.

Without `body_frame_damping` in both packages, and with a tolerance of 1e-8 in the original, the positions agree within
2.6e-7 m after 1 s for `2plate_kite`, and within 5.7e-6 m for the V3 kite of V3Kite.jl with 72 panels, see
[bench_continuous_aero.md](bench_continuous_aero.md).

## Not supported yet

These are errors, and never ignored silently:

- a definition with tubes, bodies without a wing, or with a block of an unknown name
- wings with `RIGID_DYNAMICS`, and other aerodynamic models than `AeroNone`, `AeroPlate` and `ContinuousAero`
- with `ContinuousAero`: the unsteady corrections (`UnsteadyAero`), a wing from an `.obj` file, stations with other than two
  points, less than two stations, VSM settings with several wings, sections with another aero model than `POLAR_VECTORS`,
  `remove_nan: false`, and the settings `flow_curvature`, `correct_aoa`,
  `is_with_viscous_drag_correction` and `is_with_attached_trailed_force`. The original ignores the last three, and all but
  the first of several wings
- an `aero_scale_chord` for a wing with `AeroPlate`, which the original ignores
- wings without a body, or without reference points that give two different directions
- a body of a wing that is `fixed`, or has a mass, a force or a damping: it follows the points of its wing. The original
  ignores these values
- points on a body, a `body_frame_damping` other than zero in a definition with a wing, stations of another type than
  `STATIC` or with a flap, and a point in two stations
- points with a negative `area` or `drag_coeff`
- points with `fix_sphere`, `fix_static` or an `apparent_mass`
- free points without any mass, neither an `extra_mass` nor a segment with a density
- segments with a force law, that is a function as `unit_stiffness`
- pulleys of another type than `DYNAMIC`, two pulleys that share a segment, and a rope over a pulley without any mass
- a tether without segments, and a segment that is in two tethers, or in a tether and a pulley
- a winch with other dynamics than `TorqueWinch`, with a `winch_point` that is not fixed, or where one of its tethers does
  not start or end, and a tether on two winches
- a tether on a winch that is shorter than 1 mm, also when it is reeled in: the run stops there with an error
- segments without a diameter or with a rest length of zero
- `profile_law` 4 and 5 (`CUSTOM_LOG` and `CUSTOM_EXP`), if there is wind
- a change of the wind profile during a run, that is of `profile_law`, `h_ref`, `alpha` or `z0`, and for the law 6 of
  `heights` or `speeds`: call `init!` again. The wind itself and `g_earth` can change during a run.

These functions and options of the original do not exist here, among others: `update_from_sysstate!`, `place!`,
`reinit!`, `sim!`, `find_steady_state!`, `linearize!`, `PerPointWind`, the external force on a point (`ext_force_w`),
and the choice of a backend.

`body_frame_damping` of a point can be read, and a tether can have one, but has no effect without a wing.
With a wing, it is an error, and so is setting it during a run.
