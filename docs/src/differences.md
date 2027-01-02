# Differences from SymbolicAWEModels.jl

This package has the first part of the API of [SymbolicAWEModels.jl](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl).
It supports systems of free and fixed points, segments, pulleys, tethers, winches, and wings of points with flat plates
(`AeroPlate`) or the vortex step method (`ContinuousAero`).

A script should need no change except the name of the package if it uses only such systems and these functions, and if none
of the differences below matters to it: `load_authoring`, `system_definition`, `SymbolicAWEModel`, `init!`, `next_step!`,
`run_value`, `set_run_value!`, `SysState`, `update_sys_state!`, `Logger`, `log!`, `save_log`, `load_log`,
`set_unstretched_length!`, `unstretched_length`, `tether_length`, `winch_force`, `calc_steady_torque`,
`set_body_frame_damping`, `set_world_frame_damping`, `reposition!` and
`update_from_sysstate!`.

This page compares it with version 0.20.0 of SymbolicAWEModels.jl, commit `92fa5bdb`, called "the original" here.

## Performance

At an equal error, this package simulates 1.8 to 3.9 times faster than the kernel backend of the original, in these benchmarks.
Each one simulates 5 s with one thread:

| System | The original [ms] | This package [ms] | Times faster | Times real time |
|---|---:|---:|---:|---:|
| 1 winch, tether with 20 segments | 9.0 | 3.0 | 3.0 | 1680 |
| 3 winches, tethers with 100 segments each | 260.9 | 91.3 | 2.9 | 55 |
| Four-point kite KPS4, tether with 6 segments | 27.3 | 8.8 | 3.1 | 570 |
| Four-point kite KPS4, tether with 50 segments | 145.8 | 55.5 | 2.6 | 90 |
| Wing with 20 flat plates | 99.4 | 29.5 | 3.4 | 170 |
| Kite with two plates, `ContinuousAero`, 10 panels | 172.2 | 44.4 | 3.9 | 113 |
| V3 kite, `ContinuousAero`, 72 panels, without damping | 1486.8 | 667.3 | 2.2 | 7.5 |
| V3 kite, `ContinuousAero`, 72 panels, `body_frame_damping` of `[0, 0, 32]` | 579.4 | 315.0 | 1.8 | 15.9 |

- **Solvers:** the original uses `FBDF`, this package `dnordsieckbdf_schur`. With the same method, `fbdf_schur`, this package is
  1.7 to 3.4 times faster. `rodas5p_schur` is even faster for the winches, and for KPS4 with 50 segments.
- **Conditions:** the times are the best of 10 runs, without compilation, with Julia 1.14.0-rc1 and commit `492d79b4` of the
  original. The two kites with `ContinuousAero` and without damping are from an AMD Ryzen 7 7840U, the others from an AMD
  Ryzen 9 7950X. The tolerance of each solver is adjusted, so that the largest error of any point is equal within 10 %. The V3
  kite with damping needs no adjustment: with a tolerance of 1e-4, the error is 3.4 mm in both packages. Its times are the best
  of 20 runs.
- **`ContinuousAero`:** both packages need nearly the same time to solve the circulation, because they use the same code of
  VortexStepMethod.jl. For the V3 kite, this is about half of the time of this package without
  damping, and 70 % with it.
- **Start:** the setup and the first run take 2.5 s for KPS4 and 1.6 s for the kite with two plates, and 17 s for each of them
  with the original. This includes compilation, but not loading the package, and was measured on the Ryzen 9 without Julia's
  native code cache. Both packages were precompiled with their workload, the default.

All results, with more solvers, are in the benchmarks of [winches](https://github.com/ufechner7/ComposableAWEModels.jl/blob/main/docs/bench_winch.md), [kites with flat plates](https://github.com/ufechner7/ComposableAWEModels.jl/blob/main/docs/bench_kite.md)
and [kites with `ContinuousAero`](https://github.com/ufechner7/ComposableAWEModels.jl/blob/main/docs/bench_continuous_aero.md).

## Different behavior

| | SymbolicAWEModels.jl | this package |
|---|---|---|
| `set_run_value!` of `pos_w` or `vel_w` during a run | Has an effect only if `init!` follows. The next `next_step!` overwrites the value. | The point jumps at once, and the solver restarts with the next step. |
| Start of `init!` | The current state of the run. `place!` brings the points back to the definition. | The definition, except the positions and velocities that were set with `set_run_value!`: these points start with the values that were set. |
| `course` of a wing, and in a `SysState` | 0 for a wing that flies towards a lower elevation, see [issue 359](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl/issues/359). | 0 for a wing that flies towards the zenith, as the heading and as in KiteUtils.jl: it differs by 180°. |
| `reposition!` during a run | Has an effect only after `init!`, which also solves the circulation. | Acts at once: it solves the circulation, and the solver restarts with the next step. |
| `update_from_sysstate!` | Can be called before `init!`, and has an effect on the solver only after `init!`. | Needs a run, so call `init!` before it, and acts at once. An `init!` directly after it keeps the state. |
| `update_from_sysstate!` with a column that the log lacks, with `NaN`, or with a fixed point at another place | A missing column becomes zero, the others are copied. | An error, and nothing changes. Only if a file lacks a single column that `load_log` fills with zeros, such as the velocities, this is not noticed. The logs of old versions of KiteUtils.jl lack more than that, and are refused. |
| `reposition!` with a transform that would move a fixed point | Moves it. | An error. |
| `set_run_value!` for a fixed point | Allowed for some quantities, such as `pos_w`. | An error: change the point in the definition, then call `init!`. |
| `set_run_value!` of the `force` of a segment | Allowed, but the next step overwrites the value. | An error: it follows from the other values. |
| `set_run_value!` of `drag_force`, `force` or `wind_vec` | Allowed, but the next step overwrites the value. With `PerPointWind`, `wind_vec` sets the wind at the point. | An error: they follow from the other values. |
| `drag_force`, `force` and `wind_vec` of a point and the `force` of a segment in `run_value` and `SysState` | Stored after `init!` and each step. | Calculated when they are read, so they include a change by `set_run_value!`. |
| `set_run_value!` of `len` or `vel` of a pulley | Has an effect only if `init!` follows. The next `next_step!` overwrites the value. | Allowed only after `init!`: the rope moves at once, and the solver restarts with the next step. |
| Pulleys after another `init!` | Start with the present `len` and `vel`. | Start with the rest length of the first segment, and at rest, except directly after `update_from_sysstate!`. |
| `set.solver` | `FBDF`. For any other name except `QNDF`, a warning, and `FBDF` is used. | `fbdf`, `rodas5p` or `dnordsieckbdf`, each also with `_schur`, in upper or lower case. Any other name is an error. |
| Options of `init!` | Many, such as `solver`, `remake` and `reload`. | Only `prn`, `remake_vsm` and `vsm_min_wind`. The model is built anew each time, and not saved to a file. |
| Start of the circulation with `init!` (`ContinuousAero`) | From the last one of the run. | From the VSM settings, as in the first run, except directly after `update_from_sysstate!`. |
| Relative `geometry_file` in the VSM settings | Only the name of the file is used: it must be directly in the data path. | A path relative to the data path. If there is no such file, only its name is used, as in the original. |
| `vsm_interval` of `next_step!` | Counts all steps of the model. | Counts the steps since `init!`. It has no effect on flat plates, whose forces are always up to date. |
| `profile_law` 6 (`CUSTOM_JET`) | The fit of the jet in AtmosphericModels.jl starts from one guess, and often does not find the jet, see [issue 70](https://github.com/OpenSourceAWE/AtmosphericModels.jl/issues/70). | The fit starts from several heights and widths of the jet. Where the fit of the original finds the jet, both should give the same wind. |

To continue a run from its current state in this package, do not call `init!`. To start a new run from the state of
another one, set `pos_w` and `vel_w` of each free point, then call `init!`.

### Points and segments

As in the original, the other quantities of points and segments can be set only after `init!`, and hold until the next one,
which takes them from the definition. These are `extra_mass`, `area`, `drag_coeff` and `world_frame_damping` of a point, and
`unit_stiffness`, `unit_damping`, `rest_length`, `diameter`, `density`, `compression_frac` and `compression_damping_frac` of
a segment.

The forces of a segment are the same as in the original: its spring and damper, also in compression, its air drag with the
wind at its middle, and half of its weight at each end.

The `body_frame_damping` of points and tethers has the same physics as in the original, and acts in the frame of the same wing.
As there, a damped free point without a wing is an error. There are two differences:

- During a run, it can be set only for points that had a value at `init!`, because the Jacobian needs places for it. A zero is
  enough. The kernel backend of the original also damps only such points.
- The value of a tether is not copied into its points in `sam.definition`. `run_value` gives that of the point.

### Pulleys

A pulley has the same model as in the original: its two segments trade rope, driven by the difference of their tensions
less the friction, and the stiffness, damping and mass of each segment follow its present length. `efficiency`, `damping`,
`brake` and `friction_epsilon` can be set during a run. `examples/pulley.jl` is that of the original; at a tolerance of
1e-8, the positions of both packages differ by less than 1e-7 m.

### Tethers and winches

A tether without a winch has the same model as in the original: its segments share its unstretched length equally, and the
stiffness, damping and mass of each segment follow from it. The `len` of a tether can be set before and after `init!`, and
later calls of `init!` keep it. Setting the `rest_length` of one of its segments is an error.

A winch has the model of the `TorqueWinch` of the original, and reels all its tethers at the same speed. At a tolerance of
1e-8, two winches with three tethers, one of them braked for a while, gave the same positions as in the original within
1e-6 m after 2 s.

Setting the `vel` of a winch, or the `len` of a tether on a winch, acts at once, and the solver restarts with the next step.
The other values of a winch, also the `set_values` of `next_step!`, hold until the next `init!`. This sets the torque to 0,
while the original keeps it. After `init!`, a winch starts with its `init_vel`. Directly after `update_from_sysstate!`, `init!`
keeps the torque and the speed.

### Wings

`run_value` has the pose, the motion, the forces and the angles of a wing, with the same values as in the original, but not
all of its quantities: for example, `turn_acc`, `elevation_acc` and `azimuth_acc` are missing. `SysState` has the same
positions as in the original: after the points, four corners for each plate or panel, then the origin of each wing. As in
the original, segments between two points of stations have no air drag, and the `canopy_faces` of a definition have no
effect.

If the aerodynamic model of a wing in `sam.aero` is replaced, the next step is an error until `init!` is called again.

The original approximates the exponential function in the density of the air. At a height of 150 m, this gives a density that
is smaller by a relative 1.5e-7. The comparisons of forces below are corrected for this.

#### Flat plates (`AeroPlate`)

The plates are those of the original: one force on the point of each station, from the wind at this point and the same
tables. At the same state, the forces agree within a relative error of 1e-10.

The `twist` of a plate can be set before and after `init!`. During a run, it acts from the next step on, and later calls of
`init!` keep it. A change of `sam.aero[w].drag_corr` also acts from the next step on.

#### Vortex step method (`ContinuousAero`)

**Geometry:** the sections and panels are the same as in the original, in `vsm_wing`, `vsm_aero` and `vsm_solver` of
`sam.aero[w]`. The initial pose of the wing follows from its reference points, in the original from its body; both are the
same after `load_authoring`. The `vsm_set` that the model is made from does not change, while the original writes the path of
the geometry file into it. If the wing in the definition has changed, `init!` is an error unless it is called with
`remake_vsm = true`.

**Circulation:** at the same state, the circulation, the induced velocity and `chord_weight` agree within a relative error of
1e-12. The circulation is in `gamma` of `sam.aero[w]` and, as in the original, in the `gamma_distribution` of a `SysState`.

**Forces:** between two solves, the forces of the panels come from the same functions of VortexStepMethod.jl as in the
original. At the same state and with the same induced velocity, the force on each point agrees within a relative error of
1e-9. After `init!`, `run_value` has the forces with the induced velocity from the solve in `init!`; in the original, they
are still those from before this solve. The forces use a copy of the coefficients of the panels, made by `init!`. A later
change of the panels in `sam.aero[w].vsm_aero` does not reach this copy before the next `init!`.

**Motion:** with a tolerance of 1e-8 in the original, the positions agree within 2.6e-7 m after 1 s for `2plate_kite`, and
within 5.7e-6 m for the V3 kite of V3Kite.jl with 72 panels, both without `body_frame_damping`. With it, they agree within
1.4e-7 m, see
[bench_continuous_aero.md](https://github.com/ufechner7/ComposableAWEModels.jl/blob/main/docs/bench_continuous_aero.md).

## Not supported yet

These cases are always an error, and never ignored silently.

Points and segments:

- points with a negative `area` or `drag_coeff`
- points with `fix_sphere`, `fix_static` or an `apparent_mass`
- free points without any mass, that is with neither an `extra_mass` nor a segment with a density
- segments with a force law, that is with a function as `unit_stiffness`
- segments without a diameter, or with a rest length of zero

Pulleys, tethers and winches:

- pulleys of another type than `DYNAMIC`, two pulleys that share a segment, and a rope without any mass over a pulley
- a tether without segments, and a segment that is in two tethers, or in a tether and a pulley
- a winch with other dynamics than `TorqueWinch`, with a `winch_point` that is not fixed, or with a tether that does not
  start or end at this point, and a tether on two winches
- a tether on a winch that is shorter than 1 mm. If it is reeled in that far, the run stops with an error

Wings:

- wings with `RIGID_DYNAMICS`, and other aerodynamic models than `AeroNone`, `AeroPlate` and `ContinuousAero`, such as
  `AeroDirect`, `AeroLinearized` and `AeroPressure`
- wings without a body, or without reference points that give two different directions
- a body of a wing that is `fixed`, or has a mass, a force or a damping, because it follows the points of its wing. The
  original ignores these values
- points on a body, and a damped free point without a wing
- stations of another type than `STATIC` or with a flap, and a point in two stations
- with `AeroPlate`: an `aero_scale_chord`, which the original ignores
- with `ContinuousAero`:
  - the unsteady corrections (`UnsteadyAero`), and a wing from an `.obj` file
  - stations that do not have exactly two points, fewer than two stations, and an `aero_scale_chord` of less than -1
  - VSM settings with several wings, of which the original uses only the first one
  - sections with another aero model than `POLAR_VECTORS`, `remove_nan: false`, and `flow_curvature`
  - `correct_aoa`, `is_with_viscous_drag_correction` and `is_with_attached_trailed_force`, which the original ignores

Others:

- a definition with tubes, bodies without a wing, or a block with an unknown name
- `profile_law` 4 and 5 (`CUSTOM_LOG` and `CUSTOM_EXP`), if there is wind
- a change of the wind profile during a run, that is of `profile_law`, `h_ref`, `alpha` or `z0`, and for the law 6 of
  `heights` or `speeds`: call `init!` again. The wind itself and `g_earth` can change during a run

These functions and options of the original, among others, do not exist here: `place!`, `reinit!`, `sim!`, `find_steady_state!`, `linearize!`, `remake_wing_aero!`, `PerPointWind`, the external force on a point
(`ext_force_w`), and the choice of a backend.
