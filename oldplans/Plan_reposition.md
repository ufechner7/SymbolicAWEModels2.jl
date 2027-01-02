# Plan: support `reposition!` and `update_from_sysstate!`

Goal: two functions of SymbolicAWEModels.jl ("the original", read at commit `492d79b4`) that change the state of a run as a
whole:

- `reposition!(sam)` turns the kite and its tether to another elevation, azimuth and heading, and the run goes on from there.
- `update_from_sysstate!(sam, state)` puts a run into a state from a log, to look at it or to continue from it.

V3Kite.jl needs both: it settles the kite by calling `reposition!` again and again, starts from a saved state, and plots single
states of a log. It is written for an older version of the original, so it must be adapted in any case.

Test cases: the kite with two plates and the V3 kite, both with `ContinuousAero` and in `test/data`, and small models with a
pulley and with a winch. No equation changes, so the kernel, the Jacobian and the solvers stay as they are.

## Behaviour of the original

**`reposition!(sam, transforms = sam.transforms; update_vel = false)`**

- The user first changes `elevation`, `azimuth` or `heading` of a transform in `sam.transforms`.
- For each transform in order, `KiteGeometry.turn!` calculates one rotation about its base, and turns its points and bodies. The
  base is where it is now, and does not move. A chained transform is not carried along with its base.
- The velocities are turned by the same rotation. With `update_vel = true`, they are set to the rates of the transforms instead,
  and to zero for a point that no transform moves.
- Lengths, tensions, tether lengths, pulleys and winches do not change.
- It changes only the values of the run. The solver uses them after `init!` or `reinit!`, which also solve the circulation.

**`update_from_sysstate!(sam, state)`**

- It copies all logged quantities of points, segments, pulleys, tethers, winches, stations, wings and bodies, and the
  circulation. A column that the log lacks becomes zero, the tensions `NaN`. A wrong number of positions is an error.
- It does not use the time and the wind of the log.
- Here too, the solver uses the state only after `init!`, which in the original continues from the state of the run.

## Design

In this package, a value that is set acts at once: the solver restarts with the next step, and no `init!` is needed. Both
functions follow this rule.

### What has to be written

All other quantities are calculated from the state when they are read. So `update_from_sysstate!` needs only these columns:

| State | Columns of `SysState` | Written with |
|---|---|---|
| Position and velocity of the free points | `X`, `Y`, `Z`, `VX`, `VY`, `VZ` | `set_point_state!` |
| Unstretched length of the tethers | `l_tether` | `set_tether_length!` |
| Rope in the first segment of each pulley, and its speed | `pulley_len`, `pulley_vel` | `set_rope_state!` |
| Speed and motor torque of the winches | `v_reelout`, `set_torque` | `set_winch_speed!`, `set_torques!` |
| Twist of the stations | `twist_angles` | `set_station_twist!` |
| Circulation of the panels | `gamma_distribution` | the `gamma` of the engine, then `refresh_aero!` |

All of these functions exist already. While a pulley or a winch is braked, they store the logged speed as the one with which the
rope moves on later, which is also what the log contains.

### The circulation

The log has the circulation, but neither the induced velocity nor the `chord_weight`, so it must be solved after loading.
`reposition!` needs a solve too, because the kite then has another apparent wind.

A prototype outside of the repository, with `dnordsieckbdf_schur` and tolerances of 1e-7, turned the kites to an elevation of
60°, an azimuth of 10° and a heading of 25°:

| | 2 plates | V3 |
|---|---|---|
| Error of elevation, azimuth and heading | < 1e-6° | < 1e-6° |
| Largest change of a tension | 6e-11 N | 9e-9 N |
| Largest induced velocity before | 1.9 m/s | 1.6 m/s |
| Largest change of it by a new solve | 3.6 m/s | 5.6 m/s |
| Time of one solve | 0.05 ms | 0.5 ms |

Without the new solve, the first step after `reposition!` would have a very wrong induced velocity. So both functions call
`refresh_aero!` at the end, and pass on its options `vsm_min_wind` and `vsm_warn_on_fail`. The second one matters for V3Kite.jl,
where the solve fails in some states: then there is a warning, and the last induced velocity stays.

### Accuracy of a resumed run

The same prototype loaded the state after 0.5 s into a new run, and compared it with the uninterrupted run 0.5 s later. The table
has the largest difference of a position:

| | 2 plates | V3 |
|---|---|---|
| Only a restart of the solver, without loading | 6.5e-7 m | 8.5e-6 m |
| State in `Float64` | 7.1e-7 m | 7.4e-7 m |
| State in `Float32`, the default of `SysState` and `Logger` | 1.4e-6 m | 2.6e-4 m |
| `Float64`, circulation started from zero | 9.0e-7 m | 7.3e-6 m |

- With `Float64`, loading adds no visible error to that of the restart.
- With `Float32`, positions are rounded by up to 4e-6 m. The segments of the V3 kite are so stiff that this changes a tension by
  up to 4.5 N, at a largest tension of 2129 N. The documentation will recommend `precision = Float64` for a state to resume from.
- Loading takes 0.1 ms for two plates and 1.4 ms for the V3 kite, with the solve. That is fast enough to replay a log.

### Checks in `update_from_sysstate!`

All checks come before the first change, so that after such an error the run is as before:

- The numbers of positions, panels, stations, pulleys, tethers and winches must be those of the model. `update_sys_state!`
  already has these checks, and both will share one function. Unlike in the original, a missing column is an error.
- All values that are used must be finite, because the log of a run that diverged can contain `NaN`.
- Tether and pulley lengths must be possible, as in `set_run_value!`.
- The fixed points must be where the model has them, within 1 mm. This finds a log of a model that stands somewhere else, and in
  most cases one with a `zoom` other than 1.

If the solve of the circulation fails, the state is already loaded. The documentation says so.

### Fixed points in `reposition!`

The kernel has the positions of the fixed points as constants. In both kites, the only fixed point that belongs to a transform
is its own base, which does not move. A transform that would move another fixed point is an error before anything changes, with
the names of the transform and the point.

### Before and after `init!`

- `reposition!` also works before `init!`: it then changes the start of the points, and `init!` solves the circulation.
- `update_from_sysstate!` needs a run, because a pulley and a winch have no state before `init!`. Before, it is an error.
- An `init!` starts pulleys, winches, torques and circulation anew. In code for the original, `update_from_sysstate!` is followed
  by `init!`, and here this would silently lose a part of the state. Therefore an `init!` directly after
  `update_from_sysstate!`, without a step in between, will keep these values. After a step, `init!` works as before.
- Neither function changes the time of the run. The `init!` sets it to zero, as always.

### Files

- `src/reposition.jl` (new): `Pose(sam)`, `reposition!`, and the turning of the velocities
- `src/sys_state.jl`: `update_from_sysstate!`, and the shared check of the sizes
- `src/awe_model.jl`: `init!` directly after loading
- `src/ComposableAWEModels.jl`: exports `reposition!`, a method of the function in KiteGeometry.jl, and `update_from_sysstate!`
- `test/test_reposition.jl`, `test/test_resume.jl` (new)

## Steps

1. **`reposition!`** with `update_vel`, the circulation, and the error for fixed points.
   Done when, for both kites:
   - elevation, azimuth and heading are those of the transform within 1e-8 rad, also with a base that is not at the origin
   - tensions, and each velocity seen from the kite, stay the same within rounding
   - positions and velocities are those of the original within 1e-9, also with chained transforms and with `update_vel = true`
   - the next step works with `fbdf`, `rodas5p` and `dnordsieckbdf`, each also with `_schur`

   State: done. The results are those of the original within 1e-9, and all six solvers agree within 1e-5 m after a turn. See
   the risks for the measurements.
2. **`update_from_sysstate!`** with its checks.
   Done when:
   - a state written with `save_log` and read with `load_log` comes back exactly in `Float64`, after all values were changed in
     between, for both kites and for the models with a pulley and with a winch, braked or not
   - a resumed run differs from the uninterrupted one after 10 steps by less than 1e-4 m with `Float64`
   - each failed check leaves the run unchanged

   State: done. The state comes back exactly, but for the circulation, which is solved again and agrees within 1e-5. After 10
   steps of 0.05 s with tolerances of 1e-7, the largest difference of a position is 1.2e-5 m for the V3 kite and 5e-7 m with two
   plates; with a state in `Float32`, it is 4.7e-4 m and 1.4e-6 m. Loading takes 1.4 ms and 0.1 ms.
3. **`init!` directly after loading.**
   Done when `update_from_sysstate!` followed by `init!` gives the same run as without the `init!`, except for the time, and all
   existing tests of `init!` pass unchanged.

   State: done. The run is the same within 2e-5 m for the V3 kite. The rest comes from the solve of the circulation, whose
   relative tolerance is 1e-6 in the settings of this kite: with 1e-7, and 1e-9 for the solver, it is 2e-8 m.
4. **Example and documentation.** `examples/reposition.jl` turns the kite every few seconds while `calc_steady_torque` holds the
   winch, as `sim_reposition!` of the original does. The documentation gets the two functions, how to resume from a log, and the
   differences to the original.
   Done when the documentation builds, the example runs, and `bin/jetls` finds nothing new.

   State: done. The kite of the example turns every 1.5 s, because it dives soon without control. The menu has the entries
   `sim_reposition` and `plot_reposition`.

Each step ends with the full test suite. A benchmark is not needed, because the code that runs in a step does not change.

## Risks

- **Failed solve after a large turn.** Measured in step 1 with 1000 random turns, with elevations of 11° to 80°, azimuths of ±57°
  and headings of ±172°, at the same speed of the kite: the solve failed for 96 of them with two plates, and for 313 with the V3
  kite. Starting from the VSM settings instead of the last circulation failed for the same turns, but for two more with the V3
  kite. So a second try would not help, and there is none. A script can use `vsm_warn_on_fail`.
- **Cost of restarts.** Measured in step 1 with `dnordsieckbdf_schur`: for the V3 kite, a step of 0.05 s takes 4.0 ms, and with
  `reposition!` before each one 6.6 ms, of which `reposition!` itself takes 0.5 ms. With two plates, it is 0.21 ms and 0.45 ms.
- **A log of another model with the same sizes** cannot be recognised, apart from its fixed points. The original has the same
  problem.

## Left out for now

- `sim_reposition!`: the other `sim` functions of the original do not exist here either. The example shows the loop.
- `place!` and `reinit!`: the second one is not needed, because changes act at once.
- Moving fixed points during a run.
- Bodies with their own state, tubes and flaps, which this package does not support.
- Plots and replay with Makie. They need `update_from_sysstate!`, but are a task of their own.
- Adapting V3Kite.jl.

## Decisions

1. An `init!` directly after `update_from_sysstate!` keeps the whole loaded state (step 3).
2. A column that is missing in the log is an error. The original fills it with zeros.
3. `sim_reposition!` is not included, only the example.
