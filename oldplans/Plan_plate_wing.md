# Wing with plate aerodynamics

Goal: simulate a first flying kite: a wing of flat plates (`AeroPlate`) on a tether with a winch, with the API and the
physics of SymbolicAWEModels.jl ("the original", read at commit `492d79b4`). The test case is the four-point kite KPS4 of
the original (`build_plate_kite` in its `test/util.jl`). Systems without a wing must not become slower.

## Physics of the original

- The wing consists of normal points and segments. It has no state of its own (`PARTICLE_DYNAMICS`), and its row in
  `bodies` has no mass: it only names the frame of the wing.
- The frame follows from the points: `z` from the first to the second of the `z_ref_points`, `x = normalize(y_ref × z)`,
  `y = z × x`. Each reference is one point, or the weighted mean of several. The origin (`origin_idx`) matters only for
  output.
- Each plate is a spanwise station of the type `STATIC` with one point, and an `area`, `twist`, `chord` and `y_airf` in the
  frame of the wing. The wind at the plate is that at the height of its point, less the velocity of the point.
- The angle of attack is that of the wind in the plane of the chord and the normal of the plate. `cl` and `cd` are natural
  cubic splines through the tables of the settings (`alpha_cl`, `cl_list`, `alpha_cd`, `cd_list`), and `cd` is multiplied
  by `drag_corr`, by default 0.93.
- The lift uses the speed in this plane, the drag the whole speed. The force acts on the point of the plate alone, and not
  on the reference points.

## Design

### No new state, and few new blocks in the Jacobian

The force on a plate depends on the position and velocity of its own point, and on the positions of the reference points.
So the Jacobian gets one block for each plate with each reference point.

With KPS4, it gets no new blocks at all: its reference points are the three points with plates, and segments connect
them already. Larger wings do get new ones. Measured with matrices of this structure and the present `SchurLU`: a tether of
6 nodes, and a net of 2 × m wing nodes, all with a plate, with four reference points (Ryzen 9 7950X, best of 3000):

| wing nodes | factor [µs], without → with plates | solve [µs], without → with plates |
|---:|---:|---:|
| 4 | 0.44 → 0.45 | 0.18 → 0.18 |
| 20 | 1.76 → 3.07 | 0.63 → 0.86 |
| 40 | 3.32 → 6.64 | 1.28 → 1.90 |
| 100 | 8.19 → 17.75 | 3.05 → 5.12 |

The factorization takes up to about twice as long, and stays proportional to the number of nodes. So `SchurLU` needs no
change.

### Twelve inputs for each plate

The two directions of the frame need only two differences: `z_ref = z₂ - z₁` and `y_ref = y₂ - y₁`. So the force on a
plate has 12 inputs: position, velocity, `z_ref` and `y_ref`. These are as many as a segment has, for any number of
reference points. The derivatives by the reference points are those by `z_ref` and `y_ref`, times the weights.

ForwardDiff gives all derivatives, none by hand. In a first version without SIMD, the force on one plate takes 0.17 µs, and
with its derivatives 0.9 µs. With the three plates of KPS4, that is 2.7 µs, about as much as the segments of a line of 20
nodes. Step 4 decides if `Lanes` are worth it here.

### Kernel

- A new file `src/plate.jl` with a struct for the wings (the point of each plate, its wing, the reference points with their
  weights, the splines), `nothing` without a wing, as with pulleys and winches.
- The splines are our own, about 30 lines: DataInterpolations.jl, which the original uses, would be one more dependency.
  A test compares them with values from the original.
- New parameters: a matrix with a column for each plate, with `area`, `twist`, `chord` (3), `y_airf` (3) and `drag_corr`.
  The splines are fixed until the next `init!`.
- No wind at a plate: `atan(0, 0)` has the derivative NaN. The force and its derivatives must be zero there, which happens
  at the start of a run without wind.

## Steps

### Step 1: Wings without forces (done)

- `WingModel`, `StationModel` and `BodyModel` with the columns of the original, registered as `sam_wing`, `sam_station` and
  `sam_body`, with `wing_spec` for KiteGeometry.
- Allow `wings`, `spanwise_stations` and `bodies` in `system_definition` and `check_supported`, with `aero_mode` `none` and
  `plate`. The option `aero` of `SymbolicAWEModel`, and the field `sam.aero`.
- If no point of the wing has a mass, they share `set.mass`, as in the original (`wing_mass_shares`).
- `run_value` for the frame, position and velocity of the wing.
- Errors, never ignored: other aero modes, `RIGID_DYNAMICS`, a body that is not that of a wing, a point or a tube on a
  body, a station with other than one point or not `STATIC`, a point in two stations, a wing without reference points, or
  with reference points on one line, and a `body_frame_damping` other than zero. Without a wing, that has no effect, but
  with one, the original uses it.

Done when KPS4 with `AeroNone` runs, gives the same result as the same points and segments without a wing, and starts with
the same positions and the same frame as in the original.

### Step 2: Plates in the kernel and in the Jacobian (done)

- The splines, the force on a plate, the parameters and the derivatives as above.
- The pattern of the Jacobian gets complete blocks of 3 × 3 numbers for each plate with each reference point.
- Fixed points as reference points, and as the point of a plate.

Done when the Jacobian agrees with ForwardDiff on the whole right-hand side for KPS4, for a wing whose reference points are
weighted means and have no plate, for two wings, and without wind; when the force on each plate is that of the original
within a relative error of 1e-10 at the same state, after a correction for its approximate exponential function in the
density of the air (1.5e-7); and when all six solvers give the same result.

### Step 3: API and tests (done)

- `run_value` for wings: `aero_force_b`, `aero_moment_b`, `va_b`, `aoa`, `heading`, `course`, `elevation`, `azimuth` and
  `turn_rate`; for stations: `twist`, `area`, `chord` and `y_airf`; for points: `aero_force_b`. Their `force` includes that of
  the plate.
- `set_run_value!` for the `twist` of a station, which is how the kite is steered, and a change of `sam.aero[i].drag_corr`.
  Both act from the next step on, and the multistep methods must not restart.
- Found on the way: segments between two points of stations have no air drag in the original.
- `SysState`: the orientation, `v_app`, `AoA`, `side_slip`, `vel_kite` and the angles of the wing. As in the original, the
  positions get four corners for each plate and one point for each body after the points.
- Copy the tests of `test_plate_aero.jl` (bounded forces, the yaw moment changes its sign with the twist, own polars, a
  change of `drag_corr`), and the part of `test_transform.jl` with the plate wing, without `reposition!`.

Done when these tests pass, with only the changes listed at the start of each file.

### Step 4: Compare the results and the speed (done)

- KPS4 in both packages at a tolerance of 1e-8, with a change of the twist during the run: the positions after 5 s must agree
  within 1e-5 m. If the kite is unstable, small differences grow: then compare over a shorter time.
- A benchmark like `bench_winch.jl`: KPS4 with tethers of 6 and 50 segments, and a wing of 2 × 10 points with a plate each,
  at equal errors, with `FBDF_schur`, `DNordsieckBDF_schur`, `Rodas5P_schur` and the kernel backend of the original.
- The time of the Jacobian with and without plates, then the decision about SIMD.
  Decided: no SIMD, see [docs/bench_kite.md](../docs/bench_kite.md).

Done when systems without a wing are not slower than before, and the table is in `docs/bench_kite.md`.

### Step 5: Example and documentation (done)

- `examples/kite.jl`: KPS4 on its tether, with the winch braked at first, then steered to the left and to the right with the
  twist of its tips. A 3D plot of the kite, and curves of the height, the azimuth and the tether force, with the play button
  of `replay.jl`, and entries in the menu, also for the original.
- README, `CLAUDE.md`, `docs/differences.md`.

## Left out for now

- wings with a rigid body (`RIGID_DYNAMICS`), tubes, and the vortex step method
- stations that twist by their loads, and flaps
- `body_frame_damping`, which needs the velocity of the wing relative to its flight path
- `reposition!`, `find_steady_state!` and `sim!`
- the controllers of the kite: the control unit KCU has a mass here, but no motors

## Risks

- **A kite that does not fly:** KPS4 in the original's test runs for only 1 s. With fixed twist and without a controller, it
  may swing or fall in a longer run. The winch has no torque after `init!`, so the tether reels out freely unless it is
  braked or gets a torque. I would check this with the original at the start of step 4, before writing the benchmark.
- **Small time steps:** the bridle is stiff and the points of the kite are light. The implicit solvers should handle it, but
  the fastest solver can be another one than for the winches.
- **Splines between the points of the table:** the cubic spline for `cl` rises to 1.12 between 20° and 40°, where both values
  of the table are 1.0. The original does the same, so we keep it.
- **An angle of attack of ±180°:** the values of the tables agree there, but the slopes need not. This matters only for wind
  from behind.
