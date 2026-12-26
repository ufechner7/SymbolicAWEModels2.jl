# Support for body_frame_damping

Goal: `body_frame_damping` of points and tethers in a system with a wing, with the API and the physics of
SymbolicAWEModels.jl ("the original", read at commit `492d79b4`). Today it is an error. The V3 kite of V3Kite.jl uses it: its
files have 30 1/s for the 37 points of the wing and the bridle, and its stabilization lowers the damping during the run. The
first test case is `2plate_kite`, with 10 1/s for 8 points, the second one the V3. Systems without this damping must not
become slower.

## Physics of the original

The damping slows down the motion of a point relative to its wing, but not the flight of the kite as a whole. For a point at
`pos` with the velocity `vel`, it subtracts this from the acceleration:

    R * (c .* (R' * (vel - v_frame)))

`c` are the three coefficients [1/s], one for each axis of the wing, and `R` is the rotation matrix of the wing. `v_frame` is
the velocity that the point would have if it moved with the "small-earth frame" of the kite:

    d = pos - origin
    v_frame = origin_vel + spin × d + stretch * d

- `origin` and `origin_vel` belong to the origin of the wing, `origin_idx`.
- With `r = origin - base`, `stretch = (r ⋅ origin_vel) / (r ⋅ r)`: reeling out is not damped.
- `spin` is `(r × origin_vel) / (r ⋅ r)`, the flight over the sphere around the base, plus the turn rate of the kite about
  the tether. That one follows from the angular velocity of the wing and its y-axis. So steady flight and turning are not
  damped, but pitch and roll relative to the tether are.
- `base` is the base point of the transform that moves the wing, or the origin of the world if that has no base point. If no
  transform moves the wing, `spin` and `stretch` are zero.
- It acts per unit mass, like `world_frame_damping`, and is added to that. There is no opposite force on the wing.

Which wing a point belongs to:

1. The wing of a station with this point, else its `wing_idx`.
2. Else, for a free point that sets `body_frame_damping`: the points without a wing that are connected by segments form a
   chain, which ends at fixed points. If the chain touches the points of exactly one wing, it is that wing.
3. Else a damping other than zero is an error.

The `body_frame_damping` of a tether is the value for its inner points that have none themselves.

## Design

### An own part of the kernel

MTK still sees one opaque kernel, and there is no new state. `SpringKernel` gets a type parameter `Frames`, a new struct
`DampingFrames` or `Nothing`. With `Nothing`, the new methods do nothing, as for the pulleys, winches, plates and panels.
`DampingFrames` has:

- for each wing with damped points: the points and factors of the origin and of the two reference directions (`ref_factors`),
  and the base: a point, the origin of the world, or none
- for each damped point: its free node, its wing, and the three coefficients

"Damped" means a free point with a wing and a `body_frame_damping` that is not `nothing`. A zero counts too, so that it can
be raised during a run. The coefficients are three parameters for each damped point, at the end of `p.tunable`. They are not
in `NODE_ROWS`, because then every system would have to carry them.

### The damping is added after the forces

`accelerations` first sums forces and then divides by the masses. The new damping is an acceleration, so it is added after
the division. This also keeps `mass_derivative` correct, which takes the weight and the world-frame damping out of the
accelerations, because they do not depend on the mass. The pulleys and winches must call a version without the new damping.

### Derivatives in two stages

The damping of a point depends on its own position and velocity (6 numbers), and on 18 numbers of its wing: position and
velocity of the origin, the two reference directions, and their rates. If the base is a free point, its position adds three
more. No derivative is written by hand; ForwardDiff differentiates these pieces, and the chain rule combines them:

1. **Frame**, once for each wing: `R`, `spin` and `stretch` from the 18 (or 21) numbers.
2. **Point**, once for each damped point: the velocity relative to the frame from 10 numbers (`d`, `vel - origin_vel`, `spin`,
   `stretch`), and the acceleration from 12 (`R` and this velocity).

Measured with a prototype (Julia 1.14.0-rc1, one thread); all variants agree within 4e-15:

| | time [ns] | for the V3, 38 points [µs] |
| --- | ---: | ---: |
| right-hand side: frame | 88 | 0.09 |
| right-hand side: each point | 7 | 0.27 |
| derivatives of the frame | 1500 | 1.5 |
| derivatives of each point, split as above | 325 | 12.4 |
| derivatives of each point, not split, 25 inputs | 2400 | 91 |
| derivatives of each point, without stages, 24 inputs | 3200 | 122 |

The Jacobian of the V3 takes about 140 µs now, so this adds about 10 %. The times of the point do not yet include adding the
results to the matrix.

The angular velocity of the wing is itself a derivative, by the time. Use `ForwardDiff.derivative` for it, as
`frame_turn_rate` does. With an own tag for the inner dual numbers, the outer ones fail ("Cannot determine ordering").

### New blocks in the Jacobian

Each damped point depends on the free points of the origin and the reference directions: four points, for both kites.
`coupling_entries` adds complete blocks, as `SchurLU` needs them, in both directions. Counted in the present patterns, before
the blocks that the factorization adds:

| kite | block columns | blocks now | with all points of the wing |
| --- | ---: | ---: | ---: |
| 2plate | 17 | 105 | 113 |
| V3 | 50 | 450 | 570 |

`Plan_continuous_aero.md` estimated for the V3 that the factorization then takes 6.6 instead of 5.2 µs, and a solve 1.7
instead of 1.5 µs. So the solvers need no change.

### API

- YAML files and `PointModel`/`TetherModel` need no change: the column is already read.
- `set_run_value!(sam, :points, i, :body_frame_damping, value)`, with a number or three. If the point had `nothing` at
  `init!`, its blocks are missing in the Jacobian: an error that says to set 0 in the definition.
- `run_value(sam, :points, i, :body_frame_damping)` gives the present value, and for the inner points of a tether that of the
  tether.
- New: `set_body_frame_damping(definition, damping[, point_idxs])`, and `set_world_frame_damping` likewise, for use before
  `init!`. V3Kite.jl calls the first one.
- The damping of a tether is looked up for its inner points at each `init!` (`frame_dampings`), and never written into the
  definition. So a later change of the tether in `sam.definition` counts too.

### Files

- `src/frame_damping.jl` (new): `DampingFrames`, the frame, the damping, its derivatives, and the choice of the wing
- `src/kernel.jl`, `src/jacobian.jl`: the new part of the kernel, its parameters and entries
- `src/pulley.jl`, `src/winch.jl`: `mass_derivative` without the new damping
- `src/awe_model.jl`, `src/wing.jl`, `src/run_values.jl`: construction, the check that is an error today, run values
- `src/wing_loads.jl`: `acc_w` of the wing needs the new damping. `transform_base_point` returns 0 both for the origin of the
  world and for no transform; the damping must tell these apart.

## Steps

### Step 1: The frame and the damping as functions

The frame, the damping of a point and the choice of its wing, not yet in the kernel. Tests as in
`test/test_small_earth_frame_damping.jl` of the original:

- no damping of a rigid flight over the sphere, a turn about the tether, and a radial stretch (below 1e-9)
- damping of a single point that moves relative to the wing, on each axis with its own coefficient
- without a transform, only the motion of the origin is not damped
- the wing of a point on a station, with `wing_idx`, on a tether, between two wings, and of no wing

Done when these tests pass, and the damping of all points agrees with the original within 1e-10 (relative) at two moving
states of `2plate_kite`.

State: done, in `src/frame_damping.jl` and `test/test_frame_damping.jl`. The damping of the 14 free points of `2plate_kite`,
those of the tether included, agrees with the original within 1e-10 at two moving states.

### Step 2: Kernel, parameters and Jacobian

Add `DampingFrames` to the kernel, and replace the error in `check_wings` by one for a damped point without a wing, also in a
system without any wing. The tests compare the Jacobian with finite
differences, or with ForwardDiff through the whole kernel, for:

- `2plate_kite` with different coefficients on the three axes
- damped points next to a pulley and on a tether with a winch, whose masses change
- a base that is a free point, and reference points that are fixed

Done when the Jacobian tests pass, all solvers simulate `2plate_kite` with damping, and the accelerations agree with the
original within 1e-10 (relative).

State: done. The change of the accelerations of `2plate_kite` by the damping agrees with the original within 1e-10, and the
Jacobian with ForwardDiff through the whole kernel within 1e-12. The six solvers agree within 1e-6 m after 0.1 s. The damping of
tethers, planned for step 3, works already. The damping needs no memory.

Measured with `SchurLU` (µs, one thread, best of 3000), `V3, 50` with 50 instead of 6 segments of the tether. The blocks include
the diagonal ones of the positions:

| kite | damped points | blocks | right-hand side | Jacobian | factor + solve | solve |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 2plate | none | 110 | 2.20 | 24.2 | 1.41 | 0.35 |
| 2plate | wing | 118 | 2.45 | 28.7 | 1.52 | 0.39 |
| V3 | none | 466 | 10.02 | 115.7 | 7.03 | 1.51 |
| V3 | wing | 586 | 10.52 | 130.8 | 8.71 | 1.78 |
| V3 | wing and tether | 624 | 10.54 | 130.7 | 9.28 | 1.95 |
| V3, 50 | none | 701 | 12.38 | 133.9 | 10.29 | 2.50 |
| V3, 50 | wing and tether | 1211 | 13.21 | 164.3 | 17.40 | 3.82 |

So the damping of the wing of the V3 makes the Jacobian 13 % slower, and long damped tethers are no problem.

### Step 3: Run values and API

`set_run_value!`, `run_value`, the two new functions, the damping of tethers, and `acc_w`. Copy the test "free point naming a
wing is damped in its frame" from `test/test_point.jl` of the original. Change the tests that expect the error of today:
`test_wing.jl`, `test_run_values.jl`, `test_tether_run.jl` and `test_pulley.jl`.

Done when the damping can be changed during a run without a restart of the multistep methods, with the same result as a new
model with that value, and `acc_w` agrees with the original.

State: done. With the damping set before the first step, the motion is that of a new model with this value within 1e-6 m after
0.06 s, for `FBDF`, `Rodas5P_schur` and `DNordsieckBDF_schur`, and the solver does not restart. `acc_w` of a wing with a weighted
origin agrees with the original within 1e-5 at a tolerance of 1e-9, and within about 1e-7 at 1e-11.

### Step 4: Compare the results and the speed

- `2plate_kite` and the V3 with the damping of their files, in both packages at a tolerance of 1e-8: the positions after 1 s
  must agree within 1e-5 m, as they do without damping.
- A benchmark at equal errors with `DNordsieckBDF_schur`, `FBDF_schur`, `Rodas5P_schur` and the kernel backend of the
  original, with and without damping.
- KPS4 and the saddle form as before, to show that they are not slower (within the 2.6 % by which two series differ).

Done when the tables are in `docs/bench_continuous_aero.md`.

State: done, see `docs/bench_continuous_aero.md`. With damping, the positions of both kites agree with the original within 1.4e-7 m
after 1 s, and within 5.3e-6 m after 5 s. At equal errors, this package is 3.3 times faster than the kernel backend for
`2plate_kite`, and 1.6 times for the V3, where the circulation takes two thirds of the time. Systems without damping take the same
number of steps as before and are not slower. `DNordsieckBDF` has no problem with the damping.

### Step 5: Examples, documentation and precompilation

- Do not remove the damping any more in `test/two_plate_kite.jl`, `examples/fly_2plate_kite.jl` and
  `examples/vsm_kite_model.jl`. The reference values of some tests come from states without damping: keep it off there.
- `docs/src/differences.md`, `tutorial_yaml.md`, `aerodynamics.md`, and the README.
- Precompile workload: `2plate_kite` with its damping. Check that the workload of `lib/AWESolvers` still has the same type of
  parameters (`test/test_solver_package.jl`), and measure the precompile time.

Done when the documentation builds and the examples run.

State: done. The workload simulates `2plate_kite` with and without damping, because these are two types of kernels. This makes
precompiling 3.7 s longer than with damping only (29.4 instead of 25.7 s), but saves 2.7 s at the first run of `2plate_kite` without
damping. Setup and first step with `DNordsieckBDF_schur` take 0.6 s and 0.8 s for `2plate_kite` without and with damping, and 2.2
and 2.1 s for the V3. The example `coupled_2plate_kite.jl` flies the same loop as with the original. All steps of this plan are done.

## Risks

- **Large damping makes the system stiffer.** The implicit solvers handle this, but `DNordsieckBDF` may choose other step
  sizes. Step 4 shows it.
- **Many damped tether points** each add blocks to the reference points of the wing. The order of elimination should keep the
  new blocks few, but only the V3 was estimated. Measure a tether of 50 segments in step 2.
- **`1 - span_z^2` in the turn rate** has a lower limit of 1e-3 in the original, so the derivative has a kink when the span
  points along the tether. Keep it: it is far from normal flight.
- **Small differences of the frame:** the original makes the angular velocity antisymmetric, this package does not. This
  should be at the level of rounding; the comparison in step 1 checks it.

## Left out for now

- `angular_damping` and the damping of bodies: they need wings with a rigid body
- points on a body or a tube
- `reposition!` and `update_from_sysstate!`, which V3Kite.jl needs too

## Decisions

1. **A damped point without a wing is an error, also in a system without any wing**, as in the original. Until now, this
   package ignored it there. A value that is silently ignored misleads. Files that work today can then fail, so
   `docs/src/differences.md` must say it.
2. **Raising the damping of a point that had `nothing` at `init!` is an error**, which says to set 0 in the definition. Blocks
   for all points of the wing in every model would make the V3 without damping slower.
