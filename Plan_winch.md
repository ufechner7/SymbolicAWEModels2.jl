# Tethers and winches

Goal: simulate systems with tethers and torque-controlled winches, with the API and the physics of SymbolicAWEModels.jl
("the original", read at commit `492d79b4`), as fast as the present systems of points, segments and pulleys.

## Physics of the original

- A tether is a list of segments. Each of its `n` segments has the rest length `tether_len / n`. Its stiffness, damping
  and mass follow the present rest length, and its damper acts on the extension, so it needs the rate of the rest length.
- Without a winch, `tether_len` is a parameter. With a winch, `D(tether_len) = winch_vel`, or 0 if it is braked.
- The winch force is the length of the sum of the spring forces of the tether segments at the winch point.
- `TorqueWinch`: `acc = ratio * (set_value + ratio * force - friction) / inertia_total`, with
  `ratio = drum_radius / gear_ratio`, and Coulomb and viscous friction. With `brake` or `speed_controlled`, `acc = 0`.

## Design

### One state per winch, not one per tether

All tethers of a winch get longer at the same rate. So one length is enough: `x`, the tether reeled out since `init!`,
with the rate `v`. Then `tether_len = start length + x`, and the start length is a parameter.

This has the form of a node, position and velocity, as the pulleys have: one further column (`x, 0, 0`) after those of the
nodes and the pulleys, and the same column of the velocities. So the state order, `DNordsieckBDF` and MTK need no special case.

### `SchurLU` needs no change

I had expected this to be the main risk, because `x` and `v` act on all nodes of the tether. Measured with matrices of
this structure, with the present `SchurLU` (Ryzen 9 7950X, best of 2000):

| nodes of the tether | winches | factor [µs] | solve [µs] |
|---:|---:|---:|---:|
| 20 | 0 | 0.75 | 0.31 |
| 20 | 1 | 0.89 | 0.39 |
| 20 | 3 | 1.47 | 0.59 |
| 200 | 0 | 7.7 | 3.3 |
| 200 | 1 | 9.2 | 4.0 |

In this test, each winch acts on all nodes. The order of elimination keeps the matrix sparse: the cost stays proportional
to the number of nodes, and one winch adds about 20 %. For comparison, the Jacobian of a line of 20 nodes takes 2.5 µs.

### Kernel

- The forces of a segment on a winch are `leg_forces` of `pulley.jl`, with the rest length `own rest length + x / n` and
  the rate `v / n`. Move this function to a common place.
- The loop over the springs skips these segments (`is_leg`), as it does with those of the pulleys.
- `live_nodes`: the masses of the nodes follow the length, as with the pulleys.
- New parameters: a matrix with a column for each winch, with `set_value`, `brake`, `speed_controlled`, `gear_ratio`,
  `drum_radius`, `coulomb_friction`, `viscous_coefficient`, `inertia_total` and `friction_epsilon`.

### Jacobian

All derivatives come from ForwardDiff, none by hand:

- of the six forces of a segment by the positions and velocities of its ends and by `x` and `v` (6 × 14)
- of the acceleration of the winch by the spring forces at the drum, `x` and `v`
- of the masses by `x`, as `add_rope_mass_derivatives!` does for the pulleys

The pattern gets complete blocks of 3 × 3 numbers for the winch with each node of its tethers. First without SIMD,
because that is simpler to check. A long tether then loses the speed of `Lanes`, so step 4 measures it.

## Steps

### Step 1: Tethers without a winch (done)

No new state, and no change of the kernel: the length only sets the rest lengths, stiffnesses, dampings and masses of the
segments, which are parameters already.

- Allow `tethers` in `check_supported` and `system_definition`. KiteGeometry already places tethers
  (`init_stretched_length`, `init_tether_force`, `init_stretch_frac`) and makes their segments.
- `run_value` for `len` and the stretched length (the original has no mean force there); `set_run_value!` for `len`; `set_unstretched_length!`.
- `l_tether` in `SysState`.
- Errors: a segment in two tethers, or in a tether and a pulley.

Done when the test "Tether without winch" of the original passes, and a change of `len` during a run gives the same
result as setting the rest length of each segment.

### Step 2: Winch in the kernel and the Jacobian (done)

- `WinchModel` with the columns of the original, registered as `sam_winch`; missing values come from the settings.
- Kernel, parameters and Jacobian as above. The brake keeps the speed for the release, as the pulleys do (`held_speeds`).
- Errors, never ignored: a winch point that is not fixed, a tether on two winches, a pulley in a tether on a winch, other
  `dynamics` than `TorqueWinch`, a tether that is reeled in to a length of zero or less.

Done when the Jacobian agrees with ForwardDiff on the whole right-hand side, for one winch with one and with two tethers,
two winches, and a winch together with a pulley; and when all six solvers give the same result.

### Step 3: API and tests (done)

- `next_step!(sam; set_values)`; `nothing` keeps the last ones. The multistep methods must not restart after a change.
- `run_value` and `set_run_value!` for winches. A new `vel` is a jump of the state, so the solver restarts.
- `winch_force`, `calc_steady_torque` and `unstretched_length`.
- `v_reelout`, `winch_force`, `set_torque`, `winch_acc` and `winch_friction` in `SysState`.
- Copy the tests of `test_tether_winch.jl`: brake, inertia, Coulomb and viscous friction, steady stretch, steady torque,
  tether made of `n` segments, `set_unstretched_length!`. And those of `test_tether_init.jl` without wings and bodies.

Done when these tests pass, with only the changes listed at the start of each file.

### Step 4: Compare the results and the speed (done)

The results are in `docs/bench_winch.md`. The segments on a winch use SIMD now: the Jacobian of a tether of 100 segments
takes 33 µs instead of 84 µs, against 13 µs without a winch.

- The same system in both packages, at a tolerance of 1e-8: positions, tether length and winch speed must agree.
- A benchmark like `bench_pulley.jl`: 1 and 3 winches, tethers of 20 and 100 segments, at equal errors.
- Then decide about SIMD for the segments on a winch: `force_derivatives` with 14 inputs instead of 12.

Done when systems without a winch are not slower than before, and the table is in `docs/`.

### Step 5: Example and documentation (done)

- `examples/winch.jl`: a mass on a tether, reeled out and in with a torque, then braked. A plot with the play button
  of `replay.jl`, and entries in the menu.
- README, `CLAUDE.md`, `docs/differences.md`.

## Left out for now

- `CascadedLengthWinch` and winch models of the user (`winch_component`)
- a winch on a moving point, and a pulley in a tether on a winch
- `sim!`, `sim_reposition!` and `linearize!`

## Risks

- **Fast winches:** a small `inertia_total` with a stiff tether makes the problem stiff. The implicit solvers should
  handle it, but the number of steps can grow.
- **Large changes of the length:** the number of segments stays the same, so a tether that gets much longer has long
  segments. The original has the same limit.
