# Port of ContinuousAero

Goal: a wing of points with the vortex step method (VSM), with the API and the physics of `ContinuousAero` in
SymbolicAWEModels.jl ("the original", read at commit `492d79b4`), using VortexStepMethod.jl 6.1. This is the largest
missing part for the V3 kite of V3Kite.jl with its wing of point masses. The first test case is the `2plate_kite` of the
original, the second one the V3. Systems without such a wing must not become slower.

## Physics of the original

- Each spanwise station has a leading and a trailing edge point (LE, TE): a strut. The VSM splits the wing into more
  sections. Each one lies at a fixed share between two struts, plus a fixed offset in the frame of the wing for the
  billowing of the canopy. Two neighboring sections bound a panel.
- After `init!`, and then at the end of each `vsm_interval`-th `next_step!`, the VSM solves the circulation of all panels.
  From it follows the induced velocity at each panel. It is frozen in the frame of the wing until the next solve, and so is
  the weight with which the chords of the two sections are blended (`chord_weight`).
- In between, the forces follow the present state: the axes, chord and width of each panel, the wind at its two sections
  plus the frozen induced velocity, the angle of attack, and `cl`, `cd` and `cm` from the table of the panel. This gives
  the aerodynamic damping between two solves.
- The apparent wind of a strut is 1/4 of that at its LE and 3/4 of that at its TE, each at the height of its point. The
  same holds for the density of the air.
- The force of a panel acts with 75 % on the LE and 25 % on the TE. The pitching moment is a pair of opposite forces on LE
  and TE. Both are shared by the struts with the weights of the sections, and multiplied by `1 + aero_scale_chord`.
- Below an apparent wind of `vsm_min_wind` = 0.5 m/s, the induced velocity is set to zero, without a solve.
- A failed solve is an error, or with `vsm_warn_on_fail` a warning. Then the last induced velocity stays.

## Design

### The solve is outside of the kernel

The solve only changes parameters: three numbers of induced velocity and one `chord_weight` for each panel, 288 for the 72
panels of the V3. So MTK still sees one opaque kernel, and there is no new state. As after a change of the wind, the
multistep methods must not restart; `Rodas5P` gets `derivative_discontinuity!`.

### Sixteen inputs for each panel

The obvious inputs of a panel are the positions and velocities of the four points of two struts, and the two reference
directions of the frame: 30 numbers. This has two drawbacks:

- With the 72 panels and 10 struts of the V3, 8 panels touch three struts, not two. They would need 42 inputs.
- The derivatives take 4.4 µs for each panel, which is more than 300 µs for the V3. (That code still allocated memory, so
  it could be made somewhat faster.)

Instead, all is calculated in the frame of the world, in two stages:

1. **Panel:** the force and the moment pair, 6 numbers, from 16 inputs: three corners relative to the first LE (9), the
   mean apparent wind with the induced velocity (3), the spanwise direction of the wing (3), and the density (1).
   ForwardDiff differentiates it.
2. **Inputs of the panel:** sums over the points with fixed weights, plus three vectors that are fixed in the frame of the
   wing and turn with it: the billow offsets, the induced velocity and the spanwise direction. ForwardDiff differentiates
   the turning by the two reference directions, and the wind and the density at each point by its height.

The chain rule combines the two; no derivative is written by hand. The first stage uses the functions of
VortexStepMethod.jl (`panel_axes`, `panel_inflow`, `panel_force_directions`, `dynamic_pressure`, `panel_loads`,
`panel_couple_force`), as the original does, so the physics is not copied.

Measured for one panel of the V3, stage 1 only (Julia 1.14.0-rc1, one thread, without `Lanes`):

| | force [µs] | derivatives [µs] | derivatives, 72 panels [µs] |
| --- | ---: | ---: | ---: |
| 30 inputs, one stage | 0.18 | 4.37 | 315 |
| 16 inputs, `calculate_cl` etc. of the VSM | 0.11 | 0.91 | 65 |
| 16 inputs, own table | 0.10 | 0.75 | 54 |

### The Jacobian gets few new blocks

Each point of a strut depends on the points of the neighboring struts and on the reference points of the frame. Measured
with the pattern of the V3 (43 free points, 50 block columns with the pulleys and the winch) and the present `SchurLU`:

| pattern | blocks | factor [µs] | solve [µs] |
| --- | ---: | ---: | ---: |
| without aerodynamics | 466 | 4.2 | 1.2 |
| with neighboring struts | 466 | 4.2 | 1.3 |
| with the reference points too | 528 | 5.2 | 1.5 |
| with `body_frame_damping` of all points (not in this plan) | 654 | 6.6 | 1.7 |

So `SchurLU` needs no change. The panels that touch three struts are not in this measurement: they connect struts that
are two apart, which adds a few more blocks. The derivatives of the panels take the most time of a Jacobian, not the
factorization.

### The solve of the circulation

For the V3, one solve from the last circulation took 3.8 ms after a change of the angle of attack by about 0.8°, and 0.5 ms
without a change. Updating the panels took 0.04 ms. With a solve every 5 steps, that is up to about 0.8 ms for each step,
probably more than the time of our solver. It is the same in the original, so the advantage over it will be smaller than
for KPS4.

### Own tables for the coefficients

The kernel must not hold the panels of the VSM: they change at each solve, and models with equal kernels can share the
generated function. So `init!` copies the table of each panel into an own type, linear between the points as in the VSM,
also outside of the table and with `alpha_window`. Only the type `POLAR_VECTORS` is supported at first; others are an error.

### VortexStepMethod.jl becomes a dependency

It adds 0.3 s to the time to load the package (1.2 s in the environment of the original). An extension would avoid this for
systems without such a wing, but then a script would need `using VortexStepMethod`, which the original does not. Decision: a normal dependency. Its `Wing`
has the same name as that of KiteGeometry.jl, so import the module only, not its names.

### Files

- `src/panels.jl`: the struct for the kernel, `nothing` without such a wing, stage 1 and 2, and the derivatives.
- `src/vsm.jl`: the engine (wing, solver, mapping of points to sections) and the refresh of the frozen values.
- `SpringKernel` gets one more type parameter, and `parameter_values` a matrix `PANEL_ROWS` × panels at the end.

## Steps

### Step 1: The wing and its geometry, without forces

- The dependency, the manifests with `bin/update_default_manifests`, and the load time before and after.
- `ContinuousAero`, `VSMEngine` and the option `vsm_set` of `SymbolicAWEModel`, by default from `vsm_settings` of the project
  file. The `aero_mode` names `continuous` and `continuous_aero`.
- `sam.aero[w].vsm_wing`, `vsm_aero` and `vsm_solver`, which V3Kite.jl reads.
- From the original: `create_vsm_wing`, `build_vsm_solver`, `identify_wing_segments`, `check_span_order`,
  `match_aero_sections_to_structure!`, `build_section_interp`.
- Accept `canopy_faces`: the sources of the original do not use them.
- Errors, never ignored: another distribution than `BILLOWING`, stations with other than two points, `flow_curvature`, and
  the unsteady corrections (`wagner`, `apparent_mass`). `aero_scale_chord` is read but ignored today: with other
  models than `ContinuousAero` it becomes an error too.

State: done, with VortexStepMethod.jl 6.1.0. `2plate_kite` agrees with the original within 1e-12, see
`test/test_vsm_wing.jl`. The V3 of V3Kite.jl PR #87 (commit `801efcf`, `system_psm.yaml`, 72 panels, 10 struts, without
`body_frame_damping`) agrees within 2e-14 in its sections, weights, offsets and panels, and `cl`, `cd` and `cm` of all
panels are the same. The V3 is not in the tests. The time to load the package grew from 2.89 s to 3.23 s (Julia
1.14.0-rc1).

Done when both test kites give the same sections, weights and offsets as the original, within 1e-12.

### Step 2: The circulation

- `refresh_aero!`: the present points into the VSM, the wind of each panel, the density at the height of the wing, the
  solve from the last circulation, then the induced velocity and the `chord_weight` into the parameters.
- Call it in `init!` and in `next_step!`. The options `vsm_interval` (0: never), `vsm_min_wind` and `vsm_warn_on_fail`, and
  `remake_vsm` of `init!`.

State: done. After two solves at two moved states, circulation, induced velocity and
`chord_weight` agree with the original within a relative error of 2e-13, for `2plate_kite` (`test/test_circulation.jl`) and
for the V3 (not in the tests).

Done when, at the same state, circulation and induced velocity are those of the original within a relative error of 1e-8.
Both use the same solver, so larger differences mean different inputs.

### Step 3: Panels in the kernel and in the Jacobian

- The own tables, stage 1 and 2, the parameters, the entries of the pattern in complete 3 × 3 blocks, the derivatives.
- Panels that touch three struts, fixed points as LE, TE or reference points, and no wind.

Done when:

- the own tables agree with `calculate_cl`, `calculate_cd` and `calculate_cm` within 1e-12, also outside of the table;
- right after a solve, the forces of the panels are those of the VSM itself;
- the force on each point is that of the original within a relative error of 1e-8, at a moving and turning state, after the
  correction for its approximate density of the air (see `Plan_plate_wing.md`);
- the Jacobian agrees with ForwardDiff on the whole right-hand side;
- all six solvers give the same result, and neither the right-hand side nor the Jacobian allocates memory.

State: done, see `test/test_panels.jl`. The own tables agree within 1e-12. The forces on the points agree with the original
within 1e-9, for `2plate_kite` and for the V3 (`test/test_v3_kite.jl`), at two moving states. The Jacobian agrees with
ForwardDiff within 1e-12, and the six solvers within 2e-6 m after 0.5 s. Two things are different from the plan:

- Right after a solve, the forces are those of the VSM only while the wing has its initial shape, and with the density at its
  origin. After a deformation, the VSM calculates the billowing again, but the panels keep their offsets, as in the original.
- The derivatives of the panels allocate nothing. The right-hand side allocated its result before, and now also a small vector
  for the wind at the struts (672 bytes for the V3). The rest of the Jacobian allocates for pulleys and winches, as before.

For the V3 with 72 panels (Julia 1.14.0-rc1, one thread), the panels take 85 µs of 135 µs for a Jacobian, and 8 µs of
12 µs for a right-hand side.

### Step 4: API and logs

- `run_value`: `aero_force_b` of points and wings, `aero_moment_b` and `aoa` for these wings, `is_wing_node` of points and
  `station_idxs` of wings. The `force` of a point includes that of the panels.
- `SysState`: `gamma_distribution`, and four corners for each panel after the points, as in the original.
- Any change of the state or of parameters must also reach `sam.loads`; so must a refresh.
- Copy the tests of `test_continuous_aero.jl`, and those of `ContinuousAero` in `test_continuous_modes.jl` and
  `test_aero_modes.jl`, into new files, because they are slow.

Done when these tests pass, with only the changes listed at the start of each file.

State: done. All fields of the `SysState` agree with the original within the accuracy of its Float32 numbers, for `2plate_kite`
and for the V3 (not in the tests), at two moving states. The `aoa` is the same formula as for plates. The copied tests build
a new model for each pose, because `place!` of a model is not supported, and leave out what has no counterpart here.

### Step 5: Compare the results and the speed

- `2plate_kite` in both packages at a tolerance of 1e-8, with the same `vsm_interval`: the positions after 1 s must agree
  within 1e-5 m. If small differences grow, compare over a shorter time.
- The V3 with 72 panels, in both packages with `body_frame_damping` set to zero.
- A benchmark at equal errors with `DNordsieckBDF_schur`, `FBDF_schur`, `Rodas5P_schur` and the kernel backend of the
  original. Report the time of the VSM solves and that of the rest separately. KPS4 and the saddle form as before, to
  show that they are not slower.
- Then decide about `Lanes` for the derivatives of the panels. The own tables make this possible.

Done when the table is in `docs/bench_continuous_aero.md`.

State: done. After 1 s, the positions agree with the original within 2.6e-7 m for `2plate_kite` and 5.7e-6 m for the V3, which
is stable for 5 s without `body_frame_damping`. At equal errors, `DNordsieckBDF_schur` is 3.9 and 2.2 times faster than the
kernel backend of the original. The errors do not grow without a restart after each solve; a restart makes them larger for the
V3. Decided: no `Lanes` for the panels, because they take only 7 % of the time of `DNordsieckBDF_schur`.

### Step 6: Documentation and precompilation

- `docs/src/differences.md`, README, `CLAUDE.md`.
- Precompile workload: measure first if a small wing with panels is worth its time.

State: done. The workload simulates `2plate_kite`, which has the same combination of parts as the V3. Precompiling takes 11 s
longer, 43 instead of 32 s. Setup and first run with `DNordsieckBDF_schur` take 3.3 instead of 15.7 s for `2plate_kite`, and
9.1 instead of 17.7 s for the V3. KPS4 and a pulley are not slower. All steps of this plan are done.

## Risks

- **Different sections:** if the order or the frame of the sections differs, all later results are wrong. This is why
  step 1 ends with a comparison.
- **Kinks in the tables:** the coefficients are linear between the points, so their derivatives jump. This can cost steps
  at small tolerances. The original has the same, so do not smooth them.
- **A jump at each solve:** the forces jump with the induced velocity. With DNordsieckBDF, check that the error does not
  grow when it does not restart; until now this was only tested for a change of the wind.
- **The V3 may be unstable without `body_frame_damping`:** then compare it at single states only, and do the damping before
  the longer runs.

## Left out for now

- `body_frame_damping`, `reposition!` and `update_from_sysstate!`: V3Kite.jl needs them too, but they are independent of
  this plan
- `AeroDirect`, `AeroPressure`, `AeroLinearized`, wings with a rigid body, and flaps
- `flow_curvature`, the Wagner lag and the apparent mass, which are all off by default

## Decisions

1. VortexStepMethod.jl is a normal dependency, with the compat `~6.1` as long as the original uses 6.1.0: version 6.3.1 places
   the sections differently between the struts, which changes the weights and offsets. When the original updates, lift this
   and generate the reference values in `test/test_vsm_wing.jl`, `test_circulation.jl`, `test_panels.jl` and `test_v3_kite.jl`
   again.
2. `2plate_kite` is copied into `test/data`. The V3 was first read from a V3Kite.jl folder only, for the comparison and the
   benchmark. Changed after the review: its files are in `test/data/v3_kite` too, so that the CI compares its forces with those
   of the original. The benchmark still reads the folder in `V3_DATA`.
