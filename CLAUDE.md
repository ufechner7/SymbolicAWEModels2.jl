# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

SymbolicAWEModels2 is a Julia package (1.13 and 1.14) that simulates nets of point masses and springs with ModelingToolkit (MTK). It is at an early stage: wings have no aerodynamic forces yet, see `Plan_plate_wing.md`. The complete package is SymbolicAWEModels.jl, whose YAML file format is used here. The API shall stay compatible with SymbolicAWEModels.jl. Record each difference in `docs/differences.md`. Reference results in the tests come from the repository mtk-casadi-bench.

## Commands

```bash
bin/install                                  # install the versions of Manifest-vX.Y.toml.default
bin/run_julia                                # interactive session with Revise; menu() opens the examples menu
julia --project test/runtests.jl             # all tests, in parallel; --jobs=N sets the number of processes
julia --project test/runtests.jl test_wind   # only the test files whose names start with test_wind
julia --project test/test_gui_settings.jl    # one test file in this process; there is no filter for single testsets
bin/jetls                                    # static check of src/, needs bin/install_jetls
bin/bench --help                             # benchmark; set with GRID, SOLVER, PROBLEM, REPEATS
bin/precompile_time                          # time to precompile the package, without its dependencies
julia bin/saddle_mesh.jl 40                  # write the mesh file for another grid size
bin/run_julia examples/saddle_form.jl [file.yaml] [solver] [bench]
```

In a session, use `include("test/runtests.jl")`. It runs each file `test/test_*.jl` in a process of its own (ParallelTestRunner.jl), so the files must not depend on each other. A long file limits the speed: put new slow tests into a new file. `test/saddle_setup.jl` has what the tests of the saddle form share. The scripts in `test/` and `examples/` activate their own environment. End each test script with `nothing`, so that `include` does not print the test set.

## Dependencies

`examples` and `test` are workspace projects of the root `Project.toml`, so all share one manifest per Julia version. `Manifest-vX.Y.toml` is ignored by git; only the `.default` copies are committed, and CI installs from them. After changing a dependency, update both with `bin/update_default_manifests`, which runs the tests and commits them. GLMakie belongs in `examples/Project.toml` only.

## Architecture

`load_authoring` or `system_definition` → `SymbolicAWEModel` (`awe_model.jl`) → `init!`, which builds the `SpringKernel` (`kernel.jl`) and calls `build_problem` (`problem.jl`) → `next_step!`

- **Opaque kernel:** MTK sees only two array equations, `D(position) ~ velocity` and `D(velocity) ~ kernel(position, velocity, wind, gravity)`. `SpringKernel` (`kernel.jl`) is a callable struct, registered with `@register_array_symbolic`, that loops over the springs. New physics goes into `spring_forces` or the kernel's loop, not into symbolic equations.
- **API of SymbolicAWEModels.jl (`awe_model.jl`, `run_values.jl`, `sys_state.jl`, `point_model.jl`):** `load_authoring` (from KiteGeometry.jl) → `SymbolicAWEModel(set, definition)` → `init!` → `next_step!` → `run_value` / `set_run_value!` (`run_values.jl`), `SysState` and `Logger` (`sys_state.jl`). Only points, segments, pulleys, tethers, winches and wings of points so far: anything else in the definition must be an error, not ignored. `PointModel` must keep the columns of the original. It uses the same kernel, with `PointDrag` for the drag of the nodes themselves, whose derivatives `add_point_drag_derivatives!` adds to the Jacobian. The wind profile (`WindProfile`, `wind_factor`) is a part of `PointDrag`, so a change of it needs a new `init!`. For the law 6 (`jet_profile.jl`) the wind parameter is only a direction of length 1, because the speed comes from the fit; the springs still have the same wind at all heights. `test/test_point.jl` is copied from SymbolicAWEModels.jl, and `test/test_pulley.jl` adapted from there.
- **Pulleys (`pulley.jl`):** each one is a further column of the positions after the free nodes: the length of rope in its first segment, then two zeros; its rate is the same column of the velocities. So the state order and the solvers need no special case. The kernel's loop skips the segments of a pulley (`is_leg`), and `pulley_rates` calculates both of them and the rope. ForwardDiff differentiates it, 13 × 26, for the Jacobian. The masses of the nodes depend on the state here (`live_nodes`), which `add_rope_mass_derivatives!` adds.
- **Winches (`winch.jl`):** each one is a further column after the pulleys, in the same way: the length reeled out since the start, and its speed. All tethers of a winch share it, so `tether length = start length + reeled-out length`; the parameters of the segments have the start length (`start_length`). `reel_forces` calculates one segment, differentiated by 14 inputs, and `winch_rates` the motor. The Jacobian does the forces on the nodes with `Lanes` (`add_reel_derivatives!`), and only the segments at the drum one by one. `reeled_nodes` adds the mass of the reeled-out tether. The functions `rope_state`, `shown_speed` and `hold_rope!` serve pulleys and winches: winch `w` has the index `length(pulleys) + w` there.
- **Wings (`wing.jl`):** a wing has no state: its frame (`wing_pose`) follows from its reference points, and its row in `bodies` only names it. `sam.aero` has the aerodynamic model of each wing.
- **Parameters:** the wind and gravity, and the values of the nodes (total mass, damping, drag area), segments, pulleys and winches (`parameter_values`, `kernel_parameters`). `next_step!` changes the first two and `cd_tether`, `set_run_value!` the others. After a change of a parameter the multistep methods must not restart; after a jump of the state (`pos_w`, `vel_w`) every solver must (`restart!`). Never change a kernel instead: models with equal kernels can share the generated function. The length of a tether only sets the parameters of its segments and points (`set_tether_length!`). What the loads for `SysState` depend on is kept in `sam.loads`: a new way to change a parameter must set it to `nothing`.
- **Law of a spring:** `spring_forces` gets the `constant_columns` of a spring from its `SegmentLaw` (softer in compression, own diameter, wind profile). The law must also work with `Lanes` and dual numbers of them, so without branches on values and powers: see `one_if_positive` and `at_least_one` in `lanes.jl`.
- **`3f-2` is a `Float32` literal in Julia:** write `3 * f - 2`, or `3f - 2` with spaces.
- **Wind:** it is constant during a `next_step!`. FBDF must not restart there: its first step has order 1, and the error grew 30 times. The gusts of the examples are in `examples/wind.jl` and again in `casadi/saddle_form.py`.
- **State order:** the positions of all free nodes (three each) and of the pulleys and winches (three each, see above), then their velocities. The Jacobian, `SchurLU` and `SchurKLU` rely on it, and `spring_system` checks it. Fixed nodes are not states: `mesh.free[i]` is the index of node `i` among the free nodes, or 0 if it is fixed.
- **Jacobian (`jacobian.jl`):** ForwardDiff differentiates `spring_forces` for each spring (6 × 12), four springs at once (SIMD) with the number type `Lanes` (`lanes.jl`), and the blocks are added to a sparse pattern planned once. So a force between the two ends of a spring needs no change here, but a term outside `spring_forces`, such as the world-frame damping, must be added by hand. `spring_forces` must not branch on a value, and may need more operations defined for `Lanes`; use its helpers `map3`, `dot3` and `scaled`, because Julia does not inline those of StaticArrays for dual numbers. A test compares the result with ForwardDiff on the whole right-hand side.
- **Solvers:** `fbdf`, `rodas5p`, `dnordsieckbdf`, and each with `_schur`. DNordsieckBDF solves only implicit problems, so for it `build_problem` returns a `DAEProblem`; at the same tolerance its error is about 7 times that of FBDF. The `_schur` solvers use `SchurLU` (`schur_lu.jl`): it eliminates the positions, and factors the rest, half the size, with blocks of 3 × 3 numbers for each pair of nodes. The Jacobian must store these blocks completely, also their zeros. Keep closures and `map` out of its inner loops: they are not inlined, and make it four times as slow. `SchurKLU` (`schur_klu.jl`) does the same with KLU; no solver name uses it, but the tests compare the two. For Rodas5P, `step_options` sets `resume_dt_after_tstop = true` and an I controller (`step_controller`): it needs fewer steps, but with the I controller a smaller tolerance for the same error. The list of names is repeated in `build_solver`, `bin/bench` and `examples/menu.jl`.
- **Precompile workload (`precompile_workload.jl`):** simulates the hanging line with the API of SymbolicAWEModels.jl and only the solver `dnordsieckbdf_schur` while the package is precompiled, to keep that short. Without it the first simulation takes about 10 s longer. Add a new part of the API there only if its first use compiles for long: pulleys are left out on purpose.
- **KiteUtils is a dependency of the package, not only of the examples:** it loads Arrow, which invalidates the compiled solver code. Loaded after the first simulation, the next one compiles for 7 s. `write_log` (`log.jl`) does not use `Logger`, whose type depends on the number of nodes.
- **`keep_stored_zeros!`** changes internals of LinearSolve to work around its issue 1596. Check it when LinearSolve is updated.

### Two problem settings

- **Normal:** the values in `data/saddle_form`. `system.yaml` names the settings and the mesh file. With `prestretch: false` the rest length is 0.01 m, which makes the problem very stiff. Rounding then changes the solver's steps, so tests compare step counts only for the pre-stretched problem.
- **`bench = true`** (of `saddle_model` in `examples/saddle_model.jl`)**:** the problem of mtk-casadi-bench: pre-stretched, springs without drag and mass, tolerances of 1e-6.

## Examples and menu

- `examples/saddle_form.jl` takes its defaults from `data/gui.yml` (solver, grid, prestretch, tolerance, runs), not from `system.yaml` and `settings.yaml`. The file is ignored by git and created from `data/gui.yml.default`; settings it lacks are added from there. `gui_settings.jl` edits it as text to keep the comments.
- `examples/hanging_line.jl` shows the API of SymbolicAWEModels.jl with points and segments, from `data/hanging_line`. It does not use `data/gui.yml`. `plot_hanging_line.jl` plots its log; the length of its phases must stay equal, or change both.
- `examples/pulley.jl` is the example of SymbolicAWEModels.jl, with its settings in `data/pulley`. Keep the system the same as there. `plot_pulley.jl` relies on the order of its points and segments, and `plot_winch.jl` on that of the points in `winch.jl`.
- All examples use the API of SymbolicAWEModels.jl. `examples/saddle_form.jl` and `saddle_errors.jl` build the saddle form from points and segments with `saddle_model.jl`, and simulate it with `step_saddle.jl`. `saddle_form_saw.jl` includes `step_saddle.jl` too, and runs in the project of SymbolicAWEModels.jl: that file must work with both packages. So must `fly_winch.jl`, the simulation of `winch.jl` and `winch_saw.jl`. `bin/bench` and the tests of the saddle form use these files too.
- With the argument `bench`, `saddle_form.jl` stops at each sample. `bin/bench` does not, so it takes fewer steps.
- `select_grid` lists every `saddle_gridsize<g>.yaml` in `data/saddle_form`.
- Do not load GLMakie in the session that simulates: it invalidates MTK's compiled code, and the next `build_problem` takes about 30 s. `plot_saddle` therefore runs in a new process and reads the newest KiteUtils log in `output/`, which `saddle_form.jl` or `saddle_form_saw.jl` writes (`src/log.jl`).
- `casadi/saddle_form.py` is the same model in Python. A change of the spring law in `kernel.jl` or of `saddle_model.jl` must be made there too. `casadi/symawe_casadi` is copied code: do not edit it.
- `bench_all` compares the packages; `examples/bench_all.jl` reads the numbers from what the simulation scripts print, so keep the format of their reports in step with `result_row` there.
- Always include `DNordsieckBDF_schur` in a benchmark, and in the summary of its results.
- `bench_pulley.jl` and `bench_winch.jl` run `system_speed.jl` in new processes, by `bench_systems.jl`, with this package and in the project of SymbolicAWEModels.jl: that file must work with both packages.
- `bench_saddle` calls `bin/bench`, which uses a new process, one thread and one core for each case. Do not time solvers inside the menu session.
