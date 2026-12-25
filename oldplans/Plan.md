# Improve benchmarks

Goal: compare the solvers on the saddle form for the grid sizes g = 4, 10 and 20, and run the
simulation, the benchmark and a 3D plot from a menu.

## Step 1: Meshes for g = 10 and 20

`data/saddle_form` has meshes for g = 3, 4 and 5 only.

- Port the generator `mesh(g)` from `saddle/mesh.jl` in mtk-casadi-bench.
- Write the meshes as YAML files, `saddle_gridsize10.yaml` and `saddle_gridsize20.yaml`, with the
  `params` of the existing files. `load_model` and the mesh lookup of `bin/bench` stay unchanged.

Done when:

- the generated meshes for g = 3, 4 and 5 match the existing files: nodes, fixed nodes and springs
- a test simulates g = 20

## Step 2: Benchmark problem in bin/bench

The normal settings give every spring a rest length of 0.01 m, far below its start length. This
makes the problem very stiff: at g = 10 and 20 the solvers take 450 to 1505 steps, with a tolerance
of only 0.01. `load_model(...; bench = true)` is the cleaner comparison: pre-stretched springs and
tolerances of 1e-6, with 44 to 131 steps, and no stops at the samples. It is also the problem of the
benchmarks in mtk-casadi-bench, so the results can be compared.

- Add an option to `bin/bench`, the environment variable `PROBLEM`, `normal` or `bench`, that
  selects `bench = true`. The default stays as it is, `normal`.
- State in the saved table which problem was used.

Done when `bin/bench` runs g = 4, 10 and 20 with all four solvers on the benchmark problem.

## Step 3: Menu

Add `examples/menu.jl`, a text mode menu with `REPL.TerminalMenus`. `bin/run_julia` already
defines `menu()` if this file exists. The entries:

- `sim_saddle`: run a single simulation and print the report
- `bench_saddle`: run `bin/bench` for g = 4, 10 and 20 with the solvers `fbdf`, `fbdf_schur`,
  `rodas5p` and `rodas5p_schur` on the benchmark problem. Call the script, do not time inside the
  session: it uses a new process per case, one thread and one core.
- `show_bench_table`: show the newest result table in `output/bench`, or a message if there is none
  (the folder is not in git)
- `quit`

## Step 4: 3D plot

Add the menu entry `plot_saddle`: plot the net at the end of the simulation in 3D with GLMakie,
with the fixed nodes marked. It uses the last result of `sim_saddle`, or runs the simulation if
there is none. An animation is not part of this plan.

- Add GLMakie to `examples/Project.toml` only, not to the package.
- Load GLMakie only when `plot_saddle` is chosen, so that the other entries start fast.
- The workspace shares its manifests: update both `.default` files with
  `bin/update_default_manifests`, and check that GLMakie works on Julia 1.14 (a release candidate).

## Done when

- all menu entries work on Julia 1.13 and 1.14
- the tests pass in CI on both versions
- the README describes the menu and the new option of `bin/bench`
