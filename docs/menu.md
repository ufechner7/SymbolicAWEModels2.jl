# The examples menu

In a session of `bin/run_julia`, `menu()` opens a menu to simulate, benchmark and plot the examples.

## Settings

The selection is stored in `data/gui.yml`, which is created from `data/gui.yml.default` and ignored by git.
`examples/saddle_form.jl` uses it too, unless you pass a mesh file and solver. `reset_defaults` sets all settings back.

| Entry | Setting | Meaning |
|---|---|---|
| `select_solver` | `solver` | the solver of `sim_saddle`, `sim_winch`, `sim_kite`, `sim_2plate_kite` and `sim_reposition`, also of those with `_clean` |
| `select_grid` | `grid` | the grid size of the net |
| `select_prestretch` | `prestretch` | pre-stretched springs or not; replaces the value in the mesh file |
| `select_dyneema` | `dyneema` | springs of Dyneema, see below |
| `select_wind` | `v_wind` | mean speed of a gusty wind [m/s], 0 for none |
| `select_wind_interval` | `wind_interval` | time between two changes of the wind [s] |
| `select_tolerance` | `tolerance` | absolute and relative tolerance of the solver |
| `select_saw_tolerance` | `saw_tolerance` | tolerance of `sim_saw`, or `same` as `tolerance` |
| `select_casadi_tolerance` | `casadi_tolerance` | tolerance of `sim_casadi`, or `same` as `tolerance` |
| `select_runs` | `runs` | number of runs; the best time is reported |

- **Dyneema:** the springs get the stiffness, damping and diameter of the tether of
  [KiteModels.jl](https://github.com/OpenSourceAWE/KiteModels.jl), from `data/saddle_form/dyneema.yaml`: 29 000 times the
  stiffness of the mesh file. They are always pre-stretched, whatever `prestretch` says.
- **Wind:** it acts on the springs in all three packages, and is the same at all heights. The solvers stop at each change
  and at each sample, every 0.05 s.

## Simulations

| Entry | Simulates | Log in `output/` |
|---|---|---|
| `sim_saddle` | the saddle form with this package | `saddle_form.arrow` |
| `sim_saw` | the same with SymbolicAWEModels.jl, always with its kernel backend and FBDF | `saddle_form_saw.arrow` |
| `sim_casadi` | the same with [CasADi](https://web.casadi.org) from Python, always with Rodas5P | `saddle_form_casadi.arrow` |
| `sim_hanging_line` | a lamp on a line, with its own settings | `hanging_line.arrow` |
| `sim_pulley` | a pulley on a rope, with its own settings | `pulley.arrow` |
| `sim_winch` | a mass that a winch lowers and lifts, with the selected solver and otherwise its own settings | `winch.arrow` |
| `sim_winch_saw_clean` | the same with SymbolicAWEModels.jl, always with its kernel backend and FBDF, without caches | `winch_saw.arrow` |
| `sim_kite` | the four-point kite KPS4, steered to both sides, with the selected solver and otherwise its own settings | `kite.arrow` |
| `sim_kite_saw_clean` | the same with SymbolicAWEModels.jl, always with its kernel backend and FBDF, without caches | `kite_saw.arrow` |
| `sim_2plate_kite` | a kite with two plates and `ContinuousAero`, steered to one side, with the selected solver and otherwise its own settings | `2plate_kite.arrow` |
| `sim_2plate_saw_clean` | the same with SymbolicAWEModels.jl, always with its kernel backend and FBDF, without caches | `2plate_kite_saw.arrow` |
| `sim_reposition` | the kite with two plates, turned to several places in the sky with `reposition!`, with the selected solver | `reposition.arrow` |

Read the logs with `load_log`. `plot_saddle`, `plot_hanging_line`, `plot_pulley`, `plot_winch`, `plot_kite`,
`plot_2plate_kite` and `plot_reposition` show the last run.
They use a Julia process of their own, because loading GLMakie would make the next simulation in the session compile again.

`sim_saddle_clean`, `sim_saw_clean`, `sim_winch_clean`, `sim_winch_saw_clean`, `sim_kite_clean`, `sim_kite_saw_clean`,
`sim_2plate_kite_clean`, `sim_2plate_saw_clean` and `sim_casadi_clean` show the full compile time. All but the last one delete Julia's native code cache (`~/.julia/cache`, since Julia 1.14). All projects share it, so
their next start is slower. The last one compiles the C code again.

### Requirements of `sim_saw`, `sim_winch_saw_clean`, `sim_kite_saw_clean` and `sim_2plate_saw_clean`

- An installed checkout of SymbolicAWEModels.jl next to this repository, in the folder `SymbolicAWEModels.jl` or
  `SymbolicAWEModels`, or in that given by the environment variable `SAW_PATH`. There is a warning if it is not the latest
  version of its `main` branch.
- It must include [pull request 557](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl/pull/557). Older versions
  divide the unit stiffness and damping of a spring by its current length, not by its rest length, so without pre-stretch
  their results are very different.

### Requirements of `sim_casadi`

[uv](https://docs.astral.sh/uv/), which installs the Python packages, and a C compiler. The model is in
[casadi/saddle_form.py](../casadi/saddle_form.py), the integrator is copied from
[symawe-casadi](../casadi/symawe_casadi/README.md).

### Tolerances for a similar error

At the same tolerance, the errors of the packages differ. These tolerances give a similar error for grid size 10:

| springs | `tolerance`, with solver | `saw_tolerance` | `casadi_tolerance` |
|---|---|---:|---:|
| Dyneema (the defaults) | 1e-5, `dnordsieckbdf_schur` | 0.0001 | 8e-5 |
| of the mesh file, without pre-stretch | 0.001, `rodas5p_schur` | 0.0001 | 0.0016 |

## Benchmarks

All save a table to `output/bench`; `show_bench_table` shows the newest one in the web browser.

- **`bench_saddle`** compares the solvers of this package with `bin/bench`, without logging.
- **`bench_all`** (`examples/bench_all.jl`) compares `sim_casadi_clean` and `sim_saddle_clean`, and with the environment
  variable `SAW=true` also `sim_saw_clean` with both backends. All run on one core: 2, or that of the environment variable
  `CORE`. The error is the largest distance of any node from an accurate reference solution. The times include logging in
  memory, but not writing the file; the tables in `docs/` were made earlier, without logging.
- **`bench_pulley`** (`examples/bench_pulley.jl`) compares this package with both backends of SymbolicAWEModels.jl for 1
  and 10 pulleys, with tolerances for equal errors, up to 10 %. It needs the checkout described above. Its settings are
  environment variables, listed at the start of the script.
- **`bench_winch`** (`examples/bench_winch.jl`) does the same for a mass on 1 or 3 tethers of 20 or 100 segments, each on
  a winch, but only with the kernel backend. The results are in [bench_winch.md](bench_winch.md).
- **`bench_kite`** (`examples/bench_kite.jl`) does the same for two kites with flat plates that are steered by the twist of
  their tips: the four-point kite KPS4 on 6 or 50 tether segments, and a wing with 20 plates. The results are in
  [bench_kite.md](bench_kite.md).
- **`bench_continuous_aero`** (`examples/bench_continuous_aero.jl`) does the same for kites with `ContinuousAero`: the kite
  with two plates of the tests, and the V3 kite if the environment variable `V3_DATA` is the folder `data` of V3Kite.jl. The
  time to solve the circulation has a column of its own. The results are in
  [bench_continuous_aero.md](bench_continuous_aero.md).

## Documentation

`build_docu` builds the documentation in a new Julia process, and opens it in the web browser. It runs the code of the
tutorials and examples, too. The pages are in `docs/build`.
