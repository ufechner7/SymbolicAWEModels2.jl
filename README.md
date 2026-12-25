# SymbolicAWEModels2

[![CI](https://github.com/ufechner7/SymbolicAWEModels2.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/ufechner7/SymbolicAWEModels2.jl/actions/workflows/CI.yml)

Julia package for symbolic models of airborne wind energy (AWE) systems, built on
[ModelingToolkit.jl](https://github.com/SciML/ModelingToolkit.jl).

> **Status:** early development. So far the package simulates nets of point masses
> and springs in a uniform wind, without tethers or wings. The API will change.
> For a complete package, see
> [SymbolicAWEModels.jl](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl).

## Requirements

- Julia 1.13 or 1.14, installed with [juliaup](https://github.com/JuliaLang/juliaup)
- [Revise.jl](https://github.com/timholy/Revise.jl) in your global Julia
  environment, because `bin/run_julia` loads it:

  ```bash
  julia -e 'using Pkg; Pkg.add("Revise")'
  ```

- Bash, for the scripts in `bin/`

## Installation

From the root folder of the repository:

```bash
./bin/install
```

The script installs the package versions recorded in `Manifest-vX.Y.toml.default`
for the active Julia version, without asking anything. For a guided installation, use
`./bin/install -i`: it can also install or select a Julia version, add the alias `jl`
for `bin/run_julia` to your shell configuration, and install Revise. See
`./bin/install --help` for all options.

## Usage

Start Julia with the project activated:

```bash
./bin/run_julia
```

Then load the package and simulate the saddle form, a net with a fixed, saddle-shaped
boundary that relaxes to its equilibrium:

```julia
using SymbolicAWEModels2

model = load_model("data/saddle_form")  # the mesh, parameters and settings, from YAML files
sol = simulate(model)
report(model, sol)
```

`load_model` also takes another mesh file and solver, for example
`load_model("data/saddle_form"; file = "data/saddle_form/saddle_gridsize5.yaml", solver = "rodas5p_schur")`.
See `?load_model` for the file format. The solvers are:

| Solver | Method |
|---|---|
| `fbdf` | FBDF, a multistep method |
| `rodas5p` | Rodas5P, a Rosenbrock method, with an I controller for the step size |
| `dnordsieckbdf` | DNordsieckBDF, a multistep method for implicit problems, like that of IDA |

They solve the linear systems with KLU on the whole matrix. With `_schur` appended, such as
`dnordsieckbdf_schur`, the default of the menu, they use an LU factorization with blocks of 3 × 3 numbers on its Schur complement. This is much faster:
prefer `rodas5p_schur` to `rodas5p`, see [docs/rodas5p_comparison.md](docs/rodas5p_comparison.md).

The same simulation as a script, with timing. It uses the API of SymbolicAWEModels.jl, described below, instead of
`load_model` and `simulate`:

```bash
./bin/run_julia examples/saddle_form.jl
./bin/run_julia examples/saddle_form.jl data/saddle_form/saddle_gridsize5.yaml fbdf_schur
```

The package also has the first part of the API of SymbolicAWEModels.jl, so far only for systems of points,
segments and pulleys, without tethers, winches or wings. The wind can depend on the height, with the `profile_law` 0 to 3 or 6 of the
settings. For 6, a power law with a low-level jet, the wind speed comes from the measured `speeds` at `heights`,
and `v_wind` only has to be larger than 0:

```julia
set = Settings("system.yaml")  # in the folder given by set_data_path
definition, transforms = load_authoring(joinpath(get_data_path(), "points.yaml"); set)
sam = SymbolicAWEModel(set, definition; transforms)
init!(sam)
next_step!(sam; dt = 0.05)
run_value(sam, :points, :test_point, :pos_w)
```

The script `examples/hanging_line.jl` is a complete example with points and segments: a lamp on a line between two
poles, first at rest, then in the wind, then with the line tightened. Its files are in `data/hanging_line`.

```bash
./bin/run_julia examples/hanging_line.jl
```

The entry `sim_hanging_line` of the menu runs it too, and `plot_hanging_line` plots the last run in its own window.

The script `examples/pulley.jl` is that of SymbolicAWEModels.jl: a mass below a pulley, which rolls on a rope between two
anchors. It builds the system in code, with `system_definition`, instead of reading it from a file. The entries of the
menu are `sim_pulley` and `plot_pulley`, which replays the last run in its own window, with a button to play and pause.

What differs from SymbolicAWEModels.jl is listed in [docs/differences.md](docs/differences.md).

`set_run_value!` changes a free point during the run: its position, velocity, mass, drag or damping,
the values of a segment, such as its rest length, and those of a pulley, such as its brake. With a
`Logger`, the states are saved in the format of KiteUtils.jl:

```julia
logger, state = Logger(sam, 100), SysState(sam)
set_run_value!(sam, :points, :test_point, :vel_w, [0, 0, 5])
for _ in 1:100
    next_step!(sam; dt = 0.05)
    update_sys_state!(state, sam)
    log!(logger, state)
end
save_log(logger, "points")
```

In a session of `bin/run_julia`, `menu()` opens a menu to run this example, to select its solver,
its grid size, whether the springs are pre-stretched, the tolerance and the number of runs, to
benchmark the solvers, to show the newest benchmark results in the web browser and to plot the net
in 3D with GLMakie.
The selection is stored in `data/gui.yml`, which is created from `data/gui.yml.default` and ignored
by git. The entry `reset_defaults` sets it back to the defaults. The script `examples/saddle_form.jl` uses it
too, unless you pass a mesh file and solver.
`prestretch` in `data/gui.yml` replaces the value in the mesh file. With `dyneema: true`, selected with
`select_dyneema`, the springs get the stiffness, damping and diameter of the Dyneema tether of
[KiteModels.jl](https://github.com/OpenSourceAWE/KiteModels.jl), from `data/saddle_form/dyneema.yaml`: 29 000
times the stiffness of the mesh file. They are then always pre-stretched, whatever `prestretch` says.
With a `v_wind` that is not 0, selected with `select_wind`, a gusty wind acts on the springs in all three
packages. It is the same at all heights, and changes every `wind_interval` seconds, 0.02 by default. The
solvers stop at each change and at each sample, every 0.05 s. In your own code, pass any function of the time:
`simulate(model, prob; wind = t -> [10 + sin(t), 0, 0], wind_interval = 0.02)`.
The plot runs in its own Julia process, because loading GLMakie would make the next simulation in
the session compile again. It shows the last simulation, from the newest log in `output/`.
Each simulation saves a log in the format of [KiteUtils.jl](https://github.com/OpenSourceAWE/KiteUtils.jl):
`output/saddle_form.arrow`,
`output/saddle_form_saw.arrow` for `sim_saw` and `sim_saw_clean`, or
`output/saddle_form_casadi.arrow` for `sim_casadi` and
`sim_casadi_clean`. Read it with `load_log` of KiteUtils.
The entry `sim_saddle_clean` first deletes Julia's native code cache (`~/.julia/cache`, since Julia
1.14), to show the full compile time. All projects share this cache, so their next start is slower.
`sim_saddle` and `sim_saddle_clean` build the net from points and segments, and simulate it with `init!` and `next_step!`, see
`examples/saddle_form.jl` and `examples/saddle_model.jl`.
The entries `sim_saw` and `sim_saw_clean` do the same as `sim_saddle` and `sim_saddle_clean` with
SymbolicAWEModels.jl, for comparison. They need an installed checkout of that package next to this repository, in the folder `SymbolicAWEModels.jl` or
`SymbolicAWEModels`, or in the folder given by the environment variable `SAW_PATH`. They warn if
that checkout is not the latest version of its `main` branch, but do not update it. They use the
selected grid size, springs, wind and number of runs, but always the solver FBDF.
They have their own tolerance, to compare the times at a similar error: 0.0001 by default, selected with
`select_saw_tolerance`. With `same`, they use that of `select_tolerance`.
The entry `select_saw_backend` selects its backend: `monolith`, or `kernel`, the default, which is
closer to this package.
Use a version of SymbolicAWEModels.jl with
[pull request 557](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl/pull/557): older ones divide the
unit stiffness and damping of a spring by its current length, not by its rest length. Without
pre-stretch, where the springs are stretched to many times their rest length, their results are very
different.
The entry `sim_casadi` runs the simulation with [CasADi](https://web.casadi.org) from Python, in
[casadi/](casadi/saddle_form.py), with the selected grid size, springs, wind and number of runs, but
always the solver Rodas5P. At the same tolerance, its error is smaller than that of FBDF. So it also has its
own tolerance: 8e-5 by default, selected with `select_casadi_tolerance`, or `same`.
These tolerances give a similar error for grid size 10:

| springs | `tolerance`, with solver | `saw_tolerance` | `casadi_tolerance` |
|---|---|---:|---:|
| Dyneema (the defaults) | 1e-5, `dnordsieckbdf_schur` | 0.0001 | 8e-5 |
| of the mesh file, without pre-stretch | 0.001, `rodas5p_schur` | 0.0001 | 0.0016 |

`sim_casadi` needs [uv](https://docs.astral.sh/uv/), which installs the Python
packages, and a C compiler. `sim_casadi_clean` does the same, but does not reuse the compiled C code of
earlier runs, to show the full build time. The integrator is copied from
[symawe-casadi](casadi/symawe_casadi/README.md).
The entry `bench_all`, or the script `examples/bench_all.jl`, runs `sim_casadi_clean` and `sim_saddle_clean`,
and with the environment variable `SAW=true` also `sim_saw_clean`, with both backends, with the settings of `data/gui.yml`, all on one
core (2, or that of the environment variable `CORE`), and saves a table of their times and errors to
`output/bench`. The error is the largest distance of any node from an accurate reference solution.
The times of the runs include logging, also in the reports of the simulations: collecting the states at each sample in
memory, but not writing the log file. The tables in `docs/` were made before that, without logging. `bench_saddle` does not log.
`show_bench_table` shows the newest table there, whether of `bench_all`, `bench_pulley` or `bench_saddle`.

The entry `bench_pulley`, or the script `examples/bench_pulley.jl`, compares this package with both backends of
SymbolicAWEModels.jl for systems with 1 and 10 pulleys. The tolerances are adjusted so that all errors are equal, up to
10 %. It needs an installed checkout of SymbolicAWEModels.jl next to this repository. Its settings are environment
variables, listed at the start of the script.

Precompiling the package simulates the hanging line with the solver `dnordsieckbdf_schur`, so that the first simulation
in a session compiles less. This takes about 25 s after each change in `src/`. The first run with another solver, or
with `load_model` and `simulate`, compiles a bit longer. To switch it off, see
`src/precompile_workload.jl`.

## Reproducing the benchmark

The newest results for CasADi and this package are in [docs/bench_all_simd.md](docs/bench_all_simd.md).

The table in [docs/bench_all.md](docs/bench_all.md) compares CasADi, this package and both backends of
SymbolicAWEModels.jl at a similar error of about 0.45 mm. To reproduce it on Linux:

1. Install Julia 1.14 (the table: 1.14.0-rc1, juliaup channel `1.14+opt`) and make it the default of
   juliaup. Install [uv](https://docs.astral.sh/uv/) and a C compiler, and add Revise as described under
   [Requirements](#requirements).
2. Clone and install both packages next to each other. The first line of the table gives the commits:

   ```bash
   git clone https://github.com/ufechner7/SymbolicAWEModels2.jl.git
   git clone https://github.com/OpenSourceAWE/SymbolicAWEModels.jl.git
   git -C SymbolicAWEModels.jl checkout fe223362
   (cd SymbolicAWEModels.jl && ./bin/install)
   cd SymbolicAWEModels2.jl
   ./bin/install
   ```

   This uses the latest version of this package. The table was made with commit `38287ca`, whose default
   settings were others.
3. Check the settings in `data/gui.yml`. The defaults are those of the table. If you changed them, use
   `reset_defaults` in the menu, or set these values:

   | setting | value |
   |---|---|
   | `solver` | `dnordsieckbdf_schur` |
   | `grid` | 10 |
   | `dyneema` | true (the springs are then always pre-stretched) |
   | `tolerance` | 1e-5 |
   | `casadi_tolerance` | 8e-5 |
   | `saw_tolerance` | 0.0001 |
   | `v_wind` | 0 |
   | `runs` | 3 |

4. Close other programs, and run the benchmark. It takes about five minutes, most of it for the monolith
   backend. It deletes Julia's native code cache, so the next start of other projects is slower:

   ```bash
   SAW=true ./bin/run_julia examples/bench_all.jl
   ```

   The table is printed and saved to `output/bench/<timestamp>.md`.

The times depend on the computer: those in the table are from an AMD Ryzen 7 7840U, with one thread on core 2.
The steps and errors should be nearly the same everywhere. The tolerances give a similar error only for this
problem. For other settings, compare the column `max. error` and adjust them.

## Running the tests

In the Julia session:

```julia
include("test/runtests.jl")
```

The script activates the test environment itself. It runs each file `test/test_*.jl` in a process of its
own, several at the same time. The number of processes depends on the number of cores and the free memory.
To set it, or to select test files, start the tests in a terminal:

```bash
julia --project test/runtests.jl --jobs=4
julia --project test/runtests.jl test_wind test_log
```

## Scripts

| Script | Purpose |
|---|---|
| `bin/install` | Install the dependencies |
| `bin/run_julia` | Start Julia with this project |
| `bin/bench` | Benchmark the saddle form for several grid sizes and solvers, with the normal settings or as benchmark problem (`PROBLEM=bench`); see `bin/bench --help` |
| `bin/saddle_mesh.jl` | Write the mesh files of the saddle form for other grid sizes: `julia bin/saddle_mesh.jl 10 20` |
| `bin/update_default_manifests` | Update the dependencies and the `.default` manifests for Julia 1.13 and 1.14 |
| `bin/install_jetls` | Install the [JETLS](https://github.com/aviatesk/JETLS.jl) language server |
| `bin/jetls` | Check the code in `src/` with JETLS |

The `.default` manifests belong in git; the `Manifest-vX.Y.toml` files made from
them are ignored.

## License

LGPL-3.0-only, see [LICENSE](LICENSE). The scripts in `bin/` state their own
license in the file header.
