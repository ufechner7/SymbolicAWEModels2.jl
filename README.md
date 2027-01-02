# ComposableAWEModels

[![Documentation](https://img.shields.io/badge/docs-dev-blue.svg)](https://ufechner7.github.io/ComposableAWEModels.jl/dev/)
[![CI](https://github.com/ufechner7/ComposableAWEModels.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/ufechner7/ComposableAWEModels.jl/actions/workflows/CI.yml)

Julia package for symbolic models of airborne wind energy (AWE) systems, built on
[ModelingToolkit.jl](https://github.com/SciML/ModelingToolkit.jl).

> **Status:** early development. So far the package simulates nets of point masses
> and springs in the wind, with pulleys, tethers, winches and wings of flat plates or with the vortex step method. For a complete package, see
> [SymbolicAWEModels.jl](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl). The aim is to keep the API
> compatible with that package; [docs/src/differences.md](docs/src/differences.md) lists the differences.
> Until January 2027, this package was called SymbolicAWEModels2.

## Benchmark

The four-point kite KPS4 on a tether with 6 segments, steered to the left and to the right, then pulling out the tether,
for 30 s:

| Package | Solver | Setup + first run [s] | Best of 3 runs [ms] | Realtime factor | Per step [µs] |
|---|---|---:|---:|---:|---:|
| ComposableAWEModels.jl | `dnordsieckbdf_schur` | 2.5 | 48.0 | 625 | 17.2 |
| SymbolicAWEModels.jl, kernel backend | FBDF | 17.3 | 147.7 | 203 | 68.9 |

Both use the same tolerances, those in `data/kps4`; the errors were not compared. Setup and first run include
compilation, without Julia's native code cache, but not loading the package. Both packages were precompiled with their
workload, the default. The realtime factor is the simulated time divided by the best time. Measured with Julia
1.14.0-rc1 on an AMD Ryzen 9 7950X, with `sim_kite_clean` and `sim_kite_saw_clean` of the menu. A comparison at a
similar error, with more kites and solvers, is in [docs/bench_kite.md](docs/bench_kite.md).

## Requirements

- Julia 1.13 or 1.14, installed with [juliaup](https://github.com/JuliaLang/juliaup). We suggest the optimized build of
  Julia 1.14, which is also used for the benchmarks:

  ```bash
  juliaup add 1.14+opt
  juliaup default 1.14+opt
  ```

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

Then load the package and simulate a lamp on a line between two poles, a system of points and segments:

```julia
using ComposableAWEModels

set_data_path("data/hanging_line")
set = Settings("system.yaml")  # in the folder given by set_data_path
definition, transforms = load_authoring(joinpath(get_data_path(), "hanging_line.yaml"); set)
sam = SymbolicAWEModel(set, definition; transforms)
init!(sam)
next_step!(sam; dt = 0.05)
run_value(sam, :points, :lamp, :pos_w)
```

This is the first part of the API of SymbolicAWEModels.jl, so far only for systems of points,
segments, pulleys, tethers, torque-controlled winches and wings of points, with flat plates or `ContinuousAero`. The length of a tether can change during a run, with
`set_unstretched_length!(sam, :name, length)`, and `next_step!(sam; set_values = [torque])` sets the torque of each winch [Nm]. The wind can depend on the height, with the `profile_law` 0 to 3 or 6 of the
settings. For 6, a power law with a low-level jet, the wind speed comes from the measured `speeds` at `heights`,
and `v_wind` only has to be larger than 0.

The entry `solver` of `settings.yaml` selects one of these solvers:

| Solver | Method |
|---|---|
| `fbdf` | FBDF, a multistep method |
| `rodas5p` | Rodas5P, a Rosenbrock method, with an I controller for the step size |
| `dnordsieckbdf` | DNordsieckBDF, a multistep method for implicit problems, like that of IDA |

They solve the linear systems with KLU on the whole matrix. With `_schur` appended, such as
`dnordsieckbdf_schur`, the default of the menu, they use an LU factorization with blocks of 3 × 3 numbers on its Schur complement. This is much faster:
prefer `rodas5p_schur` to `rodas5p`, see [docs/rodas5p_comparison.md](docs/rodas5p_comparison.md).

The larger example is the saddle form, a net with a fixed, saddle-shaped boundary that relaxes to its equilibrium. It is
built in code from a mesh file, by `examples/saddle_model.jl`. This script simulates it, with timing:

```bash
./bin/run_julia examples/saddle_form.jl
./bin/run_julia examples/saddle_form.jl data/saddle_form/saddle_gridsize5.yaml fbdf_schur
```

The script `examples/hanging_line.jl` is a complete example with the lamp on a line between two
poles, first at rest, then in the wind, then with the line tightened. Its files are in `data/hanging_line`.

```bash
./bin/run_julia examples/hanging_line.jl
```

The entry `sim_hanging_line` of the menu runs it too, and `plot_hanging_line` plots and replays the last run
in its own window, with a button to play and pause.

The script `examples/pulley.jl` is that of SymbolicAWEModels.jl: a mass below a pulley, which rolls on a rope between two
anchors. It builds the system in code, with `system_definition`, instead of reading it from a file. The entries of the
menu are `sim_pulley` and `plot_pulley`, which replays the last run in the same way.

The script `examples/winch.jl` is a mass on a tether from a winch, whose motor lowers and lifts it, until the brake holds
it. The torque comes from `next_step!(sam; set_values = [torque])`. The entries of the menu are `sim_winch` and
`plot_winch`. How fast such systems are is in [docs/bench_winch.md](docs/bench_winch.md).

The script `examples/kite.jl` is a kite with flat plates, the four-point kite KPS4 of
[KiteModels.jl](https://github.com/OpenSourceAWE/KiteModels.jl), on a tether of 150 m. The twist of the plates at its tips
steers it to the left, to the right and back, while the brake holds the winch. Then the kite pulls out the tether. The
twist is set with `set_run_value!(sam, :spanwise_stations, :left_tip, :twist, angle)`. The entries of the menu are
`sim_kite` and `plot_kite`, which replays the last run in 3D. The speed of such kites is in
[docs/bench_kite.md](docs/bench_kite.md), and that of kites with `ContinuousAero` in
[docs/bench_continuous_aero.md](docs/bench_continuous_aero.md).

### Wings with the vortex step method

A wing of points can have the aerodynamics of
[VortexStepMethod.jl](https://github.com/OpenSourceAWE/VortexStepMethod.jl), as in SymbolicAWEModels.jl:

```julia
sam = SymbolicAWEModel(set, definition; transforms, vsm_set, aero = Dict(:main_wing => ContinuousAero()))
init!(sam)
next_step!(sam; dt = 0.05, vsm_interval = 1)
```

The circulation of its panels is solved after each `vsm_interval`-th step. In between, the induced velocity stays, and the
forces follow the motion of the points. `vsm_set` are the VSM settings, by default those that `system.yaml` names; their
`spanwise_panel_distribution` must be `BILLOWING`. The function `vsm_kite_model` in `examples/vsm_kite_model.jl` prepares a
complete kite.

The script `examples/coupled_2plate_kite.jl` is the example of SymbolicAWEModels.jl with this name: a kite with 10 panels, steered
to one side by the lengths of two lines. The entries of the menu are `sim_2plate_kite` and `plot_2plate_kite`.

The function `reposition!` turns a kite with its tether to another elevation, azimuth and heading while it flies, see
`examples/reposition.jl` and the menu entries `sim_reposition` and `plot_reposition`. To go on from a state of a log, use
`update_from_sysstate!`.

A `body_frame_damping` of the points or of a tether slows down their motion relative to the wing, but not the flight of the whole
kite. It can be changed during a run with `set_run_value!`, and before with `set_body_frame_damping`. At equal errors, `dnordsieckbdf_schur` is 2.2 times faster than SymbolicAWEModels.jl for the V3 kite with 72
panels, and 1.6 to 1.8 times with damping. With a `body_frame_damping` of `[0, 0, 32]` and a tolerance of 1e-4, this kite is
simulated 16 times faster than real time.

What differs from SymbolicAWEModels.jl is listed in [docs/src/differences.md](docs/src/differences.md).

`set_run_value!` changes a free point during the run: its position, velocity, mass, drag or damping,
the values of a segment, such as its rest length, those of a pulley or a winch, such as its brake, and the twist of a plate. With a
`Logger`, the states are saved in the format of KiteUtils.jl:

```julia
logger, state = Logger(sam, 100), SysState(sam)
set_run_value!(sam, :points, :lamp, :vel_w, [0, 0, 5])
for _ in 1:100
    next_step!(sam; dt = 0.05)
    update_sys_state!(state, sam)
    log!(logger, state)
end
save_log(logger, "lamp")
```

To change the wind during a run, set `v_wind`, or with `use_wind_vec` the `wind_vec`, of the settings between two calls
of `next_step!`.

In a session of `bin/run_julia`, `menu()` opens a menu to run, benchmark and plot the examples, and to select the solver,
the grid size, the tolerance and other settings. It can also run the saddle form with SymbolicAWEModels.jl and with
CasADi, for comparison. See [docs/menu.md](docs/menu.md) for its entries and what they need.

Precompiling the package simulates the hanging line and a small kite with a winch and plates, with the solver
`dnordsieckbdf_schur`, so that the first simulation in a session compiles less. This is repeated after each change in
`src/`; `bin/precompile_time` measures how long it takes. The solver is in the sub-package `lib/AWESolvers`, which is
precompiled again only after a change of it. The first run with another solver compiles a bit longer. To switch the
simulations off, see `src/precompile_workload.jl`.

## Reproducing the benchmark

The newest results for CasADi and this package are in [docs/bench_all_simd.md](docs/bench_all_simd.md).

The table in [docs/bench_all.md](docs/bench_all.md) compares CasADi, this package and both backends of
SymbolicAWEModels.jl at a similar error of about 0.45 mm. To reproduce it on Linux:

1. Install Julia 1.14 (the table: 1.14.0-rc1, juliaup channel `1.14+opt`) and make it the default of
   juliaup. Install [uv](https://docs.astral.sh/uv/) and a C compiler, and add Revise as described under
   [Requirements](#requirements).
2. Clone and install both packages next to each other. The first line of the table gives the commits:

   ```bash
   git clone https://github.com/ufechner7/ComposableAWEModels.jl.git
   git clone https://github.com/OpenSourceAWE/SymbolicAWEModels.jl.git
   git -C SymbolicAWEModels.jl checkout fe223362
   (cd SymbolicAWEModels.jl && ./bin/install)
   cd ComposableAWEModels.jl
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

## Building the documentation

The documentation in `docs/src` has tutorials and a reference of all functions and types. To build it:

```bash
julia --project=docs -e 'using Pkg; Pkg.instantiate()'  # once, or use bin/install -i
julia docs/make.jl
```

Then open `docs/build/index.html`. The entry `build_docu` of the menu does both. The code in the tutorials runs at each build. After a merge into `main`, the CI publishes it
at <https://ufechner7.github.io/ComposableAWEModels.jl/dev/>.

## Scripts

| Script | Purpose |
|---|---|
| `bin/install` | Install the dependencies |
| `bin/run_julia` | Start Julia with this project |
| `bin/bench` | Benchmark the saddle form for several grid sizes and solvers, with the normal settings or as benchmark problem (`PROBLEM=bench`); see `bin/bench --help` |
| `bin/precompile_time` | Measure how long it takes to precompile the package and its sub-package, without the dependencies |
| `bin/saddle_mesh.jl` | Write the mesh files of the saddle form for other grid sizes: `julia bin/saddle_mesh.jl 10 20` |
| `bin/update_default_manifests` | Update the dependencies for Julia 1.13 and 1.14, run the tests and, if they pass, commit the new `.default` manifests |
| `bin/release` | Check that `ComposableAWEModels` or `AWESolvers` is ready for a release, and register it in the General registry; see `bin/release --help` |
| `bin/install_jetls` | Install the [JETLS](https://github.com/aviatesk/JETLS.jl) language server |
| `bin/jetls` | Check the code in `src/` with JETLS |

The `.default` manifests belong in git; the `Manifest-vX.Y.toml` files made from
them are ignored.

## License

LGPL-3.0-only, see [LICENSE](LICENSE). The scripts in `bin/` state their own
license in the file header. The files of the V3 kite in `test/data/v3_kite` are
from V3Kite.jl, under the [MPL-2.0](test/data/v3_kite/LICENSE).
