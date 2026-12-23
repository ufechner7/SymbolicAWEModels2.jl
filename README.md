# SymbolicAWEModels2

[![CI](https://github.com/ufechner7/SymbolicAWEModels2.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/ufechner7/SymbolicAWEModels2.jl/actions/workflows/CI.yml)

Julia package for symbolic models of airborne wind energy (AWE) systems, built on
[ModelingToolkit.jl](https://github.com/SciML/ModelingToolkit.jl).

> **Status:** early development. So far the package simulates nets of point masses
> and springs, without wind, tethers or wings. The API will change.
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
`load_model("data/saddle_form"; file = "data/saddle_form/saddle_gridsize5.yaml", solver = "rodas5p")`.
See `?load_model` for the file format.

The same as a script, with timing:

```bash
./bin/run_julia examples/saddle_form.jl
./bin/run_julia examples/saddle_form.jl data/saddle_form/saddle_gridsize5.yaml fbdf_schur
```

In a session of `bin/run_julia`, `menu()` opens a menu to run this example, to select its solver,
its grid size, whether the springs are pre-stretched and the number of runs for the best time, to
benchmark the solvers, to show the newest benchmark results in the web browser and to plot the net
in 3D with GLMakie.
The selection is stored in `data/gui.yml`, which is created from `data/gui.yml.default` and ignored
by git. The script `examples/saddle_form.jl` uses it too, unless you pass a mesh file and solver.
`prestretch` in `data/gui.yml` replaces the value in the mesh file.
The plot runs in its own Julia process, because loading GLMakie would make the next simulation in
the session compile again. It shows the last simulation, saved in `output/saddle_net.toml`.
The entry `sim_saddle_clean` first deletes Julia's native code cache (`~/.julia/cache`, since Julia
1.14), to show the full compile time. All projects share this cache, so their next start is slower.

## Running the tests

In the Julia session:

```julia
include("test/runtests.jl")
```

The script activates the test environment itself.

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
