```@meta
CurrentModule = ComposableAWEModels
```

# Getting started

The package is not registered yet. To use it, clone the repository.

## Requirements

- Julia 1.13 or 1.14, installed with [juliaup](https://github.com/JuliaLang/juliaup). We suggest the optimized build of
  Julia 1.14:

  ```bash
  juliaup add 1.14+opt
  juliaup default 1.14+opt
  ```

- Revise in the global environment, because `bin/run_julia` loads it:

  ```bash
  julia -e 'using Pkg; Pkg.add("Revise")'
  ```

- Bash, for the scripts in `bin/`

## Installation

```bash
git clone https://github.com/ufechner7/ComposableAWEModels.jl
cd ComposableAWEModels.jl
./bin/install
```

The script installs the package versions that are recorded for the active Julia version. For a guided installation, use
`./bin/install -i`, and for all options `./bin/install --help`.

## First simulation

Start Julia in the folder of the repository:

```bash
./bin/run_julia
```

Then simulate a lamp on a line between two poles:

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

In the same session, `menu()` opens a menu to run and plot the [examples](examples.md).

## Use in your own project

In the folder of your project, start Julia with `julia --project`, and add the repository and its sub-package:

```julia
using Pkg
Pkg.develop([PackageSpec(path = "/path/to/ComposableAWEModels.jl/lib/AWESolvers"),
             PackageSpec(path = "/path/to/ComposableAWEModels.jl")])
```

Your project needs a data folder with a `system.yaml` and a `settings.yaml`, see [Parameters](parameters.md). To start, copy
one of the folders in `data/`.

## Tests

In the Julia session:

```julia
include("test/runtests.jl")
```

## Building this documentation

```bash
julia --project=docs -e 'using Pkg; Pkg.instantiate()'  # once, or use bin/install -i
julia docs/make.jl
```

Then open `docs/build/index.html`. The code in the tutorials and examples runs at each build.

## Next steps

- Define a system, in [Julia](tutorial_julia.md) or in [YAML](tutorial_yaml.md)
- Look at the [Examples](examples.md)
- See the [Functions](functions.md) and [Types](types.md)
