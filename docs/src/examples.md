```@meta
CurrentModule = ComposableAWEModels
```

# Examples

The examples are in the folder
[`examples`](https://github.com/ufechner7/ComposableAWEModels.jl/tree/main/examples) of the repository. Run one of them in a
terminal:

```bash
./bin/run_julia examples/pulley.jl
```

Or start `./bin/run_julia`, and select one with `menu()`. The menu can also plot the results and set the solver and the
tolerance. All its entries are explained in
[`docs/menu.md`](https://github.com/ufechner7/ComposableAWEModels.jl/blob/main/docs/menu.md).

| Example | Menu: simulate, plot | Description |
|---|---|---|
| `hanging_line.jl` | `sim_hanging_line`, `plot_hanging_line` | a lamp on a line between two poles, from a YAML file: at rest, in the wind, and with the line tightened |
| `pulley.jl` | `sim_pulley`, `plot_pulley` | a weight below a pulley, which rolls on a rope between two anchors |
| `winch.jl` | `sim_winch`, `plot_winch` | a mass on a tether, which a winch lowers and lifts |
| `saddle_form.jl` | `sim_saddle`, `plot_saddle` | a net with a fixed, saddle-shaped boundary, which moves to its equilibrium |
| `kite.jl` | `sim_kite`, `plot_kite` | the four-point kite KPS4 with flat plates, steered to both sides, then pulling out its tether |
| `coupled_2plate_kite.jl` | `sim_2plate_kite`, `plot_2plate_kite` | a kite with two plates and the vortex step method, steered to one side |
| `reposition.jl` | `sim_reposition`, `plot_reposition` | the same kite, turned to several places in the sky while it flies |

The scripts save a log to the folder `output`. The package itself has no plotting functions: the plots of the menu use the
scripts `examples/plot_*.jl`.

## Hanging line

The system is loaded from
[`data/hanging_line`](https://github.com/ufechner7/ComposableAWEModels.jl/tree/main/data/hanging_line). First the lamp falls,
until the line holds it:

```@example line
using ComposableAWEModels

set_data_path(joinpath(pkgdir(ComposableAWEModels), "data", "hanging_line"))
set = Settings("system.yaml")
definition, transforms = load_authoring(joinpath(get_data_path(), "hanging_line.yaml"); set)
sam = SymbolicAWEModel(set, definition; transforms)
init!(sam)

simulate!(sam, time; dt = 0.05) = foreach(_ -> next_step!(sam; dt), 1:round(Int, time / dt))
lamp(sam) = round.(run_value(sam, :points, :lamp, :pos_w); digits = 3)
simulate!(sam, 15)
lamp(sam)
```

Then the wind blows across the line, and moves the lamp sideways:

```@example line
sam.set.v_wind = 10.0
simulate!(sam, 15)
lamp(sam)
```

At last, all segments get shorter, which lifts the lamp:

```@example line
for segment in sam.definition.segments
    set_run_value!(sam, :segments, segment.name, :rest_length, 1.02)
end
simulate!(sam, 15)
lamp(sam)
```

## Kite with two plates

A kite with the vortex step method is shown in [Wings and aerodynamics](aerodynamics.md#Example:-a-kite-with-two-plates).
