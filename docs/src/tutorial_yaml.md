```@meta
CurrentModule = ComposableAWEModels
```

# Building a system using YAML

A system can also be defined in a YAML file. We suggest this for models with many components, because it separates the data
from the code. The format is that of SymbolicAWEModels.jl, and is read by KiteGeometry.jl.

## Overview

1. **Write a YAML file** with the points, segments and other components
2. **Load it** with `load_authoring`, which makes the same rows as the [Julia tutorial](tutorial_julia.md)
3. **Simulate**, as there: [`SymbolicAWEModel`](@ref), [`init!`](@ref), [`next_step!`](@ref)

## File structure

These blocks are supported. Only `points` is required:

| Block | Purpose |
|---|---|
| `variables` | named values and sets of properties, for use in the other blocks |
| `points` | point masses |
| `segments` | springs with damping |
| `pulleys` | ropes over a sheave |
| `tethers` | segments with a common length |
| `winches` | motors |
| `stations` | sections of a wing |
| `wings` | lifting surfaces |
| `canopy_faces` | surfaces of the canopy; read, but without an effect |
| `transforms` | placement with an elevation and an azimuth |

Each block has `headers`, the names of the columns, and `data`, with one list for each row:

```yaml
points:
  headers: [name, pos_cad, type, extra_mass]
  data:
    - [anchor, [0, 0, 0], STATIC, 0.0]
    - [mass, [0, 0, -50], DYNAMIC, 1.0]
```

Missing columns at the end of a row are `nothing`. Instead of a list, a row can be a dictionary, without `headers`:

```yaml
points:
  data:
    - {name: anchor, pos_cad: [0, 0, 0], type: STATIC}
    - {name: mass, pos_cad: [0, 0, -50], type: DYNAMIC, extra_mass: 1.0}
```

## Minimal example

This is a complete file for a line between two points:

```@setup yaml
file = joinpath(mktempdir(), "simple_tether.yaml")
write(file, """
points:
  headers: [name, pos_cad, type, transform_idx, extra_mass]
  data:
    - [anchor, [0, 0, 0], STATIC, tf, 0.0]
    - [mass, [0, 0, -50], DYNAMIC, tf, 1.0]

segments:
  headers: [name, point_i, point_j, l0, diameter_mm, unit_stiffness, unit_damping, compression_frac]
  data:
    - [line, anchor, mass, 50.0, 5.0, 100000, 50.0, 0.001]

transforms:
  headers: [name, elevation, azimuth, heading, base_pos, base_point_idx, rot_point_idx]
  data:
    - [tf, -80, 0, 0, [0, 0, 50], anchor, mass]
""")
```

```@example yaml
print(read(file, String)) # hide
```

Load and simulate it. `file` is the path of the file:

```@example yaml
using ComposableAWEModels

# a folder with system.yaml and settings.yaml
set_data_path(joinpath(pkgdir(ComposableAWEModels), "data", "pulley"))
set = Settings("system.yaml")
definition, transforms = load_authoring(file; set)
sam = SymbolicAWEModel(set, definition; transforms)
init!(sam)
for _ in 1:100
    next_step!(sam)
end
run_value(sam, :points, :mass, :pos_w)
```

!!! note "Angles of a transform"
    In a YAML file, `elevation`, `azimuth` and `heading` are in **degrees**, in the constructor
    `KiteGeometry.Transform` in radians.

## Variables

The block `variables` gives names to values. A name in any column of any block is replaced by its value:

```yaml
variables:
  bridle_comp: 0.01
  bridle_diameter: 2.5

segments:
  headers: [name, point_i, point_j, l0, diameter_mm, unit_stiffness, unit_damping, compression_frac]
  data:
    - [bridle_left, kcu, left, 5.0, bridle_diameter, 100000, 50.0, bridle_comp]
    - [bridle_right, kcu, right, 5.0, bridle_diameter, 100000, 50.0, bridle_comp]
```

A variable can be a number, a string or a list. It must not have the name of a component.

### Materials

A variable that is a mapping fills several columns at once. The row has one entry for all of them:

```yaml
variables:
  dyneema:
    youngs_modulus: 55.0e9
    damping_per_stiffness: 0.00077
    density: 724.0

segments:
  headers: [name, point_i, point_j, l0, diameter_mm, youngs_modulus, damping_per_stiffness, density, compression_frac]
  data:
    # dyneema fills youngs_modulus, damping_per_stiffness and density
    - [bridle, kcu, left, 5.0, 5.0, dyneema, 0.01]
    # without a variable
    - [strut, left, right, 5.0, 1.0, 6.4e9, 0.002, 724.0, 0.01]
```

Its fields must be those of the columns that start there, in any order.

`unit_stiffness` [N] and `unit_damping` [Ns] depend on the cross section of a segment. For a material that segments of
different diameters share, use these columns instead:

| Material | Segment | Relation |
|---|---|---|
| `youngs_modulus` [Pa] | `unit_stiffness` [N] | `unit_stiffness = youngs_modulus * pi * (diameter_mm / 2000)^2` |
| `damping_per_stiffness` [s] | `unit_damping` [Ns] | `unit_damping = damping_per_stiffness * unit_stiffness` |

A row must not have both forms of the same quantity.

## Component reference

### Points

| Column | Default | Description |
|---|---|---|
| `name` | required | name of the point |
| `pos_cad` | required | position before the transform moves it [m] |
| `type` | required | `STATIC` (fixed) or `DYNAMIC` (moved by its forces) |
| `transform_idx` | none | the transform that places the point |
| `extra_mass` | 0 | mass, in addition to half of that of each of its segments [kg] |
| `world_frame_damping` | 0 | damping of its velocity per unit mass, one number or one per axis [1/s] |
| `area` | 0 | area for its own air drag [m²] |
| `drag_coeff` | 0 | drag coefficient for this area |
| `wing_idx` | none | the wing in whose frame `body_frame_damping` acts; not needed for the points of a station |
| `body_frame_damping` | none | damping of its velocity relative to the wing per unit mass, one number or one for each axis of the wing [1/s] |

The `body_frame_damping` stabilizes a wing of points without slowing down the flight of the kite: the flight over the sphere
around the base point of the transform, turning about the tether and reeling out are not damped. A point without `wing_idx`
belongs to the wing on which its tether or bridle hangs. A tether can have this column too, for its inner points. A damped point
without a wing is an error. To change it for all points, or during a run:

```julia
set_body_frame_damping(definition, [0, 0, 20])                                 # before the model is made
set_run_value!(sam, :points, :le_left, :body_frame_damping, [0, 0, 10])        # after init!
```

During a run, this is possible only for points that had a value at `init!`; 0 is enough.

### Segments

| Column | Description |
|---|---|
| `name` | name of the segment |
| `point_i`, `point_j` | its two points |
| `l0` | rest length [m]; `nothing` for the distance of the points |
| `diameter_mm` | diameter [mm] |
| `unit_stiffness` or `youngs_modulus` | stiffness, see [Materials](#Materials) |
| `unit_damping` or `damping_per_stiffness` | damping, see [Materials](#Materials) |
| `compression_frac` | stiffness in compression divided by that in tension, 0.1 by default |
| `compression_damping_frac` | the same for the damping, 1 by default |
| `density` | density [kg/m³]; without it, `rho_tether` of the settings |

### Pulleys

| Column | Default | Description |
|---|---|---|
| `name` | required | name of the pulley |
| `segment_i`, `segment_j` | required | its two segments, which must share a point |
| `type` | required | must be `DYNAMIC` |
| `efficiency` | 0.95 | the fraction of the tension that the sheave passes on, 1 without friction |
| `damping` | 0 | damping of the motion of the rope [Ns/m] |
| `brake` | false | the rope is held |
| `friction_epsilon` | 0.1 | the speed over which the friction changes its sign [m/s] |

### Tethers

A tether can group segments of the file:

```yaml
tethers:
  headers: [name, segment_idxs]
  data:
    - [main, [seg_1, seg_2, seg_3]]
```

Or it can make its segments and the points between them, all with the same material:

```yaml
tethers:
  headers: [name, start_point, end_point, n_segments, youngs_modulus, damping_per_stiffness, density, diameter_mm]
  data:
    - [main, kcu, ground, 6, dyneema, 4.0]
```

With `init_stretched_length` [m], the free end of the tether moves, until the tether has this length.

### Winches

```yaml
winches:
  headers: [name, tether_idxs, winch_point, brake]
  data:
    - [main_winch, [main], ground, 0]
```

All tethers of a winch must start or end at its `winch_point`, which must be `STATIC`. The other columns are `gear_ratio`,
`drum_radius` and the fields of [`WinchModel`](@ref). What is missing comes from the settings.

### Stations

A station is a section of a wing. Its `type` must be `STATIC`. What else it needs depends on the
[aerodynamic model](aerodynamics.md) of its wing:

- `ContinuousAero`: `point_idxs` are two points, at the leading and at the trailing edge
- `AeroPlate`: `point_idxs` is one point, and the station needs a `chord`, a `y_airf` and an `area`, and can have a `twist`

```yaml
stations:
  headers: [name, point_idxs, type]
  data:
    - [left, [le_left, te_left], STATIC]
    - [center, [le_center, te_center], STATIC]
    - [right, [le_right, te_right], STATIC]
```

### Wings

```yaml
wings:
  data:
    - name: main_wing
      dynamics_type: PARTICLE_DYNAMICS
      aero_mode: continuous           # or plate or none
      stations: [left, center, right]
      origin_idx: kcu
      z_ref_points: [kcu, le_center]
      y_ref_points: [le_right, le_left]
```

`dynamics_type` must be `PARTICLE_DYNAMICS`. The last three entries define the [frame of the wing](coordinate_frames.md). The
`aero_mode` can also be given in code, with the option `aero` of [`SymbolicAWEModel`](@ref), which counts first.

### Transforms

```yaml
transforms:
  headers: [name, elevation, azimuth, heading, base_pos, base_point_idx, rot_point_idx]
  data:
    - [tf, -80, 0, 0, [0, 0, 50], anchor, mass]
```

A transform moves the points that name it in their `transform_idx`, see [Transforms](coordinate_frames.md#Transforms).

## YAML or Julia?

| | YAML | Julia |
|---|---|---|
| Suited for | complex models, data from CAD or measurements | small models, and those built with loops or formulas |
| Shared materials | with `variables` | with variables of Julia |

Both give the same `SystemDefinition`, and can be mixed: load a file, then change the definition in Julia before the
simulation.
