```@meta
CurrentModule = ComposableAWEModels
```

# ComposableAWEModels.jl

[ComposableAWEModels.jl](https://github.com/ufechner7/ComposableAWEModels.jl) simulates mechanical systems for
**Airborne Wind Energy** (AWE). It takes a description of the structure, defined in Julia code or in a YAML file, and turns it
into an ODE problem with [ModelingToolkit.jl](https://github.com/SciML/ModelingToolkit.jl).

It has the first part of the API of
[SymbolicAWEModels.jl](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl), and this documentation is adapted from the
[one of that package](https://opensourceawe.github.io/SymbolicAWEModels.jl/stable/). It describes only what this package can
do. What is different or missing is listed in
[Differences from SymbolicAWEModels.jl](differences.md).

## Minimal example

A mass on a line, which swings in the wind:

```@example index
using ComposableAWEModels

# a folder with system.yaml and settings.yaml
set_data_path(joinpath(pkgdir(ComposableAWEModels), "data", "pulley"))
set = Settings("system.yaml")

# the components, which refer to each other by name
points = [
    Point(; name = :anchor, pos_ENU = [0, 0, 50], fixed = true),
    Point(; name = :mass, pos_ENU = [0, 0, 0], extra_mass = 1.0),
]
segments = [
    KiteGeometry.line_segment(:line, (:anchor, :mass), set; diameter = 0.004,
                              unit_stiffness = 614600.0, model = SegmentSpring(; unit_damping = 473.0)),
]

# the model
definition = system_definition("pendulum", set; points, segments)
sam = SymbolicAWEModel(set, definition)
init!(sam)

# the simulation, 5 s
for _ in 1:100
    next_step!(sam; dt = 0.05)
end
run_value(sam, :points, :mass, :pos_w)
```

The full tutorials are [Building a system using Julia](tutorial_julia.md) and
[Building a system using YAML](tutorial_yaml.md).

## Performance

In benchmarks with winches and kites, this package is 1.8 to 3.9 times faster than the kernel backend of SymbolicAWEModels.jl at
an equal error. It simulates the four-point kite KPS4 about 570 times faster than real time, and the V3 kite with 72 panels
about 7 times, or 16 times with a `body_frame_damping` of `[0, 0, 32]`. The table and the conditions are in
[Differences from SymbolicAWEModels.jl](differences.md#Performance).

## What can it model?

- Point **masses** ([`PointModel`](@ref)): fixed, or moved by their forces
- **Segments** ([`SegmentSpring`](@ref)): springs with damping, mass and air drag, softer in compression
- **Pulleys** ([`PulleyModel`](@ref)): two segments that share a rope
- **Tethers** ([`TetherModel`](@ref)): several segments whose common length can change
- **Winches** ([`WinchModel`](@ref)): motors with a given torque, with inertia and friction, or with a given speed
- **Wings** of points ([`WingModel`](@ref)): with flat plates ([`AeroPlate`](@ref)) or the
  [Vortex Step Method](https://github.com/OpenSourceAWE/VortexStepMethod.jl) ([`ContinuousAero`](@ref))
- **Transforms**: they place a system at an elevation and an azimuth

Rigid wings and bodies, inflated tubes, linearization and plotting functions of SymbolicAWEModels.jl do not exist here yet.
Anything in a definition that is not supported is an error, and never ignored silently.

## Related packages

- [SymbolicAWEModels.jl](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl): the complete package
- [KiteGeometry.jl](https://github.com/OpenSourceAWE/KiteGeometry.jl): the definition of a system and its file format
- [KiteUtils.jl](https://github.com/OpenSourceAWE/KiteUtils.jl): settings, system state and log files
- [VortexStepMethod.jl](https://github.com/OpenSourceAWE/VortexStepMethod.jl): the aerodynamics of a wing

## Questions?

If you have questions or problems, please submit an
[issue](https://github.com/ufechner7/ComposableAWEModels.jl/issues/new).
