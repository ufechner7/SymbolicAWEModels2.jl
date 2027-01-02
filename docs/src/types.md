```@meta
CurrentModule = ComposableAWEModels
```

# Types

## Model

```@docs
SymbolicAWEModel
```

## Models of the components

A system consists of rows of KiteGeometry.jl, each with one of these models in its `model` column. All fields are `nothing` by
default, which means the default value or that of the settings.

```@docs
PointModel
SegmentSpring
PulleyModel
TetherModel
WinchModel
TorqueWinch
WingModel
StationModel
BodyModel
```

## Aerodynamic models

```@docs
AbstractAeroModel
AeroNone
AeroPlate
ContinuousAero
```

## Enumerations

```@docs
DynamicsType
WingType
```

`DynamicsType` has the values `DYNAMIC`, `STATIC`, `BODY_STATIC` and `KINEMATIC`, and `WingType` the values
`RIGID_DYNAMICS` and `PARTICLE_DYNAMICS`. They are those of SymbolicAWEModels.jl. Supported are only `DYNAMIC` and `STATIC`
for points, `DYNAMIC` for pulleys, `STATIC` for stations and `PARTICLE_DYNAMICS` for wings.

## Linear solvers

```@docs
SchurLU
SchurKLU
```

## Types of other packages

The package also exports these types, which are documented elsewhere:

| Type | Documentation |
|---|---|
| `SystemDefinition`, `Point`, `Pulley`, `Tether`, `Winch`, `Wing`, `SpanwiseStation`, `Body` | [KiteGeometry.jl](https://opensourceawe.github.io/KiteGeometry.jl/stable/) |
| `Settings`, `SysState`, `Logger` | [KiteUtils.jl](https://opensourceawe.github.io/KiteUtils.jl/stable/) |

The module `KiteGeometry` is exported, too, for `KiteGeometry.line_segment`, `KiteGeometry.Transform` and
`KiteGeometry.place!`.
