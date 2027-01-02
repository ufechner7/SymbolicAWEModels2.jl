```@meta
CurrentModule = ComposableAWEModels
```

# Building a system using Julia

This tutorial builds mechanical systems step by step: a tether, then a winch, then a pulley. Each component is a row of
KiteGeometry.jl, made with keywords, with a model of this package in its `model` column.

## Overview

1. **Define the components:** `Point`s and segments, and if needed `Tether`s, `Winch`es and `Pulley`s
2. **Assemble:** [`system_definition`](@ref) makes a `SystemDefinition` of them
3. **Prepare the run:** [`SymbolicAWEModel`](@ref) takes the definition and the settings, and [`init!`](@ref) builds the ODE
   problem and starts the solver
4. **Simulate:** call [`next_step!`](@ref), and read results with [`run_value`](@ref)

The components have names, such as `:anchor`, and refer to each other by name or by index.

## Step 1: a simple tether

A chain of point masses, connected by springs with damping, hangs from an anchor in a light wind.

```@example tether
using ComposableAWEModels

set_data_path(joinpath(pkgdir(ComposableAWEModels), "data", "winch"))
set = Settings("system.yaml")
set.v_wind = 1.0

n_segments, l_tether = 20, 50.0
nothing # hide
```

First the points. The anchor is fixed, and the others are moved by their forces. The last one has some extra mass.

```@example tether
points = [Point(; name = :anchor, pos_ENU = zeros(3), fixed = true)]
for i in 1:n_segments
    last_one = i == n_segments
    push!(points, Point(; name = last_one ? :tip : Symbol(:p_, i),
                        pos_ENU = [0, 0, i * l_tether / n_segments],
                        extra_mass = last_one ? 1.0 : 0.0))
end
nothing # hide
```

A point with `fixed = true` has the [`DynamicsType`](@ref) `STATIC`, any other one `DYNAMIC`. Its damping and its own air drag
go into a [`PointModel`](@ref) in the `model` column.

Next, the segments. `KiteGeometry.line_segment` makes a row with the stiffness, the diameter and the density, which comes
from the settings. The damping goes into its [`SegmentSpring`](@ref).

```@example tether
unit_stiffness = 614600.0  # force per unit strain [N]
unit_damping = 473.0       # force per unit strain rate [Ns]
diameter = 0.002           # [m]

segments = map(1:n_segments) do i
    KiteGeometry.line_segment(Symbol(:seg_, i), (points[i].name, points[i+1].name), set;
                              diameter, unit_stiffness, model = SegmentSpring(; unit_damping))
end
nothing # hide
```

Now assemble them. The points were defined on a line that goes up from the origin. A `KiteGeometry.Transform` turns them to an
elevation of -80°, seen from the anchor, which it moves to a height of 50 m. It refers to the points by their index, and its
angles are in radians. `KiteGeometry.place!` moves the points.

```@example tether
definition = system_definition("tether", set; points, segments)
transforms = [
    KiteGeometry.Transform(; name = :tf, elevation = deg2rad(-80), azimuth = 0.0, heading = 0.0,
                           base_pos = [0.0, 0.0, 50.0], base_point = 1,
                           rot_point = [length(points) => 1.0], points = collect(eachindex(points))),
]
KiteGeometry.place!(definition, transforms)
definition.points[:tip].pos_ENU
```

Simulate 10 s, with a log of all states:

```@example tether
sam = SymbolicAWEModel(set, definition; transforms)
init!(sam)

steps = 200
logger, state = Logger(sam, steps + 1; precision = Float64), SysState(sam; precision = Float64)
log!(logger, state)
for _ in 1:steps
    next_step!(sam; dt = 0.05)
    update_sys_state!(state, sam)
    log!(logger, state)
end
run_value(sam, :points, :tip, :pos_w)
```

The log can be saved to a file and loaded again. It has the format of KiteUtils.jl:

```@example tether
folder = mktempdir()  # use your own folder instead
save_log(logger, "tether"; path = folder)
states = load_log(joinpath(folder, "tether.arrow")).syslog
round.(extrema(last.(states.Z)); digits = 2)  # lowest and highest position of the tip [m]
```

A new run can go on from any state of the log, here from the one after 5 s:

```@example tether
resumed = SymbolicAWEModel(set, definition; transforms)
init!(resumed)
update_from_sysstate!(resumed, states[101])
foreach(_ -> next_step!(resumed; dt = 0.05), 1:100)
maximum(abs, run_value(resumed, :points, :tip, :pos_w) - run_value(sam, :points, :tip, :pos_w)) < 1e-3  # [m]
```

[`update_from_sysstate!`](@ref) needs a state of the same model, without a `zoom`. The time of the new run starts at zero. Without
the option `precision`, a log has the type `Float32`, and the resumed run is a bit less exact.

## Step 2: adding a winch

To change the length of the tether, group its segments into a `Tether`, and connect it to a `Winch` at the anchor. Its friction
and inertia go into its [`WinchModel`](@ref); without them, the settings count.

```@example tether
tethers = [Tether(; name = :main, segments = [segment.name for segment in segments])]
motor = WinchModel(; coulomb_friction = 122.0, viscous_coefficient = 30.6, inertia_total = 0.024)
winches = [Winch(; name = :winch, tethers = [:main], winch_point = :anchor,
                 gear_ratio = 1.0, drum_radius = 0.11, model = motor)]
definition = system_definition("winch", set; points, segments, tethers, winches)
KiteGeometry.place!(definition, transforms)
nothing # hide
```

Simulate it with a constant torque of -20 Nm. A negative torque reels in, a positive one reels out.

```@example tether
sam = SymbolicAWEModel(set, definition; transforms)
init!(sam)
for _ in 1:100
    next_step!(sam; dt = 0.05, set_values = [-20.0])
end
(; length = unstretched_length(sam), speed = run_value(sam, :winches, :winch, :vel),
   force = winch_force(sam))
```

The brake stops the winch:

```@example tether
set_run_value!(sam, :winches, :winch, :brake, true)
before = only(unstretched_length(sam))
next_step!(sam; dt = 0.5)
only(unstretched_length(sam)) - before
```

A tether does not need a winch. Without one, it has the length that [`set_unstretched_length!`](@ref) gives it.

## Step 3: adding a pulley

A `Pulley` connects two segments that share a point: when one gets shorter, the other one gets longer by the same length.
Here, a pulley with a weight rolls on a rope between two anchors.

```@example pulley
using ComposableAWEModels

set_data_path(joinpath(pkgdir(ComposableAWEModels), "data", "pulley"))
set = Settings("system.yaml")

points = [
    Point(; name = :left, pos_ENU = [0, 0, 2], fixed = true),
    Point(; name = :right, pos_ENU = [2, 0, 2], fixed = true),
    Point(; name = :pulley, pos_ENU = [0.1, 0, 1], extra_mass = 0.1),
    Point(; name = :weight, pos_ENU = [0.1, 0, 0], extra_mass = 0.1),
]
rope(name, ends) =
    KiteGeometry.line_segment(name, ends, set; diameter = 0.004, unit_stiffness = 500.0,
                              model = SegmentSpring(; unit_damping = 50.0))
segments = [
    rope(:to_left, (:pulley, :left)),
    rope(:to_right, (:pulley, :right)),
    rope(:hanging, (:pulley, :weight)),
]
pulleys = [Pulley(; name = :pulley, segments = (:to_left, :to_right),
                  model = PulleyModel(; type = "DYNAMIC"))]

sam = SymbolicAWEModel(set, system_definition("pulley", set; points, segments, pulleys))
init!(sam)
start = run_value(sam, :pulleys, :pulley, :len)
for _ in 1:100
    next_step!(sam)  # 1 / set.sample_freq
end
(; start, now = run_value(sam, :pulleys, :pulley, :len),
   sum = run_value(sam, :pulleys, :pulley, :sum_len))
```

`len` is the length of rope in the first segment, and `sum_len` that in both segments, which stays constant [m].

## Step 4: wings

A wing needs a `Wing`, a `Body` and `SpanwiseStation`s, with a [`WingModel`](@ref), a [`BodyModel`](@ref) and
[`StationModel`](@ref)s. The function `kite_model` in
[`examples/kite_model.jl`](https://github.com/ufechner7/ComposableAWEModels.jl/blob/main/examples/kite_model.jl) builds a kite
with flat plates in code. [Wings and aerodynamics](aerodynamics.md) shows a wing from a YAML file.

## Changing a definition or a run

The rows of a definition can be read and changed by name. A change acts from the next [`init!`](@ref) on:

```@example pulley
sam.definition.points[:weight].extra_mass = 0.2
init!(sam)
run_value(sam, :points, :weight, :extra_mass)
```

The model has its own copy of the definition, so change `sam.definition`, not the one it was made from. During a run, use
[`set_run_value!`](@ref) instead, which acts from the next step on:

```@example pulley
set_run_value!(sam, :segments, :hanging, :rest_length, 0.5)
next_step!(sam)
run_value(sam, :segments, :hanging, :rest_length)
```

The wind, `g_earth` and `cd_tether` can be changed in `sam.set` between two steps.

## Component summary

| Row | Constructor | Model | Purpose |
|---|---|---|---|
| `Point` | `Point(; name, pos_ENU, fixed, extra_mass, model)` | [`PointModel`](@ref) | point mass |
| `KiteGeometry.Segment` | `KiteGeometry.line_segment(name, (point_i, point_j), set; ...)` | [`SegmentSpring`](@ref) | spring with damping |
| `Pulley` | `Pulley(; name, segments, model)` | [`PulleyModel`](@ref) | rope over a sheave |
| `Tether` | `Tether(; name, segments, model)` | [`TetherModel`](@ref) | segments with a common length |
| `Winch` | `Winch(; name, tethers, winch_point, gear_ratio, drum_radius, model)` | [`WinchModel`](@ref) | motor |
| `SpanwiseStation` | `SpanwiseStation(; name, wing, points, model)` | [`StationModel`](@ref) | section of a wing |
| `Wing` | `Wing(; name, pos_ENU, body, model)` | [`WingModel`](@ref) | lifting surface |
| `Body` | `Body(; name, pos_ENU, model)` | [`BodyModel`](@ref) | names the frame of a wing |
| `KiteGeometry.Transform` | `KiteGeometry.Transform(; name, elevation, azimuth, heading, ...)` | | placement |

The fields of a model are `nothing` by default, which means the default value or that of the settings.
