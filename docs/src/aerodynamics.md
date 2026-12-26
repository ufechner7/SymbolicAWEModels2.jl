```@meta
CurrentModule = SymbolicAWEModels2
```

# Wings and aerodynamics

A wing consists of ordinary points and segments, so it can deform. Its `dynamics_type` must be `PARTICLE_DYNAMICS`; rigid wings
are not supported yet. A wing has no state of its own. Its frame follows from its points, see
[Coordinate frames](coordinate_frames.md).

Its **aerodynamic model** gives the forces on its points. Set it with the `aero_mode` of the wing, or in code with the option
`aero` of [`SymbolicAWEModel`](@ref):

| Model | `aero_mode` | Forces |
|---|---|---|
| [`AeroNone`](@ref) | `none` | none |
| [`AeroPlate`](@ref) | `plate` | flat plates, each with a lift and a drag from a table |
| [`ContinuousAero`](@ref) | `continuous` | panels of the Vortex Step Method (VSM) |

## Flat plates

With [`AeroPlate`](@ref), each station is a flat plate on one point. The plate is defined by the direction of its `chord` and
the direction `y_airf` along its span, both in the frame of the wing, and by its `area`. The wind at the point gives the angle
of attack, and tables give the coefficients of lift and drag. By default, these come from `alpha_cl`, `cl_list`, `alpha_cd` and
`cd_list` of the settings.

The `twist` of a plate steers the kite. It can be changed at any time:

```julia
set_run_value!(sam, :spanwise_stations, :left_tip, :twist, deg2rad(5))
```

The example [`kite.jl`](https://github.com/ufechner7/SymbolicAWEModels2.jl/blob/main/examples/kite.jl) flies such a kite.

## Vortex Step Method

With [`ContinuousAero`](@ref), the aerodynamics come from
[VortexStepMethod.jl](https://github.com/OpenSourceAWE/VortexStepMethod.jl).

**Geometry:** each station is a strut, from a point at the leading edge to one at the trailing edge. Between the struts, the
wing is divided into panels, whose corners follow the points.

**Circulation:** [`init!`](@ref) solves the circulation of the panels, and [`next_step!`](@ref) solves it again at the end of
each `vsm_interval`-th step. The solution gives the induced velocity at each panel.

**Forces:** between two solutions, the induced velocity stays constant. The angle of attack and the force of each panel still
follow the motion of the points and the wind, so the aerodynamic damping acts at any time. The force of each panel is
distributed to the points at the leading and at the trailing edge.

Such a wing needs the settings of the VSM, `vsm_set`, by default those of the project file `system.yaml`:

- `spanwise_panel_distribution` must be `BILLOWING`
- `vsm_set` must have exactly one entry in `wings`

What else is not supported is listed in [Differences from SymbolicAWEModels.jl](differences.md#Not-supported-yet).

## Example: a kite with two plates

The kite has three struts and 10 panels, and flies on a tether of 20 m. Its files are in
[`test/data/2plate_kite`](https://github.com/ufechner7/SymbolicAWEModels2.jl/tree/main/test/data/2plate_kite).

```@example kite
using SymbolicAWEModels2
using SymbolicAWEModels2: VortexStepMethod

set_data_path(joinpath(pkgdir(SymbolicAWEModels2), "test", "data", "2plate_kite"))
set = Settings("system.yaml")
set.solver, set.g_earth = "dnordsieckbdf_schur", 0.0
set.abs_tol = set.rel_tol = 1e-4

file = joinpath(get_data_path(), "particle_structural_geometry.yaml")
definition, transforms = load_authoring(file; set)
# a damping in the frame of the wing is not supported yet
foreach(point -> point.model.body_frame_damping = nothing, definition.points)
definition.winches[:main_winch].model.brake = 1.0

vsm_file = joinpath(get_data_path(), "vsm_settings.yaml")
vsm_set = VortexStepMethod.VSMSettings(vsm_file; data_prefix = false)
only(vsm_set.wings).spanwise_panel_distribution = VortexStepMethod.BILLOWING

aero = Dict(:main_wing => ContinuousAero())
sam = SymbolicAWEModel(set, definition; transforms, vsm_set, aero)
init!(sam)
nothing # hide
```

It flies straight ahead for 2 s:

```@example kite
rounded(value) = round(value; digits = 1)
degrees(sam, angle) = rounded(rad2deg(run_value(sam, :wings, :main_wing, angle)))
report(sam) = (; elevation = degrees(sam, :elevation), azimuth = degrees(sam, :azimuth),
                 heading = degrees(sam, :heading), force = rounded(only(winch_force(sam))))
for _ in 1:40
    next_step!(sam; dt = 0.05, vsm_interval = 1)
end
report(sam)  # angles in degrees, force of the tether in N
```

Then the lengths of its steering lines change, and it turns to one side:

```@example kite
lines = (:kcu_steering_left => -0.1, :kcu_steering_right => 0.1)
lengths = Dict(line => run_value(sam, :segments, line, :rest_length) for (line, _) in lines)
for step in 1:40
    for (line, change) in lines
        rest_length = lengths[line] + change * step / 40
        set_run_value!(sam, :segments, line, :rest_length, rest_length)
    end
    next_step!(sam; dt = 0.05, vsm_interval = 1)
end
report(sam)
```

The script [`coupled_2plate_kite.jl`](https://github.com/ufechner7/SymbolicAWEModels2.jl/blob/main/examples/coupled_2plate_kite.jl)
is the full example, with a log.
