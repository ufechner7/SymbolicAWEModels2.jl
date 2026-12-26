# Copyright (c) 2026 Bart van de Lint, Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# What a row of the `points` or `segments` block of a structure file holds beyond the columns of KiteGeometry.jl.
# The same as in SymbolicAWEModels.jl, so that both read the same files.

# jetls: disable-next=binding/unused/global -- used by test/test_segment.jl and test/test_tether_init.jl
const KVec3 = MVector{3, Float64}

"""How a point or body moves: by its forces, not at all, with a body, or as prescribed."""
@enum DynamicsType DYNAMIC STATIC BODY_STATIC KINEMATIC

"""
    PointModel

The columns of a `points` row that KiteGeometry.jl does not read itself, each `nothing` where the row
leaves it unset: the damping per unit mass on the body and on the world axes [1/s], one value or one
per axis, the drag `area` [m²] and `drag_coeff`, whether the point is held on a sphere (`fix_sphere`) or
in place (`fix_static`), its position in its body `anchor_b` [m], the `apparent_mass` [kg], and the wing
in whose frame it is damped, `wing_idx` (0: none).
"""
@kwdef mutable struct PointModel <: KiteGeometry.AbstractModel
    body_frame_damping::Union{Nothing, Float64, Vector{Float64}} = nothing
    world_frame_damping::Union{Nothing, Float64, Vector{Float64}} = nothing
    area::Union{Nothing, Float64} = nothing
    drag_coeff::Union{Nothing, Float64} = nothing
    fix_sphere::Union{Nothing, Bool} = nothing
    fix_static::Union{Nothing, Bool} = nothing
    anchor_b::Union{Nothing, Vector{Float64}} = nothing
    apparent_mass::Union{Nothing, Float64} = nothing
    wing_idx::Union{Nothing, KiteGeometry.NameRef} = nothing
    function PointModel(columns...)
        return new(Base.front(columns)..., last(columns) == 0 ? nothing : last(columns))
    end
end

KiteGeometry.model_columns(::Type{PointModel}) = fieldnames(PointModel)
KiteGeometry.model_references(::Type{PointModel}) = (; wing_idx = :wings)

"""
    SegmentSpring

The columns of a `segments` row that KiteGeometry.jl does not read itself, each `nothing` where the row leaves it
unset: the damping force per unit strain rate `unit_damping` [Ns], or this over the `unit_stiffness`,
`damping_per_stiffness` [s], and the stiffness and the damping of a slack segment divided by those of a taut one,
`compression_frac` and `compression_damping_frac`.
"""
@kwdef mutable struct SegmentSpring <: KiteGeometry.AbstractModel
    unit_damping::Union{Nothing, Float64} = nothing
    damping_per_stiffness::Union{Nothing, Float64} = nothing
    compression_frac::Union{Nothing, Float64} = nothing
    compression_damping_frac::Union{Nothing, Float64} = nothing
end

"""
    PulleyModel

The columns of a `pulleys` row that KiteGeometry.jl does not read itself, each `nothing` where the row leaves it unset:
the `type`, which must be `DYNAMIC`, the `efficiency`, the fraction of the tension that the sheave passes on, the
`damping` of the motion of the rope [Ns/m], if the rope is held (`brake`), and the speed `friction_epsilon` [m/s] over
which the friction changes its sign.
"""
@kwdef mutable struct PulleyModel <: KiteGeometry.AbstractModel
    type::Union{Nothing, String} = nothing
    efficiency::Union{Nothing, Float64} = nothing
    damping::Union{Nothing, Float64} = nothing
    brake::Union{Nothing, Bool} = nothing
    friction_epsilon::Union{Nothing, Float64} = nothing
end

KiteGeometry.model_columns(::Type{PulleyModel}) = fieldnames(PulleyModel)

"""
    TetherModel(; body_frame_damping)

The columns of a tether that KiteGeometry does not know, as in SymbolicAWEModels.jl: the body frame damping per unit mass
of its inner points [1/s] that have none themselves. It needs a wing: they are damped in its frame.
"""
@kwdef mutable struct TetherModel <: KiteGeometry.AbstractModel
    body_frame_damping::Union{Nothing, Float64, Vector{Float64}} = nothing
end

KiteGeometry.model_columns(::Type{TetherModel}) = fieldnames(TetherModel)

"""
    TorqueWinch(; friction_epsilon = 6.0)

The dynamics of a winch whose motor has a given torque, as in SymbolicAWEModels.jl, with the width of the smoothing of the
Coulomb friction [rad/s]. The only `dynamics` of a [`WinchModel`](@ref) that are supported yet, and the default.
"""
mutable struct TorqueWinch <: KiteGeometry.AbstractModel  # so that a copy of a definition has its own
    friction_epsilon::Float64
end
TorqueWinch(; friction_epsilon = 6.0) = TorqueWinch(friction_epsilon)

KiteGeometry.document_cell(dynamics::TorqueWinch) =
    Dict{String, Any}("model" => "TorqueWinch", "friction_epsilon" => dynamics.friction_epsilon)

"""The [`TorqueWinch`](@ref) of the `dynamics` of the winch `name`, a table of a structure file or already one. An error if
the table is for other dynamics, or has an entry that is not known."""
torque_winch(dynamics::TorqueWinch, _name) = dynamics
function torque_winch(dynamics::AbstractDict, name)
    get(dynamics, "model", nothing) == "TorqueWinch" ||
        error("winch $name: only the dynamics TorqueWinch are supported yet")
    unknown = setdiff(keys(dynamics), ("model", "friction_epsilon"))
    isempty(unknown) || error("winch $name: TorqueWinch has no field $(join(unknown, ", "))")
    epsilon = get(dynamics, "friction_epsilon", 6.0)
    epsilon isa Real || error("winch $name: friction_epsilon must be a number, not $epsilon")
    return TorqueWinch(epsilon)
end

"""
    WinchModel(; init_vel, brake, speed_controlled, friction_epsilon, coulomb_friction, viscous_coefficient,
               inertia_total, dynamics)

The columns of a winch that KiteGeometry does not know, as in SymbolicAWEModels.jl: the reel-out speed at the start
[m/s], if it is braked, if its speed is set instead of its torque, the width of the smoothing of the Coulomb friction
[rad/s], 6 by default, the Coulomb friction [N], the viscous friction [Ns/m], and the inertia [kg m²]. The missing ones of
the last three come from the settings. `dynamics` can be a [`TorqueWinch`](@ref), in a file a table with the entry
`model: TorqueWinch`, and then its `friction_epsilon` counts. Other dynamics are not supported yet.
"""
@kwdef mutable struct WinchModel <: KiteGeometry.AbstractModel
    init_vel::Union{Nothing, Float64} = nothing
    brake::Union{Nothing, Float64} = nothing
    speed_controlled::Union{Nothing, Bool} = nothing
    friction_epsilon::Union{Nothing, Float64} = nothing
    coulomb_friction::Union{Nothing, Float64} = nothing
    viscous_coefficient::Union{Nothing, Float64} = nothing
    inertia_total::Union{Nothing, Float64} = nothing
    dynamics::Union{Nothing, AbstractDict, TorqueWinch} = nothing
end

KiteGeometry.model_columns(::Type{WinchModel}) = fieldnames(WinchModel)

"""Register the models of this package, so that `load_authoring` reads their columns. Called by `__init__`."""
function register_definition_models()
    KiteGeometry.register_model!(:points, "sam_point", PointModel,
                                 ("1/s", "1/s", "m^2", "-", "-", "-", "m", "kg", "-"); default = true)
    KiteGeometry.register_model!(:segments, "spring", SegmentSpring, ("N*s", "s", "-", "-"); default = true)
    KiteGeometry.register_model!(:pulleys, "sam_pulley", PulleyModel, ("-", "-", "N*s/m", "-", "m/s"); default = true)
    KiteGeometry.register_model!(:tethers, "sam_tether", TetherModel, ("1/s",); default = true)
    KiteGeometry.register_model!(:winches, "sam_winch", WinchModel,
                                 ("m/s", "-", "-", "rad/s", "N", "N*s/m", "kg*m^2", "-"); default = true)
    KiteGeometry.register_model!(:wings, "sam_wing", WingModel,
                                 ("-", "1/s", "-", "m", "-", "-", "-", "-", "-", "m", "m^2", "-", "-"); default = true)
    KiteGeometry.register_model!(:spanwise_stations, "sam_station", StationModel,
                                 ("-", "-", "N*m*s/rad", "N*m/rad", "-", "-", "-", "-", "m", "-", "m^2", "rad", "-");
                                 default = true)
    KiteGeometry.register_model!(:bodies, "sam_body", BodyModel,
                                 ("-", "1/s", "1/s", "1/s", "-", "-", "N", "N", "N*m", "-", "kg", "m"); default = true)
    return nothing
end

"""
    point_type(point)

The dynamics type of `point`: `STATIC` if it is held, `BODY_STATIC` if it rides a body or a tube,
`DYNAMIC` otherwise.
"""
function point_type(point)
    point.fixed && return STATIC
    return isnothing(point.body) && isnothing(point.tube) ? DYNAMIC : BODY_STATIC
end

"""
    pulley_type(pulley)

The dynamics type of `pulley`, from its `type`, which must be given.
"""
pulley_type(pulley) = row_dynamics_type(pulley, "pulley")

"""The dynamics type that the `type` of `item` names, an error if it has none. `kind` is for the error message."""
function row_dynamics_type(item, kind)
    type_name = item.model.type
    type_name === nothing && error("$kind $(item.name): it needs a type")
    name = KiteGeometry.parse_dynamics_type(type_name)
    return only(type for type in instances(DynamicsType) if string(type) == name)
end

"""A damping, given as `nothing`, one number or one per axis, as one number per axis."""
per_axis(::Nothing) = zeros(SVector{3, Float64})
per_axis(value::Real) = SVector{3, Float64}(value, value, value)
per_axis(values::AbstractVector) = SVector{3, Float64}(values)
