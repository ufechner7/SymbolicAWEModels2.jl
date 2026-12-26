# Copyright (c) 2026 Bart van de Lint, Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Wings of points and segments: the columns of their rows, as in SymbolicAWEModels.jl, so that both read the same files,
# their aerodynamic models, and their frame. A wing has no state of its own: its frame follows from its points.

"""How a wing moves: as a rigid body, which is not supported yet, or by its points."""
@enum WingType RIGID_DYNAMICS PARTICLE_DYNAMICS

"""
    WingModel

The columns of a `wings` row that KiteGeometry.jl does not read itself, each `nothing` where the row leaves it unset. A wing
needs a `dynamics_type`, which must be `PARTICLE_DYNAMICS`, an `aero_mode`, `AeroNone`, `AeroPlate` or `ContinuousAero`, and
the points that define its frame: `origin_idx`, and the two `z_ref_points` and `y_ref_points`, between which the z-axis and
about the y-axis run. Each is one point, a list of points, or a list of points with weights. `drag_corr` is the factor for
the drag of its plates, and `1 + aero_scale_chord` that for all forces of a wing with `ContinuousAero`. The other columns are
for the aerodynamic models and the rigid wings of SymbolicAWEModels.jl.
"""
@kwdef struct WingModel <: KiteGeometry.AbstractModel
    aero_mode::Union{Nothing, String} = nothing
    angular_damping::Union{Nothing, Float64, Vector{Float64}} = nothing
    aero_scale_chord::Union{Nothing, Float64} = nothing
    aero_z_offset::Union{Nothing, Float64} = nothing
    principal_frame_method::Union{Nothing, String} = nothing
    dynamics_type::Union{Nothing, String} = nothing
    origin_idx::Any = nothing
    z_ref_points::Any = nothing
    y_ref_points::Any = nothing
    com::Union{Nothing, Vector{Float64}} = nothing
    unit_inertia::Union{Nothing, AbstractVector} = nothing
    drag_corr::Union{Nothing, Float64} = nothing
    group_points_moment::Union{Nothing, Bool} = nothing
end

KiteGeometry.model_references(::Type{WingModel}) = (
    origin_idx = KiteGeometry.WeightedRefs(:points),
    z_ref_points = (KiteGeometry.WeightedRefs(:points), KiteGeometry.WeightedRefs(:points)),
    y_ref_points = (KiteGeometry.WeightedRefs(:points), KiteGeometry.WeightedRefs(:points)))

"""The points that define the frame of a wing, for KiteGeometry, which puts the body of the wing there."""
KiteGeometry.wing_spec(model::WingModel) =
    KiteGeometry.WingSpec(; particle = wing_dynamics_type(model) == PARTICLE_DYNAMICS, origin = model.origin_idx,
                          model.z_ref_points, model.y_ref_points)

"""The [`WingType`](@ref) of a wing or of its model; `RIGID_DYNAMICS` if it is not given, as in SymbolicAWEModels.jl."""
wing_dynamics_type(wing) = wing_dynamics_type(wing.model)
function wing_dynamics_type(model::WingModel)
    name = uppercase(something(model.dynamics_type, "RIGID_DYNAMICS"))
    types = filter(type -> string(type) == name, instances(WingType))
    isempty(types) && error("unknown dynamics_type of a wing: $(model.dynamics_type)")
    return only(types)
end

"""
    StationModel

The columns of a `spanwise_stations` row that KiteGeometry.jl does not read itself, each `nothing` where the row leaves it
unset. A station needs the `type` `STATIC`. One of a wing with [`AeroPlate`](@ref) is a flat plate: it needs the `chord` and
the direction `y_airf` along the span, both in the frame of the wing, and the `area` [m²], and can have a `twist` [rad]
about `y_airf`. One of a wing with [`ContinuousAero`](@ref) needs two points, at the leading and the trailing edge. The other
columns are for the stations of SymbolicAWEModels.jl that twist by their loads or have a flap.
"""
@kwdef mutable struct StationModel <: KiteGeometry.AbstractModel
    type::Union{Nothing, String} = nothing
    moment_frac::Union{Nothing, Float64} = nothing
    damping::Union{Nothing, Float64} = nothing
    stiffness::Union{Nothing, Float64} = nothing
    bodies::Union{Nothing, Vector{KiteGeometry.NameRef}} = nothing
    flap_bodies::Union{Nothing, Vector{KiteGeometry.NameRef}} = nothing
    flap_points::Union{Nothing, Vector{KiteGeometry.NameRef}} = nothing
    flap_axis::Union{Nothing, Vector{Float64}} = nothing
    chord::Union{Nothing, Vector{Float64}} = nothing
    y_airf::Union{Nothing, Vector{Float64}} = nothing
    area::Union{Nothing, Float64} = nothing
    twist::Union{Nothing, Float64} = nothing
    flap_chord_refs::Union{Nothing, Vector{Vector{Float64}}} = nothing
end

KiteGeometry.model_references(::Type{StationModel}) = (bodies = :bodies, flap_bodies = :bodies, flap_points = :points)

"""
    station_type(station)

The dynamics type of `station`, from its `type`, which must be given.
"""
station_type(station) = row_dynamics_type(station, "station")

"""
    BodyModel

The columns of a `bodies` row that KiteGeometry.jl does not read itself, each `nothing` where the row leaves it unset. The
only bodies that are supported yet are those of wings. They have no mass, and only name the frame of the wing, so none of
these columns has an effect.
"""
@kwdef mutable struct BodyModel <: KiteGeometry.AbstractModel
    wing::Union{Nothing, KiteGeometry.NameRef} = nothing
    angular_damping::Union{Nothing, Float64, Vector{Float64}} = nothing
    world_frame_damping::Union{Nothing, Float64, Vector{Float64}} = nothing
    body_frame_damping::Union{Nothing, Float64, Vector{Float64}} = nothing
    fix_sphere::Union{Nothing, Bool} = nothing
    fix_static::Union{Nothing, Bool} = nothing
    ext_force_w::Union{Nothing, Vector{Float64}} = nothing
    ext_force_b::Union{Nothing, Vector{Float64}} = nothing
    ext_moment_b::Union{Nothing, Vector{Float64}} = nothing
    principal_frame_method::Union{Nothing, String} = nothing
    apparent_mass::Union{Nothing, Float64} = nothing
    com_offset_b::Union{Nothing, Vector{Float64}} = nothing
end

KiteGeometry.model_references(::Type{BodyModel}) = (; wing = :wings)

"""The supertype of the aerodynamic models of a wing."""
abstract type AbstractAeroModel end

"""
    AeroNone()

A wing without aerodynamic forces.
"""
struct AeroNone <: AbstractAeroModel end

"""
    AeroPlate(calc_cl, calc_cd; drag_corr = 1.0)
    AeroPlate()

A wing of flat plates, one for each of its stations: `calc_cl` and `calc_cd` give the lift and the drag coefficient as
functions of the angle of attack in degrees, and the drag is multiplied by `drag_corr`. Without them, they come from the
settings, see [`create_plate_interpolations`](@ref), and `drag_corr` is 0.93. A `drag_corr` in the row of the wing counts
first. They must be valid for all angles that occur, from -180 to 180. `sam.aero[w].drag_corr` of a run can be changed, and
acts from the next step on; the coefficients can be changed only before [`init!`](@ref).
"""
mutable struct AeroPlate{CL, CD} <: AbstractAeroModel
    calc_cl::CL
    calc_cd::CD
    drag_corr::Float64
end
AeroPlate(calc_cl, calc_cd; drag_corr = 1.0) = AeroPlate(calc_cl, calc_cd, Float64(drag_corr))
AeroPlate() = AeroPlate(nothing, nothing; drag_corr = 0.93)

"""The aerodynamic model of `wing` for a run, an own one for each: that of `aero` with its name, or that of its row."""
wing_aero(wing, aero, set) = run_aero(wing_aero_mode(wing, aero), wing, set)
run_aero(mode::AbstractAeroModel, _wing, _set) = mode
function run_aero(mode::AeroPlate, wing, set)
    drag_corr = something(wing.model.drag_corr, mode.drag_corr)
    mode.calc_cl === nothing && set !== nothing || return AeroPlate(mode.calc_cl, mode.calc_cd, drag_corr)
    polars = create_plate_interpolations(set.alpha_cl, set.cl_list, set.cd_list; set.alpha_cd)
    return AeroPlate(polars...; drag_corr)
end

function wing_aero_mode(wing, aero)
    wing.model isa WingModel || error("wing $(wing.name): it needs a WingModel")
    haskey(aero, wing.name) && return aero[wing.name]
    wing.model.aero_mode === nothing && error("wing $(wing.name): it needs an aero_mode, AeroNone, AeroPlate or ContinuousAero")
    key = lowercase(replace(wing.model.aero_mode, "_" => ""))
    key in ("aeronone", "none") && return AeroNone()
    key in ("aeroplate", "plate") && return AeroPlate()
    key in ("continuousaero", "continuous") && return ContinuousAero()
    error("wing $(wing.name): the aero_mode $(wing.model.aero_mode) is not supported yet, only AeroNone, AeroPlate and " *
          "ContinuousAero")
end

"""The points that define the frame of `wing`, a `KiteGeometry.WingFrame`. An error if it has none."""
function wing_frame_points(wing)
    spec = KiteGeometry.wing_spec(wing.model)
    frame = spec === nothing ? nothing : spec.frame
    frame === nothing && error("wing $(wing.name): it needs origin_idx, z_ref_points and y_ref_points")
    return frame
end

"""If `value`, a damping, a force or a flag, is not given or zero."""
is_unset(value) = value === nothing || all(iszero, value)

"""An error if a wing, a station or a body of `definition` is not supported yet, or not possible. `aero` has the aerodynamic
models of the wings."""
function check_wings(definition, aero)
    (; wings, bodies, points, tethers) = definition
    length(aero) == length(wings) || error("the number of wings has changed: make a new SymbolicAWEModel")
    for (wing, mode) in zip(wings, aero)
        mode isa Union{AeroNone, AeroPlate, ContinuousAero} ||
            error("wing $(wing.name): the aerodynamic model $(typeof(mode)) is not supported yet, only AeroNone, AeroPlate " *
                  "and ContinuousAero")
        check_wing(definition, wing)
    end
    owners = [wing.body for wing in wings]
    for (b, body) in enumerate(bodies)
        count(==(b), owners) == 1 || error("body $(body.name): only bodies of one wing are supported yet")
        body.fixed && error("body $(body.name): it cannot be fixed, because it follows the points of its wing")
        for column in (:extra_mass, :world_frame_damping, :body_frame_damping, :fix_sphere, :fix_static, :ext_force_w,
                       :ext_force_b, :ext_moment_b, :apparent_mass)
            is_unset(getproperty(body, column)) ||
                error("body $(body.name): $column is not possible, because it follows the points of its wing")
        end
    end
    for point in points
        point.body === nothing && point.tube === nothing ||
            error("point $(point.name): points on a body or a tube are not supported yet")
    end
    isempty(wings) && return nothing
    # without a wing, it has no effect
    for (kind, items) in (("point", points), ("tether", tethers)), item in items
        item.model isa KiteGeometry.NoModel || is_unset(item.model.body_frame_damping) ||
            error("$kind $(item.name): body_frame_damping is not supported yet")
    end
    check_stations(definition, aero)
    return nothing
end

"""An error if `wing` is not possible."""
function check_wing(definition, wing)
    (; name) = wing
    wing_dynamics_type(wing) == PARTICLE_DYNAMICS ||
        error("wing $name: only the dynamics_type PARTICLE_DYNAMICS is supported yet")
    wing.body === nothing && error("wing $name: it needs a body")
    frame = wing_frame_points(wing)
    difference((a, b)) = KiteGeometry.ref_position(KiteGeometry.Positions(definition.points), b) -
                         KiteGeometry.ref_position(KiteGeometry.Positions(definition.points), a)
    z, y = difference(frame.z_ref_points), difference(frame.y_ref_points)
    norm(cross(y, z)) > 1e-6 * norm(y) * norm(z) ||
        error("wing $name: its z_ref_points and y_ref_points must give two different directions")
    return nothing
end

"""An error if a station of a wing is not possible, or two of them have the same point."""
function check_stations(definition, aero)
    used = Set{Int}()
    for station in definition.spanwise_stations
        (; name) = station
        station.model isa StationModel || error("station $name: it needs a StationModel")
        station_type(station) == STATIC || error("station $name: only the type STATIC is supported yet")
        for column in (:bodies, :flap_bodies, :flap_points)
            value = getproperty(station.model, column)
            value === nothing || isempty(value) || error("station $name: $column are not supported yet")
        end
        for i in station.points
            i in used && error("point $(definition.points[i].name): it can only be once in a station")
            push!(used, i)
        end
        aero[station.wing] isa AeroPlate && check_plate(station)
        aero[station.wing] isa ContinuousAero && length(station.points) != 2 &&
            error("station $name: with ContinuousAero, it needs two points, at the leading and the trailing edge, " *
                  "not $(length(station.points))")
    end
    for (w, (wing, mode)) in enumerate(zip(definition.wings, aero))
        mode isa AeroPlate && check_drag_corr(wing, mode)
        mode isa AeroPlate && !is_unset(wing.model.aero_scale_chord) &&
            error("wing $(wing.name): aero_scale_chord has no effect on plates, use drag_corr or their area")
        mode isa ContinuousAero && check_struts(definition, w)
    end
    return nothing
end

"""An error if the factor for the drag of the plates of `wing` is not possible."""
check_drag_corr(wing, mode) =
    isfinite(mode.drag_corr) && mode.drag_corr >= 0 ||
        error("wing $(wing.name): its drag_corr must be zero or positive, not $(mode.drag_corr)")

"""An error if wing `w` with [`ContinuousAero`](@ref) has too few stations, or an impossible factor for its forces."""
function check_struts(definition, w)
    (; name, model) = definition.wings[w]
    count(station -> station.wing == w, definition.spanwise_stations) >= 2 ||
        error("wing $name: ContinuousAero needs at least two stations")
    scale = something(model.aero_scale_chord, 0.0)
    isfinite(scale) && scale >= -1 || error("wing $name: its aero_scale_chord must be at least -1, not $scale")
    return nothing
end

"""An error if `station` cannot be a flat plate."""
function check_plate(station)
    (; name, model) = station
    (; chord, y_airf, area) = model
    length(station.points) == 1 || error("station $name: a plate needs one point, not $(length(station.points))")
    for (column, value) in pairs((; chord, y_airf))
        value !== nothing && length(value) == 3 && all(isfinite, value) && !iszero(value) ||
            error("station $name: a plate needs three finite numbers as $column, not all of them zero")
    end
    area !== nothing && isfinite(area) && area >= 0 ||
        error("station $name: a plate needs an area that is zero or positive")
    isfinite(something(model.twist, 0.0)) || error("station $name: the twist must be finite")
    return nothing
end

"""The mass of point `i` [kg] without its segments in the definition: its `extra_mass`, or if the wing has no mass at all,
its share of the `mass` of the kite in the settings, as in SymbolicAWEModels.jl."""
function own_point_mass(sam, i)
    own = something(sam.definition.points[i].extra_mass, 0.0)
    (sam.set === nothing || sam.set.mass <= 0 || !iszero(own)) && return own
    for w in eachindex(sam.definition.wings)
        shares = KiteGeometry.wing_mass_shares(sam.definition, w, sam.set.mass)
        haskey(shares, i) && return shares[i]
    end
    return own
end

"""The positions of the points of `sam` or, with `velocity`, their velocities, for KiteGeometry."""
struct RunVectors{S}
    sam::S
    velocity::Bool
end
Base.getindex(vectors::RunVectors, i) = point_state(vectors.sam, i; vectors.velocity)

"""The rotation matrix of wing `w` from its own frame to that of the world, and its origin [m]."""
wing_pose(sam, w) =
    KiteGeometry.wing_frame(RunVectors(sam, false), wing_frame_points(sam.definition.wings[w]))

"""The velocity of the origin of wing `w` [m/s]."""
wing_velocity(sam, w) =
    KiteGeometry.ref_position(RunVectors(sam, true), wing_frame_points(sam.definition.wings[w]).origin)

"""The wing of body `b`."""
body_wing(sam, b) = findfirst(wing -> wing.body == b, sam.definition.wings)::Int

"""If segment `k` is between two points of stations. Then it has no air drag, as in SymbolicAWEModels.jl, because that is a
part of the forces of the wing."""
in_wing(sam, k) = all(i -> any(station -> i in station.points, sam.definition.spanwise_stations), segment_points(sam, k))

"""The numbers of the stations that are plates."""
plate_stations(sam) = [s for (s, station) in enumerate(sam.definition.spanwise_stations)
                       if sam.aero[station.wing] isa AeroPlate]

"""The twist of station `s` [rad], as set or as in the definition."""
station_twist(sam, s) = get(sam.station_twists, sam.definition.spanwise_stations[s].name) do
    something(sam.definition.spanwise_stations[s].model.twist, 0.0)
end

"""The values of the plate of station `s`, see [`PLATE_ROWS`](@ref)."""
function plate_values(sam, s)
    station = sam.definition.spanwise_stations[s]
    (; model) = station
    return Float64[model.area; station_twist(sam, s); model.chord; model.y_airf;
                   sam.aero[station.wing].drag_corr]
end

"""The points and factors whose sum is the direction between two reference points of a wing."""
ref_factors((from, to)) = [[i => -weight for (i, weight) in from]; [i => weight for (i, weight) in to]]

"""The wings of `sam` with plates for its kernel, `nothing` if there are none."""
function plate_wings(sam)
    stations = plate_stations(sam)
    isempty(stations) && return nothing
    (; wings, spanwise_stations) = sam.definition
    used = unique(Int(spanwise_stations[s].wing) for s in stations)
    frames = [wing_frame_points(wings[w]) for w in used]
    return PlateWings([Int(only(spanwise_stations[s].points)) for s in stations],
                      [findfirst(==(spanwise_stations[s].wing), used)::Int for s in stations],
                      [ref_factors(frame.z_ref_points) for frame in frames],
                      [ref_factors(frame.y_ref_points) for frame in frames],
                      [(sam.aero[w].calc_cl, sam.aero[w].calc_cd) for w in used],
                      stack(s -> plate_values(sam, s), stations))
end
