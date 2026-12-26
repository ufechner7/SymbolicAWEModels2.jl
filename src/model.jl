# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

"""
    SpringMesh

Point masses joined by springs: the start position [m] of every node, the index of each node
among the free nodes (0 for a fixed node), the springs as pairs of nodes, and each spring's rest
length [m], stiffness [N/m] and damping [Ns/m].
"""
struct SpringMesh
    start::Vector{SVector{3, Float64}}
    free::Vector{Int}
    springs::Vector{Tuple{Int, Int}}
    rest::Vector{Float64}
    stiffness::Vector{Float64}
    damping::Vector{Float64}
end

"""
    WindProfile

How the wind speed depends on the height, see [`wind_factor`](@ref): the number of the `law`, the height
`h_ref` [m] at which the wind is that of the settings, the exponent `alpha` and the surface roughness
`z0` [m]. The laws are those of AtmosphericModels.jl: 0 constant, 1 exponential, 2 logarithmic,
3 a combination of both, 6 a power law with a jet, with the coefficients `jet` of [`jet_speed`](@ref).
"""
struct WindProfile
    law::Int
    h_ref::Float64
    alpha::Float64
    z0::Float64
    jet::NTuple{5, Float64}
end
WindProfile(law, h_ref, alpha, z0) = WindProfile(law, h_ref, alpha, z0, ntuple(_ -> NaN, 5))  # without a jet

"""
    PointDrag

What the air drag of the free nodes themselves depends on: the air density at the ground `rho0`
[kg/m³], the height of the ground `height_gnd` [m], the wind `profile`, and for each free node its drag
coefficient times its area, `cd_area` [m²].
"""
struct PointDrag
    rho0::Float64
    height_gnd::Float64
    profile::WindProfile
    cd_area::Vector{Float64}
end

"""
    SegmentLaw

What the forces of the segments of a [`SymbolicAWEModel`](@ref) depend on besides the numbers in the mesh. For all
of them: the air density at the ground `rho0` [kg/m³], the height of the ground `height_gnd` [m] and the wind
`profile`. For each: the stiffness and the damping of a slack segment divided by those of a taut one,
`compression` and `compression_damping`, and the drag coefficient times the diameter, `drag_width` [m].
"""
struct SegmentLaw
    rho0::Float64
    height_gnd::Float64
    profile::WindProfile
    compression::Vector{Float64}
    compression_damping::Vector{Float64}
    drag_width::Vector{Float64}
end

"""
    RopePulleys

The pulleys of a [`SymbolicAWEModel`](@ref). Each trades rope between its two `segments`. `is_leg` tells for each
segment of the model if it is one of them. `values` has a column for each pulley, see [`PULLEY_ROWS`](@ref).
"""
struct RopePulleys
    segments::Vector{NTuple{2, Int}}
    is_leg::Vector{Bool}
    values::Matrix{Float64}
end

"""
    TetherWinches

The winches of a [`SymbolicAWEModel`](@ref). `segments` are all segments of their tethers, and `ranges` tells for each
winch which of these are its own. Each segment gets the share `shares` of the length that its winch reels out. `sides`
is 1 if the first point of the segment is at the winch, -1 if it is the second one, and 0 for none. `is_leg` tells for
each segment of the model if it is on a winch. The winches start with the `start_speeds` [m/s]. `values` has a column for
each winch, see [`WINCH_ROWS`](@ref), and `masses` is half of the mass of a meter of each of the `segments` [kg/m].
"""
struct TetherWinches
    segments::Vector{Int}
    ranges::Vector{UnitRange{Int}}
    shares::Vector{Float64}
    sides::Vector{Int}
    is_leg::Vector{Bool}
    start_speeds::Vector{Float64}
    values::Matrix{Float64}
    masses::Vector{Float64}
end

"""The `winches` with other `values` and `masses`."""
with_values((; segments, ranges, shares, sides, is_leg, start_speeds)::TetherWinches, values, masses) =
    TetherWinches(segments, ranges, shares, sides, is_leg, start_speeds, values, masses)

"""
    PlateWings

The wings of a [`SymbolicAWEModel`](@ref) with flat plates. Each plate gives a force on one of the `points`, and belongs to
one of the `wings`. For each wing, `z_refs` and `y_refs` are the points and factors whose sum is the direction of its
z-axis and about that of its y-axis, and `polars` the lift and the drag coefficient as functions of the angle of attack in
degrees. `values` has a column for each plate, see [`PLATE_ROWS`](@ref).
"""
struct PlateWings{P <: AbstractVector}
    points::Vector{Int}
    wings::Vector{Int}
    z_refs::Vector{Vector{Pair{Int, Float64}}}
    y_refs::Vector{Vector{Pair{Int, Float64}}}
    polars::P
    values::Matrix{Float64}
end

"""The lift, drag and moment coefficient of a panel, straight between the angles of attack `alpha` [rad]. Beyond them, the
lift and the moment stay and the drag goes on with its last slope, as in the VSM. An angle outside of `low` and `high`
counts as the closest one of them."""
struct PolarTable
    alpha::Vector{Float64}
    coefficients::Vector{SVector{3, Float64}}
    low::Float64
    high::Float64
end

"""What a panel has to do with one of its points, that with the number `strut_point` in `points` of [`PanelWings`](@ref).
The panel has two edges, 1 and 2, each from a leading to a trailing edge corner (LE, TE)."""
struct PanelPoint
    strut_point::Int
    corners::SVector{3, Float64}  # the factors of its position in TE 1, LE 2 and TE 2, each minus LE 1
    air::Float64                  # its share in the apparent wind and in the density of the panel
    force::Float64                # its share of the force of the panel
    couple::Float64               # the factor of the force pair that has the moment of the panel
end

"""
    PanelWings

The wings of a [`SymbolicAWEModel`](@ref) with panels of the vortex step method, for [`ContinuousAero`](@ref). `points` are
the leading and trailing edge points of their struts, and `owners` the wing of each. For each wing, `panels` are the numbers
of its panels, `z_refs` and `y_refs` as in [`PlateWings`](@ref), `spanwise` the direction of its span in its own frame, and
`scales` the factor for its forces.

For each panel, `ranges` are its places in `shares`, `offsets` what the billowing adds to TE 1, LE 2 and TE 2, each minus
LE 1, in the frame of the wing [m], one column for each, and `tables` its coefficients. `values` has a column for each
panel, see [`PANEL_ROWS`](@ref).
"""
struct PanelWings
    points::Vector{Int}
    owners::Vector{Int}
    panels::Vector{UnitRange{Int}}
    z_refs::Vector{Vector{Pair{Int, Float64}}}
    y_refs::Vector{Vector{Pair{Int, Float64}}}
    spanwise::Vector{SVector{3, Float64}}
    scales::Vector{Float64}
    shares::Vector{PanelPoint}
    ranges::Vector{UnitRange{Int}}
    offsets::Vector{SMatrix{3, 3, Float64, 9}}
    tables::Vector{PolarTable}
    values::Matrix{Float64}
end

"""The `wings` with other `values`."""
with_values(wings::PanelWings, values) =
    PanelWings(wings.points, wings.owners, wings.panels, wings.z_refs, wings.y_refs, wings.spanwise, wings.scales,
               wings.shares, wings.ranges, wings.offsets, wings.tables, values)

"""The points and factors of a sum over points, such as the origin of a wing."""
const PointRefs = Vector{Pair{Int, Float64}}

"""The points of a kernel with `body_frame_damping`, and the wings in whose frame it acts. Each vector of the `origins`, `z_refs`,
`y_refs` and `bases` has one entry for each wing."""
struct DampingFrames
    origins::Vector{PointRefs}
    z_refs::Vector{PointRefs}  # whose sum is the direction of the z-axis
    y_refs::Vector{PointRefs}  # and about that of the y-axis
    bases::Vector{Union{Nothing, PointRefs}}  # empty: the origin of the world, nothing: no transform moves the wing
    points::Vector{Int}        # the free nodes that are damped, as indices among all nodes
    wings::Vector{Int}         # of each of these points: the place in the vectors above
    values::Matrix{Float64}    # the coefficients at the start [1/s]: three for each point
end

"""The `frames` with other `values`."""
with_values(frames::DampingFrames, values) =
    DampingFrames(frames.origins, frames.z_refs, frames.y_refs, frames.bases, frames.points, frames.wings, values)
