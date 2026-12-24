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

"""Number of free nodes."""
free_count(mesh::SpringMesh) = count(>(0), mesh.free)

"""
    SpringDrag

What the air drag of the springs depends on: the air density at the ground `rho0` [kg/m³], the
height of the ground `height_gnd` [m], the drag coefficient `cd` and the `diameter` [m].
"""
struct SpringDrag
    rho0::Float64
    height_gnd::Float64
    cd::Float64
    diameter::Float64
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
    SpringModel

A mesh with all that is needed to simulate it: the mass [kg] and the world-frame damping [Ns/m]
of each free node, gravity [m/s², in -z], the air drag of the springs (`nothing`: none), the
`duration` [s], the name of the `solver` (see [`build_solver`](@ref)) and the `solver_options`,
the keyword arguments of `init`. `name` and `rest_label` (how the rest lengths were chosen) are
for the report. See [`load_model`](@ref) to read one from files.
"""
struct SpringModel{Drag <: Union{Nothing, SpringDrag}, Options <: NamedTuple}
    name::String
    mesh::SpringMesh
    masses::Vector{Float64}
    damping::Vector{Float64}
    gravity::Float64
    drag::Drag
    duration::Float64
    solver::String
    solver_options::Options
    rest_label::String
end
