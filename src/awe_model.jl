# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The API of SymbolicAWEModels.jl: a `SystemDefinition` from `load_authoring`, simulated step by step with
# `init!` and `next_step!`, and read with `run_value`. So far only for free and fixed points. What is not
# supported is an error, and never ignored silently.

"""The air density at the ground `rho0` [kg/m³] and the height of the ground `height_gnd` [m], see
[`calc_rho`](@ref)."""
struct AtmosphericModel
    rho0::Float64
    height_gnd::Float64
end

"""As AtmosphericModels.jl: `rho_0` at `temp_ref`, scaled to 15 °C."""
AtmosphericModel(set::Settings) =
    AtmosphericModel((15.0 + 273.15) / (set.temp_ref + 273.15) * set.rho_0, set.height_gnd)

"""The wind profile of the settings. For the law 6, it fits the jet to the measured `speeds` at `heights`;
if these are not valid, the coefficients are NaN, and [`reference_wind`](@ref) is an error if there is wind."""
function WindProfile(set::Settings)
    profile = WindProfile(set.profile_law, set.h_ref, set.alpha, set.z0)
    set.profile_law == 6 && jet_data_problem(set.heights, set.speeds) === nothing || return profile
    return WindProfile(profile.law, profile.h_ref, profile.alpha, profile.z0, fit_jet(set.heights, set.speeds))
end

"""All settings that the wind profile depends on. The measured values count only for the law 6."""
profile_settings(set) = (set.profile_law, set.h_ref, set.alpha, set.z0,
                         set.profile_law == 6 ? (set.heights, set.speeds) : nothing)

"""
    SymbolicAWEModel(set, definition::SystemDefinition; transforms = [])

A run of `definition` with the settings `set`, as in SymbolicAWEModels.jl. `set` can be `nothing` for a
model that is only read. The rates of the `transforms`, which `load_authoring` returns, start the points
moving. The model has its own copy of `definition`. Call [`init!`](@ref) before [`next_step!`](@ref), and
read the results with [`run_value`](@ref).

So far only points are supported: a `definition` with segments, tethers, winches, wings or bodies is an
error.
"""
mutable struct SymbolicAWEModel <: KiteUtils.AbstractKiteModel
    const definition::SystemDefinition
    const set::Union{Nothing, Settings}
    const am::Union{Nothing, AtmosphericModel}
    const start_velocities::Vector{SVector{3, Float64}}  # of all points [m/s]
    integrator::Any  # nothing before `init!`
    wind_profile::Union{Nothing, WindProfile}  # that of the integrator
    profile_settings::Any  # a copy of the settings that it was made from
end

function SymbolicAWEModel(set::Union{Nothing, Settings}, definition::SystemDefinition; transforms = [])
    check_supported(definition)
    pose = KiteGeometry.Pose([SVector{3, Float64}(point.pos_ENU) for point in definition.points],
                             SVector{3, Float64}[], SMatrix{3, 3, Float64, 9}[])
    velocities, _, _ = KiteGeometry.transform_velocities(pose, transforms)
    return SymbolicAWEModel(copy(definition), set, set === nothing ? nothing : AtmosphericModel(set),
                            velocities, nothing, nothing, nothing)
end

"""An error if `definition` has a component that this package cannot simulate yet."""
function check_supported(definition)
    blocks = (:segments, :spanwise_stations, :pulleys, :tethers, :winches, :wings, :canopy_faces, :bodies,
              :tubes)
    used = filter(block -> !isempty(getproperty(definition, block)), blocks)
    isempty(used) || error("$(definition.metadata.name): $(join(used, ", ")) are not supported yet, only points")
    return nothing
end

"""The kernel of the points of `sam`."""
function point_kernel(sam::SymbolicAWEModel)
    points = sam.definition.points
    fixed = [point_type(point) == STATIC for point in points]
    all(fixed) && error("$(sam.definition.metadata.name): there is no free point")
    free = zeros(Int, length(points))
    free[.!fixed] .= 1:count(.!fixed)
    moving = points[.!fixed]
    foreach(check_free_point, moving)
    masses = [point.extra_mass for point in moving]
    # per unit mass, and the kernel needs it in Ns/m
    damping = [per_axis(point.world_frame_damping) for point in moving] .* masses
    cd_area = [something(point.drag_coeff, 0.0) * something(point.area, 0.0) for point in moving]
    drag = all(iszero, cd_area) ? nothing : PointDrag(sam.am.rho0, sam.am.height_gnd, WindProfile(sam.set), cd_area)
    mesh = SpringMesh([SVector{3, Float64}(point.pos_ENU) for point in points], free, Tuple{Int, Int}[],
                      Float64[], Float64[], Float64[])
    return SpringKernel(mesh, 1 ./ masses, damping, sam.set.g_earth, nothing, drag)
end

"""An error if the free `point` has no mass, or a property that is not supported yet."""
function check_free_point(point)
    something(point.extra_mass, 0.0) > 0 || error("point $(point.name): a free point needs a positive extra_mass")
    something(point.fix_sphere, false) && error("point $(point.name): fix_sphere is not supported yet")
    something(point.fix_static, false) && error("point $(point.name): fix_static is not supported yet")
    iszero(something(point.apparent_mass, 0.0)) ||
        error("point $(point.name): apparent_mass is not supported yet")
    return nothing
end

"""The wind of the settings, to be multiplied by [`wind_factor`](@ref): the wind [m/s] at the height `h_ref`,
or for the law 6, whose speed comes from the measured values and not from `v_wind`, its direction as a vector of
the length 1. An error if the profile is not supported, or lacks a value. Without wind, it does not matter."""
function reference_wind(set)
    law, h_ref, z0 = set.profile_law, set.h_ref, set.z0
    (law == 0 || iszero(set.wind_vec)) && return set.wind_vec
    if law == 6
        problem = jet_data_problem(set.heights, set.speeds)
        problem === nothing || error("profile_law 6 needs $problem")
        return normalize(set.wind_vec)
    end
    law in 1:3 || error("profile_law is $law: only 0 to 3 and 6 are supported yet")
    h_ref > 0 || error("profile_law $law needs a positive h_ref, not $h_ref")
    law == 1 || 0 < z0 < h_ref || error("profile_law $law needs a z0 between 0 and h_ref = $h_ref, not $z0")
    return set.wind_vec
end

const RUN_DURATION = 1e6  # [s], the end of the time span of the problem: longer than any run

"""
    init!(sam::SymbolicAWEModel; prn = true)

Build the problem of `sam` from its definition and settings, and start it at t = 0. Call it again to start
anew, also after changing a point in `sam.definition`. The solver is `sam.set.solver`, in upper or lower case,
see [`build_solver`](@ref). With `prn`, print the name of the model. Returns the integrator.
"""
function KiteUtils.init!(sam::SymbolicAWEModel; prn = true)
    set, name = sam.set, sam.definition.metadata.name
    set === nothing && error("init!: $name has no settings")
    prn && @info "Initializing $name model..."
    kernel, solver_name = point_kernel(sam), lowercase(set.solver)
    solver = build_solver(solver_name)
    prob = build_problem(kernel, RUN_DURATION, solver_name;
                         velocities = reduce(vcat, sam.start_velocities[kernel.mesh.free .> 0]))
    set_wind!(prob.p, reference_wind(set))
    set_start_rates!(prob)
    sam.integrator = init(prob, solver; step_options(solver)..., abstol = set.abs_tol, reltol = set.rel_tol,
                          save_everystep = false)
    keep_stored_zeros!(sam.integrator.cache)
    sam.wind_profile = WindProfile(set)
    sam.profile_settings = deepcopy(profile_settings(set))
    return sam.integrator
end

"""
    next_step!(sam::SymbolicAWEModel; dt = 1 / sam.set.sample_freq, vsm_interval = 1)

Simulate the next `dt` seconds. A change of the wind or of `g_earth` in `sam.set` acts from this step on. A
change of the wind profile (`profile_law`, `h_ref`, `alpha`, `z0`, and for the law 6 `heights` and `speeds`) is
an error: it needs a new `init!`.
`vsm_interval` is there for the compatibility with SymbolicAWEModels.jl, and has no effect without a wing.
"""
function KiteUtils.next_step!(sam::SymbolicAWEModel; dt = 1 / sam.set.sample_freq, vsm_interval = 1)
    integrator = sam.integrator
    integrator === nothing && error("next_step! called before init!")
    profile_settings(sam.set) == sam.profile_settings ||
        error("next_step!: the wind profile has changed, call init! again")
    wind = reference_wind(sam.set)
    if wind_values(integrator.p) != wind || gravity_value(integrator.p) != sam.set.g_earth
        set_wind!(integrator.p, wind)
        set_gravity!(integrator.p, sam.set.g_earth)
        # as in `simulate`: the multistep methods must not restart
        derivative_discontinuity!(integrator, integrator.alg isa Rodas5P)
    end
    step!(integrator, dt, true)
    code = SciMLBase.check_error(integrator)
    code == SciMLBase.ReturnCode.Success || error("Solver unstable at t = $(round(integrator.t; digits = 4)): $code")
    return nothing
end

"""The position [m] or, with `velocity`, the velocity [m/s] of point `i`."""
function point_state(sam, i; velocity = false)
    points = sam.definition.points
    start = velocity ? sam.start_velocities[i] : SVector{3, Float64}(points[i].pos_ENU)
    point_type(points[i]) == STATIC && return velocity ? zero(start) : start
    sam.integrator === nothing && return start
    u = sam.integrator.u
    f = count(point -> point_type(point) != STATIC, view(points, 1:i))  # its index among the free points
    offset = 3f - 3 + (velocity ? length(u) ÷ 2 : 0)
    return SVector(u[offset + 1], u[offset + 2], u[offset + 3])
end

"""The air drag [N] of point `i`, with the wind of the last step."""
function point_drag(sam, i)
    sam.set === nothing && error("drag_force: the model has no settings")
    point = sam.definition.points[i]
    profile = sam.wind_profile === nothing ? WindProfile(sam.set) : sam.wind_profile
    drag = PointDrag(sam.am.rho0, sam.am.height_gnd, profile,
                     [something(point.drag_coeff, 0.0) * something(point.area, 0.0)])
    wind = sam.integrator === nothing ? reference_wind(sam.set) : SVector{3}(wind_values(sam.integrator.p))
    return point_drag_force(drag, 1, point_state(sam, i), point_state(sam, i; velocity = true), wind)
end

"""The quantities of a point that [`run_value`](@ref) knows, as functions of the model and the index."""
const POINT_QUANTITIES = (
    pos_w = (sam, i) -> point_state(sam, i),
    vel_w = (sam, i) -> point_state(sam, i; velocity = true),
    drag_force = point_drag,
    extra_mass = (sam, i) -> something(sam.definition.points[i].extra_mass, 0.0),
    total_mass = (sam, i) -> something(sam.definition.points[i].extra_mass, 0.0),  # there are no segments
    area = (sam, i) -> something(sam.definition.points[i].area, 0.0),
    drag_coeff = (sam, i) -> something(sam.definition.points[i].drag_coeff, 0.0),
    world_frame_damping = (sam, i) -> per_axis(sam.definition.points[i].world_frame_damping),
    body_frame_damping = (sam, i) -> per_axis(sam.definition.points[i].body_frame_damping),
)

"""
    run_value(sam::SymbolicAWEModel, collection, id, quantity)

The value of `quantity` of the item `id`, a name or an index, of `collection`, as in SymbolicAWEModels.jl.
So far, `collection` must be `:points`, and `quantity` one of $(join(string.(':', keys(POINT_QUANTITIES)), ", ")).
Before [`init!`](@ref), the values are those at the start.
"""
function run_value(sam::SymbolicAWEModel, collection::Symbol, id, quantity::Symbol)
    collection === :points || error("run_value: $collection are not supported yet, only points")
    haskey(POINT_QUANTITIES, quantity) || error("points have no quantity $quantity in a run")
    i = id isa Integer ? Int(id) : KiteGeometry.row_index(sam.definition.points, id)
    return POINT_QUANTITIES[quantity](sam, i)
end
