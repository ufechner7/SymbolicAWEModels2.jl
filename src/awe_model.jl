# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The API of SymbolicAWEModels.jl: a `SystemDefinition` from `load_authoring`, simulated step by step with
# `init!` and `next_step!`, and read with `run_value`, see run_values.jl and sys_state.jl. So far only for free
# and fixed points, the segments between them, pulleys, tethers and winches, and wings of these
# points. What is not supported is an error, and never ignored silently.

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

"""The loads on the points of a [`SymbolicAWEModel`](@ref), and what they depend on. [`point_loads!`](@ref) writes
the state and the loads into the same vectors each time, so that [`update_sys_state!`](@ref) allocates nothing."""
mutable struct PointLoads
    # what stays the same until a parameter changes
    const ends::Vector{Tuple{Int, Int}}            # the points of each segment
    const constants::Vector{NTuple{6, Float64}}    # of each segment, see `constant_columns`
    const masses::Vector{Float64}                  # of all points [kg], with those of the segments
    const starts::Vector{SVector{3, Float64}}      # of all points [m]: the fixed ones stay there
    const own_drag::PointDrag                      # of all points, also the fixed ones
    const law::SegmentLaw                          # without the values of the segments, which are in `constants`
    const pulleys::Vector{NTuple{2, Int}}          # the two segments of each
    const rope_masses::Vector{NTuple{2, Float64}}  # half of the mass of a meter of each of them [kg/m]
    const start_lengths::Vector{Float64}           # of the tethers, unstretched [m]
    const tether_winches::Vector{Int}              # the winch of each, 0: none
    # of each segment on a winch: itself, its winch, its share of the length of the winch, half of the mass of a meter of it
    const reels::Vector{Tuple{Int, Int, Float64, Float64}}
    const winch_points::Vector{Int}                # of each winch
    const drums::Vector{NTuple{WINCH_ROWS, Float64}}  # the values of each winch; `set_torques!` changes them
    # the state
    time::Float64                                  # [s]
    gravity::Float64                               # [m/s²]
    wind::SVector{3, Float64}                      # see `reference_wind`
    const positions::Vector{SVector{3, Float64}}   # [m]
    const velocities::Vector{SVector{3, Float64}}  # [m/s]
    const ropes::Vector{NTuple{2, Float64}}        # of each pulley, then of each winch, see `rope_state`
    const tether_lengths::Vector{Float64}          # unstretched [m]
    # as `constants` and `masses`, but with the present lengths of the segments of the pulleys and on the winches
    const live_constants::Vector{NTuple{6, Float64}}
    const live_masses::Vector{Float64}
    const rest_rates::Vector{Float64}              # at which the rest length of each segment grows [m/s]
    # the results [N]
    const drags::Vector{SVector{3, Float64}}
    const forces::Vector{SVector{3, Float64}}
    const tensions::Vector{Float64}
    const pulls::Vector{SVector{3, Float64}}       # of the tethers of each winch at its point
    const wings::WingLoads
end

"""
    SymbolicAWEModel(set, definition::SystemDefinition; transforms = [], aero = Dict(), vsm_set = nothing)

A run of `definition` with the settings `set`, as in SymbolicAWEModels.jl. `set` can be `nothing` for a
model that is only read. The rates of the `transforms`, which `load_authoring` returns, start the points
moving. The model has its own copy of `definition`. Call [`init!`](@ref) before [`next_step!`](@ref), and
read the results with [`run_value`](@ref).

`aero` can have the aerodynamic model of a wing by its name, [`AeroNone`](@ref), [`AeroPlate`](@ref) or
[`ContinuousAero`](@ref), instead of that of its row. `vsm_set` are the settings of VortexStepMethod.jl for the last one, by
default those that the project file names as `vsm_settings`.

So far only points, segments, pulleys, tethers, winches and wings of points are supported: a `definition` with other bodies
or tubes is an error.
"""
mutable struct SymbolicAWEModel <: KiteUtils.AbstractKiteModel
    const definition::SystemDefinition
    const set::Union{Nothing, Settings}
    const aero::Vector{AbstractAeroModel}  # of each wing
    const transforms::KiteGeometry.Rows{KiteGeometry.Transform}  # a copy; the elevation of a wing counts from its base point
    am::Union{Nothing, AtmosphericModel}  # `init!` takes it from the settings again
    const start_velocities::Vector{SVector{3, Float64}}  # of all points [m/s]
    # of all points [m]; `nothing`: the `pos_ENU` of the definition
    const start_positions::Vector{Union{Nothing, SVector{3, Float64}}}
    # of the tethers whose length was set, by their name, because the definition can change [m]; the others have that of the
    # definition
    const tether_lengths::Dict{Symbol, Float64}
    const station_twists::Dict{Symbol, Float64}  # of the stations whose twist was set, by their name [rad]
    # what `set_run_value!` changed since `init!`, by collection, index and quantity
    const parameters::Dict{Tuple{Symbol, Int, Symbol}, Any}
    # of each pulley, then of each winch [m/s]: with which the rope moves on when the brake is released; NaN: not braked
    const held_speeds::Vector{Float64}
    free::Vector{Int}  # the index of each point among the free points, 0: fixed, as in `SpringMesh`
    integrator::Any  # nothing before `init!`
    segments_of::Vector{Vector{Int}}  # the segments of each point, only valid with an integrator, see `point_segments`
    state_changed::Bool  # by `set_run_value!`: the solver must restart
    wind_profile::Union{Nothing, WindProfile}  # that of the integrator
    profile_settings::Any  # a copy of the settings that it was made from
    cd_tether::Float64  # the drag coefficient of the segments in the integrator
    loads::Union{Nothing, PointLoads}  # of the integrator; nothing: to be collected again
    const reel_limits::Vector{Float64}  # of each winch: the least length that it can have reeled out [m], negative
    # the tether of each segment and the `start_length` of each tether, only inside of `with_tether_index`
    tether_index::Union{Nothing, Tuple{Vector{Int}, Vector{Float64}}}
    plates::Any  # the `PlateWings` in the kernel of the integrator, nothing: none
    plate_stations::Vector{Int}  # of these plates
    panels::Any  # the `PanelWings` in the kernel of the integrator, nothing: none
    frames::Union{Nothing, DampingFrames}  # those in the kernel of the integrator, nothing: none
    engines::Vector{Any}  # the `VSMEngine` of each wing in the kernel of the integrator, nothing: another model
    vsm_set::Any  # the settings of VortexStepMethod.jl for the wings with `ContinuousAero`, nothing: none
    steps::Int  # calls of `next_step!` since `init!`
    loaded::Bool  # `update_from_sysstate!` was called after the last step: the next `init!` keeps that state
end

"""
    system_definition(name, set; points, segments, pulleys, tethers, winches, ignore_l0 = false, rows...)

The `SystemDefinition` of rows made in code, as in SymbolicAWEModels.jl. A segment without a rest length gets the distance
of its points, with `ignore_l0` all of them. The two segments of a pulley share the sum of their rest lengths in
proportion to these distances. The `init_stretched_length` of a tether moves its free end, and what hangs from it. `rows`
are other blocks of a `SystemDefinition`, such as `materials`, `wings`, `spanwise_stations` and `bodies`. Only wings need
the settings `set`.
"""
function system_definition(name::AbstractString, set; points = KiteGeometry.Point[],
                           segments = KiteGeometry.Segment[], pulleys = KiteGeometry.Pulley[],
                           tethers = KiteGeometry.Tether[], winches = KiteGeometry.Winch[],
                           ignore_l0 = false, rows...)
    metadata = KiteGeometry.Metadata(; name, n_points = length(points))
    definition = SystemDefinition(; metadata, points, segments, pulleys, tethers, winches, rows...)
    isempty(definition.wings) || KiteGeometry.complete_wings!(definition, set)
    return KiteGeometry.place!(definition; ignore_l0)
end

function SymbolicAWEModel(set::Union{Nothing, Settings}, definition::SystemDefinition; transforms = [], aero = Dict(),
                          vsm_set = nothing)
    models = AbstractAeroModel[wing_aero(wing, aero, set) for wing in definition.wings]
    check_supported(definition, models)
    vsm_set = model_vsm_set(vsm_set, models, set)
    models = AbstractAeroModel[with_engine(mode, definition, w, set, vsm_set) for (w, mode) in enumerate(models)]
    pose = KiteGeometry.Pose([SVector{3, Float64}(point.pos_ENU) for point in definition.points],
                             [SVector{3, Float64}(body.pos_ENU) for body in definition.bodies],
                             SMatrix{3, 3, Float64, 9}[KiteGeometry.quaternion_to_rotation_matrix(body.Q_KA2ENU)
                                                       for body in definition.bodies])
    velocities, _, _ = KiteGeometry.transform_velocities(pose, transforms)
    return SymbolicAWEModel(copy(definition), set, models,
                            KiteGeometry.Rows{KiteGeometry.Transform}(map(copy, transforms)), set === nothing ? nothing : AtmosphericModel(set),
                            velocities, fill!(similar(velocities, Union{Nothing, eltype(velocities)}), nothing),
                            Dict{Symbol, Float64}(), Dict{Symbol, Float64}(), Dict{Tuple{Symbol, Int, Symbol}, Any}(),
                            fill(NaN, length(definition.pulleys) + length(definition.winches)), free_indices(definition),
                            nothing, Vector{Int}[], false, nothing, nothing, NaN, nothing, Float64[], nothing,
                            nothing, Int[], nothing, nothing, Any[], vsm_set, 0, false)
end

"""An error if `definition` has a component that this package cannot simulate yet, or a block that it does not know.
`aero` has the aerodynamic models of the wings."""
function check_supported(definition, aero)
    # canopy_faces are allowed: SymbolicAWEModels.jl does not use them either
    isempty(definition.tubes) || error("$(definition.metadata.name): tubes are not supported yet, only points, segments, " *
                                       "pulleys, tethers, winches and wings")
    isempty(definition.extras) || error("$(definition.metadata.name): unknown blocks: " *
                                        "$(join(keys(definition.extras), ", ")). Only points, segments, pulleys, " *
                                        "tethers, winches and wings are supported")
    check_tethers(definition)
    check_winches(definition)
    check_wings(definition, aero)
    damping_wings(definition)  # an error for a damped point without a wing
    return nothing
end

"""An error if a tether of `definition` has no segments, or one that also belongs to another tether or to a pulley: the
rest length of a segment can follow only from one of them."""
function check_tethers(definition)
    (; tethers, pulleys, segments) = definition
    used = Set{Int}(Int(k) for pulley in pulleys for k in pulley.segments)
    for tether in tethers
        isempty(tether.segments) && error("tether $(tether.name): it needs at least one segment")
        for k in tether.segments
            k in used && error("segment $(segments[k].name): it can only be once in a tether or a pulley")
            push!(used, k)
        end
    end
    return nothing
end

"""An error if a winch of `definition` is not possible: it needs a fixed point, where each of its tethers starts or ends,
and a tether can be on only one winch."""
function check_winches(definition)
    (; winches, tethers, segments, points) = definition
    used = Set{Int}()
    for winch in winches
        (; name, winch_point, model) = winch
        model isa WinchModel || error("winch $name: it needs a WinchModel")
        dynamics = model.dynamics
        dynamics === nothing || torque_winch(dynamics, name)
        point_type(points[winch_point]) == STATIC ||
            error("winch $name: its winch_point $(points[winch_point].name) must be fixed")
        isempty(winch.tethers) && error("winch $name: it needs at least one tether")
        for i in winch.tethers
            i in used && error("tether $(tethers[i].name): it can only be once on a winch")
            push!(used, i)
            # not two segments: then the point is inside of the tether, and the forces of both sides would cancel
            count(k -> winch_point in segments[k].points, tethers[i].segments) == 1 ||
                error("winch $name: the tether $(tethers[i].name) does not start or end at its winch_point")
        end
    end
    return nothing
end

"""The index of each point of `definition` among its free points, 0 for a fixed one."""
function free_indices(definition)
    moving = [point_type(point) != STATIC for point in definition.points]
    return cumsum(moving) .* moving
end

"""The numbers of the segments of each point of `definition`, in ascending order."""
function segments_of_points(definition)
    segments = [Int[] for _ in definition.points]
    for k in eachindex(definition.segments), i in definition.segments[k].points
        push!(segments[Int(i)], k)
    end
    return segments
end

"""The position of point `i` [m] at which [`init!`](@ref) starts it."""
start_position(sam, i) =
    something(sam.start_positions[i], SVector{3, Float64}(sam.definition.points[i].pos_ENU))

"""The kernel of the points, segments, pulleys, winches and wings of `sam`, with their present parameters."""
point_kernel(sam::SymbolicAWEModel) = with_tether_index(() -> make_kernel(sam), sam)

function make_kernel(sam)
    (; set, am) = sam
    (set === nothing || am === nothing) && error("$(sam.definition.metadata.name) has no settings, and so no kernel")
    (; points, segments) = sam.definition
    free = free_indices(sam.definition)
    moving = findall(>(0), free)
    isempty(moving) && error("$(sam.definition.metadata.name): there is no free point")
    foreach(k -> check_segment(sam, k), eachindex(segments))
    foreach(i -> check_point(sam, i), eachindex(points))
    check_pulleys(sam)
    check_winch_values(sam)
    masses = total_masses(sam)[moving]
    foreach((i, mass) -> check_free_point(points[i], mass), moving, masses)
    # per unit mass, and the kernel needs it in Ns/m
    damping = [point_parameter(sam, i, :world_frame_damping) for i in moving] .* masses
    cd_area = [point_parameter(sam, i, :drag_coeff) * point_parameter(sam, i, :area) for i in moving]
    profile = WindProfile(set)
    # also without drag, because it can be set during the run
    drag = PointDrag(am.rho0, am.height_gnd, profile, cd_area)
    constants = [segment_constants(sam, k) for k in eachindex(segments)]
    column(n) = Float64[values[n] for values in constants]
    mesh = SpringMesh([start_position(sam, i) for i in eachindex(points)], free,
                      Tuple{Int, Int}[segment_points(sam, k) for k in eachindex(segments)],
                      column(3), column(1), column(2))
    law = SegmentLaw(am.rho0, am.height_gnd, profile, column(4), column(5), column(6))
    return SpringKernel(mesh, 1 ./ masses, damping, set.g_earth, law, drag, rope_pulleys(sam), tether_winches(sam),
                        plate_wings(sam), panel_wings(sam), damping_frames(sam))
end

"""The pulleys of `sam` for its kernel, `nothing` if there are none."""
function rope_pulleys(sam)
    (; pulleys, segments) = sam.definition
    isempty(pulleys) && return nothing
    legs = [pulley_segments(sam, p) for p in eachindex(pulleys)]
    return RopePulleys(legs, [any(leg -> k in leg, legs) for k in eachindex(segments)],
                       stack(p -> collect(pulley_values(sam, p)), eachindex(pulleys)))
end

"""The winches of `sam` for its kernel, `nothing` if there are none."""
function tether_winches(sam)
    (; winches, segments) = sam.definition
    isempty(winches) && return nothing
    reels = winch_reels(sam)
    used = first.(reels)
    counts = [count(reel -> reel[2] == w, reels) for w in eachindex(winches)]
    ends = cumsum(counts)
    sides = map(reels) do (k, w)
        side = findfirst(==(winches[w].winch_point), segment_points(sam, k))
        side === nothing ? 0 : side == 1 ? 1 : -1
    end
    return TetherWinches(used, UnitRange.(ends .- counts .+ 1, ends), [reel[3] for reel in reels], sides,
                         in.(eachindex(segments), Ref(Set(used))),
                         [last(rope_state(sam, length(sam.definition.pulleys) + w)) for w in eachindex(winches)],
                         stack(w -> collect(winch_values(sam, w)), eachindex(winches)), last.(reels))
end

"""An error if a value of a winch is not possible."""
function check_winch_values(sam)
    for winch in sam.definition.winches
        model = winch.model
        model isa WinchModel || error("winch $(winch.name): it needs a WinchModel")
        # the brake is on above 0.5: a check of only that would accept these
        isfinite(something(model.brake, 0.0)) || error("winch $(winch.name): brake must be a finite number, not $(model.brake)")
        foreach(i -> check_tether_length(sam, i, start_length(sam, i)), winch.tethers)
    end
    for (w, winch) in enumerate(sam.definition.winches), quantity in (WINCH_PARAMETERS..., :init_vel)
        problem = winch_problem(quantity, winch_parameter(sam, w, quantity))
        problem === nothing || error("winch $(winch.name): $quantity must be $problem")
    end
    return nothing
end

"""An error if tether `i` cannot have the unstretched length `len` [m]."""
function check_tether_length(sam, i, len)
    name = sam.definition.tethers[i].name
    isfinite(len) && len > 0 || error("tether $name: its length must be positive and finite, not $len")
    tether_winch(sam, i) == 0 || len >= MIN_TETHER_LENGTH ||
        error("tether $name: on a winch, its length must be at least $MIN_TETHER_LENGTH m, not $len")
    return nothing
end

"""An error if a pulley is not possible."""
function check_pulleys(sam)
    (; pulleys, segments) = sam.definition
    used = Int[]
    for (p, pulley) in enumerate(pulleys)
        pulley_type(pulley) == DYNAMIC || error("pulley $(pulley.name): only the type DYNAMIC is supported")
        for quantity in PULLEY_PARAMETERS
            problem = pulley_problem(quantity, pulley_parameter(sam, p, quantity))
            problem === nothing || error("pulley $(pulley.name): $quantity must be $problem")
        end
        for k in pulley_segments(sam, p)
            k in used && error("segment $(segments[k].name): it can only be once in a pulley")
            push!(used, k)
        end
        check_rope_mass(sam, p)
    end
    return nothing
end

"""An error if a value of point `i`, free or fixed, is not possible."""
function check_point(sam, i)
    for quantity in (:area, :drag_coeff)
        problem = point_problem(quantity, point_parameter(sam, i, quantity))
        problem === nothing || error("point $(sam.definition.points[i].name): $quantity must be $problem")
    end
    return nothing
end

"""An error if the free `point` with the total `mass` [kg] has none, or has a property that is not supported yet."""
function check_free_point(point, mass)
    mass > 0 || error("point $(point.name): a free point needs a positive extra_mass, or a segment with a density")
    model = point.model
    model isa PointModel || error("point $(point.name): a free point needs a PointModel")
    something(model.fix_sphere, false) && error("point $(point.name): fix_sphere is not supported yet")
    something(model.fix_static, false) && error("point $(point.name): fix_static is not supported yet")
    iszero(something(model.apparent_mass, 0.0)) ||
        error("point $(point.name): apparent_mass is not supported yet")
    return nothing
end

"""An error if a value of segment `k` is missing or not possible."""
function check_segment(sam, k)
    name = sam.definition.segments[k].name
    for quantity in SEGMENT_PARAMETERS
        problem = segment_problem(quantity, segment_parameter(sam, k, quantity))
        problem === nothing || error("segment $name: $quantity must be $problem")
    end
    allunique(segment_points(sam, k)) || error("segment $name: its ends are the same point")
    iszero(segment_parameter(sam, k, :unit_damping)) &&
        @warn "segment $name: there is no damping" maxlog = 1 _id = Symbol(name)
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
    init!(sam::SymbolicAWEModel; prn = true, remake_vsm = false, vsm_min_wind = 0.5)

Build the problem of `sam` from its definition and settings, and start it at t = 0. Call it again to start
anew, also after changing `sam.definition`. Of the changes by [`set_run_value!`](@ref), it keeps the
positions and velocities, as the start of these points, the lengths of the tethers and the twists of the stations, and
drops the others. Directly after [`update_from_sysstate!`](@ref), without a step in between, it also keeps the rest of that
state: the ropes of the pulleys, the speeds and torques of the winches, and the circulation. The solver is `sam.set.solver`,
in upper or lower case, see [`build_solver`](@ref). With `prn`, print the name of the model. Returns the integrator.

For wings with [`ContinuousAero`](@ref), it also solves the first circulation, see [`refresh_aero!`](@ref) for
`vsm_min_wind`. With `remake_vsm`, it reads the files of VortexStepMethod.jl again and uses the present `sam.vsm_set`, which is
needed after a change of them or of the wing in the definition.
"""
function KiteUtils.init!(sam::SymbolicAWEModel; prn = true, remake_vsm = false, vsm_min_wind = 0.5)
    set, name = sam.set, sam.definition.metadata.name
    set === nothing && error("init!: $name has no settings")
    check_supported(sam.definition, sam.aero)  # it can have changed
    kept = sam.loaded && sam.integrator !== nothing ? kept_state(sam) : nothing
    start_engines!(sam, remake_vsm)
    kept === nothing || keep_circulation!(sam, kept.gammas)
    prn && @info "Initializing $name model..."
    solver_name = lowercase(set.solver)
    solver = build_solver(solver_name)
    # from here on, the values are those of the definition again
    sam.integrator, sam.state_changed, sam.free = nothing, false, free_indices(sam.definition)
    empty!(sam.parameters)
    # the rope of a pulley starts at rest, also if it is braked from the start, and a winch with its `init_vel`
    (; pulleys, winches) = sam.definition
    resize!(sam.held_speeds, length(pulleys) + length(winches))
    sam.held_speeds .= [[pulley_parameter(sam, p, :brake) ? 0.0 : NaN for p in eachindex(pulleys)]
                        [winch_parameter(sam, w, :brake) ? winch_parameter(sam, w, :init_vel) : NaN
                         for w in eachindex(winches)]]
    sam.loads = nothing
    sam.am = AtmosphericModel(set)
    # before the solver starts, because it needs the accelerations at the start
    refresh_aero!(sam; vsm_min_wind)
    kernel = point_kernel(sam)
    prob = build_problem(kernel, RUN_DURATION, solver_name;
                         velocities = reduce(vcat, sam.start_velocities[kernel.mesh.free .> 0]))
    sam.plates, sam.plate_stations, sam.panels = kernel.wings, plate_stations(sam), kernel.panel_wings
    sam.frames = kernel.frames
    sam.engines = [mode isa ContinuousAero ? mode.engine : nothing for mode in sam.aero]
    set_wind!(prob.p, reference_wind(set))
    set_start_rates!(prob)
    integrator = init(prob, solver; step_options(solver)..., abstol = set.abs_tol, reltol = set.rel_tol,
                      save_everystep = false)
    keep_stored_zeros!(integrator.cache)
    sam.wind_profile = WindProfile(set)
    sam.profile_settings = deepcopy(profile_settings(set))
    sam.cd_tether = set.cd_tether
    sam.segments_of = segments_of_points(sam.definition)
    sam.integrator = integrator
    resize!(sam.reel_limits, length(winches))
    foreach(w -> set_reel_limit!(sam, w), eachindex(winches))
    sam.steps = 0
    kept === nothing || keep_ropes!(sam, kept)
    return integrator
end

"""What [`init!`](@ref) keeps of the state after [`update_from_sysstate!`](@ref), besides the points, the tethers and the
twists, which it always keeps."""
function kept_state(sam)
    (; pulleys, winches) = sam.definition
    ropes = length(pulleys) + length(winches)
    length(sam.held_speeds) == ropes ||
        error("init!: the number of pulleys or winches has changed after update_from_sysstate!")
    states = [rope_state(sam, p) for p in 1:ropes]
    return (; lengths = first.(states), speeds = [shown_speed(sam, p, last(states[p])) for p in 1:ropes],
              torques = [winch_parameter(sam, w, :set_value) for w in eachindex(winches)],
              gammas = [mode isa ContinuousAero && mode.engine !== nothing ? copy(mode.gamma) : Float64[] for mode in sam.aero])
end

"""Let the solve of the circulation start from `gammas`, for each wing whose number of panels is still the same."""
function keep_circulation!(sam, gammas)
    for (mode, gamma) in zip(sam.aero, gammas)
        mode isa ContinuousAero && length(mode.gamma) == length(gamma) && copyto!(mode.gamma, gamma)
    end
    return nothing
end

"""Put the pulleys and winches of the new run of `sam` into the state from [`kept_state`](@ref)."""
function keep_ropes!(sam, (; lengths, speeds, torques))
    pulleys = length(sam.definition.pulleys)
    for p in 1:pulleys
        set_rope_state!(sam, p, :len, lengths[p])
        set_rope_state!(sam, p, :vel, speeds[p])
    end
    foreach(w -> set_winch_speed!(sam, w, speeds[pulleys + w]), eachindex(torques))
    isempty(torques) || set_torques!(sam, torques)
    return nothing
end

"""The time between two samples [s], from the settings of `sam`."""
function sample_time(sam)
    set = sam.set
    set === nothing && error("next_step!: $(sam.definition.metadata.name) has no settings")
    return 1 / set.sample_freq
end

"""
    next_step!(sam::SymbolicAWEModel; set_values = nothing, dt = 1 / sam.set.sample_freq, vsm_interval = 1,
               vsm_min_wind = 0.5, vsm_warn_on_fail = false)

Simulate the next `dt` seconds, with the torques `set_values` [Nm] of the motors of all winches, positive to reel out.
`nothing` keeps the last ones, and [`init!`](@ref) sets them to 0. A change of the wind, of `g_earth` or of `cd_tether` in `sam.set`,
or of the `drag_corr` of an [`AeroPlate`](@ref) in `sam.aero`, acts from this step on. A change of the wind profile (`profile_law`, `h_ref`, `alpha`, `z0`, and for the law 6 `heights` and
`speeds`) is an error: it needs a new `init!`.

The `vsm` options are only for wings with [`ContinuousAero`](@ref): at the end of each `vsm_interval`-th step since `init!`,
the circulation is solved, never if it is 0. See [`refresh_aero!`](@ref) for the other two.
"""
function KiteUtils.next_step!(sam::SymbolicAWEModel; set_values = nothing, dt = sample_time(sam), vsm_interval = 1,
                              vsm_min_wind = 0.5, vsm_warn_on_fail = false)
    integrator, set = sam.integrator, sam.set
    # `init!` needs the settings, so without them there is no integrator
    (integrator === nothing || set === nothing) && error("next_step! called before init!")
    profile_settings(set) == sam.profile_settings ||
        error("next_step!: the wind profile has changed, call init! again")
    set_values === nothing || set_torques!(sam, set_values)
    update_drag_corr!(sam)
    wind = reference_wind(set)
    if wind_values(integrator.p) != wind || gravity_value(integrator.p) != set.g_earth ||
       sam.cd_tether != set.cd_tether
        set_wind!(integrator.p, wind)
        set_gravity!(integrator.p, set.g_earth)
        if sam.cd_tether != set.cd_tether
            sam.cd_tether = set.cd_tether
            sam.loads = nothing
            with_tether_index(() -> foreach(k -> write_segment!(sam, k), eachindex(sam.definition.segments)), sam)
        end
        # the multistep methods must not restart: their first step has order 1, which makes the error larger
        derivative_discontinuity!(integrator, integrator.alg isa Rodas5P)
    end
    sam.state_changed && restart!(sam)
    sam.loaded = false
    if isempty(sam.reel_limits)
        step!(integrator, dt, true)
    else
        first_place = 3 * (maximum(sam.free) + length(sam.definition.pulleys)) + 1
        w = step_winches!(integrator, dt, first_place, sam.reel_limits)
        w == 0 || error_reeled_in(sam, w)
    end
    code = SciMLBase.check_error(integrator)
    code == SciMLBase.ReturnCode.Success || error("Solver unstable at t = $(round(integrator.t; digits = 4)): $code")
    sam.steps += 1
    vsm_interval != 0 && sam.steps % vsm_interval == 0 && refresh_aero!(sam; vsm_min_wind, vsm_warn_on_fail)
    return nothing
end

"""Simulate the next `dt` seconds, as `step!(integrator, dt, true)`, but stop after a step of the solver with which a winch
has reeled out less than its limit in `limits` [m]. Returns this winch, or 0. The state has the length reeled out by the
first winch at `first_place`."""
function step_winches!(integrator, dt, first_place, limits)
    dt < 0 && error("next_step!: dt must not be negative, but is $dt")
    stop = integrator.t + dt
    SciMLBase.add_tstop!(integrator, stop)
    while integrator.t < stop
        step!(integrator)
        integrator.sol.retcode in (SciMLBase.ReturnCode.Default, SciMLBase.ReturnCode.Success) || break
        for (w, limit) in enumerate(limits)
            integrator.u[first_place + 3 * (w - 1)] < limit && return w
        end
    end
    return 0
end

"""The error that winch `w` has reeled in its shortest tether."""
function error_reeled_in(sam, w)
    winch = sam.definition.winches[w]
    i = argmin(i -> unstretched_length(sam, i), winch.tethers)
    error("winch $(winch.name): it has reeled in the whole tether $(sam.definition.tethers[i].name), up to " *
          "$MIN_TETHER_LENGTH m, before t = $(round(sam.integrator.t; digits = 4))")
end

"""Set the least length that winch `w` can have reeled out, from the present start lengths of its tethers."""
function set_reel_limit!(sam, w)
    sam.reel_limits[w] = MIN_TETHER_LENGTH - minimum(i -> start_length(sam, i), sam.definition.winches[w].tethers)
    return nothing
end

"""Restart the solver of `sam` at the present time, after a jump of the state."""
function restart!(sam)
    integrator = sam.integrator
    prob = integrator.sol.prob
    if prob isa SciMLBase.DAEProblem  # it needs the rates that belong to the new state
        rates = zero(integrator.u)
        prob.f(rates, zero(rates), integrator.u, integrator.p, integrator.t)  # 0 - f(u, p, t)
        integrator.du .= .-rates
    end
    SciMLBase.reinit!(integrator, copy(integrator.u); t0 = integrator.t, tf = RUN_DURATION, reset_dt = true)
    keep_stored_zeros!(integrator.cache)
    sam.state_changed = false
    return nothing
end
