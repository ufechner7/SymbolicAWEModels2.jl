# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Reading and writing the values of a run, as in SymbolicAWEModels.jl.

"""The places of the position or, with `velocity`, of the velocity of point `i` in the state."""
function state_range(sam, i; velocity = false)
    offset = 3sam.free[i] - 3 + (velocity ? length(sam.integrator.u) ÷ 2 : 0)
    return offset+1:offset+3
end

"""The position [m] or, with `velocity`, the velocity [m/s] of point `i`."""
function point_state(sam, i; velocity = false)
    start = velocity ? sam.start_velocities[i] : start_position(sam, i)
    point_type(sam.definition.points[i]) == STATIC && return velocity ? zero(start) : start
    sam.integrator === nothing && return start
    return SVector{3, Float64}(view(sam.integrator.u, state_range(sam, i; velocity)))
end

"""The wind that belongs to [`wind_at`](@ref), and its profile: those of the last step, or before `init!` those of
the settings."""
function run_wind(sam)
    sam.set === nothing && error("$(sam.definition.metadata.name) has no settings, and so no wind")
    sam.integrator === nothing && return reference_wind(sam.set), WindProfile(sam.set)
    return SVector{3, Float64}(wind_values(sam.integrator.p)), something(sam.wind_profile)  # `init!` sets both
end

"""The wind [m/s] at point `i`."""
function point_wind(sam, i)
    wind, profile = run_wind(sam)
    return wind_at(profile, point_state(sam, i)[3], wind)
end

"""The numbers of the two points of segment `k`."""
segment_points(sam, k) = Int.(sam.definition.segments[k].points)

"""The vector from the first to the second point of segment `k` [m], and the difference of their velocities [m/s]."""
function segment_state(sam, k)
    a, b = segment_points(sam, k)
    return point_state(sam, b) - point_state(sam, a),
           point_state(sam, b; velocity = true) - point_state(sam, a; velocity = true)
end

"""The numbers of the two segments of pulley `p`."""
pulley_segments(sam, p) = Int.(sam.definition.pulleys[p].segments)

"""The places of the length of pulley `p` and of its rate in the state. The pulleys follow the free points, and the
winches follow the pulleys: that of winch `w` is `p = length(pulleys) + w`, here and in the next functions."""
function rope_places(sam, p)
    place = 3 * (maximum(sam.free) + p) - 2
    return place, place + length(sam.integrator.u) ÷ 2
end

"""The length of rope in the first segment of pulley `p` [m], and its rate [m/s]. For a winch, the length that it has
reeled out since the start."""
function rope_state(sam, p)
    w = p - length(sam.definition.pulleys)
    if sam.integrator === nothing && w > 0
        return 0.0, winch_parameter(sam, w, :brake) ? 0.0 : winch_parameter(sam, w, :init_vel)
    end
    sam.integrator === nothing &&
        return segment_parameter(sam, first(pulley_segments(sam, p)), :rest_length), 0.0
    len, rate = rope_places(sam, p)
    return Float64(sam.integrator.u[len]), Float64(sam.integrator.u[rate])
end

"""The `vel` of pulley `p` [m/s], whose rope moves at the `rate`. While it is braked, that is not 0 but the speed with
which the rope moves on when the brake is released, as in SymbolicAWEModels.jl."""
shown_speed(sam, p, rate) = isnan(sam.held_speeds[p]) ? rate : sam.held_speeds[p]

"""The length of the whole rope of pulley `p` [m]."""
rope_length(sam, p) = sum(k -> segment_parameter(sam, k, :rest_length), pulley_segments(sam, p))

"""The pulley of segment `k`, and if `k` is its first or second segment; zeros if there is none."""
function segment_pulley(sam, k)
    for p in eachindex(sam.definition.pulleys)
        side = findfirst(==(k), pulley_segments(sam, p))
        side === nothing || return p, side
    end
    return 0, 0
end

"""The numbers of the segments of tether `i`."""
tether_segments(sam, i) = Int.(sam.definition.tethers[i].segments)

"""The tether of segment `k`, 0 if there is none."""
function segment_tether(sam, k)
    sam.tether_index === nothing || return first(sam.tether_index)[k]
    return something(findfirst(tether -> k in tether.segments, sam.definition.tethers), 0)
end

"""Call `f()`, during which [`segment_tether`](@ref) and [`start_length`](@ref) are looked up instead of calculated. For
code that needs the parameters of all segments: else, its time would grow with the square of their number. `f` must not
change the lengths of the tethers. The index is not kept, because the definition can change at any time before `init!`."""
function with_tether_index(f, sam)
    sam.tether_index === nothing || return f()
    tethers = zeros(Int, length(sam.definition.segments))
    for i in eachindex(sam.definition.tethers), k in tether_segments(sam, i)
        tethers[k] = i
    end
    sam.tether_index = tethers, Float64[start_length(sam, i) for i in eachindex(sam.definition.tethers)]
    try
        return f()
    finally
        sam.tether_index = nothing
    end
end

"""The winch of tether `i`, 0 if there is none."""
tether_winch(sam, i) = something(findfirst(winch -> i in winch.tethers, sam.definition.winches), 0)

"""The unstretched length of tether `i` [m] without what its winch has reeled out, as set, or the sum of the rest lengths
of its segments in the definition. The parameter `:len` counts only until the next `init!`."""
function start_length(sam, i)
    sam.tether_index === nothing || return last(sam.tether_index)[i]
    len = get(sam.parameters, (:tethers, i, :len), nothing)
    len === nothing || return len::Float64
    return get(sam.tether_lengths, sam.definition.tethers[i].name) do
        sum(k -> something(sam.definition.segments[k].rest_length, 0.0), tether_segments(sam, i))
    end
end

"""The present unstretched length of tether `i` [m]."""
function unstretched_length(sam, i)
    w = tether_winch(sam, i)
    return start_length(sam, i) + (w == 0 ? 0.0 : first(rope_state(sam, length(sam.definition.pulleys) + w)))
end

"""Each segment on a winch, with its winch, its share of the length that this reels out, and half of the mass of a meter of
it [kg/m]. Those of the first winch come first."""
winch_reels(sam) = Tuple{Int, Int, Float64, Float64}[
    (k, w, 1 / length(sam.definition.tethers[i].segments), rope_mass(sam, k))
    for (w, winch) in enumerate(sam.definition.winches) for i in winch.tethers for k in tether_segments(sam, i)]

"""
    unstretched_length(sam::SymbolicAWEModel)

The unstretched length of each tether [m].
"""
unstretched_length(sam::SymbolicAWEModel) = [unstretched_length(sam, i) for i in eachindex(sam.definition.tethers)]

"""The present length of the segments of tether `i` end to end [m]."""
stretched_length(sam, i) = sum(k -> norm(first(segment_state(sam, k))), tether_segments(sam, i))

"""
    tether_length(sam::SymbolicAWEModel)

The present stretched length of each tether [m].
"""
tether_length(sam::SymbolicAWEModel) = [stretched_length(sam, i) for i in eachindex(sam.definition.tethers)]

"""The present rest length of segment `k` [m], and the rate at which it grows [m/s]: that of a pulley changes."""
function live_rest_length(sam, k)
    i = segment_tether(sam, k)
    w = i == 0 ? 0 : tether_winch(sam, i)
    if w > 0
        len, rate = rope_state(sam, length(sam.definition.pulleys) + w)
        share = 1 / length(sam.definition.tethers[i].segments)
        return segment_parameter(sam, k, :rest_length) + share * len, share * rate
    end
    p, side = segment_pulley(sam, k)
    p == 0 && return segment_parameter(sam, k, :rest_length), 0.0
    len, rate = rope_state(sam, p)
    return side == 1 ? (len, rate) : (rope_length(sam, p) - len, -rate)
end

"""The tension of segment `k` [N], negative for a compressive force."""
function segment_tension(sam, k)
    delta, speed = segment_state(sam, k)
    rest, rest_rate = live_rest_length(sam, k)
    return rope_tension(with_rest_length(segment_constants(sam, k), rest), delta, speed, rest_rate)
end

"""The tension [N] of a segment with the `constants`, from the difference `delta` of the positions of its points and of
their velocities, `speed`. Its rest length grows with the `rest_rate` [m/s]."""
@noinline function rope_tension(constants, delta, speed, rest_rate) # not inlined, so that each caller rounds the same
    len = norm(delta)
    return spring_tension(constants, len, dot(speed, delta / len) - rest_rate)
end

"""The [`PointLoads`](@ref) of `sam`, for [`point_loads!`](@ref) to fill in. During a run, they are kept until a
parameter changes, because it takes much longer to collect the parameters than to calculate the loads."""
function collect_loads(sam)
    (; loads) = sam  # read once, so that the compiler knows that it is not `nothing`
    return loads === nothing ? with_tether_index(() -> make_loads(sam), sam) : loads
end

function make_loads(sam)
    (; set, am) = sam
    (set === nothing || am === nothing) && error("$(sam.definition.metadata.name) has no settings, and so no loads")
    points, segments = eachindex(sam.definition.points), eachindex(sam.definition.segments)
    pulleys, tethers = eachindex(sam.definition.pulleys), eachindex(sam.definition.tethers)
    winches = sam.definition.winches
    constants, masses = [segment_constants(sam, k) for k in segments], total_masses(sam)
    wind, profile = run_wind(sam)
    (; rho0, height_gnd) = am
    cd_areas = Float64[point_parameter(sam, i, :drag_coeff) * point_parameter(sam, i, :area) for i in points]
    vectors() = zeros(SVector{3, Float64}, length(points))
    loads = PointLoads([segment_points(sam, k) for k in segments], constants,
                       masses, [start_position(sam, i) for i in points],
                       PointDrag(rho0, height_gnd, profile, cd_areas),
                       SegmentLaw(rho0, height_gnd, profile, Float64[], Float64[], Float64[]),
                       [pulley_segments(sam, p) for p in pulleys],
                       [map(k -> rope_mass(sam, k), pulley_segments(sam, p)) for p in pulleys],
                       [start_length(sam, i) for i in tethers], [tether_winch(sam, i) for i in tethers], winch_reels(sam),
                       Int[winch.winch_point for winch in winches], [winch_values(sam, w) for w in eachindex(winches)],
                       0.0, set.g_earth, wind, vectors(), vectors(),
                       [rope_state(sam, p) for p in 1:length(pulleys)+length(winches)],
                       unstretched_length(sam), copy(constants), copy(masses),
                       [last(live_rest_length(sam, k)) for k in segments],
                       vectors(), vectors(), zeros(length(segments)), zeros(SVector{3, Float64}, length(winches)),
                       wing_loads(sam))
    # before `init!`, the definition and the settings can still change
    sam.integrator === nothing || (sam.loads = loads)
    return loads
end

"""Write the present state of `sam` into `loads`."""
function read_state!(loads, sam)
    sam.integrator === nothing || return read_integrator!(loads, sam.free, sam.integrator)
    loads.positions .= loads.starts
    loads.velocities .= (point_state(sam, i; velocity = true) for i in eachindex(loads.starts))
    return nothing
end

# A function of its own, because the type of the integrator is not known before: here it is, so that nothing is
# allocated. It must not return a number, which would be.
function read_integrator!(loads, free, integrator)
    state, half = integrator.u, length(integrator.u) ÷ 2
    loads.time = integrator.t
    loads.gravity = gravity_value(integrator.p)
    loads.wind = SVector{3, Float64}(wind_values(integrator.p))
    node(f, offset) = SVector(state[offset + 3 * f - 2], state[offset + 3 * f - 1], state[offset + 3 * f])
    for (i, f) in enumerate(free)
        loads.positions[i] = f == 0 ? loads.starts[i] : node(f, 0)
        loads.velocities[i] = f == 0 ? zero(SVector{3, Float64}) : node(f, half)
    end
    isempty(loads.ropes) || read_ropes!(loads, state, half, 3 * maximum(free))
    return nothing
end

"""Write the present state of the pulleys and of the winches into `loads`, and the constants and masses that
depend on it. The `state` of the first one follows the places `first`, and that of its rate `half` places later."""
function read_ropes!(loads, state, half, first)
    (; ends, constants, live_constants, live_masses, rest_rates, ropes) = loads
    copyto!(live_masses, loads.masses)
    for (p, legs) in enumerate(loads.pulleys)
        place = first + 3 * p - 2
        len, rate = ropes[p] = (state[place], state[half + place])
        moved = len - constants[legs[1]][3]
        for (k, share, change, rest_rate) in zip(legs, loads.rope_masses[p], (moved, -moved), (rate, -rate))
            live_constants[k] = with_rest_length(constants[k], constants[k][3] + change)
            rest_rates[k] = rest_rate
            for i in ends[k]
                live_masses[i] += share * change
            end
        end
    end
    npulleys = length(loads.pulleys)
    for p in npulleys+1:length(ropes)
        place = first + 3 * p - 2
        ropes[p] = (state[place], state[half + place])
    end
    for (k, w, share, mass) in loads.reels
        len, rate = ropes[npulleys + w]
        live_constants[k] = with_rest_length(constants[k], constants[k][3] + share * len)
        rest_rates[k] = share * rate
        for i in ends[k]
            live_masses[i] += mass * share * len
        end
    end
    for (i, w) in enumerate(loads.tether_winches)
        w == 0 || (loads.tether_lengths[i] = loads.start_lengths[i] + ropes[npulleys + w][1])
    end
    return nothing
end

"""The forces on all points [N], also on the fixed ones: the air drag, with half of that of each segment, and the
net force of it, the segments, the weight and the plates of wings. The damping of the points is not a force here, as in
SymbolicAWEModels.jl. Also the tension of all segments, the pull of the tethers at each
winch [N], and the state of the wings. During a run, the next call overwrites the result."""
function point_loads!(sam)
    loads = collect_loads(sam)
    read_state!(loads, sam)
    sum_loads!(loads)
    return loads
end

"""Calculate the forces and tensions in `loads` from the state there."""
function sum_loads!(loads)
    (; own_drag, law, wind, gravity, positions, velocities, drags, forces, tensions) = loads
    for i in eachindex(positions)
        drags[i] = point_drag_force(own_drag, own_drag.cd_area[i], positions[i], velocities[i], wind)
        forces[i] = SVector(0.0, 0.0, -gravity * loads.live_masses[i])
    end
    for (k, (a, b)) in enumerate(loads.ends)
        constants = loads.live_constants[k]
        delta = positions[b] - positions[a]
        len = norm(delta)
        unit = delta / len
        half_drag = drag_force(law, constants, positions[a], positions[b], velocities[a], velocities[b], wind, len,
                               unit) / 2
        tensions[k] = rope_tension(constants, delta, velocities[b] - velocities[a], loads.rest_rates[k])
        pull = tensions[k] * unit
        drags[a] += half_drag
        drags[b] += half_drag
        forces[a] += pull
        forces[b] -= pull
    end
    forces .+= drags
    fill!(loads.pulls, zero(eltype(loads.pulls)))
    for (k, w, _, _) in loads.reels
        a, b = loads.ends[k]
        loads.winch_points[w] in (a, b) || continue
        delta = positions[b] - positions[a]
        pull = tensions[k] * delta / norm(delta)
        loads.pulls[w] += a == loads.winch_points[w] ? pull : -pull
    end
    isempty(loads.wings.states) || add_wing_loads!(loads)
    return nothing
end

"""Half of the mass of a meter of segment `k` [kg/m]."""
rope_mass(sam, k) = segment_parameter(sam, k, :density) * π * (segment_parameter(sam, k, :diameter) / 2)^2 / 2

"""The mass of half of segment `k` [kg], which each of its points carries, for the rest length of the definition."""
segment_half_mass(sam, k) = rope_mass(sam, k) * segment_parameter(sam, k, :rest_length)

"""The mass of each point [kg]: its own, and half of that of each of its segments, as [`point_mass`](@ref)."""
function total_masses(sam)
    masses = Float64[point_parameter(sam, i, :extra_mass) for i in eachindex(sam.definition.points)]
    for k in eachindex(sam.definition.segments), i in segment_points(sam, k)
        masses[i] += segment_half_mass(sam, k)
    end
    return masses
end

"""The mass of point `i` [kg] with the rest lengths of the definition. With `half_mass = live_half_mass`, it is the
present one, which differs if one of its segments runs over a pulley or is on a winch."""
point_mass(sam, i; half_mass = segment_half_mass) =
    point_parameter(sam, i, :extra_mass) +
    sum(k -> half_mass(sam, k), point_segments(sam, i); init = 0.0)

"""The numbers of the segments of point `i`. They are looked up during a run. Before [`init!`](@ref), the definition can
still change, so they are searched, without collecting those of the other points."""
point_segments(sam, i) =
    sam.integrator === nothing ? Iterators.filter(k -> i in segment_points(sam, k), eachindex(sam.definition.segments)) :
                                 sam.segments_of[i]

"""The present mass of half of segment `k` [kg]."""
live_half_mass(sam, k) = rope_mass(sam, k) * first(live_rest_length(sam, k))

"""The `quantity` of point `i`, as set since `init!`, or as in the definition."""
point_parameter(sam, i, quantity) = get(sam.parameters, (:points, i, quantity)) do
    quantity === :extra_mass && return own_point_mass(sam, i)
    quantity === :body_frame_damping && return per_axis(frame_dampings(sam.definition)[i])
    value = getproperty(sam.definition.points[i].model, quantity)
    quantity === :world_frame_damping ? per_axis(value) : something(value, 0.0)
end

"""The `quantity` of segment `k`, one of `SEGMENT_PARAMETERS`, as set since `init!`, or as in the
definition. The `:rest_length` is without what a winch has reeled out. The segments of a tether share its length equally,
also if their rest lengths differ in the definition, as in SymbolicAWEModels.jl."""
segment_parameter(sam, k, quantity) = get(sam.parameters, (:segments, k, quantity)) do
    segment = sam.definition.segments[k]
    if quantity === :rest_length
        i = segment_tether(sam, k)
        i > 0 && return start_length(sam, i) / length(sam.definition.tethers[i].segments)
        return something(segment.rest_length, 0.0)
    end
    quantity === :compression_frac && return something(segment.model.compression_frac, 0.1)
    quantity === :compression_damping_frac && return something(segment.model.compression_damping_frac, 1.0)
    quantity === :unit_damping && return segment_unit_damping(sam, segment)
    segment.diameter === nothing && error("segment $(segment.name): it needs a diameter")
    quantity === :diameter && return segment.diameter
    material = sam.definition.materials[segment.material]
    return quantity === :density ? Float64(material.parameters["density"]) : segment_unit_stiffness(sam, segment)
end

"""The force per unit strain [N] of `segment` in its definition."""
function segment_unit_stiffness(sam, segment)
    material = sam.definition.materials[segment.material]
    segment.diameter === nothing && error("segment $(segment.name): it needs a diameter")
    stiffness = KiteGeometry.unit_stiffness(material, segment.diameter)
    stiffness === nothing && (stiffness = get(material.parameters, "unit_stiffness", nothing))
    stiffness isa Real || error("segment $(segment.name): only a linear material, or a number as unit_stiffness, " *
                                "is supported yet")
    return Float64(stiffness)
end

"""The damping force per unit strain rate [Ns] of `segment` in its definition: its `unit_damping`, else its
`damping_per_stiffness`, else the `rel_damping` of the settings, both times its stiffness."""
function segment_unit_damping(sam, segment)
    (; name, model) = segment
    (; unit_damping, damping_per_stiffness) = model
    unit_damping === nothing || damping_per_stiffness === nothing ||
        error("segment $name: give either unit_damping or damping_per_stiffness, not both")
    unit_damping === nothing || return unit_damping
    damping_per_stiffness === nothing || return damping_per_stiffness * segment_unit_stiffness(sam, segment)
    return sam.set === nothing ? NaN : sam.set.rel_damping * segment_unit_stiffness(sam, segment)
end

"""The values of segment `k` for [`spring_tension`](@ref) and [`drag_force`](@ref), see
[`constant_columns`](@ref)."""
function segment_constants(sam, k)
    rest = segment_parameter(sam, k, :rest_length)
    cd_tether = in_wing(sam, k) ? 0.0 :
                sam.integrator === nothing ? (sam.set === nothing ? NaN : sam.set.cd_tether) : sam.cd_tether
    return (segment_parameter(sam, k, :unit_stiffness) / rest, segment_parameter(sam, k, :unit_damping) / rest, rest,
            segment_parameter(sam, k, :compression_frac), segment_parameter(sam, k, :compression_damping_frac),
            cd_tether * segment_parameter(sam, k, :diameter))
end

"""The `quantity` of pulley `p`, one of `PULLEY_PARAMETERS`, as set since `init!`, or as in the definition."""
pulley_parameter(sam, p, quantity) = get(sam.parameters, (:pulleys, p, quantity)) do
    (; model) = sam.definition.pulleys[p]
    quantity === :efficiency && return something(model.efficiency, 0.95)
    quantity === :damping && return something(model.damping, 0.0)
    quantity === :brake && return something(model.brake, false)
    return something(model.friction_epsilon, 0.1)
end

"""The values of pulley `p` for [`pulley_rates`](@ref), see [`PULLEY_ROWS`](@ref)."""
pulley_values(sam, p) =
    (map(quantity -> Float64(pulley_parameter(sam, p, quantity)), PULLEY_PARAMETERS)...,
     map(k -> rope_mass(sam, k), pulley_segments(sam, p))...)

"""An error if the rope of pulley `p` has no mass, which its acceleration needs. It is that of the first segment."""
function check_rope_mass(sam, p)
    rope_mass(sam, first(pulley_segments(sam, p))) > 0 ||
        error("pulley $(sam.definition.pulleys[p].name): the density and the diameter of its first segment must be positive")
    return nothing
end

"""The `quantity` of winch `w`, one of `WINCH_PARAMETERS` or `:init_vel`, as set since `init!`, or as in the
definition, or else as in the settings."""
winch_parameter(sam, w, quantity) = get(sam.parameters, (:winches, w, quantity)) do
    winch = sam.definition.winches[w]
    (; model) = winch
    quantity === :set_value && return 0.0
    quantity === :init_vel && return something(model.init_vel, 0.0)
    quantity === :brake && return something(model.brake, 0.0) > 0.5
    quantity === :speed_controlled && return something(model.speed_controlled, false)
    if quantity === :friction_epsilon
        model.dynamics === nothing || return torque_winch(model.dynamics, winch.name).friction_epsilon
        return something(model.friction_epsilon, 6.0)
    end
    value = quantity in (:gear_ratio, :drum_radius) ? getproperty(winch, quantity) : getproperty(model, quantity)
    value === nothing || return value
    (; set) = sam
    set === nothing && return NaN
    quantity === :coulomb_friction && return Float64(set.f_coulomb)
    quantity === :viscous_coefficient && return Float64(set.c_vf)
    quantity === :gear_ratio && return Float64(set.gear_ratio)
    quantity === :drum_radius && return Float64(set.drum_radius)
    quantity === :inertia_total && return Float64(set.inertia_total)
    error("a winch has no quantity $quantity in the settings")
end

"""The values of winch `w` for [`winch_rates`](@ref), see [`WINCH_ROWS`](@ref)."""
winch_values(sam, w) = map(quantity -> Float64(winch_parameter(sam, w, quantity)), WINCH_PARAMETERS)

"""The speed of winch `w` [m/s], also while it is braked, see [`shown_speed`](@ref)."""
function winch_speed(sam, w)
    p = length(sam.definition.pulleys) + w
    sam.integrator === nothing && return winch_parameter(sam, w, :init_vel)
    return shown_speed(sam, p, last(rope_state(sam, p)))
end

"""The sum of the spring forces of the tethers of winch `w` at its point [N], negated as in SymbolicAWEModels.jl."""
winch_force_vector(sam, w) = -point_loads!(sam).pulls[w]

"""
    winch_force(sam::SymbolicAWEModel)

The force of the tethers on each winch [N].
"""
winch_force(sam::SymbolicAWEModel) = norm.(point_loads!(sam).pulls)

"""
    calc_steady_torque(sam::SymbolicAWEModel)

The torque of the motor [Nm] with which each winch would not accelerate now.
"""
function calc_steady_torque(sam::SymbolicAWEModel)
    (; drums, pulls) = point_loads!(sam)
    return map(eachindex(drums)) do w
        gear_ratio, drum_radius = drums[w][4], drums[w][5]
        first(winch_rates(drums[w], winch_speed(sam, w), pulls[w])) - drum_radius / gear_ratio * norm(pulls[w])
    end
end

"""The friction torque [Nm] and the acceleration [m/s²] of winch `w`."""
present_winch_rates(sam, w) = winch_rates(winch_values(sam, w), winch_speed(sam, w), winch_force_vector(sam, w))

"""The quantities of a point, of a segment, of a pulley and of a winch that can be set during a run, besides the state."""
const POINT_PARAMETERS = (:extra_mass, :area, :drag_coeff, :world_frame_damping, :body_frame_damping)
const SEGMENT_PARAMETERS = (:unit_stiffness, :unit_damping, :rest_length, :diameter, :density, :compression_frac,
                            :compression_damping_frac)
const PULLEY_PARAMETERS = (:efficiency, :damping, :brake, :friction_epsilon)  # in the order of `PULLEY_ROWS`
const WINCH_PARAMETERS = (:set_value, :brake, :speed_controlled, :gear_ratio, :drum_radius, :coulomb_friction,
                          :viscous_coefficient, :inertia_total, :friction_epsilon)  # in the order of `WINCH_ROWS`

"""What the `value` of the `quantity` of a winch must be, or `nothing` if it is right."""
function winch_problem(quantity, value)
    isfinite(value) || return "a finite number, not $value"
    quantity in (:set_value, :init_vel) && return nothing
    quantity in (:brake, :speed_controlled) && return value in (0, 1) ? nothing : "true or false, not $value"
    quantity in (:coulomb_friction, :viscous_coefficient) && return value >= 0 ? nothing : "zero or positive, not $value"
    return value > 0 ? nothing : "positive, not $value"
end

"""What the `value` of the `quantity` of a pulley must be, or `nothing` if it is right."""
function pulley_problem(quantity, value)
    isfinite(value) || return "a finite number, not $value"
    quantity === :efficiency && return 0 <= value <= 1 ? nothing : "between 0 and 1, not $value"
    quantity === :damping && return value >= 0 ? nothing : "zero or positive, not $value"
    quantity === :brake && return value in (0, 1) ? nothing : "true or false, not $value"
    return value > 0 ? nothing : "positive, not $value"
end

"""What the `value` of the `quantity` of a point must be, or `nothing` if it is right. With a negative drag, the air
would accelerate the point."""
point_problem(quantity, value) =
    quantity in (:extra_mass, :area, :drag_coeff) && value < 0 ? "zero or positive, not $value" : nothing

"""What the `value` of the `quantity` of a segment must be, or `nothing` if it is right."""
function segment_problem(quantity, value)
    isfinite(value) || return "a finite number, not $value"
    quantity === :rest_length && return value > 0 ? nothing : "positive, not $value"
    return value >= 0 ? nothing : "zero or positive, not $value"
end

"""The quantities of a wing and of its body in [`WingState`](@ref), and those of a wing in it and in
[`wing_angles`](@ref)."""
const BODY_STATE_QUANTITIES = (:acc_w, :ω_b, :wind_vec)
const WING_STATE_QUANTITIES = (BODY_STATE_QUANTITIES..., :aero_force_b, :aero_moment_b)
const WING_ANGLES = (:aoa, :heading, :course, :elevation, :azimuth, :turn_rate, :elevation_vel, :azimuth_vel)

"""The aerodynamic force on point `i` [N], in the frame of its wing."""
function aero_force_b(sam, i)
    (; aero_points, aero_wings, states, forces) = point_loads!(sam).wings
    p = findfirst(==(i), aero_points)
    return p === nothing ? zero(SVector{3, Float64}) : states[aero_wings[p]].R_b_to_w' * forces[i]
end

"""The quantities of each collection that [`run_value`](@ref) knows, as functions of the model and the index."""
const QUANTITIES = (
    points = (;
        pos_w = (sam, i) -> point_state(sam, i),
        vel_w = (sam, i) -> point_state(sam, i; velocity = true),
        drag_force = (sam, i) -> point_loads!(sam).drags[i],
        force = (sam, i) -> point_loads!(sam).forces[i],
        aero_force = (sam, i) -> point_loads!(sam).wings.forces[i],
        aero_force_b,
        wind_vec = point_wind,
        is_wing_node = (sam, i) -> any(station -> i in station.points, sam.definition.spanwise_stations),
        total_mass = (sam, i) -> point_mass(sam, i; half_mass = live_half_mass),
        NamedTuple(q => ((sam, i) -> point_parameter(sam, i, q)) for q in POINT_PARAMETERS)...,
    ),
    segments = (;
        len = (sam, k) -> norm(first(segment_state(sam, k))),
        force = segment_tension,
        NamedTuple(q => ((sam, k) -> segment_parameter(sam, k, q)) for q in SEGMENT_PARAMETERS)...,
        rest_length = (sam, k) -> first(live_rest_length(sam, k)),  # replaces the one of the definition
    ),
    pulleys = (;
        len = (sam, p) -> first(rope_state(sam, p)),
        vel = (sam, p) -> shown_speed(sam, p, last(rope_state(sam, p))),
        sum_len = rope_length,
        NamedTuple(q => ((sam, p) -> pulley_parameter(sam, p, q)) for q in PULLEY_PARAMETERS)...,
    ),
    tethers = (; len = unstretched_length, stretched_len = stretched_length),
    winches = (;
        vel = winch_speed,
        force = winch_force_vector,
        friction = (sam, w) -> first(present_winch_rates(sam, w)),
        acc = (sam, w) -> last(present_winch_rates(sam, w)),
        init_vel = (sam, w) -> winch_parameter(sam, w, :init_vel),
        model = (sam, w) -> sam.definition.winches[w].model,
        NamedTuple(q => ((sam, w) -> winch_parameter(sam, w, q)) for q in WINCH_PARAMETERS)...,
    ),
    spanwise_stations = (;
        twist = station_twist,
        area = (sam, s) -> something(sam.definition.spanwise_stations[s].area, NaN),
        chord = (sam, s) -> station_vector(sam, s, :chord),
        y_airf = (sam, s) -> station_vector(sam, s, :y_airf),
    ),
    wings = (;
        pos_w = (sam, w) -> last(wing_pose(sam, w)),
        vel_w = wing_velocity,
        R_b_to_w = (sam, w) -> first(wing_pose(sam, w)),
        Q_b_to_w = (sam, w) -> KiteGeometry.rotation_matrix_to_quaternion(first(wing_pose(sam, w))),
        va_b = (sam, w) -> apparent_wind_b(point_loads!(sam).wings.states[w]),
        aero = (sam, w) -> sam.aero[w],
        NamedTuple(q => ((sam, w) -> getproperty(point_loads!(sam).wings.states[w], q)) for q in WING_STATE_QUANTITIES)...,
        NamedTuple(q => ((sam, w) -> getproperty(wing_angles(point_loads!(sam), w), q)) for q in WING_ANGLES)...,
        station_idxs = (sam, w) -> findall(station -> station.wing == w, sam.definition.spanwise_stations),
    ),
    bodies = (;
        pos_w = (sam, b) -> last(wing_pose(sam, body_wing(sam, b))),
        vel_w = (sam, b) -> wing_velocity(sam, body_wing(sam, b)),
        R_b_to_w = (sam, b) -> first(wing_pose(sam, body_wing(sam, b))),
        Q_b_to_w = (sam, b) -> KiteGeometry.rotation_matrix_to_quaternion(first(wing_pose(sam, body_wing(sam, b)))),
        NamedTuple(q => ((sam, b) -> getproperty(point_loads!(sam).wings.states[body_wing(sam, b)], q))
                   for q in BODY_STATE_QUANTITIES)...,
    ),
)

"""The index of the item `id`, a name or an index, of the `collection`, after a check that it exists and has the
`quantity`. `caller` is for the error message."""
function item_index(sam, collection, id, quantity, caller)
    haskey(QUANTITIES, collection) || error("$caller: $collection are not supported yet, only " *
                                             "$(join(keys(QUANTITIES), ", ", " and "))")
    haskey(QUANTITIES[collection], quantity) || error("$collection have no quantity $quantity in a run")
    items = getproperty(sam.definition, collection)::KiteGeometry.Rows  # as all collections in `QUANTITIES`
    i = id isa Integer ? Int(id) : KiteGeometry.row_index(items, id)
    checkbounds(items, i)
    return i
end

"""
    run_value(sam::SymbolicAWEModel, collection, id, quantity)

The value of `quantity` of the item `id`, a name or an index, of `collection`, as in SymbolicAWEModels.jl.
So far, `collection` must be `:points`, with a `quantity` out of
$(join(string.(':', keys(QUANTITIES.points)), ", ")), `:segments`, with one out of
$(join(string.(':', keys(QUANTITIES.segments)), ", ")), `:pulleys`, with one out of
$(join(string.(':', keys(QUANTITIES.pulleys)), ", ")), `:tethers`, with one out of
$(join(string.(':', keys(QUANTITIES.tethers)), ", ")), `:winches`, with one out of
$(join(string.(':', keys(QUANTITIES.winches)), ", ")), `:spanwise_stations`, with one out of
$(join(string.(':', keys(QUANTITIES.spanwise_stations)), ", ")), `:wings`, with one out of
$(join(string.(':', keys(QUANTITIES.wings)), ", ")), or `:bodies`, with one out of
$(join(string.(':', keys(QUANTITIES.bodies)), ", ")). The `force` of a segment is its tension. The `len` of a pulley is
the length of rope in its first segment [m], and `vel` its rate [m/s].
`is_wing_node` of a point is true if a station has it, and `station_idxs` of a wing are the numbers of its stations.
The `len` of a tether is its unstretched length [m]. The `vel` of a winch is its reel-out speed [m/s], `force` the negated
sum of the spring forces of its tethers at its point [N], and `friction` a torque [Nm].
For a wing and for its body, `pos_w` [m] and `vel_w` [m/s] are those of its origin, and `R_b_to_w` or `Q_b_to_w` turns a
vector from its frame into that of the world, as a matrix or as a quaternion with the real part first. A name that ends
with `_b` is a vector in the frame of the wing. `aero_force_b` [N] and `aero_moment_b` [Nm], about the origin, are those of
its plates or panels, `va_b` [m/s] is the apparent wind at the origin, and `aoa` its angle [rad] with the twist at the middle of the
span. `heading` and `course` [rad] are the directions of its nose and of its velocity, 0 to the zenith, and positive to the
right, seen from the base, as in KiteUtils.jl. The base point of the transform of the wing is the origin of its `elevation`
and `azimuth` [rad]. `turn_rate` [rad/s] is about axes with z away from there and x along the chord, away from the nose.
Before [`init!`](@ref), the values are those at the start.
"""
function run_value(sam::SymbolicAWEModel, collection::Symbol, id, quantity::Symbol)
    i = item_index(sam, collection, id, quantity, "run_value")
    return QUANTITIES[collection][quantity](sam, i)
end

"""
    set_run_value!(sam::SymbolicAWEModel, collection, id, quantity, value)

Set `quantity` of the item `id`, a name or an index, of `collection` to `value`, and return it. For `:points`, the
point must be free, and the `quantity` can be:

- `:pos_w` or `:vel_w`, the position [m] or velocity [m/s]. During a run, the point jumps at once, and the solver
  restarts with the next step; SymbolicAWEModels.jl uses the new value only at the next `init!`. It is also the
  start of this point for all later calls of [`init!`](@ref).
- `:extra_mass` [kg], `:area` [m²], `:drag_coeff`, or one number or one per axis for `:world_frame_damping` and
  `:body_frame_damping` [1/s]. For the last one, the point must have had a value at `init!`; 0 is enough.

For `:segments`, it can be `:unit_stiffness` [N], `:unit_damping` [Ns], `:rest_length` [m], `:diameter` [m],
`:density` [kg/m³], `:compression_frac` or `:compression_damping_frac`. The rest length, the diameter and the
density also change the mass of its points. A change of the diameter does not change the stiffness. The rest length of a
segment of a pulley or a tether follows from that.

For `:pulleys`, it can be `:len` [m] or `:vel` [m/s], only during a run and only until the next `init!`, and
`:efficiency`, `:damping` [Ns/m], `:brake` or `:friction_epsilon` [m/s]. To brake a pulley stops its rope at once, but its
`:vel` stays: with it, the rope moves on when the brake is released.

For `:tethers`, it can be `:len` [m], the unstretched length, which its segments share equally. Their stiffness, damping
and mass follow. It can be set also before `init!`, and later calls of `init!` keep it.

For `:spanwise_stations`, it can be the `:twist` [rad], which steers a kite with plates. It can be set also before `init!`,
and later calls of `init!` keep it.

For `:winches`, it can be `:vel` [m/s], only during a run and only until the next `init!`, and `:set_value`, the torque of
the motor [Nm], positive to reel out, `:brake`, `:speed_controlled`, `:gear_ratio`, `:drum_radius` [m],
`:coulomb_friction` [N], `:viscous_coefficient` [Ns/m], `:inertia_total` [kg m²] or `:friction_epsilon` [rad/s]. A brake
acts as that of a pulley. A `speed_controlled` winch keeps its `:vel`.

All but the length of a tether, the twist of a station and the position and the velocity of a point act from the next step on, until the next
`init!`, which takes them from `sam.definition`. Before `init!`, change the definition instead. Any other quantity is an
error, because it follows from the others.
"""
function set_run_value!(sam::SymbolicAWEModel, collection::Symbol, id, quantity::Symbol, value)
    i = item_index(sam, collection, id, quantity, "set_run_value!")
    if collection === :points && point_type(sam.definition.points[i]) == STATIC
        error("points $i: it is fixed; change it in the definition before init!")
    elseif collection === :points && quantity in (:pos_w, :vel_w)
        set_point_state!(sam, i, quantity === :vel_w, value)
    elseif collection === :pulleys && quantity in (:len, :vel)
        set_rope_state!(sam, i, quantity, value)
    elseif collection === :winches && quantity === :vel
        set_winch_speed!(sam, i, value)
    elseif collection === :segments && quantity === :rest_length && first(segment_pulley(sam, i)) > 0
        error("segments $i: its rest_length follows from its pulley; set the len of that instead")
    elseif collection === :segments && quantity === :rest_length && segment_tether(sam, i) > 0
        error("segments $i: its rest_length follows from its tether; set the len of that instead")
    elseif collection === :tethers && quantity === :len
        set_tether_length!(sam, i, value)
    elseif collection === :spanwise_stations && quantity === :twist
        set_station_twist!(sam, i, value)
    elseif quantity in PARAMETERS[collection]
        set_parameter!(sam, collection, i, quantity, value)
    else
        error("$collection $i: $quantity follows from the rest of the run; set that instead")
    end
    return value
end

"""Set the position or, with `velocity`, the velocity of the free point `i`, now and for the next `init!`."""
function set_point_state!(sam, i, velocity, value)
    length(value) == 3 || error("3 values expected, got $(length(value))")
    vector = SVector{3, Float64}(value)
    all(isfinite, vector) || error("points $i: the values must be finite, not $value")
    (velocity ? sam.start_velocities : sam.start_positions)[i] = vector
    sam.integrator === nothing && return nothing
    sam.integrator.u[state_range(sam, i; velocity)] .= vector
    sam.state_changed = true
    return nothing
end

"""The quantities of each collection that [`set_parameter!`](@ref) can set."""
const PARAMETERS = (; points = POINT_PARAMETERS, segments = SEGMENT_PARAMETERS, pulleys = PULLEY_PARAMETERS,
                      tethers = (), winches = WINCH_PARAMETERS, spanwise_stations = (), wings = (), bodies = ())

"""
    set_unstretched_length!(sam::SymbolicAWEModel, tether, len)

Set the unstretched length of `tether`, a name or an index, to `len` [m]. Its segments share it equally as their rest
length. No point moves. The same as [`set_run_value!`](@ref) of its `:len`.
"""
function set_unstretched_length!(sam::SymbolicAWEModel, tether, len)
    set_run_value!(sam, :tethers, tether, :len, len)
    return nothing
end

"""Set the unstretched length of tether `i` [m], now and for the next `init!`."""
function set_tether_length!(sam, i, value)
    value = Float64(value)
    check_tether_length(sam, i, value)
    integrator = sam.integrator
    sam.tether_lengths[sam.definition.tethers[i].name] = value
    integrator === nothing && return nothing
    sam.loads = nothing
    w = tether_winch(sam, i)
    changed = w > 0 ? Int.(sam.definition.winches[w].tethers) : [i]
    if w > 0
        # what the winch has reeled out so far belongs to the start length of its tethers from now on
        lengths = [j == i ? value : unstretched_length(sam, j) for j in changed]
        foreach((j, len) -> (sam.parameters[(:tethers, j, :len)] = len), changed, lengths)
        set_reel_limit!(sam, w)
        place, _ = rope_places(sam, length(sam.definition.pulleys) + w)
        if integrator.u[place] != 0
            integrator.u[place] = 0.0
            sam.state_changed = true
        end
    end
    nodes = first(run_parameters(sam))
    with_tether_index(sam) do
        masses = total_masses(sam)
        for j in changed, k in tether_segments(sam, j)
            write_segment!(sam, k)
            for point in segment_points(sam, k)
                free = sam.free[point]
                free > 0 && (nodes[1, free] = masses[point])
            end
        end
    end
    # as in `next_step!`: the multistep methods must not restart
    derivative_discontinuity!(integrator, integrator.alg isa Rodas5P)
    return nothing
end

"""An error if the first segment of pulley `p` cannot have the length `len` [m]."""
check_rope_length(sam, p, len) = 0 < len < rope_length(sam, p) ||
    error("pulleys $p: len must be between 0 and the length of the rope, $(rope_length(sam, p)) m, not $len")

"""Set the length of rope in the first segment of pulley `p`, or its rate, now."""
function set_rope_state!(sam, p, quantity, value)
    sam.integrator === nothing && error("pulleys $p: $quantity can be set only after init!")
    isfinite(value) || error("pulleys $p: $quantity must be finite, not $value")
    len, rate = rope_places(sam, p)
    if quantity === :len
        check_rope_length(sam, p, value)
        sam.integrator.u[len] = value
    else
        if !isnan(sam.held_speeds[p])  # braked: the rope stays at rest
            sam.held_speeds[p] = value
            return nothing
        end
        sam.integrator.u[rate] = value
    end
    sam.state_changed = true
    return nothing
end

"""Set the torques of the motors of all winches [Nm]. During a run, a controller does so with each step: so it writes
only these numbers, and keeps the loads."""
function set_torques!(sam, torques)
    winches = sam.definition.winches
    length(torques) == length(winches) ||
        error("next_step!: $(length(winches)) set_values expected, one for each winch, got $(length(torques))")
    # all of them before the first one is written, and as the numbers that are written: another type can have a larger range
    all(torque -> torque isa Real && isfinite(Float64(torque)), torques) ||
        error("next_step!: the set_values must be finite real numbers, not $torques")
    values, changed = run_parameters(sam)[4].values, false
    (; loads) = sam
    for (w, number) in enumerate(torques)
        torque = Float64(number)
        values[1, w] == torque && continue
        values[1, w] = torque
        sam.parameters[(:winches, w, :set_value)] = torque
        loads === nothing || (loads.drums[w] = winch_values(sam, w))
        changed = true
    end
    # as in `next_step!`: the multistep methods must not restart
    changed && derivative_discontinuity!(sam.integrator, sam.integrator.alg isa Rodas5P)
    return nothing
end

"""Set the twist of station `s` [rad], now and for the next `init!`. A controller of a kite does so with each step: so it
keeps the loads."""
function set_station_twist!(sam, s, value)
    twist = Float64(value)
    isfinite(twist) || error("spanwise_stations $s: twist must be finite, not $value")
    sam.station_twists[sam.definition.spanwise_stations[s].name] = twist
    sam.integrator === nothing && return nothing
    (; loads) = sam
    loads === nothing || (loads.wings.twists[s] = twist)
    p = findfirst(==(s), sam.plate_stations)
    p === nothing || write_plate!(sam, p, 2, twist)
    return nothing
end

"""Take over changes of the `drag_corr` in `sam.aero`. Any other change there is an error, because the kernel has the rest."""
function update_drag_corr!(sam)
    for (s, station) in enumerate(sam.definition.spanwise_stations)
        wing, mode = sam.definition.wings[station.wing], sam.aero[station.wing]
        p = findfirst(==(s), sam.plate_stations)
        engine = sam.engines[station.wing]
        same = p === nothing ? (engine === nothing ? mode isa AeroNone : mode isa ContinuousAero && mode.engine === engine) :
               mode isa AeroPlate && (mode.calc_cl, mode.calc_cd) === sam.plates.polars[sam.plates.wings[p]]
        same || error("next_step!: the aerodynamic model of the wing $(wing.name) has changed, call init! again")
        p === nothing && continue
        check_drag_corr(wing, mode)
        write_plate!(sam, p, PLATE_ROWS, mode.drag_corr)
    end
    return nothing
end

"""Write the `value` in the `row` of plate `p`, see [`PLATE_ROWS`](@ref), into the integrator and the loads."""
function write_plate!(sam, p, row, value)
    plates = run_parameters(sam)[5]
    plates[row, p] == value && return nothing
    plates[row, p] = value
    (; loads) = sam
    loads === nothing || (loads.wings.values[row, p] = value)
    # as in `next_step!`: the multistep methods must not restart
    derivative_discontinuity!(sam.integrator, sam.integrator.alg isa Rodas5P)
    return nothing
end

"""The `column` of station `s`, a vector in the frame of its wing, zero if it is not given."""
station_vector(sam, s, column) =
    SVector{3, Float64}(something(getproperty(sam.definition.spanwise_stations[s], column), zeros(3)))

"""Set the speed of winch `w` [m/s] now."""
function set_winch_speed!(sam, w, value)
    sam.integrator === nothing &&
        error("winches $w: vel can be set only after init!; before, set init_vel in the definition")
    isfinite(value) || error("winches $w: vel must be finite, not $value")
    p = length(sam.definition.pulleys) + w
    if !isnan(sam.held_speeds[p])  # braked: the tether stays at rest
        sam.held_speeds[p] = value
        return nothing
    end
    sam.integrator.u[last(rope_places(sam, p))] = value
    sam.state_changed = true
    return nothing
end

"""Stop the rope of pulley `p` if it is now `braked`, and let it move on with its speed from before if not."""
function hold_rope!(sam, p, braked)
    held = sam.held_speeds[p]
    braked == !isnan(held) && return nothing  # as before
    _, rate = rope_places(sam, p)
    sam.held_speeds[p] = braked ? sam.integrator.u[rate] : NaN
    sam.integrator.u[rate] = braked ? 0.0 : held
    sam.state_changed = true
    return nothing
end

"""Set a parameter of the item `i` of `collection` in the integrator."""
function set_parameter!(sam, collection, i, quantity, value)
    integrator = sam.integrator
    integrator === nothing && error("$collection $i: $quantity is a parameter of a run's integrator, which init! " *
                                    "builds; set it on the definition before init!")
    number = quantity in (:world_frame_damping, :body_frame_damping) ? per_axis(value) : Float64(value)
    all(isfinite, number) || error("$collection $i: $quantity must be finite, not $value")
    problem = collection === :segments ? segment_problem(quantity, number) :
              collection === :pulleys ? pulley_problem(quantity, number) :
              collection === :winches ? winch_problem(quantity, number) :
              point_problem(quantity, number)
    problem === nothing || error("$collection $i: $quantity must be $problem")
    place = quantity === :body_frame_damping ? damping_place(sam.frames, i) : 0
    if place === nothing
        error("points $i: body_frame_damping can only be set if the point had one at init!, because the Jacobian needs its " *
              "place; set it to 0 in the definition before init!")
    end
    key = (collection, i, quantity)
    previous = get(sam.parameters, key, nothing)
    sam.parameters[key] = quantity in (:brake, :speed_controlled) ? number == 1 : number
    # the density and the diameter also change the masses of the ropes of pulleys and winches
    keep_loads = collection === :segments && quantity ∉ (:density, :diameter)
    keep_loads || (sam.loads = nothing)
    points = filter(p -> sam.free[p] > 0, collection === :points ? (i,) :
                                          collection === :segments ? segment_points(sam, i) : ())
    masses = Float64[point_mass(sam, p) for p in points]
    if !all(>(0), masses)
        previous === nothing ? delete!(sam.parameters, key) : (sam.parameters[key] = previous)
        error("$collection $i: with $quantity = $value, a free point would have no mass, which must be positive")
    end
    pulley = collection === :pulleys ? i : collection === :segments ? first(segment_pulley(sam, i)) : 0
    if pulley > 0
        if rope_mass(sam, first(pulley_segments(sam, pulley))) <= 0
            previous === nothing ? delete!(sam.parameters, key) : (sam.parameters[key] = previous)
            error("$collection $i: with $quantity = $value, the rope of a pulley would have no mass, which must be positive")
        end
        write_pulley!(sam, pulley)
        quantity === :brake && hold_rope!(sam, pulley, number == 1)
    end
    if collection === :winches
        run_parameters(sam)[4].values[:, i] .= winch_values(sam, i)
        quantity === :brake && hold_rope!(sam, length(sam.definition.pulleys) + i, number == 1)
    elseif collection === :segments && !keep_loads && !isempty(sam.definition.winches)
        run_parameters(sam)[4].masses .= last.(winch_reels(sam))
    end
    if quantity === :body_frame_damping
        run_parameters(sam)[7][:, place] .= number
    else
        foreach((p, mass) -> write_point!(sam, p, mass), points, masses)
    end
    collection === :segments && write_segment!(sam, i)
    keep_loads && write_segment_loads!(sam, i)
    # as in `next_step!`: the multistep methods must not restart
    derivative_discontinuity!(integrator, integrator.alg isa Rodas5P)
    return nothing
end

"""The [`kernel_parameters`](@ref) of the integrator of `sam`."""
run_parameters(sam) = kernel_parameters(sam.integrator.p, maximum(sam.free), length(sam.definition.segments),
                                        length(sam.definition.pulleys), length(sam.definition.winches),
                                        length(sam.plate_stations),
                                        sum(engine -> length(engine.gamma), filter(!isnothing, sam.engines); init = 0),
                                        damped_count(sam.frames))

"""Write the values of pulley `p` into the parameters of the integrator, see [`PULLEY_ROWS`](@ref)."""
function write_pulley!(sam, p)
    ropes = run_parameters(sam)[3]
    ropes[:, p] .= pulley_values(sam, p)
    return nothing
end

"""Write the values of the free point `i` with this `mass` into the parameters of the integrator, see [`NODE_ROWS`](@ref)."""
function write_point!(sam, i, mass)
    nodes = first(run_parameters(sam))
    column = view(nodes, :, sam.free[i])
    column[1] = mass
    column[2:4] .= point_parameter(sam, i, :world_frame_damping)
    column[5] = point_parameter(sam, i, :drag_coeff) * point_parameter(sam, i, :area)
    return nothing
end

"""The place of point `i` among the damped points of the kernel with these `frames`, nothing if it is not one of them."""
damping_place(::Nothing, _i) = nothing
damping_place(frames::DampingFrames, i) = findfirst(==(i), frames.points)

"""Write the values of segment `k` into the parameters of the integrator, see [`SEGMENT_ROWS`](@ref)."""
function write_segment!(sam, k)
    segments = run_parameters(sam)[2]
    segments[:, k] .= segment_constants(sam, k)
    return nothing
end

"""Write the values of segment `k` and the masses of its points into the loads, if there are any. For a change of any
quantity of a segment but its density and diameter. So steering, which sets the length of the tapes in each step, does not
collect the loads again."""
function write_segment_loads!(sam, k)
    (; loads) = sam
    loads === nothing && return nothing
    # the live values are only calculated in each step for the ropes of pulleys and winches
    loads.constants[k] = loads.live_constants[k] = segment_constants(sam, k)
    for i in loads.ends[k]
        loads.masses[i] = loads.live_masses[i] = point_mass(sam, i)
    end
    return nothing
end
