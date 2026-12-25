# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Pulleys: a rope runs over a sheave, so that its two segments trade length. The state of each pulley is the length of
# rope in its first segment and its rate, see `SpringKernel`. The physics is that of SymbolicAWEModels.jl.

"""The `constants` of a segment, see [`constant_columns`](@ref), if its rest length is `rest` [m]: the stiffness and the
damping are for its present rest length."""
@inline function with_rest_length((stiffness, damping, own_rest, compression, compression_damping, drag_width), rest)
    ratio = own_rest / rest
    return (stiffness * ratio, damping * ratio, rest, compression, compression_damping, drag_width)
end

"""The forces [N] on the two ends of a segment of a pulley, as [`spring_forces`](@ref), and its tension [N]. The damper
acts on the extension, so it also depends on the `rest_rate` [m/s], at which the rest length `rest` [m] grows."""
@inline function leg_forces(constants, law::SegmentLaw, inputs, rest, rest_rate, wind)
    pos_a, pos_b, vel_a, vel_b = map(j -> SVector(inputs[j+1], inputs[j+2], inputs[j+3]), (0, 3, 6, 9))
    delta = map3(-, pos_b, pos_a)
    len = sqrt(dot3(delta, delta))
    unit = map3(d -> d / len, delta)
    live = with_rest_length(constants, rest)
    tension = spring_tension(live, len, dot3(map3(-, vel_b, vel_a), unit) - rest_rate)
    pull = scaled(unit, tension)
    half_drag = scaled(drag_force(law, live, pos_a, pos_b, vel_a, vel_b, wind, len, unit), 0.5)
    return vcat(map3(+, half_drag, pull), map3(-, half_drag, pull)), tension
end

"""
    pulley_friction_force(pulley, vel, line_tension)

The force [N] against the motion of the rope with the velocity `vel` [m/s] over a `pulley`, anything with the properties
`efficiency`, `damping` and `friction_epsilon`. `line_tension` [N] is the mean of the tensions of the two segments.
"""
pulley_friction_force(pulley, vel, line_tension) =
    smooth_sign(vel, pulley.friction_epsilon) * (1 - pulley.efficiency) * line_tension + pulley.damping * vel

"""The sign of `x`, but smooth at zero over the width `epsilon`."""
smooth_sign(x, epsilon) = x / sqrt(x * x + epsilon * epsilon)

"""The forces [N] on the ends of the two segments of a pulley, twelve numbers, and the acceleration [m/s²] of the rope
into the first one. `first_leg` and `second_leg` are the constants of the segments, and `rope` the
[`PULLEY_ROWS`](@ref) of the pulley. The `inputs` are those of [`spring_forces`](@ref) for each segment, then the length
[m] and the rate [m/s] of the rope, 26 numbers."""
@inline function pulley_rates(first_leg, second_leg, rope, law, inputs, wind)
    len, vel = inputs[25], inputs[26]
    sum_len = first_leg[3] + second_leg[3]
    first_forces, first_tension = leg_forces(first_leg, law, inputs[SVector{12}(1:12)], len, vel, wind)
    second_forces, second_tension = leg_forces(second_leg, law, inputs[SVector{12}(13:24)], sum_len - len, -vel, wind)
    pulley = (; efficiency = rope[1], damping = rope[2], friction_epsilon = rope[4])
    friction = pulley_friction_force(pulley, vel, (first_tension + second_tension) / 2)
    # the mass of the whole rope, with the material of the first segment
    acceleration = (first_tension - second_tension - friction) / (2 * sum_len * rope[5])
    braked = rope[3] > 0.5
    return vcat(first_forces, second_forces, SVector(ifelse(braked, zero(acceleration), acceleration)))
end

"""The constants of the two segments of pulley `p`, its values and its inputs for [`pulley_rates`](@ref)."""
Base.@propagate_inbounds function pulley_inputs(k, pulleys, p, position, velocity, columns, ropes)
    legs, column = pulleys.segments[p], length(k.inv_mass) + p
    first_leg, second_leg = map(s -> map(values -> values[s], columns), legs)
    first_ends, second_ends = map(s -> spring_inputs(position, velocity, k.mesh, k.mesh.springs[s]), legs)
    rope = ntuple(r -> ropes[r, p], Val(PULLEY_ROWS))
    inputs = vcat(first_ends, second_ends, SVector(position[1, column], velocity[1, column]))
    return first_leg, second_leg, rope, inputs
end

"""The four ends of the segments of pulley `p`, as indices among the free nodes, 0: fixed."""
function pulley_ends(k, pulleys, p)
    (a, b), (c, d) = map(s -> k.mesh.springs[s], pulleys.segments[p])
    return map(i -> k.mesh.free[i], (a, b, c, d))
end

"""Add the forces of the pulleys to the `result` of [`accelerations`](@ref), and write the accelerations of the rope into
its last columns."""
add_pulleys!(_result, _k, ::Nothing, _position, _velocity, _wind, _columns, _ropes) = nothing
function add_pulleys!(result, k, pulleys::RopePulleys, position, velocity, wind, columns, ropes)
    for p in eachindex(pulleys.segments)
        first_leg, second_leg, rope, inputs = pulley_inputs(k, pulleys, p, position, velocity, columns, ropes)
        rates = pulley_rates(first_leg, second_leg, rope, k.drag, inputs, wind)
        for (e, f) in enumerate(pulley_ends(k, pulleys, p))
            f == 0 && continue
            for c in 1:3
                result[c, f] += rates[3 * (e - 1) + c]
            end
        end
        column = length(k.inv_mass) + p
        result[1, column] = rates[13]
        result[2, column] = result[3, column] = 0.0
    end
    return nothing
end

"""How much heavier each of the [`pulley_ends`](@ref) gets for each meter of rope into the first segment [kg/m]."""
rope_shares(ropes, p) = (ropes[5, p], ropes[5, p], -ropes[6, p], -ropes[6, p])

"""The `nodes` for [`accelerations`](@ref) with the present masses: rope that runs over a pulley takes its mass along.
Without pulleys, `nodes` itself."""
live_nodes(_k, ::Nothing, nodes, _columns, _ropes, _position) = nodes
function live_nodes(k, pulleys::RopePulleys, nodes, columns, ropes, position)
    live = Matrix{promote_type(eltype(nodes), eltype(position))}(nodes)
    for (p, (first_leg, _)) in enumerate(pulleys.segments)
        moved = position[1, length(k.inv_mass) + p] - columns[3][first_leg]
        for (f, share) in zip(pulley_ends(k, pulleys, p), rope_shares(ropes, p))
            f == 0 || (live[1, f] += share * moved)
        end
    end
    return live
end

"""The places of the derivatives of [`pulley_rates`](@ref) in the matrix: [rate, input, pulley], 0 for a fixed node.
`place(row, column)` is the place of an entry."""
function pulley_places(k, pulleys, place)
    count = moving_count(k)
    places = zeros(Int, 13, 26, pulley_count(pulleys))
    for p in axes(places, 3)
        (a, b, c, d), rope = pulley_ends(k, pulleys, p), length(k.inv_mass) + p
        state(f, offset) = f == 0 ? (0, 0, 0) : (offset + 3 * f) .+ (-2, -1, 0)
        velocities = 3count
        rows = (state(a, velocities)..., state(b, velocities)..., state(c, velocities)..., state(d, velocities)...,
                velocities + 3 * rope - 2)
        inputs = (state(a, 0)..., state(b, 0)..., state(a, velocities)..., state(b, velocities)...,
                  state(c, 0)..., state(d, 0)..., state(c, velocities)..., state(d, velocities)...,
                  3 * rope - 2, velocities + 3 * rope - 2)
        for (j, input) in enumerate(inputs), (r, row) in enumerate(rows)
            row > 0 && input > 0 && (places[r, j, p] = place(row, input))
        end
    end
    return places
end

"""The entries (row, column) of the Jacobian that the pulleys need besides those of the segments: complete blocks of
3 × 3 numbers for each pulley with each of its nodes."""
pulley_entries(_k, ::Nothing) = Tuple{Int, Int}[]
function pulley_entries(k, pulleys::RopePulleys)
    count, entries = moving_count(k), Tuple{Int, Int}[]
    for p in eachindex(pulleys.segments), f in pulley_ends(k, pulleys, p)
        f == 0 && continue
        rope = length(k.inv_mass) + p
        for (i, j) in ((f, rope), (rope, f)), offset in (0, 3count), r in 0:2, c in 0:2
            push!(entries, (3count + 3i - r, offset + 3j - c))
        end
    end
    return entries
end

"""Add the derivatives of the forces of the pulleys and of the accelerations of the rope to the stored entries `values`.
`nodes` are those of [`live_nodes`](@ref)."""
add_pulley_derivatives!(_values, _jac, ::Nothing, _nodes, _columns, _ropes, _position, _velocity, _wind, _gravity) = nothing
function add_pulley_derivatives!(values, jac, pulleys::RopePulleys, nodes, columns, ropes, position, velocity, wind,
                                 gravity)
    k, places = jac.kernel, jac.pulley_places
    for p in eachindex(pulleys.segments)
        first_leg, second_leg, rope, inputs = pulley_inputs(k, pulleys, p, position, velocity, columns, ropes)
        rates = ForwardDiff.jacobian(x -> pulley_rates(first_leg, second_leg, rope, k.drag, x, wind), inputs)
        ends = pulley_ends(k, pulleys, p)
        factors = map(f -> f == 0 ? 0.0 : node_values(nodes, f).inv_mass, ends)
        for j in axes(rates, 2), r in axes(rates, 1)
            place = places[r, j, p]
            place == 0 || (values[place] += rates[r, j] * (r == 13 ? 1.0 : factors[cld(r, 3)]))
        end
    end
    add_rope_mass_derivatives!(values, jac, pulleys, nodes, columns, ropes, position, velocity, wind, gravity)
    return nothing
end

"""Add the derivatives by the length of the rope that come from the masses of the nodes, which it changes."""
function add_rope_mass_derivatives!(values, jac, pulleys, nodes, columns, ropes, position, velocity, wind, gravity)
    k = jac.kernel
    shares(p, f) = sum(ifelse.(pulley_ends(k, pulleys, p) .== f, rope_shares(ropes, p), 0.0))
    # often zero: for fixed nodes, and where both segments of the same material meet
    changes = [(p, e, f, shares(p, f)) for p in eachindex(pulleys.segments)
               for (e, f) in enumerate(pulley_ends(k, pulleys, p))
               if f > 0 && findfirst(==(f), pulley_ends(k, pulleys, p)) == e]
    all(change -> iszero(last(change)), changes) && return nothing
    rates = accelerations(k, position, velocity, wind, gravity, nodes, columns, ropes)
    for (p, e, f, share) in changes
        (; inv_mass, damping) = node_values(nodes, f)
        mass = 1 / inv_mass
        for c in 1:3
            # without the weight and the damping, which are proportional to the mass
            force = mass * (rates[c, f] + (c == 3 ? gravity : 0.0) + damping[c] * inv_mass * velocity[c, f])
            values[jac.pulley_places[3 * (e - 1) + c, 25, p]] +=
                ForwardDiff.derivative(moved -> force / (mass + share * moved), 0.0)
        end
    end
    return nothing
end
