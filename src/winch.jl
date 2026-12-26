# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Winches: a drum with a motor reels one or several tethers, whose segments share the length equally. The state of each
# winch is the length reeled out since the start and its speed, see `SpringKernel`. The physics is that of the
# `TorqueWinch` of SymbolicAWEModels.jl.

"""
    winch_rates(drum, vel, pull)

The friction torque [Nm] of a winch that reels out with `vel` [m/s], and its acceleration [m/s²]. `drum` are the
[`WINCH_ROWS`](@ref) of the winch, and `pull` is the sum of the spring forces of its tethers at the drum [N].
"""
@inline function winch_rates(drum, vel, pull)
    set_value, brake, speed_controlled, gear_ratio, drum_radius, coulomb, viscous, inertia, epsilon = drum
    ratio = drum_radius / gear_ratio
    motor_speed = vel / ratio
    friction = smooth_sign(motor_speed, epsilon) * coulomb * ratio + viscous * motor_speed * ratio^2
    force = sqrt(dot3(pull, pull) + SMOOTH_FLOOR^2)
    acceleration = ratio * (set_value + ratio * force - friction) / inertia
    return friction, ifelse(max(brake, speed_controlled) > 0.5, zero(acceleration), acceleration)
end

"""The width [N] of the smoothing of the force on a winch at zero, as in SymbolicAWEModels.jl."""
const SMOOTH_FLOOR = 1e-12

"""The length [m] up to which a winch can reel in a tether, and the shortest one that a tether on a winch can have. The
stiffness of a tether is inverse to its length: without a limit, it would be infinite at zero, and negative after that."""
const MIN_TETHER_LENGTH = 1e-3

"""The rest length [m] of a segment that starts with `rest`, when its winch has `reeled` out this length [m], of which it
gets the `share`. The run stops at [`MIN_TETHER_LENGTH`](@ref), but before that the solver can try shorter ones: for them,
it is that of the limit, so that the forces stay finite."""
@inline reeled_rest(rest, share, reeled) = at_least(rest + share * reeled, share * MIN_TETHER_LENGTH)

"""The forces [N] on the two ends of a segment on a winch, six numbers, and its spring force on the first end, three
numbers. The `inputs` are those of [`spring_forces`](@ref), then the length [m] that the winch has reeled out and its
speed [m/s], 14 numbers. The rest length of the segment gets the `share` of this length."""
@inline function reel_forces(constants, law, share, inputs, wind)
    forces, _, pull = leg_forces(constants, law, inputs, reeled_rest(constants[3], share, inputs[13]), share * inputs[14],
                                 wind)
    return vcat(forces, pull)
end

"""The constants of the segment number `r` on the winches, and its inputs for [`reel_forces`](@ref)."""
Base.@propagate_inbounds function reel_inputs(k, winches, r, column, position, velocity, columns)
    s = winches.segments[r]
    ends = spring_inputs(position, velocity, k.mesh, k.mesh.springs[s])
    return map(values -> values[s], columns), vcat(ends, SVector(position[1, column], velocity[1, column]))
end

"""The column of winch `w` in the positions: the winches follow the nodes and the pulleys."""
winch_column(k, w) = length(k.inv_mass) + pulley_count(k.pulleys) + w

"""The [`WINCH_ROWS`](@ref) of winch `w`."""
Base.@propagate_inbounds drum_values(drums, w) = ntuple(row -> drums.values[row, w], Val(WINCH_ROWS))

"""Add the forces of the tethers on winches to the `result` of [`accelerations`](@ref), and write the accelerations of
the winches into its last columns."""
add_winches!(_result, _k, ::Nothing, _position, _velocity, _wind, _columns, _drums) = nothing
function add_winches!(result, k, winches::TetherWinches, position, velocity, wind, columns, drums)
    for (w, range) in enumerate(winches.ranges)
        column = winch_column(k, w)
        pull = zero(SVector{3, eltype(result)})
        for r in range
            constants, inputs = reel_inputs(k, winches, r, column, position, velocity, columns)
            forces = reel_forces(constants, k.drag, winches.shares[r], inputs, wind)
            for (side, i) in enumerate(k.mesh.springs[winches.segments[r]])
                f = k.mesh.free[i]
                f == 0 && continue
                for c in 1:3
                    result[c, f] += forces[3side-3+c]
                end
            end
            pull += winches.sides[r] * SVector(forces[7], forces[8], forces[9])
        end
        result[1, column] = last(winch_rates(drum_values(drums, w), velocity[1, column], pull))
        result[2, column] = result[3, column] = 0.0
    end
    return nothing
end

"""The `nodes` for [`accelerations`](@ref) with the present masses: a tether that a winch reels out gets heavier."""
reeled_nodes(_k, ::Nothing, nodes, _columns, _drums, _position) = nodes
function reeled_nodes(k, winches::TetherWinches, nodes, columns, drums, position)
    live = Matrix{promote_type(eltype(nodes), eltype(position))}(nodes)
    for (w, range) in enumerate(winches.ranges), r in range
        rest = columns[3][winches.segments[r]]
        added = drums.masses[r] * (reeled_rest(rest, winches.shares[r], position[1, winch_column(k, w)]) - rest)
        for i in k.mesh.springs[winches.segments[r]]
            f = k.mesh.free[i]
            f == 0 || (live[1, f] += added)
        end
    end
    return live
end

"""The entries (row, column) of the Jacobian that the winches need besides those of the segments, see
[`coupling_entries`](@ref)."""
winch_entries(_k, ::Nothing) = Tuple{Int, Int}[]
winch_entries(k, winches::TetherWinches) =
    coupling_entries(k, [(f, winch_column(k, w)) for (w, range) in enumerate(winches.ranges) for r in range
                         for f in (k.mesh.free[i] for i in k.mesh.springs[winches.segments[r]]) if f > 0])

"""The places of the derivatives of the segments on winches in the matrix, [row, input, segment], 0 for a fixed node. The
first six rows are those of the forces of [`reel_forces`](@ref), the last one is that of the acceleration of the
winch. `place(row, column)` is the place of an entry."""
winch_places(_k, ::Nothing, _place) = zeros(Int, 0, 0, 0)
function winch_places(k, winches::TetherWinches, place)
    velocities = 3moving_count(k)
    places = zeros(Int, 7, 14, length(winches.segments))
    state(f, offset) = f == 0 ? (0, 0, 0) : (offset + 3 * f) .+ (-2, -1, 0)
    for (w, range) in enumerate(winches.ranges), r in range
        a, b = map(i -> k.mesh.free[i], k.mesh.springs[winches.segments[r]])
        length_place = 3winch_column(k, w) - 2
        rows = (state(a, velocities)..., state(b, velocities)..., velocities + length_place)
        inputs = (state(a, 0)..., state(b, 0)..., state(a, velocities)..., state(b, velocities)..., length_place,
                  velocities + length_place)
        for (j, input) in enumerate(inputs), (i, row) in enumerate(rows)
            row > 0 && input > 0 && (places[i, j, r] = place(row, input))
        end
    end
    return places
end

"""The derivatives of the forces on the ends of segments on winches, see [`reel_forces`](@ref), by the 14 `inputs`, for
several segments at once: for each of the six forces a tuple of 14 numbers. As [`force_derivatives`](@ref)."""
@inline function reel_derivatives(constants, law, share, inputs, wind)
    duals = seeded(inputs)
    forces, _, _ = @inline leg_forces(constants, law, duals, reeled_rest(constants[3], share, duals[13]), share * duals[14],
                                         wind)
    return map(force -> ForwardDiff.partials(force).values, Tuple(forces))
end

"""Add the derivatives of the forces of the tethers on winches on the nodes to the stored entries `values`."""
function add_reel_derivatives!(values, jac, winches, nodes, columns, position, velocity, wind)
    k, places = jac.kernel, jac.winch_places
    @inbounds for (b, reels) in enumerate(jac.reel_blocks)
        segments = map(r -> winches.segments[r], reels)
        constants = map(column -> Lanes(l -> @inbounds column[segments[l]]), columns)
        share = Lanes(l -> @inbounds winches.shares[reels[l]])
        ends = map(r -> last(@inline reel_inputs(k, winches, r, jac.reel_columns[r], position, velocity, columns)), reels)
        inputs = SVector(ntuple(i -> Lanes(l -> @inbounds ends[l][i]), Val(14)))
        rows = reel_derivatives(constants, k.drag, share, inputs, wind)
        inv_mass(i) = (f = k.mesh.free[i]; f == 0 ? 0.0 : node_values(nodes, f).inv_mass)
        # of the first and of the second end
        factors = map(side -> SIMD.Vec(map(s -> inv_mass(k.mesh.springs[s][side]), segments)), (1, 2))
        used = min(LANES, length(winches.segments) - LANES * (b - 1))  # the last block can repeat a segment
        for j in 1:14, i in 1:6
            rates = rows[i][j].values * factors[cld(i, 3)]
            for l in 1:used
                place = places[i, j, reels[l]]
                place == 0 || (values[place] += rates[l])
            end
        end
    end
    return nothing
end

"""Add the derivatives of the forces of the tethers on winches and of the accelerations of the winches to the stored
entries `values`. `nodes` are those with the present masses."""
add_winch_derivatives!(_values, _jac, ::Nothing, _nodes, _parameters, _position, _velocity, _wind, _gravity) = nothing
function add_winch_derivatives!(values, jac, winches::TetherWinches, nodes, (columns, ropes, drums, plates, panels), position,
                                velocity, wind, gravity)
    k, places = jac.kernel, jac.winch_places
    for (w, range) in enumerate(winches.ranges)
        column = winch_column(k, w)
        drum = drum_values(drums, w)
        # the force at the drum, and how the acceleration depends on it and on the speed
        pull = zero(SVector{3, Float64})
        for r in range
            winches.sides[r] == 0 && continue
            constants, inputs = reel_inputs(k, winches, r, column, position, velocity, columns)
            forces = reel_forces(constants, k.drag, winches.shares[r], inputs, wind)
            pull += winches.sides[r] * SVector(forces[7], forces[8], forces[9])
        end
        slopes = ForwardDiff.gradient(x -> last(winch_rates(drum, x[4], SVector(x[1], x[2], x[3]))),
                                      SVector(pull[1], pull[2], pull[3], velocity[1, column]))
        values[places[7, 14, first(range)]] += slopes[4]
        for r in range
            winches.sides[r] == 0 && continue
            constants, inputs = reel_inputs(k, winches, r, column, position, velocity, columns)
            rates = ForwardDiff.jacobian(x -> reel_forces(constants, k.drag, winches.shares[r], x, wind), inputs)
            for j in axes(rates, 2)
                place = places[7, j, r]
                place == 0 && continue
                slope = slopes[1] * rates[7, j] + slopes[2] * rates[8, j] + slopes[3] * rates[9, j]
                values[place] += winches.sides[r] * slope
            end
        end
    end
    add_reel_derivatives!(values, jac, winches, nodes, columns, position, velocity, wind)
    any(>(0), drums.masses) || return nothing
    # by the reeled-out length, which changes the masses of the nodes
    rates = accelerations(k, position, velocity, wind, gravity, nodes, columns, ropes, drums, plates, panels)
    for (w, range) in enumerate(winches.ranges), r in range, (side, i) in enumerate(k.mesh.springs[winches.segments[r]])
        f, rest, share = k.mesh.free[i], columns[3][winches.segments[r]], winches.shares[r]
        f == 0 && continue
        growth = ForwardDiff.derivative(reeled -> reeled_rest(rest, share, reeled), position[1, winch_column(k, w)])
        for c in 1:3
            values[places[3side-3+c, 13, r]] +=
                mass_derivative(rates, nodes, velocity, gravity, c, f, drums.masses[r] * growth)
        end
    end
    return nothing
end
