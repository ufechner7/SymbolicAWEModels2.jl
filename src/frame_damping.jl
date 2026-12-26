# Copyright (c) 2026 Bart van de Lint, Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The `body_frame_damping` of the points: it slows down their motion relative to their wing, but not the flight of the whole
# kite over the sphere around the base of its tether, its turning about the tether, and reeling out. The physics and the
# choice of the wing are those of SymbolicAWEModels.jl.

"""The rotation matrix `R_b_to_w` of a wing, and how the frame moves that flies with it: its `spin` [rad/s], and the
`stretch` [1/s], the rate of the distance from the base divided by this distance. `motion` are the position [m] and the
velocity [m/s] of the origin of the wing, the directions of its z-axis and about of its y-axis with any length, and their
rates: 18 numbers. `base` is the point about which the kite flies, or nothing: then the frame only moves with the origin."""
function flight_frame(motion, base)
    origin, origin_vel, z, y, z_rate, y_rate = ntuple(n -> three(motion, 3n - 2), Val(6))
    R_b_to_w = hcat(wing_axes(z, y)...)
    base === nothing && return (; R_b_to_w, spin = zero(origin_vel), stretch = zero(eltype(motion)))
    turn_rate = R_b_to_w * axes_turn_rate(z, y, z_rate, y_rate, R_b_to_w)
    return (; R_b_to_w, small_earth_motion(origin - base, origin_vel, R_b_to_w[:, 2], turn_rate)...)
end

"""Three numbers of `values` from `start`."""
@inline three(values, start) = SVector(values[start], values[start + 1], values[start + 2])

"""The `spin` and the `stretch` of the frame with the z-axis from the base to the kite, and the y-axis along its `span`.
`radius` is the vector from the base to the kite, `vel` its velocity, and `turn_rate` its angular velocity in the frame of the
world. The limits are for a kite at its base, and for a span along the tether."""
function small_earth_motion(radius, vel, span, turn_rate)
    square = max(dot3(radius, radius), 1e-6)
    stretch = dot3(radius, vel) / square
    up = radius / sqrt(square)
    up_rate = (vel - stretch * radius) / sqrt(square)
    span_up = dot3(span, up)
    heading_rate = (dot3(turn_rate, up) - span_up * (dot3(turn_rate, span) - dot3(cross(span, up), up_rate))) /
                   max(1 - span_up^2, 1e-3)
    return (; spin = cross(radius, vel) / square + heading_rate * up, stretch)
end

"""The velocity of a point relative to the [`flight_frame`](@ref). `offset` and `vel` are its position and velocity minus those
of the origin of the wing."""
frame_relative_velocity(offset, vel, spin, stretch) = vel - cross(spin, offset) - stretch * offset

"""The acceleration of a point by its damping `coefficients` [1/s], one for each axis of the wing, at the velocity `vel`
relative to the [`flight_frame`](@ref)."""
frame_damping_acceleration(coefficients, R_b_to_w, vel) = -(R_b_to_w * map3(*, coefficients, R_b_to_w' * vel))

"""The `motion` for [`flight_frame`](@ref) of the wing with the reference points `frame`, a `KiteGeometry.WingFrame`."""
function wing_motion(positions, velocities, frame)
    sum_of(vectors, refs) = KiteGeometry.ref_position(vectors, refs)
    direction(vectors, (from, to)) = sum_of(vectors, to) - sum_of(vectors, from)
    return [SVector{3}(sum_of(positions, frame.origin)); SVector{3}(sum_of(velocities, frame.origin));
            SVector{3}(direction(positions, frame.z_ref_points)); SVector{3}(direction(positions, frame.y_ref_points));
            SVector{3}(direction(velocities, frame.z_ref_points)); SVector{3}(direction(velocities, frame.y_ref_points))]
end

"""The `body_frame_damping` of a point or a tether, nothing if it has none."""
own_frame_damping(item) = item.model isa KiteGeometry.NoModel ? nothing : item.model.body_frame_damping

"""
    damping_wings(definition)

For each point the wing in whose frame its `body_frame_damping` acts, or 0. It is the wing of its station, else its
`wing_idx`. A free point without these, but with a `body_frame_damping`, belongs to the wing on which its tether or bridle
hangs: the only one whose points are connected with it by segments, without a fixed point in between. An error if a free
point is damped, but has no wing.
"""
function damping_wings(definition)
    (; points, segments, spanwise_stations) = definition
    wings = [point.model isa KiteGeometry.NoModel ? 0 : Int(something(point.model.wing_idx, 0)) for point in points]
    for station in spanwise_stations, i in station.points
        wings[i] = station.wing
    end
    loose = [wings[i] == 0 && point_type(point) != STATIC for (i, point) in enumerate(points)]
    neighbors = [Int[] for _ in points]
    for segment in segments
        a, b = segment.points
        push!(neighbors[a], b)
        push!(neighbors[b], a)
    end
    result, seen = copy(wings), falses(length(points))
    for start in findall(loose)
        seen[start] && continue
        chain = loose_chain!(seen, neighbors, loose, start)
        touched = unique(wings[j] for i in chain for j in neighbors[i] if wings[j] > 0 && point_type(points[j]) != STATIC)
        length(touched) == 1 || continue
        for i in chain
            own_frame_damping(points[i]) === nothing || (result[i] = only(touched))
        end
    end
    for (i, point) in enumerate(points)
        loose[i] && result[i] == 0 && !is_unset(own_frame_damping(point)) &&
            error("point $(point.name): it has a body_frame_damping, but belongs to no wing in whose frame it could act")
    end
    return result
end

"""The `loose` points that are connected with `start` by loose points. They are marked as `seen`."""
function loose_chain!(seen, neighbors, loose, start)
    chain = [start]
    seen[start] = true
    for i in chain, next in neighbors[i]  # the chain grows during the loop
        loose[next] && !seen[next] || continue
        seen[next] = true
        push!(chain, next)
    end
    return chain
end
