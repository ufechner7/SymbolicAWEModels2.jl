# Copyright (c) 2026 Bart van de Lint, Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The `body_frame_damping` of the points: it slows down their motion relative to their wing, but not the flight of the whole
# kite over the sphere around the base of its tether, its turning about the tether, and reeling out. The physics and the
# choice of the wing are those of SymbolicAWEModels.jl. It is an acceleration that does not depend on the mass, so the kernel adds
# it after the forces.

"""The rotation matrix `R_b_to_w` of a wing, and how the frame moves that flies with it: its `spin` [rad/s], and the
`stretch` [1/s], the rate of the distance from the base divided by this distance. `motion` are the position [m] and the
velocity [m/s] of the origin of the wing, the directions of its z-axis and about of its y-axis with any length, and their
rates: 18 numbers, see [`wing_motion`](@ref). `base` is the point about which the kite flies, or nothing: then the frame only
moves with the origin."""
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

"""The `motion` for [`flight_frame`](@ref) of wing `w` of the `frames`, and its base. `m` is the mesh."""
Base.@propagate_inbounds function wing_motion(frames, w, position, velocity, m)
    rest = zero(SVector{3, Float64})  # the velocity of a fixed node
    sum_of(values, refs, fixed) = ref_sum(refs) do i
        node_value(values, m, i, fixed(i))
    end
    positions(refs) = sum_of(position, refs, i -> m.start[i])
    velocities(refs) = sum_of(velocity, refs, Returns(rest))
    origin, z, y = frames.origins[w], frames.z_refs[w], frames.y_refs[w]
    motion = [positions(origin); velocities(origin); positions(z); positions(y); velocities(z); velocities(y)]
    base = frames.bases[w]
    return motion, base === nothing ? nothing : positions(base)
end

"""The sum of `factor * vector(i)` over the pairs of a point `i` and its `factor` in `refs`."""
@inline function ref_sum(vector, refs)
    total = zero(SVector{3, Float64})
    for (i, factor) in refs
        total = total + factor * vector(i)
    end
    return total
end

"""Add the `body_frame_damping` to the accelerations `result`. `values` are the coefficients, three for each damped point."""
add_frame_damping!(_result, _k, ::Nothing, _position, _velocity, _values) = nothing
function add_frame_damping!(result, k, frames::DampingFrames, position, velocity, values)
    m = k.mesh
    @inbounds for w in eachindex(frames.origins)
        motion, base = wing_motion(frames, w, position, velocity, m)
        (; R_b_to_w, spin, stretch) = flight_frame(motion, base)
        for (n, i) in enumerate(frames.points)
            frames.wings[n] == w || continue
            f = m.free[i]
            offset = three(view(position, :, f), 1) - three(motion, 1)
            vel = three(view(velocity, :, f), 1) - three(motion, 4)
            relative = frame_relative_velocity(offset, vel, spin, stretch)
            acceleration = frame_damping_acceleration(three(view(values, :, n), 1), R_b_to_w, relative)
            for c in 1:3
                result[c, f] += acceleration[c]
            end
        end
    end
    return nothing
end

const NO_REFS = PointRefs()  # a constant, so that `frame_references` needs no memory

"""The references of wing `w`: those of the position and those of the velocity of a node, as tuples of the points with their
factors and the first of the three columns of [`frame_derivatives`](@ref) that belong to them."""
frame_references(frames, w) =
    (((frames.origins[w], 1), (frames.z_refs[w], 7), (frames.y_refs[w], 10), (something(frames.bases[w], NO_REFS), 19)),
     ((frames.origins[w], 4), (frames.z_refs[w], 13), (frames.y_refs[w], 16)))

"""The entries (row, column) of the Jacobian that the `body_frame_damping` needs besides those of the segments, see
[`coupling_entries`](@ref)."""
frame_entries(_k, ::Nothing) = Tuple{Int, Int}[]
function frame_entries(k, frames::DampingFrames)
    free = k.mesh.free
    pairs = Set((free[i], free[j]) for (i, w) in zip(frames.points, frames.wings)
                for (refs, _) in first(frame_references(frames, w)) for (j, _) in refs if free[j] > 0 && j != i)
    return coupling_entries(k, sort!(collect(pairs)))
end

"""The places of the first entry of each column of each 3 × 3 block of the Jacobian, in the order in which
[`add_frame_derivatives!`](@ref) adds the blocks. `place(row, column)` is the place of an entry in the matrix, which has
complete blocks."""
frame_places(_k, ::Nothing, _place) = NTuple{3, Int}[]
function frame_places(k, frames::DampingFrames, place)
    velocities, places, free = 3moving_count(k), NTuple{3, Int}[], k.mesh.free
    add!(row, column, offset) =
        push!(places, ntuple(c -> place(velocities + 3 * row - 2, offset + 3 * column - 3 + c), 3))
    for w in eachindex(frames.origins), (n, i) in enumerate(frames.points)
        frames.wings[n] == w || continue
        add!(free[i], free[i], 0)
        add!(free[i], free[i], velocities)
        for (offset, references) in zip((0, velocities), frame_references(frames, w)), (refs, _) in references, (j, _) in refs
            free[j] == 0 || add!(free[i], free[j], offset)
        end
    end
    return places
end

"""The derivatives of the numbers of the [`flight_frame`](@ref), those of its matrix, `spin` and `stretch`, by the `motion`
and by the `base`: 13 × 21 numbers."""
frame_rates(motion, base::SVector) = ForwardDiff.jacobian([motion; base]) do x
    frame_numbers(flight_frame(x[SVector{18}(1:18)], three(x, 19)))
end
frame_rates(motion, ::Nothing) =
    [ForwardDiff.jacobian(x -> frame_numbers(flight_frame(x, nothing)), motion) zeros(SMatrix{13, 3, Float64, 39})]
frame_numbers((; R_b_to_w, spin, stretch)) = [SVector{9}(R_b_to_w); spin; SVector(stretch)]

"""The derivatives of the [`frame_damping_acceleration`](@ref) of a point: by its position, by its velocity, and by the
`motion` and the base of its wing, 21 columns. `rates` are the [`frame_rates`](@ref). Two steps with few numbers each are seven
times as fast as one with all of them."""
function frame_derivatives(coefficients, frame, rates, offset, vel)
    (; R_b_to_w, spin, stretch) = frame
    relative(x) = frame_relative_velocity(three(x, 1), three(x, 4), three(x, 7), x[10])
    inputs = [offset; vel; spin; SVector(stretch)]
    by_inputs = ForwardDiff.jacobian(relative, inputs)
    acceleration(x) = frame_damping_acceleration(coefficients, SMatrix{3, 3}(x[SVector{9}(1:9)]), three(x, 10))
    by_frame = ForwardDiff.jacobian(acceleration, [SVector{9}(R_b_to_w); relative(inputs)])
    by_relative = three_columns(by_frame, 10) * by_inputs
    by_position, by_velocity = three_columns(by_relative, 1), three_columns(by_relative, 4)
    by_wing = by_frame[:, SVector{9}(1:9)] * rates[SVector{9}(1:9), :] +
              by_relative[:, SVector{4}(7:10)] * rates[SVector{4}(10:13), :]
    # the offset and the velocity are those relative to the origin
    return by_position, by_velocity, by_wing - [by_position by_velocity zeros(SMatrix{3, 15, Float64, 45})]
end

"""Add the derivatives of the `body_frame_damping` to the stored entries `stored`. `values` are the coefficients."""
add_frame_derivatives!(_stored, _jac, ::Nothing, _values, _position, _velocity) = nothing
function add_frame_derivatives!(stored, jac, frames::DampingFrames, values, position, velocity)
    m, places, n = jac.kernel.mesh, jac.frame_places, 0
    @inbounds for w in eachindex(frames.origins)
        motion, base = wing_motion(frames, w, position, velocity, m)
        frame, rates = flight_frame(motion, base), frame_rates(motion, base)
        references = frame_references(frames, w)
        for (p, i) in enumerate(frames.points)
            frames.wings[p] == w || continue
            f = m.free[i]
            offset = three(view(position, :, f), 1) - three(motion, 1)
            vel = three(view(velocity, :, f), 1) - three(motion, 4)
            by_position, by_velocity, by_wing = frame_derivatives(three(view(values, :, p), 1), frame, rates, offset, vel)
            add_block!(stored, places[n + 1], by_position)
            add_block!(stored, places[n + 2], by_velocity)
            n = add_reference_blocks!(stored, places, n + 2, m, first(references), by_wing)
            n = add_reference_blocks!(stored, places, n, m, last(references), by_wing)
        end
    end
    return nothing
end

"""Add the blocks of the free points of the `references`, see [`frame_references`](@ref), after the first `n` of the `places`.
Returns the number of the last one."""
Base.@propagate_inbounds function add_reference_blocks!(stored, places, n, m, references, by_wing)
    for (refs, first_column) in references
        block = three_columns(by_wing, first_column)
        for (j, factor) in refs
            m.free[j] == 0 && continue
            add_block!(stored, places[n += 1], factor * block)
        end
    end
    return n
end

"""The `body_frame_damping` of a point or a tether, nothing if it has none."""
own_frame_damping(item) = item.model isa KiteGeometry.NoModel ? nothing : item.model.body_frame_damping

"""The `body_frame_damping` of each point of `definition`: its own, or for an inner point of a tether without its own that of the
tether, or nothing."""
function frame_dampings(definition)
    (; points, segments, tethers) = definition
    dampings = Any[own_frame_damping(point) for point in points]
    for tether in tethers
        damping = own_frame_damping(tether)
        damping === nothing && continue
        ends = [Int(i) for k in tether.segments for i in segments[k].points]
        for i in unique(ends)
            dampings[i] === nothing && count(==(i), ends) > 1 && (dampings[i] = damping)
        end
    end
    return dampings
end

"""
    damping_wings(definition, dampings = frame_dampings(definition))

For each point the wing in whose frame its `body_frame_damping` acts, or 0. It is the wing of its station, else its
`wing_idx`. A free point without these, but with a `body_frame_damping`, belongs to the wing on which its tether or bridle
hangs: the only one whose points are connected with it by segments, without a fixed point in between. An error if a free
point is damped, but has no wing.
"""
function damping_wings(definition, dampings = frame_dampings(definition))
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
            dampings[i] === nothing || (result[i] = only(touched))
        end
    end
    for (i, point) in enumerate(points)
        loose[i] && result[i] == 0 && !is_unset(dampings[i]) &&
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

"""
    set_body_frame_damping(definition::SystemDefinition, damping[, points])
    set_body_frame_damping(rows, damping[, items])

Set the `body_frame_damping` [1/s] of the points of `definition`, or of its `rows`, such as `definition.tethers`: one number
or one for each axis of the wing. `points` and `items` are names or indices, by default all. It slows down the motion relative
to the wing, but not the flight of the whole kite. Call it before [`SymbolicAWEModel`](@ref); during a run, use
[`set_run_value!`](@ref).
"""
set_body_frame_damping(definition::SystemDefinition, damping, points = damped_rows(definition.points)) =
    set_body_frame_damping(definition.points, damping, points)
set_body_frame_damping(rows::AbstractVector, damping, items = damped_rows(rows)) =
    set_damping!(rows, :body_frame_damping, damping, items)

"""
    set_world_frame_damping(definition::SystemDefinition, damping[, points])
    set_world_frame_damping(points, damping[, items])

Set the `world_frame_damping` [1/s] of points, as [`set_body_frame_damping`](@ref): one number or one for each axis of the
world. It slows down any motion.
"""
set_world_frame_damping(definition::SystemDefinition, damping, points = damped_rows(definition.points)) =
    set_world_frame_damping(definition.points, damping, points)
set_world_frame_damping(rows::AbstractVector, damping, items = damped_rows(rows)) =
    set_damping!(rows, :world_frame_damping, damping, items)

"""The indices of the `rows` that can have a damping: a fixed point can be without a model."""
damped_rows(rows) = findall(row -> !(row.model isa KiteGeometry.NoModel), rows)

"""Set the `damping` of the `items` of the `rows`, each with a vector of its own, so that they can be changed one by one."""
function set_damping!(rows, column, damping, items)
    foreach(item -> setproperty!(rows[item].model, column, Vector{Float64}(per_axis(damping))), items)
    return nothing
end

"""The [`DampingFrames`](@ref) of `sam` for its kernel, nothing if no free point of a wing has a `body_frame_damping`. A zero
counts too."""
function damping_frames(sam)
    (; definition, transforms) = sam
    dampings, free = frame_dampings(definition), free_indices(definition)
    owners = damping_wings(definition, dampings)
    points = [i for i in eachindex(owners) if free[i] > 0 && owners[i] > 0 && dampings[i] !== nothing]
    isempty(points) && return nothing
    values = stack(i -> collect(per_axis(dampings[i])), points)
    all(isfinite, values) || error("the body_frame_damping of the points and tethers must be finite")
    used = unique(owners[points])
    frames = [wing_frame_points(definition.wings[w]) for w in used]
    bases = map(used) do w
        base = transform_base(transforms, definition.wings[w].body)
        base === nothing ? nothing : base == 0 ? PointRefs() : PointRefs([base => 1.0])
    end
    return DampingFrames([[i => weight for (i, weight) in frame.origin] for frame in frames],
                         [ref_factors(frame.z_ref_points) for frame in frames],
                         [ref_factors(frame.y_ref_points) for frame in frames],
                         bases, points, [findfirst(==(owners[i]), used)::Int for i in points], values)
end
