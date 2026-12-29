# Copyright (c) 2026 Bart van de Lint, Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# What a run shows of its wings: the forces of the plates and panels, and the motion of the frame of each wing with the
# angles that follow from it. The definitions are those of SymbolicAWEModels.jl. A part of `PointLoads`, so that a log needs no memory
# for each step.

"""The frame of a wing and what acts on it. `_b` is a vector in the frame of the wing, the others are in that of the world."""
struct WingState
    R_b_to_w::SMatrix{3, 3, Float64, 9}
    pos_w::SVector{3, Float64}          # of the origin [m]
    vel_w::SVector{3, Float64}          # [m/s]
    acc_w::SVector{3, Float64}          # [m/s²]
    ω_b::SVector{3, Float64}            # [rad/s]
    wind_vec::SVector{3, Float64}       # at the origin [m/s]
    aero_force_b::SVector{3, Float64}   # of all plates or panels [N]
    aero_moment_b::SVector{3, Float64}  # about the origin [Nm]
end

"""The sections of a wing with panels, see [`VSMEngine`](@ref), whose vectors these are. `place` is the place in a `SysState`
before the first corner of its panels."""
struct WingSections
    place::Int
    struts::Vector{Tuple{Int, Int}}
    left_strut::Vector{Int}
    left_weight::Vector{Float64}
    le_offset::Matrix{Float64}
    te_offset::Matrix{Float64}
    gamma::Vector{Float64}
end

"""The wings of a run for [`add_wing_loads!`](@ref), and the results. `values` are those of the `plates`."""
struct WingLoads
    frames::Vector{KiteGeometry.WingFrame}  # of each wing
    bodies::Vector{Int}                     # of each wing
    bases::Vector{Union{Nothing, Int}}      # the `transform_base` of each wing
    stations::Vector{Vector{Int}}           # of each wing
    twists::Vector{Float64}                 # of each station [rad]
    moving::Vector{Bool}                    # if a point is free
    dampings::Vector{SVector{3, Float64}}   # `world_frame_damping` of each point [1/s]
    frame_dampings::Vector{SVector{3, Float64}}  # `body_frame_damping` of each point [1/s]
    damping_wings::Vector{Int}              # in whose frame the latter acts, see `damping_wings`
    plates::Any                             # `PlateWings`, or nothing; its type depends on the polars
    values::Matrix{Float64}                 # see `PLATE_ROWS`
    plate_points::Vector{Int}
    plate_wings::Vector{Int}                # not the numbers in `plates`, which leave out wings without plates
    corners::Vector{Int}                    # of each plate: the place in a `SysState` before its first corner
    panels::Union{Nothing, PanelWings}      # its own `values` are those of the start
    panel_values::Matrix{Float64}           # see `PANEL_ROWS`
    air::Vector{SVector{4, Float64}}        # see `point_air`, of each point of the panels
    sections::Vector{Union{Nothing, WingSections}}  # of each wing, nothing: without panels
    aero_points::Vector{Int}                # those with a plate, then those of the panels
    aero_wings::Vector{Int}
    forces::Vector{SVector{3, Float64}}     # of the plate or of the panels on each point [N]
    states::Vector{WingState}               # of each wing
end

"""The [`WingLoads`](@ref) of `sam` with its present parameters."""
function wing_loads(sam)
    (; points, spanwise_stations, wings) = sam.definition
    vectors() = zeros(SVector{3, Float64}, length(points))
    dampings = frame_dampings(sam.definition)
    plates, numbers = sam.integrator === nothing ? (plate_wings(sam), plate_stations(sam)) : (sam.plates, sam.plate_stations)
    values = plates === nothing ? zeros(PLATE_ROWS, 0) :
             sam.integrator === nothing ? plates.values : Matrix(run_parameters(sam)[5])
    plates === nothing ||
        (plates = PlateWings(plates.points, plates.wings, plates.z_refs, plates.y_refs, plates.polars, values))
    owners = Int[spanwise_stations[s].wing for s in numbers]
    plate_points = Int[only(spanwise_stations[s].points) for s in numbers]
    # during a run those of the kernel, because the VSM can have changed
    panels = sam.integrator === nothing ? panel_wings(sam) : sam.panels
    panel_points = panels === nothing ? Int[] : panels.points
    station_wings = Dict(Int(i) => Int(station.wing) for station in spanwise_stations for i in station.points)
    # the corners in a `SysState` are sorted by the wing, then by the station or the panel
    corners, sections, place = zeros(Int, length(numbers)), Union{Nothing, WingSections}[], length(points)
    for (w, mode) in enumerate(sam.aero)
        push!(sections, mode isa ContinuousAero ? wing_sections(running_engine(sam, w), place) : nothing)
        for p in findall(==(w), owners)
            corners[p] = place
            place += 4
        end
        mode isa ContinuousAero && (place += 4 * length(mode.gamma))
    end
    return WingLoads([wing_frame_points(wing) for wing in wings], [wing.body for wing in wings],
                     [transform_base(sam.transforms, wing.body) for wing in wings],
                     [findall(station -> station.wing == w, spanwise_stations) for w in eachindex(wings)],
                     [station_twist(sam, s) for s in eachindex(spanwise_stations)],
                     [point_type(point) != STATIC for point in points],
                     [point_parameter(sam, i, :world_frame_damping) for i in eachindex(points)],
                     SVector{3, Float64}[get(sam.parameters, (:points, i, :body_frame_damping), per_axis(damping))
                                         for (i, damping) in enumerate(dampings)], damping_wings(sam.definition, dampings),
                     plates, values, plate_points, owners, corners, panels,
                     panels === nothing ? zeros(PANEL_ROWS, 0) :
                     sam.integrator === nothing ? panels.values : Matrix(run_parameters(sam)[6]),
                     zeros(SVector{4, Float64}, length(panel_points)), sections, [plate_points; panel_points],
                     [owners; Int[station_wings[i] for i in panel_points]], vectors(),
                     Vector{WingState}(undef, length(wings)))
end

wing_sections(engine, place) =
    WingSections(place, engine.wing_segments, engine.section_left_strut, engine.section_left_weight, engine.section_le_offset,
                 engine.section_te_offset, engine.gamma)

"""The base point of the first of the `transforms` that moves `body`: 0 for the origin of the world, nothing if none moves it."""
function transform_base(transforms, body)
    k = findfirst(transform -> body in transform.bodies, transforms)
    return k === nothing ? nothing : something(transforms[k].base_point, 0)
end

"""Add the forces of the plates and panels to those of the points in the [`PointLoads`](@ref), and calculate the state of
each wing."""
function add_wing_loads!(loads)
    (; positions, velocities, wind, own_drag) = loads
    wings = loads.wings
    fill!(wings.forces, zero(eltype(wings.forces)))
    plate_forces!(loads, wings.plates)
    panel_forces!(loads, wings.panels)
    loads.forces .+= wings.forces
    for (w, frame) in enumerate(wings.frames)
        motion = frame_motion(loads, w)
        (; R_b_to_w, origin, vel_w, ω_b) = motion
        acc_w = force = moment = zero(vel_w)
        for (i, weight) in frame.origin
            wings.moving[i] || continue
            acc_w += weight * (loads.forces[i] / loads.live_masses[i] - wings.dampings[i] .* velocities[i] +
                               point_frame_damping(loads, i, w, motion))
        end
        for (i, owner) in zip(wings.aero_points, wings.aero_wings)
            owner == w || continue
            force += wings.forces[i]
            moment += cross(positions[i] - origin, wings.forces[i])
        end
        wings.states[w] = WingState(R_b_to_w, origin, vel_w, acc_w, ω_b,
                                    wind_at(own_drag.profile, origin[3], wind), R_b_to_w' * force, R_b_to_w' * moment)
    end
    return nothing
end

"""The frame of wing `w` in the [`PointLoads`](@ref) and how it moves, with the `spin` and the `stretch` of its
[`flight_frame`](@ref)."""
function frame_motion(loads, w)
    (; positions, velocities, wings) = loads
    frame, base = wings.frames[w], wings.bases[w]
    R_b_to_w, origin = KiteGeometry.wing_frame(positions, frame)
    vel_w = KiteGeometry.ref_position(velocities, frame.origin)
    ω_b = frame_turn_rate(positions, velocities, frame, R_b_to_w)
    flight = base === nothing ? (; spin = zero(vel_w), stretch = 0.0) :
             small_earth_motion(origin - base_position(loads, base), vel_w, R_b_to_w[:, 2], R_b_to_w * ω_b)
    return (; R_b_to_w, origin, vel_w, ω_b, flight...)
end

"""The position of the `base` of a wing, a point, or 0 for the origin of the world."""
base_position(loads, base) = base == 0 ? zero(SVector{3, Float64}) : loads.positions[base]

"""The acceleration of point `i` by its `body_frame_damping`. `motion` is the [`frame_motion`](@ref) of wing `w`."""
function point_frame_damping(loads, i, w, motion)
    (; positions, velocities, wings) = loads
    owner, coefficients = wings.damping_wings[i], wings.frame_dampings[i]
    (owner == 0 || iszero(coefficients)) && return zero(coefficients)
    (; R_b_to_w, origin, vel_w, spin, stretch) = owner == w ? motion : frame_motion(loads, owner)
    relative = frame_relative_velocity(positions[i] - origin, velocities[i] - vel_w, spin, stretch)
    return frame_damping_acceleration(coefficients, R_b_to_w, relative)
end

"""Write the force of each plate into the `loads`. The type of the `plates` is not known before: with only these arguments,
the call allocates nothing."""
plate_forces!(_loads, ::Nothing) = nothing
function plate_forces!(loads, plates::PlateWings)
    (; positions, velocities, wind) = loads
    for (p, i) in enumerate(plates.points)
        w = plates.wings[p]
        calc_cl, calc_cd = plates.polars[w]
        inputs = [positions[i]; velocities[i]; point_sum(positions, plates.z_refs[w]); point_sum(positions, plates.y_refs[w])]
        plate = ntuple(r -> plates.values[r, p], Val(PLATE_ROWS))
        loads.wings.forces[i] = plate_force(plate, calc_cl, calc_cd, loads.own_drag, inputs, wind)
    end
    return nothing
end

"""Write the forces of the panels on each point into the `loads`."""
panel_forces!(_loads, ::Nothing) = nothing
function panel_forces!(loads, panels::PanelWings)
    (; positions, velocities, wind, own_drag) = loads
    (; air, forces, panel_values) = loads.wings
    for (s, i) in enumerate(panels.points)
        air[s] = point_air(own_drag, positions[i], velocities[i], wind)
    end
    directions(w) = [point_sum(positions, panels.z_refs[w]); point_sum(positions, panels.y_refs[w])]
    sum_panels!(panels, i -> positions[i], directions, air, panel_values) do i, force
        forces[i] += force
        return nothing
    end
    return nothing
end

"""The sum of the `vectors` of the points `refs`, pairs of a point and its factor."""
point_sum(vectors, refs) = sum(factor * vectors[i] for (i, factor) in refs; init = zero(eltype(vectors)))

"""The angular velocity of the `frame` of a wing with the rotation matrix `R_b_to_w`, in this frame [rad/s]."""
function frame_turn_rate(positions, velocities, frame, R_b_to_w)
    direction(vectors, (from, to)) = KiteGeometry.ref_position(vectors, to) - KiteGeometry.ref_position(vectors, from)
    z, y = direction(positions, frame.z_ref_points), direction(positions, frame.y_ref_points)
    z_rate, y_rate = direction(velocities, frame.z_ref_points), direction(velocities, frame.y_ref_points)
    return axes_turn_rate(z, y, z_rate, y_rate, R_b_to_w)
end

"""The angular velocity of the [`wing_axes`](@ref) `R_b_to_w` with the directions `z` and `y` and their rates, in the frame
of the wing [rad/s]."""
function axes_turn_rate(z, y, z_rate, y_rate, R_b_to_w)
    W = R_b_to_w' * ForwardDiff.derivative(time -> hcat(wing_axes(z + time * z_rate, y + time * y_rate)...), 0.0)
    return SVector(W[3, 2], W[1, 3], W[2, 1])
end

"""The apparent wind of a wing in its own frame [m/s]."""
apparent_wind_b(state::WingState) = state.R_b_to_w' * (state.wind_vec - state.vel_w)

"""The side slip angle of a wing [rad], NaN without wind."""
function side_slip(state::WingState)
    va = apparent_wind_b(state)
    return norm(va) > 1e-6 ? atan(va[2], hypot(va[1], va[3])) : NaN
end

"""The angles of a wing [rad] and their rates [rad/s], from its `state`, the position `base` from which the elevation and the
azimuth count, and the `twist` at the middle of its span, which is a part of the angle of attack. The heading is the
direction of the nose, and the course that of the velocity: 0 to the zenith, and positive to the right, seen from the base."""
function wing_angles(state::WingState, base, twist)
    (; R_b_to_w, vel_w, ω_b) = state
    position, chord, va = state.pos_w - base, R_b_to_w[:, 1], apparent_wind_b(state)  # the chord points away from the nose
    R_t_to_w = KiteGeometry.calc_R_t_to_w(position)  # x to a lower elevation, y to a higher azimuth, z away from the base
    down, left, radial = R_t_to_w[:, 1], R_t_to_w[:, 2], smooth_unit(position)
    y_view = smooth_unit(cross(radial, chord))
    R_v_to_w = hcat(cross(y_view, radial), y_view, radial)  # x along the chord, seen from the base
    return (; elevation = KiteUtils.calc_elevation(position), azimuth = KiteUtils.azimuth_east(position),
            heading = atan(dot(chord, left), dot(chord, down)),
            course = atan(0 - dot(vel_w, left), 0 - dot(vel_w, down)),  # not -dot: the course is 0 at rest, not -π
            aoa = atan(va[3], va[1]) + twist, turn_rate = R_v_to_w' * (R_b_to_w * ω_b),
            elevation_vel = -dot(vel_w, down) / norm(position),
            azimuth_vel = dot(vel_w, left) / hypot(position[1], position[2]))
end

"""The [`wing_angles`](@ref) of wing `w` in the [`PointLoads`](@ref)."""
function wing_angles(loads, w)
    (; states, bases, twists, stations) = loads.wings
    base = base_position(loads, something(bases[w], 0))  # also without a transform, the origin of the world
    return wing_angles(states[w], base, mid_span_twist(s -> twists[s], stations[w]))
end

"""The twist at the middle of the span of a wing [rad]: that of its middle station, or the mean of the two middle ones, and
zero without stations. `twist(s)` is that of station `s`."""
function mid_span_twist(twist, stations)
    isempty(stations) && return 0.0
    n = length(stations)
    return (twist(stations[(n + 1) ÷ 2]) + twist(stations[n ÷ 2 + 1])) / 2
end

"""The corners of the square that shows a plate with the `values` in the frame `R_b_to_w` [m]. It has the area of the plate,
and its point is at a quarter of the chord."""
function plate_corners(values, point, R_b_to_w)
    area, twist = values[1], values[2]
    y_airf = SVector(values[6], values[7], values[8])
    x_airf = normalize(SVector(values[3], values[4], values[5]))
    chord = R_b_to_w * (sqrt(area) * (cos(twist) * x_airf + sin(twist) * cross(y_airf, x_airf)))
    half_span = R_b_to_w * (sqrt(area) / 2 * y_airf)
    front = point - chord / 4
    back = front + chord
    return front + half_span, back + half_span, back - half_span, front - half_span
end

"""The leading and the trailing edge of section `s` of a wing [m], at which the forces of its panels are calculated."""
function section_edges(sections, s, positions, R_b_to_w)
    left, weight = sections.left_strut[s], sections.left_weight[s]
    (le_a, te_a), (le_b, te_b) = sections.struts[left], sections.struts[left + 1]
    edge(a, b, offset) = weight * positions[a] + (1 - weight) * positions[b] +
                         R_b_to_w * SVector(offset[1, s], offset[2, s], offset[3, s])
    return edge(le_a, le_b, sections.le_offset), edge(te_a, te_b, sections.te_offset)
end

"""Write the corners of the panels of each wing and their circulation into the `state`."""
function write_panel_corners!(state, loads, zoom)
    (; wings, positions) = loads
    first_panel = 0
    for (w, sections) in enumerate(wings.sections)
        sections === nothing && continue
        (; place, gamma) = sections
        R_b_to_w = wings.states[w].R_b_to_w
        le, te = section_edges(sections, 1, positions, R_b_to_w)
        for p in eachindex(gamma)
            next_le, next_te = section_edges(sections, p + 1, positions, R_b_to_w)
            for corner in (le, te, next_te, next_le)
                place += 1
                state.X[place], state.Y[place], state.Z[place] = corner .* zoom
            end
            le, te = next_le, next_te
            state.gamma_distribution[first_panel + p] = gamma[p]
        end
        first_panel += length(gamma)
    end
    return nothing
end

"""Write the wings in the [`PointLoads`](@ref) into the `state`: after the points, four corners for each plate and panel,
then the origin of each wing at the place of its body."""
function write_wings!(state, loads, zoom)
    (; wings, positions) = loads
    (; states, bodies, forces, values, corners) = wings
    for i in eachindex(forces)
        state.aero_force_x[i], state.aero_force_y[i], state.aero_force_z[i] = forces[i]
    end
    copyto!(state.twist_angles, wings.twists)
    for (p, i) in enumerate(wings.plate_points)
        plate = ntuple(r -> values[r, p], Val(PLATE_ROWS))
        for (c, corner) in enumerate(plate_corners(plate, positions[i], states[wings.plate_wings[p]].R_b_to_w))
            place = corners[p] + c
            state.X[place], state.Y[place], state.Z[place] = corner .* zoom
        end
    end
    write_panel_corners!(state, loads, zoom)
    first_body = length(positions) + 4 * (length(corners) + length(state.gamma_distribution))
    for (w, wing) in enumerate(states)
        body = bodies[w]
        place = first_body + body
        state.X[place], state.Y[place], state.Z[place] = wing.pos_w .* zoom
        state.VX[place], state.VY[place], state.VZ[place] = wing.vel_w
        state.acc_x[place], state.acc_y[place], state.acc_z[place] = wing.acc_w
        state.wind_x[place], state.wind_y[place], state.wind_z[place] = wing.wind_vec
        state.Qw[body], state.Qx[body], state.Qy[body], state.Qz[body] =
            KiteGeometry.rotation_matrix_to_quaternion(wing.R_b_to_w)
        state.turn_rate_x[body], state.turn_rate_y[body], state.turn_rate_z[body] = wing.ω_b
        state.aero_force_KA_x[w], state.aero_force_KA_y[w], state.aero_force_KA_z[w] = wing.aero_force_b
        state.aero_moment_KA_x[w], state.aero_moment_KA_y[w], state.aero_moment_KA_z[w] = wing.aero_moment_b
        angles = wing_angles(loads, w)
        state.elevations[w], state.azimuths[w] = angles.elevation, angles.azimuth
        state.headings[w], state.courses[w], state.AoAs[w] = angles.heading, angles.course, angles.aoa
    end
    kite = first(states)
    state.acc, state.v_app, state.side_slip = norm(kite.acc_w), norm(apparent_wind_b(kite)), side_slip(kite)
    copyto!(state.turn_rates, kite.ω_b)
    copyto!(state.v_wind_kite, kite.wind_vec)
    copyto!(state.vel_kite, kite.vel_w)
    return nothing
end
