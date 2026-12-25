# Copyright (c) 2026 Bart van de Lint, Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Flat plates, the aerodynamics of a wing with `AeroPlate`: each one gives a force on one point, from the apparent wind
# in the frame of the wing and the lift and drag coefficients in tables. The physics is that of SymbolicAWEModels.jl.

"""A cubic polynomial between each two points of a table `x`, `y`, smooth at the points: `curvature` is the second
derivative there. A function of one number, an error outside of the table."""
struct PolarSpline
    x::Vector{Float64}
    y::Vector{Float64}
    curvature::Vector{Float64}
end

function (spline::PolarSpline)(value)
    (; x, y, curvature) = spline
    # not the opposite: NaN, with which a solver rejects a step, must not be an error
    (value < first(x) || value > last(x)) && throw(DomainError(value, "outside of the table of a plate"))
    i = clamp(searchsortedlast(x, value), 1, length(x) - 1)
    @inbounds begin
        width, left, right = x[i + 1] - x[i], value - x[i], x[i + 1] - value
        return (curvature[i] * right^3 + curvature[i + 1] * left^3) / (6 * width) +
               (y[i] / width - curvature[i] * width / 6) * right + (y[i + 1] / width - curvature[i + 1] * width / 6) * left
    end
end

"""
    create_plate_interpolations(alpha_cl, cl_data, cd_data; alpha_cd = nothing, spline = :cubic)

The lift and the drag coefficient as functions of the angle of attack in degrees, for [`AeroPlate`](@ref). The tables are
`cl_data` at the angles `alpha_cl` and `cd_data` at `alpha_cd`, or without it also at `alpha_cl`. The functions are natural
cubic splines, or with `spline = :linear` straight between the points.
"""
function create_plate_interpolations(alpha_cl, cl_data, cd_data; alpha_cd = nothing, spline = :cubic)
    spline in (:cubic, :linear) || error("unknown spline: $spline, use :cubic or :linear")
    return polar_spline(alpha_cl, cl_data, spline, "lift"),
           polar_spline(something(alpha_cd, alpha_cl), cd_data, spline, "drag")
end

function polar_spline(alphas, coefficients, kind, name)
    x, y = Vector{Float64}(alphas), Vector{Float64}(coefficients)
    n = length(x)
    n == length(y) && n >= 2 || error("the $name table of a plate needs as many angles as coefficients, at least two")
    all(isfinite, x) && all(isfinite, y) && all(>(0), diff(x)) ||
        error("the $name table of a plate needs finite numbers and increasing angles")
    curvature = zeros(n)  # that at the ends stays zero
    if kind === :cubic && n > 2
        widths, slopes = diff(x), diff(y) ./ diff(x)
        curvature[2:n-1] = SymTridiagonal(2 .* (widths[1:n-2] .+ widths[2:n-1]), widths[2:n-2]) \ (6 .* diff(slopes))
    end
    return PolarSpline(x, y, curvature)
end

"""`a` with the length 1, but smooth at zero, as in SymbolicAWEModels.jl."""
smooth_unit(a) = a / sqrt(dot3(a, a) + SMOOTH_FLOOR^2)

"""The axes of a wing from the directions of its z-axis and about of its y-axis, vectors of any length."""
function wing_axes(z_direction, y_direction)
    z_wing = smooth_unit(z_direction)
    x_wing = smooth_unit(cross(smooth_unit(y_direction), z_wing))
    return x_wing, cross(z_wing, x_wing), z_wing
end

"""The aerodynamic force on a flat plate [N]. `plate` are its [`PLATE_ROWS`](@ref), and `calc_cl` and `calc_cd` its
coefficients as functions of the angle of attack in degrees. The `inputs` are the position [m] and velocity [m/s] of its
point, and the directions of the z-axis and about of the y-axis of the wing with any length, 12 numbers. `air` has the
density of the air and the profile of the `wind`."""
function plate_force(plate, calc_cl, calc_cd, air, inputs, wind)
    vector(j) = SVector(inputs[j], inputs[j+1], inputs[j+2])
    pos, vel = vector(1), vector(4)
    x_wing, y_wing, z_wing = wing_axes(vector(7), vector(10))
    apparent_w = wind_at(air.profile, pos[3], wind) - vel
    apparent = SVector(dot3(apparent_w, x_wing), dot3(apparent_w, y_wing), dot3(apparent_w, z_wing))
    # from here on in the frame of the wing
    area, twist, drag_corr = plate[1], plate[2], plate[9]
    y_airf = SVector(plate[6], plate[7], plate[8])
    x_airf = smooth_unit(SVector(plate[3], plate[4], plate[5]))
    x_plate = cos(twist) * x_airf + sin(twist) * cross(y_airf, x_airf)
    z_plate = cross(x_plate, y_airf)
    along, normal = dot3(apparent, x_plate), dot3(apparent, z_plate)
    speed2 = along^2 + normal^2
    # Without wind in the plane of the profile, the derivatives of the angle would be NaN. The force is zero there.
    alpha = rad2deg(atan(normal, along + (iszero(speed2) ? SMOOTH_FLOOR : 0.0)))
    lift_dir = smooth_unit(cross(along * x_plate + normal * z_plate, y_airf))
    drag_dir = smooth_unit(cross(y_airf, lift_dir))
    half_rho = 0.5 * calc_rho(air, positive_part(pos[3]))
    force = half_rho * area * (speed2 * calc_cl(alpha) * lift_dir +
                               dot3(apparent, apparent) * drag_corr * calc_cd(alpha) * drag_dir)
    return force[1] * x_wing + force[2] * y_wing + force[3] * z_wing
end

"""The sum of the positions of the points `refs`, pairs of a point and its factor. The factors add up to zero: it is
a direction."""
Base.@propagate_inbounds function ref_direction(position, m, refs)
    direction = zero(SVector{3, eltype(position)})
    for (i, factor) in refs
        direction += factor * node_value(position, m, i, m.start[i])
    end
    return direction
end

"""The [`PLATE_ROWS`](@ref) of plate `p`, its coefficients, and its inputs for [`plate_force`](@ref)."""
Base.@propagate_inbounds function plate_inputs(k, wings, p, position, velocity, plates)
    m, i, w = k.mesh, wings.points[p], wings.wings[p]
    pos = node_value(position, m, i, m.start[i])
    vel = node_value(velocity, m, i, zero(SVector{3, eltype(velocity)}))
    inputs = [pos; vel; ref_direction(position, m, wings.z_refs[w]); ref_direction(position, m, wings.y_refs[w])]
    return ntuple(r -> plates[r, p], Val(PLATE_ROWS)), wings.polars[w], inputs
end

"""Add the forces of the plates to the `result` of [`accelerations`](@ref)."""
add_plates!(_result, _k, ::Nothing, _position, _velocity, _wind, _plates) = nothing
function add_plates!(result, k, wings::PlateWings, position, velocity, wind, plates)
    for (p, i) in enumerate(wings.points)
        f = k.mesh.free[i]
        f == 0 && continue
        plate, (calc_cl, calc_cd), inputs = plate_inputs(k, wings, p, position, velocity, plates)
        force = plate_force(plate, calc_cl, calc_cd, k.point_drag, inputs, wind)
        for c in 1:3
            result[c, f] += force[c]
        end
    end
    return nothing
end

"""The reference points of plate `p` that are free, as triples: the index among the free nodes, the first of the three
[`plate_force`](@ref) inputs that depend on it, and the factor."""
function plate_references(k, wings, p)
    w = wings.wings[p]
    return [(k.mesh.free[i], first_input, factor) for (first_input, refs) in ((7, wings.z_refs[w]), (10, wings.y_refs[w]))
            for (i, factor) in refs if k.mesh.free[i] > 0]
end

"""The entries (row, column) of the Jacobian that the plates need besides those of the segments, see
[`coupling_entries`](@ref)."""
plate_entries(_k, ::Nothing) = Tuple{Int, Int}[]
plate_entries(k, wings::PlateWings) =
    coupling_entries(k, unique((k.mesh.free[i], f) for (p, i) in enumerate(wings.points) if k.mesh.free[i] > 0
                               for (f, _, _) in plate_references(k, wings, p) if f != k.mesh.free[i]))

"""Where the derivatives of the force on a plate by three of its inputs, from `first_input` on, belong in the matrix:
the `places`, and the `factor` by which the inputs depend on the state."""
struct PlateBlock
    first_input::Int
    factor::Float64
    places::NTuple{9, Int}
end

"""The [`PlateBlock`](@ref)s of each plate, none if its point is fixed. `place(row, column)` is the place of an entry."""
plate_blocks(_k, ::Nothing, _place) = Vector{PlateBlock}[]
function plate_blocks(k, wings::PlateWings, place)
    velocities = 3moving_count(k)
    return map(enumerate(wings.points)) do (p, i)
        f = k.mesh.free[i]
        f == 0 && return PlateBlock[]
        block(first_input, factor, columns) =
            PlateBlock(first_input, factor, ntuple(n -> place(velocities + 3 * f - 3 + mod1(n, 3), columns + cld(n, 3)), 9))
        own = [block(1, 1.0, 3 * f - 3), block(4, 1.0, velocities + 3 * f - 3)]
        return [own; [block(first_input, factor, 3 * r - 3) for (r, first_input, factor) in plate_references(k, wings, p)]]
    end
end

"""Add the derivatives of the forces of the plates to the stored entries `values`. `nodes` are those with the present
masses."""
add_plate_derivatives!(_values, _jac, ::Nothing, _nodes, _plates, _position, _velocity, _wind) = nothing
function add_plate_derivatives!(values, jac, wings::PlateWings, nodes, plates, position, velocity, wind)
    k = jac.kernel
    for (p, blocks) in enumerate(jac.plate_blocks)
        isempty(blocks) && continue
        plate, (calc_cl, calc_cd), inputs = plate_inputs(k, wings, p, position, velocity, plates)
        rates = ForwardDiff.jacobian(x -> plate_force(plate, calc_cl, calc_cd, k.point_drag, x, wind), inputs)
        inv_mass = node_values(nodes, k.mesh.free[wings.points[p]]).inv_mass
        for (; first_input, factor, places) in blocks, n in 1:9
            values[places[n]] += inv_mass * factor * rates[mod1(n, 3), first_input - 1 + cld(n, 3)]
        end
    end
    return nothing
end
