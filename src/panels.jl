# Copyright (c) 2026 Bart van de Lint, Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The forces of the panels of wings with `ContinuousAero`, and their derivatives. Between two solves of the circulation, the
# induced velocity of each panel is fixed in the frame of the wing. All else follows from the present state. The physics is
# in the functions of VortexStepMethod.jl, which SymbolicAWEModels.jl uses in the same way.
#
# There are two stages. The force and the moment of a panel depend on only 16 inputs, see `panel_load`, in the frame of the
# world. They are sums over its points, plus vectors that turn with the wing, see `panel_inputs`. ForwardDiff differentiates
# the load, the turning, and the wind and the density by the height; the chain rule combines these.

"""The three coefficients at the angle of attack `alpha` [rad]."""
@inline function (table::PolarTable)(alpha)
    knots = table.alpha
    value = clamp(alpha, table.low, table.high)
    i = clamp(searchsortedlast(knots, value), 1, length(knots) - 1)
    @inbounds begin
        left, right = table.coefficients[i], table.coefficients[i + 1]
        part(x) = (x - knots[i]) / (knots[i + 1] - knots[i])
        beyond, inside = part(value), part(clamp(value, first(knots), last(knots)))
    end
    at(c, share) = left[c] + share * (right[c] - left[c])
    return at(1, inside), at(2, beyond), at(3, inside)
end

"""
    panel_load(table, chord_weight, scale, inputs)

The force of a panel, and the force of the pair that has its moment [N], six numbers in the frame of the world. The 16
`inputs` are the corners TE 1, LE 2 and TE 2, each minus LE 1 [m], the apparent wind with the induced velocity [m/s], the
direction of the span of the wing, and the density of the air [kg/m³].
"""
@inline function panel_load(table::PolarTable, chord_weight, scale, inputs)
    vector(j) = SVector(inputs[j], inputs[j + 1], inputs[j + 2])
    zero3, wind, density = zero(SVector{3, eltype(inputs)}), vector(10), inputs[16]
    axes = VortexStepMethod.panel_axes(zero3, vector(1), vector(4), vector(7), chord_weight)
    normal_flow = cross(wind, axes.y_airf)
    # Without wind across the span, the derivatives of the angle would be NaN. The force is zero there, with the pressure.
    iszero(dot3(normal_flow, normal_flow)) && (wind += SMOOTH_FLOOR * cross(axes.y_airf, axes.z_airf))
    inflow = VortexStepMethod.panel_inflow(axes, wind, wind, zero3)
    directions = VortexStepMethod.panel_force_directions(axes, inflow.alpha, vector(13))
    pressure = VortexStepMethod.dynamic_pressure(density, density, normal_flow)
    cl, cd, cm = table(inflow.alpha_eff)
    (; force) = VortexStepMethod.panel_loads(axes, directions, pressure, cl, cd, cm, scale)
    return [force; VortexStepMethod.panel_couple_force(cm, pressure, axes.chord, axes.width, scale) * axes.z_airf]
end

"""The apparent wind [m/s] at a point and the density of the `air` there [kg/m³], four numbers."""
@inline function point_air(air, pos, vel, wind)
    apparent, density = wind_at(air.profile, pos[3], wind) - vel, calc_rho(air, positive_part(pos[3]))
    return SVector(apparent[1], apparent[2], apparent[3], density)
end

"""The numbers of each panel: its induced velocity in the frame of the wing [m/s] (3), and the share of its first edge in
the direction of its chord."""
const PANEL_ROWS = 4

Base.@propagate_inbounds induced_velocity(values, p) = SVector(values[1, p], values[2, p], values[3, p])

"""The rotation matrix of a wing from the `directions` of its z-axis and about of its y-axis, six numbers."""
@inline wing_rotation(directions) =
    hcat(wing_axes(SVector(directions[1], directions[2], directions[3]),
                   SVector(directions[4], directions[5], directions[6]))...)

"""The 16 inputs of [`panel_load`](@ref) for panel `p` of wing `w` with the rotation matrix `R`. `position(i)` is the
position of point `i`, and `air` has the [`point_air`](@ref) of all `points` of the `wings`."""
Base.@propagate_inbounds function panel_inputs(wings, w, p, position, air, R, values)
    corners, mean_air = R * wings.offsets[p], zero(eltype(air))
    for s in wings.ranges[p]
        share = wings.shares[s]
        corners += position(wings.points[share.strut_point]) * share.corners'
        mean_air += share.air * air[share.strut_point]
    end
    wind = SVector(mean_air[1], mean_air[2], mean_air[3]) + R * induced_velocity(values, p)
    return [vec(corners); wind; R * wings.spanwise[w]; SVector(mean_air[4])]
end

"""Call `add!(i, force)` with the force of each panel on each of its points `i`. `directions(w)` are the directions of wing
`w` for [`wing_rotation`](@ref), and the others as for [`panel_inputs`](@ref)."""
@inline function sum_panels!(add!, wings::PanelWings, position, directions, air, values)
    @inbounds for (w, panels) in enumerate(wings.panels)
        R = wing_rotation(directions(w))
        for p in panels
            inputs = panel_inputs(wings, w, p, position, air, R, values)
            load = panel_load(wings.tables[p], values[4, p], wings.scales[w], inputs)
            force, couple = SVector(load[1], load[2], load[3]), SVector(load[4], load[5], load[6])
            for s in wings.ranges[p]
                share = wings.shares[s]
                add!(wings.points[share.strut_point], share.force * force + share.couple * couple)
            end
        end
    end
    return nothing
end

panel_count(::Nothing) = 0
panel_count(wings::PanelWings) = length(wings.tables)

"""Add the forces of the panels to the `result` of [`accelerations`](@ref)."""
add_panels!(_result, _k, ::Nothing, _position, _velocity, _wind, _values) = nothing
function add_panels!(result, k, wings::PanelWings, position, velocity, wind, values)
    m = k.mesh
    node(i) = @inbounds node_value(position, m, i, m.start[i])
    air = Vector{SVector{4, eltype(result)}}(undef, length(wings.points))
    zero3 = zero(SVector{3, eltype(velocity)})
    @inbounds for (s, i) in enumerate(wings.points)
        air[s] = point_air(k.point_drag, node(i), node_value(velocity, m, i, zero3), wind)
    end
    directions(w) = [ref_direction(position, m, wings.z_refs[w]); ref_direction(position, m, wings.y_refs[w])]
    sum_panels!(wings, node, directions, air, values) do i, force
        f = @inbounds m.free[i]
        f == 0 && return nothing
        @inbounds for c in 1:3
            result[c, f] += force[c]
        end
        return nothing
    end
    return nothing
end

"""The entries (row, column) of the Jacobian that the panels need besides those of the segments, see
[`coupling_entries`](@ref): each point of a panel depends on the others, and on the reference points of the wing."""
panel_entries(_k, ::Nothing) = Tuple{Int, Int}[]
function panel_entries(k, wings::PanelWings)
    free(i) = k.mesh.free[i]
    pairs = Set{Tuple{Int, Int}}()
    for range in wings.ranges, a in view(wings.shares, range), b in view(wings.shares, range)
        push!(pairs, (free(wings.points[a.strut_point]), free(wings.points[b.strut_point])))
    end
    for (i, w) in zip(wings.points, wings.owners), refs in (wings.z_refs[w], wings.y_refs[w]), (j, _) in refs
        push!(pairs, (free(i), free(j)))
    end
    return coupling_entries(k, sort!([(a, b) for (a, b) in pairs if a > 0 && b > 0 && a != b]))
end

"""What [`add_panel_derivatives!`](@ref) needs. `places` are those of the first entry of each column of each 3 × 3 block, in
the order in which it adds the blocks. The other fields are its memory, for each of the `points` of the wings: the
[`point_air`](@ref), its derivative by the height, and that of the force by the directions of the wing."""
struct PanelDerivatives
    places::Vector{NTuple{3, Int}}
    air::Vector{SVector{4, Float64}}
    air_rates::Vector{SVector{4, Float64}}
    turn_rates::Vector{SMatrix{3, 6, Float64, 18}}
end

"""The [`PanelDerivatives`](@ref) of `k`. `place(row, column)` is the place of an entry in the matrix, which has complete
blocks, so that the rows of a block follow each other."""
panel_derivatives(_k, ::Nothing, _place) = nothing
function panel_derivatives(k, wings::PanelWings, place)
    velocities, places = 3moving_count(k), NTuple{3, Int}[]
    free(i) = k.mesh.free[i]
    add!(row, column, offset) =
        push!(places, ntuple(c -> place(velocities + 3 * row - 2, offset + 3 * column - 3 + c), 3))
    for range in wings.ranges, b in view(wings.shares, range), a in view(wings.shares, range)
        row, column = free(wings.points[a.strut_point]), free(wings.points[b.strut_point])
        (row == 0 || column == 0) && continue
        add!(row, column, 0)
        add!(row, column, velocities)
    end
    for (i, w) in zip(wings.points, wings.owners), refs in (wings.z_refs[w], wings.y_refs[w]), (j, _) in refs
        free(i) == 0 || free(j) == 0 || add!(free(i), free(j), 0)
    end
    n = length(wings.points)
    return PanelDerivatives(places, zeros(SVector{4, Float64}, n), zeros(SVector{4, Float64}, n),
                            zeros(SMatrix{3, 6, Float64, 18}, n))
end

"""Three columns of the `rates`, from the column `first` on."""
@inline three_columns(rates, first) = rates[:, SVector(first, first + 1, first + 2)]

"""The rates of the force on a point with this `share` of the panel, from the `rates` of the [`panel_load`](@ref)."""
@inline point_rates(share, rates) =
    share.force * rates[SVector(1, 2, 3), :] + share.couple * rates[SVector(4, 5, 6), :]

Base.@propagate_inbounds function add_block!(values, places, block)
    for c in 1:3, r in 1:3
        values[places[c] + r - 1] += block[r, c]
    end
    return nothing
end

"""Add the derivatives of the forces of the panels to the stored entries `stored`. `nodes` are those with the present
masses, and `values` those of the panels."""
add_panel_derivatives!(_stored, _jac, ::Nothing, _nodes, _values, _position, _velocity, _wind) = nothing
function add_panel_derivatives!(stored, jac, wings::PanelWings, nodes, values, position, velocity, wind)
    k = jac.kernel
    (; places, air, air_rates, turn_rates) = jac.panels::PanelDerivatives
    m, n = k.mesh, 0
    node(i) = @inbounds node_value(position, m, i, m.start[i])
    @inbounds for (s, i) in enumerate(wings.points)
        pos, vel = node(i), node_value(velocity, m, i, zero(SVector{3, eltype(velocity)}))
        air[s] = point_air(k.point_drag, pos, vel, wind)
        air_rates[s] = ForwardDiff.derivative(z -> point_air(k.point_drag, SVector(pos[1], pos[2], z), vel, wind), pos[3])
    end
    fill!(turn_rates, zero(eltype(turn_rates)))
    @inbounds for (w, panels) in enumerate(wings.panels)
        directions = [ref_direction(position, m, wings.z_refs[w]); ref_direction(position, m, wings.y_refs[w])]
        R = wing_rotation(directions)
        turning = ForwardDiff.jacobian(x -> vec(wing_rotation(x)), directions)
        # the derivative of R * vector by the directions, 3 × 6
        turned(vector) = vector[1] * turning[SVector(1, 2, 3), :] + vector[2] * turning[SVector(4, 5, 6), :] +
                         vector[3] * turning[SVector(7, 8, 9), :]
        spanwise = turned(wings.spanwise[w])
        for p in panels
            table, chord_weight, scale = wings.tables[p], values[4, p], wings.scales[w]
            inputs = panel_inputs(wings, w, p, node, air, R, values)
            rates = ForwardDiff.jacobian(x -> panel_load(table, chord_weight, scale, x), inputs)
            by_corner = ntuple(c -> three_columns(rates, 3 * c - 2), Val(3))
            by_wind, by_density = three_columns(rates, 10), rates[:, 16]
            offsets = wings.offsets[p]
            by_directions = by_corner[1] * turned(offsets[:, 1]) + by_corner[2] * turned(offsets[:, 2]) +
                            by_corner[3] * turned(offsets[:, 3]) + by_wind * turned(induced_velocity(values, p)) +
                            three_columns(rates, 13) * spanwise
            for b in wings.ranges[p]
                share = wings.shares[b]
                turn_rates[share.strut_point] += point_rates(share, by_directions)
                m.free[wings.points[share.strut_point]] == 0 && continue
                air_rate = air_rates[share.strut_point]
                by_height = share.air * (by_wind * SVector(air_rate[1], air_rate[2], air_rate[3]) + by_density * air_rate[4])
                by_position = share.corners[1] * by_corner[1] + share.corners[2] * by_corner[2] +
                              share.corners[3] * by_corner[3] + by_height * SVector(0.0, 0.0, 1.0)'
                by_velocity = -share.air * by_wind
                for a in wings.ranges[p]
                    own = wings.shares[a]
                    f = m.free[wings.points[own.strut_point]]
                    f == 0 && continue
                    (; inv_mass) = node_values(nodes, f)
                    add_block!(stored, places[n + 1], inv_mass * point_rates(own, by_position))
                    add_block!(stored, places[n + 2], inv_mass * point_rates(own, by_velocity))
                    n += 2
                end
            end
        end
    end
    @inbounds for (s, i) in enumerate(wings.points)
        f, w = m.free[i], wings.owners[s]
        f == 0 && continue
        (; inv_mass) = node_values(nodes, f)
        for (first_column, refs) in ((1, wings.z_refs[w]), (4, wings.y_refs[w]))
            block = inv_mass * three_columns(turn_rates[s], first_column)
            for (j, factor) in refs
                m.free[j] == 0 && continue
                add_block!(stored, places[n += 1], factor * block)
            end
        end
    end
    return nothing
end
