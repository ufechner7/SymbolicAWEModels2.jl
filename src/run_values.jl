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
    return SVector{3, Float64}(wind_values(sam.integrator.p)), sam.wind_profile
end

"""The wind [m/s] at point `i`."""
function point_wind(sam, i)
    wind, profile = run_wind(sam)
    return wind_at(profile, point_state(sam, i)[3], wind)
end

"""The air drag [N] of point `i` itself, without that of its segments."""
function own_drag(sam, i, (wind, profile))
    cd_area = point_parameter(sam, i, :drag_coeff) * point_parameter(sam, i, :area)
    drag = PointDrag(sam.am.rho0, sam.am.height_gnd, profile, [cd_area])
    return point_drag_force(drag, cd_area, point_state(sam, i), point_state(sam, i; velocity = true), wind)
end

"""The numbers of the two points of segment `k`."""
segment_points(sam, k) = Int.(sam.definition.segments[k].points)

"""The vector from the first to the second point of segment `k` [m], and the difference of their velocities [m/s]."""
function segment_state(sam, k)
    a, b = segment_points(sam, k)
    return point_state(sam, b) - point_state(sam, a),
           point_state(sam, b; velocity = true) - point_state(sam, a; velocity = true)
end

"""The tension of segment `k` [N], negative for a compressive force."""
function segment_tension(sam, k)
    delta, speed = segment_state(sam, k)
    len = norm(delta)
    return spring_tension(segment_constants(sam, k), len, dot(speed, delta) / len)
end

"""The forces on all points [N], also on the fixed ones: the air drag, with half of that of each segment, and the
net force of it, the segments and the weight. The damping of the points is not a force here, as in
SymbolicAWEModels.jl."""
function point_loads(sam)
    wind, profile = run_wind(sam)
    points, segments = eachindex(sam.definition.points), eachindex(sam.definition.segments)
    drags = [own_drag(sam, i, (wind, profile)) for i in points]
    pulls = zeros(SVector{3, Float64}, length(points))
    law = SegmentLaw(sam.am.rho0, sam.am.height_gnd, profile, Float64[], Float64[], Float64[])
    for k in segments
        a, b = segment_points(sam, k)
        constants = segment_constants(sam, k)
        positions = point_state(sam, a), point_state(sam, b)
        velocities = point_state(sam, a; velocity = true), point_state(sam, b; velocity = true)
        delta = positions[2] - positions[1]
        len = norm(delta)
        unit = delta / len
        half_drag = drag_force(law, constants, positions..., velocities..., wind, len, unit) / 2
        pull = spring_tension(constants, len, dot(velocities[2] - velocities[1], unit)) * unit
        drags[a] += half_drag
        drags[b] += half_drag
        pulls[a] += pull
        pulls[b] -= pull
    end
    gravity = sam.integrator === nothing ? sam.set.g_earth : gravity_value(sam.integrator.p)
    weights = [SVector(0.0, 0.0, -gravity * mass) for mass in total_masses(sam)]
    return (; drag = drags, force = drags .+ pulls .+ weights)
end

"""The mass of half of segment `k` [kg], which each of its points carries."""
function segment_half_mass(sam, k)
    area = π * (segment_parameter(sam, k, :diameter) / 2)^2
    return segment_parameter(sam, k, :density) * area * segment_parameter(sam, k, :rest_length) / 2
end

"""The mass of each point [kg]: its own, and half of that of each of its segments."""
function total_masses(sam)
    masses = Float64[point_parameter(sam, i, :extra_mass) for i in eachindex(sam.definition.points)]
    for k in eachindex(sam.definition.segments), i in segment_points(sam, k)
        masses[i] += segment_half_mass(sam, k)
    end
    return masses
end

"""The mass of point `i` [kg], see [`total_masses`](@ref)."""
point_mass(sam, i) =
    point_parameter(sam, i, :extra_mass) +
    sum(k -> segment_half_mass(sam, k), Iterators.filter(k -> i in segment_points(sam, k),
                                                         eachindex(sam.definition.segments)); init = 0.0)

"""The `quantity` of point `i`, as set since `init!`, or as in the definition."""
point_parameter(sam, i, quantity) = get(sam.parameters, (:points, i, quantity)) do
    value = getproperty(sam.definition.points[i], quantity)
    quantity === :world_frame_damping ? per_axis(value) : something(value, 0.0)
end

"""The `quantity` of segment `k`, one of [`SEGMENT_PARAMETERS`](@ref), as set since `init!`, or as in the
definition."""
segment_parameter(sam, k, quantity) = get(sam.parameters, (:segments, k, quantity)) do
    segment = sam.definition.segments[k]
    quantity === :rest_length && return something(segment.rest_length, 0.0)
    quantity === :compression_frac && return something(segment.compression_frac, 0.1)
    quantity === :compression_damping_frac && return something(segment.compression_damping_frac, 1.0)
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
    (; name, unit_damping, damping_per_stiffness) = segment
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
    cd_tether = sam.integrator === nothing ? (sam.set === nothing ? NaN : sam.set.cd_tether) : sam.cd_tether
    return (segment_parameter(sam, k, :unit_stiffness) / rest, segment_parameter(sam, k, :unit_damping) / rest, rest,
            segment_parameter(sam, k, :compression_frac), segment_parameter(sam, k, :compression_damping_frac),
            cd_tether * segment_parameter(sam, k, :diameter))
end

"""The quantities of a point and of a segment that can be set during a run, besides the state."""
const POINT_PARAMETERS = (:extra_mass, :area, :drag_coeff, :world_frame_damping)
const SEGMENT_PARAMETERS = (:unit_stiffness, :unit_damping, :rest_length, :diameter, :density, :compression_frac,
                            :compression_damping_frac)

"""What the `value` of the `quantity` of a segment must be, or `nothing` if it is right."""
function segment_problem(quantity, value)
    isfinite(value) || return "a finite number, not $value"
    quantity === :rest_length && return value > 0 ? nothing : "positive, not $value"
    return value >= 0 ? nothing : "zero or positive, not $value"
end

"""The quantities of each collection that [`run_value`](@ref) knows, as functions of the model and the index."""
const QUANTITIES = (
    points = (;
        pos_w = (sam, i) -> point_state(sam, i),
        vel_w = (sam, i) -> point_state(sam, i; velocity = true),
        drag_force = (sam, i) -> point_loads(sam).drag[i],
        force = (sam, i) -> point_loads(sam).force[i],
        wind_vec = point_wind,
        total_mass = point_mass,
        body_frame_damping = (sam, i) -> per_axis(sam.definition.points[i].body_frame_damping),
        NamedTuple(q => ((sam, i) -> point_parameter(sam, i, q)) for q in POINT_PARAMETERS)...,
    ),
    segments = (;
        len = (sam, k) -> norm(first(segment_state(sam, k))),
        force = segment_tension,
        NamedTuple(q => ((sam, k) -> segment_parameter(sam, k, q)) for q in SEGMENT_PARAMETERS)...,
    ),
)

"""The index of the item `id`, a name or an index, of the `collection`, after a check that it exists and has the
`quantity`. `caller` is for the error message."""
function item_index(sam, collection, id, quantity, caller)
    haskey(QUANTITIES, collection) || error("$caller: $collection are not supported yet, only points and segments")
    haskey(QUANTITIES[collection], quantity) || error("$collection have no quantity $quantity in a run")
    items = getproperty(sam.definition, collection)
    i = id isa Integer ? Int(id) : KiteGeometry.row_index(items, id)
    checkbounds(items, i)
    return i
end

"""
    run_value(sam::SymbolicAWEModel, collection, id, quantity)

The value of `quantity` of the item `id`, a name or an index, of `collection`, as in SymbolicAWEModels.jl.
So far, `collection` must be `:points`, with a `quantity` out of
$(join(string.(':', keys(QUANTITIES.points)), ", ")), or `:segments`, with one out of
$(join(string.(':', keys(QUANTITIES.segments)), ", ")). The `force` of a segment is its tension.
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
- `:extra_mass` [kg], `:area` [m²], `:drag_coeff` or `:world_frame_damping` [1/s], one number or one per axis.

For `:segments`, it can be `:unit_stiffness` [N], `:unit_damping` [Ns], `:rest_length` [m], `:diameter` [m],
`:density` [kg/m³], `:compression_frac` or `:compression_damping_frac`. The rest length, the diameter and the
density also change the mass of its points. A change of the diameter does not change the stiffness.

All but the position and the velocity act from the next step on, until the next `init!`, which takes them from
`sam.definition`. Before `init!`, change the definition instead. Any other quantity is an error, because it follows
from the others.
"""
function set_run_value!(sam::SymbolicAWEModel, collection::Symbol, id, quantity::Symbol, value)
    i = item_index(sam, collection, id, quantity, "set_run_value!")
    if collection === :points && point_type(sam.definition.points[i]) == STATIC
        error("points $i: it is fixed; change it in the definition before init!")
    elseif quantity in (:pos_w, :vel_w)
        set_point_state!(sam, i, quantity === :vel_w, value)
    elseif quantity in (collection === :points ? POINT_PARAMETERS : SEGMENT_PARAMETERS)
        set_parameter!(sam, collection, i, quantity, value)
    elseif quantity === :body_frame_damping
        error("points $i: body_frame_damping has no effect without a wing")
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

"""Set a parameter of the item `i` of `collection` in the integrator."""
function set_parameter!(sam, collection, i, quantity, value)
    integrator = sam.integrator
    integrator === nothing && error("$collection $i: $quantity is a parameter of a run's integrator, which init! " *
                                    "builds; set it on the definition before init!")
    number = quantity === :world_frame_damping ? per_axis(value) : Float64(value)
    all(isfinite, number) || error("$collection $i: $quantity must be finite, not $value")
    problem = collection === :segments ? segment_problem(quantity, number) :
              quantity === :extra_mass && number < 0 ? "zero or positive, not $value" : nothing
    problem === nothing || error("$collection $i: $quantity must be $problem")
    key = (collection, i, quantity)
    previous = get(sam.parameters, key, nothing)
    sam.parameters[key] = number
    points = filter(p -> sam.free[p] > 0, collection === :points ? (i,) : segment_points(sam, i))
    if !all(p -> point_mass(sam, p) > 0, points)
        previous === nothing ? delete!(sam.parameters, key) : (sam.parameters[key] = previous)
        error("$collection $i: with $quantity = $value, a free point would have no mass, which must be positive")
    end
    foreach(p -> write_point!(sam, p), points)
    collection === :segments && write_segment!(sam, i)
    # as in `next_step!`: the multistep methods must not restart
    derivative_discontinuity!(integrator, integrator.alg isa Rodas5P)
    return nothing
end

"""Write the values of the free point `i` into the parameters of the integrator, see [`NODE_ROWS`](@ref)."""
function write_point!(sam, i)
    nodes, _ = kernel_parameters(sam.integrator.p, maximum(sam.free))
    column = view(nodes, :, sam.free[i])
    column[1] = point_mass(sam, i)
    column[2:4] .= point_parameter(sam, i, :world_frame_damping)
    column[5] = point_parameter(sam, i, :drag_coeff) * point_parameter(sam, i, :area)
    return nothing
end

"""Write the values of segment `k` into the parameters of the integrator, see [`SEGMENT_ROWS`](@ref)."""
function write_segment!(sam, k)
    _, segments = kernel_parameters(sam.integrator.p, maximum(sam.free))
    segments[:, k] .= segment_constants(sam, k)
    return nothing
end
