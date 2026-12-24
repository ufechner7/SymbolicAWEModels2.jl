# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Reading and writing the values of a run, as in SymbolicAWEModels.jl.

"""The place of point `i` among the free points."""
free_index(sam, i) = count(point -> point_type(point) != STATIC, view(sam.definition.points, 1:i))

"""The places of the position or, with `velocity`, of the velocity of point `i` in the state."""
function state_range(sam, i; velocity = false)
    offset = 3free_index(sam, i) - 3 + (velocity ? length(sam.integrator.u) ÷ 2 : 0)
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

"""The air drag [N] of point `i`."""
function point_drag(sam, i)
    wind, profile = run_wind(sam)
    cd_area = point_parameter(sam, i, :drag_coeff) * point_parameter(sam, i, :area)
    drag = PointDrag(sam.am.rho0, sam.am.height_gnd, profile, [cd_area])
    return point_drag_force(drag, 1, point_state(sam, i), point_state(sam, i; velocity = true), wind)
end

"""The air drag and the weight [N] of point `i`. The damping is not a force here, as in SymbolicAWEModels.jl."""
function point_force(sam, i)
    drag = point_drag(sam, i)  # first, because it checks the settings
    gravity = sam.integrator === nothing ? sam.set.g_earth : gravity_value(sam.integrator.p)
    return drag - SVector(0.0, 0.0, gravity * point_parameter(sam, i, :extra_mass))
end

"""The `quantity` of point `i`, as set since `init!`, or as in the definition."""
point_parameter(sam, i, quantity) = get(sam.parameters, (i, quantity)) do
    value = getproperty(sam.definition.points[i], quantity)
    quantity === :world_frame_damping ? per_axis(value) : something(value, 0.0)
end

"""The quantities of a point that [`run_value`](@ref) knows, as functions of the model and the index."""
const POINT_QUANTITIES = (
    pos_w = (sam, i) -> point_state(sam, i),
    vel_w = (sam, i) -> point_state(sam, i; velocity = true),
    drag_force = point_drag,
    force = point_force,
    wind_vec = point_wind,
    extra_mass = (sam, i) -> point_parameter(sam, i, :extra_mass),
    total_mass = (sam, i) -> point_parameter(sam, i, :extra_mass),  # there are no segments
    area = (sam, i) -> point_parameter(sam, i, :area),
    drag_coeff = (sam, i) -> point_parameter(sam, i, :drag_coeff),
    world_frame_damping = (sam, i) -> point_parameter(sam, i, :world_frame_damping),
    body_frame_damping = (sam, i) -> per_axis(sam.definition.points[i].body_frame_damping),
)

"""The index of the point `id`, a name or an index, after a check of the names of the `collection` and the
`quantity`. `caller` is for the error message."""
function point_index(sam, collection, id, quantity, caller)
    collection === :points || error("$caller: $collection are not supported yet, only points")
    haskey(POINT_QUANTITIES, quantity) || error("points have no quantity $quantity in a run")
    i = id isa Integer ? Int(id) : KiteGeometry.row_index(sam.definition.points, id)
    checkbounds(sam.definition.points, i)
    return i
end

"""
    run_value(sam::SymbolicAWEModel, collection, id, quantity)

The value of `quantity` of the item `id`, a name or an index, of `collection`, as in SymbolicAWEModels.jl.
So far, `collection` must be `:points`, and `quantity` one of $(join(string.(':', keys(POINT_QUANTITIES)), ", ")).
Before [`init!`](@ref), the values are those at the start.
"""
run_value(sam::SymbolicAWEModel, collection::Symbol, id, quantity::Symbol) =
    POINT_QUANTITIES[quantity](sam, point_index(sam, collection, id, quantity, "run_value"))

"""
    set_run_value!(sam::SymbolicAWEModel, collection, id, quantity, value)

Set `quantity` of the item `id`, a name or an index, of `collection` to `value`, and return it. So far,
`collection` must be `:points`, and the point must be free. The `quantity` can be:

- `:pos_w` or `:vel_w`, the position [m] or velocity [m/s]. During a run, the point jumps at once, and the solver
  restarts with the next step; SymbolicAWEModels.jl uses the new value only at the next `init!`. It is also the
  start of this point for all later calls of [`init!`](@ref).
- `:extra_mass` [kg], `:area` [m²], `:drag_coeff` or `:world_frame_damping` [1/s], one number or one per axis.
  They act from the next step on, until the next `init!`, which takes them from `sam.definition`. Before `init!`,
  change the definition instead.

Any other quantity is an error, because it follows from the others.
"""
function set_run_value!(sam::SymbolicAWEModel, collection::Symbol, id, quantity::Symbol, value)
    i = point_index(sam, collection, id, quantity, "set_run_value!")
    point_type(sam.definition.points[i]) == STATIC &&
        error("points $i: it is fixed; change it in the definition before init!")
    if quantity in (:pos_w, :vel_w)
        set_point_state!(sam, i, quantity === :vel_w, value)
    elseif quantity in (:extra_mass, :area, :drag_coeff, :world_frame_damping)
        set_point_parameter!(sam, i, quantity, value)
    elseif quantity === :body_frame_damping
        error("points $i: body_frame_damping has no effect without a wing")
    else
        error("points $i: $quantity follows from the rest of the run; set that instead")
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

"""Set a parameter of the free point `i` in the integrator."""
function set_point_parameter!(sam, i, quantity, value)
    integrator = sam.integrator
    integrator === nothing && error("points $i: $quantity is a parameter of a run's integrator, which init! " *
                                    "builds; set it on the definition before init!")
    number = quantity === :world_frame_damping ? per_axis(value) : Float64(value)
    all(isfinite, number) || error("points $i: $quantity must be finite, not $value")
    quantity === :extra_mass && number <= 0 &&
        error("points $i: a free point needs a positive extra_mass, not $value")
    sam.parameters[(i, quantity)] = number
    column = view(node_parameters(integrator.p), :, free_index(sam, i))  # see NODE_ROWS
    column[1] = point_parameter(sam, i, :extra_mass)
    column[2:4] .= point_parameter(sam, i, :world_frame_damping)
    column[5] = point_parameter(sam, i, :drag_coeff) * point_parameter(sam, i, :area)
    # as in `next_step!`: the multistep methods must not restart
    derivative_discontinuity!(integrator, integrator.alg isa Rodas5P)
    return nothing
end
