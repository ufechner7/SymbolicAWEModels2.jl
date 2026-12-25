# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The right-hand side of the model, and its System in ModelingToolkit (MTK).
#
# MTK gets two array equations, D(position) ~ velocity and D(velocity) ~ kernel(position,
# velocity, wind, gravity), with position and velocity 3 × nfree matrices of the free nodes. The wind
# velocity and gravity are parameters, which can be changed between the steps. `kernel` is a callable
# struct that holds the mesh and walks its springs once; MTK does not see inside it.

"""The accelerations of the free nodes as a function of their positions and velocities and of the
wind [m/s], with the mesh, the inverse masses [1/kg] and world-frame damping [Ns/m]
(one number per axis) of the free nodes, gravity [m/s²],
the air drag of the springs and that of the nodes themselves (`nothing`: none). `gravity` is
that at the start: pass another one as the last argument.

With `pulleys`, the positions and velocities have one more column for each pulley after those of the free nodes: the
length of rope in its first segment [m] and its rate [m/s], then two numbers that stay zero. So the state is still
three positions for each node, then three velocities, as the Jacobian and [`SchurLU`](@ref) need it.

Do not change a kernel after `build_problem`: models with equal kernels can share the generated function, and so
one of the kernels."""
struct SpringKernel{Drag, NodeDrag <: Union{Nothing, PointDrag}, Pulleys <: Union{Nothing, RopePulleys}}
    mesh::SpringMesh
    inv_mass::Vector{Float64}
    damping::Vector{SVector{3, Float64}}
    gravity::Float64
    drag::Drag
    point_drag::NodeDrag
    pulleys::Pulleys
end
SpringKernel(mesh, inv_mass, damping, gravity, drag, point_drag) =
    SpringKernel(mesh, inv_mass, damping, gravity, drag, point_drag, nothing)

SpringKernel(model::SpringModel) =
    SpringKernel(model.mesh, 1 ./ model.masses, per_axis.(model.damping), model.gravity, model.drag, nothing)

pulley_count(::Nothing) = 0
pulley_count(pulleys::RopePulleys) = length(pulleys.segments)

"""The number of columns of the positions: the free nodes, then the pulleys."""
moving_count(k::SpringKernel) = length(k.inv_mass) + pulley_count(k.pulleys)

"""If spring `s` is a segment of a pulley, whose forces are calculated by [`pulley_rates`](@ref)."""
is_leg(::Nothing, _s) = false
Base.@propagate_inbounds is_leg(pulleys::RopePulleys, s) = pulleys.is_leg[s]

"""The constants of all springs for `spring_forces`, one vector for each: the stiffness [N/m], damping [Ns/m] and
rest length [m], and with a [`SegmentLaw`](@ref) also its values for each segment."""
constant_columns(k::SpringKernel) = constant_columns(k.mesh, k.drag)
constant_columns(m::SpringMesh, _drag) = (m.stiffness, m.damping, m.rest)
constant_columns(m::SpringMesh, law::SegmentLaw) =
    (m.stiffness, m.damping, m.rest, law.compression, law.compression_damping, law.drag_width)

"""The tension [N] of a spring of the length `len`, which grows with the `speed` [m/s]."""
@inline spring_tension((stiffness, damping, rest)::NTuple{3, Any}, len, speed) =
    stiffness * (len - rest) + damping * speed
@inline function spring_tension((stiffness, damping, rest, compression, compression_damping, _)::NTuple{6, Any},
                                len, speed)
    extension = len - rest
    return stiffness * one_if_positive(extension, compression) * extension +
           damping * one_if_positive(extension, compression_damping) * speed
end

"""The forces [N] of a spring on its two ends, six numbers, from its `constants`, its air `drag`, the
positions and velocities of the ends, twelve numbers: pos_a, pos_b, vel_a, vel_b, and the velocity of
the `wind` [m/s].

The numbers can also be [`Lanes`](@ref), one for several springs, and dual numbers of them. So there
must be no branch on a value here. For dual numbers, Julia does not inline the vector operations of
StaticArrays, which makes the Jacobian twice as slow: use `dot3`, `scaled` and `map3`."""
@inline function spring_forces(constants, drag, inputs, wind)
    pos_a, pos_b, vel_a, vel_b = map(j -> SVector(inputs[j+1], inputs[j+2], inputs[j+3]), (0, 3, 6, 9))
    delta = map3(-, pos_b, pos_a)
    len = sqrt(dot3(delta, delta))
    unit = map3(d -> d / len, delta)
    tension = spring_tension(constants, len, dot3(map3(-, vel_b, vel_a), unit))
    pull = scaled(unit, tension)
    drag === nothing && return SVector(pull[1], pull[2], pull[3], -pull[1], -pull[2], -pull[3])
    half_drag = scaled(drag_force(drag, constants, pos_a, pos_b, vel_a, vel_b, wind, len, unit), 0.5)
    force_a, force_b = map3(+, half_drag, pull), map3(-, half_drag, pull)
    return SVector(force_a[1], force_a[2], force_a[3], force_b[1], force_b[2], force_b[3])
end

"""The air drag [N] of a spring of length `len` and direction `unit`, in a `wind` [m/s] that is the
same at all heights."""
@inline function drag_force(drag::SpringDrag, _constants, pos_a, pos_b, vel_a, vel_b, wind, len, unit)
    height = positive_part((pos_a[3] + pos_b[3]) * 0.5)
    rho = calc_rho(drag, height)
    apparent = map3((w, a, b) -> w - (a + b) * 0.5, wind, vel_a, vel_b)
    along = dot3(apparent, unit)
    normal = map3((a, e) -> a - along * e, apparent, unit)
    speed = sqrt(dot3(apparent, apparent) + 1e-24)  # smooth at zero speed
    return scaled(normal, 0.5 * drag.cd * drag.diameter * rho * speed * len)
end

"""The air drag [N] of a segment, in the `wind` of [`reference_wind`](@ref) with the profile at its middle."""
@inline function drag_force(law::SegmentLaw, constants, pos_a, pos_b, vel_a, vel_b, wind, len, unit)
    middle = (pos_a[3] + pos_b[3]) * 0.5
    rho = calc_rho(law, positive_part(middle))
    apparent = map3((w, a, b) -> w - (a + b) * 0.5, wind_at(law.profile, middle, wind), vel_a, vel_b)
    along = dot3(apparent, unit)
    normal = map3((a, e) -> a - along * e, apparent, unit)
    speed = sqrt(dot3(apparent, apparent) + 1e-24)  # smooth at zero speed
    return scaled(normal, 0.5 * last(constants) * rho * speed * len)
end

"""
    calc_rho(air, height)

The air density [kg/m³] at `height` [m] above the ground, from the density at the ground `air.rho0`
[kg/m³] and the height of the ground `air.height_gnd` [m].
"""
@inline calc_rho(air, height) = air.rho0 * exp((height + air.height_gnd) * (-1 / 8550.0))

"""
    wind_factor(profile::WindProfile, height)

The number to multiply the wind by at `height` [m] above the ground. For the laws 0 to 3, it is the wind
speed divided by that at the height `profile.h_ref`. For the law 6 it is the speed itself [m/s], and the wind
has the length 1, see [`reference_wind`](@ref). Below 1 m, it is that at 1 m, as in SymbolicAWEModels.jl.
"""
@inline function wind_factor(profile::WindProfile, height)
    z = at_least_one(height)
    profile.law == 0 && return one(z)
    profile.law == 6 && return jet_speed(profile.jet, z)
    exponential = exp(profile.alpha * log(z / profile.h_ref))
    profile.law == 1 && return exponential
    logarithmic = log(z / profile.z0) / log(profile.h_ref / profile.z0)
    return profile.law == 2 ? logarithmic : 2logarithmic - exponential
end

"""The wind [m/s] at `height` [m], from the `wind` of [`reference_wind`](@ref)."""
@inline function wind_at(profile::WindProfile, height, wind)
    # without wind, the values of the profile need not be set, and the factor can be NaN
    factor = iszero(wind) ? one(height) : wind_factor(profile, height)
    return scaled(wind, factor)
end

"""The air drag [N] of a free node itself, with the drag coefficient times the area `cd_area` [m²], at `pos` with
the velocity `vel`, in the `wind` of [`reference_wind`](@ref). Below the ground, the air density is that at the
ground."""
@inline function point_drag_force(drag::PointDrag, cd_area, pos, vel, wind)
    rho = calc_rho(drag, positive_part(pos[3]))
    apparent = map3(-, wind_at(drag.profile, pos[3], wind), vel)
    speed = sqrt(dot3(apparent, apparent) + 1e-24)  # smooth at zero speed
    return scaled(apparent, 0.5 * cd_area * rho * speed)
end

"""Add the air drag of the free nodes themselves to the `forces` [N] (3 × nfree)."""
add_point_drag!(_forces, ::Nothing, _nodes, _position, _velocity, _wind) = nothing
function add_point_drag!(forces, drag::PointDrag, nodes, position, velocity, wind)
    @inbounds for f in eachindex(drag.cd_area)
        cd_area = node_values(nodes, f).cd_area
        iszero(cd_area) && continue
        pos, vel = map(x -> SVector(x[1, f], x[2, f], x[3, f]), (position, velocity))
        force = point_drag_force(drag, cd_area, pos, vel, wind)
        for c in 1:3
            forces[c, f] += force[c]
        end
    end
    return nothing
end

# operations on vectors of three numbers that are always inlined
@inline map3(f, a) = SVector(f(a[1]), f(a[2]), f(a[3]))
@inline map3(f, a, b) = SVector(f(a[1], b[1]), f(a[2], b[2]), f(a[3], b[3]))
@inline map3(f, a, b, c) = SVector(f(a[1], b[1], c[1]), f(a[2], b[2], c[2]), f(a[3], b[3], c[3]))
@inline dot3(a, b) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
@inline scaled(a, factor) = SVector(a[1] * factor, a[2] * factor, a[3] * factor)

"""Position (or velocity) of node i: a column of `free_values` (3 × nfree) for a free node,
`fixed` for a fixed one."""
Base.@propagate_inbounds function node_value(free_values, m, i, fixed)
    f = m.free[i]
    f == 0 && return fixed
    return SVector(free_values[1, f], free_values[2, f], free_values[3, f])
end

"""The twelve inputs of `spring_forces` for the spring (a, b)."""
Base.@propagate_inbounds function spring_inputs(position, velocity, m, (a, b))
    zero3 = zero(SVector{3, eltype(velocity)})
    return [node_value(position, m, a, m.start[a]); node_value(position, m, b, m.start[b])
            node_value(velocity, m, a, zero3); node_value(velocity, m, b, zero3)]
end

(k::SpringKernel)(position::AbstractMatrix, velocity::AbstractMatrix, wind::AbstractVector) =
    k(position, velocity, wind, k.gravity)

(k::SpringKernel)(position::AbstractMatrix, velocity::AbstractMatrix, wind::AbstractVector, gravity::Real) =
    k.pulleys === nothing ? accelerations(k, position, velocity, wind, gravity, k, constant_columns(k), nothing) :
    k(position, velocity, wind, gravity, parameter_values(k))

"""The accelerations [m/s²] of the free nodes. The values of the nodes are read from `nodes` with
[`node_values`](@ref), those of the springs from `columns`, see [`constant_columns`](@ref), and those of the pulleys
from `ropes`, see [`PULLEY_ROWS`](@ref). The columns after the nodes are the accelerations of the rope [m/s²]."""
function accelerations(k::SpringKernel, position, velocity, wind, gravity, nodes, columns, ropes)
    m = k.mesh
    wind = SVector{3}(wind)
    # the forces, turned into accelerations at the end
    result = similar(position, promote_type(eltype(position), eltype(velocity)))
    @inbounds for f in eachindex(k.inv_mass)
        damping = node_values(nodes, f).damping
        for c in 1:3
            result[c, f] = -damping[c] * velocity[c, f]
        end
    end
    @inbounds for (s, ends) in enumerate(m.springs)
        is_leg(k.pulleys, s) && continue
        constants = map(column -> @inbounds(column[s]), columns)
        forces = spring_forces(constants, k.drag, spring_inputs(position, velocity, m, ends), wind)
        for (side, i) in enumerate(ends)
            f = m.free[i]
            f == 0 && continue
            for c in 1:3
                result[c, f] += forces[3side - 3 + c]
            end
        end
    end
    add_pulleys!(result, k, k.pulleys, position, velocity, wind, columns, ropes)
    add_point_drag!(result, k.point_drag, nodes, position, velocity, wind)
    @inbounds for f in eachindex(k.inv_mass)
        inv_mass = node_values(nodes, f).inv_mass
        for c in 1:3
            result[c, f] *= inv_mass
        end
        result[3, f] -= gravity
    end
    return result
end

# A kernel with drag of the nodes themselves gets the properties of its free nodes and of its springs, which are
# segments then, as a parameter, so that they can change during a run. For the nets of `SpringModel` they are
# constants, which is faster.

"""The numbers of each free node: its mass [kg], the world-frame damping of each axis over the mass [1/s], and the
drag coefficient times the area [m²]."""
const NODE_ROWS = 5

"""The numbers of each segment: those of [`constant_columns`](@ref)."""
const SEGMENT_ROWS = 6

"""The numbers of each pulley: its efficiency, its damping [Ns/m], if it is braked (0 or 1), the width of the smoothing
of its friction [m/s], and for each of its two segments half of the mass of a meter of it [kg/m]."""
const PULLEY_ROWS = 6

"""The parameter values of `kernel`: the [`NODE_ROWS`](@ref) of each free node, then the [`SEGMENT_ROWS`](@ref) of
each segment, then the [`PULLEY_ROWS`](@ref) of each pulley."""
function parameter_values(kernel::SpringKernel)
    nodes = zeros(NODE_ROWS, length(kernel.inv_mass))
    nodes[1, :] .= 1 ./ kernel.inv_mass
    for (f, damping) in enumerate(kernel.damping)
        nodes[2:4, f] .= damping .* kernel.inv_mass[f]
    end
    nodes[5, :] .= kernel.point_drag.cd_area
    isempty(kernel.mesh.springs) && return vec(nodes)
    start = [vec(nodes); vec(stack(constant_columns(kernel); dims = 1))]
    return kernel.pulleys === nothing ? start : [start; vec(kernel.pulleys.values)]
end

"""The parameter `values` as three matrices, with a column for each free node, for each segment, and for each
pulley."""
function split_parameters(values, nfree, nsegments)
    first_segment = NODE_ROWS * nfree + 1
    first_pulley = first_segment + SEGMENT_ROWS * nsegments
    return reshape(view(values, 1:first_segment-1), NODE_ROWS, nfree),
           reshape(view(values, first_segment:first_pulley-1), SEGMENT_ROWS, nsegments),
           reshape(view(values, first_pulley:length(values)), PULLEY_ROWS, :)
end
split_parameters(values, k::SpringKernel) = split_parameters(values, length(k.inv_mass), length(k.mesh.springs))

"""The values of the free node `f`: one over its mass [1/kg], its world-frame damping [Ns/m] and its drag
coefficient times the area [m²]. `nodes` is a kernel, or the first matrix of [`split_parameters`](@ref)."""
Base.@propagate_inbounds node_values(k::SpringKernel, f) =
    (; inv_mass = k.inv_mass[f], damping = k.damping[f],
     cd_area = k.point_drag === nothing ? 0.0 : k.point_drag.cd_area[f])
Base.@propagate_inbounds node_values(nodes::AbstractMatrix, f) =
    (; inv_mass = 1 / nodes[1, f], damping = SVector(nodes[2, f], nodes[3, f], nodes[4, f]) * nodes[1, f],
     cd_area = nodes[5, f])

"""The nodes, the columns and the ropes for [`accelerations`](@ref) from the parameter `values`. They are views
and not copies, because this is called for each evaluation of the right-hand side."""
function current_values(k::SpringKernel, values)
    nodes, segments, ropes = split_parameters(values, k)
    return nodes, segment_columns(k.mesh, k.drag, segments), ropes
end

"""The [`constant_columns`](@ref) in the matrix `segments` of the parameters."""
segment_columns(mesh, ::Nothing, _segments) = constant_columns(mesh, nothing)  # without segments
segment_columns(_mesh, ::SegmentLaw, segments) = ntuple(r -> view(segments, r, :), Val(SEGMENT_ROWS))

"""The kernel `k` with a copy of other parameter `values`, see [`parameter_values`](@ref). It is slow: the tests use
it to compare."""
function with_parameter_values(k::SpringKernel, values)
    nodes, segments, ropes = split_parameters(values, k)
    damping = [SVector{3, Float64}(nodes[2, f], nodes[3, f], nodes[4, f]) * nodes[1, f] for f in axes(nodes, 2)]
    point_drag = PointDrag(k.point_drag.rho0, k.point_drag.height_gnd, k.point_drag.profile, nodes[5, :])
    mesh, law = with_segment_values(k.mesh, k.drag, segments)
    pulleys = k.pulleys === nothing ? nothing : RopePulleys(k.pulleys.segments, k.pulleys.is_leg, Matrix(ropes))
    return SpringKernel(mesh, 1 ./ nodes[1, :], damping, k.gravity, law, point_drag, pulleys)
end

with_segment_values(mesh, ::Nothing, _segments) = mesh, nothing  # without segments
function with_segment_values(mesh, law::SegmentLaw, segments)
    stiffness, damping, rest, compression, compression_damping, width = ntuple(r -> segments[r, :], SEGMENT_ROWS)
    return SpringMesh(mesh.start, mesh.free, mesh.springs, rest, stiffness, damping),
           SegmentLaw(law.rho0, law.height_gnd, law.profile, compression, compression_damping, width)
end

function (k::SpringKernel)(position::AbstractMatrix, velocity::AbstractMatrix, wind::AbstractVector, gravity::Real,
                           values::AbstractVector)
    nodes, columns, ropes = current_values(k, values)
    return accelerations(k, position, velocity, wind, gravity,
                         live_nodes(k, k.pulleys, nodes, columns, ropes, position), columns, ropes)
end

"""The size of a matrix, symbolic or not; an error if its shape is not known, which the code made
by @register_array_symbolic allows for."""
matrix_size(x) = size(x)::NTuple{2, Int}
matrix_size(::Unknown) = throw(ArgumentError("the size of the matrix must be known"))

@register_array_symbolic (k::SpringKernel)(position::AbstractMatrix, velocity::AbstractMatrix,
                                           wind::AbstractVector, gravity::Real) begin
    size = matrix_size(position)
    eltype = promote_type(eltype(position), eltype(velocity))
    ndims = 2
end

@register_array_symbolic (k::SpringKernel)(position::AbstractMatrix, velocity::AbstractMatrix,
                                           wind::AbstractVector, gravity::Real, values::AbstractVector) begin
    size = matrix_size(position)
    eltype = promote_type(eltype(position), eltype(velocity))
    ndims = 2
end

"""The System of two array equations of `kernel`. Its unknowns must be the positions of the free
nodes and of the pulleys, `columns` with three each, then their velocities: the Jacobian and `final_position` rely on it. Its
parameters are the `wind` and `gravity`, see [`wind_values`](@ref) and [`set_gravity!`](@ref), and for a
kernel with drag of the nodes themselves its [`parameter_values`](@ref)."""
function spring_system(kernel, columns)
    @variables position(t)[1:3, 1:columns] velocity(t)[1:3, 1:columns]
    @parameters wind[1:3] = zeros(3) gravity = kernel.gravity
    count = 4
    parameters, numbers = Any[wind, gravity], Pair[wind => [1.0, 2.0, 3.0], gravity => 4.0]
    if kernel.point_drag === nothing
        acceleration = kernel(position, velocity, wind, gravity)
    else
        start = parameter_values(kernel)
        count += length(start)
        @parameters values[1:length(start)] = start
        push!(parameters, values)
        push!(numbers, values => collect(5.0:count))
        acceleration = kernel(position, velocity, wind, gravity, values)
    end
    eqs = [D(position) ~ velocity, D(velocity) ~ acceleration]
    @named spring_model = System(eqs, t, [position, velocity], parameters)
    sys = complete(spring_model)
    expected = [vec(collect(position)); vec(collect(velocity))]
    all(variable_index(sys, v) == i for (i, v) in enumerate(expected)) ||
        error("the unknowns of MTK are not the positions, then the velocities, in order")
    p = ModelingToolkit.MTKParameters(sys, numbers)
    p.tunable == 1:count || error("the parameters of MTK are not the wind, gravity, then the values of the kernel")
    return sys
end

"""The wind [m/s] in the parameters `p` of the problem, three numbers that can be changed."""
wind_values(p::ModelingToolkit.MTKParameters) = view(p.tunable, 1:3)

"""Gravity [m/s²] in the parameters `p` of a problem or an integrator."""
gravity_value(p::ModelingToolkit.MTKParameters) = p.tunable[4]

"""The parameters of the free nodes, of the segments and of the pulleys in the parameters `p` of a problem or an
integrator, three matrices that can be changed, see [`split_parameters`](@ref). Only for a kernel with drag of the
nodes themselves."""
kernel_parameters(p::ModelingToolkit.MTKParameters, nfree, nsegments) =
    split_parameters(view(p.tunable, 5:length(p.tunable)), nfree, nsegments)

"""The nodes, the columns and the ropes for [`accelerations`](@ref), from the parameters `p` if the `kernel` has them
there."""
current_values(kernel::SpringKernel, p::ModelingToolkit.MTKParameters) =
    kernel.point_drag === nothing ? (kernel, constant_columns(kernel), nothing) :
    current_values(kernel, view(p.tunable, 5:length(p.tunable)))

"""The `kernel` with a copy of the values of the parameters `p`, if it has them there."""
current_kernel(kernel::SpringKernel, p) =
    kernel.point_drag === nothing ? kernel : with_parameter_values(kernel, view(p.tunable, 5:length(p.tunable)))

"""Set gravity [m/s²] in the parameters `p` of a problem or an integrator."""
set_gravity!(p::ModelingToolkit.MTKParameters, gravity) = (p.tunable[4] = gravity; nothing)
