# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The right-hand side of the model, and its System in ModelingToolkit (MTK).
#
# MTK gets two array equations, D(position) ~ velocity and D(velocity) ~ kernel(position,
# velocity, wind), with position and velocity 3 × nfree matrices of the free nodes, and the wind
# velocity a parameter, which `simulate` can change between the steps. `kernel` is a callable
# struct that holds the mesh and walks its springs once; MTK does not see inside it.

"""The accelerations of the free nodes as a function of their positions and velocities and of the
wind [m/s], with the mesh, the inverse masses [1/kg] and world-frame damping [Ns/m] of the free nodes, gravity [m/s²]
and the air drag of the springs."""
struct SpringKernel{Drag}
    mesh::SpringMesh
    inv_mass::Vector{Float64}
    damping::Vector{Float64}
    gravity::Float64
    drag::Drag
end

SpringKernel(model::SpringModel) =
    SpringKernel(model.mesh, 1 ./ model.masses, model.damping, model.gravity, model.drag)

"""The stiffness [N/m], damping [Ns/m] and rest length [m] of spring `s`, for `spring_forces`."""
Base.@propagate_inbounds spring_constants(m::SpringMesh, s) = (m.stiffness[s], m.damping[s], m.rest[s])

"""The forces [N] of a spring on its two ends, six numbers, from its `constants`, its air `drag`, the
positions and velocities of the ends, twelve numbers: pos_a, pos_b, vel_a, vel_b, and the velocity of
the `wind` [m/s].

The numbers can also be [`Lanes`](@ref), one for several springs, and dual numbers of them. So there
must be no branch on a value here. For dual numbers, Julia does not inline the vector operations of
StaticArrays, which makes the Jacobian twice as slow: use `dot3`, `scaled` and `map3`."""
@inline function spring_forces(constants, drag, inputs, wind)
    stiffness, damping, rest = constants
    pos_a, pos_b, vel_a, vel_b = map(j -> SVector(inputs[j+1], inputs[j+2], inputs[j+3]), (0, 3, 6, 9))
    delta = map3(-, pos_b, pos_a)
    len = sqrt(dot3(delta, delta))
    unit = map3(d -> d / len, delta)
    tension = stiffness * (len - rest) + damping * dot3(map3(-, vel_b, vel_a), unit)
    pull = scaled(unit, tension)
    drag === nothing && return SVector(pull[1], pull[2], pull[3], -pull[1], -pull[2], -pull[3])
    half_drag = scaled(drag_force(drag, pos_a, pos_b, vel_a, vel_b, wind, len, unit), 0.5)
    force_a, force_b = map3(+, half_drag, pull), map3(-, half_drag, pull)
    return SVector(force_a[1], force_a[2], force_a[3], force_b[1], force_b[2], force_b[3])
end

"""The air drag [N] of a spring of length `len` and direction `unit`, in a `wind` [m/s] that is the
same at all heights."""
@inline function drag_force(drag::SpringDrag, pos_a, pos_b, vel_a, vel_b, wind, len, unit)
    height = positive_part((pos_a[3] + pos_b[3]) * 0.5)
    rho = drag.rho0 * exp((height + drag.height_gnd) * (-1 / 8550.0))
    apparent = map3((w, a, b) -> w - (a + b) * 0.5, wind, vel_a, vel_b)
    along = dot3(apparent, unit)
    normal = map3((a, e) -> a - along * e, apparent, unit)
    speed = sqrt(dot3(apparent, apparent) + 1e-24)  # smooth at zero speed
    return scaled(normal, 0.5 * drag.cd * drag.diameter * rho * speed * len)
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

function (k::SpringKernel)(position::AbstractMatrix, velocity::AbstractMatrix, wind::AbstractVector)
    m = k.mesh
    wind = SVector{3}(wind)
    # the forces, turned into accelerations at the end
    result = similar(position, promote_type(eltype(position), eltype(velocity)))
    @inbounds for f in axes(result, 2), c in 1:3
        result[c, f] = -k.damping[f] * velocity[c, f]
    end
    @inbounds for (s, ends) in enumerate(m.springs)
        forces = spring_forces(spring_constants(m, s), k.drag, spring_inputs(position, velocity, m, ends),
                               wind)
        for (side, i) in enumerate(ends)
            f = m.free[i]
            f == 0 && continue
            for c in 1:3
                result[c, f] += forces[3side - 3 + c]
            end
        end
    end
    @inbounds for f in axes(result, 2)
        for c in 1:3
            result[c, f] *= k.inv_mass[f]
        end
        result[3, f] -= k.gravity
    end
    return result
end

"""The size of a matrix, symbolic or not; an error if its shape is not known, which the code made
by @register_array_symbolic allows for."""
matrix_size(x) = size(x)::NTuple{2, Int}
matrix_size(::Unknown) = throw(ArgumentError("the size of the matrix must be known"))

@register_array_symbolic (k::SpringKernel)(position::AbstractMatrix, velocity::AbstractMatrix,
                                           wind::AbstractVector) begin
    size = matrix_size(position)
    eltype = promote_type(eltype(position), eltype(velocity))
    ndims = 2
end

"""The System of two array equations of `kernel`. Its unknowns must be the positions of the free
nodes, three each, then their velocities: the Jacobian and `final_position` rely on it. Its only
parameter is the `wind`, see [`wind_values`](@ref)."""
function spring_system(kernel, nfree)
    @variables position(t)[1:3, 1:nfree] velocity(t)[1:3, 1:nfree]
    @parameters wind[1:3] = zeros(3)
    eqs = [D(position) ~ velocity, D(velocity) ~ kernel(position, velocity, wind)]
    @named spring_model = System(eqs, t, [position, velocity], [wind])
    sys = complete(spring_model)
    expected = [vec(collect(position)); vec(collect(velocity))]
    all(variable_index(sys, v) == i for (i, v) in enumerate(expected)) ||
        error("the unknowns of MTK are not the positions, then the velocities, in order")
    return sys
end

"""The wind [m/s] in the parameters `p` of the problem, three numbers that can be changed."""
wind_values(p::ModelingToolkit.MTKParameters) = p.tunable
