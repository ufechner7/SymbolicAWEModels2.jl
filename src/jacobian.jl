# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The sparse Jacobian of the model: the 6 × 12 Jacobian of the forces of each spring comes from
# ForwardDiff, and is added into a sparse pattern that is planned once.

"""The Jacobian as a function `jac(J, u, p, t)`, where `J` has the pattern `jac.pattern`. The
places are indices into the stored entries of the pattern."""
struct SpringJacobian{K <: SpringKernel}
    kernel::K
    pattern::SparseMatrixCSC{Float64, Int}
    kinematic::Vector{Int}        # the places of d(position rate)/d(velocity) = I
    diagonal::Vector{Int}         # the places of the diagonal of the velocity block
    damping_rate::Vector{Float64} # the world-frame damping over the mass, of each velocity row
    places::Matrix{Int}           # the place of each entry of each spring's Jacobian (0: none)
    factors::Matrix{Float64}      # and one over the mass of its row
end

function SpringJacobian(kernel::SpringKernel)
    m = kernel.mesh
    nfree = free_count(m)
    positions, velocities = 1:3nfree, 3nfree+1:6nfree
    # state index of component c of node i's position (offset 0) or velocity (3nfree); 0: fixed
    state(i, c, offset) = m.free[i] == 0 ? 0 : offset + 3m.free[i] - 3 + c
    row(ends, r) = state(ends[cld(r, 3)], mod1(r, 3), 3nfree)
    column(ends, j) = state(ends[isodd(cld(j, 3)) ? 1 : 2], mod1(j, 3), j > 6 ? 3nfree : 0)
    entries = [(row(ends, r), column(ends, j)) for r in 1:6, j in 1:12, ends in m.springs]
    used = [e for e in entries if all(>(0), e)]
    # with the whole diagonal, so that the solvers' W = M/(γh) - J has the same pattern
    pattern = sparse([1:6nfree; positions; first.(used)],
                     [1:6nfree; velocities; last.(used)], 0.0)
    place(row, col) = pattern.colptr[col] - 1 +
                      searchsortedfirst(view(rowvals(pattern), nzrange(pattern, col)), row)
    inv_mass(row) = kernel.inv_mass[cld(row - 3nfree, 3)]  # of the node of a velocity row
    places = [all(>(0), e) ? place(e...) : 0 for e in entries]
    factors = [all(>(0), e) ? inv_mass(e[1]) : 0.0 for e in entries]
    damping_rate = repeat(kernel.damping .* kernel.inv_mass; inner = 3)
    return SpringJacobian(kernel, pattern, place.(positions, velocities),
                          place.(velocities, velocities), damping_rate,
                          reshape(places, 72, :), reshape(factors, 72, :))
end

function (jac::SpringJacobian)(J, u, p, _t)
    k = jac.kernel
    m = k.mesh
    nfree = length(u) ÷ 6
    position = reshape(view(u, 1:3nfree), 3, nfree)
    velocity = reshape(view(u, 3nfree+1:6nfree), 3, nfree)
    wind = SVector{3}(wind_values(p))
    values = nonzeros(J)
    fill!(values, 0.0)
    values[jac.kinematic] .= 1.0
    values[jac.diagonal] .= .-jac.damping_rate
    @inbounds for (s, ends) in enumerate(m.springs)
        block = ForwardDiff.jacobian(x -> spring_forces(k, s, x, wind),
                                     spring_inputs(position, velocity, m, ends))
        for e in 1:72
            place = jac.places[e, s]
            place > 0 && (values[place] += jac.factors[e, s] * block[e])
        end
    end
    return nothing
end
