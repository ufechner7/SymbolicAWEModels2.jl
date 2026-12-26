# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The sparse Jacobian of the model: the 6 × 12 Jacobian of the forces of each spring comes from
# ForwardDiff, for several springs at once (see lanes.jl), and is added into a sparse pattern that is
# planned once.

"""The Jacobian as a function `jac(J, u, p, t)`, where `J` has the pattern `jac.pattern`. The
places are indices into the stored entries of the pattern."""
struct SpringJacobian{K <: SpringKernel}
    kernel::K
    pattern::SparseMatrixCSC{Float64, Int}
    kinematic::Vector{Int}        # the places of d(position rate)/d(velocity) = I
    diagonal::Vector{Int}         # the places of the diagonal of the velocity block
    # The springs without the segments of pulleys and on winches in blocks of LANES, and the place of each entry of the Jacobian of each, with one
    # over the mass of its row: [lane, entry, block]. An entry of a fixed node has the factor 0 and
    # the place 1, to need no branch. So have the springs that fill up the last block. Where the
    # factor is 0, the derivative is not used: it is NaN for a spring of length zero. The factors have the
    # masses of the start, see `scale_to_masses!`.
    blocks::Vector{NTuple{LANES, Int}}
    places::Array{Int, 3}
    factors::Array{Float64, 3}
    point_places::Array{Int, 3}   # of the drag of each free node itself: [force, input, node]
    pulley_places::Array{Int, 3}  # see `pulley_places`
    winch_places::Array{Int, 3}   # see `winch_places`
    # the numbers of the segments on winches in blocks of LANES, and the column of the winch of each
    reel_blocks::Vector{NTuple{LANES, Int}}
    reel_columns::Vector{Int}
    plate_blocks::Vector{Vector{PlateBlock}}  # see `plate_blocks`
    panels::Union{Nothing, PanelDerivatives}  # its memory is for one integrator
    frame_places::Vector{NTuple{3, Int}}      # see `frame_places`
end

function SpringJacobian(kernel::SpringKernel)
    m = kernel.mesh
    nfree = moving_count(kernel)  # with the pulleys and the winches, which are like nodes here
    positions, velocities = 1:3nfree, 3nfree+1:6nfree
    # state index of component c of node i's position (offset 0) or velocity (3nfree); 0: fixed
    state(i, c, offset) = m.free[i] == 0 ? 0 : offset + 3m.free[i] - 3 + c
    row(ends, r) = state(ends[cld(r, 3)], mod1(r, 3), 3nfree)
    column(ends, j) = state(ends[isodd(cld(j, 3)) ? 1 : 2], mod1(j, 3), j > 6 ? 3nfree : 0)
    entries = [(row(ends, r), column(ends, j)) for r in 1:6, j in 1:12, ends in m.springs]
    used = [e for e in entries if all(>(0), e)]
    # The diagonal blocks of all nodes, also of one without springs: SchurLU needs complete blocks
    append!(used, [(3nfree + 3f - r, offset + 3f - c) for f in 1:nfree for offset in (0, 3nfree)
                   for r in 0:2 for c in 0:2])
    append!(used, pulley_entries(kernel, kernel.pulleys))
    append!(used, winch_entries(kernel, kernel.winches))
    append!(used, plate_entries(kernel, kernel.wings))
    append!(used, panel_entries(kernel, kernel.panel_wings))
    append!(used, frame_entries(kernel, kernel.frames))
    # with the whole diagonal, so that the solvers' W = M/(γh) - J has the same pattern
    pattern = sparse([1:6nfree; positions; first.(used)],
                     [1:6nfree; velocities; last.(used)], 0.0)
    place(row, col) = pattern.colptr[col] - 1 +
                      searchsortedfirst(view(rowvals(pattern), nzrange(pattern, col)), row)
    inv_mass(row) = kernel.inv_mass[cld(row - 3nfree, 3)]  # of the node of a velocity row
    springs = filter(s -> !is_leg(kernel, s), eachindex(m.springs))
    blocks = lane_blocks(springs)
    places, factors = ones(Int, LANES, 72, length(blocks)), zeros(LANES, 72, length(blocks))
    for (n, s) in enumerate(springs), (e, entry) in enumerate(view(entries, :, :, s))
        all(>(0), entry) || continue
        block, lane = fldmod1(n, LANES)
        places[lane, e, block] = place(entry...)
        factors[lane, e, block] = inv_mass(entry[1])
    end
    # the inputs are the position of the node, then its velocity
    point_places = [place(3nfree + 3f - 3 + r, (j > 3 ? 3nfree - 3 : 0) + 3f - 3 + j)
                    for r in 1:3, j in 1:6, f in eachindex(kernel.inv_mass)]
    winches = kernel.winches
    reel_columns = winches === nothing ? Int[] :
                   [winch_column(kernel, w) for (w, range) in enumerate(winches.ranges) for _ in range]
    return SpringJacobian(kernel, pattern, place.(positions, velocities),
                          place.(velocities, velocities), blocks, places, factors,
                          point_places, pulley_places(kernel, kernel.pulleys, place),
                          winch_places(kernel, kernel.winches, place),
                          lane_blocks(1:length(reel_columns)), reel_columns, plate_blocks(kernel, kernel.wings, place),
                          panel_derivatives(kernel, kernel.panel_wings, place), frame_places(kernel, kernel.frames, place))
end

"""The `items` in blocks of `LANES`. The last item fills up the last block."""
lane_blocks(items) = [ntuple(l -> items[min(first + l - 1, end)], Val(LANES)) for first in 1:LANES:length(items)]

function (jac::SpringJacobian)(J, u, p, _t)
    k = jac.kernel
    nodes, columns, ropes, drums, plates, panels, dampings = current_values(k, p)
    m = k.mesh
    nfree = length(u) ÷ 6
    position = reshape(view(u, 1:3nfree), 3, nfree)
    velocity = reshape(view(u, 3nfree+1:6nfree), 3, nfree)
    wind = SVector{3}(wind_values(p))
    nodes = present_nodes(k, nodes, columns, ropes, drums, position)
    values = nonzeros(J)
    fill!(values, 0.0)
    values[jac.kinematic] .= 1.0
    @inbounds for (b, springs) in enumerate(jac.blocks)
        constants = map(values -> Lanes(l -> @inbounds values[springs[l]]), columns)
        ends = map(s -> (@inline spring_inputs(position, velocity, m, m.springs[s])), springs)
        inputs = SVector(ntuple(i -> Lanes(l -> @inbounds ends[l][i]), Val(12)))
        rows = force_derivatives(constants, k.drag, inputs, wind)
        for j in 1:12, r in 1:6
            e = r + 6 * (j - 1)
            start = 1 + LANES * (e - 1 + 72 * (b - 1))
            factor = SIMD.vload(SIMD.Vec{LANES, Float64}, jac.factors, start)
            # not only the product, because 0 * NaN is NaN
            rates = SIMD.vifelse(factor == 0.0, zero(factor), rows[r][j].values * factor)
            for l in 1:LANES
                values[jac.places[l, e, b]] += rates[l]
            end
        end
    end
    scale_to_masses!(values, jac, nodes)
    add_node_damping!(values, jac, nodes)
    parameters = (columns, ropes, drums, plates, panels)
    add_pulley_derivatives!(values, jac, k.pulleys, nodes, parameters, position, velocity, wind, gravity_value(p))
    add_winch_derivatives!(values, jac, k.winches, nodes, parameters, position, velocity, wind, gravity_value(p))
    add_plate_derivatives!(values, jac, k.wings, nodes, plates, position, velocity, wind)
    add_panel_derivatives!(values, jac, k.panel_wings, nodes, panels, position, velocity, wind)
    add_point_drag_derivatives!(values, jac, nodes, k.point_drag, position, velocity, wind)
    add_frame_derivatives!(values, jac, k.frames, dampings, position, velocity)
    return nothing
end

"""Add the derivatives of the world-frame damping to the stored entries `values`."""
function add_node_damping!(values, jac, nodes)
    @inbounds for f in eachindex(jac.kernel.inv_mass)
        (; damping, inv_mass) = node_values(nodes, f)
        for c in 1:3
            values[jac.diagonal[3 * (f - 1) + c]] -= damping[c] * inv_mass
        end
    end
    return nothing
end

"""Correct the derivatives of the forces of the springs in `values`, which have the masses of the start, to the
masses of `nodes`."""
function scale_to_masses!(values, jac, nodes)
    isempty(jac.blocks) && return nothing
    start = jac.kernel.inv_mass
    # not ==: the parameters are the masses, so that one over them is rounded
    all(f -> isapprox(node_values(nodes, f).inv_mass, start[f]; rtol = 4eps()), eachindex(start)) && return nothing
    ratios = [node_values(nodes, f).inv_mass / start[f] for f in eachindex(start)]
    first_row = size(jac.pattern, 1) ÷ 2  # the velocities follow the positions
    @inbounds for (i, row) in enumerate(rowvals(jac.pattern))
        row > first_row || continue
        f = cld(row - first_row, 3)
        f <= length(start) || continue  # a pulley or a winch
        values[i] *= ratios[f]
    end
    return nothing
end

"""Add the derivatives of the air drag of the free nodes themselves to the stored entries `values`."""
function add_point_drag_derivatives!(values, jac, nodes, drag::PointDrag, position, velocity, wind)
    @inbounds for f in eachindex(drag.cd_area)
        (; inv_mass, cd_area) = node_values(nodes, f)
        iszero(cd_area) && continue
        inputs = SVector(position[1, f], position[2, f], position[3, f],
                         velocity[1, f], velocity[2, f], velocity[3, f])
        force(x) = point_drag_force(drag, cd_area, SVector(x[1], x[2], x[3]), SVector(x[4], x[5], x[6]), wind)
        rates = ForwardDiff.jacobian(force, inputs)
        for j in 1:6, r in 1:3
            values[jac.point_places[r, j, f]] += inv_mass * rates[r, j]
        end
    end
    return nothing
end

struct SpringTag end  # marks the dual numbers of `force_derivatives`

"""The derivatives of the six forces of `spring_forces` by its twelve `inputs`: for each force a tuple of
twelve numbers. The same as `ForwardDiff.jacobian`, but that is not inlined, and slower."""
@inline function force_derivatives(constants, drag, inputs::SVector{12}, wind)
    return map(force -> ForwardDiff.partials(force).values, Tuple(spring_forces(constants, drag, seeded(inputs), wind)))
end

"""The `inputs` as dual numbers, each with a derivative of one by itself."""
@inline function seeded(inputs::SVector{N, V}) where {N, V}
    seed(i) = ForwardDiff.Partials(ntuple(j -> i == j ? one(V) : zero(V), Val(N)))
    return SVector(ntuple(i -> ForwardDiff.Dual{SpringTag}(inputs[i], seed(i)), Val(N)))
end
