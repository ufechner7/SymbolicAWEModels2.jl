# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The linear solver of schur_klu.jl without KLU: the Schur complement of the positions is factored
# with blocks of 3 × 3 numbers, because each node has three coordinates. The blocks are dense, so
# only one index for nine numbers is needed, and a column of a block fits into a SIMD register.
# The nodes are eliminated in an order that causes few new blocks (minimum degree). This order, the
# new blocks, and which blocks each step changes are planned once. There is pivoting neither between
# nor inside the blocks: 1/(γh) on the diagonal of W keeps the pivots away from zero, and a step with a
# singular block fails and is repeated with a smaller step size.

"""
    SchurLU()

Linear solver for LinearSolve.jl: an LU factorization with blocks of 3 × 3 numbers on the Schur complement of
the positions. Only for a state of the positions of all nodes, then their velocities, three numbers each,
and a matrix whose blocks for two nodes are stored completely or not at all. See also `SchurKLU` of ComposableAWEModels.
"""
struct SchurLU <: LinearSolve.AbstractFactorization end

const Column = SIMD.Vec{4, Float64}  # three numbers, and one that is not used

"""A matrix of 3 × 3 numbers."""
struct Block
    columns::NTuple{3, Column}
end
Base.zero(::Type{Block}) = Block(ntuple(_ -> zero(Column), Val(3)))

# These functions have neither closures nor `map` over the columns: Julia does not inline those
# here, which made the factorization four times as slow.

"""Each number of a block in all places of a register, to multiply many blocks by it."""
@inline spread(B::Block) = (spread(B.columns[1]), spread(B.columns[2]), spread(B.columns[3]))
@inline spread(b::Column) = (Column(b[1]), Column(b[2]), Column(b[3]))

"""a - B * x, with the numbers of x from `spread`"""
@inline subtract_product(a::Column, B::Block, x::NTuple{3, Column}) =
    muladd(-B.columns[3], x[3], muladd(-B.columns[2], x[2], muladd(-B.columns[1], x[1], a)))
@inline subtract_product(a::Column, B::Block, x::Column) = subtract_product(a, B, spread(x))

"""A - B * C, with the numbers of C from `spread`"""
@inline subtract_product(A::Block, B::Block, numbers::NTuple{3, NTuple{3, Column}}) =
    Block((subtract_product(A.columns[1], B, numbers[1]), subtract_product(A.columns[2], B, numbers[2]),
           subtract_product(A.columns[3], B, numbers[3])))

@inline function Base.:*(B::Block, x::Column)
    b1, b2, b3 = B.columns
    return muladd(b3, x[3], muladd(b2, x[2], b1 * x[1]))
end
@inline Base.:*(A::Block, B::Block) = Block((A * B.columns[1], A * B.columns[2], A * B.columns[3]))

"""The inverse of a block, from its cofactors, and if it is finite."""
@inline function inverse(A::Block)
    a, b, c = A.columns
    # the cross products of the columns are the rows of the inverse, times the determinant
    r1, r2, r3 = cross3(b, c), cross3(c, a), cross3(a, b)
    scale = 1 / (a[1] * r1[1] + a[2] * r1[2] + a[3] * r1[3])
    inverted = Block((Column((r1[1], r2[1], r3[1], 0.0)) * scale, Column((r1[2], r2[2], r3[2], 0.0)) * scale,
                      Column((r1[3], r2[3], r3[3], 0.0)) * scale))
    return inverted, isfinite(scale)
end
@inline cross3(a, b) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])

"""Three numbers of `values` from `start`."""
Base.@propagate_inbounds load3(values, start) = Column((values[start], values[start + 1], values[start + 2], 0.0))

mutable struct BlockFactors
    n::Int                        # the number of velocities
    pslots::Vector{Int}           # place in nonzeros(W) of the diagonal of P
    qslots::Vector{Int}           # and of Q
    p_inverse::Vector{Float64}
    q_over_p::Vector{Float64}
    order::Vector{Int}            # the node that is eliminated in each step
    # Step k changes the nodes that are eliminated in the steps later[first[k]:first[k+1]-1]
    first::Vector{Int}
    later::Vector{Int}
    # The blocks: first the diagonal ones, one for each step, then those below the diagonal, one for
    # each entry of `later`, then those to the right of the diagonal, in the same order
    blocks::Vector{Block}
    targets::Vector{Int}          # the block that each product of the factorization changes
    # The blocks of W: their row and column node, their place in `blocks`, and the places in
    # nonzeros(W) where the three columns of their S and R start
    column_nodes::Vector{Int}
    block_places::Vector{Int}
    sstarts::Vector{NTuple{3, Int}}
    rstarts::Vector{NTuple{3, Int}}
    # R by rows, for the right-hand side: its blocks when last factored, times P⁻¹
    row_first::Vector{Int}
    row_nodes::Vector{Int}
    row_places::Vector{Int}       # for each block of W, its place in `r_blocks`
    r_blocks::Vector{Block}
    rhs::Vector{Column}           # by steps
    success::Bool
end

function BlockFactors(W::SparseMatrixCSC)
    n, remainder = divrem(size(W, 1), 2)
    remainder == 0 && n % 3 == 0 ||
        error("SchurLU: the matrix must have three positions and three velocities for each node")
    nodes = n ÷ 3
    pslots, qslots = [place(W, i, i) for i in 1:n], [place(W, i, n + i) for i in 1:n]
    # [P Q] must be diagonal: then it has 2n stored entries
    count(<=(n), rowvals(W)) == 2n || error("SchurLU: W[1:n, :] must be [P Q] with P and Q diagonal")
    pairs = Tuple{Int, Int}[]  # the row and column node of each block
    for node in 1:nodes, k in nzrange(W, n + 3node - 2)
        row = rowvals(W)[k] - n
        row > 0 && row % 3 == 1 && push!(pairs, (cld(row, 3), node))
    end
    starts(offset) = [ntuple(c -> column_start(W, n + 3i - 2, offset + 3j - 3 + c), Val(3)) for (i, j) in pairs]
    sstarts, rstarts = starts(n), starts(0)
    # `column_start` has checked the blocks of `pairs`: there must be no other entries
    9 * 2length(pairs) + 2n == nnz(W) || error(INCOMPLETE_BLOCKS)

    order, neighbors = elimination_order(nodes, pairs)
    step = invperm(order)
    later = [sort!([step[j] for j in list]) for list in neighbors]
    first = cumsum([1; length.(later)])
    count_later = first[end] - 1
    # the place in `blocks` of the block of two steps
    function block_place(i, j)
        i == j && return i
        k = min(i, j)
        entry = first[k] - 1 + searchsortedfirst(later[k], max(i, j))
        return nodes + (i > j ? 0 : count_later) + entry
    end
    targets = [block_place(i, j) for k in 1:nodes for j in later[k] for i in later[k]]
    block_places = [block_place(step[i], step[j]) for (i, j) in pairs]

    by_row = sortperm(pairs)
    sorted = pairs[by_row]
    row_first = [searchsortedfirst(sorted, (i, 0)) for i in 1:nodes+1]
    return BlockFactors(n, pslots, qslots, zeros(n), zeros(n), order, first, reduce(vcat, later; init = Int[]),
                        zeros(Block, nodes + 2count_later), targets, getindex.(pairs, 2), block_places,
                        sstarts, rstarts, row_first, getindex.(sorted, 2), invperm(by_row),
                        zeros(Block, length(pairs)), zeros(Column, nodes), false)
end

"""The place of the entry (row, col) in `nonzeros(W)`, an error if it is not stored."""
function place(W::SparseMatrixCSC, row, col)
    k = first(nzrange(W, col)) - 1 + searchsortedfirst(view(rowvals(W), nzrange(W, col)), row)
    k in nzrange(W, col) && rowvals(W)[k] == row || error("SchurLU: the entry ($row, $col) of W must be stored")
    return k
end

const INCOMPLETE_BLOCKS = "SchurLU: the blocks of 3 × 3 numbers of W must be stored completely"

"""The place in `nonzeros(W)` of the first number of a column of a block, the entry (row, col). An error if
the three numbers are not stored one after the other, as `load3` reads them."""
function column_start(W::SparseMatrixCSC, row, col)
    k = place(W, row, col)
    k + 2 <= last(nzrange(W, col)) && rowvals(W)[k + 1] == row + 1 && rowvals(W)[k + 2] == row + 2 ||
        error(INCOMPLETE_BLOCKS)
    return k
end

"""The order in which to eliminate the nodes, always one with the fewest neighbors, and the neighbors
that each has when it is eliminated. To eliminate a node connects all its neighbors."""
function elimination_order(nodes, pairs)
    neighbors = [Set{Int}() for _ in 1:nodes]
    for (i, j) in pairs
        i == j && continue
        push!(neighbors[i], j)
        push!(neighbors[j], i)
    end
    order, eliminated = Int[], Vector{Int}[]
    left = collect(1:nodes)
    while !isempty(left)
        k = argmin(i -> length(neighbors[left[i]]), eachindex(left))
        node = popat!(left, k)
        list = sort!(collect(neighbors[node]))
        for i in list
            union!(neighbors[i], list)
            delete!(neighbors[i], i)
            delete!(neighbors[i], node)
        end
        push!(order, node)
        push!(eliminated, list)
    end
    return order, eliminated
end

function factor!(F::BlockFactors, W::SparseMatrixCSC)
    values, blocks = nonzeros(W), F.blocks
    @inbounds for i in 1:F.n
        F.p_inverse[i] = 1 / values[F.pslots[i]]
        F.q_over_p[i] = values[F.qslots[i]] * F.p_inverse[i]
    end
    fill!(blocks, zero(Block))
    # the Schur complement S - R P⁻¹ Q
    @inbounds for b in eachindex(F.block_places)
        col = 3 * F.column_nodes[b] - 3
        r = map(start -> load3(values, start), F.rstarts[b])
        s = map(start -> load3(values, start), F.sstarts[b])
        blocks[F.block_places[b]] = Block(ntuple(c -> muladd(r[c], -F.q_over_p[col + c], s[c]), Val(3)))
        F.r_blocks[F.row_places[b]] = Block(ntuple(c -> r[c] * F.p_inverse[col + c], Val(3)))
    end
    nodes, entries = length(F.order), length(F.later)
    success, t = true, 0
    @inbounds for k in 1:nodes
        pivot, finite = inverse(blocks[k])
        success &= finite
        blocks[k] = pivot
        steps = F.first[k]:F.first[k + 1] - 1
        for i in steps
            blocks[nodes + i] = blocks[nodes + i] * pivot
        end
        for j in steps
            right = spread(blocks[nodes + entries + j])
            for i in steps
                target = F.targets[t += 1]
                blocks[target] = subtract_product(blocks[target], blocks[nodes + i], right)
            end
        end
    end
    F.success = success
    return F
end

function solve_factored!(x, F::BlockFactors, b)
    n, rhs, blocks = F.n, F.rhs, F.blocks
    nodes, entries = length(F.order), length(F.later)
    @inbounds for k in 1:nodes  # b₂ - R P⁻¹ b₁
        node = F.order[k]
        sum = load3(b, n + 3node - 2)
        for e in F.row_first[node]:F.row_first[node + 1] - 1
            sum = subtract_product(sum, F.r_blocks[e], load3(b, 3 * F.row_nodes[e] - 2))
        end
        rhs[k] = sum
    end
    @inbounds for k in 1:nodes
        own = rhs[k]
        for i in F.first[k]:F.first[k + 1] - 1
            rhs[F.later[i]] = subtract_product(rhs[F.later[i]], blocks[nodes + i], own)
        end
    end
    @inbounds for k in nodes:-1:1
        sum = rhs[k]
        for i in F.first[k]:F.first[k + 1] - 1
            sum = subtract_product(sum, blocks[nodes + entries + i], rhs[F.later[i]])
        end
        found = blocks[k] * sum
        rhs[k] = found
        first = 3 * F.order[k] - 3
        for c in 1:3  # x₁ = P⁻¹ (b₁ - Q x₂)
            i = first + c
            x[i] = b[i] * F.p_inverse[i] - F.q_over_p[i] * found[c]
        end
    end
    @inbounds for k in 1:nodes, c in 1:3  # only now, because x can be b
        x[n + 3 * F.order[k] - 3 + c] = rhs[k][c]
    end
    return x
end

LinearSolve.init_cacheval(::SchurLU, A::SparseMatrixCSC, _b, _u, _Pl, _Pr, _maxiters::Int, _abstol,
                          _reltol, _verbose::Union{Bool, LinearSolve.LinearVerbosity},
                          _assumptions::OperatorAssumptions) = BlockFactors(A)

function SciMLBase.solve!(cache::LinearSolve.LinearCache, alg::SchurLU; _kwargs...)
    if cache.isfresh  # a new matrix: factor it once, then solve with the factors until the next
        factor!(cache.cacheval, cache.A)
        cache.isfresh = false
    end
    cache.cacheval.success ||
        return SciMLBase.build_linear_solution(alg, cache.u, nothing, cache; retcode = SciMLBase.ReturnCode.Singular)
    solve_factored!(cache.u, cache.cacheval, cache.b)
    return SciMLBase.build_linear_solution(alg, cache.u, nothing, cache; retcode = SciMLBase.ReturnCode.Success)
end
