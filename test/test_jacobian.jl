# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

include("saddle_setup.jl")
using ForwardDiff, LinearAlgebra, LinearSolve, SparseArrays
using ComposableAWEModels: current_kernel, point_kernel
using LinearSolve: ReturnCode

"""The initialised saddle form with the first `count` segments. `change` can change its points and segments."""
function saddle_part(count; bench, change = (_points, _segments) -> nothing)
    sam, _ = saddle_model(mesh_file(4); bench)
    (; metadata, materials, points, segments) = sam.definition
    segments = segments[1:count]
    change(points, segments)
    sam = SymbolicAWEModel(sam.set, SystemDefinition(; metadata, materials, points, segments))
    init!(sam; prn = false)
    return sam
end

# The Jacobian takes the springs in blocks of `LANES`: test with 32 springs, full blocks of 4 or 8, and with 34.
# With only 6 springs, some free nodes have none
@testset "Jacobian, bench = $bench, $removed springs less" for bench in (false, true), removed in (0, 2, 4, 30)
    sam = saddle_part(36 - removed; bench)
    (; f, p) = sam.integrator
    # a moving, deformed net, so that drag and damping count
    u = sam.integrator.u .+ 0.3 .* sin.(1:length(sam.integrator.u))
    J = similar(f.jac_prototype)
    wind = [8.0, -3.0, 1.0]
    ComposableAWEModels.set_wind!(p, wind)
    f.jac(J, u, p, 0.0)
    kernel, n = current_kernel(point_kernel(sam), p), length(u) ÷ 2
    rhs(u) = [u[n+1:end]; vec(kernel(reshape(u[1:n], 3, :), reshape(u[n+1:end], 3, :), wind))]
    @test J ≈ ForwardDiff.jacobian(rhs, u) rtol = 1e-12
    du = similar(u)
    f(du, u, p, 0.0)
    @test du ≈ rhs(u) rtol = 1e-14
    W = copy(J)  # 100I - J, but that would drop the stored zeros
    nonzeros(W) .*= -1
    foreach(i -> W[i, i] += 100, 1:2n)
    b = cos.(1:2n)
    for solver in (SchurKLU(), SchurLU())
        @test solve(LinearProblem(W, b), solver).u ≈ Matrix(W) \ b rtol = 1e-10
    end
    nonzeros(W)[W.colptr[n+1]:end] .= 0  # no velocities: singular
    @test solve(LinearProblem(W, b), SchurLU()).retcode == ReturnCode.Singular
    @test_throws "SchurLU" solve(LinearProblem(sparse(1.0I, 2n, 2n), b), SchurLU())
end

# Its force is not defined, but acts on no free node
@testset "Jacobian, spring between fixed nodes at the same place, bench = $bench" for bench in (false, true)
    a, b = findall(point -> point.fixed, first(saddle_model(mesh_file(4))).definition.points)[1:2]
    move!(points, _segments) = (points[b].pos_ENU = points[a].pos_ENU)
    function join!(points, segments)
        move!(points, segments)
        values = (field === :name ? :between_fixed : field === :points ? (a, b) : getfield(segments[1], field)
                  for field in fieldnames(typeof(segments[1])))
        push!(segments, typeof(segments[1])(values...))
    end
    expected, J = map((move!, join!)) do change
        (; f, u, p) = saddle_part(36; bench, change).integrator
        du, J = similar(u), similar(f.jac_prototype)
        f(du, u, p, 0.0)
        f.jac(J, u, p, 0.0)
        @test all(isfinite, du)
        @test all(isfinite, nonzeros(J))
        J
    end
    @test J == expected
end

# Two nodes that are not connected. To move an entry into the block of both nodes keeps the number of
# entries, and the first row of each block column
@testset "SchurLU, incomplete blocks" begin
    dense = [4.0 1 2; 1 5 1; 2 1 6]
    blocks = kron(sparse(1.0I, 2, 2), sparse(dense))
    W = [sparse(10.0I, 6, 6) sparse(-1.0I, 6, 6); blocks 2blocks]
    b = collect(1.0:12)
    @test solve(LinearProblem(W, b), SchurLU()).u ≈ Matrix(W) \ b
    for col in (1, 7), row in (8, 9)  # in R and in S, the second and the third row
        rows, cols, values = findnz(W)
        rows[findfirst(==((row, col)), collect(zip(rows, cols)))] = 11
        moved = sparse(rows, cols, values)
        @test nnz(moved) == nnz(W)
        @test_throws "stored completely" solve(LinearProblem(moved, b), SchurLU())
    end
end
nothing
