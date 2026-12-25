# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

include("saddle_setup.jl")
using ForwardDiff, LinearAlgebra, LinearSolve, SparseArrays
using LinearSolve: ReturnCode

# The Jacobian takes the springs in blocks of `LANES`: test with 32 springs, full blocks of 4 or 8, and with 34.
# With only 6 springs, some free nodes have none
@testset "Jacobian, bench = $bench, $removed springs less" for bench in (false, true), removed in (0, 2, 4, 30)
    model = load_model(data; bench)
    mesh = model.mesh
    for values in (mesh.springs, mesh.rest, mesh.stiffness, mesh.damping)
        resize!(values, 36 - removed)
    end
    prob = build_problem(model)
    # a moving, deformed net, so that drag and damping count
    u = prob.u0 .+ 0.3 .* sin.(1:length(prob.u0))
    J = similar(prob.f.jac_prototype)
    wind = [8.0, -3.0, 1.0]
    SymbolicAWEModels2.set_wind!(prob.p, wind)
    prob.f.jac(J, u, prob.p, 0.0)
    kernel, n = SymbolicAWEModels2.SpringKernel(model), length(u) ÷ 2
    rhs(u) = [u[n+1:end]; vec(kernel(reshape(u[1:n], 3, :), reshape(u[n+1:end], 3, :), wind))]
    @test J ≈ ForwardDiff.jacobian(rhs, u) rtol = 1e-12
    @test prob.f(u, prob.p, 0.0) ≈ rhs(u) rtol = 1e-14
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
    model = load_model(data; bench)
    mesh = model.mesh
    a, b = findall(==(0), mesh.free)[1:2]
    mesh.start[b] = mesh.start[a]
    prob = build_problem(model)
    J = similar(prob.f.jac_prototype)
    prob.f.jac(J, prob.u0, prob.p, 0.0)
    expected = copy(J)
    push!(mesh.springs, (a, b))
    foreach(values -> push!(values, values[1]), (mesh.rest, mesh.stiffness, mesh.damping))
    prob = build_problem(model)
    prob.f.jac(J, prob.u0, prob.p, 0.0)
    @test all(isfinite, prob.f(prob.u0, prob.p, 0.0))
    @test all(isfinite, nonzeros(J))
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
