# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

include("saddle_setup.jl")
using ForwardDiff, LinearAlgebra, LinearSolve, SparseArrays

@testset "Jacobian, bench = $bench" for bench in (false, true)
    model = load_model(data; bench)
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
    W = 100.0I - J
    b = cos.(1:2n)
    @test solve(LinearProblem(W, b), SchurKLU()).u ≈ Matrix(W) \ b rtol = 1e-10
end
