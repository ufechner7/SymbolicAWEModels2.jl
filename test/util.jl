# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Helpers for the tests that are copied from SymbolicAWEModels.jl.

using ForwardDiff, SymbolicAWEModels2, Test

"""
    test_init!(sam)

`init!`, and a test that the Jacobian is that of ForwardDiff on the whole right-hand side. The function of
this name in SymbolicAWEModels.jl tests instead that the right-hand side does not allocate, which it does
here, and that the state survives a round trip through a log, which test_run_values.jl does here.
"""
function test_init!(sam)
    integrator = init!(sam; prn = false)
    kernel, p = SymbolicAWEModels2.point_kernel(sam), integrator.p
    wind, n = SymbolicAWEModels2.wind_values(p), length(integrator.u) ÷ 2
    rhs(u) = [u[n+1:end]; vec(kernel(reshape(u[1:n], 3, :), reshape(u[n+1:end], 3, :), wind))]
    u = integrator.u .+ 0.3 .* sin.(1:2n)  # moving, so that drag and damping count
    J = similar(integrator.f.jac_prototype)
    integrator.f.jac(J, u, p, 0.0)
    @test J ≈ ForwardDiff.jacobian(rhs, u) rtol = 1e-12
    return integrator
end

"""Test the Jacobian and the right-hand side with the present parameters of the integrator."""
function test_derivatives(sam)
    integrator = sam.integrator
    p, n = integrator.p, length(integrator.u) ÷ 2
    kernel = SymbolicAWEModels2.current_kernel(SymbolicAWEModels2.point_kernel(sam), p)
    wind = SymbolicAWEModels2.wind_values(p)
    rhs(u) = [u[n+1:end]; vec(kernel(reshape(u[1:n], 3, :), reshape(u[n+1:end], 3, :), wind, sam.set.g_earth))]
    u = integrator.u .+ 0.2 .* sin.(1:2n)
    J, du = similar(integrator.f.jac_prototype), similar(u)
    integrator.f.jac(J, u, p, 0.0)
    @test J ≈ ForwardDiff.jacobian(rhs, u) rtol = 1e-12
    integrator.f(du, u, p, 0.0)
    @test du ≈ rhs(u)
    return nothing
end
