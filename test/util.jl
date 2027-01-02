# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Helpers for the tests that are copied from SymbolicAWEModels.jl.

using ForwardDiff, ComposableAWEModels, Test

"""
    test_init!(sam)

`init!`, and a test that the Jacobian is that of ForwardDiff on the whole right-hand side. The function of
this name in SymbolicAWEModels.jl tests instead that the right-hand side does not allocate, which it does
here, and that the state survives a round trip through a log, which test_run_values.jl does here.
"""
function test_init!(sam)
    integrator = init!(sam; prn = false)
    kernel, p = ComposableAWEModels.point_kernel(sam), integrator.p
    wind, n = ComposableAWEModels.wind_values(p), length(integrator.u) ÷ 2
    rhs(u) = [u[n+1:end]; vec(kernel(reshape(u[1:n], 3, :), reshape(u[n+1:end], 3, :), wind))]
    u = integrator.u .+ 0.3 .* sin.(1:2n)  # moving, so that drag and damping count
    J = similar(integrator.f.jac_prototype)
    integrator.f.jac(J, u, p, 0.0)
    @test J ≈ ForwardDiff.jacobian(rhs, u) rtol = 1e-12
    return integrator
end

"""Set the `quantity` of a segment to its present value times `factor`, and test that the loads are kept and have the same
results as after collecting them again."""
function test_kept_loads(sam, segment, quantity, factor)
    ComposableAWEModels.point_loads!(sam)
    kept = sam.loads
    previous = copy(kept.tensions)
    set_run_value!(sam, :segments, segment, quantity, factor * run_value(sam, :segments, segment, quantity))
    @test sam.loads === kept
    results(loads) = map(name -> copy(getproperty(loads, name)), (:tensions, :forces, :drags, :pulls, :live_masses))
    updated = results(ComposableAWEModels.point_loads!(sam))
    @test first(updated) != previous
    sam.loads = nothing
    @test all(isapprox.(updated, results(ComposableAWEModels.point_loads!(sam)); rtol = 1e-12))
    return nothing
end

"""Test the Jacobian and the right-hand side with the present parameters of the integrator."""
function test_derivatives(sam)
    integrator = sam.integrator
    p, n = integrator.p, length(integrator.u) ÷ 2
    kernel = ComposableAWEModels.current_kernel(ComposableAWEModels.point_kernel(sam), p)
    wind = ComposableAWEModels.wind_values(p)
    rhs(u) = [u[n+1:end]; vec(kernel(reshape(u[1:n], 3, :), reshape(u[n+1:end], 3, :), wind, sam.set.g_earth))]
    u = integrator.u .+ 0.2 .* sin.(1:2n)
    J, du = similar(integrator.f.jac_prototype), similar(u)
    integrator.f.jac(J, u, p, 0.0)
    @test J ≈ ForwardDiff.jacobian(rhs, u) rtol = 1e-12
    integrator.f(du, u, p, 0.0)
    @test du ≈ rhs(u)
    return nothing
end
