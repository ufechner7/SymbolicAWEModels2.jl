# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))
using LinearAlgebra: norm
using SymbolicAWEModels2: current_kernel, point_kernel, wind_values

"""A bridle of two pulleys, one above the other, with free points at all ends but one, and ropes of different materials,
so that the masses of the points change when the ropes move."""
function bridle(; solver = "FBDF", law = 0, v_wind = 10.0, tol = 1e-8, efficiency = 0.95)
    set = Settings()
    set.solver, set.abs_tol, set.rel_tol, set.g_earth = solver, tol, tol, 9.81
    set.v_wind, set.upwind_dir, set.profile_law, set.cd_tether = v_wind, -90.0, law, 0.958
    set.rho_0, set.temp_ref, set.height_gnd, set.rho_tether = 1.225, 15.0, 0.0, 724.0
    set.h_ref, set.alpha, set.z0, set.rel_damping = 6.0, 0.08163, 0.0002, 0.01
    fixed(name, pos_ENU) = Point(; name, pos_ENU, fixed = true)
    free(name, pos_ENU, extra_mass) = Point(; name, pos_ENU, extra_mass, model = PointModel(; world_frame_damping = 0.2,
                                                                                            area = 0.01, drag_coeff = 1.0))
    points = [fixed(:left, [-2.0, 0, 20]), fixed(:right, [2.0, 0, 20]), free(:lower_right, [1.8, 0.5, 14], 0.3),
              free(:upper, [0.4, 0, 16], 0.05), free(:lower, [0.6, 0.1, 13], 0.05), free(:weight, [0.6, 0, 10], 1.0)]
    rope(name, ends, diameter) = KiteGeometry.line_segment(name, ends, set; diameter, unit_stiffness = 5000.0,
        density = 724.0, model = SegmentSpring(; unit_damping = 50.0, compression_frac = 0.1))
    segments = [rope(:a, (:upper, :left), 0.02), rope(:b, (:right, :upper), 0.01), rope(:c, (:lower, :upper), 0.01),
                rope(:d, (:lower, :lower_right), 0.015), rope(:e, (:lower_right, :right), 0.01),
                rope(:f, (:lower, :weight), 0.01)]
    pulleys = [Pulley(; name = :top, segments = (:a, :b), model = PulleyModel(; type = "DYNAMIC", efficiency)),
               Pulley(; name = :bottom, segments = (:c, :d),
                      model = PulleyModel(; type = "DYNAMIC", efficiency, damping = 0.5))]
    return SymbolicAWEModel(set, system_definition("bridle", set; points, segments, pulleys))
end

steps!(sam, n; dt = 0.02) = foreach(_ -> next_step!(sam; dt), 1:n)

"""Test the Jacobian and the right-hand side with the present parameters of the integrator."""
function test_derivatives(sam)
    integrator = sam.integrator
    p, n = integrator.p, length(integrator.u) ÷ 2
    kernel, wind = current_kernel(point_kernel(sam), p), wind_values(p)
    rhs(u) = [u[n+1:end]; vec(kernel(reshape(u[1:n], 3, :), reshape(u[n+1:end], 3, :), wind, sam.set.g_earth))]
    u = integrator.u .+ 0.2 .* sin.(1:2n)
    J, du = similar(integrator.f.jac_prototype), similar(u)
    integrator.f.jac(J, u, p, 0.0)
    @test J ≈ ForwardDiff.jacobian(rhs, u) rtol = 1e-12
    integrator.f(du, u, p, 0.0)
    @test du ≈ rhs(u)
    return nothing
end

@testset "the Jacobian with pulleys, profile law $law" for law in (0, 3)
    sam = bridle(; law)
    init!(sam; prn = false)
    test_derivatives(sam)
    changes = ((:pulleys, :top, :efficiency, 0.7), (:pulleys, :top, :damping, 3.0),
               (:pulleys, :bottom, :friction_epsilon, 0.02), (:pulleys, :bottom, :brake, true),
               (:segments, :a, :density, 2000.0), (:segments, :d, :diameter, 0.02),
               (:segments, :c, :unit_stiffness, 9000.0), (:points, :upper, :extra_mass, 0.7))
    for (collection, id, quantity, value) in changes
        set_run_value!(sam, collection, id, quantity, value)
        @test run_value(sam, collection, id, quantity) == value
        test_derivatives(sam)
    end
end

@testset "a bridle with $solver" for solver in
        ("fbdf", "fbdf_schur", "rodas5p", "rodas5p_schur", "dnordsieckbdf", "dnordsieckbdf_schur")
    sam, reference = bridle(; solver), bridle(; solver = "rodas5p", tol = 1e-10)
    for model in (sam, reference)
        init!(model; prn = false)
        steps!(model, 50)
    end
    for id in (:upper, :lower, :weight, :lower_right)
        @test run_value(sam, :points, id, :pos_w) ≈ run_value(reference, :points, id, :pos_w) atol = 2e-4
    end
    for id in (:top, :bottom)
        @test run_value(sam, :pulleys, id, :len) ≈ run_value(reference, :pulleys, id, :len) atol = 2e-4
    end
    # the numbers of the pulleys in the state that are not used
    nodes = reshape(sam.integrator.u, 3, :)
    @test all(iszero, nodes[2:3, [5, 6, 11, 12]])
end

@testset "the rope and its mass are conserved" begin
    sam = bridle()
    value(collection, id, quantity) = run_value(sam, collection, id, quantity)
    total() = sum(id -> value(:points, id, :total_mass), (:left, :right, :lower_right, :upper, :lower, :weight))
    init!(sam; prn = false)
    mass, upper, start = total(), value(:points, :upper, :total_mass), value(:pulleys, :top, :len)
    steps!(sam, 20)
    @test abs(value(:pulleys, :top, :len) - start) > 0.01  # it moves
    @test value(:segments, :a, :rest_length) == value(:pulleys, :top, :len)
    @test value(:segments, :a, :rest_length) + value(:segments, :b, :rest_length) ≈ value(:pulleys, :top, :sum_len)
    @test !isapprox(value(:points, :upper, :total_mass), upper; rtol = 1e-4)
    # rope of 20 mm replaces rope of 10 mm, and at the other pulley rope of 10 mm that of 15 mm
    per_meter(diameter) = 724.0 * π * diameter^2 / 4
    moved(id, first, second) = (value(:pulleys, id, :len) - run_value(bridle(), :pulleys, id, :len)) *
                               (per_meter(first) - per_meter(second))
    @test total() ≈ mass + moved(:top, 0.02, 0.01) + moved(:bottom, 0.01, 0.015)
end

@testset "the loads and the SysState with pulleys" begin
    allocated(state, sam) = @allocated update_sys_state!(state, sam)
    sam = bridle(; law = 3)
    init!(sam; prn = false)
    steps!(sam, 10)
    value(id, quantity) = run_value(sam, :points, id, quantity)
    rates = similar(sam.integrator.u)
    sam.integrator.f(rates, sam.integrator.u, sam.integrator.p, 0.0)
    for (f, id) in enumerate((:lower_right, :upper, :lower, :weight))
        acceleration = value(id, :force) / value(id, :total_mass) - 0.2 * value(id, :vel_w)
        @test acceleration ≈ rates[(16:18) .+ 3 * f]
    end
    state = SysState(sam; precision = Float64)
    @test state.pulley_len == [run_value(sam, :pulleys, p, :len) for p in 1:2]
    @test state.pulley_vel == [run_value(sam, :pulleys, p, :vel) for p in 1:2]
    @test state.spring_force ≈ [run_value(sam, :segments, k, :force) for k in 1:6]
    next_step!(sam; dt = 0.02)
    bytes = allocated(state, sam)
    bytes = allocated(state, sam)  # the first call can compile
    Base.JLOptions().code_coverage == 0 && @test bytes == 0

    logger = Logger(sam, 2)
    foreach(_ -> log!(logger, SysState(sam)), 1:2)
    mktempdir() do path
        save_log(logger, "pulleys"; path)
        @test load_log("pulleys"; path).syslog.pulley_len[end] ≈ [run_value(sam, :pulleys, p, :len) for p in 1:2]
    end
end

@testset "an Atwood machine" begin
    # two weights on a rope over a fixed pulley fall with (m1 - m2) / (m1 + m2) * g
    set = Settings()
    set.solver, set.abs_tol, set.rel_tol, set.g_earth, set.v_wind = "FBDF", 1e-9, 1e-9, 9.81, 0.0
    set.cd_tether, set.rho_0, set.temp_ref, set.profile_law, set.rho_tether = 0.0, 1.225, 15.0, 0, 724.0
    points = [Point(; name = :sheave, pos_ENU = [0.0, 0, 20], fixed = true),
              Point(; name = :heavy, pos_ENU = [0.0, 0, 15], extra_mass = 3.0),
              Point(; name = :light, pos_ENU = [0.0, 0, 15], extra_mass = 1.0)]
    rope(name, ends) = KiteGeometry.line_segment(name, ends, set; diameter = 1e-3, unit_stiffness = 1e5,
                                                 density = 724.0, model = SegmentSpring(; unit_damping = 100.0))
    pulleys = [Pulley(; name = :pulley, segments = (:first, :second),
                      model = PulleyModel(; type = "DYNAMIC", efficiency = 1.0))]
    sam = SymbolicAWEModel(set, system_definition("atwood", set; points, pulleys,
                                                  segments = [rope(:first, (:sheave, :heavy)), rope(:second, (:sheave, :light))]))
    init!(sam; prn = false)
    steps!(sam, 25)
    fallen = 9.81 * (3 - 1) / (3 + 1) / 2 * 0.5^2
    @test run_value(sam, :points, :heavy, :pos_w)[3] ≈ 15 - fallen rtol = 1e-3
    @test run_value(sam, :points, :light, :pos_w)[3] ≈ 15 + fallen rtol = 1e-3
    @test run_value(sam, :pulleys, :pulley, :vel) ≈ 9.81 / 2 * 0.5 rtol = 1e-2
    @test run_value(sam, :segments, :first, :force) ≈ 2 * 3 * 1 / 4 * 9.81 rtol = 2e-2

    @testset "set the state and the brake" begin
        vel = run_value(sam, :pulleys, :pulley, :vel)
        set_run_value!(sam, :pulleys, :pulley, :brake, true)
        @test run_value(sam, :pulleys, :pulley, :brake) === true
        len = run_value(sam, :pulleys, :pulley, :len)
        steps!(sam, 5)
        @test run_value(sam, :pulleys, :pulley, :len) ≈ len atol = 1e-7  # the tolerance of the solver is 1e-9
        # the rope is at rest, but keeps the speed with which it moves on
        @test sam.integrator.u[last(SymbolicAWEModels2.rope_places(sam, 1))] == 0
        set_run_value!(sam, :pulleys, :pulley, :brake, true)  # again: changes nothing
        @test run_value(sam, :pulleys, :pulley, :vel) == vel
        @test SysState(sam).pulley_vel[1] ≈ vel
        set_run_value!(sam, :pulleys, :pulley, :len, len + 0.01)
        @test run_value(sam, :segments, :first, :rest_length) == len + 0.01
        set_run_value!(sam, :pulleys, :pulley, :brake, false)
        @test run_value(sam, :pulleys, :pulley, :vel) == vel
        @test sam.integrator.u[last(SymbolicAWEModels2.rope_places(sam, 1))] == vel
        steps!(sam, 5)
        @test run_value(sam, :pulleys, :pulley, :len) > len + 0.01
        set_run_value!(sam, :pulleys, :pulley, :brake, true)
        set_run_value!(sam, :pulleys, :pulley, :vel, 0.5)  # for the release
        steps!(sam, 1)
        set_run_value!(sam, :pulleys, :pulley, :brake, false)
        @test run_value(sam, :pulleys, :pulley, :vel) == 0.5
        set_run_value!(sam, :pulleys, :pulley, :brake, true)
        init!(sam; prn = false)
        @test run_value(sam, :pulleys, :pulley, :len) ≈ 5
        @test run_value(sam, :pulleys, :pulley, :vel) == 0
        @test !run_value(sam, :pulleys, :pulley, :brake)
    end
end

@testset "what is not possible with a pulley is an error" begin
    sam = bridle()
    set!(quantity, value) = set_run_value!(sam, :pulleys, :top, quantity, value)
    @test_throws "after init!" set!(:len, 1.0)
    @test_throws "before init!" set!(:efficiency, 1.0)
    init!(sam; prn = false)
    @test_throws "between 0 and 1" set!(:efficiency, 1.1)
    @test_throws "zero or positive" set!(:damping, -1.0)
    @test_throws "true or false" set!(:brake, 0.5)
    @test_throws "must be positive" set!(:friction_epsilon, 0.0)
    @test_throws "between 0 and the length" set!(:len, 100.0)
    @test_throws "follows from the rest" set!(:sum_len, 1.0)
    @test_throws "no quantity" set!(:colour, 1.0)
    @test_throws "follows from its pulley" set_run_value!(sam, :segments, :a, :rest_length, 1.0)
    @test_throws "no mass" set_run_value!(sam, :segments, :a, :density, 0.0)
    @test run_value(sam, :segments, :a, :density) == 724.0

    (; pulleys) = sam.definition
    pulleys[:top].type = "STATIC"
    @test_throws "only the type DYNAMIC" init!(sam; prn = false)
    pulleys[:top].type = nothing
    @test_throws "needs a type" init!(sam; prn = false)
    pulleys[:top].type = "DYNAMIC"
    pulleys[:top].segments = (1, 3)
    @test_throws "only be once in a pulley" init!(sam; prn = false)
    pulleys[:top].segments = (1, 2)
    @test init!(sam; prn = false) === sam.integrator
end
nothing
