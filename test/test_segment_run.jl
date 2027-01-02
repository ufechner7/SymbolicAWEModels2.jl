# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))
using LinearAlgebra: norm

"""Two fixed points and three free ones with six segments, one of them slack, so that a block of `LANES` springs
is full and another one is not."""
function small_net(; solver = "FBDF", law = 0, g_earth = 9.81, v_wind = 10.0, tol = 1e-8, l0 = 10.0)
    set = Settings()
    set.solver, set.abs_tol, set.rel_tol, set.g_earth = solver, tol, tol, g_earth
    set.v_wind, set.upwind_dir, set.profile_law, set.cd_tether = v_wind, -90.0, law, 0.958
    set.rho_0, set.temp_ref, set.height_gnd, set.rho_tether = 1.225, 15.0, 0.0, 724.0
    set.h_ref, set.alpha, set.z0, set.rel_damping = 6.0, 0.08163, 0.0002, 0.01
    set.heights, set.speeds = [10.0, 20, 40, 80, 120, 160, 200], [5.0, 5.6, 6.3, 7, 7.4, 7.8, 8.1]
    definition, transforms = mktempdir() do dir
        file = joinpath(dir, "net.yaml")
        write(file, """
            points:
              headers: [name, pos_cad, type, wing_idx, transform_idx, extra_mass, body_frame_damping, world_frame_damping, area, drag_coeff]
              data:
                - [left, [0.0, 0.0, 20.0], STATIC, nothing, nothing, 0.0, 0.0, 0.0, 0.0, 0.0]
                - [a, [10.0, 0.0, 20.0], DYNAMIC, nothing, nothing, 0.0, 0.0, 0.2, 0.0, 0.0]
                - [b, [10.0, 10.0, 21.0], DYNAMIC, nothing, nothing, 1.0, 0.0, 0.0, 0.3, 1.0]
                - [right, [20.0, 0.0, 20.0], STATIC, nothing, nothing, 0.0, 0.0, 0.0, 0.0, 0.0]
                - [c, [10.0, 5.0, 12.0], DYNAMIC, nothing, nothing, 0.5, 0.0, 0.0, 0.0, 0.0]
            segments:
              headers: [name, point_i, point_j, l0, diameter_mm, unit_stiffness, unit_damping, compression_frac, compression_damping_frac]
              data:
                - [left_a, left, a, $l0, 4.0, 10000.0, 100.0, 0.1, 1.0]
                - [a_right, a, right, $l0, 4.0, 10000.0, 100.0, 0.1, 1.0]
                - [left_b, left, b, 14.0, 6.0, 20000.0, 200.0, 0.2, 0.5]
                - [b_right, b, right, 14.0, 6.0, 20000.0, 200.0, 0.2, 0.5]
                - [slack, a, b, 13.0, 4.0, 10000.0, 100.0, 0.05, 0.3]
                - [b_c, b, c, 10.0, 4.0, 10000.0, 100.0, 0.1, 1.0]
            """)
        load_authoring(file; set)
    end
    return SymbolicAWEModel(set, definition; transforms)
end

steps!(sam, n; dt = 0.02) = foreach(_ -> next_step!(sam; dt, vsm_interval = 0), 1:n)

@testset "the Jacobian with segments, profile law $law" for law in (0, 1, 2, 3, 6)
    sam = small_net(; law)
    test_init!(sam)
    @test run_value(sam, :segments, :slack, :force) < 0
    steps!(sam, 2)
end

@testset "the wind of a segment is that at its middle" begin
    sam = small_net(; law = 2, g_earth = 0.0)
    factor(z) = log(z / 0.0002) / log(6 / 0.0002)
    drag(z, length, diameter) =
        0.5 * ComposableAWEModels.calc_rho(sam.am, z) * 0.958 * diameter * length * (10 * factor(z))^2
    # the segments of `a` along the x axis have no drag; that to `b` has one of its length normal to the wind
    @test run_value(sam, :points, :a, :drag_force) ≈ [drag(20.5, norm([10, 1]), 0.004) / 2, 0, 0]
    # at `c`, only the segment to `b`
    @test run_value(sam, :points, :c, :drag_force) ≈ [drag(16.5, norm([5, 9]), 0.004) / 2, 0, 0]
end

@testset "the forces are those of the kernel" begin
    sam = small_net()
    init!(sam; prn = false)
    steps!(sam, 3)
    integrator, value = sam.integrator, (id, quantity) -> run_value(sam, :points, id, quantity)
    du = similar(integrator.u)
    integrator.f(du, integrator.u, integrator.p, 0.0)
    for (f, id) in enumerate((:a, :b, :c))
        acceleration = value(id, :force) / value(id, :total_mass) - value(id, :world_frame_damping) .* value(id, :vel_w)
        @test acceleration ≈ du[(7:9) .+ 3 * f]
    end
    state = SysState(sam; precision = Float64)
    @test state.spring_force == [run_value(sam, :segments, k, :force) for k in 1:6]
    @test [state.force_x[1], state.force_y[1], state.force_z[1]] == value(:left, :force)
end

@testset "the SysState follows the run without allocations, $solver" for solver in ("fbdf", "rodas5p", "dnordsieckbdf")
    allocated(state, sam) = @allocated update_sys_state!(state, sam)
    sam = small_net(; solver, law = 3)
    init!(sam; prn = false)
    state = SysState(sam; precision = Float64)
    changes = (() -> nothing, () -> set_run_value!(sam, :segments, :b_c, :unit_stiffness, 5000.0),
               () -> set_run_value!(sam, :points, :b, :drag_coeff, 2.0), () -> sam.set.cd_tether = 2.0)
    for change! in changes
        change!()
        next_step!(sam; dt = 0.02)
        update_sys_state!(state, sam)  # it collects the changed parameters
        next_step!(sam; dt = 0.02)
        bytes = allocated(state, sam)
        bytes = allocated(state, sam)  # the first call can compile
        Base.JLOptions().code_coverage == 0 && @test bytes == 0
        @test state.time ≈ sam.integrator.t
        @test state.spring_force ≈ [run_value(sam, :segments, k, :force) for k in 1:6]
        # without damping of point b, its force is its mass times its acceleration
        mass, rates = run_value(sam, :points, :b, :total_mass), similar(sam.integrator.u)
        sam.integrator.sol.prob isa ComposableAWEModels.SciMLBase.ODEProblem || continue
        sam.integrator.f(rates, sam.integrator.u, sam.integrator.p, 0.0)
        @test [state.force_x[3], state.force_y[3], state.force_z[3]] ≈ mass .* rates[end÷2+4:end÷2+6]
    end
end

@testset "a mass on a segment, $solver" for solver in
        ("fbdf", "fbdf_schur", "rodas5p", "rodas5p_schur", "dnordsieckbdf", "dnordsieckbdf_schur")
    # `c` hangs on `b`; at rest, the forces must be in balance
    sam = small_net(; solver, v_wind = 0.0, tol = 1e-7)
    for (id, damping) in ((:a, 3.0), (:b, 3.0), (:c, 3.0))
        sam.definition.points[id].world_frame_damping = damping
    end
    init!(sam; prn = false)
    steps!(sam, 60; dt = 0.5)
    weight = 9.81 * run_value(sam, :points, :c, :total_mass)
    @test run_value(sam, :segments, :b_c, :force) ≈ weight rtol = 1e-3
    @test norm(run_value(sam, :points, :b, :force)) < 1e-2
    # a longer rest length during the run: the same force, and 1 m more length
    len = run_value(sam, :segments, :b_c, :len)
    set_run_value!(sam, :segments, :b_c, :density, 0.0)  # so that the mass does not depend on the length
    steps!(sam, 30; dt = 0.5)
    force = run_value(sam, :segments, :b_c, :force)
    @test force ≈ 9.81 * 0.5 rtol = 1e-3
    set_run_value!(sam, :segments, :b_c, :rest_length, 11.0)
    steps!(sam, 30; dt = 0.5)
    @test run_value(sam, :segments, :b_c, :force) ≈ force rtol = 1e-3
    @test run_value(sam, :segments, :b_c, :len) ≈ 11 * (1 + force / 10000) rtol = 1e-5
end

@testset "the parameters of a segment during a run" begin
    sam = small_net()
    init!(sam; prn = false)
    set_segment!(quantity, value) = set_run_value!(sam, :segments, :a_right, quantity, value)
    mass = run_value(sam, :points, :a, :total_mass)
    density = run_value(sam, :segments, :a_right, :density)
    for (quantity, value) in (:unit_stiffness => 12000.0, :unit_damping => 50.0, :rest_length => 9.5,
                              :diameter => 0.005, :density => 2density, :compression_frac => 0.3,
                              :compression_damping_frac => 0.4)
        set_segment!(quantity, value)
        @test run_value(sam, :segments, :a_right, quantity) == value
        test_derivatives(sam)
    end
    old_half, new_half = density * π * 0.002^2 * 10 / 2, 2density * π * 0.0025^2 * 9.5 / 2
    @test run_value(sam, :points, :a, :total_mass) ≈ mass - old_half + new_half
    sam.set.cd_tether = 2.0  # acts from the next step on
    drag = run_value(sam, :points, :c, :drag_force)
    next_step!(sam; dt = 1e-6)
    @test run_value(sam, :points, :c, :drag_force) ≈ drag * 2 / 0.958 rtol = 1e-3
    test_derivatives(sam)
    init!(sam; prn = false)  # back to the definition
    @test run_value(sam, :segments, :a_right, :rest_length) == 10
    @test run_value(sam, :points, :a, :total_mass) == mass
end

@testset "the masses of the points after a change of each segment" begin
    sam = small_net()
    init!(sam; prn = false)
    nodes = first(ComposableAWEModels.run_parameters(sam))
    free = findall(>(0), sam.free)
    for k in eachindex(sam.definition.segments), (quantity, factor) in (:rest_length => 1.1, :density => 1.2, :diameter => 1.3)
        previous = ComposableAWEModels.total_masses(sam)
        set_run_value!(sam, :segments, k, quantity, factor * run_value(sam, :segments, k, quantity))
        masses = ComposableAWEModels.total_masses(sam)
        @test Set(findall(masses .!= previous)) == Set(ComposableAWEModels.segment_points(sam, k))
        @test [ComposableAWEModels.point_mass(sam, i) for i in eachindex(masses)] ≈ masses
        @test nodes[1, sam.free[free]] ≈ masses[free]
    end
    # before `init!`, the segments of a point follow the definition
    fresh = small_net()
    mass = run_value(fresh, :points, :b, :total_mass)
    fresh.definition.segments[:b_c].points = (fresh.definition.segments[:b_c].points[2], fresh.definition.segments[:a_right].points[2])
    @test run_value(fresh, :points, :b, :total_mass) < mass
end

@testset "a change of a segment keeps the loads" begin
    sam = small_net()
    init!(sam; prn = false)
    steps!(sam, 5)
    for (segment, quantity) in (:b_c => :rest_length, :left_a => :rest_length, :a_right => :unit_stiffness,
                                :left_b => :unit_damping, :slack => :compression_frac, :slack => :compression_damping_frac)
        test_kept_loads(sam, segment, quantity, 1.02)
        steps!(sam, 1)
    end
end

@testset "what is not possible is an error" begin
    sam = small_net()
    set_segment!(quantity, value) = set_run_value!(sam, :segments, :slack, quantity, value)
    @test_throws "before init!" set_segment!(:rest_length, 3.0)
    init!(sam; prn = false)
    @test_throws "positive" set_segment!(:rest_length, 0.0)
    @test_throws "finite" set_segment!(:unit_stiffness, Inf)
    @test_throws "follows from the rest" set_segment!(:force, 1.0)
    @test_throws "no quantity" set_segment!(:colour, 1.0)
    # `a` has only the mass of its segments
    foreach(k -> set_run_value!(sam, :segments, k, :density, 0.0), (1, 2))
    @test_throws "would have no mass" set_segment!(:density, 0.0)
    @test run_value(sam, :segments, :slack, :density) > 0  # as before
    sam.definition.segments[:slack].damping_per_stiffness = 0.1
    @test_throws "not both" init!(sam; prn = false)
end
nothing
