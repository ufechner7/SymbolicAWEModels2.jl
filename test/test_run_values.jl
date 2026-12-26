# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))
using LinearAlgebra: norm

"""A model of the free point `a`, the fixed point `anchor` and the free point `b`."""
function three_points(; solver = "FBDF", g_earth = 9.81, v_wind = 10.0, tol = 1e-9)
    set = Settings()
    set.solver, set.abs_tol, set.rel_tol, set.g_earth = solver, tol, tol, g_earth
    set.v_wind, set.upwind_dir, set.profile_law = v_wind, -90.0, 0
    set.rho_0, set.temp_ref, set.height_gnd = 1.225, 15.0, 0.0
    definition, transforms = mktempdir() do dir
        file = joinpath(dir, "points.yaml")
        write(file, """
            points:
              headers: [name, pos_cad, type, wing_idx, transform_idx, extra_mass, body_frame_damping, world_frame_damping, area, drag_coeff]
              data:
                - [a, [0.0, 0.0, 100.0], DYNAMIC, nothing, nothing, 2.0, 0.0, 0.0, 0.0, 0.0]
                - [anchor, [1.0, 2.0, 50.0], STATIC, nothing, nothing, 1.0, 0.0, 0.0, 0.1, 1.0]
                - [b, [5.0, 0.0, 100.0], DYNAMIC, nothing, nothing, 3.0, 0.0, 0.0, 0.5, 1.0]
            """)
        load_authoring(file; set)
    end
    return SymbolicAWEModel(set, definition; transforms)
end

steps!(sam, n; dt = 0.05) = foreach(_ -> next_step!(sam; dt), 1:n)

@testset "set the state during a run, $solver" for solver in
        ("fbdf", "fbdf_schur", "rodas5p", "rodas5p_schur", "dnordsieckbdf", "dnordsieckbdf_schur")
    sam = three_points(; solver)
    init!(sam; prn = false)
    steps!(sam, 10)
    before = run_value(sam, :points, :b, :pos_w)
    set_run_value!(sam, :points, :a, :pos_w, [1, 2, 200])
    set_run_value!(sam, :points, :a, :vel_w, [3, 0, 40])
    @test run_value(sam, :points, :a, :pos_w) == [1, 2, 200]  # at once
    @test run_value(sam, :points, :a, :vel_w) == [3, 0, 40]
    @test run_value(sam, :points, :b, :pos_w) == before
    steps!(sam, 10)
    @test sam.integrator.t ≈ 1.0
    # without drag, a parabola
    @test run_value(sam, :points, :a, :pos_w) ≈ [2.5, 2, 200 + 40 * 0.5 - 9.81 / 2 * 0.5^2] rtol = 1e-6
    @test run_value(sam, :points, :a, :vel_w) ≈ [3, 0, 40 - 9.81 * 0.5] rtol = 1e-6
    # the other point does not notice the restart
    undisturbed = three_points(; solver)
    init!(undisturbed; prn = false)
    steps!(undisturbed, 20)
    @test run_value(sam, :points, :b, :pos_w) ≈ run_value(undisturbed, :points, :b, :pos_w) rtol = 1e-6
end

@testset "set the start" begin
    sam = three_points()
    set_run_value!(sam, :points, :a, :pos_w, [7, 8, 90])
    set_run_value!(sam, :points, :a, :vel_w, [1, 0, 0])
    @test run_value(sam, :points, :a, :pos_w) == [7, 8, 90]
    init!(sam; prn = false)
    @test run_value(sam, :points, :a, :pos_w) == [7, 8, 90]
    steps!(sam, 2)
    init!(sam; prn = false)  # starts there again
    @test run_value(sam, :points, :a, :pos_w) == [7, 8, 90]
    @test run_value(sam, :points, :a, :vel_w) == [1, 0, 0]
    @test run_value(sam, :points, :b, :pos_w) == [5, 0, 100]
end

@testset "set a parameter during a run, $solver" for solver in ("fbdf", "rodas5p", "dnordsieckbdf")
    sam = three_points(; solver, g_earth = 0.0, v_wind = 0.0)
    set_run_value!(sam, :points, :a, :vel_w, [1, 2, 3])
    init!(sam; prn = false)
    steps!(sam, 4)
    @test run_value(sam, :points, :a, :vel_w) ≈ [1, 2, 3]
    rates = [0.5, 0.0, 2.0]
    set_run_value!(sam, :points, :a, :world_frame_damping, rates)
    @test run_value(sam, :points, :a, :world_frame_damping) == rates
    set_run_value!(sam, :points, :a, :extra_mass, 4.0)  # the damping is per unit mass
    @test run_value(sam, :points, :a, :total_mass) == 4.0
    steps!(sam, 10; dt = 0.1)
    @test run_value(sam, :points, :a, :vel_w) ≈ [1, 2, 3] .* exp.(-rates) rtol = 1e-5
    init!(sam; prn = false)  # back to the definition
    @test run_value(sam, :points, :a, :extra_mass) == 2.0
    @test run_value(sam, :points, :a, :world_frame_damping) == zeros(3)
end

@testset "drag and mass act on the motion and in the Jacobian" begin
    sam = three_points(; g_earth = 0.0)
    integrator = test_init!(sam)
    @test run_value(sam, :points, :a, :drag_force) == zeros(3)
    set_run_value!(sam, :points, :a, :area, 0.5)
    set_run_value!(sam, :points, :a, :drag_coeff, 1.0)
    set_run_value!(sam, :points, :a, :extra_mass, 3.0)
    # now it has the properties of point b, at the same height
    drag = run_value(sam, :points, :b, :drag_force)
    @test drag[1] > 0
    @test run_value(sam, :points, :a, :drag_force) == drag
    f, p, u = integrator.f, integrator.p, integrator.u .+ 0.3 .* sin.(1:12)
    J = similar(f.jac_prototype)
    f.jac(J, u, p, 0.0)
    kernel = SymbolicAWEModels2.current_kernel(SymbolicAWEModels2.point_kernel(sam), p)
    wind = SymbolicAWEModels2.wind_values(p)
    rhs(u) = [u[7:12]; vec(kernel(reshape(u[1:6], 3, :), reshape(u[7:12], 3, :), wind))]
    @test J ≈ ForwardDiff.jacobian(rhs, u) rtol = 1e-12
    du = similar(u)
    f(du, u, p, 0.0)
    @test du ≈ rhs(u)
    steps!(sam, 20)
    @test run_value(sam, :points, :a, :vel_w)[1] > 0.1
    @test run_value(sam, :points, :a, :vel_w) ≈ run_value(sam, :points, :b, :vel_w) rtol = 1e-6
end

@testset "what cannot be set is an error" begin
    sam = three_points()
    set!(id, quantity, value) = set_run_value!(sam, :points, id, quantity, value)
    @test_throws "before init!" set!(:a, :extra_mass, 3.0)
    init!(sam; prn = false)
    @test_throws "follows from the rest" set!(:a, :drag_force, zeros(3))
    @test_throws "follows from the rest" set!(:a, :total_mass, 1.0)
    @test_throws "cannot be changed during a run yet" set!(:a, :body_frame_damping, 1.0)
    @test_throws "fixed" set!(:anchor, :pos_w, zeros(3))
    @test_throws "no quantity" set!(:a, :colour, 1.0)
    @test_throws "3 values" set!(:a, :pos_w, [1.0, 2.0])
    @test_throws "finite" set!(:a, :pos_w, [1.0, 2.0, NaN])
    @test_throws "positive" set!(:a, :extra_mass, 0.0)
    @test_throws "not supported" set_run_value!(sam, :tubes, 1, :vel, 1.0)
    for quantity in (:area, :drag_coeff)
        before = run_value(sam, :points, :b, quantity)
        @test_throws "$quantity must be zero or positive" set!(:b, quantity, -1.0)
        @test run_value(sam, :points, :b, quantity) == before
        set!(:b, quantity, 0.0)
    end
end

@testset "init! checks the definition and the settings again" begin
    sam = three_points()
    init!(sam; prn = false)
    drag, rho0 = run_value(sam, :points, :b, :drag_force), sam.am.rho0
    sam.set.rho_0 *= 2
    init!(sam; prn = false)
    @test sam.am.rho0 ≈ 2rho0
    @test run_value(sam, :points, :b, :drag_force) ≈ 2drag
    next_step!(sam; dt = 0.05)
    denser = run_value(sam, :points, :b, :vel_w)[1]
    sam.set.rho_0 /= 2
    init!(sam; prn = false)
    next_step!(sam; dt = 0.05)
    @test denser ≈ 2run_value(sam, :points, :b, :vel_w)[1] rtol = 0.1  # the solver uses it too

    (; points, extras, tethers, winches) = sam.definition
    extras["my_table"] = [Dict("name" => "x")]
    @test_throws "unknown blocks: my_table" init!(sam; prn = false)
    @test_throws "unknown blocks: my_table" SymbolicAWEModel(sam.set, sam.definition)
    empty!(extras)
    push!(tethers, KiteGeometry.Tether(; name = :line, segments = Int[]))
    @test_throws "at least one segment" init!(sam; prn = false)
    empty!(tethers)
    push!(winches, KiteGeometry.Winch(; name = :winch, tethers = Int[], winch_point = 2))
    @test_throws "at least one tether" init!(sam; prn = false)
    empty!(winches)
    start = points[3]
    points[3] = KiteGeometry.Point(; start.name, start.pos_ENU, start.extra_mass,
                                   model = PointModel(; area = -0.5, drag_coeff = 1.0))
    @test_throws "area must be zero or positive" init!(sam; prn = false)
    points[3] = start
    @test init!(sam; prn = false) === sam.integrator
end

@testset "SysState and Logger" begin
    sam = three_points()
    init!(sam; prn = false)
    logger, state = Logger(sam, 5; precision = Float64), SysState(sam; precision = Float64)
    log!(logger, state)
    for _ in 1:4
        next_step!(sam; dt = 0.05)
        update_sys_state!(state, sam)
        log!(logger, state)
    end
    value(id, quantity) = run_value(sam, :points, id, quantity)
    @test state.v_wind_gnd ≈ sam.set.wind_vec
    for (i, id) in enumerate((:a, :anchor, :b))
        @test [state.X[i], state.Y[i], state.Z[i]] == value(id, :pos_w)
        @test [state.VX[i], state.VY[i], state.VZ[i]] == value(id, :vel_w)
        @test [state.drag_force_x[i], state.drag_force_y[i], state.drag_force_z[i]] == value(id, :drag_force)
        @test [state.force_x[i], state.force_y[i], state.force_z[i]] ==
              value(id, :drag_force) - [0, 0, 9.81 * value(id, :extra_mass)]
        @test [state.wind_x[i], state.wind_y[i], state.wind_z[i]] ≈ [10, 0, 0] atol = 1e-12
    end
    @test SysState(sam, 2.0).Z ≈ 2 .* state.Z
    @test_throws "positions" update_sys_state!(SysState(5), sam)

    # the state survives a round trip through a file
    path = mktempdir()
    save_log(logger, "points"; path)
    log = load_log("points"; path)
    @test log.syslog.time ≈ 0:0.05:0.2
    last_state, u = log.syslog[end], copy(sam.integrator.u)
    resumed = three_points()
    for (i, id) in ((1, :a), (3, :b))
        set_run_value!(resumed, :points, id, :pos_w, [last_state.X[i], last_state.Y[i], last_state.Z[i]])
        set_run_value!(resumed, :points, id, :vel_w, [last_state.VX[i], last_state.VY[i], last_state.VZ[i]])
    end
    init!(resumed; prn = false)
    @test resumed.integrator.u == u
end
nothing
