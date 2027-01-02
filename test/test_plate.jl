# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The forces of flat plates: the tables of the coefficients, the force on each plate, its derivatives, and all solvers.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))
@isdefined(plate_kite) || include(joinpath(@__DIR__, "plate_kite.jl"))

"""The model of the kite after `change!(definition)`, with rest lengths that keep each segment tight at the start: at the
rest length, the derivative of the force jumps."""
function tight_kite(change! = identity; still = false)
    set, definition, transforms = plate_kite()
    still && (set.v_wind = 0.0)
    change!(definition)
    for segment in definition.segments
        segment.rest_length *= 0.999
    end
    return SymbolicAWEModel(set, definition; transforms)
end

"""The force on each plate [N] at the present state of `sam`."""
plate_forces(sam) = [run_value(sam, :points, only(station.points), :aero_force) for station in sam.definition.spanwise_stations]

"""The kite of the comparison with SymbolicAWEModels.jl: it moves, turns, and has twisted tips."""
function moving_kite()
    set, definition, transforms =
        plate_kite(; azimuth = 0.2, heading = 0.3, elevation_vel = 0.05, azimuth_vel = -0.1, turn_rate = 0.4)
    definition.spanwise_stations[:left_tip].model.twist += 0.1
    definition.spanwise_stations[:right_tip].model.twist -= 0.05
    return SymbolicAWEModel(set, definition; transforms)
end

@testset "the tables as in SymbolicAWEModels.jl" begin
    set, _, _ = plate_kite()
    calc_cl, calc_cd = create_plate_interpolations(set.alpha_cl, set.cl_list, set.cd_list; set.alpha_cd)
    alphas = [-180.0, -171.3, -100.0, -15.0, -2.5, 3.3, 12.0, 30.0, 75.0, 144.4, 180.0]
    # from SymbolicAWEModels.jl, commit 492d79b4
    @test calc_cl.(alphas) ≈ [0.0, 0.24748252738455148, 0.1198634329439906, 0.10249147785284816, 0.16650547789856163,
                              0.2884116863497961, 0.6704565548049956, 1.1132204183085588, 0.32028598506455547,
                              -0.663528194122983, 0.0] atol = 1e-13
    @test calc_cd.(alphas) ≈ [0.5, 0.5008953854780434, 0.9436314292253866, 0.1566111841137233, 0.10159761512216756,
                              0.10278088757908804, 0.13636985253245265, 0.31936136322233166, 0.9495322302072579,
                              0.4819001977772691, 0.5] atol = 1e-13
    @test calc_cl.(set.alpha_cl) ≈ set.cl_list atol = 1e-14
    linear, _ = create_plate_interpolations([0, 10, 20], [0, 1, 0], [1, 1, 1]; spline = :linear)
    @test linear.([2.5, 10, 15]) ≈ [0.25, 1, 0.5]
    @test isnan(linear(NaN))
    @test_throws DomainError linear(20.1)
    @test_throws DomainError linear(-0.1)
    @test_throws "increasing" create_plate_interpolations([0, 10, 10], [0, 1, 0], [1, 1, 1])
    @test_throws "as many angles" create_plate_interpolations([0, 10], [0, 1, 0], [1, 1, 1])
    @test_throws "unknown spline" create_plate_interpolations([0, 10], [0, 1], [1, 1]; spline = :quadratic)
end

@testset "the forces as in SymbolicAWEModels.jl" begin
    sam = moving_kite()
    init!(sam; prn = false)
    # from SymbolicAWEModels.jl, commit 492d79b4, with its KernelBackend: the state, and the `aero_force` of the points
    @test run_value(sam, :points, :top, :pos_w) ≈ [50.64476027609479, 10.266201154038423, 148.38985905526602] rtol = 1e-12
    @test run_value(sam, :points, :top, :vel_w) ≈ [-6.244976952216095, -6.538501727206077, 2.5837408101415704] rtol = 1e-12
    expected = [[526.3098588713863, 57.75674134181355, 1985.5844884450323],     # top
                [3.3881341224809987, 143.57140881007194, -11.089195814602954],  # right
                [330.5464020115422, -649.8515208479056, -67.8546156773595]]     # left
    # The original has an approximation of exp in the density of the air, 1.5e-7 too small here. Correct only this.
    approximate_exp(x) = (1 + x / 1024)^1024
    for (name, force, reference) in zip((:top, :right, :left), plate_forces(sam), expected)
        x = -(run_value(sam, :points, name, :pos_w)[3] + sam.set.height_gnd) / 8550
        @test force ≈ reference * exp(x) / approximate_exp(x) rtol = 1e-10
    end
end

@testset "the Jacobian" begin
    @testset "KPS4" begin
        sam = tight_kite()
        test_init!(sam)
        # its reference points are connected by segments already
        plain = SymbolicAWEModel(sam.set, sam.definition; aero = Dict(:plate_wing => AeroNone()))
        pattern(sam) = ComposableAWEModels.SpringJacobian(ComposableAWEModels.point_kernel(sam)).pattern
        @test pattern(sam).colptr == pattern(plain).colptr
    end
    @testset "a fixed reference point, and a fixed point with a plate" begin
        test_init!(tight_kite(definition -> definition.points[:right].fixed = true))
    end
    @testset "two wings, and weighted reference points without a plate" begin
        sam = tight_kite() do definition
            index(name) = KiteGeometry.row_index(definition.points, name)
            model = WingModel(; aero_mode = "plate", dynamics_type = "PARTICLE_DYNAMICS", origin_idx = index(:kcu),
                              z_ref_points = [Any[Any[index(:kcu), 0.3], Any[index(:main_tether_point_5), 0.7]], index(:nose)],
                              y_ref_points = [index(:left), [index(:right), index(:nose)]])
            push!(definition.bodies, Body(; name = :second, pos_ENU = zeros(3), model = BodyModel()))
            push!(definition.wings, Wing(; name = :second, pos_ENU = zeros(3), body = 2, model))
            definition.spanwise_stations[:main].wing = 2
        end
        test_init!(sam)
    end
end

@testset "the heading and the course as in KiteUtils.jl" begin
    angles(sam) = [run_value(sam, :wings, 1, quantity) for quantity in (:heading, :course, :elevation, :azimuth)]
    function init_kite(; start...)
        set, definition, transforms = plate_kite(; start...)
        return SymbolicAWEModel(set, definition; transforms)
    end
    # 0 to the zenith, and positive to the right seen from the ground station, which is a lower azimuth; 0 at rest
    for (elevation_vel, azimuth_vel, expected) in ((0.05, 0.0, 0.0), (0.0, -0.1, π / 2), (0.0, 0.1, -π / 2), (0.0, 0.0, 0.0))
        sam = init_kite(; azimuth = 0.2, elevation_vel, azimuth_vel)
        init!(sam; prn = false)
        @test angles(sam)[2] ≈ expected atol = 1e-6
    end
    for sam in (moving_kite(), init_kite(; azimuth = -0.4, heading = -1.2, elevation_vel = -0.05))
        init!(sam; prn = false)
        heading, course, elevation, azimuth = angles(sam)
        Q_b_to_w, vel_w = run_value(sam, :wings, 1, :Q_b_to_w), run_value(sam, :wings, 1, :vel_w)
        @test KiteUtils.calc_heading(Q_b_to_w, elevation, azimuth; respos = false) ≈ heading
        @test cos(KiteUtils.calc_course(vel_w, elevation, azimuth; respos = false) - course) ≈ 1
        @test SysState(sam; precision = Float64).course ≈ course
    end
end

@testset "the values of the wing as in SymbolicAWEModels.jl" begin
    sam = moving_kite()
    init!(sam; prn = false)
    wing(quantity) = run_value(sam, :wings, 1, quantity)
    # from SymbolicAWEModels.jl, commit 492d79b4, with its KernelBackend
    for (quantity, expected) in (
            :pos_w => [48.346681355281355, 9.80035749425528, 141.65645553562211],
            :vel_w => [-5.96160213087024, -6.24180779673118, 2.466499850539345],
            :Q_b_to_w => [0.9553438080695295, 0.008334963413052131, 0.16656032924029449, 0.2439393233807903],
            :va_b => [18.977119786382048, -3.315100139569085, 4.042756070221987],
            :ω_b => [0.016641820415136323, -0.0574854983971006, 0.3055623629773611],
            :wind_vec => [12.543020396523715, 0.0, 0.0], :aoa => 0.33442840133204826, :heading => 0.3000000000000057,
            :course => -2.5598002186303455 + π,  # see docs/src/differences.md
            :elevation => 1.2356931104119844, :azimuth => 0.1999999999999945,
            :turn_rate => [0.01664182043550722, -0.05748549839710033, 0.3055623629762517],
            :elevation_vel => 0.05, :azimuth_vel => -0.1)
        @test wing(quantity) ≈ expected rtol = 1e-10
    end
    # with the approximate density of the air there, see above
    for (quantity, expected) in (
            :aero_force_b => [-99.18965185633394, -608.3452307289494, 2048.5482170124196],
            :aero_moment_b => [2980.891630571845, -847.9073291984934, -242.64723395345757],
            :acc_w => [55.411492783994895, 5.978313329599067, 197.1133927373038])
        @test wing(quantity) ≈ expected rtol = 3e-7
    end
    for (name, force) in (:top => [-190.4748112886341, -181.2728936283008, 720.7120432887949],
                          :left => [-941.4083616679594, 1145.8477944416968, 52.9510003584315])
        @test run_value(sam, :points, name, :force) ≈ force rtol = 1e-6
        R = wing(:R_b_to_w)
        @test R * run_value(sam, :points, name, :aero_force_b) ≈ run_value(sam, :points, name, :aero_force)
    end
    @test run_value(sam, :points, :top, :drag_force)[1] ≈ 0.3756777076300706 rtol = 1e-6
    @test iszero(run_value(sam, :points, :kcu, :aero_force_b))
    @test run_value(sam, :bodies, 1, :ω_b) == wing(:ω_b)

    state = SysState(sam; precision = Float64)
    @test state.side_slip ≈ -0.16922137413068364
    @test state.v_app ≈ 19.68412662439918
    @test state.AoA ≈ wing(:aoa) && state.heading ≈ wing(:heading) && state.elevation ≈ wing(:elevation)
    @test state.orient ≈ wing(:Q_b_to_w)
    @test state.vel_kite ≈ wing(:vel_w) && state.turn_rates ≈ wing(:ω_b)
    # after the points, the corners of the plates and the origin of the wing
    @test state.X[end-12:end] ≈ [49.26670422512398, 51.822410460612296, 53.30066944480976, 50.74496320932145,
                                 47.9180920012868, 49.46535851326385, 50.034224557741794, 48.486958045764744,
                                 51.25192095633797, 52.43265285245027, 51.863786807972325, 50.683054911860026,
                                 48.346681355281355]
    @test_throws "positions" update_sys_state!(SysState(length(sam.definition.points)), sam)
end

@testset "the turn rate is that of the frame" begin
    sam = moving_kite()
    init!(sam; prn = false)
    R, ω = run_value(sam, :wings, 1, :R_b_to_w), run_value(sam, :wings, 1, :ω_b)
    dt = 1e-6
    for i in 2:length(sam.definition.points)
        set_run_value!(sam, :points, i, :pos_w, run_value(sam, :points, i, :pos_w) + dt * run_value(sam, :points, i, :vel_w))
    end
    W = R' * (run_value(sam, :wings, 1, :R_b_to_w) - R) / dt
    @test [W[3, 2], W[1, 3], W[2, 1]] ≈ ω rtol = 1e-4
end

@testset "a change of the twist and of the drag acts from the next step on, $solver" for solver in
        ("fbdf", "rodas5p_schur", "dnordsieckbdf_schur")
    allocated(state, sam) = @allocated update_sys_state!(state, sam)
    sam = moving_kite()
    set = sam.set
    set.solver = solver
    @test_throws "must be finite" set_run_value!(sam, :spanwise_stations, 1, :twist, NaN)
    init!(sam; prn = false)
    next_step!(sam; dt = 0.05)
    state = SysState(sam; precision = Float64)
    allocated(state, sam)  # can compile
    moment = run_value(sam, :wings, 1, :aero_moment_b)
    set_run_value!(sam, :spanwise_stations, :left_tip, :twist, 0.3)
    @test run_value(sam, :spanwise_stations, :left_tip, :twist) == 0.3
    @test norm(run_value(sam, :wings, 1, :aero_moment_b) - moment) > 10
    sam.aero[1].drag_corr = 0.9
    next_step!(sam; dt = 0.05)
    # the loads are kept, and are those of a new collection of all parameters
    @test allocated(state, sam) == 0
    @test state.twist_angles[3] == 0.3
    kept = run_value(sam, :wings, 1, :aero_force_b)
    sam.loads = nothing
    @test run_value(sam, :wings, 1, :aero_force_b) == kept
    # the kernel has the same forces: its accelerations are those of the points
    kernel = ComposableAWEModels.current_kernel(ComposableAWEModels.point_kernel(sam), sam.integrator.p)
    @test kernel.wings.values[2, 3] == 0.3 && all(==(0.9), kernel.wings.values[9, :])
    startswith(solver, "dnordsieckbdf") || test_derivatives(sam)  # that solver has a Jacobian with other arguments
    u, half = sam.integrator.u, length(sam.integrator.u) ÷ 2
    accelerations = kernel(reshape(u[1:half], 3, :), reshape(u[half+1:end], 3, :),
                           ComposableAWEModels.wind_values(sam.integrator.p), set.g_earth)
    for i in 3:6
        @test accelerations[:, sam.free[i]] ≈ run_value(sam, :points, i, :force) ./ run_value(sam, :points, i, :total_mass)
    end
    # a later run keeps the twist
    init!(sam; prn = false)
    @test run_value(sam, :spanwise_stations, :left_tip, :twist) == 0.3
    @test ComposableAWEModels.run_parameters(sam)[5][2, 3] == 0.3
    # what a run cannot take over is an error
    sam.aero[1].drag_corr = -1.0
    @test_throws "drag_corr must be" next_step!(sam; dt = 0.05)
    sam.aero[1].drag_corr = 0.9
    sam.aero[1] = AeroPlate(identity, abs)
    @test_throws "call init! again" next_step!(sam; dt = 0.05)
    @test_throws "follows from the rest" set_run_value!(sam, :spanwise_stations, 1, :area, 1.0)
end

@testset "without wind, a kite at rest has no force and finite derivatives" begin
    sam = tight_kite(; still = true)
    integrator = init!(sam; prn = false)
    @test all(iszero, plate_forces(sam))
    J = similar(integrator.f.jac_prototype)
    integrator.f.jac(J, integrator.u, integrator.p, 0.0)
    @test all(isfinite, J.nzval)
    next_step!(sam; dt = 0.05)
    @test all(isfinite, sam.integrator.u)
end

@testset "all solvers give the same result" begin
    results = map(("fbdf", "fbdf_schur", "rodas5p", "rodas5p_schur", "dnordsieckbdf", "dnordsieckbdf_schur")) do solver
        set, definition, transforms = plate_kite()
        definition.winches[1].model.brake = 1.0
        set.solver, set.abs_tol, set.rel_tol = solver, 1e-7, 1e-7
        sam = SymbolicAWEModel(set, definition; transforms)
        init!(sam; prn = false)
        foreach(_ -> next_step!(sam; dt = 0.05), 1:10)
        [run_value(sam, :points, i, :pos_w) for i in eachindex(definition.points)]
    end
    for result in results[2:end]
        @test maximum(norm, result .- results[1]) < 1e-4
    end
    set, definition, _ = plate_kite()
    @test norm(results[1][4] - definition.points[4].pos_ENU) > 0.1
end
nothing
