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
function plate_forces(sam)
    kernel, u = SymbolicAWEModels2.point_kernel(sam), sam.integrator.u
    n = length(u) ÷ 2
    position, velocity = reshape(u[1:n], 3, :), reshape(u[n+1:end], 3, :)
    return map(eachindex(kernel.wings.points)) do p
        plate, (calc_cl, calc_cd), inputs =
            SymbolicAWEModels2.plate_inputs(kernel, kernel.wings, p, position, velocity, kernel.wings.values)
        SymbolicAWEModels2.plate_force(plate, calc_cl, calc_cd, kernel.point_drag, inputs,
                                       SymbolicAWEModels2.reference_wind(sam.set))
    end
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
    set, definition, transforms =
        plate_kite(; azimuth = 0.2, heading = 0.3, elevation_vel = 0.05, azimuth_vel = -0.1, turn_rate = 0.4)
    definition.spanwise_stations[:left_tip].model.twist += 0.1
    definition.spanwise_stations[:right_tip].model.twist -= 0.05
    sam = SymbolicAWEModel(set, definition; transforms)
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
        x = -(run_value(sam, :points, name, :pos_w)[3] + set.height_gnd) / 8550
        @test force ≈ reference * exp(x) / approximate_exp(x) rtol = 1e-10
    end
end

@testset "the Jacobian" begin
    @testset "KPS4" begin
        sam = tight_kite()
        test_init!(sam)
        # its reference points are connected by segments already
        plain = SymbolicAWEModel(sam.set, sam.definition; aero = Dict(:plate_wing => AeroNone()))
        pattern(sam) = SymbolicAWEModels2.SpringJacobian(SymbolicAWEModels2.point_kernel(sam)).pattern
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
