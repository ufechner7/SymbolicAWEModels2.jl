# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))
using SymbolicAWEModels2: WindProfile, wind_factor

"""The settings and the definition of a point at `height` [m], with drag and without gravity."""
function point_in_wind(height; law, v_wind = 10.0)
    set = Settings()
    set.solver, set.abs_tol, set.rel_tol, set.g_earth = "FBDF", 1e-8, 1e-8, 0.0
    set.rho_0, set.temp_ref, set.height_gnd = 1.225, 15.0, 0.0
    set.v_wind, set.upwind_dir, set.profile_law = v_wind, -90.0, law
    set.h_ref, set.alpha, set.z0 = 6.0, 0.08163, 0.0002
    definition, transforms = mktempdir() do dir
        file = joinpath(dir, "point.yaml")
        write(file, """
            points:
              headers: [name, pos_cad, type, wing_idx, transform_idx, extra_mass, body_frame_damping, world_frame_damping, area, drag_coeff]
              data:
                - [test_point, [0.0, 0.0, $height], DYNAMIC, nothing, nothing, 50.0, 0.0, 0.0, 0.5, 1.0]
            """)
        load_authoring(file; set)
    end
    return set, SymbolicAWEModel(set, definition; transforms)
end

@testset "wind factor" begin
    # calculated by hand from the formulas of AtmosphericModels.jl
    exponential = (100 / 6)^0.08163
    logarithmic = log(100 / 0.0002) / log(6 / 0.0002)
    expected = (1.0, exponential, logarithmic, 2logarithmic - exponential)
    for law in 0:3
        profile = WindProfile(law, 6.0, 0.08163, 0.0002)
        @test wind_factor(profile, 100.0) ≈ expected[law+1]
        @test wind_factor(profile, 6.0) ≈ 1
        @test wind_factor(profile, -5.0) == wind_factor(profile, 1.0)
        @test isfinite(ForwardDiff.derivative(z -> wind_factor(profile, z), -5.0))
    end
end

@testset "point in the wind, profile law $law" for law in 0:3
    set, sam = point_in_wind(100.0; law)
    test_init!(sam)  # also the Jacobian, with the derivative of the wind by the height
    speed = 10 * wind_factor(WindProfile(set), 100.0)
    drag = 0.5 * SymbolicAWEModels2.calc_rho(sam.am, 100.0) * 0.5 * speed^2
    @test run_value(sam, :points, :test_point, :drag_force) ≈ [drag, 0, 0] atol = 1e-8
    next_step!(sam; dt = 0.01)
    @test run_value(sam, :points, :test_point, :vel_w)[1] ≈ drag / 50 * 0.01 rtol = 1e-2
    set.v_wind = 20.0  # a change of the wind acts from the next step on, with the same profile
    next_step!(sam; dt = 1e-6)
    @test run_value(sam, :points, :test_point, :drag_force)[1] ≈ 4drag rtol = 1e-2
    set.profile_law = law == 0 ? 1 : 0
    @test_throws "call init! again" next_step!(sam; dt = 0.01)
end

@testset "wind profiles that are not supported" begin
    set, sam = point_in_wind(100.0; law = 4)
    @test_throws "only 0 to 3" init!(sam; prn = false)
    set.v_wind, set.h_ref, set.z0 = 0.0, 0.0, 0.0  # without wind, the profile does not matter
    init!(sam; prn = false)
    next_step!(sam; dt = 0.01)
    @test run_value(sam, :points, :test_point, :vel_w) == zeros(3)
    set, sam = point_in_wind(100.0; law = 1)
    set.h_ref = 0.0
    @test_throws "positive h_ref" init!(sam; prn = false)
    set, sam = point_in_wind(100.0; law = 3)
    set.z0 = 0.0
    @test_throws "needs a z0" init!(sam; prn = false)
end
