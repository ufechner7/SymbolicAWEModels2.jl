# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# Copied from test/test_plate_aero.jl of SymbolicAWEModels.jl. Changed: the names of the package and of the function that
# builds the kite, the tests of `drag_corr` run once instead of with each backend, and the comments about the vortex step
# method, which is not supported here, are left out.

# AeroPlate is a flat-plate CL/CD lookup without a reference solution. This tests that
#   - it compiles, steps, and stays finite and bounded
#   - a symmetric wing produces no yaw
#   - mirroring an antisymmetric tip twist mirrors the yaw moment

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))
@isdefined(plate_kite) || include(joinpath(@__DIR__, "plate_kite.jl"))

using Test
using ComposableAWEModels
using KiteUtils
using LinearAlgebra

"""
    wind_frame_force(force_b, va_b; span_b = [0, 1, 0]) -> (; drag, lift, side)

Signed projections of a body-frame aero force onto the wind-axis triad: `drag` along the apparent wind, `lift` along
`va × span`, `side` completing the triad.
"""
function wind_frame_force(force_b, va_b; span_b = [0.0, 1.0, 0.0])
    drag_dir = normalize(collect(va_b))
    lift_dir = normalize(cross(drag_dir, collect(span_b)))
    side_dir = cross(lift_dir, drag_dir)
    return (; drag = dot(force_b, drag_dir),
            lift = dot(force_b, lift_dir),
            side = dot(force_b, side_dir))
end

"""
    tip_twist!(sam, base, delta)

Antisymmetric tip twist of the run `sam` about the wing's nominal `base` angle:
`+delta` on the left tip, `-delta` on the right. Passing `-delta` gives the mirrored
wing.
"""
function tip_twist!(sam, base, delta)
    set_run_value!(sam, :spanwise_stations, :left_tip, :twist, base + delta)
    set_run_value!(sam, :spanwise_stations, :right_tip, :twist, base - delta)
    return nothing
end

"""
    plate_force_moment(sam, base, delta)

Re-init with the given tip twist and read the total body-frame aero force and moment
of wing 1 of `sam`.
"""
function plate_force_moment(sam, base, delta)
    tip_twist!(sam, base, delta)
    init!(sam; prn=false)
    next_step!(sam; dt=1e-5)
    return Vector(wing_force(sam)), Vector(wing_moment(sam))
end

"""The total body-frame aero force on wing 1 of `sam`."""
wing_force(sam) = run_value(sam, :wings, 1, :aero_force_b)

"""The total body-frame aero moment on wing 1 of `sam`."""
wing_moment(sam) = run_value(sam, :wings, 1, :aero_moment_b)

@testset "AeroPlate" begin
    set, sys, transforms = plate_kite()
    base = deg2rad(set.alpha_ztip)

    sam = SymbolicAWEModel(set, sys; transforms)
    test_init!(sam)

    @testset "steps and stays bounded" begin
        force0 = Vector(wing_force(sam))
        @test all(isfinite, force0)
        @test norm(force0) > 1.0
        bound = 50.0 * norm(force0)
        for _ in 1:20
            next_step!(sam; dt=0.05)
            @test all(isfinite, wing_force(sam))
            @test all(isfinite, wing_moment(sam))
            @test norm(wing_force(sam)) < bound
        end
    end

    # AeroPlate has no VSM reference, so its aero contract is a symmetry. The
    # tips are mirror images (y_airf ±z, equal area), so an antisymmetric tip
    # twist is the one input that must produce antisymmetric yaw; a wrong sign or
    # a swapped tip is invisible without it.
    @testset "yaw antisymmetry" begin
        delta = deg2rad(4.0)
        force_pos, moment_pos = plate_force_moment(sam, base, delta)
        _, moment_neg = plate_force_moment(sam, base, -delta)
        _, moment_flat = plate_force_moment(sam, base, 0.0)

        @test all(isfinite, moment_pos)
        # The twist must actually excite yaw, else the rest is vacuous.
        @test abs(moment_pos[3]) > 1e-3 * norm(force_pos)
        # A symmetric wing yaws far less than a twisted one.
        @test abs(moment_flat[3]) < 0.25 * abs(moment_pos[3])
        # Mirroring the twist mirrors the yaw moment.
        @test isapprox(moment_pos[3], -moment_neg[3]; rtol=0.20)
    end

    @testset "polars of the caller's own keep the row's drag_corr and no shared plate" begin
        polars = create_plate_interpolations(set.alpha_cl, set.cl_list, set.cd_list;
                                             alpha_cd=set.alpha_cd)
        aero = Dict(:plate_wing => AeroPlate(polars...))
        first_plate, second_plate = (SymbolicAWEModel(set, sys; transforms, aero).aero[1]
                                     for _ in 1:2)
        @test first_plate.drag_corr == sys.wings[1].model.drag_corr
        @test first_plate !== second_plate
    end

    @testset "a drag_corr set between steps reaches the next" begin
        live = SymbolicAWEModel(set, sys; transforms)
        test_init!(live)
        next_step!(live; dt=1e-5)
        drag() = wind_frame_force(wing_force(live), run_value(live, :wings, 1, :va_b)).drag
        before = drag()
        live.aero[1].drag_corr *= 2
        next_step!(live; dt=1e-5)
        @test drag() > 1.2 * before
    end
end
nothing
