# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# Copied from test/test_transform.jl of SymbolicAWEModels.jl: the chained transforms of the kite with plates, and the twist
# at the middle of the span. Changed: `plate_kite` builds the kite, which is then placed with the chained transforms, and a
# new model is made for each elevation, because `place!` of a model is not supported here. Left out: the tests of
# `reposition!`, and those of the base position of a transform, which are for functions of that package.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))
@isdefined(plate_kite) || include(joinpath(@__DIR__, "plate_kite.jl"))

using ComposableAWEModels.KiteGeometry: Transform, place!

@testset "Chained Transforms" begin
    set_c, sys_c, _ = plate_kite()
    _, _, _, pos_top, pos_right, pos_left =
        KiteUtils.get_particles(set_c.height_k, set_c.h_bridle, set_c.width, set_c.m_k)
    elev = deg2rad(set_c.elevation)
    azim = deg2rad(10.0)
    kite_angle = deg2rad(3.83)
    point_idx(name) = KiteGeometry.row_index(sys_c.points, name)
    tether_idxs = [i for (i, point) in enumerate(sys_c.points)
                   if startswith(String(point.name), "main_tether_point")]
    transforms_c = [
        Transform(; name=:main_tf, elevation=elev, azimuth=azim, heading=0.0,
            base_pos=zeros(3), base_point=point_idx(:ground), body=1,
            points=[point_idx(:kcu), point_idx(:nose), tether_idxs...],
            bodies=[1]),
        Transform(; name=:kite_tilt, elevation=elev + kite_angle, azimuth=azim,
            heading=0.0, base_transform=1, rot_point=[point_idx(:top) => 1.0],
            points=point_idx.([:top, :right, :left])),
    ]
    place!(sys_c, transforms_c)

    sam_c = SymbolicAWEModel(set_c, sys_c; transforms=transforms_c)
    init!(sam_c; prn=false)

    @testset "Child points translated from the authoring geometry" begin
        top_pos = run_value(sam_c, :points, :top, :pos_w)
        @test !(top_pos ≈ pos_top)
        # top should be far from origin (at tether length)
        @test norm(top_pos) > 50.0
        @test sam_c.definition.points[:top].pos_ENU == top_pos
    end

    @testset "Child points near parent wing" begin
        wing_pos = run_value(sam_c, :bodies, 1, :pos_w)
        # All child points should be near the wing
        # (within bridle length, ~30m)
        for name in (:top, :right, :left)
            @test norm(run_value(sam_c, :points, name, :pos_w) - wing_pos) < 50.0
        end
    end

    @testset "Distances preserved (rigid body)" begin
        pos_w(name) = run_value(sam_c, :points, name, :pos_w)
        # World distances should match CAD distances
        # (transforms are rigid body)
        @test norm(pos_top - pos_right) ≈ norm(pos_w(:top) - pos_w(:right)) atol=1e-6
        @test norm(pos_top - pos_left) ≈ norm(pos_w(:top) - pos_w(:left)) atol=1e-6
        @test norm(pos_right - pos_left) ≈ norm(pos_w(:right) - pos_w(:left)) atol=1e-6
    end

    @testset "Different child elevation changes pos" begin
        # Elevation 1 is that of sam_c, elevation 2 has a larger tilt
        top_pos1 = run_value(sam_c, :points, :top, :pos_w)
        transforms_c[2].elevation = elev + 2 * kite_angle
        place!(sys_c, transforms_c)
        tilted = SymbolicAWEModel(set_c, sys_c; transforms=transforms_c)
        init!(tilted; prn=false)
        # Different elevation should give different pos
        @test !(top_pos1 ≈ run_value(tilted, :points, :top, :pos_w))
        # the model has a copy of the definition and of the transforms
        @test run_value(sam_c, :points, :top, :pos_w) == top_pos1
        @test sam_c.transforms[:kite_tilt].elevation ≈ elev + kite_angle
    end
end

@testset "a wing's twist offset is the twist at the middle of its span" begin
    twist(i) = 0.1i
    @test ComposableAWEModels.mid_span_twist(twist, Int[]) == 0
    @test ComposableAWEModels.mid_span_twist(twist, [4]) ≈ 0.4
    @test ComposableAWEModels.mid_span_twist(twist, 3:5) ≈ 0.4
    @test ComposableAWEModels.mid_span_twist(twist, 3:6) ≈ 0.45
    @test ComposableAWEModels.mid_span_twist(twist, [1, 5, 9]) ≈ 0.5
    @test ComposableAWEModels.mid_span_twist(twist, [1, 4, 8, 9]) ≈ 0.6
end
nothing
