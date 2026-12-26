# Copyright (c) 2026 Bart van de Lint, Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The `body_frame_damping` as functions: it damps the motion of a point relative to its wing, but not the flight of the kite
# over the sphere, its turning about the tether, and reeling out. After test/test_small_earth_frame_damping.jl of
# SymbolicAWEModels.jl.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using ForwardDiff, LinearAlgebra, SymbolicAWEModels2, Test
using SymbolicAWEModels2: RunVectors, SVector, damping_wings, flight_frame, frame_damping_acceleration, frame_relative_velocity
using SymbolicAWEModels2: small_earth_motion, transform_base, wing_frame_points, wing_motion

@isdefined(two_plate_kite) || include(joinpath(@__DIR__, "two_plate_kite.jl"))

# from SymbolicAWEModels.jl, commit 492d79b4, with the KernelBackend: the accelerations of the free points [m/s²] with the
# damping [10, 20, 30] .+ i of point i, minus those without damping, at the states of `move!`
const TWO_PLATE_DAMPING = [
    [[8.272166243281276, 5.8008430163071125, -8.466837130440162],
     [9.264658801105952, 17.803581531682312, 2.266071242994464],
     [-2.168259179676596, 22.692815846486496, -23.608655330517536],
     [2.2665957122410205, 33.941484187868355, -0.06142613340352909],
     [10.4184559436913, 27.638514078838853, -18.695728036929722],
     [24.31534540705968, 28.23258572196619, 2.8911603135582027],
     [8.530124601200441, 11.01592302897916, -8.88139966683957],
     [0.3274608765486846, 3.8266014158054986, -14.679163933749805],
     [0.0, 0.0, 0.0],
     [20.99934488345025, 2.7863942206404317, 20.569252654193406],
     [-0.15125400008400902, 0.011150187958264723, -11.80274315684801],
     [-13.719468931638403, -8.599288884797716, 20.46960879067774],
     [-23.030112605323666, -25.846755298592825, 7.895668647513958],
     [-10.749121634449693, -51.293063830775395, 25.019440985983238]],
    [[8.567661760066017, 1.9107830754692259, -4.7774098434498455],
     [10.716253938818909, 13.13271794119919, 8.033559268209729],
     [-3.8811042663696753, 16.963472509490657, -22.015599378251807],
     [1.6613557282398723, 27.32279235572514, 3.9170124679826586],
     [6.850833856437475, 22.514306466408925, -20.444837722544435],
     [21.85575227227764, 22.452434909874682, 3.501669979651524],
     [9.230158315731387, 9.89100979810246, -6.569211371212077],
     [-1.0033874592095344, 2.6107516599136034, -15.566804667192628],
     [0.0, 0.0, 0.0],
     [23.966750439998577, 13.178661229552745, 15.893724544672295],
     [6.187563639425207, 21.659679716336996, -21.604085541330278],
     [-3.862572455924237, 24.42070592974244, 5.5451209339662455],
     [-9.21013745921664, 19.82010334837696, -12.749385645467555],
     [7.256175506132422, 7.2240517792515675, -1.8127773241722025]]]

const BASE = SVector(1.0, 2.0, 0.0)
const COEFFICIENTS = SVector(20.0, 150.0, 5.0)
const ORIGIN = SVector(100.0, 20.0, 150.0)
const Z_DIRECTION, Y_DIRECTION = SVector(0.1, 0.2, 2.0), SVector(0.3, 8.0, 0.1)
const POINT = SVector(101.0, 24.0, 149.0)

"""The damping of a point at `POINT` with the velocity `vel`, if the points of its wing have the velocities `field(pos)`."""
function damping(field, vel; base = BASE)
    rate(direction) = field(ORIGIN + direction) - field(ORIGIN)
    motion = [ORIGIN; field(ORIGIN); Z_DIRECTION; Y_DIRECTION; rate(Z_DIRECTION); rate(Y_DIRECTION)]
    (; R_b_to_w, spin, stretch) = flight_frame(motion, base)
    relative = frame_relative_velocity(POINT - ORIGIN, vel - field(ORIGIN), spin, stretch)
    return frame_damping_acceleration(COEFFICIENTS, R_b_to_w, relative), R_b_to_w
end

@testset "rigid motion about the base is not damped" begin
    along = normalize(ORIGIN - BASE)
    wing_rotation = last(damping(zero, zero(POINT)))
    across = normalize(cross(along, SVector(0.0, 0.0, 1.0)))
    for (spin, stretch) in ((0.4 * across, 0.0), (0.3 * along, 0.0), (zero(along), 0.02), (SVector(0.1, -0.2, 0.3), -0.03))
        field(pos) = cross(spin, pos - BASE) + stretch * (pos - BASE)
        @test norm(first(damping(field, field(POINT)))) < 1e-9
        # motion relative to the wing is damped on each axis of the wing with its own coefficient
        extra = SVector(0.4, -0.7, 1.1)
        acceleration, R_b_to_w = damping(field, field(POINT) + wing_rotation * extra)
        @test R_b_to_w' * acceleration ≈ -COEFFICIENTS .* extra rtol = 1e-9
    end
end

@testset "without a base, only the motion of the origin is not damped" begin
    vel = SVector(3.0, -1.0, 2.0)
    @test norm(first(damping(Returns(vel), vel; base = nothing))) < 1e-12
    spin = SVector(0.1, -0.2, 0.3)
    field(pos) = cross(spin, pos - ORIGIN) + vel
    acceleration, R_b_to_w = damping(field, field(POINT); base = nothing)
    @test acceleration ≈ -R_b_to_w * (COEFFICIENTS .* (R_b_to_w' * cross(spin, POINT - ORIGIN)))
end

@testset "the frame turns as its axes do" begin
    radius, vel, turn_rate = ORIGIN - BASE, SVector(-3.0, 25.0, 4.0), SVector(0.05, -0.12, 0.3)
    span = normalize(SVector(0.2, 1.0, 0.1))
    function axes(time)
        z = normalize(radius + time * vel)
        x = normalize(cross(span + time * cross(turn_rate, span), z))
        return hcat(x, cross(z, x), z)
    end
    turn = ForwardDiff.derivative(axes, 0.0) * axes(0.0)'
    (; spin, stretch) = small_earth_motion(radius, vel, span, turn_rate)
    @test spin ≈ [turn[3, 2], turn[1, 3], turn[2, 1]]
    @test stretch ≈ dot(radius, vel) / dot(radius, radius)
end

@testset "the frame is finite along its span and at its base" begin
    x, y, z = SVector(1.0, 0.0, 0.0), SVector(0.0, 1.0, 0.0), SVector(0.0, 0.0, 1.0)
    @test small_earth_motion(10z, x, z, SVector(0.1, 0.2, 0.3)).spin ≈ [0.0, 0.1, 0.0]
    @test small_earth_motion(zero(x), x, y, zero(x)) == (; spin = zero(x), stretch = 0.0)
end

@testset "the same damping as SymbolicAWEModels.jl" begin
    set, definition, transforms, vsm_set = two_plate_kite()
    sam = SymbolicAWEModel(set, definition; transforms, vsm_set, aero = CONTINUOUS)
    init!(sam; prn = false)
    wing = only(sam.definition.wings)
    base = transform_base(sam.transforms, wing.body)
    @test sam.definition.points[base].name == :ground
    @test transform_base([], wing.body) === nothing
    free = findall(point -> !point.fixed, sam.definition.points)
    for (n, reference) in enumerate(TWO_PLATE_DAMPING)
        move!(sam, n)
        positions, velocities = RunVectors(sam, false), RunVectors(sam, true)
        motion = wing_motion(positions, velocities, wing_frame_points(wing))
        (; R_b_to_w, spin, stretch) = flight_frame(motion, SVector{3}(positions[base]))
        accelerations = map(free) do i
            relative = frame_relative_velocity(positions[i] - motion[1:3], velocities[i] - motion[4:6], spin, stretch)
            frame_damping_acceleration(SVector(10.0, 20.0, 30.0) .+ i, R_b_to_w, SVector{3}(relative))
        end
        @test accelerations ≈ reference rtol = 1e-10
    end
end

@testset "the wing in whose frame a point is damped" begin
    _, definition, _, _ = two_plate_kite()
    points = definition.points
    index(name) = findfirst(point -> point.name == name, points)
    tether = findall(point -> startswith(string(point.name), "main_tether"), points)
    others = setdiff(eachindex(points), tether)
    @test length(tether) == 5
    # without a damping, the points of the tether have no wing
    @test all(==(1), damping_wings(definition)[others]) && all(==(0), damping_wings(definition)[tether])
    points[tether[3]].model.body_frame_damping = 0.0  # a zero can be raised during a run
    @test damping_wings(definition)[tether] == [0, 0, 1, 0, 0]
    # the wing of a station is known without a wing_idx
    points[index(:le_left)].model.wing_idx = nothing
    @test damping_wings(definition)[index(:le_left)] == 1
    # a point of the bridle without wing_idx hangs from the wing
    points[index(:steering_left)].model.wing_idx = nothing
    @test damping_wings(definition)[index(:steering_left)] == 0
    points[index(:steering_left)].model.body_frame_damping = [1.0, 2.0, 3.0]
    @test damping_wings(definition)[index(:steering_left)] == 1
end

"""A system of `points`, of which each is connected with the next one."""
function line(points)
    set = Settings()
    segments = [KiteGeometry.line_segment(Symbol(:s, k), (points[k].name, points[k + 1].name), set; diameter = 0.002,
                                          model = SegmentSpring()) for k in 1:length(points)-1]
    return SystemDefinition(; metadata = KiteGeometry.Metadata(; name = "line", n_points = length(points)), points, segments)
end
point(name, z; damping = nothing, wing_idx = nothing, fixed = false) =
    Point(; name, pos_ENU = [0.0, 0.0, z], fixed, model = PointModel(; body_frame_damping = damping, wing_idx))

@testset "a damped point between two wings, or without a wing" begin
    without_wing = line([point(:a, 0.0; fixed = true), point(:m, 5.0; damping = 1.0), point(:b, 10.0)])
    @test_throws "point m: it has a body_frame_damping, but belongs to no wing" damping_wings(without_wing)
    without_wing.points[2].model.body_frame_damping = 0.0
    @test damping_wings(without_wing) == [0, 0, 0]
    # the wings of the ends are set after the definition is made, because it has no wings
    system = line([point(:a, 0.0), point(:m, 5.0; damping = 1.0), point(:n, 7.0), point(:b, 10.0)])
    system.points[1].model.wing_idx = 1
    @test damping_wings(system) == [1, 1, 0, 0]
    system.points[4].model.wing_idx = 1
    @test damping_wings(system) == [1, 1, 0, 1]
    system.points[4].model.wing_idx = 2
    @test_throws "point m: it has a body_frame_damping, but belongs to no wing" damping_wings(system)
    # a fixed point ends the chain
    fixed = line([point(:a, 0.0), point(:f, 3.0; fixed = true), point(:m, 5.0; damping = 1.0)])
    fixed.points[1].model.wing_idx = 1
    @test_throws "point m: it has a body_frame_damping, but belongs to no wing" damping_wings(fixed)
end
nothing
