# Copyright (c) 2026 Bart van de Lint, Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The `body_frame_damping` as functions: it damps the motion of a point relative to its wing, but not the flight of the kite
# over the sphere, its turning about the tether, and reeling out. After test/test_small_earth_frame_damping.jl of
# SymbolicAWEModels.jl.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using ForwardDiff, LinearAlgebra, ComposableAWEModels, Test
using SparseArrays: nonzeros
using ComposableAWEModels: SVector, SpringJacobian, add_frame_damping!, add_frame_derivatives!, damping_frames
using ComposableAWEModels: damping_wings, flight_frame, frame_damping_acceleration, frame_relative_velocity
using ComposableAWEModels: point_kernel, small_earth_motion

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))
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

"""The kite with two plates, whose free points have different dampings on the three axes, after `change!(definition)`."""
function damped_kite(change! = identity; solver = "FBDF")
    return circulation_model() do set, definition, _
        set.solver, set.abs_tol, set.rel_tol = solver, 1e-9, 1e-9
        for (i, point) in enumerate(definition.points)
            point.fixed || (point.model.body_frame_damping = [10.0, 20.0, 30.0] .+ i)
        end
        change!(definition)
    end
end

"""The accelerations of the free points with the state and the parameters of the integrator of `sam`, with the
`body_frame_damping` multiplied by `factor`."""
function present_accelerations(sam, factor)
    kernel, (; p, u) = point_kernel(sam), sam.integrator
    values = p.tunable[5:end]
    values[end-3length(kernel.frames.points)+1:end] .*= factor
    result = kernel(reshape(u[1:end÷2], 3, :), reshape(u[end÷2+1:end], 3, :), p.tunable[1:3], p.tunable[4], values)
    return [result[:, f] for f in eachindex(kernel.inv_mass)]
end

@testset "the same damping as SymbolicAWEModels.jl" begin
    sam = damped_kite()
    init!(sam; prn = false)
    for (n, reference) in enumerate(TWO_PLATE_DAMPING)
        move!(sam, n)
        @test present_accelerations(sam, 1) - present_accelerations(sam, 0) ≈ reference rtol = 1e-10
    end
end

@testset "the Jacobian with damped points" begin
    fix!(names...) = definition -> foreach(name -> definition.points[name].fixed = true, names)
    # then the points of the tether do not hang from the wing any more
    fix_origin!(definition) = (fix!(:kcu)(definition);
                               foreach(i -> definition.points[Symbol(:main_tether_point_, i)].model.body_frame_damping = nothing, 1:5))
    zero!(definition) = foreach(point -> point.model.body_frame_damping = 0.0, definition.points)
    # also points of pulleys and of a tether on a winch, whose masses change
    for change! in (identity, zero!, fix_origin!, fix!(:le_center, :le_left))
        test_init!(damped_kite(change!))
    end
    @testset "a base that is $name" for (name, change!) in (
            "a free point" => (sam -> sam.transforms[1].base_point = findfirst(p -> p.name == :main_tether_point_3,
                                                                                sam.definition.points)),
            "the origin of the world" => (sam -> sam.transforms[1].base_point = nothing),
            "missing" => (sam -> empty!(sam.transforms[1].bodies)))
        sam = damped_kite()
        change!(sam)
        test_init!(sam)
    end
    @testset "weighted reference points" begin
        sam = damped_kite() do definition
            (; name, pos_ENU, body, model) = definition.wings[1]
            weighted = WingModel(; model.aero_mode, model.dynamics_type, origin_idx = [Any[9, 0.75], Any[3, 0.25]],
                                 z_ref_points = [9, [3, 4]], y_ref_points = [5, [Any[1, 0.8], Any[2, 0.2]]])
            definition.wings[1] = Wing(; name, pos_ENU, body, model = weighted)
        end
        test_init!(sam)
        @test length(only(point_kernel(sam).frames.origins)) == 2
    end
end

@testset "the damping needs no memory" begin
    sam = damped_kite()
    integrator = init!(sam; prn = false)
    kernel = point_kernel(sam)
    jac, half = SpringJacobian(kernel), length(integrator.u) ÷ 2
    position, velocity = reshape(integrator.u[1:half], 3, :), reshape(integrator.u[half+1:end], 3, :)
    values = kernel.frames.values
    bytes(f, args...) = (f(args...); @allocated f(args...))
    @test bytes(add_frame_damping!, zero(position), kernel, kernel.frames, position, velocity, values) == 0
    @test bytes(add_frame_derivatives!, copy(nonzeros(jac.pattern)), jac, kernel.frames, values, position, velocity) == 0
end

@testset "the values of tethers and of points" begin
    sam = damped_kite() do definition
        only(definition.tethers).model = TetherModel(; body_frame_damping = 0.5)
        for (i, point) in enumerate(definition.points)
            tether = startswith(string(point.name), "main_tether")
            point.model.body_frame_damping = point.name == :main_tether_point_2 ? [0.0, 0.0, 3.0] : tether ? nothing :
                                             point.name == :kcu ? 0.0 : nothing
        end
    end
    damping(name) = run_value(sam, :points, name, :body_frame_damping)
    @test damping(:main_tether_point_1) == fill(0.5, 3) && damping(:main_tether_point_2) == [0.0, 0.0, 3.0]
    @test damping(:le_left) == zeros(3)
    @test sam.definition.points[:main_tether_point_1].model.body_frame_damping === nothing
    (; points, values, wings) = damping_frames(sam)
    @test Set(sam.definition.points[i].name for i in points) == Set([:kcu; Symbol.(:main_tether_point_, 1:5)])
    @test all(==(1), wings) && size(values) == (3, 6) && sum(values) ≈ 4 * 1.5 + 3
    test_init!(sam)
    @test damping_frames(circulation_model()) === nothing
    @test_throws "must be finite" init!(damped_kite(d -> d.points[:kcu].model.body_frame_damping = NaN); prn = false)
end

@testset "all solvers give the same motion with damping" begin
    names = ["FBDF", "Rodas5P", "DNordsieckBDF", "FBDF_schur", "Rodas5P_schur", "DNordsieckBDF_schur"]
    ends = map(names) do solver
        sam = damped_kite(; solver)
        init!(sam; prn = false)
        foreach(_ -> next_step!(sam; dt = 0.02), 1:5)
        reduce(vcat, run_value(sam, :points, i, :pos_w) for i in eachindex(sam.definition.points))
    end
    undamped = damped_kite(d -> foreach(point -> point.model.body_frame_damping = nothing, d.points))
    init!(undamped; prn = false)
    foreach(_ -> next_step!(undamped; dt = 0.02), 1:5)
    without = reduce(vcat, run_value(undamped, :points, i, :pos_w) for i in eachindex(undamped.definition.points))
    for (name, positions) in zip(names[2:end], ends[2:end])
        @test maximum(abs, positions - ends[1]) < 1e-6
    end
    @test maximum(abs, without - ends[1]) > 1e-4  # so the damping counts
end

@testset "the damping changed during a run" begin
    all_free(sam) = findall(point -> !point.fixed, sam.definition.points)
    function run_kite(solver, start, later)
        sam = damped_kite(definition -> set_body_frame_damping(definition, start); solver)
        init!(sam; prn = false)
        later === nothing || foreach(i -> set_run_value!(sam, :points, i, :body_frame_damping, later), all_free(sam))
        foreach(_ -> next_step!(sam; dt = 0.02), 1:3)
        return sam, reduce(vcat, run_value(sam, :points, i, :pos_w) for i in all_free(sam))
    end
    for solver in ("FBDF", "Rodas5P_schur", "DNordsieckBDF_schur")
        _, expected = run_kite(solver, [5.0, 10.0, 40.0], nothing)
        sam, positions = run_kite(solver, 0.0, [5.0, 10.0, 40.0])
        @test maximum(abs, positions - expected) < 1e-6
        @test run_value(sam, :points, :le_left, :body_frame_damping) == [5.0, 10.0, 40.0]
        _, undamped = run_kite(solver, 0.0, nothing)
        @test maximum(abs, positions - undamped) > 1e-4
        steps = sam.integrator.stats.naccept
        set_run_value!(sam, :points, :le_left, :body_frame_damping, 1.0)
        @test sam.integrator.p.tunable[end-3length(all_free(sam))+1:end][1:3] == ones(3)
        @test !sam.state_changed && sam.integrator.stats.naccept == steps  # no restart
        solver == "DNordsieckBDF_schur" || test_derivatives(sam)  # that has the Jacobian of an implicit problem
        init!(sam; prn = false)
        @test run_value(sam, :points, :le_left, :body_frame_damping) == zeros(3)
    end
    sam = circulation_model((_, definition, _) -> set_body_frame_damping(definition, 1.0, [:le_left]))
    set!(name, value) = set_run_value!(sam, :points, name, :body_frame_damping, value)
    @test_throws "before init!" set!(:le_left, 1.0)
    init!(sam; prn = false)
    @test_throws "had one at init!" set!(:te_left, 1.0)
    @test_throws "finite" set!(:le_left, NaN)
    @test_throws DimensionMismatch set!(:le_left, [1.0, 2.0])
    @test_throws "fixed" set!(:ground, 1.0)
    @test run_value(sam, :points, :te_left, :body_frame_damping) == zeros(3)
end

# from test/test_point.jl of SymbolicAWEModels.jl; the reference is from its commit 492d79b4 at a tolerance of 1e-11
@testset "a free point that names a wing is damped in its frame" begin
    function velocity_after_step(damping)
        sam = damped_kite() do definition
            foreach(point -> point.model.body_frame_damping = nothing, definition.points)
            set_body_frame_damping(definition, 10.0, 1:8)
            set_body_frame_damping(definition, damping, [:steering_left])
            only(definition.winches).model.brake = 1.0
        end
        init!(sam; prn = false)
        next_step!(sam; dt = 1e-3, vsm_interval = 0)
        return run_value(sam, :points, :steering_left, :vel_w)
    end
    @test velocity_after_step(10.0) - velocity_after_step(0.0) ≈
          [1.284e-5, -3.927e-5, -8.435e-5] rtol = 0.1
end

"""Give the wing in the files of the `folder` an origin between two points."""
function weigh_origin!(folder)
    file = joinpath(folder, "particle_structural_geometry.yaml")
    write(file, replace(read(file, String), "origin_idx: kcu" => "origin_idx: [[kcu, 0.75], [le_center, 0.25]]"))
    return nothing
end

@testset "the acceleration of a wing with a weighted origin" begin
    # from SymbolicAWEModels.jl, commit 492d79b4, with the KernelBackend, with and without damping
    references = (([40.787933720568304, -0.09352666525312915, -12.4998172665284], identity),
                  ([40.09731130882576, -0.12128574950852458, -11.658950895350696], definition -> set_body_frame_damping(definition, 0.0)))
    for (reference, change!) in references
        set, definition, transforms, vsm_set = two_plate_kite(weigh_origin!)
        set.profile_law, set.alpha, set.h_ref, set.abs_tol, set.rel_tol = 1, 0.14, 10.0, 1e-9, 1e-9
        set.solver = "FBDF"
        foreach(i -> set_body_frame_damping(definition, [10.0, 20.0, 30.0] .+ i, [i]), eachindex(definition.points))
        change!(definition)
        transforms[1].elevation_vel = 0.4
        sam = SymbolicAWEModel(set, definition; transforms, vsm_set, aero = CONTINUOUS)
        init!(sam; prn = false)
        next_step!(sam; dt = 0.02, vsm_interval = 0)
        @test run_value(sam, :wings, 1, :acc_w) ≈ reference rtol = 1e-5
        # the same as the accelerations of its points in the kernel
        accelerations = present_accelerations(sam, 1)
        @test run_value(sam, :wings, 1, :acc_w) ≈ 0.75 * accelerations[9] + 0.25 * accelerations[3] rtol = 1e-9
    end
end

@testset "set the damping in a definition" begin
    _, definition, _, _ = two_plate_kite()
    set_body_frame_damping(definition, 2.0)
    @test all(point -> point.model.body_frame_damping == fill(2.0, 3), definition.points)
    set_world_frame_damping(definition, [1.0, 2.0, 3.0], [:le_left, :te_left])
    @test definition.points[:te_left].model.world_frame_damping == [1.0, 2.0, 3.0]
    @test definition.points[:kcu].model.world_frame_damping != [1.0, 2.0, 3.0]
    # each point has its own vector
    definition.points[:le_left].model.world_frame_damping[1] = 5.0
    @test definition.points[:te_left].model.world_frame_damping[1] == 1.0
    set_body_frame_damping(definition.tethers, 0.5)
    @test only(definition.tethers).model.body_frame_damping == fill(0.5, 3)
    @test_throws DimensionMismatch set_body_frame_damping(definition, [1.0, 2.0])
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
