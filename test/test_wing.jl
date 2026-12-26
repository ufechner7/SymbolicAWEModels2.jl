# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Wings of points: their definition, their frame, and what is not supported. The simulations here use AeroNone; those with
# plates are in test_plate.jl.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))
@isdefined(plate_kite) || include(joinpath(@__DIR__, "plate_kite.jl"))

const NO_AERO = Dict(:plate_wing => AeroNone())

"""An aerodynamic model that the package does not know."""
struct OtherAero <: SymbolicAWEModels2.AbstractAeroModel end

"""The model of the kite after `change!(definition)`."""
function changed_kite(change!; aero = Dict())
    set, definition, _ = plate_kite()
    change!(definition)
    return SymbolicAWEModel(set, definition; aero)
end

@testset "the kite starts as in SymbolicAWEModels.jl" begin
    set, definition, transforms = plate_kite()
    sam = SymbolicAWEModel(set, definition; transforms)
    # from SymbolicAWEModels.jl, commit 492d79b4
    expected = [:kcu => [49.329997010787594, 0.0, 141.65645553562214],
                :nose => [49.851633248886415, 0.0, 146.66341186008734],
                :top => [51.6748162024826, 0.0, 148.38985905525905],
                :right => [50.94144358011516, 2.885, 146.28389974967837],
                :left => [50.94144358011516, -2.885, 146.28389974967837],
                :main_tether_point_5 => [41.10833084232299, 0.0, 118.04704627968509]]
    for (name, position) in expected
        @test run_value(sam, :points, name, :pos_w) ≈ position atol = 1e-9
    end
    R = [0.9443763702155559 0.0 0.3288666468015438; 0.0 1.0 0.0; -0.3288666468015438 0.0 0.9443763702155559]
    for (collection, id) in ((:wings, :plate_wing), (:bodies, :plate_wing), (:wings, 1))
        @test run_value(sam, collection, id, :R_b_to_w) ≈ R atol = 1e-9
        @test run_value(sam, collection, id, :Q_b_to_w) ≈ [0.9859960370649458, 0.0, 0.16676874674896994, 0.0] atol = 1e-9
        @test run_value(sam, collection, id, :pos_w) ≈ last(expected[1]) atol = 1e-9
        @test iszero(run_value(sam, collection, id, :vel_w))
    end
end

@testset "a wing without aerodynamics moves as its points and segments" begin
    set, definition, transforms = plate_kite()
    set.cd_tether = 0.0  # only without a wing, the segments between its points have a drag
    sam = SymbolicAWEModel(set, definition; transforms, aero = NO_AERO)
    set, points_only, _ = plate_kite(; wing = false)
    set.cd_tether = 0.0
    foreach((point, other) -> point.pos_ENU .= other.pos_ENU, points_only.points, definition.points)
    plain = SymbolicAWEModel(set, points_only)
    test_init!(sam)
    init!(plain; prn = false)
    for _ in 1:10
        next_step!(sam; dt = 0.05)
        next_step!(plain; dt = 0.05)
    end
    for i in eachindex(definition.points)
        @test run_value(sam, :points, i, :pos_w) == run_value(plain, :points, i, :pos_w)
    end
    position(name) = run_value(sam, :points, name, :pos_w)
    @test norm(position(:top) - definition.points[:top].pos_ENU) > 0.1
    # the frame follows the points
    R = run_value(sam, :wings, 1, :R_b_to_w)
    @test R' * R ≈ I && det(R) ≈ 1
    @test R[:, 3] ≈ normalize(position(:top) - (position(:right) + position(:left)) / 2)
    @test abs(dot(R[:, 1], position(:right) - position(:left))) < 1e-9
    @test run_value(sam, :wings, 1, :pos_w) == position(:kcu)
    @test run_value(sam, :wings, 1, :vel_w) == run_value(sam, :points, :kcu, :vel_w)
end

@testset "the rates of a transform move the wing" begin
    set, definition, transforms = plate_kite(; azimuth_vel = 0.02)
    sam = SymbolicAWEModel(set, definition; transforms, aero = NO_AERO)
    x, y, _ = run_value(sam, :wings, 1, :pos_w)
    @test run_value(sam, :wings, 1, :vel_w) ≈ 0.02 * [-y, x, 0]
end

@testset "weighted reference points" begin
    sam = changed_kite(; aero = NO_AERO) do definition
        wing = definition.wings[1]
        model = WingModel(; aero_mode = "none", dynamics_type = "PARTICLE_DYNAMICS", origin_idx = [Any[2, 0.25], Any[4, 0.75]],
                          z_ref_points = [2, [3, 4]], y_ref_points = [6, 5])
        definition.wings[1] = Wing(; name = wing.name, pos_ENU = wing.pos_ENU, body = wing.body, model)
    end
    position(i) = run_value(sam, :points, i, :pos_w)
    @test run_value(sam, :wings, 1, :pos_w) ≈ 0.25 * position(2) + 0.75 * position(4)
    @test run_value(sam, :wings, 1, :R_b_to_w)[:, 3] ≈ normalize((position(3) + position(4)) / 2 - position(2))
end

@testset "the points share the mass of the kite if they have none" begin
    set, definition, _ = plate_kite()
    set.mass = 6.0
    sam = SymbolicAWEModel(set, definition; aero = NO_AERO)
    @test run_value(sam, :points, :top, :extra_mass) ≈ 1.3144
    for name in (:top, :left, :right)
        definition.points[name].extra_mass = 0.0
    end
    sam = SymbolicAWEModel(set, definition; aero = NO_AERO)
    @test all(name -> run_value(sam, :points, name, :extra_mass) == 2.0, (:top, :left, :right))
    @test run_value(sam, :points, :nose, :extra_mass) ≈ 2.914
    init!(sam; prn = false)
    @test run_value(sam, :points, :top, :total_mass) > 2.0
end

@testset "the aerodynamic model" begin
    set, definition, _ = plate_kite()
    sam = SymbolicAWEModel(set, definition)
    @test only(sam.aero) isa AeroPlate
    @test only(sam.aero).drag_corr ≈ 0.93 * (1 - 0.306)
    @test only(sam.aero).calc_cl(20.0) ≈ 1.0
    aero = Dict(:plate_wing => AeroPlate(identity, abs; drag_corr = 0.5))
    first_sam, second_sam = (SymbolicAWEModel(set, definition; aero) for _ in 1:2)
    @test only(first_sam.aero) !== only(second_sam.aero)
    @test only(first_sam.aero).calc_cd === abs
    @test only(first_sam.aero).drag_corr ≈ 0.93 * (1 - 0.306)  # that of the row counts first
end

const WING_YAML = """
points:
  headers: [name, pos_cad, type, wing_idx, extra_mass]
  data:
    - [ground, [0.0, 0.0, 0.0], STATIC, nothing, 0.0]
    - [kcu, [0.0, 0.0, 10.0], DYNAMIC, nothing, 1.0]
    - [top, [0.0, 0.0, 14.0], DYNAMIC, wing, 1.0]
    - [left, [0.0, 2.0, 12.0], DYNAMIC, nothing, 1.0]
    - [right, [0.0, -2.0, 12.0], DYNAMIC, nothing, 1.0]
segments:
  headers: [name, point_i, point_j, l0, diameter_mm, unit_stiffness, unit_damping, compression_frac]
  data:
    - [s1, ground, kcu, nothing, 4.0, 120000.0, 350.0, 0.0]
    - [s2, kcu, top, nothing, 4.0, 120000.0, 350.0, 0.0]
stations:
  headers: [name, point_idxs, type, chord, y_airf, area, twist]
  data:
    - [main, [top], STATIC, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 8.0, 0.1]
wings:
  data:
    - name: wing
      dynamics_type: PARTICLE_DYNAMICS
      stations: [main]
      aero_mode: plate
      origin_idx: kcu
      z_ref_points: [kcu, top]
      y_ref_points: [right, left]
      drag_corr: 0.8
"""

@testset "a wing from a structure file" begin
    set, _, _ = plate_kite()
    file = joinpath(mktempdir(), "wing.yaml")
    write(file, WING_YAML)
    definition, transforms = load_authoring(file; set)
    station = definition.spanwise_stations[:main]
    @test station.area == 8.0 && station.twist == 0.1 && station.y_airf == [0.0, 1.0, 0.0]
    @test station_type(station) == STATIC
    sam = SymbolicAWEModel(set, definition; transforms)
    @test only(sam.aero).drag_corr == 0.8
    @test run_value(sam, :wings, :wing, :pos_w) == [0.0, 0.0, 10.0]
    @test run_value(sam, :wings, :wing, :R_b_to_w) ≈ I
end

@testset "what is not supported is an error" begin
    """Another model for the wing, with these columns changed."""
    function wing_model!(definition; columns...)
        (; name, pos_ENU, body, model) = definition.wings[1]
        old = NamedTuple(field => getfield(model, field) for field in fieldnames(WingModel))
        definition.wings[1] = Wing(; name, pos_ENU, body, model = WingModel(; old..., columns...))
    end
    station(definition) = definition.spanwise_stations[:main]
    cases = [
        "aero_mode direct is not supported" => d -> wing_model!(d; aero_mode = "direct"),
        "aero_scale_chord has no effect on plates" => d -> wing_model!(d; aero_scale_chord = 0.1),
        "needs an aero_mode" => d -> wing_model!(d; aero_mode = nothing),
        "only the dynamics_type PARTICLE_DYNAMICS" => d -> wing_model!(d; dynamics_type = "RIGID_DYNAMICS"),
        "unknown dynamics_type" => d -> wing_model!(d; dynamics_type = "other"),
        "needs origin_idx, z_ref_points" => d -> wing_model!(d; z_ref_points = nothing),
        "two different directions" => d -> wing_model!(d; z_ref_points = [5, 6]),
        "two different directions" => d -> wing_model!(d; y_ref_points = [5, 5]),
        "it needs a body" => d -> (d.wings[1].body = nothing),
        "it cannot be fixed" => d -> (d.bodies[1].fixed = true),
        "ext_force_w is not possible" => d -> (d.bodies[1].model.ext_force_w = [1.0, 0, 0]),
        "extra_mass is not possible" => d -> (d.bodies[1].extra_mass = 1.0),
        "points on a body or a tube" => d -> (d.points[:nose].body = 1),
        "body_frame_damping is not supported" => d -> (d.points[:top].model = PointModel(; body_frame_damping = 1.0)),
        "only the type STATIC" => d -> (station(d).model.type = "DYNAMIC"),
        "it needs a type" => d -> (station(d).model.type = nothing),
        "flap_points are not supported" => d -> (station(d).model.flap_points = [3, 4, 5]),
        "only be once in a station" => d -> (station(d).points = [5]),
        "a plate needs one point" => d -> (station(d).points = [3, 4]),
        "as chord" => d -> (station(d).model.chord = nothing),
        "as y_airf" => d -> (station(d).model.y_airf = zeros(3)),
        "needs an area" => d -> (station(d).model.area = -1.0),
        "twist must be finite" => d -> (station(d).model.twist = NaN),
    ]
    for (message, change!) in cases
        @test_throws message changed_kite(change!)
    end
    # a change after the model was built
    set, definition, transforms = plate_kite()
    sam = SymbolicAWEModel(set, definition; transforms, aero = NO_AERO)
    @test_throws "follows from the rest" set_run_value!(sam, :wings, 1, :pos_w, zeros(3))
    @test_throws "no quantity" run_value(sam, :wings, 1, :colour)
    init!(sam; prn = false)
    sam.aero[1] = AeroPlate()  # the kernel has no plates
    @test_throws "call init! again" next_step!(sam; dt = 0.05)
    sam.aero[1] = OtherAero()
    @test_throws "OtherAero is not supported" init!(sam; prn = false)
    @test_throws "OtherAero is not supported" changed_kite(Returns(nothing); aero = Dict(:plate_wing => OtherAero()))
    sam.aero[1] = AeroNone()
    station(sam.definition).model.type = "DYNAMIC"
    @test_throws "only the type STATIC" init!(sam; prn = false)
end
nothing
