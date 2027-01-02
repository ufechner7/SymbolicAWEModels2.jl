# SPDX-FileCopyrightText: 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_tether_init.jl - Tether initial length scaling tests
#
# Copied from SymbolicAWEModels.jl. Changed: the name of the package, `place!` comes from KiteGeometry, the
# test of `init_tether_force` uses Hooke's law instead of
# `segment_spring_force`, and the last testset has no choice of a backend. Left out are the tests with bodies, wings and
# tubes (9, 10, 11 and 11b).
#
# Tests the Tether.init_stretched_length feature: scaling pos_w before transforms.
# Uses Route 2 (auto-generated) tethers and YAML-specified init_stretched_length.
# Most tests call place! on a SystemDefinition; the last ones build and step models.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using Test
using ComposableAWEModels
using ComposableAWEModels: KVec3
using ComposableAWEModels.KiteGeometry: place!
using KiteUtils
using LinearAlgebra

# ================================================================
# Route 2 tether: ground→[auto mid]→top, 2 segments, init_stretched_length in YAML
# ================================================================
const INIT_LEN_YAML_ROUTE2 = """
variables:
  test_mat:
    unit_damping: 0.0
    density: 724.0

points:
  headers: [name, pos_cad, type, wing_idx, transform_idx,
            extra_mass, body_frame_damping, world_frame_damping,
            area, drag_coeff]
  data:
    - [ground, [0.0, 0.0, 0.0], STATIC, nothing, nothing,
       0.0, 0.0, 0.0, 0.0, 0.0]
    - [top, [0.0, 0.0, -100.0], DYNAMIC, nothing, nothing,
       1.0, 0.0, 0.0, 0.0, 0.0]

tethers:
  headers: [name, start_point, end_point, n_segments, unit_damping,
            density, init_stretched_length]
  data:
    - [main_tether, ground, top, 2, test_mat, 200.0]

winches:
  headers: [name, tether_idxs, winch_point]
  data:
    - [main_winch, [main_tether], ground]
"""

# Route 1 tether (explicit segments) with init_stretched_length in YAML
const INIT_LEN_YAML_ROUTE1 = """
variables:
  test_mat:
    unit_damping: 0.0
    density: 724.0

points:
  headers: [name, pos_cad, type, wing_idx, transform_idx,
            extra_mass, body_frame_damping, world_frame_damping,
            area, drag_coeff]
  data:
    - [ground, [0.0, 0.0, 0.0], STATIC, nothing, nothing,
       0.0, 0.0, 0.0, 0.0, 0.0]
    - [mid, [0.0, 0.0, -50.0], DYNAMIC, nothing, nothing,
       1.0, 0.0, 0.0, 0.0, 0.0]
    - [top, [0.0, 0.0, -100.0], DYNAMIC, nothing, nothing,
       1.0, 0.0, 0.0, 0.0, 0.0]

segments:
  headers: [name, point_i, point_j, l0, diameter_mm,
            unit_stiffness, unit_damping, compression_frac]
  data:
    - [s1, ground, mid, 50.0, 4.0, 120000.0, 350.0, 0.0]
    - [s2, mid, top, 50.0, 4.0, 120000.0, 350.0, 0.0]

tethers:
  headers: [name, segment_idxs, init_stretched_length]
  data:
    - [main_tether, [s1, s2], 200.0]

winches:
  headers: [name, tether_idxs, winch_point]
  data:
    - [main_winch, [main_tether], ground]
"""

# Route 2 with downstream point connected via bridle (non-tether segment)
const INIT_LEN_DOWNSTREAM_ROUTE2 = """
variables:
  test_mat:
    unit_damping: 0.0
    density: 724.0

points:
  headers: [name, pos_cad, type, wing_idx, transform_idx,
            extra_mass, body_frame_damping, world_frame_damping,
            area, drag_coeff]
  data:
    - [ground, [0.0, 0.0, 0.0], STATIC, nothing, nothing,
       0.0, 0.0, 0.0, 0.0, 0.0]
    - [top, [0.0, 0.0, -100.0], DYNAMIC, nothing, nothing,
       1.0, 0.0, 0.0, 0.0, 0.0]
    - [downstream, [10.0, 0.0, -100.0], DYNAMIC, nothing, nothing,
       1.0, 0.0, 0.0, 0.0, 0.0]

segments:
  headers: [name, point_i, point_j, l0, diameter_mm,
            unit_stiffness, unit_damping, compression_frac]
  data:
    - [bridle, top, downstream, 10.0, 4.0, 120000.0, 350.0, 0.0]

tethers:
  headers: [name, start_point, end_point, n_segments, unit_damping,
            density, init_stretched_length]
  data:
    - [main_tether, ground, top, 2, test_mat, 200.0]

winches:
  headers: [name, tether_idxs, winch_point]
  data:
    - [main_winch, [main_tether], ground]
"""

# Route 2 with loop (non-tether segment from top back to ground)
const INIT_LEN_LOOP_ROUTE2 = """
variables:
  test_mat:
    unit_damping: 0.0
    density: 724.0

points:
  headers: [name, pos_cad, type, wing_idx, transform_idx,
            extra_mass, body_frame_damping, world_frame_damping,
            area, drag_coeff]
  data:
    - [ground, [0.0, 0.0, 0.0], STATIC, nothing, nothing,
       0.0, 0.0, 0.0, 0.0, 0.0]
    - [top, [0.0, 0.0, -100.0], DYNAMIC, nothing, nothing,
       1.0, 0.0, 0.0, 0.0, 0.0]

segments:
  headers: [name, point_i, point_j, l0, diameter_mm,
            unit_stiffness, unit_damping, compression_frac]
  data:
    - [back_loop, top, ground, 100.0, 4.0, 120000.0, 350.0, 0.0]

tethers:
  headers: [name, start_point, end_point, n_segments, unit_damping,
            density, init_stretched_length]
  data:
    - [main_tether, ground, top, 2, test_mat, 100.0]

winches:
  headers: [name, tether_idxs, winch_point]
  data:
    - [main_winch, [main_tether], ground]
"""

const INIT_LEN_SETTINGS = """
system:
    log_file: "data/init_len_test"
    g_earth: 9.81

solver:
    solver: "FBDF"
    abs_tol: 0.0001
    rel_tol: 0.0001
    relaxation: 0.6

kite:
    model: ""
    foil_file: "ram_air_kite/ram_air_kite_foil.dat"
    physical_model: "2plate"
    mass: 0.0

tether:
    cd_tether: 0.0
    unit_damping: 350.0
    unit_stiffness: 120000.0
    rho_tether: 724.0
    e_tether: 120000.0
    rel_damping: 0.001
    d_tether: 4.0

winch:
    winch_model: "TorqueControlledMachine"
    max_force: 4000
    v_ro_max: 8.0
    drum_radius: 0.1
    gear_ratio: 1.0
    inertia_total: 0.1
    f_coulomb: 0.0
    c_vf: 0.0

environment:
    rho_0: 1.225
    v_wind: 0.0
    upwind_dir: -90.0
    upwind_elevation: 0.0
    wind_vec: [0.0, 0.0, 0.0]
    h_ref: 6.0
    profile_law: 0
"""

@testset "Tether init_stretched_length Tests" begin
    tmpdir = mktempdir()
    write(joinpath(tmpdir, "settings.yaml"), INIT_LEN_SETTINGS)
    write(joinpath(tmpdir, "system.yaml"),
          "system:\n  sim_settings: settings.yaml\n")
    set_data_path(tmpdir)
    set = Settings("system.yaml")

    # ================================================================
    # Test 1: Route 2 auto-gen + YAML init_stretched_length → scale to 2×
    # ================================================================
    @testset "Route 2 YAML init_stretched_length: scale to 2x" begin
        yaml_path = joinpath(tmpdir, "r2_yaml.yaml")
        write(yaml_path, INIT_LEN_YAML_ROUTE2)
        sys, _ = load_authoring(
            yaml_path; name="init_stretched_length_r2_yaml", set=set)

        # init_stretched_length=200 already set from YAML; no programmatic change needed
        place!(sys)

        mid = sys.points[:main_tether_point_1]
        @test mid.pos_ENU ≈ KVec3(0, 0, -100)
        @test sys.points[:top].pos_ENU ≈ KVec3(0, 0, -200)
        sam = SymbolicAWEModel(set, sys)
        @test run_value(sam, :tethers, :main_tether, :len) ≈ 200.0
        # The stretched placement is the initial pose.
        @test run_value(sam, :points, :main_tether_point_1, :pos_w) == mid.pos_ENU
        @test run_value(sam, :points, :top, :pos_w) == sys.points[:top].pos_ENU
    end

    # ================================================================
    # Test 2: Route 1 explicit segments + YAML init_stretched_length
    # ================================================================
    @testset "Route 1 YAML init_stretched_length: scale to 2x" begin
        yaml_path = joinpath(tmpdir, "r1_yaml.yaml")
        write(yaml_path, INIT_LEN_YAML_ROUTE1)
        sys, _ = load_authoring(
            yaml_path; name="init_stretched_length_r1_yaml", set=set)

        place!(sys)

        @test sys.points[:mid].pos_ENU ≈ KVec3(0, 0, -100)
        @test sys.points[:top].pos_ENU ≈ KVec3(0, 0, -200)
        @test sys.segments[:s1].rest_length ≈ 100.0
        @test sys.segments[:s2].rest_length ≈ 100.0
        @test run_value(SymbolicAWEModel(set, sys), :points, :top, :pos_w) ==
              sys.points[:top].pos_ENU
    end

    # ================================================================
    # Test 3: Route 2 + downstream point translation
    # ================================================================
    @testset "Route 2 downstream point translation" begin
        yaml_path = joinpath(tmpdir, "r2_downstream.yaml")
        write(yaml_path, INIT_LEN_DOWNSTREAM_ROUTE2)
        sys, _ = load_authoring(
            yaml_path; name="init_stretched_length_r2_downstream", set=set)

        place!(sys)

        @test sys.points[:top].pos_ENU ≈ KVec3(0, 0, -200)
        @test sys.points[:downstream].pos_ENU ≈ KVec3(10, 0, -200)
    end

    # ================================================================
    # Test 4: Error — downstream non-tether segment connects back to start
    # ================================================================
    @testset "Error on loop to start" begin
        yaml_path = joinpath(tmpdir, "r2_loop.yaml")
        write(yaml_path, INIT_LEN_LOOP_ROUTE2)
        @test_throws ErrorException load_authoring(
            yaml_path; name="init_stretched_length_r2_loop", set=set)
    end

    # ================================================================
    # Test 5: Idempotency — repeated place! gives same result
    # ================================================================
    @testset "Idempotency" begin
        yaml_path = joinpath(tmpdir, "r2_yaml.yaml")
        sys, _ = load_authoring(
            yaml_path; name="init_stretched_length_r2_idem", set=set)

        place!(sys)
        mid_pos = copy(sys.points[:main_tether_point_1].pos_ENU)
        top_pos = copy(sys.points[:top].pos_ENU)

        place!(sys)
        @test sys.points[:main_tether_point_1].pos_ENU ≈ mid_pos
        @test sys.points[:top].pos_ENU ≈ top_pos
    end

    # ================================================================
    # Test 6: Multi-tether with a STATIC anchor and a winched DYNAMIC anchor
    # ================================================================
    @testset "Multi-tether: static + winch anchors stay fixed" begin
        multi_yaml = """
variables:
  test_mat:
    unit_damping: 0.0
    density: 724.0

points:
  headers: [name, pos_cad, type, wing_idx, transform_idx,
            extra_mass, body_frame_damping, world_frame_damping,
            area, drag_coeff]
  data:
    - [ground_static, [10.0, 0.0, 0.0], STATIC, nothing, nothing,
       0.0, 0.0, 0.0, 0.0, 0.0]
    - [ground_winch, [-10.0, 0.0, 0.0], DYNAMIC, nothing, nothing,
       1.0, 0.0, 0.0, 0.0, 0.0]
    - [top, [0.0, 0.0, -100.0], DYNAMIC, nothing, nothing,
       1.0, 0.0, 0.0, 0.0, 0.0]

tethers:
  headers: [name, start_point, end_point, n_segments, unit_damping, density]
  data:
    - [tether_static, ground_static, top, 2, test_mat]
    - [tether_winch, ground_winch, top, 2, test_mat]

winches:
  headers: [name, tether_idxs, winch_point]
  data:
    - [winch_b, [tether_winch], ground_winch]
"""
        yaml_path = joinpath(tmpdir, "multi.yaml")
        write(yaml_path, multi_yaml)
        sys, _ = load_authoring(
            yaml_path; name="init_stretched_length_multi", set=set)

        sys.tethers[:tether_static].init_stretched_length = 200.0
        place!(sys)

        ground_static = sys.points[:ground_static].pos_ENU
        @test norm(sys.points[:top].pos_ENU - ground_static) ≈ 200.0
        @test sys.points[:ground_static].pos_ENU ≈ KVec3(10, 0, 0)
        @test sys.points[:ground_winch].pos_ENU ≈ KVec3(-10, 0, 0)

        sys.tethers[:tether_winch].init_stretched_length = 100.0
        top_before = copy(sys.points[:top].pos_ENU)
        place!(sys)

        # top moves along the line from the mean anchor (the origin) through where
        # it was, until the two tethers' mean length is the mean target, 150 m.
        placed = copy(sys.points[:top].pos_ENU)
        @test normalize(placed) ≈ normalize(top_before)
        @test (norm(placed - ground_static) + norm(placed - KVec3(-10, 0, 0))) / 2 ≈ 150.0
        @test sys.points[:ground_winch].pos_ENU ≈ KVec3(-10, 0, 0)

        place!(sys)
        @test sys.points[:top].pos_ENU ≈ placed

        # Tethers that already have their lengths stay where they are.
        sys.tethers[:tether_static].init_stretched_length = norm(placed - ground_static)
        sys.tethers[:tether_winch].init_stretched_length = norm(placed - KVec3(-10, 0, 0))
        place!(sys)
        @test sys.points[:top].pos_ENU ≈ placed
    end

    # ================================================================
    # Test 7: init_stretched_length on a non-root tether is an error
    # ================================================================
    @testset "Error on non-root init_stretched_length" begin
        stacked_yaml = """
variables:
  test_mat:
    unit_damping: 0.0
    density: 724.0

points:
  headers: [name, pos_cad, type, wing_idx, transform_idx,
            extra_mass, body_frame_damping, world_frame_damping,
            area, drag_coeff]
  data:
    - [ground, [0.0, 0.0, 0.0], STATIC, nothing, nothing,
       0.0, 0.0, 0.0, 0.0, 0.0]
    - [mid, [0.0, 0.0, -100.0], DYNAMIC, nothing, nothing,
       1.0, 0.0, 0.0, 0.0, 0.0]
    - [top, [0.0, 0.0, -200.0], DYNAMIC, nothing, nothing,
       1.0, 0.0, 0.0, 0.0, 0.0]

tethers:
  headers: [name, start_point, end_point, n_segments, unit_damping,
            density, init_stretched_length]
  data:
    - [lower, ground, mid, 2, test_mat, 100.0]
    - [upper, mid, top, 2, test_mat, 100.0]

winches:
  headers: [name, tether_idxs, winch_point]
  data:
    - [winch_a, [lower], ground]
"""
        yaml_path = joinpath(tmpdir, "stacked.yaml")
        write(yaml_path, stacked_yaml)
        @test_throws ErrorException load_authoring(
            yaml_path; name="init_stretched_length_nonroot", set=set)
    end

    # ================================================================
    # Test 8: init_tether_force / init_stretch_frac derive len
    # ================================================================
    @testset "init force and stretch_frac" begin
        yaml_path = joinpath(tmpdir, "r2_force.yaml")
        write(yaml_path, INIT_LEN_YAML_ROUTE2)
        sys, _ = load_authoring(yaml_path;
            name="init_stretched_length_r2_force", set=set)
        place!(sys)

        sam = SymbolicAWEModel(set, sys)
        segment_idxs = sys.tethers[:main_tether].segments
        stretched = sum(run_value(sam, :segments, si, :len) for si in segment_idxs)
        k = run_value(sam, :segments, first(segment_idxs), :unit_stiffness)
        tether = sys.tethers[:main_tether]
        unstretched() =
            (place!(sys); sum(sys.segments[si].rest_length for si in segment_idxs))
        @test stretched ≈ 200.0

        # default: no force, no frac → len == stretched
        @test isnothing(tether.init_tether_force)
        @test isnothing(tether.init_stretch_frac)
        @test unstretched() ≈ stretched

        # stretch_frac → len = frac * stretched
        tether.init_stretch_frac = 0.8
        @test unstretched() ≈ 0.8 * stretched

        # stretch_frac > 1 → slack: len longer than stretched
        tether.init_stretch_frac = 1.1
        @test unstretched() ≈ 1.1 * stretched

        # non-positive stretch_frac errors
        tether.init_stretch_frac = 0.0
        @test_throws ErrorException place!(sys)

        # force and frac both given: placing refuses the tether
        tether.init_stretch_frac = 0.9
        tether.init_tether_force = 0.1 * k
        @test_throws ErrorException place!(sys)

        # force → the rest length the placed tether pulls that force at
        tether.init_stretch_frac = nothing
        @test k * (stretched / unstretched() - 1) ≈ 0.1k
    end

    # ================================================================
    # Test 12: set_unstretched_length! writes len and l0 and moves nothing
    # ================================================================
    @testset "set_unstretched_length! sets len without re-placing" begin
        yaml_path = joinpath(tmpdir, "r1_yaml.yaml")
        sys, _ = load_authoring(
            yaml_path; name="init_stretched_length_r1_yaml", set=set)
        place!(sys)

        sam = SymbolicAWEModel(set, sys)
        tether_len() = run_value(sam, :tethers, :main_tether, :len)
        point_pos_w() = [run_value(sam, :points, i, :pos_w) for i in eachindex(sys.points)]
        @test tether_len() ≈ 200.0
        placed_w = point_pos_w()
        placed_initial = [copy(point.pos_ENU) for point in sys.points]

        set_unstretched_length!(sam, :main_tether, 150.0)

        @test tether_len() ≈ 150.0
        @test run_value(sam, :segments, :s1, :rest_length) ≈ 75.0
        @test run_value(sam, :segments, :s2, :rest_length) ≈ 75.0
        @test all(pos ≈ was for (pos, was) in zip(point_pos_w(), placed_w))
        @test all(point.pos_ENU ≈ was
                  for (point, was) in zip(sys.points, placed_initial))
        # The stretched geometry is untouched, so the rope is now taut.
        @test sum(run_value(sam, :segments, idx, :len)
                  for idx in sys.tethers[:main_tether].segments) ≈ 200.0

        # `place!` re-places the structure, so it derives `len` afresh.
        place!(sys)
        @test run_value(SymbolicAWEModel(set, sys), :tethers, :main_tether, :len) ≈ 200.0

        @test_throws ErrorException set_unstretched_length!(sam, :main_tether, 0.0)
        @test_throws ErrorException set_unstretched_length!(sam, :main_tether, -1.0)
    end

    @testset "a tether without a winch steps" begin
        points = [Point(; name=:ground, pos_ENU=[0.0, 0.0, 0.0], fixed=true),
                  Point(; name=:middle, pos_ENU=[0.0, 0.0, -5.0], extra_mass=0.5),
                  Point(; name=:mass, pos_ENU=[0.0, 0.0, -10.0], extra_mass=1.0)]
        line(name, ends) = KiteGeometry.line_segment(name, ends, set;
            rest_length=5.0, diameter=0.01, unit_stiffness=1e4,
            model=SegmentSpring(; unit_damping=10.0))
        segments = [line(:s1, (:ground, :middle)), line(:s2, (:middle, :mass))]
        tethers = [Tether(; name=:line, segments=[:s1, :s2])]
        sys = system_definition("unwinched_tether", set; points, segments,
                                tethers)
        sam = SymbolicAWEModel(set, sys)
        init!(sam; prn=false)
        next_step!(sam; dt=0.01, vsm_interval=0)
        @test run_value(sam, :segments, :s1, :rest_length) ≈ 5.0
        @test run_value(sam, :tethers, :line, :len) ≈ 10.0
    end

end
nothing
