# SPDX-FileCopyrightText: 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_tether_winch.jl - Winch dynamics tests
#
# Copied from SymbolicAWEModels.jl. Changed: the name of the package, and the setup writes only the settings. So far only
# test 8, of a tether without a winch: the other tests need a winch.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test
using SymbolicAWEModels2
using SymbolicAWEModels2.KiteGeometry: Transform

const WINCH_TEST_SETTINGS = """
system:
    log_file: "data/winch_test"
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
    e_tether: 1000.0
    rel_damping: 0.001
    d_tether: 1.0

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

@testset "Winch Tests" begin
    tmpdir = mktempdir()
    write(joinpath(tmpdir, "settings.yaml"), WINCH_TEST_SETTINGS)
    write(joinpath(tmpdir, "system.yaml"), "system:\n  sim_settings: settings.yaml\n")
    set_data_path(tmpdir)
    set = Settings("system.yaml")

    @testset "Tether without winch" begin
        points = [
            Point(; name=:top, pos_ENU=[0.0, 0.0, -50.0],
                  extra_mass=5.0),
            Point(; name=:bot, pos_ENU=[0.0, 0.0, 0.0], fixed=true),
        ]
        segments = [
            KiteGeometry.line_segment(:seg, (:top, :bot), set;
                rest_length=50.0, diameter=0.001, unit_stiffness=50000.0,
                model=SegmentSpring(; unit_damping=500.0))
        ]
        tethers = [Tether(; name=:free_tether, segments=[:seg],
                          init_stretched_length=50.0)]
        transforms = [
            Transform(; name=:tf, elevation=deg2rad(-80.0), azimuth=0.0, heading=0.0,
                base_pos=[0, 0, 0], base_point=2, rot_point=[1 => 1.0])
        ]

        # No winches — should build fine
        sys3 = system_definition("no_winch", set;
            points, segments, tethers)

        @test length(sys3.winches) == 0
        @test length(sys3.tethers) == 1
        teth = sys3.tethers[:free_tether]
        @test teth.start_point ==
            KiteGeometry.row_index(sys3.points, :top)
        @test teth.end_point ==
            KiteGeometry.row_index(sys3.points, :bot)

        sam3 = SymbolicAWEModel(set, sys3; transforms)
        test_init!(sam3)

        # Settle under gravity. k = unit_stiffness/l0 = 1000 N/m against 5 kg
        # damped by c = unit_damping/l0 = 10 Ns/m, so the transient decays with
        # a 1 s envelope over a 0.45 s period. 5 s leaves under a percent of it,
        # and FBDF picks its own substeps, so dt only has to resolve the period.
        for _ in 1:250
            next_step!(sam3; dt=0.02, vsm_interval=0)
        end

        # Should reach equilibrium (not diverge)
        top_z = run_value(sam3, :points, :top, :pos_w)[3]
        @test isfinite(top_z)
        @test top_z < -49.0  # stretched slightly by gravity

        # Its length is a parameter, so retrimming it mid-run takes effect on
        # the next step, with no reinit! to push the change onto the problem.
        set_run_value!(sam3, :tethers, :free_tether, :len, 48.0)
        for _ in 1:250
            next_step!(sam3; dt=0.02, vsm_interval=0)
        end
        @test run_value(sam3, :segments, :seg, :rest_length) ≈ 48.0 rtol=1e-6
        @test run_value(sam3, :points, :top, :pos_w)[3] > top_z
    end
end
nothing
