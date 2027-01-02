# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# `update_from_sysstate!`: a run must come back from a log as it was, and go on from there.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using KiteUtils: KiteUtils
using LinearAlgebra, ComposableAWEModels, Test

@isdefined(vsm_kite_model) || include(joinpath(dirname(@__DIR__), "examples", "vsm_kite_model.jl"))

const TOL = 1e-7

"""A new run of the kite `kind` with `ContinuousAero`, with its winches braked or not."""
function kite_run(kind; brake)
    set_data_path(joinpath(@__DIR__, "data", kind == "v3" ? "v3_kite" : "2plate_kite"))
    (; set, definition, transforms, vsm_set, aero) = vsm_kite_model(ComposableAWEModels, kind)
    set.solver, set.abs_tol, set.rel_tol = "dnordsieckbdf_schur", TOL, TOL
    foreach(winch -> winch.model.brake = brake, definition.winches)
    sam = SymbolicAWEModel(set, definition; transforms, vsm_set, aero)
    init!(sam; prn = false)
    return sam
end

"""A new run of a weight on two tethers of one winch and one tether of another one, and a rope over a pulley below it."""
function rope_run(; brake)
    set = Settings()
    set.solver, set.abs_tol, set.rel_tol = "dnordsieckbdf_schur", TOL / 100, TOL / 100
    set.v_wind, set.upwind_dir, set.profile_law, set.cd_tether, set.g_earth = 5.0, -90.0, 0, 0.958, 9.81
    set.rho_0, set.temp_ref, set.height_gnd, set.rho_tether = 1.225, 15.0, 0.0, 724.0
    set.drum_radius, set.gear_ratio, set.inertia_total, set.f_coulomb, set.c_vf = 0.1, 2.0, 0.05, 20.0, 3.0
    free(name, pos_ENU, extra_mass) =
        Point(; name, pos_ENU, extra_mass, model = PointModel(; world_frame_damping = 0.2, area = 0.01, drag_coeff = 1.0))
    points = [Point(; name = :drum, pos_ENU = [0.0, 0, 100], fixed = true),
              Point(; name = :side, pos_ENU = [30.0, 0, 90], fixed = true), free(:middle, [0.0, 0.5, 85], 0.1),
              free(:weight, [0.0, 0, 70], 5.0), free(:left, [-0.5, 0, 68], 1.0), free(:right, [0.5, 0, 68], 1.2)]
    line(name, a, b) = KiteGeometry.line_segment(name, (a, b), set; diameter = 0.006, unit_stiffness = 20000.0,
                                                 density = 724.0, model = SegmentSpring(; unit_damping = 400.0))
    segments = [line(:s1, :drum, :middle), line(:s2, :middle, :weight), line(:u1, :drum, :weight), line(:t1, :side, :weight),
                line(:left_rope, :weight, :left), line(:right_rope, :weight, :right)]
    model = PulleyModel(; type = "DYNAMIC", brake)
    pulleys = [Pulley(; name = :pulley, segments = (:left_rope, :right_rope), model)]
    tethers = [Tether(; name = :long, segments = [:s1, :s2]), Tether(; name = :short, segments = [:u1]),
               Tether(; name = :aside, segments = [:t1])]
    winches = [Winch(; name, tethers, winch_point, model = WinchModel(; brake, init_vel = 0.3))
               for (name, tethers, winch_point) in ((:first, [:long, :short], :drum), (:second, [:aside], :side))]
    sam = SymbolicAWEModel(set, system_definition("ropes", set; points, segments, pulleys, tethers, winches))
    init!(sam; prn = false)
    return sam
end

const RUNS = [name * (brake == 1 ? ", braked" : "") => (() -> build(brake)) for (name, build) in (
                  "2 plates" => brake -> kite_run("2plate"; brake), "V3" => brake -> kite_run("v3"; brake),
                  "ropes" => brake -> rope_run(; brake)) for brake in (0.0, 1.0)]

steps!(sam, n) = foreach(_ -> next_step!(sam; dt = 0.05, set_values = 0.9 * calc_steady_torque(sam)), 1:n)

"""The values of `sam` that `update_from_sysstate!` sets, but for the circulation."""
function own_state(sam)
    quantities = (points = (:pos_w, :vel_w), tethers = (:len,), pulleys = (:len, :vel), winches = (:vel, :set_value),
                  spanwise_stations = (:twist,))
    return [run_value(sam, collection, i, quantity) for (collection, names) in pairs(quantities)
            for i in eachindex(getproperty(sam.definition, collection)) for quantity in names]
end
circulation(sam) = reduce(vcat, [mode.gamma for mode in sam.aero if mode isa ContinuousAero]; init = Float64[])
tensions(sam) = [run_value(sam, :segments, k, :force) for k in eachindex(sam.definition.segments)]
positions(sam) = stack(i -> run_value(sam, :points, i, :pos_w), eachindex(sam.definition.points))

"""`state` after a round trip through a file."""
function logged(sam, state)
    path = mktempdir()
    logger = Logger(sam, 1; precision = Float64)
    log!(logger, state)
    save_log(logger, "state", false; path)
    return only(load_log("state"; path).syslog)
end

@testset "resume from a log: $name" for (name, build) in RUNS
    sam = build()
    steps!(sam, 5)
    before, forces, gamma = own_state(sam), tensions(sam), copy(circulation(sam))
    state = logged(sam, SysState(sam; precision = Float64))
    # change everything
    steps!(sam, 3)
    foreach(s -> set_run_value!(sam, :spanwise_stations, s, :twist, 0.1), eachindex(sam.definition.spanwise_stations))
    @test own_state(sam) != before
    time = sam.integrator.t
    @test update_from_sysstate!(sam, state) === nothing
    @test own_state(sam) == before
    @test tensions(sam) ≈ forces rtol = 1e-12
    @test circulation(sam) ≈ gamma rtol = 1e-5
    @test sam.integrator.t == time

    # a run that was never interrupted, and one that starts from the state
    uninterrupted, resumed = build(), build()
    steps!(uninterrupted, 5)
    update_from_sysstate!(resumed, state)
    @test own_state(resumed) == before
    # an `init!` keeps the state, also a second one
    started = build()
    update_from_sysstate!(started, state)
    for _ in 1:2
        init!(started; prn = false)
        @test own_state(started) == before
        @test tensions(started) ≈ forces rtol = 1e-12
        @test circulation(started) ≈ gamma rtol = 1e-5
        @test started.integrator.t == 0
    end
    foreach(model -> steps!(model, 10), (uninterrupted, resumed, started))
    # the solve of the circulation can stop an iteration earlier or later, which makes 1e-5 m for the V3 kite
    @test positions(started) ≈ positions(resumed) atol = 1e-4 norm = maximum
    @test positions(resumed) ≈ positions(uninterrupted) atol = 1e-4 norm = maximum
    lengths(model) = [run_value(model, :tethers, i, :len) for i in eachindex(model.definition.tethers)]
    @test lengths(resumed) ≈ lengths(uninterrupted) atol = 1e-4 norm = maximum

    # the speed with which a braked rope moves on is part of the state
    if endswith(name, "braked")
        for model in (uninterrupted, resumed), (collection, row) in ((:pulleys, model.definition.pulleys),
                                                                    (:winches, model.definition.winches)), i in eachindex(row)
            set_run_value!(model, collection, i, :brake, false)
        end
        foreach(model -> steps!(model, 2), (uninterrupted, resumed))
        @test lengths(resumed) ≈ lengths(uninterrupted) atol = 1e-4 norm = maximum
    end
end

"""The states of a log file like the one of `sam` now, but without the `missing_columns`."""
function log_without(sam, missing_columns)
    path = mktempdir()
    logger = Logger(sam, 1; precision = Float64)
    log!(logger, SysState(sam; precision = Float64))
    save_log(logger, "all", false; path)
    (; colmeta, metadata) = load_log("all"; path)
    table = load_log("all"; path, debug = true)
    columns = filter(name -> !(name in missing_columns), propertynames(table))
    KiteUtils.Arrow.write(joinpath(path, "some.arrow"), NamedTuple(name => getproperty(table, name) for name in columns);
                          colmetadata = colmeta, metadata = merge(metadata, KiteUtils.log_metadata()))
    return load_log("some"; path).syslog
end

@testset "the logs of old versions of KiteUtils.jl are refused" begin
    sam = rope_run(; brake = 0.0)
    steps!(sam, 2)
    # what is missing before version 0.12.2, and then also what `load_log` fills with zeros: only the segments show it
    new_columns = (:spring_force, :gamma_distribution)
    for missing_columns in (new_columns, (new_columns..., :VX, :VY, :VZ, :pulley_vel, :set_torque))
        state = only(log_without(sam, missing_columns))
        steps!(sam, 1)
        before = own_state(sam)
        @test_throws "0 segments, but the model 6" update_from_sysstate!(sam, state)
        @test own_state(sam) == before
    end
end

@testset "after a step, init! starts anew" begin
    sam = rope_run(; brake = 0.0)
    steps!(sam, 5)
    state = SysState(sam; precision = Float64)
    update_from_sysstate!(sam, state)
    steps!(sam, 1)
    init!(sam; prn = false)
    @test run_value(sam, :pulleys, 1, :vel) == 0
    @test run_value(sam, :winches, 1, :vel) == 0.3  # its init_vel
    @test run_value(sam, :winches, 1, :set_value) == 0
    update_from_sysstate!(sam, state)
    empty!(sam.definition.pulleys)
    @test_throws "number of pulleys or winches has changed" init!(sam; prn = false)
end

@testset "a Float32 state" begin
    sam = last(RUNS[1])()
    steps!(sam, 5)
    before = positions(sam)
    state = SysState(sam)
    steps!(sam, 1)
    update_from_sysstate!(sam, state)
    @test positions(sam) ≈ before atol = 1e-5 norm = maximum
end

@testset "an error changes nothing" begin
    ropes, kite = rope_run(; brake = 0.0), kite_run("2plate"; brake = 0.0)
    function refused(sam, message, change!)
        steps!(sam, 1)
        state = SysState(sam; precision = Float64)
        steps!(sam, 1)
        before, gamma, u = own_state(sam), copy(circulation(sam)), copy(sam.integrator.u)
        change!(state)
        @test_throws message update_from_sysstate!(sam, state)
        @test own_state(sam) == before && circulation(sam) == gamma && sam.integrator.u == u && !sam.state_changed
    end
    refused(ropes, "drum is at", state -> state.Z[1] += 0.01)
    refused(ropes, "point right has", state -> state.X[6] = NaN)
    refused(ropes, "point right has", state -> state.VZ[6] = Inf)
    for column in (:l_tether, :pulley_len, :pulley_vel, :v_reelout, :set_torque)
        refused(ropes, "$column has a value", state -> getproperty(state, column)[end] = NaN)
    end
    refused(ropes, "tether aside", state -> state.l_tether[3] = -1)
    refused(ropes, "length of the rope", state -> state.pulley_len[1] = 100)
    refused(kite, "gamma_distribution has a value", state -> state.gamma_distribution[end] = NaN)
    refused(kite, "twist_angles has a value", state -> state.twist_angles[end] = NaN)
    @test_throws "positions, but the model" update_from_sysstate!(ropes, SysState(kite.definition.points |> length))
    @test_throws "panels, but the model 0" update_from_sysstate!(ropes, SysState(kite))

    model = SymbolicAWEModel(ropes.set, ropes.definition)
    @test_throws "call init! first" update_from_sysstate!(model, SysState(ropes))
end
nothing
