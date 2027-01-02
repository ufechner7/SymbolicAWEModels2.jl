# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))
using LinearAlgebra: norm

"""A weight on a line of three segments with the `rest_lengths`, and a short segment from the weight to a second one.
The line is a tether, or without `tether` only segments."""
function line_model(; solver = "FBDF", tether = true, rest_lengths = (10.0, 10.0, 10.0), tol = 1e-8, more...)
    set = Settings()
    set.solver, set.abs_tol, set.rel_tol, set.g_earth = solver, tol, tol, 9.81
    set.v_wind, set.upwind_dir, set.profile_law, set.cd_tether = 5.0, -90.0, 0, 0.958
    set.rho_0, set.temp_ref, set.height_gnd, set.rho_tether = 1.225, 15.0, 0.0, 724.0
    points = [Point(; name = :top, pos_ENU = [0.0, 0, 100], fixed = true), Point(; name = :p1, pos_ENU = [0.0, 0, 90]),
              Point(; name = :p2, pos_ENU = [0.0, 0, 80]),
              Point(; name = :weight, pos_ENU = [0.0, 0, 70], extra_mass = 2.0),
              Point(; name = :lamp, pos_ENU = [0.0, 0, 68], extra_mass = 0.5)]
    line(name, ends, rest_length) = KiteGeometry.line_segment(name, ends, set; rest_length, diameter = 0.01,
        unit_stiffness = 5000.0, density = 724.0, model = SegmentSpring(; unit_damping = 100.0))
    segments = [line(:s1, (:top, :p1), rest_lengths[1]), line(:s2, (:p1, :p2), rest_lengths[2]),
                line(:s3, (:p2, :weight), rest_lengths[3]), line(:cable, (:weight, :lamp), 2.0)]
    tethers = tether ? [Tether(; name = :line, segments = [:s1, :s2, :s3])] : Tether[]
    return SymbolicAWEModel(set, system_definition("line", set; points, segments, tethers, more...))
end

"""The model `sam` with other `tethers`."""
function system_with(sam, tethers)
    definition = copy(sam.definition)
    append!(empty!(definition.tethers), tethers)
    return SymbolicAWEModel(sam.set, definition)
end

steps!(sam, n; dt = 0.05) = foreach(_ -> next_step!(sam; dt), 1:n)

@testset "a tether is the same as its segments, $solver" for solver in ("FBDF", "rodas5p_schur", "dnordsieckbdf_schur")
    tether, separate = line_model(; solver), line_model(; solver, tether = false)
    init!(tether; prn = false)
    init!(separate; prn = false)
    for len in (30.0, 27.0, 33.0)
        set_run_value!(tether, :tethers, :line, :len, len)
        foreach(s -> set_run_value!(separate, :segments, s, :rest_length, len / 3), (:s1, :s2, :s3))
        @test tether.integrator.p == separate.integrator.p
        @test run_value(tether, :points, :p1, :total_mass) == run_value(separate, :points, :p1, :total_mass)
        steps!(tether, 20)
        steps!(separate, 20)
        @test tether.integrator.u == separate.integrator.u
        @test run_value(tether, :tethers, :line, :len) == len
        @test run_value(tether, :segments, :s2, :rest_length) ≈ len / 3
        @test run_value(tether, :segments, :s1, :force) == run_value(separate, :segments, :s1, :force)
    end
    # the parameters of the integrator are those of a new kernel with this length
    init!(tether; prn = false)
    @test tether.integrator.p == separate.integrator.p
end

@testset "the Jacobian with a tether" begin
    sam = line_model()
    test_init!(sam)
    set_unstretched_length!(sam, :line, 28.0)
    test_init!(sam)
end

@testset "the segments share the length equally" begin
    sam = line_model(; rest_lengths = (4.0, 8.0, 18.0))
    @test unstretched_length(sam) ≈ [30.0]
    @test [run_value(sam, :segments, s, :rest_length) for s in (:s1, :s2, :s3, :cable)] ≈ [10.0, 10.0, 10.0, 2.0]
end

@testset "the length outlasts init!" begin
    sam = line_model()
    set_unstretched_length!(sam, :line, 24.0)  # before init!
    @test run_value(sam, :segments, :s1, :rest_length) ≈ 8.0
    @test sam.definition.segments[:s1].rest_length == 10.0
    init!(sam; prn = false)
    @test unstretched_length(sam) == [24.0]
    set_unstretched_length!(sam, 1, 27.0)
    init!(sam; prn = false)
    @test unstretched_length(sam) == [27.0]
    @test tether_length(sam) ≈ [30.0]
    @test run_value(sam, :tethers, :line, :stretched_len) ≈ 30.0
    steps!(sam, 100)
    @test 27.0 < only(tether_length(sam)) < 28.0
end

@testset "a length belongs to the name of the tether" begin
    sam = system_with(line_model(), [Tether(; name = :first, segments = [1]), Tether(; name = :second, segments = [2, 3])])
    set_unstretched_length!(sam, :first, 9.0)
    init!(sam; prn = false)
    @test unstretched_length(sam) == [9.0, 20.0]
    deleteat!(sam.definition.tethers, 1)
    init!(sam; prn = false)
    @test unstretched_length(sam) == [20.0]
end

@testset "the parameters of a long tether are collected in linear time" begin
    # not with a clock: all segments use the same index, and it is there only while they are collected
    sam = line_model()
    expected = [ComposableAWEModels.segment_constants(sam, k) for k in 1:4]
    ComposableAWEModels.with_tether_index(sam) do
        @test sam.tether_index !== nothing
        @test [ComposableAWEModels.segment_constants(sam, k) for k in 1:4] == expected
    end
    @test sam.tether_index === nothing
    init!(sam; prn = false)
    @test sam.tether_index === nothing
end

@testset "what is not possible with a tether is an error" begin
    set_len!(sam, value) = set_run_value!(sam, :tethers, :line, :len, value)
    sam = line_model()
    for value in (0.0, -1.0, NaN, Inf)
        @test_throws "positive" set_len!(sam, value)
    end
    init!(sam; prn = false)
    before = copy(sam.integrator.p)
    @test_throws "positive" set_len!(sam, 0.0)
    @test_throws "follows from its tether" set_run_value!(sam, :segments, :s1, :rest_length, 9.0)
    @test_throws "follows from the rest" set_run_value!(sam, :tethers, :line, :stretched_len, 9.0)
    @test_throws "no quantity" run_value(sam, :tethers, :line, :colour)
    @test sam.integrator.p == before
    set_run_value!(sam, :segments, :cable, :rest_length, 1.9)  # not in the tether

    with_tethers(segments...) = system_with(sam, [Tether(; name = Symbol(:t, i), segments = Int[s...])
                                                  for (i, s) in enumerate(segments)])
    @test_throws "segment s3: it can only be once" with_tethers((1, 2, 3), (3,))
    @test_throws "segment s1: it can only be once" with_tethers((1, 1))
    @test_throws "at least one segment" with_tethers(())
    pulleys = [Pulley(; name = :pulley, segments = (:s3, :cable), model = PulleyModel(; type = "DYNAMIC"))]
    @test_throws "segment s3: it can only be once" line_model(; pulleys)
end

@testset "tethers from YAML, with body_frame_damping" begin
    set = Settings()
    file = joinpath(mktempdir(), "tether.yaml")
    write(file, """
        points:
          headers: [name, pos_cad, type, extra_mass]
          data:
            - [ground, [0.0, 0.0, 0.0], STATIC, 0.0]
            - [kite, [0.0, 0.0, 60.0], DYNAMIC, 1.0]
        tethers:
          headers: [name, start_point, end_point, n_segments, diameter_mm, density, body_frame_damping]
          data:
            - [main, ground, kite, 3, 4.0, 724.0, 0.5]
        """)
    definition, transforms = load_authoring(file; set)
    @test definition.tethers[:main].model.body_frame_damping == 0.5
    @test_throws "belongs to no wing" SymbolicAWEModel(set, definition; transforms)
    definition.tethers[:main].model.body_frame_damping = 0.0
    sam = SymbolicAWEModel(set, definition; transforms)
    @test unstretched_length(sam) ≈ [60.0]
    @test length(sam.definition.segments) == 3
end

@testset "SysState and Logger" begin
    allocated(state, sam) = @allocated update_sys_state!(state, sam)
    sam = line_model()
    init!(sam; prn = false)
    logger, state = Logger(sam, 3; precision = Float64), SysState(sam; precision = Float64)
    @test state.l_tether == [30.0]
    log!(logger, state)
    for len in (29.0, 28.0)
        set_unstretched_length!(sam, :line, len)
        next_step!(sam; dt = 0.05)
        update_sys_state!(state, sam)
        @test state.l_tether == [len]
        @test state.spring_force[1] == run_value(sam, :segments, :s1, :force)
        log!(logger, state)
    end
    bytes = allocated(state, sam)
    bytes = allocated(state, sam)  # the first call can compile
    @test bytes == 0
    @test_throws "tethers" update_sys_state!(SysState(line_model(; tether = false)), sam)
    path = mktempdir()
    save_log(logger, "tether"; path)
    @test [only(state.l_tether) for state in load_log("tether"; path).syslog] == [30.0, 29.0, 28.0]
end
nothing
