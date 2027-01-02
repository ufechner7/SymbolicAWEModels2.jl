# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

include("saddle_setup.jl")
using ComposableAWEModels: write_log

# as examples/saddle_form.jl writes it
@testset "log" begin
    sam, n_steps = build_saddle(mesh_file(4); prestretch = true)
    (; points, segments) = sam.definition
    logger, state = new_log(sam, n_steps)
    fly_and_log!(sam, (logger, state), n_steps)
    log = mktempdir() do path
        write_log(joinpath(path, "test.arrow"), (0:n_steps) ./ sam.set.sample_freq, logged_states(logger);
                  name = "test", solver = "fbdf", springs = [segment.points for segment in segments],
                  fixed = [point.fixed for point in points])
        load_log("test"; path)
    end
    @test log.syslog.time ≈ 0:0.05:5
    first_state, last_state = log.syslog[1], log.syslog[end]
    for i in (1, 5)  # a fixed and a free node
        @test [first_state.X[i], first_state.Y[i], first_state.Z[i]] ≈ points[i].pos_ENU rtol = 1e-6
        @test [last_state.X[i], last_state.Y[i], last_state.Z[i]] ≈ run_value(sam, :points, i, :pos_w) rtol = 1e-6
        @test [last_state.VX[i], last_state.VY[i], last_state.VZ[i]] ≈ run_value(sam, :points, i, :vel_w) rtol = 1e-6
    end
    @test log.metadata["fixed"] == join(findall(point -> point.fixed, points), " ")
    @test length(split(log.metadata["springs"], ";")) == length(segments)
end
nothing
