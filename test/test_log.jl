# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

include("saddle_setup.jl")

@testset "log" begin
    model = load_model(data; prestretch = true)
    sol = simulate(model; saveat = sample_times(model))
    log = mktempdir() do path
        save_log(model, sol, "test"; path)
        SymbolicAWEModels2.KiteUtils.load_log("test"; path)
    end
    @test log.syslog.time == sol.t ≈ 0:0.05:5
    for i in (1, 5)  # a fixed and a free node
        state = log.syslog[end]
        @test [state.X[i], state.Y[i], state.Z[i]] ≈ final_position(model, sol, i) rtol = 1e-6
    end
    n = length(sol.u[1]) ÷ 2
    @test log.syslog[2].VX[5] ≈ sol.u[2][n+1] rtol = 1e-6
    @test log.metadata["fixed"] == join(findall(==(0), model.mesh.free), " ")
    @test length(split(log.metadata["springs"], ";")) == length(model.mesh.springs)
end
nothing
