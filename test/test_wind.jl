# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

include("saddle_setup.jl")

@testset "wind" begin
    @test SymbolicAWEModels2.wind_times(0.1, 0.02) == [0.02, 0.04, 0.06, 0.08]
    @test SymbolicAWEModels2.merge_times([0.05, 0.1], [0.02, 0.1 + 1e-15]) == [0.02, 0.05, 0.1]
    gust(t) = [10 + 3sin(2π * t), 2sin(5t), 0.0]
    model = load_model(data; prestretch = true, solver = "rodas5p_schur", tolerance = 1e-6)
    prob = build_problem(model)
    calm = simulate(model, prob; saveat = sample_times(model))
    windy = simulate(model, prob; saveat = sample_times(model), wind = gust)
    @test windy.t == calm.t
    @test maximum(abs, windy.u[end] - calm.u[end]) > 1e-3
    # a problem can be used again: the wind of the last run is gone
    @test simulate(model, prob).u[end] == calm.u[end]
    # a constant wind is the same as one that is set before the start and never changes
    constant = simulate(model, prob; wind = _ -> [10, 0, 0])
    once = simulate(model, prob; wind = _ -> [10, 0, 0], wind_interval = 10)
    @test constant.u[end] ≈ once.u[end] atol = 1e-5
    fbdf = load_model(data; prestretch = true, solver = "fbdf", tolerance = 1e-6)
    @test simulate(fbdf; wind = gust).u[end] ≈ windy.u[end] atol = 1e-4
    implicit = load_model(data; prestretch = true, solver = "dnordsieckbdf_schur", tolerance = 1e-7)
    @test simulate(implicit; wind = gust).u[end] ≈ windy.u[end] atol = 1e-4
    @test_throws "air drag" simulate(load_model(data; bench = true); wind = gust)
    @test_throws "three components" simulate(model, prob; wind = _ -> [1.0, 2.0])
    @test_throws "wind_interval" simulate(model, prob; wind = gust, wind_interval = 0)
end
nothing
