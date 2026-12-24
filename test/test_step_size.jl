# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

include("saddle_setup.jl")

@testset "step size of Rodas5P" begin
    gust(t) = [10 + 3sin(2π * t), 2sin(5t), 0.0]
    for wind in (nothing, gust)
        # stiff springs: with the soft ones, the steps are as long as the time between the stops
        model = load_model(data; dyneema = true, solver = "rodas5p_schur", tolerance = 1e-5)
        prob = build_problem(model)
        resumed = simulate(model, prob; wind)
        continued = simulate(model, prob; wind, resume_dt_after_tstop = false)
        @test resumed.stats.naccept < continued.stats.naccept
        @test resumed.u[end] ≈ continued.u[end] atol = 1e-3
        # the I controller, the default for Rodas5P, against the PI controller of OrdinaryDiffEq
        pi_control = simulate(model, prob; wind, controller = nothing)
        @test resumed.stats.naccept < pi_control.stats.naccept
        @test resumed.u[end] ≈ pi_control.u[end] atol = 1e-3
    end
end
nothing
