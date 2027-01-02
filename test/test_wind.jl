# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

include("saddle_setup.jl")

"""The state after the simulation with a gusty wind of the mean speed `speed`."""
function blown(speed; options...)
    global v_wind = speed
    return copy(simulated(; prestretch = true, options...).integrator.u)
end

@testset "gusty wind" begin
    precise = (; solver = "rodas5p_schur", tolerance = 1e-6)
    windy = blown(10.0; precise...)
    @test maximum(abs, windy - blown(0.0; precise...)) > 1e-3
    # the multistep methods must not restart when the wind changes
    @test blown(10.0; solver = "fbdf", tolerance = 1e-6) ≈ windy atol = 1e-4
    @test blown(10.0; solver = "dnordsieckbdf_schur", tolerance = 1e-7) ≈ windy atol = 1e-4
end

@testset "the wind of the settings acts from the next step" begin
    global v_wind = 10.0
    # the wind at `init!`: without any, only next_step! can set it
    states = map(([0.0, 0, 0], [10.0, 0, 0])) do start_wind
        sam, _ = saddle_model(mesh_file(4); prestretch = true, solver = "rodas5p_schur", tolerance = 1e-7)
        sam.set.wind_vec = start_wind
        init!(sam; prn = false)
        @test ComposableAWEModels.wind_values(sam.integrator.p) == start_wind
        sam.set.wind_vec = [10.0, 0, 0]
        next_step!(sam; dt = 1.0)
        copy(sam.integrator.u)
    end
    @test first(states) ≈ last(states) atol = 1e-6
end
nothing
