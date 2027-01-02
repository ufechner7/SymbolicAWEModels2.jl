# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

include("saddle_setup.jl")
using ComposableAWEModels: SciMLBase, keep_stored_zeros!, step_options

"""The accepted steps and the final state of Rodas5P, with other `options` for the step size than those of `init!`."""
function steps_and_state(; options...)
    # stiff springs: with the soft ones, the steps are as long as the time between the stops
    sam, n_steps = build_saddle(mesh_file(4); dyneema = true, solver = "rodas5p_schur", tolerance = 1e-5)
    if !isempty(options)
        (; alg, sol) = sam.integrator
        sam.integrator = SciMLBase.init(sol.prob, alg; step_options(alg)..., abstol = 1e-5, reltol = 1e-5,
                                        save_everystep = false, options...)
        keep_stored_zeros!(sam.integrator.cache)
    end
    fly!(sam, n_steps)
    return sam.integrator.stats.naccept, copy(sam.integrator.u)
end

@testset "step size of Rodas5P, wind $speed m/s" for speed in (0.0, 10.0)
    global v_wind = speed
    steps, state = steps_and_state()
    # goes on with the step size from before a stop; and has an I controller, against the PI controller of OrdinaryDiffEq
    for options in ((; resume_dt_after_tstop = false), (; controller = nothing))
        other_steps, other_state = steps_and_state(; options...)
        @test steps < other_steps
        @test state ≈ other_state atol = 1e-3
    end
end
nothing
