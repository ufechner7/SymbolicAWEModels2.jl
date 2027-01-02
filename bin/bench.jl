# SPDX-FileCopyrightText: 2026 Uwe Fechner
# SPDX-License-Identifier: MIT

# One case of bin/bench, as a row of its table: julia --project bin/bench.jl grid solver repeats problem

using ComposableAWEModels
include("../examples/saddle_model.jl")
include("../examples/step_saddle.jl")

const v_wind = 0.0  # for saddle_model.jl and step_saddle.jl

"""Simulate `sam`. With the problem `bench` in a single step of 5 s, without stops at the samples."""
run_saddle!(sam, n_steps, problem) =
    problem == "bench" ? next_step!(sam; dt = n_steps / sam.set.sample_freq) : fly!(sam, n_steps)

function run_case(grid, solver, repeats, problem)
    set_data_path(joinpath(dirname(@__DIR__), "data", "saddle_form"))
    file = joinpath(get_data_path(), "saddle_gridsize$grid.yaml")
    build() = build_saddle(file; solver, bench = problem == "bench")
    setup = @elapsed((sam, n_steps) = build())
    first_run = @elapsed run_saddle!(sam, n_steps, problem)
    # each run from the start, with a new model, which is not timed
    best = minimum((model = first(build()); @elapsed run_saddle!(model, n_steps, problem)) for _ in 1:repeats)
    stats = sam.integrator.stats
    row = (grid, length(sam.integrator.u), solver, stats.naccept, stats.nreject, round(setup; digits = 2),
           round(first_run; digits = 2), round(setup + first_run; digits = 2),
           round(1e3best; digits = 2), round(1e6best / stats.naccept; digits = 1))
    println("| ", join(row, " | "), " |")
end

run_case(ARGS[1], ARGS[2], parse(Int, ARGS[3]), ARGS[4])
