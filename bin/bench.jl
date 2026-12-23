# SPDX-FileCopyrightText: 2026 Uwe Fechner
# SPDX-License-Identifier: MIT

# One case of bin/bench, as a row of its table: julia --project bin/bench.jl grid solver repeats problem

using SymbolicAWEModels2

function run_case(grid, solver, repeats, problem)
    data = joinpath(dirname(@__DIR__), "data", "saddle_form")
    file = joinpath(data, "saddle_gridsize$grid.yaml")
    setup = @elapsed begin
        model = load_model(data; file, solver, bench = problem == "bench")
        prob = build_problem(model)
    end
    first_run = @elapsed sol = simulate(model, prob)
    best = minimum(@elapsed(simulate(model, prob)) for _ in 1:repeats)
    steps = sol.stats.naccept
    row = (grid, length(prob.u0), solver, steps, sol.stats.nreject, round(setup; digits = 2),
           round(first_run; digits = 2), round(setup + first_run; digits = 2),
           round(1e3best; digits = 2), round(1e6best / steps; digits = 1))
    println("| ", join(row, " | "), " |")
end

run_case(ARGS[1], ARGS[2], parse(Int, ARGS[3]), ARGS[4])
