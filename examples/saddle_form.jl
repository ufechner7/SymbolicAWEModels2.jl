# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The saddle form: a net of point masses and springs with a fixed, saddle-shaped boundary, relaxed
# to its equilibrium from a flat start.
#
#     bin/run_julia examples/saddle_form.jl [file.yaml] [fbdf|rodas5p][_schur] [bench]
#
# The default mesh file and solver are those selected in the menu, stored in data/gui.yml.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using Timers
tic()
using SymbolicAWEModels2
include("gui_settings.jl")

data = joinpath(dirname(@__DIR__), "data", "saddle_form")
file = get(() -> joinpath(data, "saddle_gridsize$(gui_setting("grid")).yaml"), ARGS, 1)
solver = get(() -> gui_setting("solver"), ARGS, 2)
bench = get(ARGS, 3, "") == "bench"

build_time = @elapsed begin
    model = load_model(data; file, solver, bench)
    prob = build_problem(model)
end
first_time = @elapsed sol = simulate(model, prob)
best_time = minimum(@elapsed(simulate(model, prob)) for _ in 1:20)

report(model, sol)
println("build $(round(build_time; digits = 2)) s, first run $(round(first_time; digits = 2)) s, ",
        "best of 20 runs $(round(1e3best_time; digits = 2)) ms, ",
        "$(round(1e6best_time / sol.stats.naccept; digits = 1)) µs per step")
toc()
nothing