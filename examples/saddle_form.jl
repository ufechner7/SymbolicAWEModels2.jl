# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The saddle form: a net of point masses and springs with a fixed, saddle-shaped boundary, relaxed
# to its equilibrium from a flat start.
#
#     bin/run_julia examples/saddle_form.jl [file.yaml] [fbdf|rodas5p|dnordsieckbdf][_schur] [bench]
#
# The default mesh file and solver are those selected in the menu, stored in data/gui.yml. The
# setting prestretch there replaces that of the mesh file, and tolerance both tolerances of
# settings.yaml. With dyneema, the springs are those of dyneema.yaml, always pre-stretched.
# With bench, prestretch is always true, the tolerance 1e-6, and dyneema is ignored.
# With a v_wind that is not 0, a gusty wind blows, see wind.jl, which changes every wind_interval seconds;
# not with bench.
# The setting runs is the number of runs, including the first, which also compiles. With more than
# one, the best time is reported too. These times include logging in
# memory, the states at each sample, but not writing the file.
# A log in the format of KiteUtils.jl is saved to output/saddle_form.arrow, for plot_saddle.jl.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using Timers
tic()
using SymbolicAWEModels2
include("gui_settings.jl")
include("wind.jl")

data = joinpath(dirname(@__DIR__), "data", "saddle_form")
file = get(() -> joinpath(data, "saddle_gridsize$(gui_setting("grid")).yaml"), ARGS, 1)
solver = get(() -> gui_setting("solver"), ARGS, 2)
prestretch = parse(Bool, gui_setting("prestretch"))
dyneema = parse(Bool, gui_setting("dyneema"))
tolerance = parse(Float64, gui_setting("tolerance"))
runs = parse(Int, gui_setting("runs"))
bench = get(ARGS, 3, "") == "bench"
v_wind = bench ? 0.0 : parse(Float64, gui_setting("v_wind"))
wind_interval = parse(Float64, gui_setting("wind_interval"))
wind_options = v_wind == 0 ? (;) : (; wind = t -> gust_wind(v_wind, t), wind_interval)

build_time = @elapsed begin
    model = load_model(data; file, solver, prestretch, dyneema, tolerance, bench)
    prob = build_problem(model)
end
"""Simulate, and log the states at each sample in memory."""
run_and_log() = simulate(model, prob; saveat = sample_times(model), wind_options...)

first_time = @elapsed sol = run_and_log()
best_time = minimum(@elapsed(run_and_log()) for _ in 2:runs; init = first_time)

report(model, sol)
println("tolerance: $(model.solver_options.abstol)", dyneema && !bench ? ", dyneema" : "",
        v_wind == 0 ? "" : ", wind $v_wind m/s, changing every $wind_interval s")
print("build $(round(build_time; digits = 2)) s, first run $(round(first_time; digits = 2)) s")
runs > 1 && print(", best of $runs runs $(round(1e3best_time; digits = 2)) ms, ",
                  "$(round(1e6best_time / sol.stats.naccept; digits = 1)) µs per step")
println()
toc()
save_log(model, sol, "saddle_form"; path = joinpath(dirname(@__DIR__), "output"))
println("Saved the log output/saddle_form.arrow.")
nothing
