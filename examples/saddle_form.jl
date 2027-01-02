# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The saddle form: a net of point masses and springs with a fixed, saddle-shaped boundary, relaxed
# to its equilibrium from a flat start. It uses the API of SymbolicAWEModels.jl: a system of points and segments, built
# in code, see saddle_model.jl, and simulated step by step with init! and next_step!, see step_saddle.jl. For the same
# simulation with SymbolicAWEModels.jl itself, see saddle_form_saw.jl.
#
#     bin/run_julia examples/saddle_form.jl [file.yaml] [fbdf|rodas5p|dnordsieckbdf][_schur] [bench]
#
# The default mesh file and solver are those selected in the menu, stored in data/gui.yml. The
# setting prestretch there replaces that of the mesh file, and tolerance both tolerances of
# settings.yaml. With dyneema, the springs are those of dyneema.yaml, always pre-stretched.
# With bench, prestretch is always true, the tolerance 1e-6, the segments have no drag and no mass, and dyneema is
# ignored.
# With a v_wind that is not 0, a gusty wind blows, see wind.jl, which changes every wind_interval seconds;
# not with bench.
# The setting runs is the number of runs, including the first, which also compiles. With more than
# one, the best time is reported too. These times include logging in
# memory, the states at each sample, with SysState and Logger, but not writing the file.
# A log in the format of KiteUtils.jl is saved to output/saddle_form.arrow, for plot_saddle.jl.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using Timers
tic()
using ComposableAWEModels
using ComposableAWEModels: write_log
include("gui_settings.jl")
include("wind.jl")
include("saddle_model.jl")
include("step_saddle.jl")

"""Print the results. bench_all.jl reads the numbers from this text."""
function report_saddle(sam, prestretch)
    (; points, segments) = sam.definition
    free = findall(point -> !point.fixed, points)
    position(i) = run_value(sam, :points, i, :pos_w)
    moved = [sqrt(sum(abs2, position(i) - points[i].pos_ENU)) for i in free]
    probe, stats = first(free), sam.integrator.stats
    shortest, longest = round.(extrema(segment.rest_length for segment in segments); sigdigits = 4)
    println("$(sam.definition.metadata.name): $(length(points)) points, $(length(free)) free ",
            "($(6length(free)) states), $(length(segments)) segments")
    println("rest lengths ($(prestretch ? "prestretch" : "rest_length")): $shortest to $longest m")
    println("$(sam.set.solver): $(stats.naccept) steps, $(stats.nreject) rejected")
    println("node $probe at t = $(round(sam.integrator.t; digits = 6)) s: ",
            round.(position(probe); digits = 9), " m")
    println("displacement: max $(round(maximum(moved); digits = 4)) m, ",
            "mean $(round(sum(moved) / length(moved); digits = 4)) m")
    return nothing
end

set_data_path(joinpath(dirname(@__DIR__), "data", "saddle_form"))
file = get(() -> joinpath(get_data_path(), "saddle_gridsize$(gui_setting("grid")).yaml"), ARGS, 1)
solver = get(() -> gui_setting("solver"), ARGS, 2)
bench = get(ARGS, 3, "") == "bench"
dyneema = !bench && parse(Bool, gui_setting("dyneema"))
prestretch = bench || dyneema || parse(Bool, gui_setting("prestretch"))  # as in saddle_model.jl
tolerance = bench ? BENCH_TOLERANCE : parse(Float64, gui_setting("tolerance"))
runs = parse(Int, gui_setting("runs"))
v_wind = bench ? 0.0 : parse(Float64, gui_setting("v_wind"))
wind_interval = parse(Float64, gui_setting("wind_interval"))

"""A new model with its empty log and its number of samples."""
function new_run()
    sam, n_steps = build_saddle(file; solver, prestretch, dyneema, tolerance, bench)
    return sam, new_log(sam, n_steps), n_steps
end

build_time = @elapsed((sam, sam_log, n_steps) = new_run())
first_time = @elapsed fly_and_log!(sam, sam_log, n_steps)
# each run from the start, with a new model, which is not timed
best_time = minimum((run = new_run(); @elapsed fly_and_log!(run...)) for _ in 2:runs; init = first_time)

report_saddle(sam, prestretch)
println("tolerance: $tolerance", dyneema ? ", dyneema" : "",
        v_wind == 0 ? "" : ", wind $v_wind m/s, changing every $wind_interval s")
print("build $(round(build_time; digits = 2)) s, first run $(round(first_time; digits = 2)) s")
runs > 1 && print(", best of $runs runs $(round(1e3best_time; digits = 2)) ms, ",
                  "$(round(1e6best_time / sam.integrator.stats.naccept; digits = 1)) µs per step")
println()
toc()
write_log(joinpath(dirname(@__DIR__), "output", "saddle_form.arrow"), (0:n_steps) ./ sam.set.sample_freq,
          logged_states(first(sam_log)); name = basename(file), solver,
          springs = [segment.points for segment in sam.definition.segments],
          fixed = [point.fixed for point in sam.definition.points])
println("Saved the log output/saddle_form.arrow.")
nothing
