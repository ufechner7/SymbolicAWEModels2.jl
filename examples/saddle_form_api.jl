# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The simulation of saddle_form.jl with the API of SymbolicAWEModels.jl: a system of points and segments, built in
# code, and simulated step by step with init! and next_step!. Run it with sim_saddle_api_clean of the menu, or:
#
#     bin/run_julia examples/saddle_form_api.jl
#
# It uses the same settings of data/gui.yml as saddle_form.jl. For the same simulation with SymbolicAWEModels.jl
# itself, see saddle_form_saw.jl.
# With a v_wind that is not 0, a gusty wind blows, see wind.jl, which changes every wind_interval seconds.
# A log in the format of KiteUtils.jl is saved to output/saddle_form_api.arrow, for plot_saddle.jl. The times of the
# runs include logging in memory, with SysState and Logger, but not writing the file.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using Timers
tic()
using SymbolicAWEModels2
using SymbolicAWEModels2: YAML, read_mesh, read_params, write_log
include("gui_settings.jl")
include("wind.jl")
include("step_saddle.jl")

"""The system of points and segments of the mesh file `file`, and its parameters."""
function saddle_definition(file, set, prestretch, dyneema)
    data = YAML.load_file(file)
    dyneema && merge!(data["params"], YAML.load_file(joinpath(dirname(file), "dyneema.yaml")))
    params = read_params(data, file)
    mesh, masses = read_mesh(data, file, params, prestretch)
    points = map(enumerate(zip(mesh.start, mesh.free))) do (i, (pos_ENU, f))
        options = f == 0 ? (; fixed = true) :
                  (; extra_mass = masses[f], model = PointModel(; world_frame_damping = params.damping))
        KiteGeometry.Point(; name = Symbol(i), pos_ENU, options...)
    end
    segments = map(enumerate(zip(mesh.springs, mesh.rest))) do (k, (ends, rest_length))
        # the mesh files have the same stiffness in compression as in tension
        spring = SegmentSpring(; unit_damping = params.unit_damping, compression_frac = 1.0)
        KiteGeometry.line_segment(Symbol(k), ends, set; rest_length, diameter = params.diameter,
                                  unit_stiffness = params.unit_stiffness, model = spring)
    end
    metadata = KiteGeometry.Metadata(; name = basename(file), n_points = length(points))
    return SystemDefinition(; metadata, points, segments), params
end

"""The initialised model of the mesh file `file`, and its number of samples."""
function build_saddle(file, solver, prestretch, dyneema, tolerance)
    set = Settings("system.yaml")
    set.solver = solver
    set.abs_tol = set.rel_tol = tolerance
    set.v_wind = 0.0
    if v_wind != 0  # the wind is wind_vec, the same at all heights
        set.use_wind_vec = true
        set.profile_law = 0
        set.wind_vec = gust_wind(v_wind, 0.0)
    end
    definition, params = saddle_definition(file, set, prestretch, dyneema)
    set.g_earth = params.gravity
    sam = SymbolicAWEModel(set, definition)
    init!(sam; prn = false)
    return sam, params.n_steps
end

"""Print the results in the format of `report`."""
function report_saddle(sam, prestretch)
    (; points, segments) = sam.definition
    free = findall(point -> !point.fixed, points)
    position(i) = run_value(sam, :points, i, :pos_w)
    moved = [sqrt(sum(abs2, position(i) - points[i].pos_ENU)) for i in free]
    probe, stats = first(free), sam.integrator.stats
    println("$(sam.definition.metadata.name): $(length(points)) points, $(length(free)) free ",
            "($(6length(free)) states), $(length(segments)) segments, ", prestretch ? "prestretch" : "rest_length")
    println("$(sam.set.solver): $(stats.naccept) steps, $(stats.nreject) rejected")
    println("node $probe at t = $(round(sam.integrator.t; digits = 6)) s: ",
            round.(position(probe); digits = 9), " m")
    println("displacement: max $(round(maximum(moved); digits = 4)) m, ",
            "mean $(round(sum(moved) / length(moved); digits = 4)) m")
    return nothing
end

set_data_path(joinpath(dirname(@__DIR__), "data", "saddle_form"))
file = joinpath(get_data_path(), "saddle_gridsize$(gui_setting("grid")).yaml")
solver = gui_setting("solver")
dyneema = parse(Bool, gui_setting("dyneema"))
prestretch = dyneema || parse(Bool, gui_setting("prestretch"))  # as in src/read_yaml.jl
tolerance = parse(Float64, gui_setting("tolerance"))
runs = parse(Int, gui_setting("runs"))
v_wind = parse(Float64, gui_setting("v_wind"))
wind_interval = parse(Float64, gui_setting("wind_interval"))

"""A new model with its number of samples and its empty log."""
function new_run()
    sam, n_steps = build_saddle(file, solver, prestretch, dyneema, tolerance)
    return sam, new_log(sam, n_steps), n_steps
end

build_time = @elapsed((sam, log, n_steps) = new_run())
first_time = @elapsed fly_and_log!(sam, log, n_steps)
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
(; points, segments) = sam.definition
write_log(joinpath(dirname(@__DIR__), "output", "saddle_form_api.arrow"), (0:n_steps) ./ sam.set.sample_freq,
          logged_states(first(log)); name = "$(basename(file)) with points and segments", solver,
          springs = [segment.points for segment in segments], fixed = [point.fixed for point in points])
println("Saved the log output/saddle_form_api.arrow.")
nothing
