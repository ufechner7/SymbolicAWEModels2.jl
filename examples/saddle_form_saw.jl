# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The simulation of saddle_form.jl with SymbolicAWEModels.jl, to compare the two packages. Run it
# with sim_saw or sim_saw_clean of the menu, or in the project of a checkout of SymbolicAWEModels.jl:
#
#     julia --project=../SymbolicAWEModels.jl examples/saddle_form_saw.jl
#
# The setting saw_backend selects its backend: monolith or kernel (the default). If given,
# the first argument replaces it, as in bench_all.jl. The kernel backend is closer to
# SymbolicAWEModels2: a kernel per component type, a sparse Jacobian and KLU.
# It uses the settings grid, prestretch, dyneema, tolerance and runs of data/gui.yml. The setting
# saw_tolerance, unless it is `same`, replaces tolerance. It does not use the setting solver: the solver is that
# of data/saddle_form/settings.yaml, FBDF, with the default linear solver of the backend.
# With a v_wind that is not 0, a gusty wind blows, see wind.jl, which changes every wind_interval seconds.
# A log in the format of KiteUtils.jl is saved to output/saddle_form_saw.arrow, for plot_saddle.jl.

start_time = time()
using LinearAlgebra, YAML
using KiteUtils: init!, next_step!, set_data_path
using SymbolicAWEModels
import SymbolicAWEModels: Point
include("gui_settings.jl")
include("wind.jl")

const PRESTRETCH = 0.98  # rest length over start length, as in src/read_yaml.jl

"""The pairs of nodes that the springs of the mesh `data` join."""
function saddle_springs(data)
    offset = get(data, "one_based", true) ? 0 : 1
    return [(Int(c["i"]) + offset, Int(c["j"]) + offset) for c in data["connections"]]
end

"""The points and segments of the mesh `data`, as load_saddle in examples/saddle_form.jl of
SymbolicAWEModels.jl."""
function read_saddle(data, set, prestretch)
    params = data["params"]
    value(key) = Float64(params[key])
    points = map(enumerate(data["nodes"])) do (i, node)
        options = get(node, "fixed", false) ? (; fixed = true) :
                  (; model = PointModel(; world_frame_damping = value("world_frame_damping")))
        Point(; name = Symbol(i), pos_ENU = Float64[node["x"], node["y"], node["z"]],
              extra_mass = Float64(get(node, "mass", params["mass"])), options...)
    end
    segments = map(enumerate(saddle_springs(data))) do (s, (a, b))
        rest_length = prestretch ? PRESTRETCH * norm(points[b].pos_ENU - points[a].pos_ENU) :
                      value("rest_length")
        spring = SegmentSpring(; unit_damping = value("unit_damping"),
                               compression_frac = value("compression_frac"))
        KiteGeometry.line_segment(Symbol(s), (a, b), set; rest_length, diameter = value("diameter"),
                                  unit_stiffness = value("unit_stiffness"), model = spring)
    end
    # with the element types that system_definition expects, whatever map found
    return Point[points...], KiteGeometry.Segment[segments...]
end

"""The initialised model of the mesh `file`, its points and its segments."""
function build_saddle(file, prestretch, dyneema, tolerance, backend)
    data = YAML.load_file(file)
    params = data["params"]
    dyneema && merge!(params, YAML.load_file(joinpath(dirname(file), "dyneema.yaml")))
    set = Settings("system.yaml")
    set.v_wind = Float64(params["v_wind"])
    if v_wind != 0  # the wind is wind_vec, the same at all heights
        set.use_wind_vec = true
        set.profile_law = 0
        set.wind_vec = gust_wind(v_wind, 0.0)
    end
    set.g_earth = Float64(params["g_earth"])
    set.l_tether = Float64(params["l_tether"])
    set.abs_tol = set.rel_tol = tolerance
    points, segments = read_saddle(data, set, prestretch)
    sam = SymbolicAWEModel(set, system_definition("saddle_form", set; points, segments); backend)
    init!(sam; remake = false, prn = false)
    return sam, points, segments
end

"""The times [s] at which the simulation of `n_steps` samples stops, after the start: the samples and the
changes of the wind. For each, the time to it from the one before, and if it is a sample."""
function stops(sam, n_steps)
    samples = (1:n_steps) ./ sam.set.sample_freq
    changes = v_wind == 0 ? Float64[] : wind_interval:wind_interval:last(samples)
    # rounded, so that a change at a sample is not a time just next to it
    times = sort!(unique(round.([samples; changes]; digits = 9)))
    is_sample = in(Set(round.(samples; digits = 9)))
    return collect(zip(times, round.(diff([0.0; times]); digits = 9), is_sample.(times)))
end

"""Simulate `n_steps` samples, and call `at_sample` at each."""
function fly!(sam, n_steps, at_sample = () -> nothing)
    for (time, dt, is_sample) in stops(sam, n_steps)
        if v_wind != 0  # the wind since the last change
            changed = floor((time - dt) / wind_interval + 1e-6) * wind_interval
            sam.set.wind_vec = gust_wind(v_wind, changed)
        end
        next_step!(sam; dt)
        is_sample && at_sample()
    end
    return nothing
end

"""Simulate `n_steps` samples, and return the positions and velocities of all points at the start and
at each sample, for the log."""
function sample_states!(sam, n_points, n_steps)
    state() = ([collect(run_value(sam, :points, i, :pos_w)) for i in 1:n_points],
               [collect(run_value(sam, :points, i, :vel_w)) for i in 1:n_points])
    states = [state()]
    fly!(sam, n_steps, () -> push!(states, state()))
    return states
end

"""Print the results in the format of `report` of SymbolicAWEModels2."""
function report_saddle(sam, points, n_springs, name, prestretch)
    free = [i for (i, point) in enumerate(points) if !point.fixed]
    position(i) = run_value(sam, :points, i, :pos_w)
    moved = [norm(position(i) - points[i].pos_ENU) for i in free]
    probe, stats = first(free), sam.integrator.stats
    println("SymbolicAWEModels.jl $(pkgversion(SymbolicAWEModels)), $name: $(length(points)) nodes, ",
            "$(length(free)) free, $n_springs springs, ",
            prestretch ? "prestretch" : "rest_length")
    println("$(lowercase(sam.set.solver)): $(stats.naccept) steps, $(stats.nreject) rejected")
    println("node $probe at t = $(round(sam.integrator.t; digits = 6)) s: ",
            round.(position(probe); digits = 9), " m")
    println("displacement: max $(round(maximum(moved); digits = 4)) m, ",
            "mean $(round(sum(moved) / length(moved); digits = 4)) m")
    return nothing
end

name = "saddle_gridsize$(gui_setting("grid")).yaml"
dyneema = parse(Bool, gui_setting("dyneema"))
prestretch = dyneema || parse(Bool, gui_setting("prestretch"))  # as in src/read_yaml.jl
tolerance = own_tolerance("saw_tolerance")
backend_name = get(() -> gui_setting("saw_backend"), ARGS, 1)
backend = backend_name == "kernel" ? KernelBackend() : backend_name == "monolith" ? MonolithBackend() :
          error("the backend must be monolith or kernel, not $backend_name")
runs = parse(Int, gui_setting("runs"))
v_wind = parse(Float64, gui_setting("v_wind"))
wind_interval = parse(Float64, gui_setting("wind_interval"))
# a new data directory: SymbolicAWEModels.jl stores the compiled model there, and would load it in
# the next run
data = joinpath(mktempdir(), "saddle_form")
cp(joinpath(dirname(@__DIR__), "data", "saddle_form"), data)
set_data_path(data)
file = joinpath(data, name)
n_steps = Int(YAML.load_file(file)["params"]["n_steps"])

build_time = @elapsed((sam, points, segments) = build_saddle(file, prestretch, dyneema, tolerance, backend))
first_time = @elapsed fly!(sam, n_steps)
report_saddle(sam, points, length(segments), name, prestretch)
println("tolerance: $tolerance, backend: $backend_name", dyneema ? ", dyneema" : "",
        v_wind == 0 ? "" : ", wind $v_wind m/s, changing every $wind_interval s")

best_time = first_time
for _ in 2:runs
    model, _, _ = build_saddle(file, prestretch, dyneema, tolerance, backend)  # each run from the start, not timed
    global best_time = min(best_time, @elapsed fly!(model, n_steps))
end
print("build $(round(build_time; digits = 2)) s, first run $(round(first_time; digits = 2)) s")
runs > 1 && print(", best of $runs runs $(round(1e3best_time; digits = 2)) ms, ",
                  "$(round(1e6best_time / sam.integrator.stats.naccept; digits = 1)) µs per step")
println("\ntotal $(round(time() - start_time; digits = 2)) s")

# one more simulation for the log, so that logging does not count in the times above
include("../src/log.jl")
model, _, _ = build_saddle(file, prestretch, dyneema, tolerance, backend)
write_log(joinpath(dirname(@__DIR__), "output", "saddle_form_saw.arrow"),
          (0:n_steps) ./ model.set.sample_freq, sample_states!(model, length(points), n_steps);
          name = "SymbolicAWEModels.jl ($backend_name), $name", solver = lowercase(model.set.solver),
          springs = saddle_springs(YAML.load_file(file)), fixed = [point.fixed for point in points])
println("Saved the log output/saddle_form_saw.arrow.")
