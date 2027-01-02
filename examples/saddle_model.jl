# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Build the saddle form with the API of SymbolicAWEModels.jl: a system of points and segments, made in code from a mesh
# file. For saddle_form.jl, saddle_errors.jl, bin/bench.jl and the tests. The functions use gust_wind of wind.jl and the
# global variable `v_wind` of the script. Call set_data_path first, for system.yaml and dyneema.yaml.

using ComposableAWEModels
using ComposableAWEModels: YAML
using LinearAlgebra: norm

const PRESTRETCH = 0.98  # rest length over start length, with `prestretch: true`
const BENCH_TOLERANCE = 1e-6  # of the benchmark problem

"""The `params` of the mesh file `file`, checked. `data` is its content."""
function read_params(data, file)
    params = data["params"]
    required(key) = haskey(params, key) ? params[key] : error("$file: params has no $key")
    value(key) = Float64(required(key))
    value("compression_frac") == 1 || error("$file: compression_frac must be 1")
    value("v_wind") == 0 || error("$file: v_wind must be 0, set the wind in the settings")
    prestretch = required("prestretch")
    prestretch isa Bool || error("$file: prestretch must be true or false")
    n_steps = required("n_steps")
    n_steps isa Integer && n_steps > 0 || error("$file: n_steps must be a positive integer")
    return (; prestretch, n_steps, rest_length = value("rest_length"), mass = value("mass"),
            unit_stiffness = value("unit_stiffness"), unit_damping = value("unit_damping"),
            diameter = value("diameter"), damping = value("world_frame_damping"),
            gravity = value("g_earth"))
end

"""The points of a mesh file. With `bench`, the `world_frame_damping` of the file is in Ns/m, and not per unit mass."""
function saddle_points(data, file, params, bench)
    nodes = data["nodes"]
    n = get(data["params"], "n", length(nodes))  # optional: checked if given
    n == length(nodes) || error("$file: params.n is $n, but there are $(length(nodes)) nodes")
    return map(enumerate(nodes)) do (i, node)
        pos_ENU = Float64[node["x"], node["y"], node["z"]]
        get(node, "fixed", false) && return KiteGeometry.Point(; name = Symbol(i), pos_ENU, fixed = true)
        mass = Float64(get(node, "mass", params.mass))
        mass > 0 || error("$file: every free node needs a positive mass")
        model = PointModel(; world_frame_damping = bench ? params.damping / mass : params.damping)
        return KiteGeometry.Point(; name = Symbol(i), pos_ENU, extra_mass = mass, model)
    end
end

"""The segments of a mesh file between its `points`."""
function saddle_segments(data, file, params, points, set, prestretch)
    offset = get(data, "one_based", true) ? 0 : 1
    return map(enumerate(data["connections"])) do (k, connection)
        a, b = Int(connection["i"]) + offset, Int(connection["j"]) + offset
        all(in(eachindex(points)), (a, b)) || error("$file: spring ($a, $b) joins a node that is not in the file")
        rest_length = prestretch ? PRESTRETCH * norm(points[b].pos_ENU - points[a].pos_ENU) : params.rest_length
        rest_length > 0 || error("$file: every spring needs a positive rest length")
        # the mesh files have the same stiffness in compression as in tension
        spring = SegmentSpring(; unit_damping = params.unit_damping, compression_frac = 1.0)
        return KiteGeometry.line_segment(Symbol(k), (a, b), set; rest_length, diameter = params.diameter,
                                         unit_stiffness = params.unit_stiffness, model = spring)
    end
end

"""The system of points and segments of the mesh file `file`, and its parameters. `prestretch` replaces that of the
file, unless it is `nothing`. With `dyneema`, dyneema.yaml replaces the unit stiffness, the unit damping and the diameter
of the springs, which are then always pre-stretched: `rest_length` would stretch them to about 100 times their length.
With `bench`, they are pre-stretched too, and `dyneema` is ignored."""
function saddle_definition(file, set; prestretch = nothing, dyneema = false, bench = false)
    data = YAML.load_file(file)
    dyneema = dyneema && !bench
    dyneema && merge!(data["params"], YAML.load_file(joinpath(get_data_path(), "dyneema.yaml")))
    params = read_params(data, file)
    points = saddle_points(data, file, params, bench)
    segments = saddle_segments(data, file, params, points, set, dyneema || bench || something(prestretch, params.prestretch))
    metadata = KiteGeometry.Metadata(; name = basename(file), n_points = length(points))
    return SystemDefinition(; metadata, points, segments), params
end

"""The model of the mesh file `file`, not yet initialised, and its number of samples. The `solver` and the `tolerance`
are by default those of settings.yaml. With `bench`, it is the benchmark problem of mtk-casadi-bench: always
pre-stretched, segments without drag and mass, the `world_frame_damping` in Ns/m, and a tolerance of 1e-6."""
function saddle_model(file; solver = nothing, tolerance = nothing, bench = false, options...)
    set = Settings("system.yaml")
    solver === nothing || (set.solver = solver)
    bench && (tolerance = BENCH_TOLERANCE)
    tolerance === nothing || (set.abs_tol = set.rel_tol = tolerance)
    set.v_wind = 0.0
    bench && (set.cd_tether = set.rho_tether = 0.0)
    if v_wind != 0  # the wind is wind_vec, the same at all heights
        set.use_wind_vec = true
        set.profile_law = 0
        set.wind_vec = gust_wind(v_wind, 0.0)
    end
    definition, params = saddle_definition(file, set; bench, options...)
    set.g_earth = params.gravity
    return SymbolicAWEModel(set, definition), params.n_steps
end

"""The initialised model of the mesh file `file`, and its number of samples, see `saddle_model`."""
function build_saddle(file; options...)
    sam, n_steps = saddle_model(file; options...)
    init!(sam; prn = false)
    return sam, n_steps
end
