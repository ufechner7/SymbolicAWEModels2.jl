# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Build the saddle form with the API of SymbolicAWEModels.jl, for saddle_form.jl and saddle_errors.jl: a system of
# points and segments, made in code from a mesh file. The functions use gust_wind of wind.jl and the global variable
# `v_wind` of the script. Call set_data_path first, for system.yaml and dyneema.yaml.

using SymbolicAWEModels2
using SymbolicAWEModels2: YAML, read_mesh, read_params

const BENCH_TOLERANCE = 1e-6  # of the benchmark problem, as in src/read_yaml.jl

"""The system of points and segments of the mesh file `file`, and its parameters. With `bench`, the
`world_frame_damping` of the file is in Ns/m, and not per unit mass."""
function saddle_definition(file, set, prestretch, dyneema, bench)
    data = YAML.load_file(file)
    dyneema && merge!(data["params"], YAML.load_file(joinpath(get_data_path(), "dyneema.yaml")))
    params = read_params(data, file)
    mesh, masses = read_mesh(data, file, params, prestretch)
    points = map(enumerate(zip(mesh.start, mesh.free))) do (i, (pos_ENU, f))
        f == 0 && return KiteGeometry.Point(; name = Symbol(i), pos_ENU, fixed = true)
        world_frame_damping = bench ? params.damping / masses[f] : params.damping
        return KiteGeometry.Point(; name = Symbol(i), pos_ENU, extra_mass = masses[f],
                                  model = PointModel(; world_frame_damping))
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

"""The initialised model of the mesh file `file`, and its number of samples. With `bench`, it is the benchmark
problem: always pre-stretched, segments without drag and mass, and a tolerance of 1e-6."""
function build_saddle(file; solver, prestretch, dyneema, tolerance, bench = false)
    set = Settings("system.yaml")
    set.solver = solver
    set.abs_tol = set.rel_tol = bench ? BENCH_TOLERANCE : tolerance
    set.v_wind = 0.0
    bench && (set.cd_tether = set.rho_tether = 0.0)
    if v_wind != 0  # the wind is wind_vec, the same at all heights
        set.use_wind_vec = true
        set.profile_law = 0
        set.wind_vec = gust_wind(v_wind, 0.0)
    end
    dyneema = dyneema && !bench
    definition, params = saddle_definition(file, set, prestretch || dyneema || bench, dyneema, bench)
    set.g_earth = params.gravity
    sam = SymbolicAWEModel(set, definition)
    init!(sam; prn = false)
    return sam, params.n_steps
end
