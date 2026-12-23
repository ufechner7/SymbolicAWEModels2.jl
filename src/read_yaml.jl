# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

const PRESTRETCH = 0.98  # rest length over start length, with `prestretch: true`

# the options of `load_model(...; bench = true)`
const BENCH_DURATION = 5.0  # [s]
const BENCH_OPTIONS = (; abstol = 1e-6, reltol = 1e-6, dt = 1e-4)

"""Value `key` of the `params` of `file`, an error if it has none."""
required(params, key, file) =
    haskey(params, key) ? params[key] : error("$file: params has no $key")

"""The settings in `file`: the sample frequency [Hz], the solver's name in lower case and its
tolerances, and for the springs the drag coefficient, the density [kg/m³], and the air density at
the ground [kg/m³] with the height of the ground [m]."""
function read_settings(file)
    data = YAML.load_file(file)
    sample_freq = Float64(data["system"]["sample_freq"])
    abstol, reltol = Float64(data["solver"]["abs_tol"]), Float64(data["solver"]["rel_tol"])
    all(>(0), (sample_freq, abstol, reltol)) ||
        error("$file: sample_freq, abs_tol and rel_tol must be positive")
    environment = data["environment"]
    # as AtmosphericModels.jl: rho_0 at temp_ref, scaled to 15 °C
    rho0 = (15.0 + 273.15) / (Float64(environment["temp_ref"]) + 273.15) *
           Float64(environment["rho_0"])
    return (; sample_freq, solver = lowercase(data["solver"]["solver"]), abstol, reltol,
            cd_tether = Float64(data["tether"]["cd_tether"]),
            rho_tether = Float64(data["tether"]["rho_tether"]), rho0,
            height_gnd = Float64(get(environment, "height_gnd", 0.0)))
end

"""The `params` of a mesh file, checked."""
function read_params(data, file)
    params = data["params"]
    value(key) = Float64(required(params, key, file))
    value("compression_frac") == 1 || error("$file: compression_frac must be 1")
    value("v_wind") == 0 || error("$file: v_wind must be 0, pass the wind to simulate")
    prestretch = required(params, "prestretch", file)
    prestretch isa Bool || error("$file: prestretch must be true or false")
    n_steps = required(params, "n_steps", file)
    n_steps isa Integer && n_steps > 0 || error("$file: n_steps must be a positive integer")
    return (; prestretch, n_steps, rest_length = value("rest_length"), mass = value("mass"),
            unit_stiffness = value("unit_stiffness"), unit_damping = value("unit_damping"),
            diameter = value("diameter"), damping = value("world_frame_damping"),
            gravity = value("g_earth"))
end

"""The mesh of a mesh file, and the masses its free nodes have without the springs [kg]."""
function read_mesh(data, file, params, prestretch)
    nodes = data["nodes"]
    n = get(data["params"], "n", length(nodes))  # optional: checked if given
    n == length(nodes) || error("$file: params.n is $n, but there are $(length(nodes)) nodes")
    start = [SVector{3, Float64}(node["x"], node["y"], node["z"]) for node in nodes]
    fixed = Bool[get(node, "fixed", false) for node in nodes]
    masses = [Float64(get(node, "mass", params.mass)) for node in nodes[.!fixed]]
    all(>(0), masses) || error("$file: every free node needs a positive mass")
    free = zeros(Int, length(nodes))
    free[.!fixed] .= 1:count(.!fixed)

    offset = get(data, "one_based", true) ? 0 : 1
    springs = [(Int(c["i"]) + offset, Int(c["j"]) + offset) for c in data["connections"]]
    for (a, b) in springs
        all(in(eachindex(nodes)), (a, b)) ||
            error("$file: spring ($a, $b) joins a node that is not in the file")
    end
    rest = prestretch ? [PRESTRETCH * norm(start[b] - start[a]) for (a, b) in springs] :
           fill(params.rest_length, length(springs))
    all(>(0), rest) || error("$file: every spring needs a positive rest length")
    mesh = SpringMesh(start, free, springs, rest, params.unit_stiffness ./ rest,
                      params.unit_damping ./ rest)
    return mesh, masses
end

"""
    load_model(directory; file = nothing, solver = nothing, prestretch = nothing,
               tolerance = nothing, dyneema = false, bench = false)

Read a [`SpringModel`](@ref) from the YAML files in `directory`, which have the format of
SymbolicAWEModels.jl's `data/saddle_form`. `system.yaml` names the settings file and the mesh
file. `file` is another mesh file to use, and `solver` another solver than that of the settings
(see [`build_solver`](@ref)). `prestretch`, true or false, replaces that of the mesh file.
`tolerance` replaces both the absolute [m, m/s] and the relative tolerance of the settings, but not
those of `bench`. With `dyneema`, `dyneema.yaml` replaces the unit stiffness, the unit damping and the
diameter of the springs, with those of a Dyneema tether, and the springs are always pre-stretched:
`rest_length` would stretch them to about 100 times their length. `bench` ignores `dyneema`.

The mesh file gives the nodes, the springs and the parameters. The unit stiffness [N] and unit
damping [Ns] are divided by the rest length of each spring. The rest length is `rest_length`, or
with `prestretch: true` $PRESTRETCH times the start length. `world_frame_damping` is a damping per
unit mass [1/s]. The springs have air drag (`cd_tether`) and mass (`rho_tether`), half on each
end. The simulation takes `n_steps` samples at `sample_freq`, and the solver stops at each.
`compression_frac` must be 1 and `v_wind` 0: the wind is an argument of [`simulate`](@ref). `l_tether` is not used.

With `bench`, the model is that of the benchmarks in mtk-casadi-bench instead: always
pre-stretched, no drag and no mass of the springs, `world_frame_damping` in Ns/m, and
$BENCH_DURATION s with tolerances of $(BENCH_OPTIONS.abstol).
"""
function load_model(directory; file = nothing, solver = nothing, prestretch = nothing,
                    tolerance = nothing, dyneema = false, bench = false)
    tolerance === nothing || tolerance > 0 || error("the tolerance must be positive")
    system = YAML.load_file(joinpath(directory, "system.yaml"))["system"]
    settings = read_settings(joinpath(directory, system["sim_settings"]))
    file = something(file, joinpath(directory, system["structural_geometry"]))
    data = YAML.load_file(file)
    dyneema && !bench && merge!(data["params"], YAML.load_file(joinpath(directory, "dyneema.yaml")))
    params = read_params(data, file)
    prestretch = bench || dyneema || something(prestretch, params.prestretch)
    mesh, masses = read_mesh(data, file, params, prestretch)

    if bench
        damping = fill(params.damping, length(masses))
        drag, duration, solver_options = nothing, BENCH_DURATION, BENCH_OPTIONS
    else
        add_spring_mass!(masses, mesh, settings.rho_tether * π * (params.diameter / 2)^2)
        damping = params.damping .* masses
        drag = settings.cd_tether == 0 ? nothing :
               SpringDrag(settings.rho0, settings.height_gnd, settings.cd_tether, params.diameter)
        duration = params.n_steps / settings.sample_freq
        solver_options = (; abstol = Float64(something(tolerance, settings.abstol)),
                          reltol = Float64(something(tolerance, settings.reltol)), dt = 1 / settings.sample_freq,
                          tstops = (1:params.n_steps) ./ settings.sample_freq)
    end
    return SpringModel(basename(file), mesh, masses, damping, params.gravity, drag, duration,
                       String(something(solver, settings.solver)), solver_options,
                       prestretch ? "prestretch" : "rest_length")
end

"""Add half the mass of each spring, `mass_per_length` [kg/m] times its rest length, to the free
nodes at its ends."""
function add_spring_mass!(masses, mesh, mass_per_length)
    for (ends, rest) in zip(mesh.springs, mesh.rest), i in ends
        f = mesh.free[i]
        f > 0 && (masses[f] += mass_per_length * rest / 2)
    end
    return masses
end
