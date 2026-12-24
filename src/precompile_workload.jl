# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Simulate the smallest net and, with the API of SymbolicAWEModels.jl, the hanging line, once with each solver
# while the package is precompiled, so that Julia saves the compiled code with it. This helps other nets too:
# only the code that depends on the function that ModelingToolkit generates for each model is compiled again.
# To switch it off while working on the package, write to LocalPreferences.toml in the root folder:
#
#     [SymbolicAWEModels2]
#     precompile_workload = false

"""Simulate the hanging line in the folder `data` shortly with the solver named `solver`, and use the functions that
read and change a model."""
function run_hanging_line(data, solver)
    set = Settings("system.yaml")
    set.solver = solver
    definition, transforms = load_authoring(joinpath(data, "hanging_line.yaml"); name = "hanging_line", set)
    # also from rows made in code, as in examples/saddle_form_api.jl
    segments = map(definition.segments) do segment
        KiteGeometry.line_segment(segment.name, segment.points, set; segment.rest_length, segment.diameter,
                                  unit_stiffness = 1000.0, model = SegmentSpring(; unit_damping = 1.0))
    end
    (; metadata, points) = definition
    sam = SymbolicAWEModel(set, SystemDefinition(; metadata, points, segments); transforms)
    init!(sam; prn = false)
    next_step!(sam; dt = 0.05)
    set.v_wind = 5.0
    next_step!(sam; dt = 0.05)
    set_run_value!(sam, :segments, 1, :rest_length, segments[1].rest_length)
    next_step!(sam; dt = 0.05)
    run_value(sam, :points, 1, :pos_w), run_value(sam, :points, 1, :vel_w), run_value(sam, :segments, 1, :force)
    return nothing
end

@setup_workload begin
    data = joinpath(dirname(@__DIR__), "data", "saddle_form")
    file = joinpath(data, "saddle_gridsize3.yaml")
    hanging_line = joinpath(dirname(@__DIR__), "data", "hanging_line")
    solvers = ("fbdf", "fbdf_schur", "rodas5p", "rodas5p_schur", "dnordsieckbdf", "dnordsieckbdf_schur")
    data_path = get_data_path()
    register_definition_models()  # __init__ has not run yet
    @compile_workload begin
        for solver in solvers
            model = load_model(data; file, solver)
            sol = simulate(model, build_problem(model))
            report(devnull, model, sol)
            samples = simulate(model, build_problem(model); saveat = sample_times(model))
            mktempdir(path -> save_log(model, samples; path))
        end
        set_data_path(hanging_line)
        foreach(solver -> run_hanging_line(hanging_line, solver), solvers)
    end
    set_data_path(data_path)
end
