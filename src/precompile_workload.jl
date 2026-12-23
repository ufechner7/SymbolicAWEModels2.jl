# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Simulate the smallest net once with each solver while the package is precompiled, so that Julia
# saves the compiled code with it. This helps other nets too: only the code that depends on the
# function that ModelingToolkit generates for each model is compiled again. To switch it off while
# working on the package, write to LocalPreferences.toml in the root folder:
#
#     [SymbolicAWEModels2]
#     precompile_workload = false

@setup_workload begin
    data = joinpath(dirname(@__DIR__), "data", "saddle_form")
    file = joinpath(data, "saddle_gridsize3.yaml")
    @compile_workload begin
        for solver in ("fbdf", "fbdf_schur", "rodas5p", "rodas5p_schur", "dnordsieckbdf",
                       "dnordsieckbdf_schur")
            model = load_model(data; file, solver)
            sol = simulate(model, build_problem(model))
            report(devnull, model, sol)
            samples = simulate(model, build_problem(model); saveat = sample_times(model))
            mktempdir(path -> save_log(model, samples; path))
        end
    end
end
