# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

"""
Models of airborne wind energy systems as point masses and springs, read from YAML files and
simulated with ModelingToolkit.

    model = load_model("data/saddle_form")
    prob = build_problem(model)
    sol = simulate(model, prob)
"""
module SymbolicAWEModels2

using ForwardDiff, KLU, LinearAlgebra, LinearSolve, ModelingToolkit, SciMLBase, SparseArrays
using StaticArrays, YAML
using SIMD: SIMD
using KiteUtils: KiteUtils, save_log
using ModelingToolkit: t_nounits as t, D_nounits as D
using OrdinaryDiffEqBDF: DNordsieckBDF, FBDF
using OrdinaryDiffEqCore: PIController
using OrdinaryDiffEqRosenbrock: Rodas5P
using PrecompileTools: @compile_workload, @setup_workload
using SciMLBase: derivative_discontinuity!
using SymbolicIndexingInterface: variable_index
using Symbolics: @register_array_symbolic
using Symbolics.SymbolicUtils: Unknown

export SpringMesh, SpringDrag, SpringModel, SchurKLU, SchurLU
export load_model, build_problem, simulate, final_position, displacement, report
export sample_times, save_log

include("model.jl")
include("read_yaml.jl")
include("lanes.jl")
include("kernel.jl")
include("jacobian.jl")
include("schur_klu.jl")
include("schur_lu.jl")
include("simulate.jl")
include("log.jl")
include("precompile_workload.jl")

end # module SymbolicAWEModels2
