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
using KiteGeometry: KiteGeometry, Point, Pulley, SystemDefinition, load_authoring
using KiteUtils: KiteUtils, Logger, Settings, SysState, get_data_path, init!, load_log, log!, next_step!, save_log
using KiteUtils: set_data_path, update_sys_state!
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
# the API of SymbolicAWEModels.jl
export SymbolicAWEModel, SystemDefinition, KiteGeometry, load_authoring, init!, next_step!, run_value
export set_run_value!, SysState, Logger, log!, update_sys_state!, load_log
export Settings, get_data_path, set_data_path
export system_definition, Point, Pulley, PulleyModel, pulley_type
export PointModel, SegmentSpring, DynamicsType, DYNAMIC, STATIC, BODY_STATIC, KINEMATIC, point_type

include("model.jl")
include("read_yaml.jl")
include("lanes.jl")
include("jet_profile.jl")
include("kernel.jl")
include("pulley.jl")
include("jacobian.jl")
include("schur_klu.jl")
include("schur_lu.jl")
include("simulate.jl")
include("log.jl")
include("point_model.jl")
include("awe_model.jl")
include("run_values.jl")
include("sys_state.jl")
include("precompile_workload.jl")

__init__() = register_definition_models()

end # module SymbolicAWEModels2
