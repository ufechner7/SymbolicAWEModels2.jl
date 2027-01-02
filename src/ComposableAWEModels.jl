# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

"""
Models of airborne wind energy systems as point masses and springs, built in code or read from YAML
files, and simulated with ModelingToolkit. The API is that of SymbolicAWEModels.jl.

    set_data_path("data/hanging_line")
    set = Settings("system.yaml")
    definition, transforms = load_authoring(joinpath(get_data_path(), "hanging_line.yaml"); set)
    sam = SymbolicAWEModel(set, definition; transforms)
    init!(sam)
    next_step!(sam; dt = 0.05)
    run_value(sam, :points, :lamp, :pos_w)
"""
module ComposableAWEModels

using ForwardDiff, KLU, LinearAlgebra, LinearSolve, ModelingToolkit, SciMLBase, SparseArrays
using StaticArrays
using AWESolvers: AWESolvers  # jetls: disable-line=import/unused -- used by test/test_solver_package.jl and docs/make.jl
using AWESolvers: SchurLU, implicit_problem, keep_stored_zeros!, set_start_rates!
using YAML: YAML  # also for examples/saddle_model.jl
using SIMD: SIMD
using KiteGeometry: KiteGeometry, Body, Point, Pulley, SpanwiseStation, SystemDefinition, Tether, Winch, Wing
using KiteGeometry: load_authoring, reposition!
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
using VortexStepMethod: VortexStepMethod  # not its names: its Wing is not that of KiteGeometry

export SchurKLU, SchurLU
# the API of SymbolicAWEModels.jl
export SymbolicAWEModel, SystemDefinition, KiteGeometry, load_authoring, init!, next_step!, run_value
export set_run_value!, SysState, Logger, log!, update_sys_state!, save_log, load_log
export Settings, get_data_path, set_data_path
export system_definition, Point, Pulley, PulleyModel, pulley_type
export Winch, WinchModel, TorqueWinch, Tether, TetherModel, set_unstretched_length!, unstretched_length, tether_length
export winch_force, calc_steady_torque, set_body_frame_damping, set_world_frame_damping, reposition!
export update_from_sysstate!
export Wing, WingModel, WingType, RIGID_DYNAMICS, PARTICLE_DYNAMICS, SpanwiseStation, StationModel, station_type
export Body, BodyModel, AbstractAeroModel, AeroNone, AeroPlate, ContinuousAero, create_plate_interpolations
export PointModel, SegmentSpring, DynamicsType, DYNAMIC, STATIC, BODY_STATIC, KINEMATIC, point_type

include("model.jl")
include("lanes.jl")
include("jet_profile.jl")
include("kernel.jl")
include("pulley.jl")
include("winch.jl")
include("plate.jl")
include("panels.jl")
include("jacobian.jl")
include("schur_klu.jl")
include("problem.jl")
include("log.jl")
include("point_model.jl")
include("wing.jl")
include("vsm.jl")
include("wing_loads.jl")
include("frame_damping.jl")
include("awe_model.jl")
include("run_values.jl")
include("reposition.jl")
include("sys_state.jl")
include("precompile_workload.jl")

__init__() = register_definition_models()

end # module ComposableAWEModels
