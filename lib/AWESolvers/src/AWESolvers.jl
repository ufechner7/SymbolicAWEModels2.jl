# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

"""
The parts of the solver of SymbolicAWEModels2 that do not depend on the model and rarely change: the linear solver
[`SchurLU`](@ref) and the implicit problem for `DNordsieckBDF`. They are a package of their own, so that Julia keeps their
compiled code, and that of ModelingToolkit and the solver, when the main package changes, see workload.jl.
"""
module AWESolvers

using LinearSolve, ModelingToolkit, SciMLBase, SparseArrays
using FunctionWrappers: FunctionWrapper
# Not used here, but they load Arrow, which invalidates the compiled code of the solver if it is loaded after it
using KiteGeometry: KiteGeometry  # jetls: disable-line=import/unused
using KiteUtils: KiteUtils  # jetls: disable-line=import/unused
# Not used here either, but it also invalidates compiled code if it is loaded after it
using VortexStepMethod: VortexStepMethod  # jetls: disable-line=import/unused
using ModelingToolkit: t_nounits as t, D_nounits as D
using OrdinaryDiffEqBDF: DNordsieckBDF
using PrecompileTools: @compile_workload
using SciMLBase: derivative_discontinuity!
using SIMD: SIMD
using SymbolicIndexingInterface: variable_index
using Symbolics: @register_array_symbolic
using Symbolics.SymbolicUtils: Unknown

export SchurLU, implicit_problem, keep_stored_zeros!, set_start_rates!

include("schur_lu.jl")
include("implicit.jl")
include("workload.jl")

end # module AWESolvers
