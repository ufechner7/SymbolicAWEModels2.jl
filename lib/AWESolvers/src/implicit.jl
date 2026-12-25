# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The implicit problem for DNordsieckBDF, with functions whose type does not depend on the model.

const Numbers = Vector{Float64}

"""The residual of an implicit problem, with a type that does not depend on the model but only on that of the parameters
`P`: so the solver is compiled once for all models, while the package is precompiled, and not again for each function that
ModelingToolkit generates. The call through a pointer costs little against the calculation of all forces."""
struct FixedResidual{P}
    f::FunctionWrapper{Nothing, Tuple{Numbers, Numbers, Numbers, P, Float64}}
end
FixedResidual(f, ::P) where {P} = FixedResidual{P}(f)
(residual::FixedResidual)(r, du, u, p, t) = residual.f(r, du, u, p, t)

"""The Jacobian of an implicit problem, with a fixed type like [`FixedResidual`](@ref)."""
struct FixedJacobian{P}
    f::FunctionWrapper{Nothing, Tuple{SparseMatrixCSC{Float64, Int}, Numbers, Numbers, P, Float64, Float64}}
end
FixedJacobian(f, ::P) where {P} = FixedJacobian{P}(f)
(jacobian::FixedJacobian)(J, du, u, p, gamma, t) = jacobian.f(J, du, u, p, gamma, t)

"""The `DAEProblem` 0 = du - f(u, p, t) of the `ODEProblem` du = f(u, p, t)."""
function implicit_problem(prob)
    f, pattern = prob.f, prob.f.jac_prototype
    residual!(r, du, u, p, t) = (f(r, u, p, t); r .= du .- r; nothing)
    # the places of the diagonal in the stored entries
    diagonal = [nzrange(pattern, j)[searchsortedfirst(view(rowvals(pattern), nzrange(pattern, j)), j)]
                for j in axes(pattern, 2)]
    function jac!(J, _du, u, p, gamma, t)  # gamma * d(residual)/d(du) + d(residual)/d(u)
        f.jac(J, u, p, t)
        values = nonzeros(J)
        values .*= -1
        @inbounds for k in diagonal
            values[k] += gamma
        end
        return nothing
    end
    implicit = DAEFunction{true}(FixedResidual(residual!, prob.p); jac = FixedJacobian(jac!, prob.p),
                                 jac_prototype = pattern, f.sys)
    problem = DAEProblem(implicit, zero(prob.u0), prob.u0, prob.tspan, prob.p;
                         differential_vars = trues(length(prob.u0)))
    set_start_rates!(problem)
    return problem
end

"""Set the rates at the start, which an implicit problem needs, to those that solve it."""
function set_start_rates!(prob::SciMLBase.DAEProblem)
    prob.du0 .= 0
    rates = similar(prob.du0)
    prob.f(rates, prob.du0, prob.u0, prob.p, prob.tspan[1])  # 0 - f(u, p, t)
    prob.du0 .= .-rates
    return nothing
end
set_start_rates!(_prob) = nothing  # an ODEProblem has none

"""Workaround for https://github.com/SciML/LinearSolve.jl/issues/1596: by default LinearSolve
drops the stored zeros of the matrix, and redoes the symbolic analysis of KLU each time one of
them turns nonzero."""
function keep_stored_zeros!(cache)
    linsolve = hasproperty(cache, :linsolve) ? cache.linsolve : cache.nlsolver.cache.linsolve
    reduction = linsolve.sparse_reduction
    if reduction !== nothing
        reduction.pending = false
        reduction.active = false
    end
    return nothing
end
