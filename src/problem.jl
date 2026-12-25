# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The problem that the solver gets, and the solvers with their options.

"""The problem of `kernel` for the solver named `solver`, from 0 to `duration` [s]: the right-hand side from
ModelingToolkit and the sparse Jacobian from ForwardDiff, without wind. The free nodes start with the `velocities`
[m/s], three numbers for each. For the solver DNordsieckBDF, which needs an implicit problem, the `DAEProblem` of the
same equations."""
function build_problem(kernel::SpringKernel, duration, solver; velocities)
    m = kernel.mesh
    sys = spring_system(kernel, moving_count(kernel))
    jac = SpringJacobian(kernel)
    generated = ODEFunction{true}(sys)
    tgrad(dT, _u, _p, _t) = (fill!(dT, 0.0); nothing)  # the system is autonomous
    f = ODEFunction{true}(generated.f; jac, tgrad, jac_prototype = jac.pattern,
                          sys = generated.sys, observed = generated.observed)
    # each pulley starts with the rest length of its first segment, and at rest, each winch with nothing reeled out
    columns(numbers) = Float64[c == 1 ? number : 0.0 for number in numbers for c in 1:3]
    lengths = kernel.pulleys === nothing ? Float64[] : [m.rest[first(legs)] for legs in kernel.pulleys.segments]
    speeds = kernel.winches === nothing ? Float64[] : kernel.winches.start_speeds
    u0 = [reduce(vcat, m.start[m.free .> 0]); columns(lengths); columns(zero(speeds))
          velocities; columns(zero(lengths)); columns(speeds)]
    prob = ODEProblem(f, u0, (0.0, duration), ModelingToolkit.MTKParameters(sys, []))
    return startswith(solver, "dnordsieckbdf") ? implicit_problem(prob) : prob
end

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

"""
    build_solver(name)

The solver `name`: "fbdf", "rodas5p" or "dnordsieckbdf" with KLU on the whole matrix, or
"fbdf_schur", "rodas5p_schur" or "dnordsieckbdf_schur" with a block LU on its Schur complement
([`SchurLU`](@ref)). `DNordsieckBDF` is a method for implicit problems, like that of IDA.
"""
function build_solver(name)
    name == "fbdf" && return FBDF(; linsolve = KLUFactorization())
    name == "rodas5p" && return Rodas5P(; linsolve = KLUFactorization())
    name == "fbdf_schur" && return FBDF(; linsolve = SchurLU())
    name == "rodas5p_schur" && return Rodas5P(; linsolve = SchurLU())
    name == "dnordsieckbdf" && return DNordsieckBDF(; linsolve = KLUFactorization())
    name == "dnordsieckbdf_schur" && return DNordsieckBDF(; linsolve = SchurLU())
    error("unknown solver $name: must be fbdf, rodas5p or dnordsieckbdf, or one of them with _schur")
end

"""
    step_controller(solver)

The step size controller of `solver`. For Rodas5P an I controller: the new step size depends only on the
error of the last step, as in the driver of symawe-casadi. It needs fewer steps than the default PI
controller of OrdinaryDiffEq, but its error at the same tolerance is larger. The other solvers use their default, `nothing`.
"""
step_controller(_solver) = nothing
step_controller(solver::Rodas5P) =
    PIController(Float64, solver; beta1 = 1 / 5, beta2 = 0.0, qmax = 6)  # beta2 = 0: no PI, but I

"""The options of `init` for the step size that `solver` needs. Rodas5P shortens a step to end at a stop, and then goes
on with the step size from before that, which takes fewer steps."""
step_options(solver) = (; resume_dt_after_tstop = solver isa Rodas5P, controller = step_controller(solver))

"""Set the wind [m/s] in the parameters `p` of a problem or an integrator."""
function set_wind!(p, wind)
    length(wind) == 3 || error("the wind must have three components, not $(length(wind))")
    wind_values(p) .= wind
    return nothing
end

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
