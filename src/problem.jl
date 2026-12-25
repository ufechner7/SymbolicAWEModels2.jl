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
