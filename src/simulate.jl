# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

"""
    build_problem(model::SpringModel)

The `ODEProblem` of `model`: the right-hand side from ModelingToolkit, the sparse Jacobian from
ForwardDiff, and the free nodes at rest at their start positions.
"""
function build_problem(model::SpringModel)
    m = model.mesh
    nfree = free_count(m)
    kernel = SpringKernel(model)
    sys = spring_system(kernel, nfree)
    jac = SpringJacobian(kernel)
    generated = ODEFunction{true}(sys)
    tgrad(dT, _u, _p, _t) = (fill!(dT, 0.0); nothing)  # the system is autonomous
    f = ODEFunction{true}(generated.f; jac, tgrad, jac_prototype = jac.pattern,
                          sys = generated.sys, observed = generated.observed)
    u0 = [reduce(vcat, m.start[m.free .> 0]); zeros(3nfree)]
    return ODEProblem(f, u0, (0.0, model.duration), ModelingToolkit.MTKParameters(sys, []))
end

"""
    build_solver(name)

The solver `name`: "fbdf" or "rodas5p" with KLU on the whole matrix, or "fbdf_schur" or
"rodas5p_schur" with KLU on its Schur complement ([`SchurKLU`](@ref)).
"""
function build_solver(name)
    name == "fbdf" && return FBDF(; linsolve = KLUFactorization())
    name == "rodas5p" && return Rodas5P(; linsolve = KLUFactorization())
    name == "fbdf_schur" && return FBDF(; linsolve = SchurKLU())
    name == "rodas5p_schur" && return Rodas5P(; linsolve = SchurKLU())
    error("unknown solver $name: must be fbdf, rodas5p, fbdf_schur or rodas5p_schur")
end

"""
    simulate(model, prob = build_problem(model); options...)

Solve `prob`, the problem of `model`, with the solver and the options of `model`; `options`
(`abstol`, `reltol`, ...) replace or add to them. Only the start and the end are saved, unless
`save_everystep = true` or `saveat` is given, such as `saveat = sample_times(model)`.
"""
function simulate(model::SpringModel, prob = build_problem(model); options...)
    integrator = init(prob, build_solver(model.solver); save_everystep = false,
                      saveat = Float64[],  # the same type as sample_times: no new compile
                      model.solver_options..., options...)
    keep_stored_zeros!(integrator.cache)
    return solve!(integrator)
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

"""
    final_position(model, sol, i)

Position [m] of node `i` at the end of the simulation `sol`.
"""
function final_position(model::SpringModel, sol, i)
    f = model.mesh.free[i]
    return f == 0 ? model.mesh.start[i] : SVector{3}(sol.u[end][3 * f .+ (-2:0)])
end

"""
    displacement(model, sol)

How far the free nodes moved from their start: the largest and the mean distance [m].
"""
function displacement(model::SpringModel, sol)
    m = model.mesh
    moved = [norm(final_position(model, sol, i) - m.start[i]) for i in findall(>(0), m.free)]
    return maximum(moved), sum(moved) / length(moved)
end

"""
    report([io], model, sol)

Print the size of `model`, the steps of the solver, the position of the first free node at the
end and the displacement of the nodes.
"""
function report(io::IO, model::SpringModel, sol)
    m = model.mesh
    nfree = free_count(m)
    probe = findfirst(>(0), m.free)
    largest, mean = round.(displacement(model, sol); digits = 4)
    shortest, longest = round.(extrema(m.rest); sigdigits = 4)
    println(io, "$(model.name): $(length(m.start)) nodes, $nfree free ($(6nfree) states), ",
            "$(length(m.springs)) springs")
    println(io, "rest lengths ($(model.rest_label)): $shortest to $longest m")
    println(io, "$(model.solver): $(sol.stats.naccept) steps, $(sol.stats.nreject) rejected")
    println(io, "node $probe at t = $(round(sol.t[end]; digits = 6)) s: ",
            round.(final_position(model, sol, probe); digits = 9), " m")
    println(io, "displacement: max $largest m, mean $mean m")
end
report(model::SpringModel, sol) = report(stdout, model, sol)

"""
    sample_times(model)

The start and the times [s] at which the solver stops, for `saveat` of [`simulate`](@ref). If it does
not stop (`load_model(...; bench = true)`), 101 times evenly spread over the simulation.
"""
function sample_times(model::SpringModel)
    options = model.solver_options
    haskey(options, :tstops) || return collect(range(0.0, model.duration; length = 101))
    return [0.0; options.tstops]
end

"""
    save_log(model, sol, name = "sim_log"; path = "")

Save the states in `sol` as a log in the format of KiteUtils.jl, `name`.arrow in the folder `path`,
by default its output path. Read it with `load_log` of KiteUtils. The log has a row for each time
saved in `sol`, so simulate with `saveat = sample_times(model)`. See [`write_log`](@ref).
"""
function KiteUtils.save_log(model::SpringModel, sol::SciMLBase.AbstractODESolution, name = "sim_log";
                            path = "")
    mesh = model.mesh
    offset = 3free_count(mesh)  # the velocities follow the positions
    node(u, f, shift, fixed) = f == 0 ? fixed : SVector{3}(u[shift + 3f - 2], u[shift + 3f - 1], u[shift + 3f])
    states = [([node(u, f, 0, start) for (f, start) in zip(mesh.free, mesh.start)],
               [node(u, f, offset, zero(SVector{3, Float64})) for f in mesh.free]) for u in sol.u]
    file = joinpath(isempty(path) ? KiteUtils.get_output_path() : path, "$name.arrow")
    return write_log(file, sol.t, states; name = model.name, model.solver, mesh.springs,
                     fixed = mesh.free .== 0)
end
