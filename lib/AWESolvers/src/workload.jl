# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Simulate a chain of masses while the package is precompiled, in the same way as `init!` and `next_step!` of the main
# package, so that Julia saves the compiled code of ModelingToolkit and of the solver with this package.
#
# This works only if the integrator has exactly the same type as that of a real model: otherwise Julia compiles the solver
# again, without any error. So the parameters and the options of `init` must be those of the main package, see
# `spring_system` and `init!` there. test/test_solver_package.jl compares the types.
#
# Also write and read a log of the size of examples/fly_2plate_kite.jl: KiteUtils.jl has the numbers of points, segments, steps
# and so on in the types of its logs, so Julia compiles its functions again for each model. It is here and not in the workload of
# the main package, because it takes long and does not depend on the code there.

"""A chain of masses of 1 kg between springs with the `stiffness` [N/m], fixed at its start: a simple stand-in for the
kernel of the main package. The first of the `values` is the damping [Ns/m]."""
struct ChainKernel
    stiffness::Float64
end
function (k::ChainKernel)(position::AbstractMatrix, velocity::AbstractMatrix, wind::AbstractVector, gravity::Real,
                          values::AbstractVector)
    result = similar(position, promote_type(eltype(position), eltype(velocity)))
    n = size(position, 2)
    for f in 1:n, c in 1:3
        before = f == 1 ? 0.0 : position[c, f - 1]
        after = f == n ? position[c, f] : position[c, f + 1]
        result[c, f] = k.stiffness * (before - 2position[c, f] + after) + values[1] * (wind[c] - velocity[c, f]) -
                       (c == 3 ? gravity : 0.0)
    end
    return result
end

"""The size of a matrix, symbolic or not; an error if its shape is not known."""
matrix_size(x) = size(x)::NTuple{2, Int}
matrix_size(::Unknown) = throw(ArgumentError("the size of the matrix must be known"))

@register_array_symbolic (k::ChainKernel)(position::AbstractMatrix, velocity::AbstractMatrix,
                                          wind::AbstractVector, gravity::Real, values::AbstractVector) begin
    size = matrix_size(position)
    eltype = promote_type(eltype(position), eltype(velocity))
    ndims = 2
end

"""The Jacobian of the chain, which is constant: that of a linear system."""
struct ChainJacobian
    pattern::SparseMatrixCSC{Float64, Int}
end
(j::ChainJacobian)(J, _u, _p, _t) = (nonzeros(J) .= nonzeros(j.pattern); nothing)

"""The Jacobian of `n` masses, with complete blocks of 3 × 3 numbers, as [`SchurLU`](@ref) needs them."""
function chain_jacobian(k, n, drag)
    rows, cols, vals = Int[], Int[], Float64[]
    add(i, j, v) = (push!(rows, i); push!(cols, j); push!(vals, v))
    for i in 1:3n
        add(i, i, 0.0); add(i, 3n + i, 1.0)
    end
    for f in 1:n, g in max(1, f - 1):min(n, f + 1), a in 1:3, b in 1:3
        i, j = 3n + 3 * f - 3 + a, 3 * g - 3 + b
        add(i, j, a != b ? 0.0 : f != g ? k.stiffness : f == n ? -k.stiffness : -2k.stiffness)
        add(i, 3n + j, a == b && f == g ? -drag : 0.0)
    end
    return ChainJacobian(sparse(rows, cols, vals, 6n, 6n))
end

"""Simulate a chain of `n` masses shortly, with a change of the wind and a restart. Returns the integrator."""
function run_chain(n)
    kernel = ChainKernel(100.0)
    @variables position(t)[1:3, 1:n] velocity(t)[1:3, 1:n]
    start = [0.5, 1.0]
    @parameters wind[1:3] = zeros(3) gravity = 9.81 values[1:length(start)] = start
    eqs = [D(position) ~ velocity, D(velocity) ~ kernel(position, velocity, wind, gravity, values)]
    @named chain = System(eqs, t, [position, velocity], [wind, gravity, values])
    sys = complete(chain)
    expected = [vec(collect(position)); vec(collect(velocity))]
    all(variable_index(sys, v) == i for (i, v) in enumerate(expected)) ||
        error("the unknowns of MTK are not the positions, then the velocities, in order")
    ModelingToolkit.MTKParameters(sys, [wind => [1.0, 2.0, 3.0], gravity => 4.0, values => [5.0, 6.0]])
    jac = chain_jacobian(kernel, n, start[1])
    generated = ODEFunction{true}(sys)
    tgrad(dT, _u, _p, _t) = (fill!(dT, 0.0); nothing)
    f = ODEFunction{true}(generated.f; jac, tgrad, jac_prototype = jac.pattern, sys = generated.sys,
                          observed = generated.observed)
    u0 = [Float64[c == 1 ? i : 0.1c for i in 1:n for c in 1:3]; zeros(3n)]
    prob = implicit_problem(ODEProblem(f, u0, (0.0, 1e6), ModelingToolkit.MTKParameters(sys, [])))
    integrator = init(prob, DNordsieckBDF(; linsolve = SchurLU()); resume_dt_after_tstop = false, controller = nothing,
                      abstol = 1e-6, reltol = 1e-6, save_everystep = false)
    keep_stored_zeros!(integrator.cache)
    step!(integrator, 0.05, true)
    view(integrator.p.tunable, 1:3) .= [1.0, 0.0, 0.0]
    derivative_discontinuity!(integrator, false)
    stop = integrator.t + 0.05
    SciMLBase.add_tstop!(integrator, stop)
    while integrator.t < stop
        step!(integrator)
    end
    rates = zero(integrator.u)
    prob.f(rates, zero(rates), integrator.u, integrator.p, integrator.t)
    integrator.du .= .-rates
    SciMLBase.reinit!(integrator, copy(integrator.u); t0 = integrator.t, tf = 1e6, reset_dt = true)
    # jetls: disable-next=field/read/missing -- a false positive: it is not the integrator of a jump problem
    keep_stored_zeros!(integrator.cache)
    step!(integrator, 0.05, true)
    SciMLBase.check_error(integrator) == SciMLBase.ReturnCode.Success || error("chain: unstable")
    return integrator
end

"""Write and read a log with the numbers of parts and steps of examples/fly_2plate_kite.jl, and use the columns that it prints.
Returns the logger."""
function run_log()
    points, steps = 56, 241  # the start and 12 s with a dt of 0.05 s
    counts = (wings = 1, orients = 1, deflections = 3, pulleys = 2, winches = 1, tethers = 1, segments = 27, panels = 10)
    logger = Logger(points, steps; counts...)
    log!(logger, SysState(points; counts...))
    mktempdir() do path
        save_log(logger, "precompile"; path, metadata = Dict("description" => "", "lines" => ""))
        states = load_log(joinpath(path, "precompile.arrow")).syslog
        last(states.elevation), last(states.azimuth), last(states.heading), sum(first.(states.winch_force))
    end
    return logger
end

@compile_workload begin
    run_chain(4)
    run_log()
end
