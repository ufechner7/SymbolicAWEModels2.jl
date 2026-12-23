# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Print the error of each log of the saddle form, one line per log, for bench_all.jl: the largest distance
# [m] of any node, at any sample, from its position in a reference solution.
#
#     julia --project=examples examples/saddle_errors.jl grid prestretch dyneema tolerance v_wind wind_interval log.arrow...
#
# The reference is this package with rodas5p_schur and a tolerance of 1e-8, or 100 times less than
# `tolerance` if that is smaller. The logs have single precision, so errors below about 1e-6 m are not exact.

using SymbolicAWEModels2
using KiteUtils: Arrow
include("wind.jl")

"""The positions of all nodes in a log, a matrix (nodes, 3) for each sample."""
function log_positions(file, times)
    log = Arrow.Table(file)
    length(log.time) == length(times) && all(isapprox.(log.time, times; atol = 1e-6)) ||
        error("$file: its samples are not those of the reference")
    return [Float64.([collect(x) collect(y) collect(z)]) for (x, y, z) in zip(log.X, log.Y, log.Z)]
end

"""The positions of all nodes in the reference solution, as those of `log_positions`, and the times."""
function reference_positions(grid, prestretch, dyneema, tolerance, v_wind, wind_interval)
    data = joinpath(dirname(@__DIR__), "data", "saddle_form")
    model = load_model(data; file = joinpath(data, "saddle_gridsize$grid.yaml"), prestretch, dyneema,
                       solver = "rodas5p_schur", tolerance = min(1e-8, tolerance / 100))
    times = sample_times(model)
    wind = v_wind == 0 ? nothing : t -> gust_wind(v_wind, t)
    sol = simulate(model; saveat = times, wind, wind_interval)
    string(sol.retcode) == "Success" || error("the reference solution failed: $(sol.retcode)")
    mesh = model.mesh
    positions = map(sol.u) do u
        Float64[f == 0 ? start[c] : u[3 * (f - 1) + c] for (f, start) in zip(mesh.free, mesh.start), c in 1:3]
    end
    return positions, times
end

"""The largest distance [m] of a node between two lists of positions."""
largest_error(a, b) = maximum(maximum(sqrt.(sum(abs2, x - y; dims = 2))) for (x, y) in zip(a, b))

reference, times = reference_positions(ARGS[1], parse(Bool, ARGS[2]), parse(Bool, ARGS[3]),
                                       parse.(Float64, ARGS[4:6])...)
for file in ARGS[7:end]
    println(round(largest_error(log_positions(file, times), reference); sigdigits = 2))
end
