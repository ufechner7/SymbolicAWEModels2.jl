# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Print the error of each log of the saddle form, one line per log, for bench_all.jl: the largest distance
# [m] of any node, at any sample, from its position in a reference solution.
#
#     julia --project=examples examples/saddle_errors.jl grid prestretch dyneema tolerance v_wind wind_interval log.arrow...
#
# The reference is this package with rodas5p_schur and a tolerance of 1e-8, or 100 times less than
# `tolerance` if that is smaller. The logs have single precision, so errors below about 1e-6 m are not exact.

using ComposableAWEModels
using KiteUtils: Arrow
include("wind.jl")
include("saddle_model.jl")
include("step_saddle.jl")

"""The positions of all nodes in a log, a matrix (nodes, 3) for each sample."""
function log_positions(file, times)
    log = Arrow.Table(file)
    length(log.time) == length(times) && all(isapprox.(log.time, times; atol = 1e-6)) ||
        error("$file: its samples are not those of the reference")
    return [Float64.([collect(x) collect(y) collect(z)]) for (x, y, z) in zip(log.X, log.Y, log.Z)]
end

"""The positions of all nodes in the reference solution, as those of `log_positions`, and the times."""
function reference_positions(grid, prestretch, dyneema, tolerance)
    file = joinpath(get_data_path(), "saddle_gridsize$grid.yaml")
    sam, n_steps = build_saddle(file; prestretch, dyneema, solver = "rodas5p_schur",
                                tolerance = min(1e-8, tolerance / 100))
    nodes = eachindex(sam.definition.points)
    positions() = stack(i -> run_value(sam, :points, i, :pos_w), nodes; dims = 1)
    samples = [positions()]
    fly!(sam, n_steps, () -> push!(samples, positions()))  # an error if the solver fails
    return samples, (0:n_steps) ./ sam.set.sample_freq
end

"""The largest distance [m] of a node between two lists of positions."""
largest_error(a, b) = maximum(maximum(sqrt.(sum(abs2, x - y; dims = 2))) for (x, y) in zip(a, b))

set_data_path(joinpath(dirname(@__DIR__), "data", "saddle_form"))
v_wind, wind_interval = parse.(Float64, ARGS[5:6])
reference, times = reference_positions(ARGS[1], parse(Bool, ARGS[2]), parse(Bool, ARGS[3]), parse(Float64, ARGS[4]))
for file in ARGS[7:end]
    println(round(largest_error(log_positions(file, times), reference); sigdigits = 2))
end
