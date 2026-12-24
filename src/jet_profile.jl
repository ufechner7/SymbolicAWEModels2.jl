# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The wind profile CUSTOM_JET of AtmosphericModels.jl: a power law plus a Gaussian bump, the low-level
# jet, fitted to measured wind speeds. The derivatives for the fit come from ForwardDiff.

"""The wind speed [m/s] at the height `z` [m], for the coefficients (c, a, u, zc, s): the power law c zᵃ,
plus a jet of the speed u [m/s] at the height zc [m] with the width s [m]."""
@inline function jet_speed((c, a, u, zc, s), z)
    offset = (z - zc) / s
    return c * exp(a * log(z)) + u * exp(-0.5 * offset * offset)  # without powers, for `Lanes`
end

"""What is wrong with measured `speeds` [m/s] at `heights` [m] for `fit_jet`, or `nothing`."""
function jet_data_problem(heights, speeds)
    length(heights) == length(speeds) || return "as many heights as speeds"
    length(heights) >= 5 || return "at least five heights and speeds"
    allunique(heights) || return "heights that are all different"
    all(h -> 0 < h < Inf, heights) && all(v -> 0 < v < Inf, speeds) || return "positive heights and speeds"
    return nothing
end

"""The coefficients of [`jet_speed`](@ref) that fit the measured `speeds` [m/s] at `heights` [m].

A fit can end in a narrow peak between two heights instead of the jet. So it is repeated from other heights and
widths of the jet. The first start is that of AtmosphericModels.jl, and its fit is kept, to get the same
coefficients, unless another one has less than half of its squared error."""
function fit_jet(heights, speeds)
    residuals(p) = [jet_speed(p, z) for z in heights] .- speeds
    # the power law alone, a line in logarithms, and what it misses
    log_c, a = [ones(length(heights)) log.(heights)] \ log.(speeds)
    missed = speeds .- exp(log_c) .* heights .^ a
    peak = argmax(abs.(missed))
    range = maximum(heights) - minimum(heights)
    first_fit, first_error = least_squares(residuals, [exp(log_c), a, missed[peak], heights[peak], range / 4])
    others = [least_squares(residuals, [exp(log_c), a, missed[i], heights[i], range / part])
              for i in eachindex(heights) for part in (2, 4, 8, 16)]
    best_fit, best_error = argmin(last, others)
    p = best_error < first_error / 2 ? best_fit : first_fit
    return (p[1], p[2], p[3], p[4], abs(p[5]))
end

"""The `p` with the smallest sum of the squared `residuals(p)` near the start `p`, by the method of Levenberg and
Marquardt, and this sum."""
function least_squares(residuals, p; max_iter = 200, tol = 1e-10)
    lambda = 1e-3
    R, J = residuals(p), ForwardDiff.jacobian(residuals, p)
    for _ in 1:max_iter
        all(isfinite, J) || break
        JtJ = J' * J
        factors = lu(JtJ + lambda * Diagonal(JtJ); check = false)
        issuccess(factors) || break
        delta = -(factors \ (J' * R))
        next = p + delta
        R_next = residuals(next)
        if sum(abs2, R_next) < sum(abs2, R)
            p, R, J = next, R_next, ForwardDiff.jacobian(residuals, next)
            lambda = max(lambda / 10, 1e-12)
            norm(delta) < tol && break
        else
            lambda *= 10
        end
    end
    return p, sum(abs2, R)
end
