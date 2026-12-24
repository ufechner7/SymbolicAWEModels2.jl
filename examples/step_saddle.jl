# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Step the saddle form with the API of SymbolicAWEModels.jl, for saddle_form_saw.jl and saddle_form_api.jl. The
# functions work with both packages. They use gust_wind of wind.jl and the global variables `v_wind` and
# `wind_interval` of the script.

"""The times [s] at which the simulation of `n_steps` samples stops, after the start: the samples and the
changes of the wind. For each, the time to it from the one before, and if it is a sample."""
function stops(sam, n_steps)
    samples = (1:n_steps) ./ sam.set.sample_freq
    changes = v_wind == 0 ? Float64[] : wind_interval:wind_interval:last(samples)
    # rounded, so that a change at a sample is not a time just next to it
    times = sort!(unique(round.([samples; changes]; digits = 9)))
    is_sample = in(Set(round.(samples; digits = 9)))
    return collect(zip(times, round.(diff([0.0; times]); digits = 9), is_sample.(times)))
end

"""Simulate `n_steps` samples, and call `at_sample` at each."""
function fly!(sam, n_steps, at_sample = () -> nothing)
    for (time, dt, is_sample) in stops(sam, n_steps)
        if v_wind != 0  # the wind since the last change
            changed = floor((time - dt) / wind_interval + 1e-6) * wind_interval
            sam.set.wind_vec = gust_wind(v_wind, changed)
        end
        next_step!(sam; dt)
        is_sample && at_sample()
    end
    return nothing
end

"""Simulate `n_steps` samples, and return the positions and velocities of all points at the start and
at each sample, for the log."""
function sample_states!(sam, n_points, n_steps)
    state() = ([collect(run_value(sam, :points, i, :pos_w)) for i in 1:n_points],
               [collect(run_value(sam, :points, i, :vel_w)) for i in 1:n_points])
    states = [state()]
    fly!(sam, n_steps, () -> push!(states, state()))
    return states
end
