# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Step the saddle form with the API of SymbolicAWEModels.jl, for saddle_form.jl, saddle_form_saw.jl
# and saddle_errors.jl. The functions work with both packages. They use gust_wind of wind.jl and the
# global variables `v_wind` and `wind_interval` of the script.

using KiteUtils: Logger, SysState, log!, update_sys_state!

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

"""An empty log for `n_steps` samples of `sam` and its start, and the state to fill it with."""
new_log(sam, n_steps) = Logger(sam, n_steps + 1), SysState(sam)

"""Simulate `n_steps` samples, and log the start and each sample in memory: `log` is that of `new_log`."""
function fly_and_log!(sam, (logger, state), n_steps)
    log!(logger, state)
    fly!(sam, n_steps, () -> (update_sys_state!(state, sam); log!(logger, state)))
    return nothing
end

"""The positions and velocities of all points at each sample in the `logger`, for `write_log`."""
function logged_states(logger)
    vectors(x, y, z) = collect(zip(x, y, z))
    return [(vectors(logger.X_vec[i], logger.Y_vec[i], logger.Z_vec[i]),
             vectors(logger.VX_vec[i], logger.VY_vec[i], logger.VZ_vec[i])) for i in 1:logger.index-1]
end
