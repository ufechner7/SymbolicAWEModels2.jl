# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# A lamp on a line between two poles, simulated with the API of SymbolicAWEModels.jl: a system of points and
# segments, read from data/hanging_line. First the line falls from its straight start and comes to rest, then the
# wind blows across it, and at last the wind stops and the line is tightened.
#
#     bin/run_julia examples/hanging_line.jl
#
# A log in the format of KiteUtils.jl is saved to output/hanging_line.arrow. Read it with `load_log`.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using ComposableAWEModels

set_data_path(joinpath(dirname(@__DIR__), "data", "hanging_line"))
set = Settings("system.yaml")
definition, transforms = load_authoring(joinpath(get_data_path(), "hanging_line.yaml"); name = "hanging_line", set)
sam = SymbolicAWEModel(set, definition; transforms)
init!(sam)

dt = 0.05            # the time between two rows of the log [s]
phase_time = 20.0    # the duration of each of the three phases [s]
steps = round(Int, phase_time / dt)
logger, state = Logger(sam, 3steps + 1), SysState(sam)
log!(logger, state)

"""Simulate `steps` steps of `dt` and log them. `before_step(i)` can change the model before step `i`."""
function run_phase!(sam, logger, state, steps, dt; before_step = _ -> nothing)
    for i in 1:steps
        before_step(i)
        next_step!(sam; dt)
        update_sys_state!(state, sam)
        log!(logger, state)
    end
    return nothing
end

"""Print where the lamp is, and the largest tension of the line."""
function report_line(title, sam)
    _, y, z = run_value(sam, :points, :lamp, :pos_w)
    tension = maximum(run_value(sam, :segments, k, :force) for k in eachindex(sam.definition.segments))
    println(rpad(title, 28), "height of the lamp ", round(z; digits = 2), " m, sideways ", round(y; digits = 2),
            " m, largest tension ", round(tension; digits = 1), " N")
    return nothing
end

run_phase!(sam, logger, state, steps, dt)
report_line("at rest:", sam)

set.v_wind = 15.0  # acts from the next step on
run_phase!(sam, logger, state, steps, dt)
report_line("wind of $(set.v_wind) m/s:", sam)

set.v_wind = 0.0
rest_length(i) = 1.1 - 0.08 * min(2i / steps, 1)  # of each segment [m], shortened in the first half of the phase
tighten(i) = foreach(k -> set_run_value!(sam, :segments, k, :rest_length, rest_length(i)),
                     eachindex(sam.definition.segments))
run_phase!(sam, logger, state, steps, dt; before_step = tighten)
report_line("tightened, without wind:", sam)

output = joinpath(dirname(@__DIR__), "output")
mkpath(output)
save_log(logger, "hanging_line"; path = output)
println("Saved the log output/hanging_line.arrow.")
nothing
