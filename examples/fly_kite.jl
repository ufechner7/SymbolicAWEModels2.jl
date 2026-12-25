# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The simulation of kite.jl and kite_saw.jl, which load a package and set the data path first. This file must work with
# both packages. It uses these variables of theirs:
#
#     start_time     the time() before loading the package
#     package        the module of the package
#     model_options  options of SymbolicAWEModel, such as the backend of SymbolicAWEModels.jl
#     log_name       the name of the log in output/
#     solver         the name of the solver, instead of the one in data/kps4/settings.yaml

include("kite_model.jl")

build_start = time()

"""The initialised model of the kite, with the brake of the winch on. It reads the settings again, because `kite_model`
sets the mass of the kite there to zero, after it has given it to the points."""
function build_kite()
    set = Settings("system.yaml")
    set.solver = solver
    definition, transforms = kite_model(set, "kps4", set.segments)
    sam = SymbolicAWEModel(set, definition; transforms, model_options...)
    init!(sam; prn = false)
    return sam
end

sam = build_kite()
set = sam.set
build_time = time() - build_start

# the heading to steer to [°], positive to the left of the kite, and the times of changes [s]
turn, left_at, right_at, straight_at, released_at = 50.0, 2.0, 7.0, 16.0, 20.0
# the twist of the tips for each unit of error of the heading, and its limit [rad]
gain, max_twist = 0.2, 0.06
# the pull of the motor [N] after the release: less than the force of the kite, so that it reels out
pull = 200.0

"""The heading to steer to [rad] at the `time` [s]."""
wanted_heading(time) = deg2rad(left_at <= time < right_at ? turn : right_at <= time < straight_at ? -turn : 0.0)

"""Simulate `steps` steps of 1 / set.sample_freq, and log the start and each step. A proportional controller of the heading
sets the twist of the tips before each step."""
function fly_kite!(sam, logger, steps)
    state = SysState(sam)
    set_values = [-pull * sam.set.drum_radius / sam.set.gear_ratio]  # no effect while the winch is braked
    log!(logger, state)
    for step in 1:steps
        time = (step - 1) / sam.set.sample_freq
        difference = rem2pi(wanted_heading(time) - state.heading, RoundNearest)
        steer!(sam, clamp(gain * difference, -max_twist, max_twist))
        time == released_at && set_run_value!(sam, :winches, :winch, :brake, false)
        next_step!(sam; set_values, vsm_interval = 0)
        update_sys_state!(state, sam)
        log!(logger, state)
    end
    return nothing
end

steps = 600
logger = Logger(sam, steps + 1)
first_time = @elapsed fly_kite!(sam, logger, steps)

runs, best_time = 3, first_time
for _ in 2:runs
    model, model_logger = build_kite(), Logger(sam, steps + 1)  # each run from the start, not timed
    global best_time = min(best_time, @elapsed fly_kite!(model, model_logger, steps))
end

"""The test case in words, for the plot."""
description = let short(value) = string(isinteger(value) ? Int(value) : round(value; digits = 2))
    """
    The four-point kite KPS4 with $(short(set.area)) m² flies on a tether of $(short(set.l_tethers[1])) m with $(set.segments) segments.
    The wind blows along x, with $(short(set.v_wind)) m/s at a height of $(short(set.h_ref)) m.
    The twist of its tips, up to $(short(round(rad2deg(max_twist); digits = 1)))°, steers its heading.
    0 to $(short(left_at)) s: straight ahead, with the brake of the winch on.
    $(short(left_at)) to $(short(right_at)) s: to a heading of $(short(turn))°, to the left of the kite.  $(short(right_at)) to $(short(straight_at)) s: to -$(short(turn))°, to its right.
    From $(short(straight_at)) s: back to 0°.  From $(short(released_at)) s: the brake is off, and the kite pulls out the tether."""
end

output = joinpath(dirname(@__DIR__), "output")
mkpath(output)
lines = join((join(Int.(line.points), " ") for line in sam.definition.segments), ";")
save_log(logger, log_name; path = output, metadata = Dict("description" => description, "lines" => lines))

let rounded(value) = round(value; digits = 2), whole(value) = round(Int, value), stats = sam.integrator.stats,
    states = load_log(joinpath(output, "$log_name.arrow")).syslog, azimuths = rad2deg.(states.azimuth),
    forces = first.(states.winch_force)

    println("$package.jl $(pkgversion(package)), $(lowercase(set.solver)): $(stats.naccept) steps, $(stats.nreject) rejected")
    println("The kite flew to azimuths of $(whole(minimum(azimuths)))° and $(whole(maximum(azimuths)))°, and ended at ",
            "$(whole(last(azimuths)))°.\nThe force of the tether was $(whole(sum(forces) / length(forces))) N on average and at most $(whole(maximum(forces))) N. ",
            "The kite pulled out ", rounded(first(last(states.l_tether)) - first(first(states.l_tether))), " m.")
    println("build $(rounded(build_time)) s, first run $(rounded(first_time)) s, best of $runs runs ",
            "$(rounded(1e3best_time)) ms, $(round(1e6best_time / stats.naccept; digits = 1)) µs per step\ntotal $(rounded(time() - start_time)) s")
end
println("Saved the log output/$log_name.arrow.")
nothing
