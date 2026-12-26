# Copyright (c) 2025 2-Plate Kite Coupled Simulation
# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The kite with two plates and ContinuousAero, as in the example coupled_2plate_kite.jl of SymbolicAWEModels.jl: it flies
# 2 s straight ahead, then the lengths of its steering lines change slowly, to steer it to one side. The circulation of its
# 10 panels is solved after each step. The winch is braked, and there is no gravity.
#
#     bin/run_julia examples/coupled_2plate_kite.jl
#
# A log in the format of KiteUtils.jl is saved to output/2plate_kite.arrow. Read it with `load_log`, or plot it with
# plot_2plate_kite.jl. Its metadata contains a `description` of the test case, and the `lines` between the points.
# The solver is that of the setting solver in data/gui.yml, see select_solver of the menu; the other settings are those of
# the original, in test/data/2plate_kite. It differs from the original in three ways: the points have no
# body_frame_damping, which this package does not support yet; the tolerance is 1e-4 instead of 0.01, with which each solver
# flies another path; and the flight to the steady state is a part of the log. As there, the kite flies a loop that also
# leads below the height of the ground station, because the model has no ground.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

start_time = time()  # after activating the project
using SymbolicAWEModels2
using SymbolicAWEModels2: VortexStepMethod
include("gui_settings.jl")

set_data_path(joinpath(dirname(@__DIR__), "test", "data", "2plate_kite"))
solver = gui_setting("solver")
# the times [s] of the flight straight ahead, of the change of the lines and of the whole flight, and the change of each [m]
settle_time, ramp_time, sim_time, steering = 2.0, 2.0, 12.0, 0.1
dt, vsm_interval = 0.05, 1

"""The initialised model of the kite, with the brake of the winch on."""
function build_2plate_kite()
    set = Settings("system.yaml")
    set.solver, set.g_earth = solver, 0.0
    set.abs_tol = set.rel_tol = 1e-4
    definition, transforms = load_authoring(joinpath(get_data_path(), "particle_structural_geometry.yaml");
                                            name = "2plate_kite", set)
    foreach(point -> point.model.body_frame_damping = nothing, definition.points)
    definition.winches[:main_winch].model.brake = 1.0
    vsm_set = VortexStepMethod.VSMSettings(joinpath(get_data_path(), "vsm_settings.yaml"); data_prefix = false)
    only(vsm_set.wings).spanwise_panel_distribution = VortexStepMethod.BILLOWING  # the only one of ContinuousAero
    sam = SymbolicAWEModel(set, definition; transforms, vsm_set, aero = Dict(:main_wing => ContinuousAero()))
    init!(sam; prn = false)
    return sam
end

"""Simulate `steps` steps of `dt`, and log the start and each step."""
function fly_2plate_kite!(sam, logger, steps)
    state = SysState(sam)
    log!(logger, state)
    rest_left, rest_right = (run_value(sam, :segments, name, :rest_length) for name in (:kcu_steering_left, :kcu_steering_right))
    for step in 1:steps
        change = steering * clamp((step * dt - settle_time) / ramp_time, 0.0, 1.0)
        if change > 0
            set_run_value!(sam, :segments, :kcu_steering_left, :rest_length, rest_left - change)
            set_run_value!(sam, :segments, :kcu_steering_right, :rest_length, rest_right + change)
        end
        next_step!(sam; dt, vsm_interval)
        update_sys_state!(state, sam)
        log!(logger, state)
    end
    return nothing
end

build_time = @elapsed sam = build_2plate_kite()
steps = round(Int, sim_time / dt)
logger = Logger(sam, steps + 1)
first_time = @elapsed fly_2plate_kite!(sam, logger, steps)

runs, best_time = 3, first_time
for _ in 2:runs
    model, model_logger = build_2plate_kite(), Logger(sam, steps + 1)  # each run from the start, not timed
    global best_time = min(best_time, @elapsed fly_2plate_kite!(model, model_logger, steps))
end

"""The test case in words, for the plot."""
description = """
    The kite with two plates and 10 panels flies on a tether of 20 m, with the brake of the winch on.
    The wind blows along x, with $(sam.set.v_wind) m/s at all heights. There is no gravity and no ground.
    0 to $settle_time s: straight ahead.
    $settle_time to $(settle_time + ramp_time) s: the left steering line gets $steering m shorter, and the right one $steering m longer.
    From $(settle_time + ramp_time) s: the lines keep these lengths."""

output = joinpath(dirname(@__DIR__), "output")
mkpath(output)
lines = join((join(Int.(line.points), " ") for line in sam.definition.segments), ";")
save_log(logger, "2plate_kite"; path = output, metadata = Dict("description" => description, "lines" => lines))

let rounded(value) = round(value; digits = 2), stats = sam.integrator.stats,
    states = load_log(joinpath(output, "2plate_kite.arrow")).syslog, degrees(angle) = round(rad2deg(angle); digits = 1),
    forces = first.(states.winch_force)

    println("$(lowercase(solver)): $(stats.naccept) steps, $(stats.nreject) rejected")
    println("The kite ended at an elevation of $(degrees(last(states.elevation)))°, an azimuth of ",
            "$(degrees(last(states.azimuth)))° and a heading of $(degrees(last(states.heading)))°.")
    println("The force of the tether was $(rounded(sum(forces) / length(forces))) N on average and at most ",
            "$(rounded(maximum(forces))) N.")
    println("build $(rounded(build_time)) s, first run $(rounded(first_time)) s, best of $runs runs ",
            "$(rounded(1e3best_time)) ms, $(round(sim_time / best_time; sigdigits = 3)) times real time\n",
            "total $(rounded(time() - start_time)) s")
end
println("Saved the log output/2plate_kite.arrow.")
nothing
