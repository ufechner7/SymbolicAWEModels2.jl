# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Turn a flying kite to another place in the sky again and again with `reposition!`, as `sim_reposition!` of
# SymbolicAWEModels.jl does. It is the kite with two plates and ContinuousAero, see coupled_2plate_kite.jl. In between, it flies
# without any control, and the torque of the winch holds the present force of the tether.
#
#     bin/run_julia examples/reposition.jl
#
# A log in the format of KiteUtils.jl is saved to output/reposition.arrow. Read it with `load_log`, or plot it with
# plot_reposition.jl. Its metadata contains a `description` of the test case, and the `lines` between the points.
# The solver is that of the setting solver in data/gui.yml, see select_solver of the menu.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using ComposableAWEModels
include("gui_settings.jl")
include("vsm_kite_model.jl")

# the time step, the time between two turns [s], and the elevation, azimuth and heading after each of them [°]
# without control, the kite soon turns to one side and dives, so the time is short
dt, interval = 0.05, 1.5
poses = [(45, 0, 0), (60, 20, 0), (45, -20, 0), (45, 0, 30), (30, 0, 0), (60, 0, -30)]

"""The initialised model of the kite. The winch is not braked."""
function build_kite()
    set_data_path(joinpath(dirname(@__DIR__), "test", "data", "2plate_kite"))
    (; set, definition, transforms, vsm_set, aero) = vsm_kite_model(ComposableAWEModels, "2plate_damped")
    set.solver, set.abs_tol, set.rel_tol = gui_setting("solver"), 1e-5, 1e-5
    foreach(winch -> winch.model.brake = 0.0, definition.winches)
    sam = SymbolicAWEModel(set, definition; transforms, vsm_set, aero)
    init!(sam; prn = false)
    return sam
end

"""The elevation, the azimuth and the heading of the kite [°]."""
pose_of(sam) = Tuple(round(rad2deg(run_value(sam, :wings, :main_wing, angle)); digits = 1) + 0.0  # not -0.0
                     for angle in (:elevation, :azimuth, :heading))

"""Turn the kite to each of the `poses`, let it fly for the `interval` after each turn, and log all steps."""
function fly_and_turn!(sam, logger)
    state = SysState(sam)
    transform = only(sam.transforms)
    for pose in poses
        before = pose_of(sam)
        transform.elevation, transform.azimuth, transform.heading = deg2rad.(pose)
        reposition!(sam)
        println("t = $(round(sam.integrator.t; digits = 1)) s: turned from $before to $(pose_of(sam))")
        for _ in 1:round(Int, interval / dt)
            next_step!(sam; dt, set_values = calc_steady_torque(sam))
            update_sys_state!(state, sam)
            log!(logger, state)
        end
    end
    return nothing
end

println("Elevation, azimuth and heading of the kite in degrees:")
sam = build_kite()
logger = Logger(sam, length(poses) * round(Int, interval / dt))
fly_and_turn!(sam, logger)
println("t = $(round(sam.integrator.t; digits = 1)) s: ended at $(pose_of(sam)), with a tether of ",
        "$(round(only(unstretched_length(sam)); digits = 1)) m")

"""The test case in words, for the plot."""
description = """
    The kite with two plates and 10 panels, in a wind of $(sam.set.v_wind) m/s along x.
    The torque of the winch holds the present force of the tether.
    Every $interval s, the kite is turned to another elevation, azimuth and heading:
    $(join(poses, ", ")) degrees."""

output = joinpath(dirname(@__DIR__), "output")
mkpath(output)
lines = join((join(Int.(line.points), " ") for line in sam.definition.segments), ";")
save_log(logger, "reposition"; path = output, metadata = Dict("description" => description, "lines" => lines))
println("Saved the log output/reposition.arrow.")
nothing
