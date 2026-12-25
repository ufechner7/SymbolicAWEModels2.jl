# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Replay the last simulation of winch.jl, seen from the side, with the path of the mass. Beside it are the length of the
# tether, the speed of the winch, its force and the torque of the motor over the time. The button starts and pauses the
# replay, which runs in real time, and the slider selects a time. Reads output/winch.arrow, or runs winch.jl if there is
# no such file.
# The menu runs this script in a new Julia process, for the same reason as plot_saddle.jl.
#
#     bin/run_julia examples/plot_winch.jl

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using KiteUtils: load_log

log_file = joinpath(dirname(@__DIR__), "output", "winch.arrow")
isfile(log_file) || include("winch.jl")

using GLMakie
include("replay.jl")

"""A figure of the `log` of winch.jl. There, the first point is the drum, the last one the mass, and the others follow the
tether. The text at the bottom right is the `description` in the metadata of the log."""
function plot_run(log)
    states = log.syslog
    times, n_points = states.time, length(states.X[1])
    point(row, i) = Point2f(states.X[row][i], states.Z[row][i])
    fig = Figure(size = (1200, 800))

    ax = Axis(fig[1:4, 1]; aspect = DataAspect(), xlabel = "x [m]", ylabel = "z [m]", title = "A mass on a winch")
    lines!(ax, [point(row, n_points) for row in eachindex(times)]; color = (:black, 0.35), linewidth = 1)
    row = add_replay_controls!(fig, fig[5, 1], times)
    tether = @lift([point($row, i) for i in 1:n_points])
    lines!(ax, tether; color = :dodgerblue, linewidth = 2)
    scatter!(ax, tether; color = :dodgerblue, markersize = 7)  # the points between the segments
    scatter!(ax, point(1, 1); color = :firebrick, markersize = 14, label = "winch")
    scatter!(ax, @lift(point($row, n_points)); color = :seagreen, markersize = 18, marker = :rect, label = "mass")
    xlims!(ax, extrema(x for xs in states.X for x in xs) .+ (-2, 2))
    Legend(fig[6, 1], ax; orientation = :horizontal)

    lens = only.(states.l_tether)
    # not v_reelout: while the winch is braked, that is the speed from before
    middles, speeds = (times[1:end-1] .+ times[2:end]) ./ 2, diff(lens) ./ diff(times)
    curves = ["length [m]" => (times, lens), "speed [m/s]" => (middles, speeds),
              "force [N]" => (times, only.(states.winch_force)), "torque [Nm]" => (times, only.(states.set_torque))]
    axes = map(enumerate(curves)) do (k, (label, (x, y)))
        axis = Axis(fig[k, 2]; ylabel = label, xlabel = k == length(curves) ? "time [s]" : "")
        lines!(axis, x, y; color = :dodgerblue)
        vlines!(axis, @lift(times[$row]); color = (:black, 0.5), linestyle = :dash)
        axis
    end
    linkxaxes!(axes...)
    description = get(log.metadata, "description", "This log has no description. Run winch.jl again to add it.")
    Box(fig[5:6, 2]; color = (:black, 0.03), strokecolor = :gray, cornerradius = 4)
    Label(fig[5:6, 2], description; justification = :left, halign = :left, padding = (12, 12, 8, 8))
    colsize!(fig.layout, 2, Relative(0.6))
    rowsize!(fig.layout, 6, 60)  # enough for the description
    return fig
end

fig = plot_run(load_log(log_file))
screen = display(fig)
isinteractive() || wait(screen)  # a script would close the window at its end
nothing
