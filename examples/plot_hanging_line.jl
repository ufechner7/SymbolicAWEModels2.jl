# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Plot the last simulation of hanging_line.jl: the line in 3D at the start and at the end of each phase, and the
# height of the lamp, its position sideways and the largest tension over the time. Reads output/hanging_line.arrow,
# or runs hanging_line.jl if there is no such file.
# The menu runs this script in a new Julia process, for the same reason as plot_saddle.jl.
#
#     bin/run_julia examples/plot_hanging_line.jl

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using KiteUtils: load_log

log_file = joinpath(dirname(@__DIR__), "output", "hanging_line.arrow")
isfile(log_file) || include("hanging_line.jl")

using GLMakie

const PHASES = ["at rest", "in the wind", "tightened"]  # of equal length, see hanging_line.jl

"""A figure of the `log` of hanging_line.jl."""
function plot_line(log)
    states = log.syslog
    lamp = (length(states.X[1]) + 1) ÷ 2  # in the middle of the line
    fig = Figure(size = (1200, 750))

    ax = Axis3(fig[1:3, 1]; aspect = :data, xlabel = "x [m]", ylabel = "y [m]", zlabel = "z [m]",
               protrusions = (70, 30, 30, 30), title = "A lamp on a line between two poles")
    rows = round.(Int, range(1, length(states); length = length(PHASES) + 1))
    colors = [:gray60, :dodgerblue, :darkorange, :seagreen]
    for (row, label, color) in zip(rows, ["start"; PHASES], colors)
        points = Point3f.(states.X[row], states.Y[row], states.Z[row])  # each is joined to the next one
        lines!(ax, points; color, linewidth = 2, label = "$label, t = $(round(states.time[row]; digits = 1)) s")
        scatter!(ax, points; color, markersize = 6)
        scatter!(ax, points[lamp]; color, markersize = 16)
    end
    ends = Point3f[(states.X[1][i], states.Y[1][i], states.Z[1][i]) for i in (1, length(states.X[1]))]
    scatter!(ax, ends; color = :firebrick, markersize = 12, label = "poles")
    Legend(fig[4, 1], ax; orientation = :horizontal, nbanks = 2)

    curves = ["height of the lamp [m]" => [z[lamp] for z in states.Z],
              "lamp sideways [m]" => [y[lamp] for y in states.Y],
              "largest tension [N]" => maximum.(states.spring_force)]
    axes = map(enumerate(curves)) do (i, (ylabel, values))
        axis = Axis(fig[i, 2]; ylabel, xlabel = i == length(curves) ? "time [s]" : "")
        vlines!(axis, states.time[rows[2:end-1]]; color = :gray70, linestyle = :dash)  # between the phases
        lines!(axis, states.time, values; color = :black)
        return axis
    end
    linkxaxes!(axes...)
    return fig
end

fig = plot_line(load_log(log_file))
screen = display(fig)
isinteractive() || wait(screen)  # a script would close the window at its end
nothing
