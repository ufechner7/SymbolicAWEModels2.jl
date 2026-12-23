# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Plot the net of the saddle form at the end of the last simulation in 3D. Reads the net that
# saddle_form.jl has saved to output/saddle_net.toml, or runs saddle_form.jl if there is none.
# The menu runs this script in a new Julia process: GLMakie invalidates compiled code of
# ModelingToolkit, so in the same session the next simulation would compile for half a minute.
#
#     bin/run_julia examples/plot_saddle.jl

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using TOML

net_file = joinpath(dirname(@__DIR__), "output", "saddle_net.toml")
isfile(net_file) || include("saddle_form.jl")

using GLMakie

"""A figure of `net`, as saved by saddle_form.jl."""
function plot_net(net)
    points = [Point3f(p) for p in net["nodes"]]
    fixed = Vector{Bool}(net["fixed"])
    fig = Figure(size = (900, 700))
    ax = Axis3(fig[1, 1]; aspect = :data, xlabel = "x [m]", ylabel = "y [m]", zlabel = "z [m]",
               protrusions = (70, 30, 30, 30),  # room for the z label
               title = "$(net["name"]), $(net["solver"]), t = $(round(net["time"]; digits = 3)) s")
    linesegments!(ax, [points[i] for ends in net["springs"] for i in ends];
                  color = :gray40, label = "springs")
    scatter!(ax, points[.!fixed]; color = :dodgerblue, markersize = 8, label = "free nodes")
    scatter!(ax, points[fixed]; color = :firebrick, markersize = 12, label = "fixed nodes")
    Legend(fig[1, 2], ax)
    return fig
end

fig = plot_net(TOML.parsefile(net_file))
screen = display(fig)
isinteractive() || wait(screen)  # a script would close the window at its end
nothing
