# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Plot the net of the saddle form at the end of the last simulation in 3D. Reads the newest log in
# output/, of saddle_form.jl, saddle_form_api.jl, saddle_form_saw.jl or casadi/saddle_form.py, or runs
# saddle_form.jl if there is none.
# The menu runs this script in a new Julia process: GLMakie invalidates compiled code of
# ModelingToolkit, so in the same session the next simulation would compile for half a minute.
#
#     bin/run_julia examples/plot_saddle.jl

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using KiteUtils: load_log

"""The path of the log of the saddle form in output/ that was written last, or `nothing` if there is none."""
function newest_log()
    directory = joinpath(dirname(@__DIR__), "output")
    isdir(directory) || return nothing
    logs = filter(file -> startswith(basename(file), "saddle_form") && endswith(file, ".arrow"),
                  readdir(directory; join = true))
    return isempty(logs) ? nothing : argmax(mtime, logs)
end

newest_log() === nothing && include("saddle_form.jl")

using GLMakie

"""A figure of the last state in `log`, as saved by `write_log` in src/log.jl."""
function plot_net(log)
    info = log.metadata
    haskey(info, "springs") || error("the log $(log.name) has no springs: it is not of the saddle form")
    springs = [parse.(Int, split(ends)) for ends in split(info["springs"], ";")]
    state = log.syslog[end]
    points = Point3f.(state.X, state.Y, state.Z)
    fixed = in(parse.(Int, split(info["fixed"]))).(eachindex(points))
    fig = Figure(size = (900, 700))
    ax = Axis3(fig[1, 1]; aspect = :data, xlabel = "x [m]", ylabel = "y [m]", zlabel = "z [m]",
               protrusions = (70, 30, 30, 30),  # room for the z label
               title = "$(info["name"]), $(info["solver"]), t = $(round(state.time; digits = 3)) s")
    linesegments!(ax, [points[i] for ends in springs for i in ends];
                  color = :gray40, label = "springs")
    scatter!(ax, points[.!fixed]; color = :dodgerblue, markersize = 8, label = "free nodes")
    scatter!(ax, points[fixed]; color = :firebrick, markersize = 12, label = "fixed nodes")
    Legend(fig[1, 2], ax)
    return fig
end

fig = plot_net(load_log(newest_log()))
screen = display(fig)
isinteractive() || wait(screen)  # a script would close the window at its end
nothing
