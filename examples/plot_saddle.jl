# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Plot the net of the saddle form at the end of the simulation in 3D. Uses `model` and `sol` of the
# last run of saddle_form.jl in this session, or runs it if there is none.
#
#     bin/run_julia examples/plot_saddle.jl

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

if !(@isdefined(model) && @isdefined(sol))
    include("saddle_form.jl")
end

using GLMakie

"""A figure of the net of `model` at the end of the simulation `sol`."""
function plot_net(model, sol)
    mesh = model.mesh
    points = [Point3f(final_position(model, sol, i)) for i in eachindex(mesh.start)]
    fixed = mesh.free .== 0
    fig = Figure(size = (900, 700))
    ax = Axis3(fig[1, 1]; aspect = :data, xlabel = "x [m]", ylabel = "y [m]", zlabel = "z [m]",
               protrusions = (70, 30, 30, 30),  # room for the z label
               title = "$(model.name), $(model.solver), t = $(round(sol.t[end]; digits = 3)) s")
    linesegments!(ax, [points[i] for ends in mesh.springs for i in ends];
                  color = :gray40, label = "springs")
    scatter!(ax, points[.!fixed]; color = :dodgerblue, markersize = 8, label = "free nodes")
    scatter!(ax, points[fixed]; color = :firebrick, markersize = 12, label = "fixed nodes")
    Legend(fig[1, 2], ax)
    return fig
end

fig = plot_net(model, sol)
screen = display(fig)
isinteractive() || wait(screen)  # a script would close the window at its end
nothing
