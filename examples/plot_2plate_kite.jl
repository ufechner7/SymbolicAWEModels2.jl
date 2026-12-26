# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Replay the last simulation of coupled_2plate_kite.jl in 3D, as plot_kite.jl does for kite.jl, with the angle of attack
# instead of the length of the tether. Reads output/2plate_kite.arrow, or runs the simulation if there is no such file.
# The menu runs this script in a new Julia process, for the same reason as plot_saddle.jl.
#
#     bin/run_julia examples/plot_2plate_kite.jl

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using KiteUtils: load_log

log_file = joinpath(dirname(@__DIR__), "output", "2plate_kite.arrow")
isfile(log_file) || include("coupled_2plate_kite.jl")

using GLMakie
include("kite_figure.jl")

fig, row = plot_run(load_log(log_file), "coupled_2plate_kite.jl"; kite = 1:9, kcu = 9, ground = 10,
                    last_curve = "angle of attack [°]" => states -> rad2deg.(states.AoA))
screen = display(fig)
isinteractive() || wait(screen)  # a script would close the window at its end
nothing
