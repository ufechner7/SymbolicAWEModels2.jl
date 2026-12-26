# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Replay the last simulation of kite.jl in 3D: the kite on its tether with its path, and the kite alone, enlarged. Beside
# them are the height of the kite, its azimuth and heading, the force of the tether and its length over the time. The
# button starts and pauses the replay, which runs in real time, and the slider selects a time. Reads output/kite.arrow, or
# runs kite.jl if there is no such file.
# The menu runs this script in a new Julia process, for the same reason as plot_saddle.jl.
#
#     bin/run_julia examples/plot_kite.jl

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using KiteUtils: load_log

log_file = joinpath(dirname(@__DIR__), "output", "kite.arrow")
isfile(log_file) || include("kite.jl")

using GLMakie
include("kite_figure.jl")

fig, row = plot_run(load_log(log_file), "kite.jl")
screen = display(fig)
isinteractive() || wait(screen)  # a script would close the window at its end
nothing
