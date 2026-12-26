# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Compare the speed of this package and of the kernel backend of SymbolicAWEModels.jl for kites with ContinuousAero, and save
# a table to output/bench/<timestamp>.md, with the time to solve the circulation in a column of its own. Show it with
# show_bench_table of the menu. The simulations are those of system_speed.jl.
#
#     [V3_DATA=<folder>] bin/run_julia examples/bench_continuous_aero.jl
#
# It works as bench_kite.jl, with the same settings, but these are different:
#
#     KITES      the kites: "2plate", and "v3" for the V3 kite with 72 panels (default "2plate", and v3 with V3_DATA). With
#                "2plate_damped" and "v3_damped", the points have the body_frame_damping of their files, and
#                with "v3_z32" that of [0, 0, 32] 1/s instead
#     V3_DATA    the folder data of V3Kite.jl, with the file format of SymbolicAWEModels.jl 0.20, for the V3 kite

include("bench_systems.jl")

compare_with_saw("vsm", "Kites", split(get(ENV, "KITES", haskey(ENV, "V3_DATA") ? "2plate v3" : "2plate"));
                 skip = (_size, option) -> option == "monolith")
