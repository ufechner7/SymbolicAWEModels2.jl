# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Compare the speed of this package and of SymbolicAWEModels.jl for a mass on tethers with winches, and save a table to
# output/bench/<timestamp>.md. Show it with show_bench_table of the menu. The simulations are those of system_speed.jl.
#
#     bin/run_julia examples/bench_winch.jl
#
# It needs an installed checkout of SymbolicAWEModels.jl next to this repository, or in the environment variable
# SAW_PATH. Each case runs in a new process with one thread on one core, one after the other, without Julia's native
# code cache. The first case, FBDF of this package with the first system, uses the setting TOLERANCE. All others
# use the tolerance that gives them the same error, up to 10 % more or less. Settings are passed as environment variables:
#
#     WINCHES    numbers of winches and of segments of each tether (default "1x20 3x20 1x100 3x100"). The backend
#                monolith is only used for 1x20, because the others take very long to compile.
#     TOLERANCE  absolute and relative tolerance of the first case (default 1e-4)
#     RUNS       runs after the first (default 10)
#     CORE       the core to use (default 2); macOS cannot pin a process to a core

include("bench_systems.jl")

compare_with_saw("winch", "Winches", split(get(ENV, "WINCHES", "1x20 3x20 1x100 3x100"));
                 skip = (size, option) -> option == "monolith" && size != "1x20")
