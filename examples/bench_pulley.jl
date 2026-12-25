# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Compare the speed of this package and of SymbolicAWEModels.jl for systems with pulleys, and save a table to
# output/bench/<timestamp>.md. Show it with show_bench_table of the menu. The simulations are those of system_speed.jl.
#
#     bin/run_julia examples/bench_pulley.jl
#
# It needs an installed checkout of SymbolicAWEModels.jl next to this repository, or in the environment variable
# SAW_PATH. Each case runs in a new process with one thread on one core, one after the other, without Julia's native
# code cache. For each system, the kernel backend of SymbolicAWEModels.jl comes first and uses the setting TOLERANCE. All
# others use the tolerance that gives them the same error, up to 10 % more or less. Settings are passed as environment
# variables:
#
#     PULLEYS    numbers of pulleys (default "1 10")
#     TOLERANCE  absolute and relative tolerance of the first case (default 1e-4)
#     RUNS       runs after the first (default 10)
#     CORE       the core to use (default 2); macOS cannot pin a process to a core

include("bench_systems.jl")

compare_with_saw("pulley", "Pulleys", split(get(ENV, "PULLEYS", "1 10"));
                 skip = (_, option) -> option == "Rodas5P_schur")
