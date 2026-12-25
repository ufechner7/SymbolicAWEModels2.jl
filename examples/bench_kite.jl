# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Compare the speed of this package and of the kernel backend of SymbolicAWEModels.jl for kites with flat plates that are
# steered by the twist of their tips, and save a table to output/bench/<timestamp>.md. Show it with show_bench_table of the
# menu. The simulations are those of system_speed.jl.
#
#     bin/run_julia examples/bench_kite.jl
#
# It needs an installed checkout of SymbolicAWEModels.jl next to this repository, or in the environment variable
# SAW_PATH. Each case runs in a new process with one thread on one core, one after the other, without Julia's native
# code cache. For each system, the kernel backend of SymbolicAWEModels.jl comes first and uses the setting TOLERANCE. All
# others use the tolerance that gives them the same error, up to 10 % more or less. Settings are passed as environment
# variables:
#
#     KITES      kites and numbers of segments of the tether (default "kps4x6 kps4x50 wing20x6")
#     TOLERANCE  absolute and relative tolerance of the first case (default 1e-4)
#     RUNS       runs after the first (default 10)
#     CORE       the core to use (default 2); macOS cannot pin a process to a core

include("bench_systems.jl")

compare_with_saw("kite", "Kites", split(get(ENV, "KITES", "kps4x6 kps4x50 wing20x6"));
                 skip = (_size, option) -> option == "monolith")
