# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# A menu to simulate, benchmark and plot the saddle form. In a session of bin/run_julia, type `menu()`.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using Markdown
using REPL.TerminalMenus

"""Run a single simulation and print the report. Leaves `model` and `sol` in the session."""
sim_saddle() = include(joinpath(@__DIR__, "saddle_form.jl"))

"""Run bin/bench for all solvers. It uses new Julia processes, so this session does not affect
the timings."""
function bench_saddle()
    println("Benchmark of 12 cases, this takes one to two minutes.\n")
    script = joinpath(dirname(@__DIR__), "bin", "bench")
    command = addenv(`$script`, "GRID" => "4 10 20", "PROBLEM" => "bench",
                     "SOLVER" => "fbdf fbdf_schur rodas5p rodas5p_schur")
    success(run(ignorestatus(command))) || println("The benchmark failed.")
    return nothing
end

"""Show the newest table of bin/bench."""
function show_saddle()
    directory = joinpath(dirname(@__DIR__), "output", "bench")
    files = isdir(directory) ? filter(endswith(".md"), readdir(directory)) : String[]
    if isempty(files)
        println("No results in output/bench yet: run bench_saddle first.")
        return nothing
    end
    newest = maximum(files)  # the names are timestamps
    println("output/bench/$newest\n")
    show(stdout, MIME("text/plain"), Markdown.parse_file(joinpath(directory, newest)))
    println()
    return nothing
end

"""Plot the net at the end of the last simulation in 3D. Loads GLMakie at the first call."""
plot_saddle() = include(joinpath(@__DIR__, "plot_saddle.jl"))

function saddle_menu()
    entries = ["sim_saddle:   run a single simulation" => sim_saddle,
               "bench_saddle: benchmark the solvers for g = 4, 10 and 20" => bench_saddle,
               "show_saddle:  show the newest result table" => show_saddle,
               "plot_saddle:  plot the last simulation in 3D" => plot_saddle]
    menu = RadioMenu([first.(entries); "quit"])
    while true
        choice = request("\nChoose what to run, or `q` to quit:", menu)
        choice in eachindex(entries) || break  # quit, or -1 for `q`
        println()
        last(entries[choice])()
    end
    println("Left the menu. Type `menu()` to open it again, or press <ctrl><d> to quit Julia.")
    return nothing
end

saddle_menu()
