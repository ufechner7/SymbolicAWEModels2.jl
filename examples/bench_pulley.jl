# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Compare the speed of this package and of SymbolicAWEModels.jl for systems with pulleys, and save a table to
# output/bench/<timestamp>.md. Show it with show_bench_table of the menu. The simulations are those of pulley_speed.jl.
#
#     bin/run_julia examples/bench_pulley.jl
#
# It needs an installed checkout of SymbolicAWEModels.jl next to this repository, or in the environment variable
# SAW_PATH. Each case runs in a new process with one thread on one core, one after the other, without Julia's native
# code cache. Settings are passed as environment variables:
#
#     PULLEYS    numbers of pulleys (default "1 10")
#     TOLERANCE  absolute and relative tolerance of the solvers (default 1e-6)
#     RUNS       runs after the first (default 10)
#     CORE       the core to use (default 2); macOS cannot pin a process to a core

include("simulations.jl")

const CASES = ["SymbolicAWEModels2" => "FBDF", "SymbolicAWEModels2" => "FBDF_schur",
               "SymbolicAWEModels" => "monolith", "SymbolicAWEModels" => "kernel"]

"""Run pulley_speed.jl. Returns its numbers, and the positions of all points at each sample, or `nothing` if it failed."""
function time_pulleys(package, option, project, pulleys, tolerance, runs, core)
    file, script = tempname(), joinpath(@__DIR__, "pulley_speed.jl")
    command = `$(Base.julia_cmd()) --startup-file=no --project=$project $script $package:$option $pulleys $tolerance $runs $file`
    command = on_core(addenv(command, "JULIA_OBJCACHE" => "0"), core)
    text = IOBuffer()
    success(run(pipeline(ignorestatus(command); stdout = text))) || return nothing
    line = only(filter(startswith("RESULT "), split(String(take!(text)), '\n')))
    positions = reinterpret(Float64, read(file))
    return parse.(Float64, split(line)[2:end]), reshape(positions, 3, :)
end

"""The largest distance [m] of any point at any sample."""
distance(a, b) = maximum(sqrt.(sum(abs2, a - b; dims = 1)))

function compare_pulleys(saw)
    sizes = parse.(Int, split(get(ENV, "PULLEYS", "1 10")))
    tolerance, runs = parse(Float64, get(ENV, "TOLERANCE", "1e-6")), parse(Int, get(ENV, "RUNS", "10"))
    core = Sys.isapple() ? nothing : parse(Int, get(ENV, "CORE", "2"))
    commit(directory) = readchomp(`git -C $directory describe --always --dirty --exclude="*"`)
    rows = String[]
    for pulleys in sizes
        reference = time_pulleys("SymbolicAWEModels2", "FBDF", @__DIR__, pulleys, min(1e-9, tolerance / 100), 0, core)
        reference === nothing && error("the reference solution failed")
        for (package, option) in CASES
            println("$pulleys pulleys, $package, $option")
            project = package == "SymbolicAWEModels" ? saw : @__DIR__
            result = time_pulleys(package, option, project, pulleys, tolerance, runs, core)
            if result === nothing
                push!(rows, "| $pulleys | $package.jl | $option | failed |" * " |"^6)
                continue
            end
            (setup, first_run, best, steps, rejected), positions = result
            row = (pulleys, "$package.jl", option, Int(steps), Int(rejected), round(setup; digits = 1),
                   round(first_run; digits = 2), round(1e3best; digits = 2), round(1e6best / steps; digits = 2),
                   round(distance(positions, last(reference)); sigdigits = 2))
            push!(rows, "| $(join(row, " | ")) |")
        end
    end
    table = """
        Pulleys: Julia $VERSION, SymbolicAWEModels2.jl $(commit(dirname(@__DIR__))), SymbolicAWEModels.jl $(commit(saw)), \
        $(Sys.cpu_info()[1].model)

        Simulated time 5 s with 100 samples, tolerance $tolerance, one thread$(core === nothing ? "" : " on core $core")

        | pulleys | package | solver or backend | steps | rejected | setup [s] | first run [s] | best of $runs runs [ms] | per step [µs] | max. error [m] |
        |---:|---|---|---:|---:|---:|---:|---:|---:|---:|
        $(join(rows, "\n"))

        SymbolicAWEModels.jl uses FBDF. Setup and first run include compilation, but not loading the package. The error \
        is the largest distance of any point, at any sample, from a solution of SymbolicAWEModels2 with a tolerance of \
        at most 1e-9.
        """
    file = joinpath(dirname(@__DIR__), "output", "bench", Libc.strftime("%Y%m%d-%H%M%S", time()) * ".md")
    mkpath(dirname(file))
    write(file, table)
    println("\n", table, "\nSaved to $(relpath(file, dirname(@__DIR__))).")
    return nothing
end

let saw = saw_directory()
    saw === nothing && error("no checkout of SymbolicAWEModels.jl found, see the start of this file")
    check_saw(saw)
    compare_pulleys(saw)
end
