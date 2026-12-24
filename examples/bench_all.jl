# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Compare CasADi and SymbolicAWEModels2: run sim_casadi_clean and sim_saddle_clean with the settings of
# data/gui.yml, and save a table to output/bench/<timestamp>.md.
# With the environment variable SAW=true, also run sim_saw_clean, for SymbolicAWEModels.jl, with both of its
# backends, monolith and kernel, whatever saw_backend says. This is off by default, because it is slow.
# Show it with show_bench_table of the menu.
#
#     [SAW=true] bin/run_julia examples/bench_all.jl
#
# All simulations run on one core, with one thread: core 2, or that of the environment variable CORE,
# as in bin/bench. macOS cannot pin a process to a core.
#
# The numbers are read from what the simulations print. Setup and first run include compilation, but
# not loading the packages. The runs include logging the states at each sample in memory, but not writing
# the file. The error is that of the saved logs, see saddle_errors.jl.

include("gui_settings.jl")
include("simulations.jl")

"""Call `f`, and return what it and its processes print to stdout, which is also shown."""
function shown_output(f)
    terminal, pipe, text = stdout, Pipe(), IOBuffer()
    Base.link_pipe!(pipe; reader_supports_async = true, writer_supports_async = true)
    reader = @async for line in eachline(pipe; keep = true)
        print(terminal, line)
        print(text, line)
    end
    try
        redirect_stdout(f, pipe)
    finally
        close(pipe.in)
        wait(reader)
    end
    return String(take!(text))
end

"""The row of the table for the printed `text` of a simulation, without the error, and the log that it
saved. `nothing` if its results are missing."""
function result_row(package, text)
    number = raw"([\d.]+(?:e[+-]?\d+)?)"
    steps = match(r"^(\w+): (\d+) steps, (\d+) rejected"m, text)
    times = match(Regex("^build $number s, first run $number (m?s)" *
                        "(?:, best of \\d+ runs $number ms, $number µs per step)?", "m"), text)
    moved = match(Regex("^displacement: max $number m", "m"), text)
    tolerance = match(r"^tolerance: ([\d.e-]+)"m, text)
    log = match(r"^Saved the log (.+\.arrow)\.$"m, text)
    any(isnothing, (steps, times, moved, tolerance, log)) && return nothing
    setup = parse(Float64, times[1])
    first_run = parse(Float64, times[2]) / (times[3] == "ms" ? 1000 : 1)
    row = (package, steps[1], tolerance[1], steps[2], steps[3], setup, round(first_run; digits = 3),
           round(setup + first_run; digits = 2), something(times[4], "-"), something(times[5], "-"),
           moved[1])
    return "| $(join(row, " | "))", joinpath(dirname(@__DIR__), log[1])
end

"""The errors [m] of the `logs` of the `problem`, the first arguments of saddle_errors.jl, as text, from a new process because this one may lack the packages."""
function log_errors(logs, problem, core)
    println("\n--- Comparing the logs with a reference solution")
    script = joinpath(@__DIR__, "saddle_errors.jl")
    command = `$(Base.julia_cmd()) --startup-file=no --project=$(@__DIR__) $script $problem $logs`
    text = IOBuffer()
    process = run(pipeline(ignorestatus(on_core(command, core)); stdout = text))
    success(process) && return split(String(take!(text)))
    println("The comparison failed.")
    return fill("-", length(logs))
end

"""The commit of the git repository in `directory`, and whether it has local changes."""
function commit(directory)
    hash = readchomp(`git -C $directory rev-parse --short HEAD`)
    return hash * (success(`git -C $directory diff --quiet HEAD`) ? "" : " with local changes")
end

"""Run the `simulations`, pairs of a package name and a function, each on the processor
`core`, and save the table to `directory`. `with_saw` tells if SymbolicAWEModels.jl is among them."""
function compare_packages(simulations, core, directory; with_saw)
    grid, prestretch, dyneema, runs = gui_setting.(("grid", "prestretch", "dyneema", "runs"))
    v_wind, wind_interval = gui_setting.(("v_wind", "wind_interval"))
    wind = parse(Float64, v_wind) == 0 ? "no wind" : "wind $v_wind m/s, changing every $wind_interval s"
    dyneema == "true" && (prestretch = "true")  # as in src/read_yaml.jl
    # the smallest, because the reference solution has to be more accurate than all of them
    tolerance = min(parse(Float64, gui_setting("tolerance")), own_tolerance("casadi_tolerance"))
    with_saw && (tolerance = min(tolerance, own_tolerance("saw_tolerance")))
    versions = "Julia $VERSION, SymbolicAWEModels2 $(commit(dirname(@__DIR__)))"
    saw = with_saw ? saw_directory() : nothing
    saw === nothing || (versions *= ", SymbolicAWEModels.jl $(commit(saw))")
    rows, logs, failed = String[], String[], String[]
    log_directory = mktempdir()  # copies of the logs, because two simulations can write the same file
    for (package, simulate) in simulations
        println("\n--- $package")
        result = result_row(package, shown_output(() -> simulate(; core)))
        if result === nothing
            push!(failed, package)
        else
            push!(rows, result[1])
            push!(logs, cp(result[2], joinpath(log_directory, "$(length(rows)).arrow")))
        end
    end
    if isempty(rows)
        println("\nAll simulations failed, no table saved.")
        return nothing
    end
    rows .*= " | " .* log_errors(logs, [grid, prestretch, dyneema, string(tolerance), v_wind, wind_interval], core) .* " |"
    table = """
        $versions

        Problem: grid $grid, prestretch $prestretch, dyneema $dyneema, $wind; without Julia's native code cache and earlier C code; $(core === nothing ? "not pinned to a core" : "one thread on core $core")

        | package | solver | tolerance | steps | rejected | setup [s] | first run [s] | setup + first run [s] | best of $runs runs [ms] | per step [µs] | max. displacement [m] | max. error [m] |
        |---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
        $(join(rows, "\n"))
        """
    table *= "\nMax. error: the largest distance of any node, at any sample, from a reference solution with a " *
             "tolerance of at most 1e-8, computed with SymbolicAWEModels2\n\nThe times of the runs include logging in memory, not writing the file.\n"
    isempty(failed) || (table *= "\nFailed: $(join(failed, ", "))\n")
    mkpath(directory)
    file = joinpath(directory, Libc.strftime("%Y%m%d-%H%M%S", time()) * ".md")
    write(file, table)
    println("\n", table, "\nSaved to $(relpath(file, dirname(@__DIR__))). Show it with show_bench_table.")
    return nothing
end

let with_saw = parse(Bool, get(ENV, "SAW", "false"))
    simulations = Pair{String, Function}["CasADi" => sim_casadi_clean, "SymbolicAWEModels2" => sim_saddle_clean]
    with_saw && push!(simulations,
        "SymbolicAWEModels.jl (monolith)" => (; core) -> sim_saw_clean(; core, backend = "monolith"),
        "SymbolicAWEModels.jl (kernel)" => (; core) -> sim_saw_clean(; core, backend = "kernel"))
    compare_packages(simulations, Sys.isapple() ? nothing : parse(Int, get(ENV, "CORE", "2")),
                     joinpath(dirname(@__DIR__), "output", "bench"); with_saw)
end
