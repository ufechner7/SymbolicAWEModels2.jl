# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# A menu to simulate, benchmark and plot the saddle form. In a session of bin/run_julia, type `menu()`.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using Markdown
using REPL.TerminalMenus

include("gui_settings.jl")

"""Run a single simulation with the selected settings, and print the report. Leaves
`model` and `sol` in the session."""
sim_saddle() = include(joinpath(@__DIR__, "saddle_form.jl"))

"""
Delete Julia's native code cache, which holds the code that earlier sessions compiled, for all
projects. It exists since Julia 1.14. The precompiled packages are not touched.
"""
function delete_objcache()
    version = "v$(VERSION.major).$(VERSION.minor)"
    directory = get(ENV, "JULIA_OBJCACHE_PATH",
                    joinpath(first(DEPOT_PATH), "cache", version, "objcache-lmdb1"))
    files = [joinpath(root, name) for (root, _, names) in walkdir(directory; onerror = Returns(nothing))
             for name in names if name in ("data.mdb", "lock.mdb")]
    foreach(rm, files)
    println(isempty(files) ? "No native code cache to delete." :
            "Deleted the native code cache in $directory.")
    return nothing
end

"""Run a single simulation without the native code cache, to see the full compile time. It uses a
new Julia process, because this session keeps its compiled code in memory. So it leaves no `model`
and `sol` here."""
function sim_saddle_clean()
    delete_objcache()
    script = joinpath(@__DIR__, "saddle_form.jl")
    command = `$(Base.julia_cmd()) --startup-file=no --project=$(@__DIR__) $script`
    success(run(ignorestatus(command))) || println("The simulation failed.")
    return nothing
end

"""The checkout of SymbolicAWEModels.jl: the environment variable SAW_PATH, or else a folder next to
this repository. `nothing` if there is none."""
function saw_directory()
    parent = dirname(dirname(@__DIR__))
    candidates = haskey(ENV, "SAW_PATH") ? [abspath(ENV["SAW_PATH"])] :
                 joinpath.(parent, ["SymbolicAWEModels.jl", "SymbolicAWEModels"])
    found = findfirst(dir -> isfile(joinpath(dir, "Project.toml")), candidates)
    return found === nothing ? nothing : candidates[found]
end

"""The simulation of sim_saddle with SymbolicAWEModels.jl, in a new Julia process with the project of
its checkout. Its solver is always FBDF. With `clean`, delete the native code cache first."""
function sim_saw(; clean = false)
    directory = saw_directory()
    if directory === nothing
        println("No checkout of SymbolicAWEModels.jl found. Clone it next to this repository, or set ",
                "SAW_PATH to its folder.")
        return nothing
    end
    clean && delete_objcache()
    println("Simulating with $directory, this can take a few minutes.")
    script = joinpath(@__DIR__, "saddle_form_saw.jl")
    command = `$(Base.julia_cmd()) --startup-file=no --project=$directory $script`
    success(run(ignorestatus(command))) || println("The simulation failed. Is $directory installed?")
    return nothing
end

"""The simulation of sim_saw without the native code cache, to see the full compile time."""
sim_saw_clean() = sim_saw(; clean = true)

"""The simulation of sim_saddle with CasADi from Python, see casadi/saddle_form.py. `uv` installs the
Python packages on the first call. Its solver is always Rodas5P. With `clean`, compile the C code
again."""
function sim_casadi(; clean = false)
    if Sys.which("uv") === nothing
        println("uv is not installed, see https://docs.astral.sh/uv/")
        return nothing
    end
    folder = joinpath(dirname(@__DIR__), "casadi")
    # without VIRTUAL_ENV, uv does not warn that it uses another environment than the active one
    command = addenv(`uv run --project $folder $(joinpath(folder, "saddle_form.py")) $(clean ? ["clean"] : [])`,
                     "VIRTUAL_ENV" => nothing)
    success(run(ignorestatus(command))) || println("The simulation failed.")
    return nothing
end

"""The simulation of sim_casadi without the compiled kernel of earlier runs, to see the full build
time."""
sim_casadi_clean() = sim_casadi(; clean = true)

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

const PAGE_STYLE = """
    :root { color-scheme: light dark; }
    body { font-family: system-ui, sans-serif; margin: 2rem; }
    table { border-collapse: collapse; font-variant-numeric: tabular-nums; }
    th, td { padding: 0.35rem 0.8rem; border-bottom: 1px solid #8886; }
    th { border-bottom: 2px solid #888; vertical-align: bottom; }
    tbody tr:hover { background: #8882; }
    """

"""Write `table`, parsed Markdown, as a web page to `file`."""
function write_page(file, title, table)
    write(file, """
        <!DOCTYPE html>
        <html lang="en">
        <head><meta charset="utf-8"><title>$title</title><style>
        $PAGE_STYLE</style></head>
        <body><h1>$title</h1>
        $(Markdown.html(table))
        </body>
        </html>
        """)
end

"""Open `file` in the default web browser. False if that is not possible."""
function open_browser(file)
    command = Sys.isapple() ? `open $file` : Sys.iswindows() ? `cmd /c start "" $file` : `xdg-open $file`
    Sys.which(first(command.exec)) === nothing && return false
    if Sys.islinux() && !haskey(ENV, "DISPLAY") && !haskey(ENV, "WAYLAND_DISPLAY")
        return false  # no desktop, such as over ssh
    end
    # do not wait: the command may run as long as the browser
    run(pipeline(detach(command); stdin = devnull, stdout = devnull, stderr = devnull); wait = false)
    return true
end

"""Show the newest table of bin/bench in the web browser, or here if there is none to open."""
function show_bench_table()
    directory = joinpath(dirname(@__DIR__), "output", "bench")
    files = isdir(directory) ? filter(endswith(".md"), readdir(directory)) : String[]
    if isempty(files)
        println("No results in output/bench yet: run bench_saddle first.")
        return nothing
    end
    newest = first(splitext(maximum(files)))  # the names are timestamps
    table = Markdown.parse_file(joinpath(directory, "$newest.md"))
    page = joinpath(directory, "$newest.html")
    write_page(page, "Saddle form benchmark $newest", table)
    if open_browser(page)
        println("Opened output/bench/$newest.html in the web browser.")
    else
        println("No web browser found. output/bench/$newest.md:\n")
        show(stdout, MIME("text/plain"), table)
        println()
    end
    return nothing
end

"""Plot the net at the end of the last simulation in 3D, from the newest log in output/, that of
sim_saddle, sim_saw or sim_casadi. It uses a new Julia process, because GLMakie
invalidates compiled code: the next simulation in this session would have to compile it again."""
function plot_saddle()
    output = joinpath(dirname(@__DIR__), "output")
    isdir(output) && any(endswith(".arrow"), readdir(output)) || sim_saddle()
    script = joinpath(@__DIR__, "plot_saddle.jl")
    command = `$(Base.julia_cmd()) --startup-file=no --project=$(@__DIR__) $script`
    # do not wait: the process runs as long as the window is open
    run(pipeline(detach(command); stdin = devnull, stdout = devnull, stderr); wait = false)
    println("The plot opens in its own window in a few seconds.")
    return nothing
end

"""Let the user select one of `options` for the setting `key` of sim_saddle in data/gui.yml."""
function select_setting(key, options)
    current = gui_setting(key)
    menu = RadioMenu([options; "cancel"])
    cursor = something(findfirst(==(current), options), 1)
    choice = request("Select $key (current: $current):", menu; cursor)
    if choice in eachindex(options)
        set_gui_setting(key, options[choice])
        println("$key is now $(options[choice]).")
    else  # cancel, or -1 for `q`
        println("$key is still $current.")
    end
    return nothing
end

"""Select the solver of sim_saddle."""
select_solver() = select_setting("solver", ["fbdf", "fbdf_schur", "rodas5p", "rodas5p_schur"])

"""Select if the springs of sim_saddle are pre-stretched."""
select_prestretch() = select_setting("prestretch", ["true", "false"])

"""Select the grid size of sim_saddle, one of those with a mesh file in data/saddle_form."""
function select_grid()
    files = readdir(joinpath(dirname(@__DIR__), "data", "saddle_form"))
    found = filter(!isnothing, match.(r"^saddle_gridsize(\d+)\.yaml$", files))
    return select_setting("grid", string.(sort([parse(Int, m[1]) for m in found])))
end

"""Select the absolute and relative tolerance of the solver, for sim_saddle, sim_saw and sim_casadi."""
select_tolerance() = select_setting("tolerance", ["0.01", "0.001", "0.0001", "1e-5", "1e-6"])

"""Select how often sim_saddle runs the simulation. With more than one run it reports the best time."""
select_runs() = select_setting("runs", ["1", "3", "5", "10", "20", "50"])

function saddle_menu()
    entries = ["select_solver:     select the solver of sim_saddle" => select_solver,
               "select_grid:       select the grid size of sim_saddle" => select_grid,
               "select_prestretch: select if the springs of sim_saddle are pre-stretched" => select_prestretch,
               "select_tolerance:  select the absolute and relative tolerance of the solver" => select_tolerance,
               "select_runs:       select the number of runs of sim_saddle" => select_runs,
               "sim_saddle:        run a single simulation" => sim_saddle,
               "sim_saddle_clean:  delete the native code cache, then simulate in a new process" => sim_saddle_clean,
               "sim_saw:           the same as sim_saddle, but with SymbolicAWEModels.jl in a new process" => sim_saw,
               "sim_saw_clean:     the same as sim_saddle_clean, but with SymbolicAWEModels.jl" => sim_saw_clean,
               "sim_casadi:        the same as sim_saddle, but with CasADi from Python" => sim_casadi,
               "sim_casadi_clean:  the same as sim_casadi, but compile the C code again" => sim_casadi_clean,
               "bench_saddle:      benchmark the solvers for g = 4, 10 and 20" => bench_saddle,
               "show_bench_table:  show the newest result table in the web browser" => show_bench_table,
               "plot_saddle:       plot the last simulation in 3D" => plot_saddle]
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
