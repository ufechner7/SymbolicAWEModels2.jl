# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# A menu to simulate, benchmark and plot the saddle form, and to run the examples of the
# hanging line, of the pulley, of the winch and of the kite.
# In a session of bin/run_julia, type `menu()`.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using Markdown
using REPL.TerminalMenus

include("gui_settings.jl")
include("simulations.jl")

"""Run a single simulation with the selected settings, and print the report. Leaves
`sam` and `sam_log` in the session."""
sim_saddle() = include(joinpath(@__DIR__, "saddle_form.jl"))

"""Simulate a lamp on a line between two poles, with the API of SymbolicAWEModels.jl. It does not use the selected
settings, but those in data/hanging_line. Leaves `sam` and `logger` in the session."""
sim_hanging_line() = include(joinpath(@__DIR__, "hanging_line.jl"))

"""Simulate a pulley on a rope between two anchors, as the example of SymbolicAWEModels.jl, with the settings in
data/pulley. Leaves `sam` and `logger` in the session."""
sim_pulley() = include(joinpath(@__DIR__, "pulley.jl"))

"""Simulate a mass that a winch lowers and lifts, with the selected solver and the settings in data/winch. Leaves `sam`
and `logger` in the session."""
sim_winch() = include(joinpath(@__DIR__, "winch.jl"))

"""Simulate a kite that is steered to the left and to the right, with the selected solver and the settings in data/kps4.
Leaves `sam` and `logger` in the session."""
sim_kite() = include(joinpath(@__DIR__, "kite.jl"))

"""Simulate the kite with two plates and `ContinuousAero`, the example coupled_2plate_kite.jl of SymbolicAWEModels.jl, with the
selected solver and the settings in test/data/2plate_kite. Leaves `sam` and `logger` in the session."""
sim_2plate_kite() = include(joinpath(@__DIR__, "coupled_2plate_kite.jl"))

"""Turn the kite with two plates to several places in the sky with `reposition!`, with the selected solver. Leaves `sam` and
`logger` in the session."""
sim_reposition() = include(joinpath(@__DIR__, "reposition.jl"))

"""Run bin/bench for all solvers. It uses new Julia processes, so this session does not affect
the timings."""
function bench_saddle()
    println("Benchmark of 18 cases, this takes two to three minutes.\n")
    script = joinpath(dirname(@__DIR__), "bin", "bench")
    command = addenv(`$script`, "GRID" => "4 10 20", "PROBLEM" => "bench",
                     "SOLVER" => "fbdf fbdf_schur rodas5p rodas5p_schur dnordsieckbdf dnordsieckbdf_schur")
    success(run(ignorestatus(command))) || println("The benchmark failed.")
    return nothing
end

"""Compare the packages: run sim_casadi_clean and sim_saddle_clean, with SAW=true also sim_saw_clean, and write a table for
show_bench_table."""
bench_all() = include(joinpath(@__DIR__, "bench_all.jl"))

"""Compare the speed of this package and of SymbolicAWEModels.jl for pulleys, in new processes."""
bench_pulley() = include(joinpath(@__DIR__, "bench_pulley.jl"))

"""The same as [`bench_pulley`](@ref) for winches."""
bench_winch() = include(joinpath(@__DIR__, "bench_winch.jl"))

"""The same as [`bench_pulley`](@ref) for kites with flat plates."""
bench_kite() = include(joinpath(@__DIR__, "bench_kite.jl"))

"""The same as [`bench_pulley`](@ref) for kites with `ContinuousAero`."""
bench_continuous_aero() = include(joinpath(@__DIR__, "bench_continuous_aero.jl"))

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

"""Show the newest table of bench_saddle, bench_all, bench_pulley, bench_winch, bench_kite,
bench_continuous_aero or bin/bench in the web browser,
or here if there is none to open."""
function show_bench_table()
    directory = joinpath(dirname(@__DIR__), "output", "bench")
    files = isdir(directory) ? filter(endswith(".md"), readdir(directory)) : String[]
    if isempty(files)
        println("No results in output/bench yet: run one of the benchmarks first.")
        return nothing
    end
    newest = first(splitext(maximum(files)))  # the names are timestamps
    table = Markdown.parse_file(joinpath(directory, "$newest.md"))
    page = joinpath(directory, "$newest.html")
    write_page(page, "Benchmark $newest", table)
    if open_browser(page)
        println("Opened output/bench/$newest.html in the web browser.")
    else
        println("No web browser found. output/bench/$newest.md:\n")
        show(stdout, MIME("text/plain"), table)
        println()
    end
    return nothing
end

"""Build the documentation in a new Julia process, and open it in the web browser. The code of its tutorials runs, too."""
function build_docu()
    root = dirname(@__DIR__)
    println("Building the documentation, this takes about half a minute.\n")
    command = `$(Base.julia_cmd()) --startup-file=no --project=$(joinpath(root, "docs")) $(joinpath(root, "docs", "make.jl"))`
    if !success(run(ignorestatus(command)))
        println("\nThe documentation could not be built. If packages are missing, install them with\n",
                "bin/install -i, which asks for the docs environment, or in a terminal:\n",
                "    julia --project=docs -e 'using Pkg; Pkg.instantiate()'")
        return nothing
    end
    page = joinpath(root, "docs", "build", "index.html")
    println(open_browser(page) ? "\nOpened docs/build/index.html in the web browser." :
            "\nNo web browser found. The documentation is in docs/build/index.html.")
    return nothing
end

"""Plot the net at the end of the last simulation in 3D, from the newest log in output/, that of
sim_saddle, sim_saw or sim_casadi. It uses a new Julia process, because GLMakie
invalidates compiled code: the next simulation in this session would have to compile it again."""
function plot_saddle()
    output = joinpath(dirname(@__DIR__), "output")
    is_log(file) = startswith(file, "saddle_form") && endswith(file, ".arrow")
    isdir(output) && any(is_log, readdir(output)) || sim_saddle()
    return open_plot("plot_saddle.jl")
end

"""Plot and replay the last simulation of sim_hanging_line, also in a new Julia process."""
function plot_hanging_line()
    isfile(joinpath(dirname(@__DIR__), "output", "hanging_line.arrow")) || sim_hanging_line()
    return open_plot("plot_hanging_line.jl")
end

"""Replay the last simulation of sim_pulley, also in a new Julia process."""
function plot_pulley()
    isfile(joinpath(dirname(@__DIR__), "output", "pulley.arrow")) || sim_pulley()
    return open_plot("plot_pulley.jl")
end

"""Replay the last simulation of sim_winch, also in a new Julia process."""
function plot_winch()
    isfile(joinpath(dirname(@__DIR__), "output", "winch.arrow")) || sim_winch()
    return open_plot("plot_winch.jl")
end

"""Replay the last simulation of sim_kite, also in a new Julia process."""
function plot_kite()
    isfile(joinpath(dirname(@__DIR__), "output", "kite.arrow")) || sim_kite()
    return open_plot("plot_kite.jl")
end

"""Replay the last simulation of sim_2plate_kite, also in a new Julia process."""
function plot_2plate_kite()
    isfile(joinpath(dirname(@__DIR__), "output", "2plate_kite.arrow")) || sim_2plate_kite()
    return open_plot("plot_2plate_kite.jl")
end

"""Replay the last simulation of sim_reposition, also in a new Julia process."""
function plot_reposition()
    isfile(joinpath(dirname(@__DIR__), "output", "reposition.arrow")) || sim_reposition()
    return open_plot("plot_reposition.jl")
end

"""Run the script `name` of this folder, which opens a window, in a new Julia process."""
function open_plot(name)
    script = joinpath(@__DIR__, name)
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

"""Select the solver of sim_saddle, sim_winch, sim_kite, sim_2plate_kite and sim_reposition, also of those with _clean."""
select_solver() = select_setting("solver", ["fbdf", "fbdf_schur", "rodas5p", "rodas5p_schur", "dnordsieckbdf", "dnordsieckbdf_schur"])

"""Select if the springs of sim_saddle are pre-stretched."""
select_prestretch() = select_setting("prestretch", ["true", "false"])

"""Select if the springs are those of a Dyneema tether, then always pre-stretched, for sim_saddle, sim_saw and sim_casadi."""
select_dyneema() = select_setting("dyneema", ["true", "false"])

"""Select the mean speed [m/s] of a gusty wind, 0 for none, for sim_saddle, sim_saw and sim_casadi."""
select_wind() = select_setting("v_wind", ["0", "5", "10", "15", "20"])

"""Select how often the wind changes, the time [s] between two changes."""
select_wind_interval() = select_setting("wind_interval", ["0.01", "0.02", "0.05", "0.1"])

"""Select the grid size of sim_saddle, one of those with a mesh file in data/saddle_form."""
function select_grid()
    files = readdir(joinpath(dirname(@__DIR__), "data", "saddle_form"))
    found = filter(!isnothing, match.(r"^saddle_gridsize(\d+)\.yaml$", files))
    return select_setting("grid", string.(sort([parse(Int, m[1]) for m in found])))
end

"""Select the absolute and relative tolerance of the solver, for sim_saddle, sim_saw and sim_casadi."""
select_tolerance() =
    select_setting("tolerance", ["0.015", "0.01", "0.0016", "0.001", "1.2e-4", "0.0001", "1e-5", "1e-6"])

"""Select the tolerance of sim_saw, if it shall differ from that of sim_saddle, for example for a similar error
when sim_saddle uses Rodas5P: the solver of sim_saw is always FBDF."""
select_saw_tolerance() =
    select_setting("saw_tolerance", ["same", "0.01", "0.001", "0.0001", "1e-5", "1e-6"])

"""Select the tolerance of sim_casadi, if it shall differ from that of the others, for example for a similar
error: its solver Rodas5P is more accurate than FBDF at the same tolerance."""
select_casadi_tolerance() =
    select_setting("casadi_tolerance", ["same", "0.01", "0.005", "0.0016", "0.001", "0.0001", "8e-5", "1e-5", "1e-6"])

"""Select how often sim_saddle runs the simulation. With more than one run it reports the best time."""
select_runs() = select_setting("runs", ["1", "3", "5", "10", "20", "50"])

"""Set all settings to those of data/gui.yml.default, after a confirmation."""
function reset_defaults()
    choice = request("Replace all settings by the defaults?", RadioMenu(["cancel", "reset"]))
    if choice == 2
        reset_gui()
        println("All settings are now the defaults:\n\n", read_gui(gui_file()))
    else  # cancel, or -1 for `q`
        println("The settings are unchanged.")
    end
    return nothing
end

function saddle_menu()
    entries = ["select_solver:      select the solver of sim_saddle, sim_winch, sim_kite, sim_2plate_kite and sim_reposition" => select_solver,
               "select_grid:        select the grid size of sim_saddle" => select_grid,
               "select_prestretch:  select if the springs of sim_saddle are pre-stretched" => select_prestretch,
               "select_dyneema:     select if the springs are of Dyneema, always pre-stretched" => select_dyneema,
               "select_wind:        select the mean speed of a gusty wind, 0 for none" => select_wind,
               "select_wind_interval: select how often the wind changes" => select_wind_interval,
               "select_tolerance:   select the absolute and relative tolerance of the solver" => select_tolerance,
               "select_saw_tolerance: select another tolerance for sim_saw" => select_saw_tolerance,
               "select_casadi_tolerance: select another tolerance for sim_casadi" => select_casadi_tolerance,
               "select_runs:        select the number of runs of sim_saddle" => select_runs,
               "reset_defaults:     set all settings to those of data/gui.yml.default" => reset_defaults,
               "sim_saddle:         run a single simulation" => sim_saddle,
               "sim_saddle_clean:   delete the native code cache, then simulate in a new process" => sim_saddle_clean,
               "sim_saw:            the same as sim_saddle, but with SymbolicAWEModels.jl" => sim_saw,
               "sim_saw_clean:      the same as sim_saddle_clean, but with SymbolicAWEModels.jl" => sim_saw_clean,
               "sim_casadi:         the same as sim_saddle, but with CasADi from Python" => sim_casadi,
               "sim_casadi_clean:   the same as sim_casadi, but compile the C code again" => sim_casadi_clean,
               "sim_hanging_line:   simulate a lamp on a line, with its own settings" => sim_hanging_line,
               "sim_pulley:         simulate a pulley on a rope between two anchors, with its own settings" => sim_pulley,
               "sim_winch:          simulate a mass that a winch lowers and lifts, with the selected solver" => sim_winch,
               "sim_winch_clean:    delete the native code cache, then run sim_winch in a new process" => sim_winch_clean,
               "sim_winch_saw_clean: the same as sim_winch_clean, but with SymbolicAWEModels.jl and FBDF" => sim_winch_saw_clean,
               "sim_kite:           simulate a kite that is steered to both sides, with the selected solver" => sim_kite,
               "sim_kite_clean:     delete the native code cache, then run sim_kite in a new process" => sim_kite_clean,
               "sim_kite_saw_clean: the same as sim_kite_clean, but with SymbolicAWEModels.jl and FBDF" => sim_kite_saw_clean,
               "sim_2plate_kite:    simulate a kite with ContinuousAero, with the selected solver" => sim_2plate_kite,
               "sim_2plate_kite_clean: delete the native code cache, then run sim_2plate_kite in a new process" => sim_2plate_kite_clean,
               "sim_2plate_saw_clean: the same as sim_2plate_kite_clean, but with SymbolicAWEModels.jl and FBDF" => sim_2plate_saw_clean,
               "sim_reposition:     turn a flying kite to several places in the sky, with the selected solver" => sim_reposition,
               "bench_saddle:       benchmark the solvers for g = 4, 10 and 20" => bench_saddle,
               "bench_all:          compare CasADi and this package, each without caches" => bench_all,
               "bench_pulley:       compare SymbolicAWEModels.jl and this package for pulleys" => bench_pulley,
               "bench_winch:        compare SymbolicAWEModels.jl and this package for winches" => bench_winch,
               "bench_kite:         compare SymbolicAWEModels.jl and this package for kites" => bench_kite,
               "bench_continuous_aero: the same for kites with ContinuousAero" => bench_continuous_aero,
               "show_bench_table:   show the newest result table in the web browser" => show_bench_table,
               "plot_saddle:        plot the last simulation of the saddle form in 3D" => plot_saddle,
               "plot_hanging_line:  plot and replay the last simulation of sim_hanging_line" => plot_hanging_line,
               "plot_pulley:        replay the last simulation of sim_pulley" => plot_pulley,
               "plot_winch:         replay the last simulation of sim_winch" => plot_winch,
               "plot_kite:          replay the last simulation of sim_kite in 3D" => plot_kite,
               "plot_2plate_kite:   replay the last simulation of sim_2plate_kite in 3D" => plot_2plate_kite,
               "plot_reposition:    replay the last simulation of sim_reposition in 3D" => plot_reposition,
               "build_docu:         build the documentation and open it in the web browser" => build_docu]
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
