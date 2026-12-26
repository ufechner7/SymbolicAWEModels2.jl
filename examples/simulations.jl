# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The simulations of menu.jl and bench_all.jl that run in a new process. With the
# keyword `core` they use only that processor core, counted from 0, and one thread.

"""`command` on the processor `core`, counted from 0 as by taskset, with one thread. Unchanged if `core` is
`nothing`. The processes that it starts inherit the core."""
function on_core(command, core)
    core === nothing && return command
    command = addenv(command, "JULIA_NUM_THREADS" => "1", "OPENBLAS_NUM_THREADS" => "1",
                     "OMP_NUM_THREADS" => "1")
    return setcpuaffinity(command, [core + 1])  # it counts from 1
end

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

"""Delete the native code cache, then run the script `name` of this folder in a new Julia process."""
function run_clean(name, core)
    delete_objcache()
    script = joinpath(@__DIR__, name)
    command = `$(Base.julia_cmd()) --startup-file=no --project=$(@__DIR__) $script`
    success(run(ignorestatus(on_core(command, core)))) || println("The simulation failed.")
    return nothing
end

"""Run a single simulation without the native code cache, to see the full compile time. It uses a
new Julia process, because this session keeps its compiled code in memory. So it leaves no `sam`
and `sam_log` here."""
sim_saddle_clean(; core = nothing) = run_clean("saddle_form.jl", core)

"""The simulation of sim_winch without the native code cache, in a new Julia process, to see the full compile time."""
sim_winch_clean(; core = nothing) = run_clean("winch.jl", core)

"""The simulation of sim_kite without the native code cache, in a new Julia process, to see the full compile time."""
sim_kite_clean(; core = nothing) = run_clean("kite.jl", core)

"""The simulation of sim_2plate_kite without the native code cache, in a new Julia process, to see the full compile time."""
sim_2plate_kite_clean(; core = nothing) = run_clean("coupled_2plate_kite.jl", core)

"""The checkout of SymbolicAWEModels.jl: the environment variable SAW_PATH, or else a folder next to
this repository. `nothing` if there is none."""
function saw_directory()
    parent = dirname(dirname(@__DIR__))
    candidates = haskey(ENV, "SAW_PATH") ? [abspath(ENV["SAW_PATH"])] :
                 joinpath.(parent, ["SymbolicAWEModels.jl", "SymbolicAWEModels"])
    found = findfirst(dir -> isfile(joinpath(dir, "Project.toml")), candidates)
    return found === nothing ? nothing : candidates[found]
end

"""Print the commit of SymbolicAWEModels.jl in `directory`, and warn if it is not the latest of its main
branch on GitHub, or not installed with the package versions of that commit. It changes nothing
there except what git knows about GitHub, because work may be in progress."""
function check_saw(directory)
    git(args...) = `git -C $directory $args`
    output(command) = readchomp(pipeline(ignorestatus(command); stderr = devnull))
    # without a password prompt: a failure, such as offline, is only reported
    fetch = addenv(git("fetch", "--quiet", "origin", "main"), "GIT_TERMINAL_PROMPT" => "0")
    fetched = success(pipeline(fetch; stdin = devnull, stdout = devnull, stderr = devnull))
    println("SymbolicAWEModels.jl: ", output(git("log", "-1", "--format=%h of %cs, %s")))
    fetched || println("Warning: cannot reach GitHub to check if this is the latest version of main.")
    if fetched && output(git("rev-parse", "HEAD")) != output(git("rev-parse", "FETCH_HEAD"))
        println("Warning: this is not the latest version of main. To use that, run in $directory:\n",
                "    git switch main && git pull && bin/install")
    end
    isempty(output(git("status", "--porcelain", "--", "src", "Project.toml"))) ||
        println("Warning: it has uncommitted changes in src/ or Project.toml.")
    manifest = joinpath(directory, "Manifest-v$(VERSION.major).$(VERSION.minor).toml")
    if isfile("$manifest.default") && !(isfile(manifest) && read(manifest) == read("$manifest.default"))
        println("Warning: its installed package versions are not the tested ones. Run bin/install there.")
    end
    return nothing
end

"""The simulation of sim_saddle with SymbolicAWEModels.jl, in a new Julia process with the project of
its checkout. Its solver is always FBDF. With `clean`, delete the native code cache first. `backend`,
"kernel" (the default) or "monolith", is only for bench_all."""
sim_saw(; options...) = run_saw("saddle_form_saw.jl"; options...)

"""Run the script `name` of this folder with SymbolicAWEModels.jl, with the options of [`sim_saw`](@ref)."""
function run_saw(name; clean = false, core = nothing, backend = "kernel")
    directory = saw_directory()
    if directory === nothing
        println("No checkout of SymbolicAWEModels.jl found. Clone it next to this repository, or set ",
                "SAW_PATH to its folder.")
        return nothing
    end
    check_saw(directory)
    clean && delete_objcache()
    println("Simulating with $directory, this can take a few minutes.")
    script = joinpath(@__DIR__, name)
    command = `$(Base.julia_cmd()) --startup-file=no --project=$directory $script $backend`
    success(run(ignorestatus(on_core(command, core)))) || println("The simulation failed. Is $directory installed?")
    return nothing
end

"""The simulation of sim_saw without the native code cache, to see the full compile time."""
sim_saw_clean(; options...) = sim_saw(; clean = true, options...)

"""The simulation of sim_winch_clean with SymbolicAWEModels.jl and its kernel backend."""
sim_winch_saw_clean(; options...) = run_saw("winch_saw.jl"; clean = true, options...)

"""The simulation of sim_kite_clean with SymbolicAWEModels.jl and its kernel backend."""
sim_kite_saw_clean(; options...) = run_saw("kite_saw.jl"; clean = true, options...)

"""The simulation of sim_2plate_kite_clean with SymbolicAWEModels.jl and its kernel backend."""
sim_2plate_saw_clean(; options...) = run_saw("coupled_2plate_kite_saw.jl"; clean = true, options...)

"""The simulation of sim_saddle with CasADi from Python, see casadi/saddle_form.py. `uv` installs the
Python packages on the first call. Its solver is always Rodas5P. With `clean`, compile the C code
again."""
function sim_casadi(; clean = false, core = nothing)
    if Sys.which("uv") === nothing
        println("uv is not installed, see https://docs.astral.sh/uv/")
        return nothing
    end
    folder = joinpath(dirname(@__DIR__), "casadi")
    # without VIRTUAL_ENV, uv does not warn that it uses another environment than the active one
    command = addenv(`uv run --project $folder $(joinpath(folder, "saddle_form.py")) $(clean ? ["clean"] : [])`,
                     "VIRTUAL_ENV" => nothing)
    success(run(ignorestatus(on_core(command, core)))) || println("The simulation failed.")
    return nothing
end

"""The simulation of sim_casadi without the compiled kernel of earlier runs, to see the full build
time."""
sim_casadi_clean(; core = nothing) = sim_casadi(; clean = true, core)
