# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Compare the speed of this package and of SymbolicAWEModels.jl for the systems of system_speed.jl. For bench_pulley.jl,
# bench_winch.jl, bench_kite.jl and bench_continuous_aero.jl, which describe the settings.

include("simulations.jl")

# The first one has the given tolerance, and all others get the one that gives the same error. That is the kernel backend,
# because the search for a tolerance builds and simulates the model many times, which takes longer there.
const CASES = ["SymbolicAWEModels" => "kernel", "SymbolicAWEModels" => "monolith",
               "ComposableAWEModels" => "FBDF", "ComposableAWEModels" => "FBDF_schur",
               "ComposableAWEModels" => "DNordsieckBDF_schur", "ComposableAWEModels" => "Rodas5P_schur"]

"""Run system_speed.jl with the arguments `args`, and return the numbers that it prints, or `nothing` if it failed."""
function time_system(project, core, args...)
    script = joinpath(@__DIR__, "system_speed.jl")
    command = `$(Base.julia_cmd()) --startup-file=no --project=$project $script $(collect(string.(args)))`
    command = on_core(addenv(command, "JULIA_OBJCACHE" => "0"), core)
    text = IOBuffer()
    success(run(pipeline(ignorestatus(command); stdout = text))) || return nothing
    lines = filter(startswith("RESULT "), split(String(take!(text)), '\n'))
    return isempty(lines) ? Float64[] : parse.(Float64, split(only(lines))[2:end])
end

"""Write a table for the systems `kind` with the `sizes`. Leave out the cases where
`skip(size, option)` is true. For the kind `vsm`, two columns more divide the time of the best run in that to solve the
circulation and the rest, and the time per step is that of the rest."""
function compare_systems(saw, kind, title, sizes; skip = Returns(false))
    tolerance, runs = parse(Float64, get(ENV, "TOLERANCE", "1e-4")), parse(Int, get(ENV, "RUNS", "10"))
    core = Sys.isapple() ? nothing : parse(Int, get(ENV, "CORE", "2"))
    commit(directory) = readchomp(`git -C $directory describe --always --dirty --exclude="*"`)
    rows, with_vsm = String[], kind == "vsm"
    for size in sizes
        target = nothing  # the error of the first case with this system, for all others
        reference = tempname()
        time_system(@__DIR__, core, "ComposableAWEModels:FBDF", "$kind:$size", min(1e-9, tolerance / 100), 0, reference)
        isfile(reference) || error("the reference solution failed")
        for (package, option) in CASES
            skip(size, option) && continue
            println("$kind $size, $package, $option")
            flush(stdout)  # to see the progress in a file
            project = package == "SymbolicAWEModels" ? saw : @__DIR__
            result = time_system(project, core, "$package:$option", "$kind:$size", tolerance, runs, reference,
                                 (target === nothing ? () : (target,))...)
            if result === nothing
                target === nothing && error("the first case failed, which gives the error for the others")
                push!(rows, "| $size | $package.jl | $option | failed |" * " |"^(with_vsm ? 9 : 7))
                continue
            end
            setup, first_run, best, steps, rejected, used, max_error, vsm_time = result
            rest = best - vsm_time
            target === nothing && (target = max_error)
            row = (size, "$package.jl", option, round(used; sigdigits = 2), Int(steps), Int(rejected), round(setup; digits = 1),
                   round(first_run; digits = 2), round(1e3best; digits = 2),
                   (with_vsm ? round.((1e3vsm_time, 1e3rest); digits = 2) : ())..., round(1e6rest / steps; digits = 2),
                   round(max_error; sigdigits = 3))
            push!(rows, "| $(join(row, " | ")) |")
        end
    end
    table = """
        $title: Julia $VERSION, ComposableAWEModels.jl $(commit(dirname(@__DIR__))), SymbolicAWEModels.jl $(commit(saw)), \
        $(Sys.cpu_info()[1].model)

        Simulated time 5 s with 100 samples, one thread$(core === nothing ? "" : " on core $core")

        | $(lowercase(title)) | package | solver or backend | tolerance | steps | rejected | setup [s] | first run [s] | best of $runs runs [ms] |$(with_vsm ? " circulation [ms] | rest [ms] |" : "") per step [µs] | max. error [m] |
        |---:|---|---|---:|---:|---:|---:|---:|---:|$(with_vsm ? "---:|---:|" : "")---:|---:|
        $(join(rows, "\n"))

        SymbolicAWEModels.jl uses FBDF. Setup and first run include compilation, but not loading the package. The error \
        is the largest distance of any point, at any sample, from a solution of ComposableAWEModels with a tolerance of \
        at most 1e-9. The first row of each system has the given tolerance. That of the others is adjusted to an error within \
        10 % of the first one. Several tolerances match, because the error jumps up and down; this is their median.
        """
    file = joinpath(dirname(@__DIR__), "output", "bench", Libc.strftime("%Y%m%d-%H%M%S", time()) * ".md")
    mkpath(dirname(file))
    write(file, table)
    println("\n", table, "\nSaved to $(relpath(file, dirname(@__DIR__))).")
    return nothing
end

"""Run [`compare_systems`](@ref) with the installed checkout of SymbolicAWEModels.jl."""
function compare_with_saw(kind, title, sizes; options...)
    saw = saw_directory()
    saw === nothing && error("no checkout of SymbolicAWEModels.jl found, see the start of the script")
    check_saw(saw)
    compare_systems(saw, kind, title, sizes; options...)
    return nothing
end
