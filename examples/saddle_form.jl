# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The saddle form: a net of point masses and springs with a fixed, saddle-shaped boundary, relaxed
# to its equilibrium from a flat start.
#
#     bin/run_julia examples/saddle_form.jl [file.yaml] [fbdf|rodas5p][_schur] [bench]
#
# The default mesh file and solver are those selected in the menu, stored in data/gui.yml. The
# setting prestretch there replaces that of the mesh file. With bench it is always true.
# The setting runs is the number of runs, including the first, which also compiles. With more than
# one, the best time is reported too.
# The net at the end is saved to output/saddle_net.toml, for plot_saddle.jl.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using TOML
using Timers
tic()
using SymbolicAWEModels2
include("gui_settings.jl")

"""Save the net of `model` at the end of the simulation `sol` to `file`."""
function save_net(file, model, sol)
    mesh = model.mesh
    net = Dict("name" => model.name, "solver" => model.solver, "time" => sol.t[end],
               "nodes" => [collect(final_position(model, sol, i)) for i in eachindex(mesh.start)],
               "fixed" => collect(mesh.free .== 0), "springs" => collect.(mesh.springs))
    mkpath(dirname(file))
    open(io -> TOML.print(io, net), file, "w")
    return nothing
end

data = joinpath(dirname(@__DIR__), "data", "saddle_form")
file = get(() -> joinpath(data, "saddle_gridsize$(gui_setting("grid")).yaml"), ARGS, 1)
solver = get(() -> gui_setting("solver"), ARGS, 2)
prestretch = parse(Bool, gui_setting("prestretch"))
runs = parse(Int, gui_setting("runs"))
bench = get(ARGS, 3, "") == "bench"

build_time = @elapsed begin
    model = load_model(data; file, solver, prestretch, bench)
    prob = build_problem(model)
end
first_time = @elapsed sol = simulate(model, prob)
best_time = minimum(@elapsed(simulate(model, prob)) for _ in 2:runs; init = first_time)

report(model, sol)
print("build $(round(build_time; digits = 2)) s, first run $(round(first_time; digits = 2)) s")
runs > 1 && print(", best of $runs runs $(round(1e3best_time; digits = 2)) ms, ",
                  "$(round(1e6best_time / sol.stats.naccept; digits = 1)) µs per step")
println()
toc()
save_net(joinpath(dirname(@__DIR__), "output", "saddle_net.toml"), model, sol)
nothing