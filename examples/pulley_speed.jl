# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Time a simulation with pulleys, for bench_pulley.jl. It runs with SymbolicAWEModels2 and, in the project of a checkout
# of it, with SymbolicAWEModels.jl:
#
#     julia --project=<project> examples/pulley_speed.jl <package> <pulleys> <tolerance> <runs> <file>
#
# The package is that of one of the cases in bench_pulley.jl, such as SymbolicAWEModels2:FBDF_schur or
# SymbolicAWEModels:kernel. One pulley is the system of pulley.jl. More of them are a row of such systems, 1 m apart, with
# different masses that are joined by ropes. The positions of all points at each sample are written to the file.

const PACKAGE, OPTION = String.(split(ARGS[1], ':'))
const N_PULLEYS, TOLERANCE, RUNS = parse(Int, ARGS[2]), parse(Float64, ARGS[3]), parse(Int, ARGS[4])
const STEPS = 100  # samples of 1 / set.sample_freq

using KiteUtils: Settings, init!, next_step!, set_data_path
if PACKAGE == "SymbolicAWEModels2"
    using SymbolicAWEModels2
    new_model(set, system) = SymbolicAWEModel(set, system)
else
    using SymbolicAWEModels
    new_model(set, system) =
        SymbolicAWEModel(set, system; backend = OPTION == "kernel" ? KernelBackend() : MonolithBackend())
end

"""The points, segments and pulleys of `n` systems like that of pulley.jl."""
function pulley_row(n, set)
    points, segments, pulleys = Point[], KiteGeometry.Segment[], Pulley[]
    rope(name, ends) = KiteGeometry.line_segment(name, ends, set; diameter = 0.004, unit_stiffness = 500.0,
                                                 model = SegmentSpring(; unit_damping = 50.0))
    for i in 1:n
        name(part) = Symbol(part, i)
        y, mass = i - 1.0, 0.1 * (1 + (i - 1) % 3)
        push!(points, Point(; name = name(:anchor_a), pos_ENU = [0, y, 2], fixed = true),
              Point(; name = name(:anchor_b), pos_ENU = [2, y, 2], fixed = true),
              Point(; name = name(:pulley_pt), pos_ENU = [0.1, y, 1], extra_mass = 0.1),
              Point(; name = name(:mass), pos_ENU = [0.1, y, 0], extra_mass = mass))
        push!(segments, rope(name(:seg_a), (name(:pulley_pt), name(:anchor_a))),
              rope(name(:seg_b), (name(:pulley_pt), name(:anchor_b))),
              rope(name(:seg_mass), (name(:pulley_pt), name(:mass))))
        i > 1 && push!(segments, rope(name(:link), (Symbol(:mass, i - 1), name(:mass))))
        push!(pulleys, Pulley(; name = name(:pulley), segments = (name(:seg_a), name(:seg_b)),
                              model = PulleyModel(; type = "DYNAMIC")))
    end
    return (; points, segments, pulleys)
end

"""The initialised model."""
function build()
    set = Settings("system.yaml")
    set.abs_tol = set.rel_tol = TOLERANCE
    set.solver = PACKAGE == "SymbolicAWEModels2" ? OPTION : "FBDF"
    sam = new_model(set, system_definition("pulley_row", set; pulley_row(N_PULLEYS, set)...))
    init!(sam; prn = false)
    return sam
end

"""Simulate all samples, and call `at_sample` after each."""
function fly!(sam, at_sample = Returns(nothing))
    for step in 1:STEPS
        next_step!(sam; vsm_interval = 0)
        at_sample(step)
    end
    return nothing
end

# a new data directory: SymbolicAWEModels.jl stores the compiled model there, and would load it in the next process
data = joinpath(mktempdir(), "pulley")
cp(joinpath(dirname(@__DIR__), "data", "pulley"), data)
set_data_path(data)

setup = @elapsed sam = build()
first_run = @elapsed fly!(sam)
best = Inf
for _ in 1:RUNS  # each from the start, which is not timed
    model = build()
    GC.gc()
    global best = min(best, @elapsed fly!(model))
end
stats = sam.integrator.stats

positions = zeros(3, 4N_PULLEYS, STEPS)
model = build()
fly!(model, step -> foreach(i -> positions[:, i, step] = run_value(model, :points, i, :pos_w), axes(positions, 2)))
write(ARGS[5], positions)
println("RESULT ", join((setup, first_run, best, stats.naccept, stats.nreject), ' '))
