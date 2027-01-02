# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# A pulley on a rope between two anchors, with a mass hanging below it, in the wind. The same system as in
# examples/pulley.jl of SymbolicAWEModels.jl, built in code with `system_definition`. The pulley starts near the first
# anchor, and rolls to and fro on the rope, while the mass swings.
#
#     bin/run_julia examples/pulley.jl
#
# A log in the format of KiteUtils.jl is saved to output/pulley.arrow. Read it with `load_log`, or plot it with
# plot_pulley.jl.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using ComposableAWEModels

set_data_path(joinpath(dirname(@__DIR__), "data", "pulley"))
set = Settings("system.yaml")

points = [
    Point(; name = :anchor1, pos_ENU = [0, 0, 2], fixed = true),
    Point(; name = :anchor2, pos_ENU = [2, 0, 2], fixed = true),
    Point(; name = :pulley_pt, pos_ENU = [0.1, 0, 1], extra_mass = 0.1),
    Point(; name = :mass, pos_ENU = [0.1, 0, 0], extra_mass = 0.1),
]
# segments of rope: 500 N per unit strain, a damping of 50 Ns and a diameter of 4 mm
rope(name, ends) = KiteGeometry.line_segment(name, ends, set; diameter = 0.004, unit_stiffness = 500.0,
                                             model = SegmentSpring(; unit_damping = 50.0))
segments = [
    rope(:seg1, (:pulley_pt, :anchor1)),
    rope(:seg2, (:pulley_pt, :anchor2)),
    rope(:seg3, (:pulley_pt, :mass)),
]
pulleys = [Pulley(; name = :pulley, segments = (:seg1, :seg2), model = PulleyModel(; type = "DYNAMIC"))]

sam = SymbolicAWEModel(set, system_definition("pulley", set; points, segments, pulleys))
init!(sam)

steps = 100  # of 1 / set.sample_freq
logger, state = Logger(sam, steps + 1), SysState(sam)
log!(logger, state)
for _ in 1:steps
    next_step!(sam)
    update_sys_state!(state, sam)
    log!(logger, state)
end

"""Print where the pulley is, and how its rope is divided."""
function report_pulley(sam)
    rounded(value) = round(value; digits = 3)
    x, _, z = run_value(sam, :points, :pulley_pt, :pos_w)
    len, sum_len = run_value(sam, :pulleys, :pulley, :len), run_value(sam, :pulleys, :pulley, :sum_len)
    println("The pulley is at x = ", rounded(x), " m, z = ", rounded(z), " m, with ", rounded(len), " m of ",
            rounded(sum_len), " m of rope on the side of the first anchor.")
    return nothing
end
report_pulley(sam)

output = joinpath(dirname(@__DIR__), "output")
mkpath(output)
save_log(logger, "pulley"; path = output)
println("Saved the log output/pulley.arrow.")
nothing
