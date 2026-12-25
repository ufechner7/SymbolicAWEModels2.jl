# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# A mass on a tether from a winch above it, in the wind. The motor of the winch first pulls less than the mass, so that it
# reels out, then more, so that it reels in, and at the end the brake holds the tether.
#
#     bin/run_julia examples/winch.jl
#
# A log in the format of KiteUtils.jl is saved to output/winch.arrow. Read it with `load_log`, or plot it with
# plot_winch.jl.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using SymbolicAWEModels2

set_data_path(joinpath(dirname(@__DIR__), "data", "winch"))
set = Settings("system.yaml")

# a tether of 10 m in five segments, with a diameter of 4 mm, 20 kN per unit strain and a damping of 200 Ns
n_segments = 5
points = [Point(; name = :drum, pos_ENU = [0, 0, 20], fixed = true)]
for i in 1:n_segments
    last_one = i == n_segments
    push!(points, Point(; name = last_one ? :mass : Symbol(:point, i), pos_ENU = [0, 0, 20 - 10i / n_segments],
                        extra_mass = last_one ? 10.0 : 0.0,
                        model = PointModel(; area = last_one ? 0.2 : 0.0, drag_coeff = 1.0)))
end
segments = map(1:n_segments) do i
    KiteGeometry.line_segment(Symbol(:segment, i), (points[i].name, points[i+1].name), set; diameter = 0.004,
                              unit_stiffness = 20000.0, model = SegmentSpring(; unit_damping = 200.0))
end
tethers = [Tether(; name = :tether, segments = [segment.name for segment in segments])]
winches = [Winch(; name = :winch, tethers = [:tether], winch_point = :drum)]  # its values are those of the settings

sam = SymbolicAWEModel(set, system_definition("winch", set; points, segments, tethers, winches))
init!(sam)
weight = sum(run_value(sam, :points, point.name, :total_mass) for point in points if point.name != :drum) * set.g_earth
holding = -weight * set.drum_radius / set.gear_ratio  # the torque that holds the weight [Nm], negative: it reels in

"""The torque of the motor [Nm] at the `time` [s]."""
torque(time) = time < 4 ? 0.8holding : 1.3holding

steps, braked_at = 200, 8.0  # steps of 1 / set.sample_freq, and the time of the brake [s]
logger, state = Logger(sam, steps + 1), SysState(sam)
lens = unstretched_length(sam)  # of the tether, at the start and after each step [m]
log!(logger, state)
for step in 1:steps
    time = (step - 1) / set.sample_freq
    time == braked_at && set_run_value!(sam, :winches, :winch, :brake, true)
    next_step!(sam; set_values = [torque(time)])
    update_sys_state!(state, sam)
    log!(logger, state)
    append!(lens, unstretched_length(sam))
end

let rounded(value) = round(value; digits = 2)
    println("The tether got longer from ", rounded(first(lens)), " m to ", rounded(maximum(lens)), " m, and then\n",
            "shorter to ", rounded(last(lens)), " m. The brake holds ", rounded(only(winch_force(sam))), " N.")
end

output = joinpath(dirname(@__DIR__), "output")
mkpath(output)
save_log(logger, "winch"; path = output)
println("Saved the log output/winch.arrow.")
nothing
