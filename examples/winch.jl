# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# A mass on a tether from a winch above it, in the wind. The motor of the winch first pulls less than the mass, so that it
# reels out, then more, so that it reels in, and at the end the brake holds the tether.
#
#     bin/run_julia examples/winch.jl
#
# A log in the format of KiteUtils.jl is saved to output/winch.arrow. Read it with `load_log`, or plot it with
# plot_winch.jl. Its metadata contains a `description` of the test case, which the plot shows.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using SymbolicAWEModels2

set_data_path(joinpath(dirname(@__DIR__), "data", "winch"))
set = Settings("system.yaml")

# the tether, with 20 kN per unit strain and a damping of 200 Ns, and the mass at its end. Lengths in m, masses in kg.
n_segments, start_length, diameter = 5, 10.0, 0.004
height, mass = 20.0, 10.0  # of the winch, and at the end of the tether
points = [Point(; name = :drum, pos_ENU = [0, 0, height], fixed = true)]
for i in 1:n_segments
    last_one = i == n_segments
    push!(points, Point(; name = last_one ? :mass : Symbol(:point, i),
                        pos_ENU = [0, 0, height - start_length * i / n_segments],
                        extra_mass = last_one ? mass : 0.0,
                        model = PointModel(; area = last_one ? 0.2 : 0.0, drag_coeff = 1.0)))
end
segments = map(1:n_segments) do i
    KiteGeometry.line_segment(Symbol(:segment, i), (points[i].name, points[i+1].name), set; diameter,
                              unit_stiffness = 20000.0, model = SegmentSpring(; unit_damping = 200.0))
end
tethers = [Tether(; name = :tether, segments = [segment.name for segment in segments])]
winches = [Winch(; name = :winch, tethers = [:tether], winch_point = :drum)]  # its values are those of the settings

sam = SymbolicAWEModel(set, system_definition("winch", set; points, segments, tethers, winches))
init!(sam)
weight = sum(run_value(sam, :points, point.name, :total_mass) for point in points if point.name != :drum) * set.g_earth
holding = -weight * set.drum_radius / set.gear_ratio  # the torque that holds the weight [Nm], negative: it reels in

# the torque of the motor as a share of `holding`, first to reel out and then to reel in, and the times of changes [s]
reel_out, reel_in, reel_in_at, braked_at = 0.8, 1.3, 4.0, 8.0

"""The torque of the motor [Nm] at the `time` [s]."""
torque(time) = (time < reel_in_at ? reel_out : reel_in) * holding

steps = 200  # of 1 / set.sample_freq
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

"""The test case in words, for the plot."""
description = let short(value) = string(isinteger(value) ? Int(value) : round(value; digits = 2)),
                  percent(share) = short(round(100share; digits = 2))
    """
    A mass of $(short(mass)) kg hangs on a tether from a winch at a height of $(short(height)) m. The tether is $(short(start_length)) m long
    and $(short(round(1000diameter; digits = 2))) mm thick, and has $n_segments segments. The wind blows along x, with $(short(set.v_wind)) m/s at a height of $(short(set.h_ref)) m.
    0 to $(short(reel_in_at)) s: the motor has $(percent(reel_out)) % of the torque that holds the weight, and the tether reels out.
    $(short(reel_in_at)) to $(short(braked_at)) s: it has $(percent(reel_in)) % of this torque, and the tether reels in, after it has slowed down.
    From $(short(braked_at)) s: the brake holds the winch, and the mass bounces on the tether."""
end

output = joinpath(dirname(@__DIR__), "output")
mkpath(output)
save_log(logger, "winch"; path = output, metadata = Dict("description" => description))
println("Saved the log output/winch.arrow.")
nothing
