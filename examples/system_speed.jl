# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Time a simulation of a system with pulleys or winches, or of a kite, for bench_pulley.jl, bench_winch.jl,
# bench_kite.jl and bench_continuous_aero.jl. It runs with
# ComposableAWEModels and, in the project of a checkout of it, with SymbolicAWEModels.jl:
#
#     julia --project=<project> examples/system_speed.jl <package> <system> <tolerance> <runs> <reference> [<error>]
#
# The package is that of one of the cases in these scripts, such as ComposableAWEModels:FBDF_schur or
# SymbolicAWEModels:kernel. The system is one of these:
#
#     pulley:<n>      one pulley is the system of pulley.jl. More of them are a row of such systems, 1 m apart, with
#                     different masses that are joined by ropes.
#     winch:<n>x<m>   a mass of 10 kg on n tethers of m segments, each on a winch 100 m above it. The torque of the motors
#                     is less than that at rest, so that the mass sinks. The wind blows the tethers aside.
#     kite:<kind>x<m> a kite with plates on a tether of m segments, see kite_model.jl: kps4 or wing20. The winch is braked,
#                     and the twist at the tips steers the kite to the left after 1 s, to the right after 2.5 s, and
#                     straight ahead after 4 s.
#     vsm:<kind>      a kite with ContinuousAero, see vsm_kite_model.jl: 2plate or v3, or with body_frame_damping
#                     2plate_damped, v3_damped or v3_z32. The circulation is solved after each
#                     sample. The winch is braked, and nothing steers the kite.
#
# The reference is a file with the positions of all points at each sample. If it does not exist, this script writes it, and
# measures nothing. The error is the largest distance [m] of any point, at any sample, from the reference. If one is given,
# the tolerance is adjusted until the simulation has this error, see `matching_tolerance`.

const PACKAGE, OPTION = String.(split(ARGS[1], ':'))
const KIND, SIZE = String.(split(ARGS[2], ':'))
const TOLERANCE, RUNS = parse(Float64, ARGS[3]), parse(Int, ARGS[4])
const REFERENCE, TARGET = ARGS[5], length(ARGS) > 5 ? parse(Float64, ARGS[6]) : nothing
const STEPS = 100  # samples of 1 / set.sample_freq

using KiteUtils: Settings, init!, next_step!, set_data_path
if PACKAGE == "ComposableAWEModels"
    using ComposableAWEModels
    new_model(set, system; options...) = SymbolicAWEModel(set, system; options...)
else
    using SymbolicAWEModels
    new_model(set, system; options...) =
        SymbolicAWEModel(set, system; backend = OPTION == "kernel" ? KernelBackend() : MonolithBackend(), options...)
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

"""A mass on `n` tethers of `m` segments, each with a winch, see the start of this file."""
function winch_rig(n, m, set)
    set.v_wind, set.upwind_dir, set.profile_law, set.cd_tether = 8.0, -90.0, 0, 0.958
    set.drum_radius, set.gear_ratio, set.inertia_total, set.f_coulomb, set.c_vf = 0.1, 1.0, 0.1, 5.0, 3.0
    mass = [0.0, 0.0, 100.0]
    points, segments = [Point(; name = :mass, pos_ENU = mass, extra_mass = 10.0)], KiteGeometry.Segment[]
    tethers, winches = KiteGeometry.Tether[], KiteGeometry.Winch[]
    for w in 1:n
        radius = n == 1 ? 0.0 : 30.0
        drum = [radius * cospi(2w / n), radius * sinpi(2w / n), 200.0]
        name(i) = i == m ? :mass : Symbol(:point, w, :_, i)
        for i in 0:m-1
            push!(points, Point(; name = name(i), pos_ENU = drum + i / m * (mass - drum), fixed = i == 0))
        end
        lines = [KiteGeometry.line_segment(Symbol(:line, w, :_, i), (name(i - 1), name(i)), set; diameter = 0.004,
                                           unit_stiffness = 1e5, density = 724.0,
                                           model = SegmentSpring(; unit_damping = 500.0)) for i in 1:m]
        append!(segments, lines)
        push!(tethers, KiteGeometry.Tether(; name = Symbol(:tether, w), segments = [line.name for line in lines]))
        push!(winches, KiteGeometry.Winch(; name = Symbol(:winch, w), tethers = [Symbol(:tether, w)],
                                          winch_point = name(0)))
    end
    return (; points, segments, tethers, winches)
end

include("kite_model.jl")
include("vsm_kite_model.jl")

const TIP_TWIST = 0.05  # [rad]
const STEERING = Dict(21 => TIP_TWIST, 51 => -TIP_TWIST, 81 => 0.0)  # the twist from the start of a step on

"""The torques of the winches [Nm], and the rows of the system."""
function rows(set)
    KIND == "pulley" && return nothing, pulley_row(parse(Int, SIZE), set)
    n, m = parse.(Int, split(SIZE, 'x'))
    return fill(-8.0 / n, n), winch_rig(n, m, set)
end

"""The initialised model, and the torques of its winches."""
function build(tolerance)
    parts = KIND == "vsm" ? vsm_kite_model(parentmodule(SymbolicAWEModel), SIZE) : nothing
    set = parts === nothing ? Settings("system.yaml") : parts.set
    set.abs_tol = set.rel_tol = tolerance
    set.solver = PACKAGE == "ComposableAWEModels" ? OPTION : "FBDF"
    if KIND == "kite"
        kite, segments = split(SIZE, 'x')
        definition, transforms = kite_model(set, kite, parse(Int, segments))
        set_values, sam = nothing, new_model(set, definition; transforms)
    elseif KIND == "vsm"
        (; definition, transforms, vsm_set, aero) = parts
        set_values, sam = nothing, new_model(set, definition; transforms, vsm_set, aero)
    else
        set_values, system = rows(set)
        sam = new_model(set, system_definition("$(KIND)_$SIZE", set; system...))
    end
    init!(sam; prn = false)
    return sam, set_values
end

"""One sample of a kite with ContinuousAero. Returns the time to solve the circulation at its end [s]."""
function vsm_step!(sam)
    if PACKAGE == "ComposableAWEModels"
        next_step!(sam; vsm_interval = 0)
        return @elapsed ComposableAWEModels.refresh_aero!(sam)
    end
    next_step!(sam; vsm_interval = 1)
    return sam.t_vsm
end

"""Simulate all samples, and call `at_sample` after each. Returns the time to solve the circulation [s]."""
function fly!((sam, set_values), at_sample = Returns(nothing))
    vsm_time = 0.0
    for step in 1:STEPS
        KIND == "kite" && haskey(STEERING, step) && steer!(sam, STEERING[step])
        if KIND == "vsm"
            vsm_time += vsm_step!(sam)
        else
            next_step!(sam; set_values, vsm_interval = 0)
        end
        at_sample(step)
    end
    return vsm_time
end

"""The positions of all points at each sample: [coordinate, point, sample]."""
function flown_positions(tolerance)
    model = sam, _ = build(tolerance)
    positions = zeros(3, length(sam.definition.points), STEPS)
    fly!(model, step -> foreach(i -> positions[:, i, step] = run_value(sam, :points, i, :pos_w), axes(positions, 2)))
    return positions
end

max_error(tolerance, reference) = maximum(sqrt.(sum(abs2, flown_positions(tolerance) - reference; dims = 1)))

"""A tolerance with an error of at most 10 % more or less than `target`. The error jumps up and down with the tolerance,
so that several tolerances match, with different numbers of steps. Of a series of tolerances around `start`, this is the
median of those that match, to be neither a lucky nor an unlucky one."""
function matching_tolerance(target, start, reference)
    # the next series only if the last one has no match. Large systems take longer, so they start with fewer tolerances.
    for ratio in (KIND == "pulley" ? (1.05, 1.01) : (1.15, 1.05, 1.01))
        steps = round(Int, log(100) / log(ratio))
        series = [start * 10 / ratio^k for k in 0:round(Int, 1.5steps)]  # from 10 start to start / 100
        matches = filter(tolerance -> abs(max_error(tolerance, reference) / target - 1) <= 0.1, series)
        isempty(matches) || return matches[cld(length(matches), 2)]
    end
    error("no tolerance with an error of $target m")
end

# a new data directory: SymbolicAWEModels.jl stores the compiled model there, and would load it in the next process
data = joinpath(mktempdir(), KIND == "kite" ? "kps4" : KIND == "vsm" ? SIZE : "pulley")
source = KIND == "vsm" ? vsm_kite_folder(SIZE) : joinpath(dirname(@__DIR__), "data", basename(data))
mkdir(data)
for name in readdir(source)  # without logs, which can be large, and stored models
    endswith(name, r"\.(arrow|bin)") || cp(joinpath(source, name), joinpath(data, name))
end
set_data_path(data)

"""Measure the times, and print them with the tolerance and the error."""
function measure()
    setup = @elapsed model = build(TOLERANCE)
    first_run = @elapsed fly!(model)
    reference = reshape(collect(reinterpret(Float64, read(REFERENCE))), 3, :, STEPS)
    tolerance = TARGET === nothing ? TOLERANCE : matching_tolerance(TARGET, TOLERANCE, reference)
    best = vsm_time = Inf
    for _ in 1:RUNS  # each from the start, which is not timed
        model = build(tolerance)
        GC.gc()
        time = @elapsed solves = fly!(model)
        time < best && ((best, vsm_time) = (time, solves))
    end
    stats = first(model).integrator.stats
    println("RESULT ", join((setup, first_run, best, stats.naccept, stats.nreject, tolerance,
                             max_error(tolerance, reference), vsm_time), ' '))
    return nothing
end

isfile(REFERENCE) ? measure() : write(REFERENCE, flown_positions(TOLERANCE))
