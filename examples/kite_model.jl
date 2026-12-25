# Copyright (c) 2026 Bart van de Lint, Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Kites with flat plates on a tether with a winch, for this package and for SymbolicAWEModels.jl: include it after one of
# them. The settings are those in data/kps4. The four-point kite is that of the tests of SymbolicAWEModels.jl.

using KiteUtils: KiteUtils, Settings
using LinearAlgebra: norm

"""
    kite_model(set, kind, segments; brake = true)

The definition and the transforms of a kite on a tether of `segments` segments and 150 m. The `kind` is `"kps4"`, the
four-point kite, or `"wing20"`, an arc of 2 x 10 points with a plate each and a bridle line to each. The winch has its brake
on or off. `steer!` turns both.
"""
function kite_model(set, kind, segments; brake = true)
    set.upwind_dir = -90.0
    parts = kind == "kps4" ? kps4_parts(set) : kind == "wing20" ? wing_parts(set, 10) : error("unknown kite: $kind")
    (; points, lines, stations, model) = parts
    set.mass = 0.0  # the points have it already
    pushfirst!(points, Point(; name = :ground, pos_ENU = zeros(3), fixed = true))
    tether = KiteGeometry.expand_tether!(points, lines, fill(nothing, length(points)), :main_tether, :ground, :kcu, segments,
                                         set; init = (; init_stretched_length = set.l_tethers[1]),
                                         model = KiteGeometry.NoModel(), segment_model = SegmentSpring())
    winch = Winch(; name = :winch, tethers = [:main_tether], winch_point = :ground, model = WinchModel(; brake = float(brake)))
    wing = Wing(; name = :wing, pos_ENU = zeros(3), body = :wing, model)
    body = Body(; name = :wing, pos_ENU = zeros(3), model = BodyModel())
    definition = system_definition("$(kind)x$segments", set; points, segments = lines, tethers = [tether], winches = [winch],
                                   spanwise_stations = stations, wings = [wing], bodies = [body])
    transform = KiteGeometry.Transform(; name = :main_tf, elevation = deg2rad(set.elevation), azimuth = 0.0, heading = 0.0,
                                       base_pos = zeros(3), base_point = 1, points = collect(2:length(points)), body = 1,
                                       bodies = [1])
    KiteGeometry.place!(definition, [transform])
    return definition, [transform]
end

"""A straight line between two points at the `positions`, a bit shorter than their distance, so that it is tight."""
function kite_line(set, positions, a, b; options...)
    return KiteGeometry.line_segment(Symbol(a, :_, b), (a, b), set; diameter = 0.001 * set.d_line,
                                     rest_length = 0.9975 * norm(positions[b] - positions[a]), model = SegmentSpring(; options...))
end

"""A flat plate with the `area` [m²] and the `twist` [°] on a `point`."""
plate(name, point, y_airf, area, twist) =
    SpanwiseStation(; name, wing = :wing, points = [point],
                    model = StationModel(; type = "STATIC", moment_frac = 0.0, chord = [1.0, 0.0, 0.0], y_airf, area,
                                         twist = deg2rad(twist)))

"""The control unit of the kite, its other points, lines and plates, and the model of the wing: the four-point kite."""
function kps4_parts(set)
    names = (:kcu, :nose, :top, :right, :left)
    positions = Dict(zip(names, KiteUtils.get_particles(set.height_k, set.h_bridle, set.width, set.m_k)[2:6]))
    rest = (1 - set.rel_nose_mass) * set.mass
    side = (1 - set.rel_top_mass) * rest / 2
    masses = Dict(:kcu => set.kcu_mass, :nose => set.rel_nose_mass * set.mass, :top => set.rel_top_mass * rest,
                  :right => side, :left => side)
    points = [Point(; name, pos_ENU = positions[name], extra_mass = masses[name]) for name in names]
    pairs = [(:kcu, :nose), (:right, :nose), (:right, :left), (:top, :right), (:left, :kcu), (:right, :kcu), (:top, :left),
             (:left, :nose), (:nose, :top)]
    lines = KiteGeometry.Segment[kite_line(set, positions, a, b) for (a, b) in pairs]
    rel_side = set.rel_side_area / 100
    stations = [plate(:main, :top, [0.0, 1.0, 0.0], set.area, set.alpha_zero),
                plate(:right_tip, :right, [0.0, 0.0, -1.0], set.area * rel_side, set.alpha_ztip),
                plate(:left_tip, :left, [0.0, 0.0, 1.0], set.area * rel_side, set.alpha_ztip)]
    model = WingModel(; aero_mode = "AeroPlate", dynamics_type = "PARTICLE_DYNAMICS", origin_idx = :kcu,
                      z_ref_points = [[:right, :left], :top], y_ref_points = [:left, :right], drag_corr = 0.93 * (1 - rel_side))
    return (; points, lines, stations, model)
end

"""The same for an arc of 2 x `n` points above the control unit, in the front and in the back, each with a plate."""
function wing_parts(set, n)
    kcu = [0.0, 0.0, 10.0]  # not at the ground, because the tether needs a direction
    radius, chord = 5.0, 1.8
    positions = Dict(:kcu => kcu)
    points, stations = [Point(; name = :kcu, pos_ENU = kcu, extra_mass = set.kcu_mass)], SpanwiseStation[]
    name(row, i) = Symbol(row, i)
    for i in 1:n, (row, x) in ((:front, -chord / 2), (:back, chord / 2))
        angle = deg2rad(-60 + 120 * (i - 1) / (n - 1))  # from the left tip to the right one, with y to the right
        positions[name(row, i)] = kcu + [x, radius * sin(angle), 3 + radius * cos(angle)]
        push!(points, Point(; name = name(row, i), pos_ENU = positions[name(row, i)], extra_mass = set.mass / 2n))
        push!(stations, plate(Symbol(:plate_, row, i), name(row, i), [0.0, cos(angle), -sin(angle)], 1.6 * set.area / 2n, 4.0))
    end
    bars = [[(name(row, i), name(row, i + 1)) for row in (:front, :back) for i in 1:n-1]
            [(name(row, i), name(row, i + 2)) for row in (:front, :back) for i in 1:n-2]  # stiff against bending
            [(name(:front, i), name(:back, i)) for i in 1:n]
            [(name(:front, i), name(:back, i + 1)) for i in 1:n-1]
            [(name(:back, i), name(:front, i + 1)) for i in 1:n-1]]
    lines = KiteGeometry.Segment[[kite_line(set, positions, a, b; compression_frac = 1.0) for (a, b) in bars]
                                 [kite_line(set, positions, :kcu, name(row, i)) for row in (:front, :back) for i in 1:n]]
    middle = [name(row, i) for row in (:front, :back) for i in (n ÷ 2, n ÷ 2 + 1)]
    model = WingModel(; aero_mode = "AeroPlate", dynamics_type = "PARTICLE_DYNAMICS", origin_idx = :kcu,
                      z_ref_points = [:kcu, middle], y_ref_points = [[:front1, :back1], [name(:front, n), name(:back, n)]],
                      drag_corr = 0.93)
    return (; points, lines, stations, model)
end

"""Add `twist` [rad] to that of the plates at the left tip of the kite, and subtract it at the right one. With 0, the kite
flies straight."""
function steer!(sam, twist)
    names = [station.name for station in sam.definition.spanwise_stations]
    left = filter(name -> name in (:left_tip, :plate_front1, :plate_back1, :plate_front2, :plate_back2), names)
    n = length(names) ÷ 2
    right = filter(name -> name in (:right_tip, Symbol(:plate_front, n), Symbol(:plate_back, n), Symbol(:plate_front, n - 1),
                                    Symbol(:plate_back, n - 1)), names)
    for (side, change) in ((left, twist), (right, -twist)), name in side
        base = sam.definition.spanwise_stations[name].twist
        set_run_value!(sam, :spanwise_stations, name, :twist, base + change)
    end
    return nothing
end
