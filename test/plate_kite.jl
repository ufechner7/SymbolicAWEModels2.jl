# SPDX-FileCopyrightText: 2026 Bart van de Lint, Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The four-point kite KPS4 with flat plates, for the tests with a wing.
#
# Copied from test/util.jl of SymbolicAWEModels.jl. Changed: the names and the options.

using KiteUtils, LinearAlgebra, ComposableAWEModels

"""
    plate_kite(; wing = true, start...)

The settings, the definition and the transforms of the four-point kite on a tether with a winch. Without `wing`, it is
only its points and segments. `start` are options of the transform, such as `azimuth_vel` [rad/s].
"""
function plate_kite(; wing = true, start...)
    data_path = joinpath(mktempdir(), "kps4")
    cp(joinpath(dirname(@__DIR__), "data", "kps4"), data_path)
    set_data_path(data_path)
    set = Settings("system.yaml")
    set.upwind_dir = -90.0

    _, pos_kcu, pos_nose, pos_top, pos_right, pos_left =
        KiteUtils.get_particles(set.height_k, set.h_bridle, set.width, set.m_k)
    k_nose = set.rel_nose_mass * set.mass
    k_top = set.rel_top_mass * (1.0 - set.rel_nose_mass) * set.mass
    k_side = 0.5 * (1.0 - set.rel_top_mass) * (1.0 - set.rel_nose_mass) * set.mass
    set.mass = 0.0
    positions = (kcu = pos_kcu, nose = pos_nose, top = pos_top, right = pos_right, left = pos_left)

    points = [Point(; name = :ground, pos_ENU = zeros(3), fixed = true),
              Point(; name = :kcu, pos_ENU = pos_kcu, extra_mass = set.kcu_mass),
              Point(; name = :nose, pos_ENU = pos_nose, extra_mass = k_nose),
              Point(; name = :top, pos_ENU = pos_top, extra_mass = k_top),
              Point(; name = :right, pos_ENU = pos_right, extra_mass = k_side),
              Point(; name = :left, pos_ENU = pos_left, extra_mass = k_side)]
    pairs = [(:kcu, :nose), (:right, :nose), (:right, :left), (:top, :right), (:left, :kcu), (:right, :kcu),
             (:top, :left), (:left, :nose), (:nose, :top)]
    segments = KiteGeometry.Segment[
        KiteGeometry.line_segment(Symbol(a, :_, b), (a, b), set; diameter = 0.001 * set.d_line, model = SegmentSpring(),
                                  rest_length = 0.9975 * norm(positions[b] - positions[a])) for (a, b) in pairs]
    tethers = [KiteGeometry.expand_tether!(points, segments, fill(nothing, length(points)), :main_tether, :ground, :kcu,
                                           set.segments, set; init = (; init_stretched_length = set.l_tethers[1]),
                                           model = KiteGeometry.NoModel(), segment_model = SegmentSpring())]
    winches = [Winch(; name = :winch, tethers = [:main_tether], winch_point = :ground)]

    rel_side = set.rel_side_area / 100
    plate(name, point, y_airf, area, twist) =
        SpanwiseStation(; name, wing = :plate_wing, points = [point],
                        model = StationModel(; type = "STATIC", moment_frac = 0.0, chord = [1.0, 0.0, 0.0], y_airf, area,
                                             twist = deg2rad(twist)))
    parts = wing ? (;
        spanwise_stations = [plate(:main, :top, [0.0, 1.0, 0.0], set.area, set.alpha_zero),
                             plate(:right_tip, :right, [0.0, 0.0, -1.0], set.area * rel_side, set.alpha_ztip),
                             plate(:left_tip, :left, [0.0, 0.0, 1.0], set.area * rel_side, set.alpha_ztip)],
        wings = [Wing(; name = :plate_wing, pos_ENU = zeros(3), body = :plate_wing,
                      model = WingModel(; aero_mode = "AeroPlate", dynamics_type = "PARTICLE_DYNAMICS",
                                        z_ref_points = [[:right, :left], :top], y_ref_points = [:left, :right],
                                        origin_idx = :kcu, drag_corr = 0.93 * (1.0 - rel_side)))],
        bodies = [Body(; name = :plate_wing, pos_ENU = zeros(3), extra_mass = 0.0,
                       extra_inertia_KA = Matrix(Diagonal(ones(3))), model = BodyModel(; angular_damping = 0.0))]) : (;)
    definition = system_definition("plate_kite", set; points, segments, tethers, winches, parts...)
    target = wing ? (; body = 1, bodies = [1]) : (; rot_point = [2 => 1.0])
    transforms = [KiteGeometry.Transform(; name = :main_tf, elevation = deg2rad(set.elevation), azimuth = 0.0,
                                         heading = 0.0, base_pos = zeros(3), base_point = 1,
                                         points = collect(2:length(definition.points)), target..., start...)]
    KiteGeometry.place!(definition, transforms)
    return set, definition, transforms
end
