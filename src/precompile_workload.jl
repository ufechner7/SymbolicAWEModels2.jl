# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Simulate the hanging line, a small kite and a kite with panels with the API of SymbolicAWEModels.jl and the solver
# dnordsieckbdf_schur, the default of the menu, while the package is precompiled, so that Julia saves the compiled code
# with it. This helps other nets too: only the code that depends on the function that ModelingToolkit generates for each
# model is compiled again, and what depends on the type of the kernel, if the model has another combination of pulleys,
# winches, plates and panels than these three: none of them, winches and plates, as KPS4, or pulleys, winches and panels,
# as the V3 kite. With a pulley in the small kite, the first run of KPS4 takes longer. VortexStepMethod.jl has the number
# of panels in its types, so a part of its code is compiled again for a wing with another number of them. The other
# solvers are left out for a shorter precompilation: their first run compiles more.
# To switch it off while working on the package, write to LocalPreferences.toml in the root folder:
#
#     [ComposableAWEModels]
#     precompile_workload = false

"""Simulate the hanging line in the folder `data` shortly with the solver named `solver`, and use the functions that
read and change a model."""
function run_hanging_line(data, solver)
    set = Settings("system.yaml")
    set.solver = solver
    definition, transforms = load_authoring(joinpath(data, "hanging_line.yaml"); name = "hanging_line", set)
    # also from rows made in code, as in examples/saddle_model.jl
    segments = map(definition.segments) do segment
        KiteGeometry.line_segment(segment.name, segment.points, set; segment.rest_length, segment.diameter,
                                  unit_stiffness = 1000.0, model = SegmentSpring(; unit_damping = 1.0))
    end
    (; metadata, points) = definition
    sam = SymbolicAWEModel(set, SystemDefinition(; metadata, points, segments); transforms)
    init!(sam; prn = false)
    next_step!(sam; dt = 0.05)
    set.v_wind = 5.0
    next_step!(sam; dt = 0.05)
    set_run_value!(sam, :segments, 1, :rest_length, segments[1].rest_length)
    next_step!(sam; dt = 0.05)
    run_value(sam, :points, 1, :pos_w), run_value(sam, :points, 1, :vel_w), run_value(sam, :segments, 1, :force)
    return nothing
end

"""Simulate a small kite shortly with the solver named `solver`, and use the functions that read and change its parts: three
plates, and a tether of two segments on a winch. The data path must be that of the settings of KPS4, which have the values
of the winch and the coefficients of the plates."""
function run_small_kite(solver)
    set = Settings("system.yaml")
    set.solver = solver
    set.mass = 0.0  # the points have it
    free(name, pos_ENU, extra_mass) = Point(; name, pos_ENU, extra_mass, model = PointModel())
    points = [Point(; name = :ground, pos_ENU = [0.0, 0, 0], fixed = true), free(:middle, [0.0, 0, 10], 0.1),
              free(:kcu, [0.0, 0, 20], 2.0), free(:top, [0.0, 0, 25], 1.0), free(:left, [0.0, -2, 24], 0.5),
              free(:right, [0.0, 2, 24], 0.5)]
    line(name, a, b) = KiteGeometry.line_segment(name, (a, b), set; diameter = 0.004, unit_stiffness = 20000.0,
                                                 density = 724.0, model = SegmentSpring(; unit_damping = 100.0))
    segments = [line(:lower, :ground, :middle), line(:upper, :middle, :kcu), line(:left_line, :kcu, :left),
                line(:right_line, :kcu, :right), line(:top_line, :kcu, :top), line(:left_edge, :left, :top),
                line(:right_edge, :top, :right), line(:span, :left, :right)]
    tethers = [Tether(; name = :tether, segments = [:lower, :upper])]
    winches = [Winch(; name = :winch, tethers = [:tether], winch_point = :ground, model = WinchModel())]
    plate(name, point, y_airf, area) =
        SpanwiseStation(; name, wing = :wing, points = [point],
                        model = StationModel(; type = "STATIC", moment_frac = 0.0, chord = [1.0, 0.0, 0.0], y_airf, area,
                                             twist = 0.1))
    spanwise_stations = [plate(:main, :top, [0.0, 1.0, 0.0], 3.0), plate(:left_tip, :left, [0.0, 0.0, 1.0], 1.0),
                         plate(:right_tip, :right, [0.0, 0.0, -1.0], 1.0)]
    model = WingModel(; aero_mode = "AeroPlate", dynamics_type = "PARTICLE_DYNAMICS", origin_idx = :kcu,
                      z_ref_points = [:kcu, :top], y_ref_points = [:left, :right])
    wings = [Wing(; name = :wing, pos_ENU = zeros(3), body = :wing, model)]
    bodies = [Body(; name = :wing, pos_ENU = zeros(3), model = BodyModel())]
    definition = system_definition("small_kite", set; points, segments, tethers, winches, spanwise_stations, wings, bodies)
    sam = SymbolicAWEModel(set, definition)
    init!(sam; prn = false)
    next_step!(sam; dt = 0.05)
    set_run_value!(sam, :spanwise_stations, :left_tip, :twist, 0.12)
    next_step!(sam; set_values = [-5.0], dt = 0.05)
    run_value(sam, :tethers, :tether, :len), run_value(sam, :winches, :winch, :vel)
    run_value(sam, :points, :top, :aero_force), run_value(sam, :wings, 1, :pos_w)
    return nothing
end

"""Simulate the kite with two plates and [`ContinuousAero`](@ref) in the folder `data` shortly with the solver named
`solver`, with the `body_frame_damping` of its points only if it is `damped`. The data path must be this folder."""
function run_panel_kite(data, solver; damped)
    set = Settings("system.yaml")
    set.solver = solver
    definition, transforms = load_authoring(joinpath(data, "particle_structural_geometry.yaml"); set)
    damped || foreach(point -> point.model.body_frame_damping = nothing, definition.points)
    vsm_set = VortexStepMethod.VSMSettings(joinpath(data, "vsm_settings.yaml"); data_prefix = false)
    only(vsm_set.wings).spanwise_panel_distribution = VortexStepMethod.BILLOWING
    sam = SymbolicAWEModel(set, definition; transforms, vsm_set, aero = Dict(:main_wing => ContinuousAero()))
    init!(sam; prn = false)
    next_step!(sam; dt = 0.05)
    run_value(sam, :points, :le_left, :aero_force), run_value(sam, :wings, 1, :pos_w)
    return nothing
end

@setup_workload begin
    data = joinpath(dirname(@__DIR__), "data")
    hanging_line = joinpath(data, "hanging_line")
    panel_kite = joinpath(dirname(@__DIR__), "test", "data", "2plate_kite")
    data_path = get_data_path()
    register_definition_models()  # __init__ has not run yet
    @compile_workload begin
        set_data_path(hanging_line)
        run_hanging_line(hanging_line, "dnordsieckbdf_schur")
        set_data_path(joinpath(data, "kps4"))
        run_small_kite("dnordsieckbdf_schur")
        set_data_path(panel_kite)
        run_panel_kite(panel_kite, "dnordsieckbdf_schur"; damped = true)
        run_panel_kite(panel_kite, "dnordsieckbdf_schur"; damped = false)  # another type of kernel
    end
    set_data_path(data_path)
end
