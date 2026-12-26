# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The kite with two plates in two chained transforms, for test_reposition.jl. Its reference values come from the same code with
# SymbolicAWEModels.jl: include it after one of the packages.

@isdefined(vsm_kite_model) || include(joinpath(dirname(@__DIR__), "examples", "vsm_kite_model.jl"))

"""The settings, the definition and the transforms: the first one turns the wing about the ground point, which is not at the
origin, and the second one two points of the wing about the origin of the wing."""
function chained_kite(package)
    package.set_data_path(joinpath(@__DIR__, "data", "2plate_kite"))
    (; set, definition, transforms) = vsm_kite_model(package, "2plate")
    main, moved = only(transforms), [1, 2]  # le_left and te_left
    main.base_pos .= [10.0, 5.0, 0.0]
    package.KiteGeometry.place!(definition, transforms)
    filter!(i -> !(i in moved), main.points)
    wing = main.body
    first_pos, origin = definition.points[1].pos_ENU, definition.bodies[wing].pos_ENU
    direction = (first_pos - origin) / sqrt(sum(abs2, first_pos - origin))
    child = package.KiteGeometry.Transform(; name = :left_side, elevation = asin(direction[3]),
                                           azimuth = atan(direction[2], direction[1]), heading = 0.0, base_transform = 1,
                                           rot_point = [1 => 1.0], points = moved)
    return set, definition, [main, child]
end

"""The positions and velocities of all points of `sam`, 6 × points, after `reposition!` from a state where they move."""
function turned_states(package, sam; update_vel)
    points = eachindex(sam.definition.points)
    for i in points
        sam.definition.points[i].fixed && continue
        package.set_run_value!(sam, :points, i, :vel_w, [0.3i, -0.2i, 0.1i])
    end
    main, child = sam.transforms
    main.elevation, main.azimuth, main.heading = deg2rad.((60, 10, 25))
    main.elevation_vel, main.azimuth_vel, main.turn_rate = 0.1, -0.2, 0.3
    child.elevation += deg2rad(5)
    child.azimuth_vel = 0.4
    package.reposition!(sam; update_vel)
    value(i, quantity) = package.run_value(sam, :points, i, quantity)
    return reduce(hcat, [[value(i, :pos_w); value(i, :vel_w)] for i in points])
end
