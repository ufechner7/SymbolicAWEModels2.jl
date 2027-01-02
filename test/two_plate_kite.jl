# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The kite with two plates of SymbolicAWEModels.jl, in test/data/2plate_kite, for the tests with ContinuousAero.

using ComposableAWEModels
using ComposableAWEModels: VortexStepMethod

"""The settings, the definition, the transforms and the VSM settings of the kite with two plates, after
`change_files!(folder)` in a copy of its files."""
function two_plate_kite(change_files! = identity)
    folder = joinpath(mktempdir(), "2plate_kite")
    cp(joinpath(@__DIR__, "data", "2plate_kite"), folder)
    change_files!(folder)
    set_data_path(folder)
    set = Settings("system.yaml")
    definition, transforms = load_authoring(joinpath(folder, "particle_structural_geometry.yaml"); set)
    # the reference values of most tests are without damping, see test_frame_damping.jl for those with it
    foreach(point -> point.model.body_frame_damping = nothing, definition.points)
    vsm_set = VortexStepMethod.VSMSettings(joinpath(folder, "vsm_settings.yaml"); data_prefix = false)
    only(vsm_set.wings).spanwise_panel_distribution = VortexStepMethod.BILLOWING
    only(vsm_set.wings).billowing_percentage = 8.0
    return set, definition, transforms, vsm_set
end

const CONTINUOUS = Dict(:main_wing => ContinuousAero())

"""The model of the kite, with a wind that depends on the height, after `change!(set, definition, vsm_set)`."""
function circulation_model(change! = Returns(nothing))
    set, definition, transforms, vsm_set = two_plate_kite()
    set.profile_law, set.alpha, set.h_ref = 1, 0.14, 10.0
    change!(set, definition, vsm_set)
    return SymbolicAWEModel(set, definition; transforms, vsm_set, aero = CONTINUOUS)
end

"""Move each free point from its place in the definition, and give it a velocity, for the solve number `n`."""
function move!(sam, n)
    for (i, point) in enumerate(sam.definition.points)
        point.fixed && continue
        set_run_value!(sam, :points, i, :pos_w, point.pos_ENU + 0.02 * n * [sin(i), sin(2i), sin(3i)])
        set_run_value!(sam, :points, i, :vel_w, [1.0, 2.0, -1.0] * (2 - n) + 0.5 * [sin(5i), cos(7i), sin(9i)])
    end
    return nothing
end
