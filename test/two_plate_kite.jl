# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The kite with two plates of SymbolicAWEModels.jl, in test/data/2plate_kite, for the tests with ContinuousAero.

using SymbolicAWEModels2
using SymbolicAWEModels2: VortexStepMethod

"""The settings, the definition, the transforms and the VSM settings of the kite with two plates, after
`change_files!(folder)` in a copy of its files."""
function two_plate_kite(change_files! = identity)
    folder = joinpath(mktempdir(), "2plate_kite")
    cp(joinpath(@__DIR__, "data", "2plate_kite"), folder)
    change_files!(folder)
    set_data_path(folder)
    set = Settings("system.yaml")
    definition, transforms = load_authoring(joinpath(folder, "particle_structural_geometry.yaml"); set)
    # not supported yet; it does not matter for the geometry
    foreach(point -> point.model.body_frame_damping = nothing, definition.points)
    vsm_set = VortexStepMethod.VSMSettings(joinpath(folder, "vsm_settings.yaml"); data_prefix = false)
    only(vsm_set.wings).spanwise_panel_distribution = VortexStepMethod.BILLOWING
    only(vsm_set.wings).billowing_percentage = 8.0
    return set, definition, transforms, vsm_set
end

const CONTINUOUS = Dict(:main_wing => ContinuousAero())
