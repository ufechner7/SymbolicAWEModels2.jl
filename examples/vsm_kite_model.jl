# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Kites with ContinuousAero, whose panels are solved with VortexStepMethod.jl, for this package and for
# SymbolicAWEModels.jl: include it after one of them.

using KiteUtils: Settings

"""The folder with the data of the kite `kind`: `"2plate"` is that of the tests, and `"v3"` that in the environment variable
`V3_DATA`, the folder data of V3Kite.jl. What follows a `_` in its name
does not matter, see [`vsm_kite_model`](@ref)."""
function vsm_kite_folder(kind)
    kind = first(split(kind, '_'))
    kind == "2plate" && return joinpath(dirname(@__DIR__), "test", "data", "2plate_kite")
    kind == "v3" || error("unknown kite: $kind")
    haskey(ENV, "V3_DATA") || error("set V3_DATA to the folder data of V3Kite.jl")
    return abspath(ENV["V3_DATA"])
end

"""
    vsm_kite_model(package, kind)

The settings, the definition, the transforms, the VSM settings and the aerodynamics of the kite `kind`, see
[`vsm_kite_folder`](@ref), for the module `package`. The data path must be a copy of its folder. The brakes of the winches are
on. The wind depends on the height. The points have no `body_frame_damping`, except for `"2plate_damped"` and `"v3_damped"`, with
that of the files, and for example `"v3_z32"`, with `[0, 0, 32]` for the points that are damped in the files.
"""
function vsm_kite_model(package, kind)
    kind, damping = [split(kind, '_'); ""]
    set = Settings(kind == "v3" ? "system_psm.yaml" : "system.yaml")
    set.profile_law, set.alpha, set.h_ref = 1, 0.14, 10.0
    folder = package.get_data_path()
    file = kind == "v3" ? "struc_geometry.yaml" : "particle_structural_geometry.yaml"
    definition, transforms = package.load_authoring(joinpath(folder, file); set)
    if startswith(damping, 'z')
        for point in definition.points
            is_damped = !all(iszero, something(point.model.body_frame_damping, 0.0))
            is_damped && (point.model.body_frame_damping = [0.0, 0.0, parse(Float64, damping[2:end])])
        end
    elseif damping != "damped"
        foreach(point -> point.model.body_frame_damping = nothing, definition.points)
        foreach(tether -> tether.model.body_frame_damping = nothing, definition.tethers)
    end
    foreach(winch -> winch.model.brake = 1.0, definition.winches)
    VSM = package.VortexStepMethod
    vsm_set = VSM.VSMSettings(joinpath(folder, "vsm_settings.yaml"); data_prefix = false)
    if kind == "2plate"  # its settings do not know the panels, as in the tests of SymbolicAWEModels.jl
        wing = only(vsm_set.wings)
        wing.spanwise_panel_distribution, wing.billowing_percentage = VSM.BILLOWING, 8.0
    end
    aero = Dict(wing.name => package.ContinuousAero() for wing in definition.wings)
    return (; set, definition, transforms, vsm_set, aero)
end
