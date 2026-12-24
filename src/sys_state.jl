# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The state of a run as a `SysState` of KiteUtils.jl, and a `Logger` for it, as in SymbolicAWEModels.jl.

"""The number of positions and the numbers of the components, as `SysState` and `Logger` of KiteUtils need them.
There is always one oriented frame."""
sysstate_counts(sam) =
    length(sam.definition.points),
    (wings = 0, orients = 1, deflections = 0, pulleys = 0, winches = 0, tethers = 0, segments = 0, panels = 0)

"""
    SysState(sam::SymbolicAWEModel, zoom = 1.0; precision = KiteUtils.MyFloat)

The present state of `sam`, see [`update_sys_state!`](@ref).
"""
function KiteUtils.SysState(sam::SymbolicAWEModel, zoom = 1.0; precision = KiteUtils.MyFloat)
    points, counts = sysstate_counts(sam)
    state = SysState(points; counts..., precision)
    update_sys_state!(state, sam, zoom)
    return state
end

"""
    Logger(sam::SymbolicAWEModel, steps::Int; precision = KiteUtils.MyFloat)

A `Logger` of KiteUtils.jl for `steps` states of `sam`. Its type depends on the number of points and steps, so
Julia compiles its functions again for each.
"""
function KiteUtils.Logger(sam::SymbolicAWEModel, steps::Int; precision = KiteUtils.MyFloat)
    points, counts = sysstate_counts(sam)
    return Logger(points, steps; counts..., precision)
end

"""
    update_sys_state!(state::SysState, sam::SymbolicAWEModel, zoom = 1.0)

Write the present state of `sam` into `state`: the time, the wind of the settings, and of each point, also of the
fixed ones, the position, multiplied by `zoom`, the velocity, the air drag, the net force without the damping,
and the wind.
"""
function KiteUtils.update_sys_state!(state::SysState, sam::SymbolicAWEModel, zoom = 1.0)
    n = length(sam.definition.points)
    length(state.X) == n || error("the SysState has $(length(state.X)) positions, but the model $n points")
    sam.set === nothing && error("update_sys_state!: $(sam.definition.metadata.name) has no settings")
    state.time = sam.integrator === nothing ? 0.0 : sam.integrator.t
    state.v_wind_gnd .= sam.set.wind_vec
    for i in 1:n
        state.X[i], state.Y[i], state.Z[i] = point_state(sam, i) .* zoom
        state.VX[i], state.VY[i], state.VZ[i] = point_state(sam, i; velocity = true)
        state.drag_force_x[i], state.drag_force_y[i], state.drag_force_z[i] = point_drag(sam, i)
        state.force_x[i], state.force_y[i], state.force_z[i] = point_force(sam, i)
        state.wind_x[i], state.wind_y[i], state.wind_z[i] = point_wind(sam, i)
    end
    return nothing
end
