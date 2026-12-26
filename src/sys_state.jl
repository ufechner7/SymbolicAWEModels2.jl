# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The state of a run as a `SysState` of KiteUtils.jl, and a `Logger` for it, as in SymbolicAWEModels.jl.

"""The number of positions and the numbers of the components, as `SysState` and `Logger` of KiteUtils need them.
After the points, there are four positions for each plate and each panel, and one for each body. There is always one
oriented frame."""
function sysstate_counts(sam)
    panels = sum(w -> length(running_engine(sam, w).gamma), findall(mode -> mode isa ContinuousAero, sam.aero); init = 0)
    return length(sam.definition.points) + 4 * (length(plate_stations(sam)) + panels) + length(sam.definition.bodies),
    (wings = length(sam.definition.wings), orients = max(1, length(sam.definition.bodies)),
     deflections = length(sam.definition.spanwise_stations), pulleys = length(sam.definition.pulleys),
     winches = length(sam.definition.winches),
     tethers = length(sam.definition.tethers), segments = length(sam.definition.segments), panels)
end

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
and the wind, the tension of each segment, the length of rope in the first segment of each pulley with its rate, the
unstretched length of each tether, and of each winch the speed, the force of its tethers, the torque of the motor, the
acceleration and the friction torque. For wings, also the forces of the plates and panels, the circulation of the panels, the twist of
the stations, and of each wing the pose, the motion, the force and the moment of its plates or panels, and its angles. The
corners of the plates and panels of each wing, and then the origins of the wings, follow the points in the positions. The apparent wind, the side slip, the wind and the velocity of the kite are those of the first wing. The air drag of a point has half of that of each of its segments.
During a run, it allocates nothing, but for the first call and the first one after a change of a parameter.
"""
function KiteUtils.update_sys_state!(state::SysState, sam::SymbolicAWEModel, zoom = 1.0)
    sam.set === nothing && error("update_sys_state!: $(sam.definition.metadata.name) has no settings")
    loads = point_loads!(sam)
    (; positions, velocities, drags, forces, tensions, wind) = loads
    (; wings) = loads
    places = length(positions) + 4 * (length(wings.plate_points) + length(state.gamma_distribution)) + length(wings.states)
    length(state.gamma_distribution) == panel_count(wings.panels) ||
        error("the SysState has $(length(state.gamma_distribution)) panels, but the model $(panel_count(wings.panels))")
    length(state.X) == places || error("the SysState has $(length(state.X)) positions, but the model $places")
    length(state.AoAs) == length(wings.states) ||
        error("the SysState has $(length(state.AoAs)) wings, but the model $(length(wings.states))")
    length(state.twist_angles) == length(wings.twists) ||
        error("the SysState has $(length(state.twist_angles)) stations, but the model $(length(wings.twists))")
    length(state.spring_force) == length(tensions) ||
        error("the SysState has $(length(state.spring_force)) segments, but the model $(length(tensions))")
    length(state.pulley_len) == length(loads.pulleys) ||
        error("the SysState has $(length(state.pulley_len)) pulleys, but the model $(length(loads.pulleys))")
    for p in eachindex(loads.pulleys)
        len, rate = loads.ropes[p]
        state.pulley_len[p], state.pulley_vel[p] = len, shown_speed(sam, p, rate)
    end
    length(state.l_tether) == length(loads.tether_lengths) ||
        error("the SysState has $(length(state.l_tether)) tethers, but the model $(length(loads.tether_lengths))")
    copyto!(state.l_tether, loads.tether_lengths)
    length(state.v_reelout) == length(loads.drums) ||
        error("the SysState has $(length(state.v_reelout)) winches, but the model $(length(loads.drums))")
    for (w, drum) in enumerate(loads.drums)
        p = length(loads.pulleys) + w
        speed = shown_speed(sam, p, last(loads.ropes[p]))
        state.v_reelout[w], state.winch_force[w], state.set_torque[w] = speed, norm(loads.pulls[w]), first(drum)
        state.winch_friction[w], state.winch_acc[w] = winch_rates(drum, speed, loads.pulls[w])
    end
    copyto!(state.v_wind_gnd, sam.set.wind_vec)  # not .=, which allocates here
    state.time = loads.time
    for i in eachindex(positions)
        state.X[i], state.Y[i], state.Z[i] = positions[i] .* zoom
        state.VX[i], state.VY[i], state.VZ[i] = velocities[i]
        state.drag_force_x[i], state.drag_force_y[i], state.drag_force_z[i] = drags[i]
        state.force_x[i], state.force_y[i], state.force_z[i] = forces[i]
        state.wind_x[i], state.wind_y[i], state.wind_z[i] = wind_at(loads.own_drag.profile, positions[i][3], wind)
    end
    copyto!(state.spring_force, tensions)
    isempty(wings.states) || write_wings!(state, loads, zoom)
    return nothing
end
