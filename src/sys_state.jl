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

"""An error if `state` does not have the numbers of a model: of positions, panels, wings, stations, segments, pulleys, tethers
and winches."""
function check_sizes(state, (places, panels, wings, stations, segments, pulleys, tethers, winches))
    check(column, count, name) = length(column) == count ||
        error("the SysState has $(length(column)) $name, but the model $count")
    check(state.gamma_distribution, panels, "panels")
    check(state.X, places, "positions")
    check(state.AoAs, wings, "wings")
    check(state.twist_angles, stations, "stations")
    check(state.spring_force, segments, "segments")
    check(state.pulley_len, pulleys, "pulleys")
    check(state.pulley_vel, pulleys, "pulleys")
    check(state.l_tether, tethers, "tethers")
    check(state.v_reelout, winches, "winches")
    check(state.set_torque, winches, "winches")
    return nothing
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
    check_sizes(state, (places, panel_count(wings.panels), length(wings.states), length(wings.twists), length(tensions),
                        length(loads.pulleys), length(loads.tether_lengths), length(loads.drums)))
    for p in eachindex(loads.pulleys)
        len, rate = loads.ropes[p]
        state.pulley_len[p], state.pulley_vel[p] = len, shown_speed(sam, p, rate)
    end
    copyto!(state.l_tether, loads.tether_lengths)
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

const MAX_BASE_SHIFT = 1e-3  # [m]: farther away, a fixed point of a log is not that of the model

"""
    update_from_sysstate!(sam::SymbolicAWEModel, state::SysState; vsm_min_wind = 0.5, vsm_warn_on_fail = false)

Put the run `sam` into the `state` of a run of the same model, for example one of a log, to look at it or to go on from there:

    init!(sam)
    log = load_log("my_run")
    update_from_sysstate!(sam, log.syslog[end])

This sets the positions and velocities of the free points, the lengths of the tethers, the ropes of the pulleys, the speeds
and torques of the winches, the twists of the stations, and the circulation of the panels. All other values follow from these.
It does not use the time and the wind of `state`, and `sam` keeps its parameters, such as the brakes.

It needs a run, so call [`init!`](@ref) before. It acts at once, and the solver restarts with the next step. Another `init!` is
not needed, but directly after this function, it keeps the whole state and only sets the time to zero. For wings with
[`ContinuousAero`](@ref), it solves the circulation, starting from that of the `state`; see [`next_step!`](@ref) for the `vsm`
options. If that solve fails, the rest of the state is already set.

Before anything changes, it is an error if the `state` has other numbers of components than the model, values that are not
finite or not possible, or a fixed point that is more than 1 mm away from that of the model. So the `state` must not have a
`zoom`. This also refuses the logs of KiteUtils.jl before version 0.12.2, which lack some of the columns. But `load_log` fills a
column that is missing in a file with zeros, so if for example only the velocities were removed from a newer log, they are zero
here, without an error. To go on from a state as exactly as possible, log it with `precision = Float64`.
"""
function update_from_sysstate!(sam::SymbolicAWEModel, state::SysState; vsm_min_wind = 0.5, vsm_warn_on_fail = false)
    check_state(sam, state)
    for i in eachindex(sam.definition.points)
        sam.free[i] == 0 && continue
        set_point_state!(sam, i, false, SVector(state.X[i], state.Y[i], state.Z[i]))
        set_point_state!(sam, i, true, SVector(state.VX[i], state.VY[i], state.VZ[i]))
    end
    foreach((i, len) -> set_tether_length!(sam, i, len), eachindex(state.l_tether), state.l_tether)
    for (p, len) in enumerate(state.pulley_len)
        set_rope_state!(sam, p, :len, len)
        set_rope_state!(sam, p, :vel, state.pulley_vel[p])
    end
    foreach((w, speed) -> set_winch_speed!(sam, w, speed), eachindex(state.v_reelout), state.v_reelout)
    isempty(state.set_torque) || set_torques!(sam, state.set_torque)
    foreach((s, twist) -> set_station_twist!(sam, s, twist), eachindex(state.twist_angles), state.twist_angles)
    last_panel = 0
    for mode in sam.aero
        mode isa ContinuousAero || continue
        panels = last_panel .+ eachindex(mode.gamma)
        mode.gamma .= view(state.gamma_distribution, panels)
        last_panel = last(panels)
    end
    sam.loaded = true
    refresh_aero!(sam; vsm_min_wind, vsm_warn_on_fail)
    return nothing
end

"""An error if [`update_from_sysstate!`](@ref) cannot put `sam` into the `state`. `load_log` replaces missing velocities, torques
and speeds of pulleys by zeros of the right size. KiteUtils.jl had all of these before `spring_force`, which is empty if it is
missing, so `check_sizes` finds the logs of the old versions."""
function check_state(sam, state)
    (; metadata, points, tethers, pulleys) = sam.definition
    sam.integrator === nothing && error("update_from_sysstate!: $(metadata.name) has no run yet, call init! first")
    places, counts = sysstate_counts(sam)
    check_sizes(state, (places, counts.panels, counts.wings, counts.deflections, counts.segments, counts.pulleys, counts.tethers,
                        counts.winches))
    for column in (:l_tether, :pulley_len, :pulley_vel, :v_reelout, :set_torque, :twist_angles, :gamma_distribution)
        all(isfinite, getproperty(state, column)) || error("update_from_sysstate!: $column has a value that is not finite")
    end
    for (i, point) in enumerate(points)
        position = SVector{3, Float64}(state.X[i], state.Y[i], state.Z[i])
        all(isfinite, position) && all(isfinite, (state.VX[i], state.VY[i], state.VZ[i])) ||
            error("update_from_sysstate!: the point $(point.name) has a position or velocity that is not finite")
        sam.free[i] > 0 || norm(position - point_state(sam, i)) <= MAX_BASE_SHIFT ||
            error("update_from_sysstate!: the fixed point $(point.name) is at $position in the SysState, but at " *
                  "$(point_state(sam, i)) in the model")
    end
    foreach(i -> check_tether_length(sam, i, state.l_tether[i]), eachindex(tethers))
    foreach(p -> check_rope_length(sam, p, state.pulley_len[p]), eachindex(pulleys))
    return nothing
end
