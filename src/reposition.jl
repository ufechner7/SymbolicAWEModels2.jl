# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Turn the points of a run to another elevation, azimuth and heading, as in SymbolicAWEModels.jl. KiteGeometry.jl calculates
# the rotation of each transform.

"""The present `Pose` of `sam` for KiteGeometry.jl: the position of each point, and the origin and the frame of each body."""
function KiteGeometry.Pose(sam::SymbolicAWEModel)
    poses = [wing_pose(sam, body_wing(sam, b)) for b in eachindex(sam.definition.bodies)]
    return KiteGeometry.Pose([point_state(sam, i) for i in eachindex(sam.definition.points)],
                             SVector{3, Float64}[last(pose) for pose in poses],
                             SMatrix{3, 3, Float64, 9}[first(pose) for pose in poses])
end

"""
    reposition!(sam::SymbolicAWEModel, transforms = sam.transforms; update_vel = false, vsm_min_wind = 0.5,
                vsm_warn_on_fail = false)

Turn the points of `sam` to the present `elevation`, `azimuth` and `heading` [rad] of each of the `transforms`, about its base
where that is now. The base does not move, and a chained transform is not carried along with it. The velocities turn with the
points, so that the motion of the kite stays the same as seen from itself. With `update_vel`, they are set to the rates of the
transforms instead, and to zero for the points that no transform moves. Lengths, tethers, pulleys and winches do not change.

    sam.transforms[1].heading = deg2rad(20)
    reposition!(sam)

During a run, this acts at once: it solves the circulation of the wings with [`ContinuousAero`](@ref) again, see
[`next_step!`](@ref) for the `vsm` options, and the solver restarts with the next step. If that solve fails, the points have
already moved. The new positions and velocities are also the start of all later calls of [`init!`](@ref). A transform that would
move a fixed point is an error, and then nothing changes.
"""
function KiteGeometry.reposition!(sam::SymbolicAWEModel, transforms = sam.transforms; update_vel::Bool = false,
                                  vsm_min_wind = 0.5, vsm_warn_on_fail = false)
    (; points) = sam.definition
    pose = KiteGeometry.Pose(sam)
    velocities = [point_state(sam, i; velocity = true) for i in eachindex(points)]
    for transform in transforms
        before = copy(pose.pos)
        rotation = KiteGeometry.turn!(pose, transforms, transform)
        for i in transform.points
            all(isfinite, pose.pos[i]) || error("transform $(transform.name): its angles must be finite")
            velocities[i] = rotation * velocities[i]
            point_type(points[i]) == STATIC && norm(pose.pos[i] - before[i]) > MAX_FIXED_SHIFT &&
                error("transform $(transform.name): it would move the fixed point $(points[i].name)")
        end
    end
    update_vel && (velocities = first(KiteGeometry.transform_velocities(pose, transforms)))
    all(velocity -> all(isfinite, velocity), velocities) || error("reposition!: the rates of the transforms must be finite")
    for (i, point) in enumerate(points)
        point_type(point) == STATIC && continue
        set_point_state!(sam, i, false, pose.pos[i])
        set_point_state!(sam, i, true, velocities[i])
    end
    sam.integrator === nothing || refresh_aero!(sam; vsm_min_wind, vsm_warn_on_fail)
    return sam
end

const MAX_FIXED_SHIFT = 1e-6  # [m]: a smaller one of a fixed point is only rounding
