# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# Copied from test/test_aero_modes.jl of SymbolicAWEModels.jl. Changed: the names of the package and of the function that
# builds the kite; only the case "continuous particle", because the other modes are not supported, or have no forces
# (AeroNone, see test_wing.jl); a new model for each pose, because `place!` of a model is not supported; the circulation is
# in `gamma` of the aerodynamic model; and `ω_b` cannot be set, so the test of `turn_rates` takes that of the run. Left out:
# `circulation_alpha`, and `fix_static`, which is not supported: the wing is free during the short step after a deformation.
# The reference is the VSM on the panels of the last solve, as there.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using LinearAlgebra, ComposableAWEModels, Test
@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))
@isdefined(two_plate_kite) || include(joinpath(@__DIR__, "two_plate_kite.jl"))
using ComposableAWEModels: refresh_aero!

model_force_moment(sam, wing) =
    (Vector(run_value(sam, :wings, wing, :aero_force_b)), Vector(run_value(sam, :wings, wing, :aero_moment_b)))

"""Full nonlinear VSM `solve!` on the wing's current panel geometry: the total body-frame force and moment about the
reference point (= body origin)."""
function vsm_reference_force_moment(sam, wing)
    mode = sam.aero[wing]
    VortexStepMethod.solve!(mode.vsm_solver, mode.vsm_aero)
    scale, sol = 1.0 + mode.aero_scale_chord, mode.vsm_solver.sol
    return scale .* Vector(sol.force), scale .* Vector(sol.moment)
end

"""Signed projections of a body-frame aero force onto the wind-axis triad: `drag` along the apparent wind, `lift` along
`va × span`, `side` completing the triad."""
function wind_frame_force(force_b, va_b; span_b = [0.0, 1.0, 0.0])
    drag_dir = normalize(va_b)
    lift_dir = normalize(cross(va_b, span_b))
    return (; drag = dot(force_b, drag_dir), lift = dot(force_b, lift_dir), side = dot(force_b, cross(lift_dir, drag_dir)))
end

rel_error(value, reference) = norm(value .- reference) / norm(reference)

"""A model with the main transform (elevation, azimuth, heading) and wind speed of a `(elevation, azimuth, heading, v_wind)`
tuple, after `init!` and one very short step."""
function posed_model((elevation, azimuth, heading, v_wind))
    set, sys, transforms, vsm_set = two_plate_kite()
    transform = transforms[:main_transform]
    transform.elevation, transform.azimuth, transform.heading = elevation, azimuth, heading
    transform.elevation_vel = transform.azimuth_vel = 0.0
    KiteGeometry.place!(sys, transforms)
    set.v_wind = v_wind
    sam = SymbolicAWEModel(set, sys; transforms, vsm_set, aero = CONTINUOUS)
    init!(sam; prn = false)
    next_step!(sam; dt = 1e-5, vsm_interval = 1)
    return sam
end

function settle_aero!(sam; steps = 25, dt = 0.02)
    foreach(_ -> next_step!(sam; dt, vsm_interval = 1), 1:steps)
    next_step!(sam; dt = 1e-5, vsm_interval = 1)
    return nothing
end

aero_poses = [
    (deg2rad(60), 0.0,           0.0,           15.0),
    (deg2rad(70), deg2rad(12),   0.0,           16.0),
    (deg2rad(52), deg2rad(-15),  deg2rad(8),    18.0),
    (deg2rad(64), 0.0,           deg2rad(-10),  20.0),
]

@testset "Aero modes: continuous particle" begin
    case = (force_rtol=0.006, moment_rtol=0.06, moment_lever=0.04, drag_rtol=0.005, lift_rtol=0.05, side_atol=0.02,
            yaw_rtol=0.08, motion_rtol=0.08, motion_drag_rtol=0.002)
    wing = 1

    @testset "pose sweep" begin
        for pose in aero_poses
            sam = posed_model(pose)
            force, moment = model_force_moment(sam, wing)
            @test all(isfinite, force)
            @test all(isfinite, moment)
            force_ref, moment_ref = vsm_reference_force_moment(sam, wing)
            @test norm(force_ref) > 1.0
            @test rel_error(force, force_ref) < case.force_rtol
            @test dot(force, force_ref) / (norm(force) * norm(force_ref)) > cos(deg2rad(1))

            # Drag, lift and side each within their own budget: |F| is lift-dominated, so its norm cannot see a drag error.
            va_b = run_value(sam, :wings, wing, :va_b)
            split, split_ref = wind_frame_force(force, va_b), wind_frame_force(force_ref, va_b)
            @test abs(split.drag - split_ref.drag) / abs(split_ref.drag) < case.drag_rtol
            @test abs(split.lift - split_ref.lift) / abs(split_ref.lift) < case.lift_rtol
            @test abs(split.side - split_ref.side) / norm(force_ref) < case.side_atol
            @test split.drag > 0
            @test 1.0 < abs(split.lift / split.drag) < 30.0

            # Componentwise, so a wrong Mz cannot hide inside |M|.
            moment_tol = case.moment_rtol * norm(moment_ref) + case.moment_lever * norm(force_ref)
            for axis in 1:3
                @test abs(moment[axis] - moment_ref[axis]) <= moment_tol
            end
        end
    end

    sam = posed_model(aero_poses[1])
    mode = sam.aero[wing]
    @testset "dynamic run" begin
        force0, _ = model_force_moment(sam, wing)
        bound = 50.0 * max(norm(force0), 1.0)
        for _ in 1:20
            next_step!(sam; dt = 0.05, vsm_interval = 1)
            force, moment = model_force_moment(sam, wing)
            @test all(isfinite, force)
            @test all(isfinite, moment)
            @test norm(force) < bound
        end
    end

    # Runs on the converged state the dynamic run leaves behind. The LOOP solver converges on `normalized_error < rtol`, so
    # `rtol = 0` never converges and `max_iterations` bounds what the failure costs.
    @testset "failed solve warns and is reused" begin
        solver = mode.vsm_solver
        rtol, max_iterations = solver.rtol, solver.max_iterations
        gamma, v_ind = copy(mode.gamma), copy(mode.v_ind)
        solver.rtol, solver.max_iterations = 0.0, 2
        @test_throws VortexStepMethod.SolveFailure next_step!(sam; dt = 0.05, vsm_interval = 1)
        logs, _ = Test.collect_test_logs() do
            foreach(_ -> next_step!(sam; dt = 0.05, vsm_interval = 2, vsm_warn_on_fail = true), 1:4)
        end
        # One warning per scheduled update, so the schedule is intact.
        @test count(record -> occursin("The last induced velocity stays", record.message), logs) == 2
        @test solver.lr.gamma_new != gamma
        @test mode.gamma == gamma && mode.v_ind == v_ind
        solver.rtol, solver.max_iterations = rtol, max_iterations
        next_step!(sam; dt = 0.05, vsm_interval = 1)
        @test mode.gamma != gamma
    end

    # Gamma is the aerodynamic state: a refresh from it gives the same circulation whatever the solver last held.
    @testset "circulation is the SysState's gamma_distribution" begin
        gamma = copy(mode.gamma)
        @test any(!iszero, gamma)
        @test SysState(sam; precision = Float64).gamma_distribution == gamma
        refresh_aero!(sam)
        refreshed = copy(mode.gamma)
        copyto!(mode.gamma, gamma)
        fill!(mode.vsm_solver.sol.gamma_distribution, 1.0)
        refresh_aero!(sam)
        @test mode.gamma ≈ refreshed rtol = 1e-12
        @test SysState(sam; precision = Float64).gamma_distribution == mode.gamma
    end

    @testset "particle wing ω_b" begin
        sam = posed_model(aero_poses[1])
        settle_aero!(sam; steps = 10)
        rot_before = run_value(sam, :wings, wing, :R_b_to_w)
        next_step!(sam; dt = 1e-4, vsm_interval = 1)
        rot_after = run_value(sam, :wings, wing, :R_b_to_w)
        spin = ((rot_after .- rot_before) ./ 1e-4) * rot_after'
        omega_w = 0.5 .* [spin[3, 2] - spin[2, 3], spin[1, 3] - spin[3, 1], spin[2, 1] - spin[1, 2]]
        omega_measured = rot_after' * omega_w
        ω_b = run_value(sam, :wings, wing, :ω_b)
        @test norm(omega_measured) > 1e-3
        @test norm(ω_b) > 1e-3
        @test isapprox(ω_b, omega_measured; atol = 0.05 * norm(omega_measured) + 1e-4)
        # SysState turn_rates hold the body-frame rate
        @test !isapprox(run_value(sam, :wings, wing, :turn_rate), ω_b)
        @test SysState(sam).turn_rates ≈ ω_b
    end

    # The yaw contract, stated as a symmetry so it needs no VSM reference: mirroring an antisymmetric deformation must mirror
    # Mz, a symmetric wing must barely yaw, and the deformation must excite yaw at all.
    @testset "yaw antisymmetry" begin
        sam = posed_model(aero_poses[1])
        base_pos = Dict(i => run_value(sam, :points, i, :pos_w) for i in 1:6)
        base_vel = zeros(3)
        normal_w = run_value(sam, :wings, wing, :R_b_to_w)[:, 3]
        function held(delta)
            for (i, pos) in base_pos
                side = i == 2 ? 1 : i == 6 ? -1 : 0  # the trailing edge of the left and of the right station
                set_run_value!(sam, :points, i, :pos_w, pos + side * delta * normal_w)
                set_run_value!(sam, :points, i, :vel_w, base_vel)
            end
            init!(sam; prn = false)
            next_step!(sam; dt = 1e-5, vsm_interval = 1)
            return model_force_moment(sam, wing)
        end
        force_pos, moment_pos = held(0.05)
        _, moment_neg = held(-0.05)
        _, moment_flat = held(0.0)
        @test abs(moment_pos[3]) > 1e-3 * norm(force_pos)
        @test abs(moment_flat[3]) < 0.25 * abs(moment_pos[3])
        @test isapprox(moment_pos[3], -moment_neg[3]; rtol = case.yaw_rtol)
    end

    # Parity in a moved, deformed state. The pose sweep calls init! before every measurement, so it only ever samples a
    # pristine zero-velocity wing; this is the driver that exercises the frozen state.
    @testset "under-motion parity" begin
        sam = posed_model(aero_poses[1])
        settle_aero!(sam)
        force, _ = model_force_moment(sam, wing)
        @test all(isfinite, force)
        force_ref, _ = vsm_reference_force_moment(sam, wing)
        va_b = run_value(sam, :wings, wing, :va_b)
        split, split_ref = wind_frame_force(force, va_b), wind_frame_force(force_ref, va_b)
        @test rel_error(force, force_ref) < case.motion_rtol
        @test abs(split.drag - split_ref.drag) / abs(split_ref.drag) < case.motion_drag_rtol
    end
end
nothing
