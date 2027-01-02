# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# Copied from test/test_continuous_modes.jl of SymbolicAWEModels.jl. Changed: the names of the package and of the function
# that builds the kite; only ContinuousAero, because AeroPressure is not supported; the shares of the points in the wind of a
# panel come from `panel_wings`, for each panel instead of for each section; the forces of a panel come from `panel_load`,
# which has only the results, so the test of its intermediate values is left out; and `init!` has no `lin_vsm`, so that the
# velocities of the points are set during the run. `next_step!` with a short time is not needed to read the forces.

# The contract every *continuous* VSM mode owes: live forces from a frozen circulation, and an inflow for each section.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using LinearAlgebra, ComposableAWEModels, Test
@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))
@isdefined(two_plate_kite) || include(joinpath(@__DIR__, "two_plate_kite.jl"))
using ComposableAWEModels: SVector, panel_load, panel_wings

"""
    rigid_rotation_field(positions, rate)

World-frame velocity every point at `positions` picks up from a rigid rotation `rate` about their centroid. Its mean over
the points is exactly zero, so an inflow that averages the whole wing cannot see it while a per-section inflow can.
"""
function rigid_rotation_field(positions, rate)
    centroid = sum(positions) / length(positions)
    return [cross(rate, pos - centroid) for pos in positions]
end

@testset "Continuous aero modes" begin
    # About the wing nodes' centroid: 3 rad/s over the 2plate kite's ~1 m half span is a few m/s against a ~15 m/s inflow.
    roll_rate = [3.0, 0.0, 0.0]
    case = (name="ContinuousAero", parity_rtol=0.04, parity_deg=1.0, roll_response=0.10)
    set, sys, transforms, vsm_set = two_plate_kite()
    sam = SymbolicAWEModel(set, sys; transforms, vsm_set, aero = CONTINUOUS)
    mode = sam.aero[1]
    nodes = [i for i in eachindex(sam.definition.points) if run_value(sam, :points, i, :is_wing_node)]
    node_positions() = [run_value(sam, :points, i, :pos_w) for i in nodes]
    node_velocity(i) = run_value(sam, :points, i, :vel_w)
    wing_value(quantity) = run_value(sam, :wings, 1, quantity)
    n_panels = length(mode.vsm_aero.panels)

    @testset "mesh maps" begin
        @test size(mode.v_ind) == (3, n_panels)
        @test length(mode.section_left_strut) == n_panels + 1
        @test length(mode.section_left_weight) == n_panels + 1
        @test all(0.0 .<= mode.section_left_weight .<= 1.0)
        n_struts = length(mode.vsm_wing.unrefined_sections)
        @test all(1 .<= mode.section_left_strut .<= n_struts - 1)
    end

    @testset "per-panel inflow grouping" begin
        wings = panel_wings(sam)
        groups = [[(wings.points[s.strut_point], s.air) for s in wings.shares[range]] for range in wings.ranges]
        @test length(groups) == n_panels
        @test length(unique(groups)) > 1
        @test all(g -> isapprox(sum(last, g), 1.0; atol=1e-10), groups)

        velocity = Dict(zip(nodes, rigid_rotation_field(node_positions(), roll_rate)))
        largest = maximum(norm, values(velocity))
        @test largest > 1.0
        @test norm(sum(values(velocity)) / length(velocity)) < 1e-10 * largest
        @test maximum(norm(sum(weight * velocity[i] for (i, weight) in group)) for group in groups) > 0.3 * largest
    end

    test_init!(sam)

    @testset "frozen induced velocity" begin
        @test all(isfinite, mode.v_ind)
        @test norm(mode.v_ind) > 0.0
    end

    force_live = wing_value(:aero_force_b)

    @testset "per-node force reaches the struct" begin
        @test norm(force_live) > 0.1
        node_force(i) = run_value(sam, :points, i, :aero_force_b)
        @test count(i -> !iszero(node_force(i)), nodes) > 0
        @test isapprox(sum(node_force, nodes), force_live; rtol=1e-8)
    end

    # Every panel must match VSM, not just the span sum: a per-panel error that cancels spanwise is invisible in the total.
    # The frozen `mode.v_ind` is the reference circulation because VSM builds its forces from the one its last iteration was
    # handed; `solver.lr.gamma_new` is already a step past it.
    @testset "per-panel forces reproduce VSM" begin
        solver = mode.vsm_solver
        VortexStepMethod.solve!(solver, mode.vsm_aero)
        panels, wings = mode.vsm_aero.panels, panel_wings(sam)
        @test 1.0 + mode.aero_scale_chord == 1.0
        force_scale = maximum(norm(Vector(solver.sol.f_body_3D[:, i])) for i in eachindex(panels))
        @test force_scale > 0.1
        for (i, panel) in enumerate(panels)
            first_le = SVector{3}(panel.LE_point_1)
            inputs = [SVector{3}(panel.TE_point_1) - first_le; SVector{3}(panel.LE_point_2) - first_le;
                      SVector{3}(panel.TE_point_2) - first_le; SVector{3}(panel.va_vec) + SVector{3}(mode.v_ind[:, i]);
                      wings.spanwise[1]; SVector(solver.density)]
            result = panel_load(wings.tables[i], mode.chord_weight[i], 1.0, inputs)
            reference_couple = solver.sol.panel_moment_dist[i] * panel.width / panel.chord .* Vector(panel.z_airf)
            @test norm(result[1:3] .- solver.sol.f_body_3D[:, i]) / force_scale < 1e-13
            @test norm(result[4:6] .- reference_couple) / force_scale < 1e-13
        end
    end

    @testset "solve-point parity with full VSM" begin
        # Reference: full nonlinear solve + calc_forces! on the same panel apparent wind the refresh used.
        VortexStepMethod.solve!(mode.vsm_solver, mode.vsm_aero)
        force_reference = vec(sum(mode.vsm_solver.sol.f_body_3D, dims=2))
        @test all(isfinite, force_live)
        @test norm(force_reference) > 1.0
        rel_force = norm(force_live - force_reference) / norm(force_reference)
        cos_angle = dot(force_live, force_reference) / (norm(force_live) * norm(force_reference))
        @test rel_force < case.parity_rtol
        @test rad2deg(acos(clamp(cos_angle, -1.0, 1.0))) < case.parity_deg
    end

    @testset "per-point apparent wind reaches the panels" begin
        # A rigid rotation about the wing nodes' centroid leaves their mean velocity exactly unchanged, so a wing-wide mean
        # inflow would reproduce the previous moment to the last bit. Per-section inflow turns it into a rate-damping moment.
        v_ind_frozen = copy(mode.v_ind)
        moment_before = wing_value(:aero_moment_b)
        @test norm(moment_before) > 1.0
        rotation = rigid_rotation_field(node_positions(), roll_rate)
        intended = [node_velocity(i) .+ rotation[k] for (k, i) in enumerate(nodes)]
        for (i, velocity) in zip(nodes, intended)
            set_run_value!(sam, :points, i, :vel_w, velocity)
        end
        injected = maximum(norm(node_velocity(i) .- intended[k]) for (k, i) in enumerate(nodes))
        @test injected < 1e-6 * maximum(norm, intended)

        next_step!(sam; dt=1e-6, vsm_interval=0)
        @test mode.v_ind == v_ind_frozen
        @test all(isfinite, wing_value(:aero_moment_b))
        @test norm(wing_value(:aero_moment_b) - moment_before) / norm(moment_before) > case.roll_response
    end

    @testset "aerodynamic damping (live forces, frozen circulation)" begin
        # vsm_interval=0: the circulation is never re-solved. A continuous mode's forces are live functions of the state and
        # must respond.
        force_before = wing_value(:aero_force_b)
        v_ind_before = copy(mode.v_ind)
        for _ in 1:10
            next_step!(sam; dt=0.01, vsm_interval=0)
        end
        @test mode.v_ind == v_ind_before
        @test norm(wing_value(:aero_force_b) - force_before) > 1e-6
        @test all(isfinite, wing_value(:aero_force_b))
    end

    @testset "stepping with VSM refresh" begin
        v_ind_before = copy(mode.v_ind)
        for _ in 1:5
            next_step!(sam; dt=0.01, vsm_interval=1)
        end
        @test mode.v_ind != v_ind_before
        @test all(isfinite, mode.v_ind)
        @test all(isfinite, wing_value(:aero_force_b))
    end
end
nothing
