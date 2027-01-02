# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# Copied from test/test_continuous_aero.jl of SymbolicAWEModels.jl. Changed: the names of the package and of the function
# that builds the kite, and the shares of the points in the force of a panel come from `panel_wings`.

# What is ContinuousAero's alone, on the particle-dynamics 2plate kite:
# - the BILLOWING spanwise distribution is required, and its absence is reported
# - the quarter-chord strut couple: each panel's load reaches its bounding struts as 0.75·force + couple at the LE station
#   and 0.25·force − couple at the TE station, so the force splits 3:1 and the couple cancels

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using ComposableAWEModels, Test
@isdefined(two_plate_kite) || include(joinpath(@__DIR__, "two_plate_kite.jl"))

@testset "ContinuousAero" begin
    @testset "BILLOWING is required" begin
        set, sys, _, vsm_set = two_plate_kite()
        only(vsm_set.wings).spanwise_panel_distribution = VortexStepMethod.SPLIT_PROVIDED
        @test_throws ErrorException SymbolicAWEModel(set, sys; vsm_set, aero = CONTINUOUS)
    end

    set, sys, _, vsm_set = two_plate_kite()
    sam = SymbolicAWEModel(set, sys; vsm_set, aero = CONTINUOUS)
    mode = sam.aero[1]
    n_panels = length(mode.vsm_aero.panels)

    @testset "quarter-chord strut couple" begin
        wings = ComposableAWEModels.panel_wings(sam)
        leading = Set(first.(mode.wing_segments))
        trailing = Set(last.(mode.wing_segments))
        for panel in 1:n_panels
            reached = [(wings.points[s.strut_point], s.force, s.couple) for s in wings.shares[wings.ranges[panel]]]
            @test !isempty(reached)
            @test all(e -> e[1] in leading || e[1] in trailing, reached)
            le_force = sum(e[2] for e in reached if e[1] in leading)
            te_force = sum(e[2] for e in reached if e[1] in trailing)
            @test isapprox(le_force, 0.75; atol=1e-10)
            @test isapprox(te_force, 0.25; atol=1e-10)
            @test isapprox(sum(e[3] for e in reached), 0.0; atol=1e-10)
        end
    end
end
nothing
