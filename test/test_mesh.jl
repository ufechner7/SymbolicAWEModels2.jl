# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

include("saddle_setup.jl")
include(joinpath(dirname(@__DIR__), "bin", "saddle_mesh.jl"))  # saddle_mesh

"""The system of points and segments of a mesh file, with the options of `saddle_definition`."""
definition(file = mesh_file(4); options...) = first(saddle_definition(file, Settings("system.yaml"); options...))

@testset "reading the files" begin
    sam, n_steps = build_saddle(mesh_file(4))
    (; points, segments) = sam.definition
    @test (length(points), count(>(0), sam.free), length(segments)) == (25, 13, 36)
    @test lowercase(sam.set.solver) == "fbdf"
    @test n_steps / sam.set.sample_freq == 5.0
    @test all(segment -> segment.rest_length == 0.01, segments)
    kernel = ComposableAWEModels.point_kernel(sam)
    @test all(≈(2400.0), kernel.mesh.stiffness)
    # an inner node has four springs, and half the mass of each
    @test all(≈(1 + 4 * 724 * π * 0.001^2 * 0.01 / 2), 1 ./ kernel.inv_mass)
    @test_throws "v_wind" with_change(definition, 4, "v_wind: 0.0" => "v_wind: 5.0")
    @test_throws "has no mass" with_change(definition, 4, "  mass: 1.0" => "  other: 1.0")
    @test_throws "unknown solver" build_saddle(mesh_file(4); solver = "euler")
end

# 3 to 5 were written by hand, 10, 20 and 40 by bin/saddle_mesh.jl
@testset "mesh of grid size $g" for g in (3, 4, 5, 10, 20, 40)
    (; points, segments) = definition(mesh_file(g))
    nodes, springs = saddle_mesh(g)
    @test length(points) == length(nodes) == g^2 + (g - 1)^2
    @test all(isapprox(p.pos_ENU, [n.x, n.y, n.z]; atol = 1e-9) for (p, n) in zip(points, nodes))
    @test [p.fixed for p in points] == [n.fixed for n in nodes]
    # the files may give the springs in another order, and their ends too
    @test length(segments) == length(springs) == 4 * (g - 1)^2
    @test Set(minmax(Int.(s.points)...) for s in segments) == Set(minmax(s...) for s in springs)
end

@testset "dyneema" begin
    function values(quantity; options...)
        sam, _ = saddle_model(mesh_file(4); options...)
        return [run_value(sam, :segments, k, quantity) for k in eachindex(sam.definition.segments)]
    end
    stiff = (; dyneema = true)
    @test values(:rest_length; stiff...) == values(:rest_length; prestretch = true)  # always pre-stretched
    @test values(:rest_length; stiff..., prestretch = false) == values(:rest_length; prestretch = true)
    @test all(≈(691150.0), values(:unit_stiffness; stiff...))
    @test all(values(:diameter; stiff...) .> values(:diameter))
    @test values(:unit_stiffness; stiff..., bench = true) == values(:unit_stiffness)
end
nothing
