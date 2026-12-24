# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

include("saddle_setup.jl")
include(joinpath(dirname(@__DIR__), "bin", "saddle_mesh.jl"))  # saddle_mesh

@testset "reading the files" begin
    model = load_model(data)
    mesh = model.mesh
    @test (length(mesh.start), length(model.masses), length(mesh.springs)) == (25, 13, 36)
    @test model.solver == "fbdf"
    @test model.duration == 5.0
    @test all(==(0.01), mesh.rest)
    @test all(≈(2400.0), mesh.stiffness)
    # an inner node has four springs, and half the mass of each
    @test all(≈(1 + 4 * 724 * π * 0.001^2 * 0.01 / 2), model.masses)
    @test_throws "v_wind" changed_model(4, "v_wind: 0.0" => "v_wind: 5.0")
    @test_throws "has no mass" changed_model(4, "  mass: 1.0" => "  other: 1.0")
    @test_throws "unknown solver" simulate(load_model(data; solver = "euler"))
end

# 3 to 5 were written by hand, 10, 20 and 40 by bin/saddle_mesh.jl
@testset "mesh of grid size $g" for g in (3, 4, 5, 10, 20, 40)
    mesh = load_model(data; file = mesh_file(g)).mesh
    nodes, springs = saddle_mesh(g)
    @test length(mesh.start) == length(nodes) == g^2 + (g - 1)^2
    @test all(isapprox(p, [n.x, n.y, n.z]; atol = 1e-9) for (p, n) in zip(mesh.start, nodes))
    @test (mesh.free .== 0) == [n.fixed for n in nodes]
    # the files may give the springs in another order, and their ends too
    @test length(mesh.springs) == length(springs) == 4 * (g - 1)^2
    @test Set(minmax(s...) for s in mesh.springs) == Set(minmax(s...) for s in springs)
end

@testset "dyneema" begin
    soft, stiff = load_model(data; prestretch = true), load_model(data; dyneema = true)
    @test stiff.mesh.rest == soft.mesh.rest  # always pre-stretched
    @test stiff.mesh.stiffness .* stiff.mesh.rest ≈ fill(691150.0, length(stiff.mesh.rest))
    @test stiff.masses[1] > soft.masses[1]  # thicker springs
    @test load_model(data; dyneema = true, prestretch = false).mesh.rest == soft.mesh.rest
    @test load_model(data; dyneema = true, bench = true).mesh.stiffness == soft.mesh.stiffness
end
nothing
