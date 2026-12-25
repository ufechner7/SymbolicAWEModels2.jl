# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

include("saddle_setup.jl")

# The results of saddle/saddle_from_yaml_mtk.jl in mtk-casadi-bench
@testset "simulation" begin
    sam = simulated()
    @test sam.integrator.t ≈ 5.0
    @test probe(sam) ≈ [1.666468861, 1.666468861, 1.388724568] atol = 1e-4
    moved = [norm(run_value(sam, :points, i, :pos_w) - point.pos_ENU)
             for (i, point) in enumerate(sam.definition.points) if !point.fixed]
    @test [maximum(moved), sum(moved) / length(moved)] ≈ [1.1113, 0.4275] atol = 2e-4

    # the option gives the same as the mesh file
    sam = simulated(; prestretch = true)
    # accurate: the result of rodas5p_schur for a tolerance of 1e-9
    @test probe(sam) ≈ [1.728768486, 1.728768486, 2.325426795] atol = 1e-5
    @test with_change(file -> probe(simulated(file)), 4, "prestretch: false" => "prestretch: true") == probe(sam)

    @test probe(simulated(mesh_file(3); solver = "rodas5p_schur")) ≈ [2.499820719, 2.499820719, 1.874865479] atol = 1e-4

    # Without pre-stretch, the error at the default tolerance is 4e-4 m, and depends on rounding.
    # So compare with the result of rodas5p for a tolerance of 1e-9
    sam = simulated(mesh_file(5); solver = "fbdf_schur", tolerance = 1e-5)
    @test probe(sam) ≈ [1.249960503, 1.249960503, 1.093240366] atol = 1e-4

    reference = probe(simulated(; solver = "rodas5p_schur", prestretch = true, tolerance = 1e-7))
    for solver in ("dnordsieckbdf", "dnordsieckbdf_schur")
        @test probe(simulated(; solver, prestretch = true, tolerance = 1e-7)) ≈ reference atol = 1e-5
    end

    for solver in ("fbdf", "rodas5p")
        @test probe(simulated(; solver, bench = true)) ≈ [1.72878765, 1.72878765, 2.32524695] atol = 2e-6
    end

    # the result of saddle/saddle_kernel.jl in mtk-casadi-bench
    for solver in ("fbdf", "rodas5p_schur")
        @test probe(simulated(mesh_file(20); solver, bench = true)) ≈ [0.359243531, 0.359243531, 2.442119949] atol = 2e-6
    end
end
nothing
