# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

include("saddle_setup.jl")

# The results of saddle/saddle_from_yaml_mtk.jl in mtk-casadi-bench. The solver's steps are
# compared only where the problem is not stiff: else rounding changes them.
@testset "simulation" begin
    position(model, sol) =
        final_position(model, sol, findfirst(>(0), model.mesh.free))

    model = load_model(data)
    sol = simulate(model)
    @test sol.t[end] == 5.0
    @test position(model, sol) ≈ [1.666468861, 1.666468861, 1.388724568] atol = 1e-4
    @test collect(displacement(model, sol)) ≈ [1.1113, 0.4275] atol = 2e-4
    @test occursin("25 nodes, 13 free (78 states), 36 springs", sprint(report, model, sol))

    model = changed_model(4, "prestretch: false" => "prestretch: true")
    sol = simulate(model)
    @test (sol.stats.naccept, sol.stats.nreject) == (100, 0)
    @test position(model, sol) ≈ [1.728839664, 1.728839664, 2.32533965] atol = 1e-8
    # the option gives the same as the mesh file
    model = load_model(data; prestretch = true)
    @test position(model, simulate(model)) == position(model, sol)

    model = load_model(data; file = mesh_file(3), solver = "rodas5p_schur")
    @test position(model, simulate(model)) ≈ [2.499820719, 2.499820719, 1.874865479] atol = 1e-4

    # Without pre-stretch, the error at the default tolerance is 4e-4 m, and depends on rounding.
    # So compare with the result of rodas5p for a tolerance of 1e-9
    model = load_model(data; file = mesh_file(5), solver = "fbdf_schur", tolerance = 1e-5)
    @test position(model, simulate(model)) ≈ [1.249960503, 1.249960503, 1.093240366] atol = 1e-4

    for solver in ("dnordsieckbdf", "dnordsieckbdf_schur")
        model = load_model(data; solver, prestretch = true, tolerance = 1e-7)
        reference = load_model(data; solver = "rodas5p_schur", prestretch = true, tolerance = 1e-7)
        @test position(model, simulate(model)) ≈ position(reference, simulate(reference)) atol = 1e-5
    end

    for solver in ("fbdf", "rodas5p")
        model = load_model(data; solver, bench = true)
        @test position(model, simulate(model)) ≈ [1.72878765, 1.72878765, 2.32524695] atol = 2e-6
    end

    # the result of saddle/saddle_kernel.jl in mtk-casadi-bench
    for solver in ("fbdf", "rodas5p_schur")
        model = load_model(data; file = mesh_file(20), solver, bench = true)
        @test position(model, simulate(model)) ≈ [0.359243531, 0.359243531, 2.442119949] atol = 2e-6
    end
end
nothing
