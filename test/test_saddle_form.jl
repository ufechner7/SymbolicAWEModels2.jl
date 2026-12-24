# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using ForwardDiff, LinearAlgebra, LinearSolve, SparseArrays, SymbolicAWEModels2, Test
using LinearSolve: ReturnCode

data = joinpath(dirname(@__DIR__), "data", "saddle_form")
mesh_file(g) = joinpath(data, "saddle_gridsize$g.yaml")
include(joinpath(dirname(@__DIR__), "bin", "saddle_mesh.jl"))  # saddle_mesh

"""Load the model of grid size g after replacing `change` in its mesh file."""
function changed_model(g, change; options...)
    mktempdir() do dir
        file = joinpath(dir, "changed.yaml")
        text = read(mesh_file(g), String)
        @assert occursin(change[1], text)
        write(file, replace(text, change))
        load_model(data; file, options...)
    end
end

@testset "saddle form" begin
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

    # The Jacobian takes the springs in blocks of 4: also test with 34 springs, not a multiple of 4.
    # With only 6 springs, some free nodes have none
    @testset "Jacobian, bench = $bench, $removed springs less" for bench in (false, true), removed in (0, 2, 30)
        model = load_model(data; bench)
        mesh = model.mesh
        for values in (mesh.springs, mesh.rest, mesh.stiffness, mesh.damping)
            resize!(values, 36 - removed)
        end
        prob = build_problem(model)
        # a moving, deformed net, so that drag and damping count
        u = prob.u0 .+ 0.3 .* sin.(1:length(prob.u0))
        J = similar(prob.f.jac_prototype)
        wind = [8.0, -3.0, 1.0]
        SymbolicAWEModels2.set_wind!(prob.p, wind)
        prob.f.jac(J, u, prob.p, 0.0)
        kernel, n = SymbolicAWEModels2.SpringKernel(model), length(u) ÷ 2
        rhs(u) = [u[n+1:end]; vec(kernel(reshape(u[1:n], 3, :), reshape(u[n+1:end], 3, :), wind))]
        @test J ≈ ForwardDiff.jacobian(rhs, u) rtol = 1e-12
        @test prob.f(u, prob.p, 0.0) ≈ rhs(u) rtol = 1e-14
        W = copy(J)  # 100I - J, but that would drop the stored zeros
        nonzeros(W) .*= -1
        foreach(i -> W[i, i] += 100, 1:2n)
        b = cos.(1:2n)
        for solver in (SchurKLU(), SchurLU())
            @test solve(LinearProblem(W, b), solver).u ≈ Matrix(W) \ b rtol = 1e-10
        end
        nonzeros(W)[W.colptr[n+1]:end] .= 0  # no velocities: singular
        @test solve(LinearProblem(W, b), SchurLU()).retcode == ReturnCode.Singular
        @test_throws "SchurLU" solve(LinearProblem(sparse(1.0I, 2n, 2n), b), SchurLU())
    end

    @testset "wind" begin
        @test SymbolicAWEModels2.wind_times(0.1, 0.02) == [0.02, 0.04, 0.06, 0.08]
        @test SymbolicAWEModels2.merge_times([0.05, 0.1], [0.02, 0.1 + 1e-15]) == [0.02, 0.05, 0.1]
        gust(t) = [10 + 3sin(2π * t), 2sin(5t), 0.0]
        model = load_model(data; prestretch = true, solver = "rodas5p_schur", tolerance = 1e-6)
        prob = build_problem(model)
        calm = simulate(model, prob; saveat = sample_times(model))
        windy = simulate(model, prob; saveat = sample_times(model), wind = gust)
        @test windy.t == calm.t
        @test maximum(abs, windy.u[end] - calm.u[end]) > 1e-3
        # a problem can be used again: the wind of the last run is gone
        @test simulate(model, prob).u[end] == calm.u[end]
        # a constant wind is the same as one that is set before the start and never changes
        constant = simulate(model, prob; wind = _ -> [10, 0, 0])
        once = simulate(model, prob; wind = _ -> [10, 0, 0], wind_interval = 10)
        @test constant.u[end] ≈ once.u[end] atol = 1e-5
        fbdf = load_model(data; prestretch = true, solver = "fbdf", tolerance = 1e-6)
        @test simulate(fbdf; wind = gust).u[end] ≈ windy.u[end] atol = 1e-4
        implicit = load_model(data; prestretch = true, solver = "dnordsieckbdf_schur", tolerance = 1e-7)
        @test simulate(implicit; wind = gust).u[end] ≈ windy.u[end] atol = 1e-4
        @test_throws "air drag" simulate(load_model(data; bench = true); wind = gust)
        @test_throws "three components" simulate(model, prob; wind = _ -> [1.0, 2.0])
        @test_throws "wind_interval" simulate(model, prob; wind = gust, wind_interval = 0)
    end

    @testset "step size of Rodas5P" begin
        gust(t) = [10 + 3sin(2π * t), 2sin(5t), 0.0]
        for wind in (nothing, gust)
            # stiff springs: with the soft ones, the steps are as long as the time between the stops
            model = load_model(data; dyneema = true, solver = "rodas5p_schur", tolerance = 1e-5)
            prob = build_problem(model)
            resumed = simulate(model, prob; wind)
            continued = simulate(model, prob; wind, resume_dt_after_tstop = false)
            @test resumed.stats.naccept < continued.stats.naccept
            @test resumed.u[end] ≈ continued.u[end] atol = 1e-3
            # the I controller, the default for Rodas5P, against the PI controller of OrdinaryDiffEq
            pi_control = simulate(model, prob; wind, controller = nothing)
            @test resumed.stats.naccept < pi_control.stats.naccept
            @test resumed.u[end] ≈ pi_control.u[end] atol = 1e-3
        end
    end

    @testset "log" begin
        model = load_model(data; prestretch = true)
        sol = simulate(model; saveat = sample_times(model))
        log = mktempdir() do path
            save_log(model, sol, "test"; path)
            SymbolicAWEModels2.KiteUtils.load_log("test"; path)
        end
        @test log.syslog.time == sol.t ≈ 0:0.05:5
        for i in (1, 5)  # a fixed and a free node
            state = log.syslog[end]
            @test [state.X[i], state.Y[i], state.Z[i]] ≈ final_position(model, sol, i) rtol = 1e-6
        end
        n = length(sol.u[1]) ÷ 2
        @test log.syslog[2].VX[5] ≈ sol.u[2][n+1] rtol = 1e-6
        @test log.metadata["fixed"] == join(findall(==(0), model.mesh.free), " ")
        @test length(split(log.metadata["springs"], ";")) == length(model.mesh.springs)
    end

    @testset "dyneema" begin
        soft, stiff = load_model(data; prestretch = true), load_model(data; dyneema = true)
        @test stiff.mesh.rest == soft.mesh.rest  # always pre-stretched
        @test stiff.mesh.stiffness .* stiff.mesh.rest ≈ fill(691150.0, length(stiff.mesh.rest))
        @test stiff.masses[1] > soft.masses[1]  # thicker springs
        @test load_model(data; dyneema = true, prestretch = false).mesh.rest == soft.mesh.rest
        @test load_model(data; dyneema = true, bench = true).mesh.stiffness == soft.mesh.stiffness
    end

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
end
