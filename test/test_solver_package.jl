# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Is the compiled code of the solver, which lib/AWESolvers saves, used for real models?

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using SymbolicAWEModels2, Test

@testset "the integrator has the type of that in the workload of AWESolvers" begin
    set_data_path(joinpath(dirname(@__DIR__), "data", "hanging_line"))
    set = Settings("system.yaml")
    set.solver = "dnordsieckbdf_schur"
    definition, transforms = load_authoring(joinpath(get_data_path(), "hanging_line.yaml"); set)
    integrator = init!(SymbolicAWEModel(set, definition; transforms); prn = false)
    # if not, the solver is compiled again for each model: compare the parameters and the options of `init`
    @test typeof(integrator) === typeof(SymbolicAWEModels2.AWESolvers.run_chain(3))
end
nothing
