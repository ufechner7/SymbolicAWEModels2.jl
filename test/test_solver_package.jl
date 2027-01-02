# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Is the compiled code of the solver, which lib/AWESolvers saves, used for real models?

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using ComposableAWEModels, Test

@testset "the integrator has the type of that in the workload of AWESolvers" begin
    set_data_path(joinpath(dirname(@__DIR__), "data", "hanging_line"))
    set = Settings("system.yaml")
    set.solver = "dnordsieckbdf_schur"
    definition, transforms = load_authoring(joinpath(get_data_path(), "hanging_line.yaml"); set)
    integrator = init!(SymbolicAWEModel(set, definition; transforms); prn = false)
    # if not, the solver is compiled again for each model: compare the parameters and the options of `init`
    @test typeof(integrator) === typeof(ComposableAWEModels.AWESolvers.run_chain(3))
end

@testset "the log has the type of that in the workload of AWESolvers" begin
    data = joinpath(@__DIR__, "data", "2plate_kite")
    set_data_path(data)
    set = Settings("system.yaml")
    set.solver = "dnordsieckbdf_schur"
    definition, transforms = load_authoring(joinpath(data, "particle_structural_geometry.yaml"); set)
    VSM = ComposableAWEModels.VortexStepMethod
    vsm_set = VSM.VSMSettings(joinpath(data, "vsm_settings.yaml"); data_prefix = false)
    only(vsm_set.wings).spanwise_panel_distribution = VSM.BILLOWING
    sam = SymbolicAWEModel(set, definition; transforms, vsm_set, aero = Dict(:main_wing => ContinuousAero()))
    init!(sam; prn = false)
    # if not, the functions of the log are compiled again: compare the numbers in `run_log`; 241 steps as in fly_2plate_kite.jl
    @test typeof(Logger(sam, 241)) === typeof(ComposableAWEModels.AWESolvers.run_log())
end
nothing
