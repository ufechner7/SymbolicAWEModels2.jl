# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using Test

@testset "SymbolicAWEModels2" begin
    include("test_saddle_form.jl")
    include("test_gui_settings.jl")
    include("test_point.jl")
end
