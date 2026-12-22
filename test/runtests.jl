# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using SymbolicAWEModels2
using Test

@testset "SymbolicAWEModels2" begin
    @test SymbolicAWEModels2 isa Module
end
