# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Included by the tests of the saddle form. Each test file runs on its own, see runtests.jl

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using SymbolicAWEModels2, Test

data = joinpath(dirname(@__DIR__), "data", "saddle_form")
mesh_file(g) = joinpath(data, "saddle_gridsize$g.yaml")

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
