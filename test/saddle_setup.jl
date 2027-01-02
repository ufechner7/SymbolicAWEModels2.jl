# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Included by the tests of the saddle form. Each test file runs on its own, see runtests.jl

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using ComposableAWEModels, Test

foreach(name -> include(joinpath(dirname(@__DIR__), "examples", name)), ("wind.jl", "saddle_model.jl", "step_saddle.jl"))

v_wind, wind_interval = 0.0, 0.02  # for the files of the examples; test_wind.jl changes them
data = joinpath(dirname(@__DIR__), "data", "saddle_form")
set_data_path(data)
mesh_file(g) = joinpath(data, "saddle_gridsize$g.yaml")

"""Simulate the mesh file `file`, with the options of `saddle_model`."""
function simulated(file = mesh_file(4); options...)
    sam, n_steps = build_saddle(file; options...)
    fly!(sam, n_steps)
    return sam
end

"""The position of the first free point."""
probe(sam) = run_value(sam, :points, findfirst(>(0), sam.free), :pos_w)

"""Call `f` with the mesh file of grid size `g` after replacing `change` in it."""
function with_change(f, g, change)
    mktempdir() do dir
        file = joinpath(dir, "changed.yaml")
        text = read(mesh_file(g), String)
        @assert occursin(change[1], text)
        write(file, replace(text, change))
        f(file)
    end
end
