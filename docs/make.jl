# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Build the documentation in docs/build. The code of the tutorials and examples runs here, so an error in it stops the build.
#
#     julia docs/make.jl

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using Documenter
using ComposableAWEModels

makedocs(;
    modules = [ComposableAWEModels, ComposableAWEModels.AWESolvers],
    authors = "Uwe Fechner, Bart van de Lint and contributors",
    sitename = "ComposableAWEModels.jl",
    repo = Remotes.GitHub("ufechner7", "ComposableAWEModels.jl"),
    checkdocs = :exports,
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://ufechner7.github.io/ComposableAWEModels.jl/dev",  # /stable once there is a release
        size_threshold = 600 * 1024,  # the page with the internals is long
    ),
    pages = [
        "Home" => "index.md",
        "Getting started" => "getting_started.md",
        "Building a system using Julia" => "tutorial_julia.md",
        "Building a system using YAML" => "tutorial_yaml.md",
        "Examples" => "examples.md",
        "Wings and aerodynamics" => "aerodynamics.md",
        "Coordinate frames" => "coordinate_frames.md",
        "Types" => "types.md",
        "Functions" => "functions.md",
        "Parameters" => "parameters.md",
        "Differences from SymbolicAWEModels.jl" => "differences.md",
        "Internals" => "internals.md",
    ],
)

deploydocs(; repo = "github.com/ufechner7/ComposableAWEModels.jl", devbranch = "main")
nothing
