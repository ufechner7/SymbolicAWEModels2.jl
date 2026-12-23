# SPDX-FileCopyrightText: 2026 Uwe Fechner
# SPDX-License-Identifier: MIT

# Write the mesh files data/saddle_form/saddle_gridsize<g>.yaml for any grid sizes g:
#
#     julia bin/saddle_mesh.jl 10 20
#
# The files for g = 3, 4 and 5 were written by hand, and test/test_saddle_form.jl checks that
# `saddle_mesh` gives the same meshes. It is that of saddle/mesh.jl in mtk-casadi-bench.

const SIDE = 10.0  # side of the square [m]

"""
    saddle_mesh(g)

The nodes, as named tuples `(x, y, z, fixed)`, and the springs, as pairs of nodes, of the saddle
form of grid size `g`.

The mesh has g × g corner nodes on a square, and a centre node in each of its (g - 1) × (g - 1)
cells, joined to the four corners of the cell by springs. The corners on the boundary are fixed on
the hyperbolic paraboloid z = SIDE/2 (u + v - 2uv), with u = x/SIDE and v = y/SIDE. All other nodes
are free and start at z = SIDE/4. The nodes are numbered row by row in y, each row of corners
followed by the row of centres above it.
"""
function saddle_mesh(g)
    g >= 3 || error("the grid size must be at least 3")
    h = SIDE / (g - 1)
    boundary_z(x, y) = (u = x / SIDE; v = y / SIDE; SIDE / 2 * (u + v - 2u * v))
    nodes = @NamedTuple{x::Float64, y::Float64, z::Float64, fixed::Bool}[]
    corner, centre = zeros(Int, g, g), zeros(Int, g - 1, g - 1)
    for j in 1:g
        for i in 1:g
            x, y = (i - 1) * h, (j - 1) * h
            fixed = i in (1, g) || j in (1, g)
            push!(nodes, (; x, y, z = fixed ? boundary_z(x, y) : SIDE / 4, fixed))
            corner[i, j] = length(nodes)
        end
        j < g || break
        for i in 1:g-1
            push!(nodes, (; x = (i - 0.5) * h, y = (j - 0.5) * h, z = SIDE / 4, fixed = false))
            centre[i, j] = length(nodes)
        end
    end
    springs = [(centre[i, j], corner[i + di, j + dj]) for j in 1:g-1 for i in 1:g-1
               for (di, dj) in ((0, 0), (1, 0), (0, 1), (1, 1))]
    return nodes, springs
end

"""Write the mesh file of grid size `g` to `io`, with `params`, the text of that section."""
function write_mesh(io::IO, g, params)
    nodes, springs = saddle_mesh(g)
    println(io, "# written by bin/saddle_mesh.jl")
    println(io, "one_based: true\nname: \"saddle_form_gridsize$g\"\nunits: \"SI\"\n")
    println(io, params, "\nnodes:")
    for node in nodes
        # + 0.0 turns -0.0 into 0.0
        x, y, z = (round(v; digits = 10) + 0.0 for v in (node.x, node.y, node.z))
        println(io, "  - { x: $x, y: $y, z: $z, fixed: $(node.fixed)", node.fixed ? " }" : ", mass: 1 }")
    end
    println(io, "\nconnections:")
    for (i, j) in springs
        println(io, "  - { i: $i, j: $j }")
    end
end

"""The text of the `params` section of the mesh file for g = 3, which the written files share."""
function params_text(directory)
    text = read(joinpath(directory, "saddle_gridsize3.yaml"), String)
    return rstrip(match(r"^params:.*?(?=^nodes:)"ms, text).match) * "\n"
end

if abspath(PROGRAM_FILE) == @__FILE__
    isempty(ARGS) && error("usage: julia bin/saddle_mesh.jl <grid size>...")
    directory = joinpath(dirname(@__DIR__), "data", "saddle_form")
    for g in parse.(Int, ARGS)
        file = joinpath(directory, "saddle_gridsize$g.yaml")
        open(io -> write_mesh(io, g, params_text(directory)), file, "w")
        println("wrote $file")
    end
end
