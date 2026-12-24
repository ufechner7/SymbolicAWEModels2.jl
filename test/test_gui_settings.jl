# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using Test

include(joinpath(dirname(@__DIR__), "examples", "gui_settings.jl"))

@testset "gui settings" begin
    mktempdir() do dir
        file = joinpath(dir, "gui.yml")
        # not data/gui.yml.default, whose values may change
        write("$file.default", """
            # a comment
            gui:
                solver: fbdf       # the solver
                grid: 4            # the grid size
                prestretch: true   # a third setting
            """)
        @test gui_setting("solver", file) == "fbdf"  # creates the file
        @test gui_setting("grid", file) == "4"
        set_gui_setting("solver", "rodas5p_schur", file)
        set_gui_setting("grid", 20, file)
        @test gui_setting("solver", file) == "rodas5p_schur"
        @test gui_setting("grid", file) == "20"
        # nothing else has changed
        default = read("$file.default", String)
        @test read(file, String) ==
              replace(default, "solver: fbdf " => "solver: rodas5p_schur ", "grid: 4 " => "grid: 20 ")
        # a setting that the file lacks is added from the default
        write(file, "gui:\n    solver: rodas5p\n    grid: 5\n")
        @test gui_setting("prestretch", file) == "true"
        @test startswith(read(file, String), "gui:\n    solver: rodas5p\n    grid: 5\n    prestretch: true")
        @test gui_setting("grid", file) == "5"
        @test_throws "gui has no other" set_gui_setting("other", 1, file)
        reset_gui(file)
        @test read(file, String) == read("$file.default", String)
    end
    # the real default has every setting that the scripts read
    default = read(gui_file() * ".default", String)
    for key in ("solver", "grid", "prestretch", "dyneema", "tolerance", "runs", "saw_backend",
                "saw_tolerance", "casadi_tolerance", "v_wind", "wind_interval")
        @test occursin(gui_pattern(key), default)
    end
end
nothing
